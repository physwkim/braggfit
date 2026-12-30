//! A stack of layers with faults apart from its pattern: an order drawn with the probabilities, and
//! the intensity along a rod and over a plane of reciprocal space, and the structure of one stack.

use std::fmt::Write as _;
use std::path::Path;
use std::sync::Arc;

use crate::engine::{
    StackCount, StackOrder, StackPiece, Stacked, stack_at, stack_intensities, stack_structure,
};
use crate::project::{Command, Snapshot, guarded};
use rmcp::schemars::{self, JsonSchema};
use serde::Deserialize;
use serde_json::{Value, json};
use tiny_skia::{Pixmap, PremultipliedColorU8};

use crate::mcp::drawing::{Drawing, Look, drawn};
use crate::mcp::plot::{Format, encoded};
use crate::mcp::structure::Alone;
use crate::mcp::view::phase_of;

/// Layers of a mean stack that stands for one without an end, whose peaks have no width.
pub const LAYERS: f64 = 100.0;
pub const DRAWN: usize = 60;
const MOST_POINTS: usize = 200_000;
/// A picture takes seconds up to here.
const MOST_WORK: f64 = 5.0e9;
const MOST_PIXELS: usize = 2048;

#[derive(Clone, Debug, Default, PartialEq)]
pub struct Of {
    pub phase: Option<String>,
    /// Whose radiation and values count; the first that has the phase if left out.
    pub pattern: Option<String>,
}

#[derive(Clone, Debug, Default, PartialEq, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Draw {
    /// 60 if left out.
    pub layers: Option<usize>,
    /// Another gives another order, the same always the same; 1 if left out.
    pub seed: Option<u64>,
    /// Pieces whose order is held, "11-20: A C": layers 11 to 20 are A, C, A, C, and so on. The
    /// others follow the probabilities given that.
    #[serde(default)]
    pub hold: Vec<String>,
}

#[derive(Clone, Debug, PartialEq, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Rod {
    /// h and k of the rod.
    pub hk: [i32; 2],
    /// l of its ends.
    pub from: f64,
    pub to: f64,
    /// Of l; 0.01 if left out.
    pub step: Option<f64>,
    /// Mean number of layers of a stack, in place of the number of the phase. A stack without an
    /// end is calculated with 100 if left out.
    pub layers: Option<f64>,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Deserialize, JsonSchema)]
pub enum Net {
    #[default]
    #[serde(rename = "h0l")]
    H0l,
    #[serde(rename = "0kl")]
    Okl,
    #[serde(rename = "hhl")]
    Hhl,
    #[serde(rename = "h-hl")]
    Hmhl,
}

impl Net {
    pub const ALL: [Self; 4] = [Self::H0l, Self::Okl, Self::Hhl, Self::Hmhl];

    pub fn word(self) -> &'static str {
        match self {
            Self::H0l => "h0l",
            Self::Okl => "0kl",
            Self::Hhl => "hhl",
            Self::Hmhl => "h-hl",
        }
    }

    pub fn from_word(word: &str) -> Result<Self, String> {
        let found = Self::ALL.into_iter().find(|own| own.word() == word);
        found.ok_or_else(|| format!("“{word}” is none of h0l, 0kl, hhl and h-hl"))
    }

    fn step(self) -> [i32; 2] {
        match self {
            Self::H0l => [1, 0],
            Self::Okl => [0, 1],
            Self::Hhl => [1, 1],
            Self::Hmhl => [1, -1],
        }
    }
}

#[derive(Clone, Debug, Default, PartialEq, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Image {
    /// h0l if left out.
    #[serde(default)]
    pub net: Net,
    /// The largest l of the rod through the origin; the picture is as wide as it is high. 5 if left
    /// out.
    pub to: Option<f64>,
    /// Pixels along an edge; 512 if left out.
    pub size: Option<usize>,
    /// Of a spot (FWHM, Å⁻¹ of 1/d); 0.01 if left out.
    pub width: Option<f64>,
    /// What is brighter than 1/brightness of the strongest point is white; 1 if left out.
    pub brightness: Option<f64>,
    /// Decades of intensity from black to white, 0 for a linear scale; 4 if left out.
    pub decades: Option<f64>,
    /// As for a rod.
    pub layers: Option<f64>,
}

/// One of `cycle` and `draw`, or neither for the order that the phase has.
#[derive(Clone, Debug, Default, PartialEq, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Structure {
    /// Transitions by number from 1 that repeat, the last of them back to the first layer: the
    /// third axis is their sum, less whole a and b.
    pub cycle: Option<Vec<usize>>,
    /// An order drawn with the probabilities.
    pub draw: Option<Draw>,
    /// Cells along each axis in a drawing; 1 1 1 if left out.
    pub cells: Option<[usize; 3]>,
}

/// Reads "11-20: A C".
pub fn piece(text: &str) -> Result<StackPiece, String> {
    let form = || format!("“{text}” is not of the form 11-20: A C");
    let (place, layers) = text.split_once(':').ok_or_else(form)?;
    let (from, to) = place.split_once('-').unwrap_or((place, place));
    let number = |text: &str| text.trim().parse().map_err(|_| form());
    let layers = layers.split([' ', ',']).filter(|name| !name.is_empty());
    Ok(StackPiece {
        from: number(from)?,
        to: number(to)?,
        layers: layers.map(Into::into).collect(),
    })
}

struct Known {
    snapshot: Arc<Snapshot>,
    pattern: String,
    phase: String,
    /// With the values of the snapshot.
    stack: Stacked,
    cell: [f64; 6],
}

impl Known {
    fn new(snapshot: &Arc<Snapshot>, of: &Of) -> Result<Self, String> {
        let snapshot = Arc::clone(snapshot);
        let phase = phase_of(&snapshot, of.phase.as_deref())?.name;
        let mut members = snapshot.experiment.patterns.iter();
        let member = members.find(|member| {
            let mut phases = member.setup.phases.iter();
            of.pattern.as_ref().is_none_or(|own| *own == member.name)
                && phases.any(|own| own.name == phase)
        });
        let pattern = member.map(|member| member.name.clone());
        let pattern = pattern.ok_or_else(|| {
            let own = of.pattern.as_deref().unwrap_or_default();
            format!("no pattern {own} with the phase {phase}")
        })?;
        let (stack, cell) = guarded(|| {
            let found = stack_at(&*snapshot.experiment, &snapshot.params, [&pattern, &phase]);
            found.map_err(|error| error.to_string())
        })?;
        Ok(Self {
            snapshot,
            pattern,
            phase,
            stack,
            cell,
        })
    }

    /// The number of layers that is calculated, and how it is told.
    fn count(&self, layers: Option<f64>) -> Result<(StackCount, String), String> {
        let count = match (layers, &self.stack.count) {
            (Some(mean), _) if !(1.0..=1.0e5).contains(&mean) => {
                return Err("a stack has 1 to 100000 layers".into());
            }
            (Some(mean), _) => StackCount::Mean(mean),
            (None, StackCount::Infinite) => StackCount::Mean(LAYERS),
            (None, own) => own.clone(),
        };
        let told = match &count {
            StackCount::Infinite => "without an end".into(),
            StackCount::Exactly(count) => format!("of {count} layers"),
            StackCount::Mean(mean) => format!("of {mean} layers on average"),
            StackCount::Layers(names) => format!("of {} layers in the given order", names.len()),
            StackCount::Transitions(steps) => {
                format!("of {} layers in the given order", steps.len() + 1)
            }
        };
        Ok((count, told))
    }

    fn intensities(&self, count: &StackCount, points: &[[f64; 3]]) -> Result<Vec<f64>, String> {
        let of = [self.pattern.as_str(), &self.phase];
        let (experiment, params) = (&*self.snapshot.experiment, &self.snapshot.params);
        guarded(|| {
            let found = stack_intensities(experiment, params, of, Some(count), points);
            found.map_err(|error| error.to_string())
        })
    }
}

/// The products of the reciprocal axes (Å⁻²).
fn reciprocal([a, b, c, alpha, beta, gamma]: [f64; 6]) -> Result<[[f64; 3]; 3], String> {
    let edges = [a, b, c];
    let cos = [alpha, beta, gamma].map(|angle| angle.to_radians().cos());
    let sin = [alpha, beta, gamma].map(|angle| angle.to_radians().sin());
    let [x, y, z] = cos;
    let part = 1.0 - x * x - y * y - z * z + 2.0 * x * y * z;
    if part.is_nan() || part <= 0.0 {
        return Err("this is no cell".into());
    }
    Ok(std::array::from_fn(|i| {
        std::array::from_fn(|j| {
            if i == j {
                return (sin[i] / edges[i]).powi(2) / part;
            }
            let other = cos[3 - i - j];
            (cos[i] * cos[j] - other) / (edges[i] * edges[j] * part)
        })
    }))
}

#[derive(Clone, Debug, PartialEq)]
pub struct Order {
    pub revision: u64,
    pub phase: String,
    /// Names of the layers, one after the other.
    pub layers: Vec<String>,
    /// The transitions between them, by number from 1.
    pub transitions: Vec<usize>,
    /// The stack in this order.
    pub stack: Stacked,
}

pub fn draw(snapshot: &Arc<Snapshot>, of: &Of, asked: &Draw) -> Result<Order, String> {
    let known = Known::new(snapshot, of)?;
    let pieces = asked.hold.iter().map(|text| piece(text));
    let pieces = pieces.collect::<Result<Vec<_>, _>>()?;
    let layers = asked.layers.unwrap_or(DRAWN);
    let transitions = (known.stack).drawn(layers, asked.seed.unwrap_or(1), &pieces)?;
    let own = |number: &usize| &known.stack.transitions[number - 1];
    let first = transitions.first().map(|number| own(number).from.clone());
    let next = transitions.iter().map(|number| own(number).to.clone());
    Ok(Order {
        revision: known.snapshot.revision,
        layers: first.into_iter().chain(next).collect(),
        stack: Stacked {
            count: StackCount::Transitions(transitions.clone()),
            ..known.stack.clone()
        },
        phase: known.phase,
        transitions,
    })
}

impl Order {
    /// Gives the phase this order.
    pub fn command(&self) -> Command {
        Command::SetFaults {
            phase: self.phase.clone(),
            faults: Some(self.stack.clone()),
        }
    }

    pub fn text(&self) -> String {
        let mut text = String::new();
        for (i, line) in self.layers.chunks(20).enumerate() {
            let _ = writeln!(text, "{:>5}  {}", 20 * i + 1, line.join(" "));
        }
        let _ = writeln!(text, "count = {{ transitions = {:?} }}", self.transitions);
        text
    }

    pub fn shown(&self) -> Value {
        json!({ "revision": self.revision, "phase": self.phase, "layers": self.layers,
            "transitions": self.transitions })
    }
}

impl Structure {
    pub fn order(&self, snapshot: &Arc<Snapshot>, of: &Of) -> Result<StackOrder, String> {
        match (&self.cycle, &self.draw) {
            (Some(_), Some(_)) => Err("an order repeats or is drawn, not both".into()),
            (Some(cycle), None) => Ok(StackOrder::Repeated(cycle.clone())),
            (None, Some(asked)) => Ok(StackOrder::Once(draw(snapshot, of, asked)?.transitions)),
            (None, None) => Ok(StackOrder::OfThePhase),
        }
    }
}

/// One stack as a structure without symmetry, as a CIF or a drawing by the ending of `path`. An
/// order that does not repeat has room for a layer between the stack and its next image.
pub fn structure(
    snapshot: &Arc<Snapshot>,
    of: &Of,
    order: &StackOrder,
    cells: Option<[usize; 3]>,
    path: &Path,
) -> Result<Drawing, String> {
    let known = Known::new(snapshot, of)?;
    let names = [known.pattern.as_str(), &known.phase];
    let made = guarded(|| {
        let made = stack_structure(&*snapshot.experiment, &snapshot.params, names, order);
        made.map_err(|error| error.to_string())
    })?;
    let ending = path.extension().and_then(|own| own.to_str());
    let (text, about) = if ending.is_some_and(|own| own.eq_ignore_ascii_case("cif")) {
        if cells.is_some() {
            return Err("a CIF has one cell".into());
        }
        let text = crate::mcp::cif::write(&made, None, |_| None)?;
        (text, format!("{} as a CIF", known.phase))
    } else {
        let look = Look {
            cells,
            ..Look::default()
        };
        drawn(&Alone::model(made.clone(), None)?, &look, path, |_| {
            Err("a stack is drawn without bonds".into())
        })?
    };
    let atoms = made.sites().len();
    let height = made.cell()[2];
    let kind = match order {
        StackOrder::Repeated(cycle) => format!("{} layers that repeat", cycle.len()),
        _ => "one stack".into(),
    };
    Ok(Drawing {
        revision: snapshot.revision,
        text,
        about: format!("{about}: {kind}, {atoms} atoms, c = {height:.4} Å"),
    })
}

/// How far from a rod its flanks are drawn, in their half widths: there they have 1/8000 of its middle.
const FLANKS: f64 = 20.0;

#[derive(Clone, Debug, PartialEq)]
pub struct Along {
    pub revision: u64,
    pub phase: String,
    pub hk: [i32; 2],
    /// Of which stack.
    pub told: String,
    pub l: Vec<f64>,
    /// 1/d (Å⁻¹).
    pub q: Vec<f64>,
    pub intensity: Vec<f64>,
}

pub fn rod(snapshot: &Arc<Snapshot>, of: &Of, asked: &Rod) -> Result<Along, String> {
    let known = Known::new(snapshot, of)?;
    let step = asked.step.unwrap_or(0.01);
    let steps = (asked.to - asked.from) / step;
    if !(steps >= 1.0 && step > 0.0) {
        return Err("a rod goes from one l to a larger one in steps above 0".into());
    }
    if steps > MOST_POINTS as f64 {
        return Err(format!("a rod has at most {MOST_POINTS} points"));
    }
    let l = (0..=(steps + 1.0e-9) as usize).map(|i| asked.from + i as f64 * step);
    let l: Vec<f64> = l.collect();
    let (count, told) = known.count(asked.layers)?;
    let [h, k] = asked.hk.map(f64::from);
    let points: Vec<[f64; 3]> = l.iter().map(|l| [h, k, *l]).collect();
    let metric = reciprocal(known.cell)?;
    let q = points.iter().map(|hkl| product(&metric, *hkl, *hkl).sqrt());
    Ok(Along {
        revision: known.snapshot.revision,
        hk: asked.hk,
        told,
        q: q.collect(),
        intensity: known.intensities(&count, &points)?,
        phase: known.phase,
        l,
    })
}

fn product(metric: &[[f64; 3]; 3], one: [f64; 3], two: [f64; 3]) -> f64 {
    let rows = metric.iter().zip(one);
    rows.map(|(row, own)| own * row.iter().zip(two).map(|(m, two)| m * two).sum::<f64>())
        .sum()
}

impl Along {
    pub fn title(&self) -> String {
        let [h, k] = self.hk;
        format!("rod {h} {k} l of {}, a stack {}", self.phase, self.told)
    }

    pub fn file(&self, path: &Path) -> String {
        let header = ["l", "1/d", "|F|^2 per layer"];
        crate::io::table_for(path, &header, &[&self.l, &self.q, &self.intensity])
    }

    pub fn text(&self) -> String {
        format!("{}\n{}", self.title(), self.file(Path::new("rod.txt")))
    }

    /// At most `most` points, those between left out alike.
    pub fn shown(&self, most: usize) -> Value {
        let every = self.l.len().div_ceil(most.max(1));
        let some = |all: &[f64]| all.iter().copied().step_by(every).collect::<Vec<_>>();
        json!({ "revision": self.revision, "phase": self.phase, "hk": self.hk,
            "stack": self.told, "points": self.l.len(), "one_of": every, "l": some(&self.l),
            "inverse_d": some(&self.q), "intensity": some(&self.intensity) })
    }
}

/// A plane of reciprocal space through c*, which points up, with the origin in the middle.
#[derive(Clone, Debug, PartialEq)]
pub struct Picture {
    pub revision: u64,
    pub phase: String,
    pub net: Net,
    pub told: String,
    pub size: usize,
    /// 1/d (Å⁻¹) from the middle to an edge.
    pub reach: f64,
    /// By row from the top; 1 is the strongest point apart from the beam.
    pub values: Vec<f64>,
    pub brightness: f64,
    pub decades: f64,
}

pub fn image(snapshot: &Arc<Snapshot>, of: &Of, asked: &Image) -> Result<Picture, String> {
    let known = Known::new(snapshot, of)?;
    let to = asked.to.unwrap_or(5.0);
    let size = asked.size.unwrap_or(512);
    let width = asked.width.unwrap_or(0.01);
    let brightness = asked.brightness.unwrap_or(1.0);
    let decades = asked.decades.unwrap_or(4.0);
    if !(to > 0.0 && to <= 100.0) {
        return Err("a picture goes to an l above 0, at most 100".into());
    }
    if !(16..=MOST_PIXELS).contains(&size) {
        return Err(format!(
            "a picture has 16 to {MOST_PIXELS} pixels along an edge"
        ));
    }
    if !(brightness > 0.0 && brightness.is_finite() && (0.0..=20.0).contains(&decades)) {
        return Err("the brightness has to be above 0 and the decades from 0 to 20".into());
    }
    let metric = reciprocal(known.cell)?;
    let up = metric[2][2].sqrt();
    let reach = to * up;
    let pixel = 2.0 * reach / size as f64;
    // A spot narrower than a pixel would fall between two.
    let sigma = width.max(pixel) / (8.0 * 2.0_f64.ln()).sqrt();
    if !(width > 0.0 && sigma < reach) {
        return Err("a spot has a width above 0 and below the width of the picture".into());
    }
    let (count, told) = known.count(asked.layers)?;
    let layers = match &count {
        StackCount::Infinite => LAYERS,
        StackCount::Exactly(count) => f64::from(*count),
        StackCount::Mean(mean) => *mean,
        StackCount::Layers(names) => names.len() as f64,
        StackCount::Transitions(steps) => steps.len() as f64 + 1.0,
    };
    let [h, k] = asked.net.step().map(f64::from);
    let across = [h, k, 0.0];
    let rise = product(&metric, across, [0.0, 0.0, 1.0]) / up;
    let apart = (product(&metric, across, across) - rise * rise).sqrt();
    let far = 4.0 * sigma;
    let flank = known.stack.width.map_or(0.0, |widths| {
        let share = (h / (known.cell[0] * apart)).powi(2);
        let [along, across] = widths.map(|own| (std::f64::consts::PI * own).powi(2));
        (share * along + (1.0 - share) * across).sqrt().recip()
    });
    let wide = far + FLANKS * flank;
    let rods = ((reach + wide) / apart) as i32;
    // The sum over points adds the pairs of layers 1/step apart: none in a stack of one length,
    // 0.1 % of them where the lengths fall off about their mean.
    let sharp = match count {
        StackCount::Infinite | StackCount::Mean(_) => 0.15,
        _ => 0.5,
    };
    let step = (sharp / layers).min(sigma / (1.5 * up));
    let half = ((reach + far) / up / step).ceil();
    let work = (2.0 * half + 1.0) * f64::from(2 * rods + 1);
    let given = matches!(count, StackCount::Layers(_) | StackCount::Transitions(_));
    if work * if given { layers } else { 100.0 } > MOST_WORK {
        return Err(
            "this picture takes too long: take a smaller l, wider spots or fewer layers".into(),
        );
    }
    let half = half as i64;
    let numbers: Vec<i32> = (-rods..=rods).collect();
    let mut points = Vec::new();
    for n in &numbers {
        let [h, k] = [h, k].map(|own| own * f64::from(*n));
        let middle = -f64::from(*n) * rise / up;
        points.extend((-half..=half).map(|i| [h, k, middle + i as f64 * step]));
    }
    let found = known.intensities(&count, &points)?;
    let samples = 2 * half as usize + 1;
    let place = |i: usize| (i as f64 + 0.5) * pixel - reach;
    let bell = |off: f64| (-0.5 * (off / sigma).powi(2)).exp();
    let spot = |off: f64| match flank {
        0.0 => bell(off),
        _ => widened(off, sigma, flank),
    };
    let mut values = vec![0.0; size * size];
    let mut strongest = 0.0_f64;
    for (n, along) in numbers.iter().zip(found.chunks(samples)) {
        let x = f64::from(*n) * apart;
        let columns = (0..size).filter(|i| (place(*i) - x).abs() <= wide);
        let columns: Vec<(usize, f64)> = columns.map(|i| (i, spot(place(i) - x))).collect();
        for row in 0..size {
            let y = -place(row);
            let ends = [y - far, y + far].map(|y| y / (up * step) + half as f64);
            let first = ends[0].ceil().max(0.0) as usize;
            let last = (ends[1].floor().max(0.0) as usize).min(samples - 1);
            let mut sum = 0.0;
            let mut without_beam = 0.0;
            for (i, own) in along.iter().enumerate().take(last + 1).skip(first) {
                let l = (i as f64 - half as f64) * step;
                let part = own * bell(l * up - y) * step;
                sum += part;
                if *n != 0 || l.abs() > 0.5 {
                    without_beam += part;
                }
            }
            for (column, share) in &columns {
                values[row * size + column] += share * sum;
                strongest = strongest.max(share * without_beam);
            }
        }
    }
    if strongest <= 0.0 {
        return Err("the picture has nothing but the beam: take a larger l".into());
    }
    values.iter_mut().for_each(|own| *own /= strongest);
    Ok(Picture {
        revision: known.snapshot.revision,
        phase: known.phase,
        net: asked.net,
        told,
        size,
        reach,
        values,
        brightness,
        decades,
    })
}

/// A Gaussian spot over the section of a rod of layers of finite width, (1 + x²/w²)^(−3/2), whose
/// integral is x / (2 √(x² + w²)) as a share of the whole.
fn widened(off: f64, sigma: f64, width: f64) -> f64 {
    const CELLS: i32 = 80;
    let step = 4.5 * sigma / f64::from(CELLS);
    let below = |x: f64| 0.5 * x / x.hypot(width);
    let cells = (-CELLS..=CELLS).map(|i| {
        let [own, x] = [f64::from(i) * step, off + f64::from(i) * step];
        let share = below(x + 0.5 * step) - below(x - 0.5 * step);
        (-0.5 * (own / sigma).powi(2)).exp() * share
    });
    cells.sum()
}

impl Picture {
    pub fn title(&self) -> String {
        let scale = match self.decades {
            0.0 => "linear".into(),
            decades => format!("{decades} decades"),
        };
        format!(
            "{} of {}, a stack {}, to {:.3} Å⁻¹, {scale}",
            self.net.word(),
            self.phase,
            self.told,
            self.reach
        )
    }

    /// From 0 for black to 1 for white, by row from the top.
    pub fn grey(&self) -> impl Iterator<Item = f64> + '_ {
        self.values.iter().map(|own| {
            let own = own * self.brightness;
            let grey = match self.decades {
                0.0 => own,
                decades => 1.0 + own.max(1.0e-30).log10() / decades,
            };
            grey.clamp(0.0, 1.0)
        })
    }

    pub fn png(&self) -> Result<Vec<u8>, String> {
        encoded(&self.pixels()?, Format::Png)
    }

    fn pixels(&self) -> Result<Pixmap, String> {
        let edge = self.size as u32;
        let mut pixels = Pixmap::new(edge, edge).ok_or("no picture of this size")?;
        for (pixel, grey) in pixels.pixels_mut().iter_mut().zip(self.grey()) {
            let own = (255.0 * grey).round() as u8;
            *pixel = PremultipliedColorU8::from_rgba(own, own, own, 255).ok_or("no colour")?;
        }
        Ok(pixels)
    }

    /// The intensities as numbers, a line for each row from the top.
    fn numbers(&self) -> String {
        let mut text = format!("# {}\n", self.title());
        for row in self.values.chunks(self.size) {
            let row: Vec<String> = row.iter().map(|own| format!("{own:.4e}")).collect();
            let _ = writeln!(text, "{}", row.join(" "));
        }
        text
    }

    /// A picture, or the numbers, by the ending of the name.
    pub fn file(&self, path: &Path) -> Result<Vec<u8>, String> {
        let ending = path.extension().and_then(|own| own.to_str());
        match ending.map(str::to_ascii_lowercase).as_deref() {
            Some("png" | "bmp") => encoded(&self.pixels()?, Format::of(path)?),
            Some("txt" | "dat") => Ok(self.numbers().into_bytes()),
            _ => {
                Err("the picture is written as .png or .bmp, or as numbers in .txt or .dat".into())
            }
        }
    }

    pub fn shown(&self) -> Value {
        json!({ "revision": self.revision, "phase": self.phase, "plane": self.net.word(),
            "stack": self.told, "pixels": self.size, "inverse_d_at_edge": self.reach })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_piece_is_read() {
        let own = piece("11-20: A C").unwrap();
        assert_eq!((own.from, own.to), (11, 20));
        assert_eq!(own.layers, ["A", "C"]);
        assert_eq!(piece("4: B").unwrap().to, 4);
        assert!(piece("A C").is_err());
    }

    #[test]
    fn reciprocal_axes_are_those_of_the_cell() {
        let metric = reciprocal([2.0, 2.0, 5.0, 90.0, 90.0, 120.0]).unwrap();
        let close = |a: f64, b: f64| assert!((a - b).abs() < 1.0e-12, "{a} for {b}");
        close(metric[0][0], 1.0 / 3.0);
        close(metric[0][1], 1.0 / 6.0);
        close(metric[2][2], 0.04);
        close(
            product(&metric, [1.0, 0.0, 2.0], [1.0, 0.0, 2.0]),
            1.0 / 3.0 + 0.16,
        );
        // d* of a monoclinic cell: 1/(a sin β)
        let metric = reciprocal([4.0, 5.0, 6.0, 90.0, 100.0, 90.0]).unwrap();
        close(metric[0][0].sqrt(), 0.25 / 100.0_f64.to_radians().sin());
        close(
            metric[0][2],
            -(100.0_f64.to_radians().cos()) / 24.0 / 100.0_f64.to_radians().sin().powi(2),
        );
    }
}
