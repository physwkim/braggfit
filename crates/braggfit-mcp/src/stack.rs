//! Pictures of many patterns at once: one behind the other, as a surface, or from above.

use std::path::PathBuf;

use braggfit_project::XAxis;
use braggfit_project::combine::{Combination, How, Scaling};
use braggfit_project::stack::{Layer, Stack};
use rmcp::schemars::{self, JsonSchema};
use serde::Deserialize;

use crate::plot::{Canvas, Face, Format, Scale, Shape, number, ticks};

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
pub enum Form {
    /// Lines one behind the other.
    #[default]
    Stacked,
    Surface,
    /// From above, with the intensity as colour.
    Contour,
}

impl Form {
    pub const ALL: [(Self, &str); 3] = [
        (Self::Stacked, "Stacked"),
        (Self::Surface, "Surface"),
        (Self::Contour, "Contour"),
    ];
}

/// What is asked of the picture of a series.
#[derive(Clone, Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct PlotSeries {
    /// Two or more, or one NXazint1d file with several frames.
    pub files: Vec<PathBuf>,
    /// Of files with more than one frame: all (if left out), 3, 2 to 9 or 1 to 500 by 10.
    pub frames: Option<String>,
    #[serde(default)]
    pub look: Look,
    /// For values that the files do not say, one for each pattern in their order.
    pub x_axis: Option<ValuesOfFiles>,
    /// In pixels, 480 to 3000.
    pub width: Option<u32>,
    /// In pixels, 400 to 3000.
    pub height: Option<u32>,
    /// A file to write it to, .png, .bmp, .svg, .eps or .ps, instead of seeing it.
    pub path: Option<PathBuf>,
}

/// What is put together.
#[derive(Clone, Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct CombinePatterns {
    /// Two or more, or one NXazint1d file with several frames. A difference is of two patterns.
    pub files: Vec<PathBuf>,
    /// Of files with more than one frame: all (if left out), 3, 2 to 9 or 1 to 500 by 10.
    pub frames: Option<String>,
    pub how: HowToCombine,
    /// What each pattern is multiplied by first, in their order, such as the ratio of the counting
    /// times; 1 if left out.
    #[serde(default)]
    pub factors: Vec<f64>,
    /// Instead of factors: the counts of the beam monitor of each pattern, in their order. All are
    /// scaled to the same count.
    #[serde(default)]
    pub monitors: Vec<f64>,
    /// The monitor count they are scaled to; the mean of all if left out.
    pub monitor_to: Option<f64>,
    /// The new data file: sum.h5 keeps what NXazint1d files say besides the points, such as the
    /// wavelength; sum.xye is text.
    pub path: PathBuf,
}

#[derive(Clone, Copy, Debug, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
pub enum HowToCombine {
    Sum,
    Mean,
    Difference,
}

impl CombinePatterns {
    pub fn combination(&self, files: Vec<PathBuf>) -> Result<Combination, String> {
        let scaling = match (&self.factors[..], &self.monitors[..], self.monitor_to) {
            (factors, [], None) => Scaling::Factors(factors.to_vec()),
            (_, [], Some(_)) => return Err("monitor_to needs the monitors".into()),
            ([], counts, to) => Scaling::Monitors {
                counts: counts.to_vec(),
                to,
            },
            _ => return Err("give the factors or the monitors, not both".into()),
        };
        Ok(Combination {
            files,
            frames: self.frames.as_deref().map(str::parse).transpose()?,
            how: match self.how {
                HowToCombine::Sum => How::Sum,
                HowToCombine::Mean => How::Mean,
                HowToCombine::Difference => How::Difference,
            },
            scaling,
        })
    }
}

#[derive(Clone, Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ValuesOfFiles {
    /// Such as "temperature".
    pub name: String,
    /// Such as "K".
    pub unit: Option<String>,
    /// One for each file, or for each chosen frame, in their order.
    pub values: Vec<f64>,
}

impl From<ValuesOfFiles> for XAxis {
    fn from(own: ValuesOfFiles) -> Self {
        Self {
            name: own.name,
            unit: own.unit,
            values: own.values,
        }
    }
}

/// How the patterns are looked at.
#[derive(Clone, Debug, PartialEq, Deserialize, JsonSchema)]
#[serde(default, deny_unknown_fields)]
pub struct Look {
    pub form: Form,
    /// Lowest 2θ in degrees, time of flight or energy.
    pub min: Option<f64>,
    pub max: Option<f64>,
    /// Square roots of the intensities, to see weak peaks beside strong ones.
    pub square_root: bool,
    /// The lowest and the highest intensity; those of the patterns if left out.
    pub intensities: Option<[f64; 2]>,
    /// The name of a quantity by whose values the patterns are placed, such as sample/temperature
    /// or that of `x_axis`; their numbers if left out.
    pub against: Option<String>,
    /// Of stacked and surface: how far the picture is turned about the vertical, in degrees.
    pub turn: f64,
    /// Of stacked and surface: from how high one looks, 0 to 90 degrees.
    pub tilt: f64,
}

impl Default for Look {
    fn default() -> Self {
        Self {
            form: Form::default(),
            min: None,
            max: None,
            square_root: false,
            intensities: None,
            against: None,
            turn: 25.0,
            tilt: 35.0,
        }
    }
}

/// The colours of a picture.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Paper {
    pub ink: [u8; 3],
    pub muted: [u8; 3],
    pub axis: [u8; 3],
    pub surface: [u8; 3],
    pub line: [u8; 3],
    /// From the lowest to the highest intensity.
    pub ramp: [[u8; 3]; 4],
}

impl Paper {
    pub const LIGHT: Self = Self {
        ink: [0x19, 0x19, 0x19],
        muted: [0x66, 0x66, 0x66],
        axis: [0xc2, 0xc2, 0xc2],
        surface: [0xff, 0xff, 0xff],
        line: [0x25, 0x7d, 0xe0],
        ramp: [
            [0xee, 0xf4, 0xfc],
            [0x8d, 0xbb, 0xf0],
            [0x25, 0x7d, 0xe0],
            [0x08, 0x2a, 0x5c],
        ],
    };
    pub const DARK: Self = Self {
        ink: [0xef, 0xef, 0xef],
        muted: [0x9c, 0x9c, 0x9c],
        axis: [0x55, 0x55, 0x55],
        surface: [0x19, 0x19, 0x19],
        line: [0x33, 0x8c, 0xed],
        ramp: [
            [0x20, 0x28, 0x33],
            [0x1f, 0x57, 0x98],
            [0x4d, 0x9f, 0xf5],
            [0xe4, 0xf1, 0xff],
        ],
    };

    /// Of an intensity between the ends of the axis, in steps as between contour lines.
    pub(crate) fn shade(&self, share: f64) -> [u8; 3] {
        let step = (share.clamp(0.0, 1.0) * STEPS).floor().min(STEPS - 1.0);
        let along = step / (STEPS - 1.0) * (self.ramp.len() - 1) as f64;
        let before = (along as usize).min(self.ramp.len() - 2);
        let part = along - before as f64;
        let [low, high] = [self.ramp[before], self.ramp[before + 1]];
        std::array::from_fn(|i| {
            (f64::from(low[i]) * (1.0 - part) + f64::from(high[i]) * part).round() as u8
        })
    }
}

const STEPS: f64 = 24.0;
/// The patterns and the points along them that are drawn at most.
const ROWS: usize = 300;
const COLUMNS: usize = 700;
const SURFACE: usize = 350;

struct Row {
    /// Its place among the patterns.
    at: f64,
    /// Lowest and highest of each column, as they are drawn.
    heights: Vec<[f64; 2]>,
}

/// What is drawn of a stack.
struct Drawn {
    /// The ends of the columns.
    edges: Vec<f64>,
    middles: Vec<f64>,
    rows: Vec<Row>,
    heights: [f64; 2],
    /// Ends of the axis along the patterns, and its title.
    along: [f64; 2],
    title: String,
}

fn root(value: f64, square_root: bool) -> f64 {
    match square_root {
        true => value.signum() * value.abs().sqrt(),
        false => value,
    }
}

impl Drawn {
    fn of(stack: &Stack, look: &Look) -> Result<Self, String> {
        let [from, to] = [look.min.unwrap_or(f64::MIN), look.max.unwrap_or(f64::MAX)];
        let x = &stack.two_theta;
        let first = x.partition_point(|x| *x < from);
        let last = x.partition_point(|x| *x <= to);
        if last < first + 2 {
            return Err("fewer than two points in this range".into());
        }
        let x = &x[first..last];
        let columns = match look.form {
            Form::Surface => SURFACE,
            _ => COLUMNS,
        };
        let together = x.len().div_ceil(columns);
        let middles: Vec<f64> = x
            .chunks(together)
            .map(|own| 0.5 * (own[0] + own[own.len() - 1]))
            .collect();
        let mut edges = vec![x[0]];
        edges.extend(middles.windows(2).map(|two| 0.5 * (two[0] + two[1])));
        edges.push(x[x.len() - 1]);

        let places = places(stack, look)?;
        let every = stack.layers.len().div_ceil(ROWS);
        let mut rows = Vec::new();
        for (index, layer) in stack.layers.iter().enumerate().step_by(every) {
            let ends = |own: &[f64]| {
                let own = own.iter().filter(|value| value.is_finite());
                own.fold([f64::NAN; 2], |[low, high], value| {
                    let value = root(*value, look.square_root);
                    [low.min(value), high.max(value)]
                })
            };
            rows.push(Row {
                at: places[index],
                heights: layer.intensity[first..last]
                    .chunks(together)
                    .map(ends)
                    .collect(),
            });
        }
        rows.sort_by(|a, b| a.at.total_cmp(&b.at));
        let all = rows.iter().flat_map(|row| &row.heights);
        let own = all.fold([f64::NAN; 2], |[low, high], [least, most]| {
            [low.min(*least), high.max(*most)]
        });
        let [low, high] = match look.intensities {
            None => own,
            Some([low, high]) if low < high => [low, high].map(|v| root(v, look.square_root)),
            Some([low, high]) => {
                return Err(format!("intensities from {low} to {high} are no range"));
            }
        };
        if !(low.is_finite() && high.is_finite()) {
            return Err("the patterns have no intensities in this range".into());
        }
        // Zero is in the picture when it is near, so that heights can be compared.
        let low = match look.intensities {
            None if low > 0.0 && low < 0.5 * high => 0.0,
            _ => low,
        };
        let along = [rows[0].at, rows[rows.len() - 1].at];
        if along[0] == along[1] {
            let name = look.against.as_deref().unwrap_or_default();
            return Err(format!("{name} is the same for all patterns"));
        }
        Ok(Self {
            edges,
            middles,
            rows,
            heights: [low, high.max(low + 1e-9)],
            along,
            title: look.against.clone().unwrap_or_else(|| "pattern".into()),
        })
    }

    fn share(&self, height: f64) -> f64 {
        let [low, high] = self.heights;
        ((height - low) / (high - low)).clamp(0.0, 1.0)
    }
}

/// The box around the patterns, seen from a side.
struct Seen {
    turn: [f64; 2],
    tilt: [f64; 2],
    height: f64,
    scale: f64,
    middle: [f64; 2],
    x: [f64; 2],
    along: [f64; 2],
}

/// Along the points and along the patterns.
const SIDES: [f64; 2] = [1.0, 0.75];
/// The height of the box is what the picture has room for, between these.
const HEIGHT: [f64; 2] = [0.4, 0.9];

impl Seen {
    fn new(drawn: &Drawn, look: &Look, area: [f32; 4]) -> Self {
        let turn = look.turn.to_radians();
        let tilt = look.tilt.clamp(0.0, 90.0).to_radians();
        let mut own = Self {
            turn: [turn.cos(), turn.sin()],
            tilt: [tilt.cos(), tilt.sin()],
            height: 0.0,
            scale: 1.0,
            middle: [0.0; 2],
            x: [drawn.edges[0], drawn.edges[drawn.edges.len() - 1]],
            along: drawn.along,
        };
        let [left, top, right, bottom] = area.map(f64::from);
        let (low, high) = own.reach();
        let free = (bottom - top) * (high[0] - low[0]) / (right - left) - (high[1] - low[1]);
        own.height = (free / own.tilt[0].max(0.01)).clamp(HEIGHT[0], HEIGHT[1]);
        let (low, high) = own.reach();
        own.scale = ((right - left) / (high[0] - low[0])).min((bottom - top) / (high[1] - low[1]));
        own.middle = [
            0.5 * (left + right) - 0.5 * (low[0] + high[0]) * own.scale,
            0.5 * (top + bottom) - 0.5 * (low[1] + high[1]) * own.scale,
        ];
        own
    }

    /// The ends of the box in the picture.
    fn reach(&self) -> ([f64; 2], [f64; 2]) {
        let (mut low, mut high) = ([f64::MAX; 2], [f64::MIN; 2]);
        for corner in 0..8 {
            let share = |bit: usize| f64::from(u8::from(corner & bit != 0));
            let (x, y) = self.flat([share(1), share(2), share(4)]);
            for (i, value) in [f64::from(x), f64::from(y)].into_iter().enumerate() {
                (low[i], high[i]) = (low[i].min(value), high[i].max(value));
            }
        }
        (low, high)
    }

    /// Of a point in shares of the box.
    fn flat(&self, [u, v, w]: [f64; 3]) -> (f32, f32) {
        let [a, b, c] = [(u - 0.5) * SIDES[0], (v - 0.5) * SIDES[1], w * self.height];
        let right = a * self.turn[0] - b * self.turn[1];
        let away = a * self.turn[1] + b * self.turn[0];
        let up = c * self.tilt[0] + away * self.tilt[1];
        (
            (self.middle[0] + right * self.scale) as f32,
            (self.middle[1] - up * self.scale) as f32,
        )
    }

    fn u(&self, x: f64) -> f64 {
        (x - self.x[0]) / (self.x[1] - self.x[0])
    }

    fn v(&self, at: f64) -> f64 {
        (at - self.along[0]) / (self.along[1] - self.along[0])
    }
}

/// Room for numbers and titles on each side.
const EDGE: f32 = 78.0;

/// Shapes of a picture of `size` pixels.
pub fn shapes(
    stack: &Stack,
    look: &Look,
    paper: &Paper,
    axis: &str,
    size: [f32; 2],
) -> Result<Vec<Shape>, String> {
    let drawn = Drawn::of(stack, look)?;
    let mut canvas = Canvas::new((size[0].ceil() as u32, size[1].ceil() as u32))?;
    match look.form {
        Form::Contour => above(&mut canvas, &drawn, look, paper, axis, size),
        _ => solid(&mut canvas, &drawn, look, paper, axis, size),
    }
    Ok(canvas.shapes)
}

/// Where the points and the patterns lie in a contour picture of `size` pixels.
#[must_use]
pub fn plane([width, height]: [f32; 2]) -> [[f32; 2]; 2] {
    [[EDGE + 14.0, 34.0], [width - 96.0, height - 56.0]]
}

/// The pattern nearest to a place on the axis along the patterns, and its intensity at `x`.
#[must_use]
pub fn under(stack: &Stack, look: &Look, x: f64, along: f64) -> Option<(usize, f64, f64)> {
    let places = places(stack, look).ok()?;
    let far = |at: &f64| (at - along).abs();
    let (index, _) = places
        .iter()
        .enumerate()
        .min_by(|a, b| far(a.1).total_cmp(&far(b.1)))?;
    let after = stack.two_theta.partition_point(|own| *own < x);
    let near = [after.checked_sub(1), Some(after)].into_iter().flatten();
    let near = near.filter(|i| *i < stack.two_theta.len());
    let point = near.min_by(|a, b| {
        let far = |i: usize| (stack.two_theta[i] - x).abs();
        far(*a).total_cmp(&far(*b))
    })?;
    Some((
        index,
        stack.two_theta[point],
        stack.layers[index].intensity[point],
    ))
}

/// Of each pattern on the axis along them.
fn places(stack: &Stack, look: &Look) -> Result<Vec<f64>, String> {
    let Some(name) = &look.against else {
        return Ok((1..=stack.layers.len())
            .map(|number| number as f64)
            .collect());
    };
    let of = |layer: &Layer| {
        let mut values = layer.values.iter();
        let found = values.find(|(own, _)| own.name == *name || own.to_string() == *name);
        found.map(|(_, value)| *value).filter(|own| own.is_finite())
    };
    let all: Option<Vec<f64>> = stack.layers.iter().map(of).collect();
    all.ok_or_else(|| {
        let known: Vec<String> = stack.quantities().iter().map(|q| q.to_string()).collect();
        match known.is_empty() {
            true => format!("the patterns have no value of {name}, nor of anything"),
            false => format!(
                "not all patterns have a value of {name}; they have {}",
                known.join(", ")
            ),
        }
    })
}

/// The ends of the two axes of a contour picture.
pub fn ends(stack: &Stack, look: &Look) -> Result<[[f64; 2]; 2], String> {
    let drawn = Drawn::of(stack, look)?;
    let bands = bands(&drawn.rows);
    let edges = &drawn.edges;
    Ok([
        [edges[0], edges[edges.len() - 1]],
        [bands[0], bands[bands.len() - 1]],
    ])
}

/// Each pattern reaches half the way to its neighbours.
fn bands(rows: &[Row]) -> Vec<f64> {
    let last = rows.len() - 1;
    let mut bands = vec![rows[0].at - 0.5 * (rows[1].at - rows[0].at)];
    bands.extend(rows.windows(2).map(|two| 0.5 * (two[0].at + two[1].at)));
    bands.push(rows[last].at + 0.5 * (rows[last].at - rows[last - 1].at));
    bands
}

fn above(
    canvas: &mut Canvas<'_>,
    drawn: &Drawn,
    look: &Look,
    paper: &Paper,
    axis: &str,
    size: [f32; 2],
) {
    let [[left, top], [right, bottom]] = plane(size);
    let x = Scale {
        values: [drawn.edges[0], drawn.edges[drawn.edges.len() - 1]],
        pixels: [left, right],
    };
    let bands = bands(&drawn.rows);
    let y = Scale {
        values: [bands[0], bands[bands.len() - 1]],
        pixels: [bottom, top],
    };
    let mut cells = Vec::new();
    for (row, band) in drawn.rows.iter().zip(bands.windows(2)) {
        let [low, high] = [y.at(band[0]), y.at(band[1])];
        let color = |[_, height]: &[f64; 2]| {
            (height.is_finite()).then(|| paper.shade(drawn.share(*height)))
        };
        let mut from = 0;
        for next in 1..=row.heights.len() {
            let own = color(&row.heights[from]);
            if next < row.heights.len() && color(&row.heights[next]) == own {
                continue;
            }
            if let Some(color) = own {
                let [a, b] = [x.at(drawn.edges[from]), x.at(drawn.edges[next])];
                cells.push(Face {
                    corners: [(a, low), (b, low), (b, high), (a, high)],
                    color,
                });
            }
            from = next;
        }
    }
    canvas.shapes.push(Shape::Faces(cells));
    let frame = [
        (left, top),
        (right, top),
        (right, bottom),
        (left, bottom),
        (left, top),
    ];
    canvas.line(frame, paper.axis, 1.0);
    let count = |pixels: f32| f64::from(pixels / 90.0).max(2.0);
    let (values, decimals) = ticks(x.values[0], x.values[1], count(right - left));
    for value in values {
        let at = x.at(value);
        canvas.line([(at, bottom), (at, bottom + 5.0)], paper.axis, 1.0);
        canvas.text_middle(&number(value, decimals), at, bottom + 20.0, paper.muted);
    }
    for (at, text) in along(drawn, y.values, count(bottom - top)) {
        let at = y.at(at);
        canvas.line([(left - 5.0, at), (left, at)], paper.axis, 1.0);
        canvas.text_right(&text, left - 9.0, at + 5.0, paper.muted);
    }
    canvas.text_middle(axis, 0.5 * (left + right), bottom + 44.0, paper.ink);
    canvas.text(&drawn.title, 12.0, top - 14.0, paper.ink);

    let [from, to] = [right + 18.0, right + 32.0];
    let scale = Scale {
        values: drawn.heights,
        pixels: [bottom, top],
    };
    let step = (bottom - top) / STEPS as f32;
    let steps = 0..STEPS as usize;
    let bar = steps.map(|i| {
        let low = bottom - step * i as f32;
        let corners = [(from, low), (to, low), (to, low - step), (from, low - step)];
        Face {
            corners,
            color: paper.shade((i as f64 + 0.5) / STEPS),
        }
    });
    canvas.shapes.push(Shape::Faces(bar.collect()));
    for (at, text) in upward(drawn, look, count(bottom - top)) {
        let at = scale.at(at);
        canvas.line([(to, at), (to + 4.0, at)], paper.axis, 1.0);
        canvas.text(&text, to + 7.0, at + 5.0, paper.muted);
    }
}

/// Marks of the axis along the patterns; they are whole where these are counted.
fn along(drawn: &Drawn, [low, high]: [f64; 2], count: f64) -> Vec<(f64, String)> {
    let (values, decimals) = ticks(low, high, count);
    let is_count = drawn.title == "pattern";
    let values = values
        .into_iter()
        .filter(|value| !is_count || value.fract() == 0.0);
    let text = |value| (value, number(value, if is_count { 0 } else { decimals }));
    values.map(text).collect()
}

/// Marks of the intensity, at the height at which it is drawn.
fn upward(drawn: &Drawn, look: &Look, count: f64) -> Vec<(f64, String)> {
    let back = |height: f64| match look.square_root {
        true => height.signum() * height * height,
        false => height,
    };
    let (values, decimals) = ticks(drawn.heights[0], drawn.heights[1], count);
    let mark = |height| (height, number(back(height), decimals));
    values.into_iter().map(mark).collect()
}

fn solid(
    canvas: &mut Canvas<'_>,
    drawn: &Drawn,
    look: &Look,
    paper: &Paper,
    axis: &str,
    [width, height]: [f32; 2],
) {
    let seen = Seen::new(
        drawn,
        look,
        [EDGE + 20.0, 24.0, width - EDGE, height - EDGE],
    );
    let floor = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0], [0.0, 0.0]];
    canvas.line(floor.map(|[u, v]| seen.flat([u, v, 0.0])), paper.axis, 1.0);
    // The sides that are nearer to the eye.
    let front = if seen.turn[0] >= 0.0 { 0.0 } else { 1.0 };
    let side = if seen.turn[1] >= 0.0 { 0.0 } else { 1.0 };
    let centre = seen.flat([0.5, 0.5, 0.0]);
    let outward = |[u, v]: [f64; 2]| {
        let at = seen.flat([u, v, 0.0]);
        let (x, y) = (at.0 - centre.0, at.1 - centre.1);
        let length = x.hypot(y).max(1.0);
        (x / length, (y / length).max(0.0))
    };
    let beside =
        |canvas: &mut Canvas<'_>, text: &str, at: (f32, f32), out: (f32, f32), by, color| {
            let half = 0.5 * canvas.width(text);
            let middle = at.0 + out.0 * (by + half);
            canvas.text_middle(text, middle, at.1 + out.1 * by + 5.0, color);
        };
    let out = outward([0.5, front]);
    let (values, decimals) = ticks(seen.x[0], seen.x[1], 6.0);
    for value in values {
        let at = seen.flat([seen.u(value), front, 0.0]);
        let end = (at.0 + 5.0 * out.0, at.1 + 5.0 * out.1);
        canvas.line([at, end], paper.axis, 1.0);
        let text = number(value, decimals);
        beside(canvas, &text, at, out, 16.0, paper.muted);
    }
    let at = seen.flat([0.5, front, 0.0]);
    beside(canvas, axis, at, out, 42.0, paper.ink);
    let out = outward([side, 0.5]);
    for (value, text) in along(drawn, drawn.along, 5.0) {
        let at = seen.flat([side, seen.v(value), 0.0]);
        let end = (at.0 + 5.0 * out.0, at.1 + 5.0 * out.1);
        canvas.line([at, end], paper.axis, 1.0);
        beside(canvas, &text, at, out, 12.0, paper.muted);
    }
    let at = seen.flat([side, 0.5, 0.0]);
    beside(canvas, &drawn.title, at, out, 42.0, paper.ink);

    match look.form {
        Form::Surface => surface(canvas, drawn, paper, &seen),
        _ => curtains(canvas, drawn, paper, &seen),
    }

    let corners = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
    let of = |[u, v]: [f64; 2]| seen.flat([u, v, 0.0]).0;
    let left = corners.into_iter().min_by(|a, b| of(*a).total_cmp(&of(*b)));
    let [u, v] = left.unwrap_or_default();
    // From straight above there is no height to see.
    if seen.tilt[0] < 0.05 {
        return;
    }
    canvas.line([0.0, 1.0].map(|w| seen.flat([u, v, w])), paper.axis, 1.0);
    for (height, text) in upward(drawn, look, 4.0) {
        let at = seen.flat([u, v, drawn.share(height)]);
        canvas.line([(at.0 - 5.0, at.1), at], paper.axis, 1.0);
        canvas.text_right(&text, at.0 - 9.0, at.1 + 5.0, paper.muted);
    }
}

/// From the far patterns to the near ones, each hiding what is behind it.
fn curtains(canvas: &mut Canvas<'_>, drawn: &Drawn, paper: &Paper, seen: &Seen) {
    let mut rows: Vec<&Row> = drawn.rows.iter().collect();
    if seen.turn[0] >= 0.0 {
        rows.reverse();
    }
    for row in rows {
        let v = seen.v(row.at);
        let columns = drawn.middles.iter().zip(&row.heights);
        let points = columns.flat_map(|(x, [low, high])| {
            let u = seen.u(*x);
            // Both ends of what is drawn as one column.
            let second = (low != high).then_some(*high);
            let heights = [Some(*low), second].into_iter().flatten();
            heights.map(move |height| (u, height))
        });
        let points: Vec<(f64, f64)> = points.collect();
        for run in points.split(|(_, height)| !height.is_finite()) {
            let top = |(u, height): &(f64, f64)| seen.flat([*u, v, drawn.share(*height)]);
            let foot = |(u, _): &(f64, f64)| seen.flat([*u, v, 0.0]);
            let under = run.windows(2).map(|two| {
                let corners = [foot(&two[0]), foot(&two[1]), top(&two[1]), top(&two[0])];
                Face {
                    corners,
                    color: paper.surface,
                }
            });
            canvas.shapes.push(Shape::Faces(under.collect()));
            canvas.line(run.iter().map(top), paper.line, 1.2);
        }
    }
}

fn surface(canvas: &mut Canvas<'_>, drawn: &Drawn, paper: &Paper, seen: &Seen) {
    let mut across: Vec<usize> = (1..drawn.middles.len()).collect();
    let mut back: Vec<usize> = (1..drawn.rows.len()).collect();
    if seen.turn[1] >= 0.0 {
        across.reverse();
    }
    if seen.turn[0] >= 0.0 {
        back.reverse();
    }
    let mut cells = Vec::new();
    for j in back {
        let rows = [&drawn.rows[j - 1], &drawn.rows[j]];
        for i in &across {
            let [a, b, c, d] = [(0, i - 1), (0, *i), (1, *i), (1, i - 1)]
                .map(|(row, column)| (row, column, rows[row].heights[column][1]));
            let corners = [a, b, c, d];
            if corners.iter().any(|(_, _, height)| !height.is_finite()) {
                continue;
            }
            let mean = corners.iter().map(|own| drawn.share(own.2)).sum::<f64>() / 4.0;
            let corners = corners.map(|(row, column, height)| {
                let u = seen.u(drawn.middles[column]);
                seen.flat([u, seen.v(rows[row].at), drawn.share(height)])
            });
            cells.push(Face {
                corners,
                color: paper.shade(mean),
            });
        }
    }
    canvas.shapes.push(Shape::Faces(cells));
}

/// What a picture shows, in words.
#[must_use]
pub fn words(stack: &Stack, look: &Look) -> String {
    let count = stack.layers.len();
    let mut text = format!("{count} patterns");
    if let Some(name) = &look.against {
        text += &format!(" against {name}");
    }
    let mut most = (f64::MIN, 0, 0);
    for (row, layer) in stack.layers.iter().enumerate() {
        for (point, value) in layer.intensity.iter().enumerate() {
            let x = stack.two_theta[point];
            let inside = look.min.is_none_or(|min| x >= min) && look.max.is_none_or(|max| x <= max);
            if inside && *value > most.0 {
                most = (*value, row, point);
            }
        }
    }
    let (height, row, point) = most;
    text += &format!(
        "; the highest intensity is {height:.1} at {:.4} in {}",
        stack.two_theta[point],
        stack.layers[row].item.short()
    );
    if stack.moved > 0 {
        text += &format!(
            "; {} of them had other points and were brought to those of the first one",
            stack.moved
        );
    }
    let every = count.div_ceil(ROWS);
    if every > 1 {
        text += &format!("; one in {every} is drawn");
    }
    text
}

pub fn picture(
    asked: &PlotSeries,
    axis: &str,
    format: Format,
) -> Result<(Vec<u8>, String), String> {
    let frames = asked.frames.as_deref().map(str::parse).transpose()?;
    let x_axis = asked.x_axis.clone().map(XAxis::from);
    let stack = Stack::read(&asked.files, frames, x_axis.as_ref())?;
    let mut look = asked.look.clone();
    if look.against.is_none() {
        look.against = x_axis.as_ref().map(XAxis::title);
    }
    let size = [
        asked.width.unwrap_or(1100).clamp(480, 3000),
        asked.height.unwrap_or(760).clamp(400, 3000),
    ];
    let shapes = shapes(
        &stack,
        &look,
        &Paper::LIGHT,
        axis,
        size.map(|side| side as f32),
    )?;
    let mut canvas = Canvas::new((size[0], size[1]))?;
    canvas.shapes = shapes;
    Ok((canvas.file(format)?, words(&stack, &look)))
}
