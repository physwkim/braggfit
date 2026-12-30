//! Points of the background as they are placed in a plot.

use crate::engine::{
    BackgroundSpec, EngineError, Hump, Interpolation, Member, Sides, State, background_part_at,
};
use crate::index::smooth::runs;
use crate::io::Pattern;

use crate::project::axis::Axis;
use crate::project::{Command, Snapshot};

/// What to do with the points of a background; a place is [position, intensity of the background].
#[derive(Clone, Debug, PartialEq)]
pub enum Pick {
    Add(Vec<[f64; 2]>),
    /// The point with this index, from 0.
    Move(usize, [f64; 2]),
    Remove(usize),
    /// These in the place of all that are there.
    Replace(Vec<[f64; 2]>),
}

/// How [`find`] looks for points of the background.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Find {
    pub from: Option<f64>,
    pub to: Option<f64>,
    /// How many parts of as many data points the range is divided into; each gives a point at most.
    pub points: usize,
    /// A part gives none where its lowest data stand above those of its neighbours by more than
    /// this share of the height of the pattern, as within a peak.
    pub threshold: f64,
}

impl Default for Find {
    fn default() -> Self {
        Self {
            from: None,
            to: None,
            points: 15,
            threshold: 0.02,
        }
    }
}

/// Fewer data points than this say nothing of the level of a part.
const LEAST: usize = 5;

/// How far point `k` stands above the line through those `apart` before and after it, or through
/// two on one side at an end.
fn above(points: &[[f64; 2]], k: usize, apart: usize) -> Option<f64> {
    let [a, b] = if k < apart {
        [k + apart, k + 2 * apart]
    } else if k + apart >= points.len() {
        [k - apart, k.checked_sub(2 * apart)?]
    } else {
        [k - apart, k + apart]
    };
    let ([x, y], [xa, ya], [xb, yb]) = (points[k], *points.get(a)?, *points.get(b)?);
    Some(y - ya - (yb - ya) * (x - xa) / (xb - xa))
}

/// Points [position, height] on the background of a pattern: the lowest stretch of the data in each
/// part of the range, outside the `excluded` regions.
pub fn find(data: &Pattern, excluded: &[[f64; 2]], how: Find) -> Result<Vec<[f64; 2]>, String> {
    if !(2..=100).contains(&how.points) {
        return Err("give from 2 to 100 points of the background".into());
    }
    if !(how.threshold > 0.0 && how.threshold <= 1.0) {
        return Err("the threshold is a share of the height, above 0 and up to 1".into());
    }
    let range = how.from.unwrap_or(f64::NEG_INFINITY)..=how.to.unwrap_or(f64::INFINITY);
    let used = |x: f64| range.contains(&x) && !excluded.iter().any(|r| r[0] <= x && x <= r[1]);
    let both = data.two_theta.iter().zip(&data.intensity);
    let (x, y): (Vec<f64>, Vec<f64>) = both.filter(|(x, _)| used(**x)).unzip();
    if x.len() < LEAST * how.points {
        return Err(format!(
            "{} points in the range are too few to find {} of the background: {LEAST} are needed \
             for each",
            x.len(),
            how.points
        ));
    }
    let runs = runs(&x);
    let mut found: Vec<[f64; 2]> = Vec::new();
    for part in 0..how.points {
        let [start, end] = [part, part + 1].map(|k| k * x.len() / how.points);
        let long = ((end - start) / 12).max(LEAST);
        let mut lowest: Option<[f64; 2]> = None;
        for run in &runs {
            let (start, end) = (start.max(run.start), end.min(run.end));
            for first in start..(end + 1).saturating_sub(long) {
                let mean = y[first..first + long].iter().sum::<f64>() / long as f64;
                if lowest.is_none_or(|[_, least]| mean < least) {
                    lowest = Some([x[first + long / 2], mean]);
                }
            }
        }
        found.extend(lowest);
    }
    let [least, most] = [f64::min, f64::max].map(|end| y.iter().copied().reduce(end));
    let least_told = how.threshold * most.zip(least).map_or(0.0, |(most, least)| most - least);
    // Over twice the distance a smooth curve bends off four times as far, and what is only as
    // broad as a part, a peak, no further.
    let on_peak = |points: &[[f64; 2]], k: usize| {
        let near = above(points, k, 1).filter(|near| *near > least_told)?;
        let is_sharp = above(points, k, 2).is_none_or(|far| near > 0.5 * far);
        is_sharp.then_some(near)
    };
    while found.len() > 2 {
        let worst = (0..found.len()).filter_map(|k| Some((k, on_peak(&found, k)?)));
        let Some((k, _)) = worst.max_by(|a, b| a.1.total_cmp(&b.1)) else {
            break;
        };
        found.remove(k);
    }
    if found.len() < 2 {
        return Err("there are fewer than two parts of the range with data side by side".into());
    }
    Ok(found)
}

struct Point {
    at: f64,
    height: f64,
    state: State,
}

struct Points<'a> {
    member: &'a Member,
    prefix: String,
    /// Its place among the parts of the background.
    part: Option<usize>,
    interpolation: Interpolation,
    points: Vec<Point>,
}

impl<'a> Points<'a> {
    fn of(snapshot: &'a Snapshot, pattern: &str) -> Result<Self, String> {
        let patterns = &snapshot.experiment.patterns;
        let member = patterns.iter().find(|member| member.name == pattern);
        let member = member.ok_or_else(|| format!("there is no pattern {pattern}"))?;
        let prefix = match patterns.len() {
            1 => "pattern/".to_owned(),
            _ => format!("{pattern}/"),
        };
        let mut found = Self {
            member,
            prefix,
            part: None,
            interpolation: Interpolation::Linear,
            points: Vec::new(),
        };
        for (index, part) in member.setup.background_parts.iter().enumerate() {
            if let Some(BackgroundSpec::Points {
                points,
                interpolation,
            }) = part.spec()
            {
                found.part = Some(index);
                found.interpolation = interpolation;
                for (index, [at, _]) in points.into_iter().enumerate() {
                    let name = found.name(index);
                    let param = snapshot.params.get(&name);
                    let param = param.ok_or_else(|| format!("there is no parameter {name}"))?;
                    found.points.push(Point {
                        at,
                        height: param.value,
                        state: param.state.clone(),
                    });
                }
                break;
            }
        }
        Ok(found)
    }

    fn name(&self, index: usize) -> String {
        format!("{}background/point{}", self.prefix, index + 1)
    }

    /// What the other parts of the background add at a position.
    fn others(&self, snapshot: &Snapshot, at: f64) -> Result<f64, String> {
        let parts = self.member.setup.background_parts.iter().enumerate();
        let others = parts.filter(|(index, _)| Some(*index) != self.part);
        let value = |name: &str| {
            let own = name.strip_prefix("pattern/").unwrap_or(name);
            let name = format!("{}{own}", self.prefix);
            let param = snapshot.params.get(&name);
            let param = param
                .ok_or_else(|| EngineError::Unsupported(format!("there is no parameter {name}")))?;
            Ok(param.value)
        };
        let mut sum = 0.0;
        for (index, _) in others {
            let own = background_part_at(&self.member.setup, index, at, value);
            sum += own.map_err(|error| error.to_string())?;
        }
        Ok(sum)
    }

    fn has_background(&self) -> Result<(), String> {
        match Axis::of(&self.member.setup) {
            Axis::Number => Err("a list of intensities has no background".into()),
            Axis::Distance => Err("G(r) has no background".into()),
            _ => Ok(()),
        }
    }

    /// Refuses where the curve would not pass through a placed point.
    fn check(&self, snapshot: &Snapshot) -> Result<(), String> {
        self.has_background()?;
        let setup = &self.member.setup;
        if setup.background_filter.is_some() {
            return Err(
                "the Fourier filter follows the data and not the points: take it out of the \
                 background first"
                    .into(),
            );
        }
        if self.part.is_some() && setup.background_terms > 0 {
            return Err(format!(
                "a polynomial of {} terms is added to the points: set its terms to 0 first",
                setup.background_terms
            ));
        }
        let own = format!("{}background/point", self.prefix);
        let tied = snapshot
            .params
            .iter()
            .find(|(_, param)| match &param.state {
                State::Tied(formula) => formula.to_string().contains(&own),
                _ => false,
            });
        match tied {
            // The numbers of the points change with their order.
            Some((name, _)) => Err(format!(
                "{name} is tied to a point of the background: untie it first"
            )),
            None => Ok(()),
        }
    }
}

/// The points of the background of a pattern, [position, height], where its curve passes through
/// them now; none without such points.
pub fn points(snapshot: &Snapshot, pattern: &str) -> Result<Vec<[f64; 2]>, String> {
    let found = Points::of(snapshot, pattern)?;
    let places = found.points.iter().map(|point| {
        let others = found.others(snapshot, point.at)?;
        Ok([point.at, point.height + others])
    });
    places.collect()
}

/// The commands that put what [`find`] gives in the place of the points that are there.
pub fn pick_found(snapshot: &Snapshot, pattern: &str, how: Find) -> Result<Vec<Command>, String> {
    let needed = snapshot.need_data("a search for the background");
    needed.map_err(|error| error.to_string())?;
    let points = Points::of(snapshot, pattern)?;
    points.has_background()?;
    let found = find(&points.member.setup.data, snapshot.excluded(pattern), how)?;
    pick(snapshot, pattern, Pick::Replace(found))
}

/// The commands that place, move or remove points and leave the height and the state of every
/// other one as it is. The first points take the place of the polynomial.
pub fn pick(snapshot: &Snapshot, pattern: &str, pick: Pick) -> Result<Vec<Command>, String> {
    let mut found = Points::of(snapshot, pattern)?;
    found.check(snapshot)?;
    let mut moved = None;
    let axis = Axis::of(&found.member.setup);
    let placed = |found: &Points<'_>, [at, height]: [f64; 2], state| {
        let at = axis.round(at);
        let height = height - found.others(snapshot, at)?;
        Ok::<_, String>(Point { at, height, state })
    };
    let missing = |index: usize| format!("there is no point {} in the background", index + 1);
    match pick {
        Pick::Add(places) => {
            for place in places {
                let point = placed(&found, place, State::Fixed)?;
                found.points.push(point);
            }
        }
        Pick::Move(index, place) => {
            let old = found.points.get(index).ok_or_else(|| missing(index))?;
            if let State::Tied(_) = old.state {
                let name = found.name(index);
                return Err(format!(
                    "{name} is tied to other parameters: untie it first"
                ));
            }
            let point = placed(&found, place, old.state.clone())?;
            moved = (point.state != State::Fixed).then_some(point.at);
            found.points[index] = point;
        }
        Pick::Replace(places) => {
            found.points.clear();
            for place in places {
                let point = placed(&found, place, State::Fixed)?;
                found.points.push(point);
            }
        }
        Pick::Remove(index) => {
            found.points.get(index).ok_or_else(|| missing(index))?;
            found.points.remove(index);
        }
    }
    if found.points.len() < 2 {
        return Err("a background of points needs two of them".into());
    }
    found.points.sort_by(|a, b| a.at.total_cmp(&b.at));
    if let Some(pair) = (found.points.windows(2)).find(|pair| pair[0].at == pair[1].at) {
        let unit = axis.unit();
        return Err(format!("there is a point at {}{unit} already", pair[0].at));
    }

    let points = found.points.iter().map(|point| [point.at, point.height]);
    let spec = BackgroundSpec::Points {
        points: points.collect(),
        interpolation: found.interpolation,
    };
    let parts = found.member.setup.background_parts.iter();
    let parts = parts.map(|part| {
        part.spec()
            .ok_or("a part of the background has no text form")
    });
    let mut parts = parts.collect::<Result<Vec<_>, _>>()?;
    match found.part {
        Some(index) => parts[index] = spec,
        None => parts.push(spec),
    }
    let mut commands = vec![Command::SetBackground {
        pattern: pattern.to_owned(),
        terms: 0,
        parts,
        filter: None,
        least: found.member.setup.background_least,
    }];
    let moved = (found.points.iter()).position(|point| Some(point.at) == moved);
    commands.extend(moved.map(|index| Command::SetState {
        name: found.name(index),
        state: found.points[index].state.clone(),
    }));
    Ok(commands)
}

fn three_digits(value: f64) -> f64 {
    format!("{value:.2e}").parse().unwrap_or(value)
}

/// A broad peak that reaches from one end of `range` to the other, as high as the lower data in its
/// middle stand above the straight line between those at both ends. Bragg peaks do not count, for
/// they stand above the lower data.
fn broad_peak(axis: Axis, data: &Pattern, [first, last]: [f64; 2]) -> Option<Hump> {
    let eighth = (last - first) / 8.0;
    let low = |from: f64, to: f64| {
        let start = data.two_theta.partition_point(|at| *at < from);
        let end = data.two_theta.partition_point(|at| *at <= to);
        let mut own = data.intensity.get(start..end)?.to_vec();
        own.sort_by(f64::total_cmp);
        own.get(own.len() / 4).copied()
    };
    let middle = 0.5 * (first + last);
    let ends = 0.5 * (low(first, first + eighth)? + low(last - eighth, last)?);
    let height = low(middle - eighth, middle + eighth)? - ends;
    let fwhm = 0.5 * (last - first);
    // The height of a pseudo-Voigt function of unit area and FWHM, half of it Lorentzian.
    let top = 0.5
        * (std::f64::consts::FRAC_2_PI
            + 2.0 * (std::f64::consts::LN_2 / std::f64::consts::PI).sqrt());
    Some(Hump {
        position: axis.round(middle),
        area: three_digits(height * fwhm / top),
        fwhm: Sides::Both(axis.round(fwhm)),
        eta: Sides::Both(0.5),
    })
}

/// One in the middle of the data to begin with, low where they do not rise there.
pub fn some_peak(member: &Member) -> Option<Hump> {
    let setup = &member.setup;
    let x = &setup.data.two_theta;
    let (first, last) = (*x.first()?, *x.last()?);
    let quarter = 0.25 * (last - first);
    let range = [first + quarter, last - quarter];
    let mut peak = broad_peak(Axis::of(setup), &setup.data, range)?;
    let all: f64 = setup.data.intensity.iter().map(|y| y.abs()).sum();
    let mean = all / x.len() as f64;
    peak.area = peak.area.max(three_digits(0.05 * mean * quarter));
    Some(peak)
}

/// The commands that add a broad peak to the background where it stands out in `range`.
pub fn add_peak(
    snapshot: &Snapshot,
    pattern: &str,
    range: [f64; 2],
) -> Result<Vec<Command>, String> {
    let found = Points::of(snapshot, pattern)?;
    found.has_background()?;
    let setup = &found.member.setup;
    let peak = broad_peak(Axis::of(setup), &setup.data, range);
    let peak = peak.ok_or("there are too few points in this range")?;
    if peak.area <= 0.0 {
        return Err(
            "the data do not rise between the ends of this range: drag from one foot of the \
             broad peak to the other"
                .into(),
        );
    }
    let specs = setup.background_parts.iter().map(|part| part.spec());
    let specs = specs.collect::<Option<Vec<_>>>();
    let mut parts = specs.ok_or("a part of the background cannot be written down")?;
    let present = parts.iter_mut().find_map(|part| match part {
        BackgroundSpec::Peaks(peaks) => Some(peaks),
        _ => None,
    });
    match present {
        Some(peaks) => peaks.push(peak),
        None => parts.push(BackgroundSpec::Peaks(vec![peak])),
    }
    Ok(vec![Command::SetBackground {
        pattern: pattern.to_owned(),
        terms: setup.background_terms,
        parts,
        filter: setup.background_filter,
        least: setup.background_least,
    }])
}
