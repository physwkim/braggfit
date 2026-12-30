//! A pattern moved, cut, smoothed, freed of its background, scaled and brought to equal steps.

use std::path::{Path, PathBuf};

use crate::index::smooth::{Smoothing, runs};
use crate::io::{Loaded, Pattern};

use super::{Changed, Source};
use crate::project::Axis;
use crate::project::background::{Find, find};

/// What is asked for is done in the order of the fields.
#[derive(Clone, Debug, PartialEq)]
pub struct Adjust {
    /// Places times this,
    pub stretch: f64,
    /// and with these three added: one alone, one times cos θ and one times sin θ of the place.
    pub shift: [f64; 3],
    pub from: Option<f64>,
    pub to: Option<f64>,
    pub smoothing: Option<Smoothing>,
    pub background: Option<Ground>,
    pub factor: f64,
    /// Added to the values.
    pub offset: f64,
    /// Between the places of the result.
    pub step: Option<f64>,
}

/// A background to take off, on lines between its points and level beyond them.
#[derive(Clone, Debug, PartialEq)]
pub enum Ground {
    /// Found in the pattern in so many parts of it.
    Found(usize),
    /// The points of a data file.
    File(PathBuf),
}

impl Default for Adjust {
    fn default() -> Self {
        Self {
            stretch: 1.0,
            shift: [0.0; 3],
            from: None,
            to: None,
            smoothing: None,
            background: None,
            factor: 1.0,
            offset: 0.0,
            step: None,
        }
    }
}

/// On lines between points at rising places, level beyond them.
fn height(points: &[[f64; 2]], x: f64) -> f64 {
    let after = points.partition_point(|own| own[0] < x);
    let (Some([xa, ya]), Some([xb, yb])) = (points.get(after.wrapping_sub(1)), points.get(after))
    else {
        return points[after.min(points.len() - 1)][1];
    };
    ya + (yb - ya) * (x - xa) / (xb - xa)
}

/// The sum of the values, each times the width of the axis that is nearest to its point.
fn area(x: &[f64], y: &[f64]) -> f64 {
    let cells = cells(x).into_iter().zip(y);
    cells.map(|([start, end], y)| y * (end - start)).sum()
}

/// What of the axis is nearest to each point, up to half a step beyond the ends of a run.
fn cells(x: &[f64]) -> Vec<[f64; 2]> {
    let mut cells = Vec::with_capacity(x.len());
    for run in runs(x) {
        let x = &x[run];
        let half = |i: usize| 0.5 * (x[i + 1] - x[i]);
        let last = x.len() - 1;
        for (i, at) in x.iter().enumerate() {
            let before = (last > 0).then(|| half(i.saturating_sub(1)));
            let after = (last > 0).then(|| half(i.min(last - 1)));
            cells.push([at - before.unwrap_or(0.0), at + after.unwrap_or(0.0)]);
        }
    }
    cells
}

/// Each new point is the mean of the old ones by the share of its step that is theirs, so that
/// areas stay as they are. Places of which less than half was measured are left out.
fn in_steps(old: &Pattern, first: f64, step: f64) -> Result<Pattern, String> {
    const MOST: f64 = 1.0e7;
    let x = &old.two_theta;
    let last = x[x.len() - 1];
    let count = ((last - first) / step + 1.0e-6).floor() + 1.0;
    if !(2.0..=MOST).contains(&count) {
        return Err(format!("steps of {step} do not divide {first} to {last}"));
    }
    let cells = cells(x);
    let mut new = Pattern {
        two_theta: Vec::new(),
        intensity: Vec::new(),
        sigma: old.sigma.as_ref().map(|_| Vec::new()),
    };
    let mut start = 0;
    for k in 0..count as usize {
        let at = first + step * k as f64;
        let own = [at - 0.5 * step, at + 0.5 * step];
        while start < cells.len() && cells[start][1] <= own[0] {
            start += 1;
        }
        let shares = cells[start..].iter().take_while(|cell| cell[0] < own[1]);
        let shares: Vec<f64> = shares
            .map(|cell| (cell[1].min(own[1]) - cell[0].max(own[0])).max(0.0))
            .collect();
        let whole: f64 = shares.iter().sum();
        if whole < 0.5 * step * (1.0 - 1.0e-6) {
            continue;
        }
        let sum = |of: &[f64], by: fn(f64, f64) -> f64| -> f64 {
            let pairs = shares.iter().zip(&of[start..]);
            pairs.map(|(share, own)| by(share / whole, *own)).sum()
        };
        new.two_theta.push(at);
        new.intensity.push(sum(&old.intensity, |w, y| w * y));
        if let Some((all, own)) = new.sigma.as_mut().zip(old.sigma.as_ref()) {
            all.push(sum(own, |w, s| (w * s).powi(2)).sqrt());
        }
    }
    if new.two_theta.len() < 2 {
        return Err("fewer than two of the new points were measured".into());
    }
    Ok(new)
}

fn points_of(file: &Path) -> Result<Vec<[f64; 2]>, String> {
    let read = Loaded::read(file, None);
    let read = read.map_err(|error| format!("{}: {error}", file.display()))?;
    let Pattern {
        two_theta,
        intensity,
        ..
    } = read.pattern;
    let both = two_theta.into_iter().zip(intensity);
    Ok(both.map(|(x, y)| [x, y]).collect())
}

pub(super) fn adjust(source: &Source, asked: &Adjust) -> Result<Changed, String> {
    if *asked == Adjust::default() {
        return Err("nothing was asked for: say what is to be done with the points".into());
    }
    let numbers = [asked.stretch, asked.factor, asked.offset];
    let given = [asked.from, asked.to, asked.step].into_iter().flatten();
    let all = numbers.into_iter().chain(asked.shift).chain(given);
    if !all.into_iter().all(f64::is_finite) {
        return Err("a number that was given is not finite".into());
    }
    if asked.stretch <= 0.0 || asked.factor <= 0.0 {
        return Err("a factor must be above 0".into());
    }
    if asked.step.is_some_and(|step| step <= 0.0) {
        return Err("a step must be above 0".into());
    }
    if asked.shift[1..] != [0.0; 2] && source.axis.is_some_and(|axis| axis != Axis::Angle) {
        return Err("only angles are moved by cos θ and sin θ: give the first number alone".into());
    }
    let mut notes = source.notes.clone();
    let mut done = Vec::new();
    let Pattern {
        two_theta: mut x,
        intensity: mut y,
        mut sigma,
    } = source.pattern.clone();
    if asked.stretch != 1.0 {
        x.iter_mut().for_each(|x| *x *= asked.stretch);
        done.push(format!("places × {}", asked.stretch));
    }
    let [alone, cos, sin] = asked.shift;
    if asked.shift != [0.0; 3] {
        for x in &mut x {
            let theta = 0.5 * x.to_radians();
            *x += alone + cos * theta.cos() + sin * theta.sin();
        }
        done.push(match cos == 0.0 && sin == 0.0 {
            true => format!("places + {alone}"),
            false => format!("places + {alone} + {cos} cos θ + {sin} sin θ"),
        });
    }
    if x.windows(2).any(|two| two[0] >= two[1]) {
        return Err("the shift gives two points the same place".into());
    }
    if asked.from.is_some() || asked.to.is_some() {
        let start = asked
            .from
            .map_or(0, |from| x.partition_point(|x| *x < from));
        let end = asked
            .to
            .map_or(x.len(), |to| x.partition_point(|x| *x <= to));
        if end < start + 2 {
            return Err("fewer than two points are between the limits".into());
        }
        for own in [Some(&mut x), Some(&mut y), sigma.as_mut()]
            .into_iter()
            .flatten()
        {
            own.truncate(end);
            own.drain(..start);
        }
        done.push(format!("from {} to {}", x[0], x[x.len() - 1]));
    }
    if let Some(smoothing) = asked.smoothing {
        let failed = |error: crate::index::IndexError| error.to_string();
        y = smoothing.curve(&x, &y).map_err(failed)?;
        if let Some(sigma) = &mut sigma {
            *sigma = smoothing.errors(&x, sigma).map_err(failed)?;
        }
        done.push(format!(
            "smoothed by {} over {} points",
            smoothing.by.name(),
            smoothing.points
        ));
        notes.push("neighbouring values are not independent: they share points".into());
    }
    if let Some(background) = &asked.background {
        let points = match background {
            Ground::Found(points) => {
                let how = Find {
                    points: *points,
                    ..Find::default()
                };
                let data = Pattern {
                    two_theta: x.clone(),
                    intensity: y.clone(),
                    sigma: None,
                };
                find(&data, &[], how)?
            }
            Ground::File(file) => points_of(file)?,
        };
        let whole = area(&x, &y);
        for (x, y) in x.iter().zip(&mut y) {
            *y -= height(&points, *x);
        }
        done.push(match background {
            Ground::Found(_) => format!("less a background of {} points", points.len()),
            Ground::File(file) => {
                let name = file.file_name().unwrap_or(file.as_os_str());
                format!("less the background of {}", name.to_string_lossy())
            }
        });
        if whole > 0.0 {
            notes.push(format!(
                "{:.2} % of the area is above the background: the share of the crystals, if all \
                 below is of what is amorphous",
                100.0 * area(&x, &y) / whole
            ));
        }
        notes.push("the background counts as exact".into());
    }
    if asked.factor != 1.0 {
        for own in [Some(&mut y), sigma.as_mut()].into_iter().flatten() {
            own.iter_mut().for_each(|own| *own *= asked.factor);
        }
        done.push(format!("× {}", asked.factor));
    }
    if asked.offset != 0.0 {
        y.iter_mut().for_each(|y| *y += asked.offset);
        done.push(format!("+ {}", asked.offset));
    }
    let mut pattern = Pattern {
        two_theta: x,
        intensity: y,
        sigma,
    };
    if let Some(step) = asked.step {
        let first = asked.from.unwrap_or(pattern.two_theta[0]);
        pattern = in_steps(&pattern, first, step)?;
        done.push(format!("in steps of {step}"));
        notes.push(
            "each point is the mean over its step, so neighbours can share a measured one".into(),
        );
    }
    Ok(Changed {
        title: format!("{}: {}", source.name, done.join(", ")),
        column: "observed",
        x: None,
        notes,
        pattern,
    })
}
