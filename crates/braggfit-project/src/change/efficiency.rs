//! How much of the beam each place of the detector counts.

use std::path::Path;

use braggfit_index::smooth::{Smoothing, runs};
use braggfit_io::{Loaded, Pattern};

use super::{Changed, Source};

/// Of a measurement that ought to be smooth: each value by the smoothed one at its place.
pub(super) fn efficiency(source: &Source, smoothing: Smoothing) -> Result<Changed, String> {
    let Pattern {
        two_theta,
        intensity,
        sigma,
    } = &source.pattern;
    let smooth = smoothing.curve(two_theta, intensity);
    let smooth = smooth.map_err(|error| error.to_string())?;
    if let Some(at) = smooth.iter().position(|own| *own <= 0.0) {
        let place = two_theta[at];
        return Err(format!("the smoothed values are not above 0 at {place}"));
    }
    let shares = |of: &[f64]| of.iter().zip(&smooth).map(|(own, all)| own / all).collect();
    let mut notes = source.notes.clone();
    if sigma.is_some() {
        notes.push("the uncertainties are those of the points, not of the smoothed curve".into());
    }
    Ok(Changed {
        title: format!(
            "efficiency from {}, smoothed by {} over {} points",
            source.name,
            smoothing.by.name(),
            smoothing.points
        ),
        column: "efficiency",
        x: None,
        notes,
        pattern: Pattern {
            two_theta: two_theta.clone(),
            intensity: shares(intensity),
            sigma: sigma.as_deref().map(shares),
        },
    })
}

struct Efficiency {
    data: Pattern,
    runs: Vec<std::ops::Range<usize>>,
}

impl Efficiency {
    /// The value and its uncertainty on the line between the two places around `x`.
    fn at(&self, x: f64) -> Option<(f64, f64)> {
        let places = &self.data.two_theta;
        let inside =
            |run: &&std::ops::Range<usize>| places[run.start] <= x && x <= places[run.end - 1];
        let run = self.runs.iter().find(inside)?;
        let after = places.partition_point(|own| *own < x);
        let sigma = |i: usize| self.data.sigma.as_ref().map_or(0.0, |own| own[i]);
        let value = |i: usize| self.data.intensity[i];
        if places[after] == x {
            return Some((value(after), sigma(after)));
        }
        let before = after.checked_sub(1).filter(|own| run.contains(own))?;
        let share = (x - places[before]) / (places[after] - places[before]);
        Some((
            value(before) + share * (value(after) - value(before)),
            ((1.0 - share) * sigma(before)).hypot(share * sigma(after)),
        ))
    }
}

pub(super) fn correct(source: &Source, file: &Path) -> Result<Changed, String> {
    let data = Loaded::read(file, None);
    let data = data.map_err(|error| format!("{}: {error}", file.display()))?;
    let of = file
        .file_name()
        .unwrap_or(file.as_os_str())
        .to_string_lossy();
    let known = Efficiency {
        runs: runs(&data.pattern.two_theta),
        data: data.pattern,
    };
    let Pattern {
        two_theta,
        intensity,
        sigma,
    } = &source.pattern;
    let mut pattern = Pattern {
        two_theta: Vec::with_capacity(two_theta.len()),
        intensity: Vec::with_capacity(two_theta.len()),
        sigma: sigma.as_ref().map(|_| Vec::with_capacity(two_theta.len())),
    };
    let mut dead = 0;
    for (i, x) in two_theta.iter().enumerate() {
        let Some((share, unsure)) = known.at(*x) else {
            continue;
        };
        if share <= 0.0 {
            dead += 1;
            continue;
        }
        let value = intensity[i] / share;
        pattern.two_theta.push(*x);
        pattern.intensity.push(value);
        if let Some((all, own)) = pattern.sigma.as_mut().zip(sigma.as_ref()) {
            all.push((own[i] / share).hypot(value * unsure / share));
        }
    }
    let kept = pattern.two_theta.len();
    if kept < 2 {
        return Err(format!(
            "{of} has no efficiencies at the points of {}",
            source.name
        ));
    }
    let mut notes = source.notes.clone();
    let outside = two_theta.len() - kept - dead;
    for (count, why) in [
        (outside, "where the file has no efficiency"),
        (dead, "where the efficiency is 0 or less"),
    ] {
        if count > 0 {
            notes.push(format!("{count} points were left out {why}"));
        }
    }
    if known.data.sigma.is_none() {
        notes.push("the efficiencies have no uncertainties and count as exact".into());
    }
    Ok(Changed {
        title: format!("{} by the efficiency of {of}", source.name),
        column: "observed",
        x: None,
        notes,
        pattern,
    })
}
