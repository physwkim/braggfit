//! The peaks of a pattern, one by one: found in the data, fitted without a model of the sample, and
//! changed by hand. They are what the places for a search of the cell are taken from.

use std::sync::Arc;

use crate::engine::EngineError;
use crate::index::{Data, Wavelengths};
pub use crate::index::{Filter, Peak, Search, Smoothing};
use serde::{Deserialize, Serialize};

use crate::project::axis::{Axis, Places};
use crate::project::compare::Trial;
use crate::project::{Snapshot, mirror};

/// A peak of the list of a pattern.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Listed {
    pub peak: Peak,
    /// Whether the cell has to explain it.
    pub used: bool,
    /// Its place was given, not fitted.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub by_hand: bool,
    /// How far its reflection may be from its place, where that was given.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub within: Option<f64>,
}

impl Listed {
    /// How far a cell may place its reflection from it.
    pub fn tolerance(&self, axis: Axis) -> f64 {
        (self.within).unwrap_or_else(|| self.peak.tolerance(axis == Axis::Angle))
    }
}

/// What is changed in a list. The peaks are numbered from 1 by rising place.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case", deny_unknown_fields)]
pub enum PeakEdit {
    /// Fits peaks that start at these places, with those near them.
    Add {
        places: Vec<f64>,
    },
    Remove {
        peaks: Vec<usize>,
    },
    /// Whether the cell has to explain them.
    Use {
        peaks: Vec<usize>,
        used: bool,
    },
    /// Leaves only those in use that the cell does not explain, so that a cell of another phase
    /// can be looked for.
    Rest {
        cell: Trial,
    },
    /// Puts a peak where it is said to be, without a fit.
    Place {
        peak: usize,
        at: f64,
    },
    /// How far a cell may place their reflections from them, in the unit of the places; from the
    /// fit without a number.
    Within {
        peaks: Vec<usize>,
        within: Option<f64>,
    },
    /// Fits every peak again from where it is, also those placed by hand.
    Fit,
    Clear,
}

/// How far a new peak changes the fit of others, in widths.
const NEAR: f64 = 6.0;

fn refuse<T>(pattern: &str, reason: impl std::fmt::Display) -> Result<T, EngineError> {
    Err(EngineError::Unsupported(format!("{pattern}: {reason}")))
}

/// The points in use and the emission lines.
pub(crate) fn data<'a>(
    snapshot: &'a Snapshot,
    pattern: &str,
) -> Result<(Data<'a>, Wavelengths), EngineError> {
    snapshot
        .need_data("a list of peaks")
        .map_err(|error| EngineError::Unsupported(error.to_string()))?;
    let mut members = snapshot.experiment.patterns.iter();
    let member = crate::project::cut::known(members.find(|own| own.name == pattern), pattern)?;
    let axis = Axis::of(&member.setup);
    if axis == Axis::Number {
        return refuse(pattern, "a list of intensities has no peaks to find");
    }
    if axis == Axis::Distance {
        return refuse(
            pattern,
            "the peaks of G(r) are those of pairs, not of reflections",
        );
    }
    let mut wavelengths = Wavelengths::default();
    if axis == Axis::Angle {
        let lines = mirror::lines(snapshot, pattern);
        if let [first, _, ..] = &lines[..] {
            let of_first = |line: &crate::engine::Line| {
                [
                    line.wavelength / first.wavelength,
                    line.weight / first.weight,
                ]
            };
            wavelengths = Wavelengths(lines.iter().map(of_first).collect());
        }
    }
    let data = Data {
        places: &member.setup.data.two_theta,
        counts: &member.setup.data.intensity,
        errors: member.setup.data.sigma.as_deref(),
    };
    Ok((data, wavelengths))
}

fn fitted(
    snapshot: &Snapshot,
    pattern: &str,
    run: impl FnOnce(&Data<'_>, &Wavelengths) -> Result<Vec<Peak>, crate::index::IndexError>,
) -> Result<Vec<Listed>, EngineError> {
    let (data, wavelengths) = data(snapshot, pattern)?;
    let peaks = run(&data, &wavelengths).or_else(|error| refuse(pattern, error))?;
    let listed = peaks.into_iter().map(|peak| Listed {
        peak,
        used: true,
        by_hand: false,
        within: None,
    });
    Ok(listed.collect())
}

fn put(snapshot: &mut Snapshot, pattern: &str, mut peaks: Vec<Listed>) {
    let lists = Arc::make_mut(&mut snapshot.peaks);
    if peaks.is_empty() {
        lists.remove(pattern);
    } else {
        peaks.sort_by(|a, b| a.peak.at.total_cmp(&b.peak.at));
        lists.insert(pattern.to_owned(), peaks);
    }
}

/// What a search has found, in words.
pub fn found(peaks: &[Listed]) -> String {
    let count = peaks.len();
    match peaks.iter().filter(|own| !own.used).count() {
        0 => format!("{count} peaks found"),
        unused => format!(
            "{count} peaks found, {unused} of them not used: the like of each stands beside other \
             strong lines too, so that it is part of the shape of the lines"
        ),
    }
}

/// Outside of a range that is searched the peaks stay. One that is part of the shape of the strong
/// lines is listed but not used.
pub(crate) fn find(
    snapshot: &mut Snapshot,
    pattern: &str,
    search: &Search,
    threads: usize,
) -> Result<(), EngineError> {
    let mut found = fitted(snapshot, pattern, |data, lines| {
        crate::index::find(data, lines, search, threads)
    })?;
    let (points, lines) = data(snapshot, pattern)?;
    let peaks: Vec<Peak> = found.iter().map(|own| own.peak.clone()).collect();
    let shape = crate::index::repeated(&points, &lines, &peaks, search, threads);
    for (own, shape) in found.iter_mut().zip(shape.or_else(|e| refuse(pattern, e))?) {
        own.used = !shape;
    }
    let from = search.from.unwrap_or(f64::NEG_INFINITY);
    let to = search.to.unwrap_or(f64::INFINITY);
    let kept = snapshot.peaks(pattern).iter();
    found.extend(
        kept.filter(|own| own.peak.at < from || own.peak.at > to)
            .cloned(),
    );
    put(snapshot, pattern, found);
    Ok(())
}

pub(crate) fn edit(
    snapshot: &mut Snapshot,
    pattern: &str,
    edit: &PeakEdit,
    threads: usize,
) -> Result<(), EngineError> {
    crate::project::cut::known(
        (snapshot.experiment.patterns.iter()).find(|own| own.name == pattern),
        pattern,
    )?;
    let mut peaks = snapshot.peaks(pattern).to_vec();
    let known = |numbers: &[usize]| {
        let count = peaks.len();
        let wrong = numbers.iter().find(|n| !(1..=count).contains(*n));
        match (wrong, numbers) {
            (Some(n), _) => refuse(
                pattern,
                format!("there is no peak {n} in a list of {count}"),
            ),
            (None, []) => refuse(pattern, "no peak is named"),
            (None, _) => Ok(()),
        }
    };
    match edit {
        PeakEdit::Add { places } => {
            if places.is_empty() {
                return refuse(pattern, "no place is given for a new peak");
            }
            let start = peaks.iter().map(|own| own.peak.at);
            let start: Vec<f64> = start.chain(places.iter().copied()).collect();
            let fresh = again(snapshot, pattern, &start, threads)?;
            let mut both: Vec<Listed> = Vec::new();
            for (mut own, before) in fresh
                .into_iter()
                .zip(peaks.iter().map(Some).chain(std::iter::repeat(None)))
            {
                if let Some(before) = before {
                    let near = |at: &f64| (at - before.peak.at).abs() < NEAR * before.peak.fwhm;
                    if before.by_hand || !places.iter().any(near) {
                        own = before.clone();
                    }
                    (own.used, own.within) = (before.used, before.within);
                }
                both.push(own);
            }
            peaks = both;
        }
        PeakEdit::Remove { peaks: numbers } => {
            known(numbers)?;
            let mut number = 0;
            peaks.retain(|_| {
                number += 1;
                !numbers.contains(&number)
            });
        }
        PeakEdit::Use {
            peaks: numbers,
            used,
        } => {
            known(numbers)?;
            for number in numbers {
                peaks[number - 1].used = *used;
            }
        }
        PeakEdit::Rest { cell } => {
            let explained = crate::project::index::explained(snapshot, pattern, cell)
                .or_else(|reason| refuse(pattern, reason))?;
            let mut any = false;
            for (own, _) in peaks.iter_mut().zip(explained).filter(|(_, own)| *own) {
                any |= std::mem::take(&mut own.used);
            }
            if !any {
                return refuse(pattern, "the cell explains no peak in use");
            }
        }
        PeakEdit::Place { peak, at } => {
            known(&[*peak])?;
            let mut others = peaks.iter().enumerate();
            if others.any(|(index, own)| index + 1 != *peak && own.peak.at == *at) {
                return refuse(pattern, format!("there is a peak at {at} already"));
            }
            if !(at.is_finite() && *at > 0.0) {
                return refuse(
                    pattern,
                    format!("a peak at {at}: a place is a number above 0"),
                );
            }
            let own = &mut peaks[peak - 1];
            (own.peak.at, own.peak.at_esd, own.by_hand) = (*at, 0.0, true);
        }
        PeakEdit::Within {
            peaks: numbers,
            within,
        } => {
            known(numbers)?;
            if within.is_some_and(|own| !(own > 0.0 && own.is_finite())) {
                return refuse(pattern, "the error of a place is a number above 0");
            }
            for number in numbers {
                peaks[number - 1].within = *within;
            }
        }
        PeakEdit::Fit => {
            if peaks.is_empty() {
                return refuse(pattern, "there are no peaks to fit: find or add some");
            }
            let start: Vec<f64> = peaks.iter().map(|own| own.peak.at).collect();
            let fresh = again(snapshot, pattern, &start, threads)?;
            for (own, fresh) in peaks.iter_mut().zip(fresh) {
                *own = Listed {
                    used: own.used,
                    within: own.within,
                    ..fresh
                };
            }
        }
        PeakEdit::Clear => peaks.clear(),
    }
    put(snapshot, pattern, peaks);
    Ok(())
}

/// The fits that start at `places`, in the order of these.
fn again(
    snapshot: &Snapshot,
    pattern: &str,
    places: &[f64],
    threads: usize,
) -> Result<Vec<Listed>, EngineError> {
    let fresh = fitted(snapshot, pattern, |data, lines| {
        crate::index::fit(data, lines, places, &Search::default(), threads)
    })?;
    let mut order: Vec<usize> = (0..places.len()).collect();
    order.sort_by(|a, b| places[*a].total_cmp(&places[*b]));
    let mut made: Vec<_> = order.into_iter().zip(fresh).collect();
    made.sort_by_key(|(index, _)| *index);
    Ok(made.into_iter().map(|(_, own)| own).collect())
}

/// Takes the peaks out that are not among the data any more: those of a pattern that is gone or
/// has other data, and those in an excluded region.
pub(crate) fn follow(next: &mut Snapshot, before: &Snapshot) {
    if next.peaks.is_empty() {
        return;
    }
    let mut lists = (*next.peaks).clone();
    lists.retain(|pattern, peaks| {
        if next.measured(pattern).is_none() || next.measured(pattern) != before.measured(pattern) {
            return false;
        }
        let regions = next.excluded(pattern);
        let out = |at: f64| regions.iter().any(|[from, to]| (*from..=*to).contains(&at));
        peaks.retain(|own| !out(own.peak.at));
        !peaks.is_empty()
    });
    if lists != *next.peaks {
        next.peaks = Arc::new(lists);
    }
}

/// Where the reflections of a pattern stand with the parameters of now.
pub fn places(snapshot: &Snapshot, pattern: &str) -> Result<Places, String> {
    Places::of(&snapshot.experiment, &snapshot.params, pattern)
}

/// The spacing (Å) of each peak of a pattern, with the shifts that its parameters have now taken
/// off.
pub fn spacings(snapshot: &Snapshot, pattern: &str) -> Vec<Option<f64>> {
    let places = places(snapshot, pattern).ok();
    let spacing = |at: f64| {
        let places = places.as_ref()?;
        places.spacing(places.unshifted(at))
    };
    let peaks = snapshot.peaks(pattern).iter();
    peaks.map(|own| spacing(own.peak.at)).collect()
}
