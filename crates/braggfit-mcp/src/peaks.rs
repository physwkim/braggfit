//! The tools for the peaks of a pattern.

use std::path::Path;

use braggfit_io::{IndexingLine, IndexingList, IndexingProgram};
use braggfit_project::axis::{Axis, Places};
use braggfit_project::emission;
use braggfit_project::peaks::{self, PeakEdit};
use braggfit_project::{Project, Snapshot};
use rmcp::schemars::{self, JsonSchema};
use serde::Deserialize;
use serde_json::{Value, json};

use crate::cells::Whose;
use crate::view::pattern_name;

#[derive(Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct FindPeaks {
    pub base_revision: u64,
    /// Not needed when there is only one.
    pub pattern: Option<String>,
    /// How many standard deviations a peak stands out by, 5 if left out. Fewer brings weaker peaks,
    /// and false ones with them.
    pub significance: Option<f64>,
    /// Full width at half maximum, in the unit of the axis; found from the strongest peaks if left
    /// out.
    pub width: Option<f64>,
    /// Only the peaks above this place are looked for; those below it stay in the list.
    pub from: Option<f64>,
    pub to: Option<f64>,
    /// Looks for the peaks in smoothed counts; they are fitted to the measured ones.
    pub smoothing: Option<Smooth>,
    /// Processors to use, all if left out.
    pub threads: Option<usize>,
}

/// Counts smoothed to look at or to find peaks in. A refinement always takes the measured ones.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Smooth {
    pub by: SmoothBy,
    /// For a polynomial how many points it is fitted to, an odd number from 5; for the Fourier
    /// filter the shortest period that is left, in points, from 3. 501 at most.
    pub points: usize,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
pub enum SmoothBy {
    /// A parabola fitted around each point (Savitzky and Golay). Keeps the heights of peaks best.
    Polynomial,
    /// Takes the short periods out of the Fourier transform.
    Fourier,
}

impl From<Smooth> for peaks::Smoothing {
    fn from(asked: Smooth) -> Self {
        Self {
            by: match asked.by {
                SmoothBy::Polynomial => peaks::Filter::Polynomial,
                SmoothBy::Fourier => peaks::Filter::Fourier,
            },
            points: asked.points,
        }
    }
}

impl From<peaks::Smoothing> for Smooth {
    fn from(own: peaks::Smoothing) -> Self {
        Self {
            by: match own.by {
                peaks::Filter::Polynomial => SmoothBy::Polynomial,
                peaks::Filter::Fourier => SmoothBy::Fourier,
            },
            points: own.points,
        }
    }
}

impl FindPeaks {
    pub fn search(&self) -> peaks::Search {
        let usual = peaks::Search::default();
        peaks::Search {
            significance: self.significance.unwrap_or(usual.significance),
            width: self.width,
            from: self.from,
            to: self.to,
            smoothing: self.smoothing.map(Into::into),
        }
    }
}

#[derive(Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct EditPeaks {
    pub base_revision: u64,
    /// Not needed when there is only one.
    pub pattern: Option<String>,
    pub change: PeakChange,
    /// Processors to fit with, all if left out.
    pub threads: Option<usize>,
}

/// The peaks are numbered from 1 by rising place, anew after each change.
#[derive(Debug, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case", deny_unknown_fields)]
pub enum PeakChange {
    /// Fits peaks that start at these places, with those near them.
    Add {
        places: Vec<f64>,
    },
    Remove {
        peaks: Vec<usize>,
    },
    /// Whether the cell has to explain them. One of an impurity is better kept and not used.
    /// find_peaks does not use those that are part of the shape of the lines.
    Use {
        peaks: Vec<usize>,
        used: bool,
    },
    /// Leaves only those in use that a cell does not explain, so that index can look for the cell
    /// of another phase in the rest.
    Rest(Whose),
    /// Puts a peak where it is said to be, without a fit.
    Place {
        peak: usize,
        at: f64,
    },
    /// How far a cell may place their reflections from them, for index and propagation_vector.
    Within {
        peaks: Vec<usize>,
        /// In the unit of the places; from the fit if left out.
        within: Option<f64>,
    },
    /// Fits every peak again from where it is, also those placed by hand.
    Fit,
    /// Empties the list.
    Clear,
}

impl PeakChange {
    pub fn of(self, project: &Project) -> Result<PeakEdit, String> {
        Ok(match self {
            Self::Add { places } => PeakEdit::Add { places },
            Self::Remove { peaks } => PeakEdit::Remove { peaks },
            Self::Use { peaks, used } => PeakEdit::Use { peaks, used },
            Self::Rest(whose) => PeakEdit::Rest {
                cell: whose.cell(project)?,
            },
            Self::Place { peak, at } => PeakEdit::Place { peak, at },
            Self::Within { peaks, within } => PeakEdit::Within { peaks, within },
            Self::Fit => PeakEdit::Fit,
            Self::Clear => PeakEdit::Clear,
        })
    }
}

fn axis(snapshot: &Snapshot, pattern: &str) -> Axis {
    let mut members = snapshot.experiment.patterns.iter();
    let member = members.find(|own| own.name == pattern);
    member.map_or_else(Axis::default, |own| Axis::of(&own.setup))
}

/// The list of a pattern, as the window shows it.
pub fn list(snapshot: &Snapshot, asked: Option<&str>) -> Result<Value, String> {
    let pattern = pattern_name(snapshot, asked)?;
    let axis = axis(snapshot, &pattern);
    let column = axis.column();
    let known = |value: f64| value.is_finite().then_some(value);
    let peaks = snapshot.peaks(&pattern).iter();
    let shown = peaks.zip(peaks::spacings(snapshot, &pattern)).enumerate();
    let shown = shown.map(|(index, (own, d))| {
        let peak = &own.peak;
        json!({
            "peak": index + 1,
            column: peak.at,
            "esd": known(peak.at_esd),
            "d": d,
            "fwhm": peak.fwhm,
            "fwhm_esd": known(peak.fwhm_esd),
            "height": peak.height,
            "height_esd": known(peak.height_esd),
            "area": peak.area,
            "used": own.used,
            "by_hand": own.by_hand,
            "within": own.tolerance(axis),
            "within_given": own.within.is_some(),
        })
    });
    Ok(json!({
        "revision": snapshot.revision,
        "pattern": pattern,
        "peaks": shown.collect::<Vec<_>>(),
    }))
}

/// The list after a search, with a note where peaks of it are not used.
pub fn found(snapshot: &Snapshot, pattern: &str) -> Result<Value, String> {
    let mut value = list(snapshot, Some(pattern))?;
    let peaks = snapshot.peaks(pattern);
    if peaks.iter().any(|own| !own.used) {
        value["notes"] = json!([peaks::found(peaks)]);
    }
    Ok(value)
}

/// Where the planes of a peak reflect the other lines of the tube.
pub fn other_lines(
    snapshot: &Snapshot,
    asked: Option<&str>,
    at: f64,
    own: &[f64],
) -> Result<Value, String> {
    let pattern = pattern_name(snapshot, asked)?;
    let mut members = snapshot.experiment.patterns.iter();
    let member = members.find(|own| own.name == pattern);
    let setup = &member.ok_or_else(|| format!("no pattern {pattern}"))?.setup;
    let lines = emission::others(setup, own)?;
    let places = Places::of(&snapshot.experiment, &snapshot.params, &pattern)?;
    let d = places.spacing(places.unshifted(at));
    let d = d.ok_or_else(|| format!("{at} is not a place of a reflection"))?;
    let lines = lines.into_iter().map(|line| {
        json!({
            "line": line.name,
            "wavelength": line.wavelength,
            "two_theta": places.beside(at, line.wavelength),
        })
    });
    Ok(json!({
        "revision": snapshot.revision,
        "pattern": pattern,
        "d": d,
        "lines": lines.collect::<Vec<_>>(),
    }))
}

/// The list of a pattern as the file `path`: by its ending the input of a program that looks for a
/// cell, with the peaks that are in use and the shifts taken off, or else a table.
pub fn file(snapshot: &Snapshot, asked: Option<&str>, path: &Path) -> Result<String, String> {
    let Some(program) = IndexingProgram::of(path) else {
        return text(snapshot, asked);
    };
    let pattern = pattern_name(snapshot, asked)?;
    let peaks = snapshot.peaks(&pattern);
    if peaks.is_empty() {
        return Err(format!("{pattern} has no list of peaks"));
    }
    let places = peaks::places(snapshot, &pattern)?;
    let wavelength = match places {
        Places::Angle { wavelength, .. } => Some(wavelength),
        Places::Detector { .. } => None,
    };
    let axis = axis(snapshot, &pattern);
    let line = |own: &peaks::Listed| {
        let spacing = |at: f64| places.spacing(places.unshifted(at));
        let d = spacing(own.peak.at)?;
        let within = own.tolerance(axis);
        let error = match wavelength {
            Some(_) => within,
            None => (spacing(own.peak.at + within)? - d).abs(),
        };
        let intensity = own.peak.area;
        Some(IndexingLine {
            d,
            error,
            intensity,
        })
    };
    let lines = peaks.iter().filter(|own| own.used);
    let lines = lines.filter_map(line).collect();
    program.input(&IndexingList {
        name: pattern,
        wavelength,
        lines,
    })
}

/// The list of a pattern as a table; `used` is 1 or 0.
pub fn text(snapshot: &Snapshot, asked: Option<&str>) -> Result<String, String> {
    let pattern = pattern_name(snapshot, asked)?;
    let peaks = snapshot.peaks(&pattern);
    if peaks.is_empty() {
        return Err(format!("{pattern} has no list of peaks"));
    }
    let spacings = peaks::spacings(snapshot, &pattern);
    let d: Vec<f64> = spacings.iter().map(|d| d.unwrap_or(f64::NAN)).collect();
    let axis = axis(snapshot, &pattern);
    let within: Vec<f64> = peaks.iter().map(|own| own.tolerance(axis)).collect();
    let column = |of: fn(&peaks::Listed) -> f64| peaks.iter().map(of).collect::<Vec<f64>>();
    Ok(braggfit_io::table(
        &[
            axis.column(),
            "esd",
            "d",
            "fwhm",
            "fwhm_esd",
            "height",
            "height_esd",
            "area",
            "used",
            "within",
        ],
        &[
            &column(|own| own.peak.at),
            &column(|own| own.peak.at_esd),
            &d,
            &column(|own| own.peak.fwhm),
            &column(|own| own.peak.fwhm_esd),
            &column(|own| own.peak.height),
            &column(|own| own.peak.height_esd),
            &column(|own| own.peak.area),
            &column(|own| f64::from(u8::from(own.used))),
            &within,
        ],
    ))
}
