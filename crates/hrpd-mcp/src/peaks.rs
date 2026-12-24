//! The tools for the peaks of a pattern.

use hrpd_project::axis::Axis;
use hrpd_project::peaks::{self, PeakEdit};
use hrpd_project::{Project, Snapshot};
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
}

impl FindPeaks {
    pub fn search(&self) -> peaks::Search {
        let usual = peaks::Search::default();
        peaks::Search {
            significance: self.significance.unwrap_or(usual.significance),
            width: self.width,
            from: self.from,
            to: self.to,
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
    let column = axis(snapshot, &pattern).column();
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
        })
    });
    Ok(json!({
        "revision": snapshot.revision,
        "pattern": pattern,
        "peaks": shown.collect::<Vec<_>>(),
    }))
}

/// The list of a pattern as a file; `used` is 1 or 0.
pub fn text(snapshot: &Snapshot, asked: Option<&str>) -> Result<String, String> {
    let pattern = pattern_name(snapshot, asked)?;
    let peaks = snapshot.peaks(&pattern);
    if peaks.is_empty() {
        return Err(format!("{pattern} has no list of peaks"));
    }
    let spacings = peaks::spacings(snapshot, &pattern);
    let d: Vec<f64> = spacings.iter().map(|d| d.unwrap_or(f64::NAN)).collect();
    let column = |of: fn(&peaks::Listed) -> f64| peaks.iter().map(of).collect::<Vec<f64>>();
    Ok(hrpd_io::table(
        &[
            axis(snapshot, &pattern).column(),
            "esd",
            "d",
            "fwhm",
            "fwhm_esd",
            "height",
            "height_esd",
            "area",
            "used",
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
        ],
    ))
}
