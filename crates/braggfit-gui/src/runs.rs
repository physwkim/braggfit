//! What became of the files of a sequence.

use braggfit_mcp::view;
use braggfit_project::{FileEnd, FileResult, JobStatus};

use crate::picture::span;

#[derive(Clone, Debug, PartialEq)]
pub struct FileRow {
    pub name: String,
    pub accepted: bool,
    pub rwp_percent: Option<f64>,
    pub chi2: Option<f64>,
    /// Why it was not accepted.
    pub reason: Option<String>,
    /// Whether the Rwp is far above the lowest before.
    pub risen: bool,
    /// What speaks against one that was.
    pub warnings: Vec<String>,
    /// What the files before it did not say already.
    pub notes: Vec<String>,
}

pub fn rows(status: &JobStatus) -> Vec<FileRow> {
    let row = |file: &FileResult| {
        let (accepted, fit, reason) = match &file.end {
            FileEnd::Accepted(fit) => (true, Some(fit), None),
            FileEnd::Rejected(fit) => {
                let problems = view::problems(&fit.report, &status.snapshot.experiment);
                let first = problems.into_iter().next().map(|problem| problem.text);
                (false, Some(fit), Some(first.unwrap_or("rejected".into())))
            }
            FileEnd::Failed(reason) => (false, None, Some(reason.clone())),
        };
        FileRow {
            name: file.item.short().replace(" frame ", " #"),
            accepted,
            rwp_percent: fit.map(|fit| 100.0 * fit.report.factors.rwp),
            chi2: fit.map(|fit| fit.report.factors.chi2),
            reason,
            risen: file.rise.is_some_and(|rise| rise.warned()),
            warnings: file.warnings(),
            notes: file.notes.clone(),
        }
    };
    status.files.iter().map(|file| row(file)).collect()
}

/// Of the quantities that the fits have a value for, [`braggfit_project::RWP`] first.
pub fn names(status: &JobStatus) -> Vec<String> {
    let mut names: Vec<String> = Vec::new();
    for file in &status.files {
        if let FileEnd::Accepted(fit) | FileEnd::Rejected(fit) = &file.end {
            for (name, ..) in fit.quantities() {
                if !names.contains(&name) {
                    names.push(name);
                }
            }
        }
    }
    names
}

/// What was given for the files and what they say of themselves, as the axis to plot against.
pub fn given(status: &JobStatus) -> Vec<String> {
    let mut names = Vec::new();
    for (quantity, _) in status.files.iter().flat_map(|file| file.quantities()) {
        let name = quantity.to_string();
        if !names.contains(&name) {
            names.push(name);
        }
    }
    names
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct Series {
    /// Number of the file, from 1, or what it says of itself.
    pub at: Vec<f64>,
    pub value: Vec<f64>,
    pub esd: Vec<f64>,
    /// Whether the file has a warning.
    pub warned: Vec<bool>,
    /// Where the Rwp begins to be far above the lowest.
    pub starts: Vec<f64>,
}

impl Series {
    /// Those with a warning, or those without.
    pub fn of(&self, warned: bool) -> Self {
        let chosen = |values: &[f64]| {
            let pairs = values.iter().zip(&self.warned);
            pairs
                .filter(|(_, w)| **w == warned)
                .map(|(v, _)| *v)
                .collect()
        };
        Self {
            at: chosen(&self.at),
            value: chosen(&self.value),
            esd: chosen(&self.esd),
            ..Self::default()
        }
    }
}

/// A parameter in the files that were accepted, against one of [`given`] or the number of the file.
pub fn series(status: &JobStatus, name: &str, against: Option<&str>) -> Series {
    let mut series = Series::default();
    for (index, file) in status.files.iter().enumerate() {
        if !matches!(file.end, FileEnd::Accepted(_)) {
            continue;
        }
        let at = match against {
            None => Some(index as f64 + 1.0),
            Some(name) => file.given(name),
        };
        let Some(at) = at else {
            continue;
        };
        if file.rise.is_some_and(|rise| rise.warned() && rise.starts) {
            series.starts.push(at);
        }
        if let Some((value, esd)) = value(file, name) {
            series.at.push(at);
            series.value.push(value);
            series.esd.push(esd.unwrap_or_default());
            series.warned.push(!file.warnings().is_empty());
        }
    }
    series
}

/// With its esd, whether or not the file was accepted.
pub fn value(file: &FileResult, name: &str) -> Option<(f64, Option<f64>)> {
    let (FileEnd::Accepted(fit) | FileEnd::Rejected(fit)) = &file.end else {
        return None;
    };
    let mut all = fit.quantities().into_iter();
    all.find(|own| own.0 == name)
        .map(|(_, value, esd)| (value, esd))
}

/// Limits of the axis of the values, with their esds.
pub fn height(series: &Series) -> Option<(f64, f64)> {
    let pairs = series.value.iter().zip(&series.esd);
    let ends: Vec<f64> = pairs.flat_map(|(v, e)| [v - e, v + e]).collect();
    let (low, high) = span(&ends)?;
    let size = low.abs().max(high.abs());
    // A narrower axis would show how they were rounded.
    Some(match high - low < 1e-6 * size {
        true => (low - size / 100.0, high + size / 100.0),
        false => (low, high),
    })
}

/// For a narrow column.
pub fn short(value: f64) -> String {
    match value.abs() {
        large if large >= 1e6 => format!("{value:.1e}"),
        large if large >= 1e3 => format!("{value:.0}"),
        _ => format!("{value:.2}"),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_axis_holds_the_values_with_their_esds() {
        let series = Series {
            at: vec![1.0, 2.0],
            value: vec![5.0, 6.0],
            esd: vec![0.5, 0.25],
            ..Series::default()
        };
        let (low, high) = height(&series).unwrap();
        assert!(low <= 4.5 && high >= 6.25);
        assert!(low > 3.0 && high < 8.0);
        assert_eq!(height(&Series::default()), None);
    }

    #[test]
    fn rounding_alone_does_not_make_an_axis() {
        let of = |value: [f64; 2]| {
            let series = Series {
                at: vec![1.0, 2.0],
                value: value.to_vec(),
                esd: vec![0.0; 2],
                ..Series::default()
            };
            height(&series).unwrap()
        };
        let (low, high) = of([9.94, 9.94 + 2e-14]);
        assert!(low < 9.9 && high > 9.98);
        let (low, high) = of([4.1569, 4.1570]);
        assert!(high - low < 1.2e-4);
    }

    #[test]
    fn a_large_chi2_fits_its_column() {
        for (value, text) in [
            (1.234, "1.23"),
            (999.99, "999.99"),
            (103_380.4, "103380"),
            (2.5e7, "2.5e7"),
        ] {
            assert_eq!(short(value), text);
        }
    }
}
