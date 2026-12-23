//! What became of the files of a sequence.

use hrpd_mcp::view;
use hrpd_project::{FileEnd, FileResult, JobStatus};

use crate::picture::span;

#[derive(Clone, Debug, PartialEq)]
pub struct FileRow {
    pub name: String,
    pub accepted: bool,
    pub rwp_percent: Option<f64>,
    pub chi2: Option<f64>,
    /// Why it was not accepted.
    pub reason: Option<String>,
    /// What the files before it did not say already.
    pub notes: Vec<String>,
}

/// What the results are of.
pub fn what(status: &JobStatus) -> &'static str {
    match status.files.iter().any(|file| file.item.frame.is_some()) {
        true => "frames",
        false => "files",
    }
}

pub fn rows(status: &JobStatus) -> Vec<FileRow> {
    let row = |file: &FileResult| {
        let path = &file.item.path;
        let name = path.file_name().unwrap_or(path.as_os_str());
        let frame = file.item.frame.map(|frame| format!(" #{frame}"));
        let (accepted, fit, reason) = match &file.end {
            FileEnd::Accepted(fit) => (true, Some(fit), None),
            FileEnd::Rejected(fit) => {
                let problems = view::problems(&fit.report);
                let first = problems.into_iter().next();
                (false, Some(fit), Some(first.unwrap_or("rejected".into())))
            }
            FileEnd::Failed(reason) => (false, None, Some(reason.clone())),
        };
        FileRow {
            name: name.to_string_lossy().into_owned() + &frame.unwrap_or_default(),
            accepted,
            rwp_percent: fit.map(|fit| 100.0 * fit.report.factors.rwp),
            chi2: fit.map(|fit| fit.report.factors.chi2),
            reason,
            notes: file.notes.clone(),
        }
    };
    status.files.iter().map(|file| row(file)).collect()
}

/// Names that the fits have a value for.
pub fn names(status: &JobStatus) -> Vec<String> {
    let mut names: Vec<String> = Vec::new();
    for file in &status.files {
        if let FileEnd::Accepted(fit) | FileEnd::Rejected(fit) = &file.end {
            let values = fit.report.values.iter();
            for value in values {
                if !names.contains(&value.name) {
                    names.push(value.name.clone());
                }
            }
        }
    }
    names
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct Series {
    /// Number of the file, from 1.
    pub file: Vec<f64>,
    pub value: Vec<f64>,
    pub esd: Vec<f64>,
}

/// A parameter in the files that were accepted.
pub fn series(status: &JobStatus, name: &str) -> Series {
    let mut series = Series::default();
    for (index, file) in status.files.iter().enumerate() {
        let FileEnd::Accepted(fit) = &file.end else {
            continue;
        };
        if let Some(value) = fit.report.values.iter().find(|value| value.name == name) {
            series.file.push(index as f64 + 1.0);
            series.value.push(value.value);
            series.esd.push(value.esd.unwrap_or_default());
        }
    }
    series
}

/// With its esd, whether or not the file was accepted.
pub fn value(file: &FileResult, name: &str) -> Option<(f64, Option<f64>)> {
    let (FileEnd::Accepted(fit) | FileEnd::Rejected(fit)) = &file.end else {
        return None;
    };
    let mut values = fit.report.values.iter();
    let value = values.find(|value| value.name == name)?;
    Some((value.value, value.esd))
}

/// Limits of the axis of the values, with their esds.
pub fn height(series: &Series) -> Option<(f64, f64)> {
    let pairs = series.value.iter().zip(&series.esd);
    let ends: Vec<f64> = pairs.flat_map(|(v, e)| [v - e, v + e]).collect();
    span(&ends)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_axis_holds_the_values_with_their_esds() {
        let series = Series {
            file: vec![1.0, 2.0],
            value: vec![5.0, 6.0],
            esd: vec![0.5, 0.25],
        };
        let (low, high) = height(&series).unwrap();
        assert!(low <= 4.5 && high >= 6.25);
        assert!(low > 3.0 && high < 8.0);
        assert_eq!(height(&Series::default()), None);
    }
}
