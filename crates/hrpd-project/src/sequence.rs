//! One model refined against file after file.

use std::fmt::Write as _;
use std::fs::File;
use std::io::Write as _;
use std::path::{Path, PathBuf};
use std::sync::Arc;

use hrpd_engine::{Control, EngineError, Experiment, Outcome, Params, State, Status};
use hrpd_io::Pattern;
use serde::{Deserialize, Serialize};

use crate::guard::guarded;
use crate::job::End;
use crate::{Method, ProjectError, Report, Snapshot, UNEXPLAINED, refined};

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Sequence {
    pub method: Method,
    /// Whose data the files take the place of; may be left out if there is only one.
    pub pattern: Option<String>,
    /// Each is cut to the range of the data it replaces.
    pub files: Vec<PathBuf>,
    pub start: Start,
    /// CSV file with a line for each file, written as soon as this is done.
    pub table: Option<PathBuf>,
}

/// Where the refinement of a file starts.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Start {
    /// At the result of the last file that was accepted.
    Last,
    /// At the snapshot, for every file.
    Initial,
}

#[derive(Clone, Debug)]
pub struct FileResult {
    pub path: PathBuf,
    /// Position of the file whose result it started from; `None`: the snapshot.
    pub start: Option<usize>,
    pub end: FileEnd,
}

#[derive(Clone, Debug)]
pub enum FileEnd {
    Accepted(FileFit),
    /// The fit ended, but without converging or on a false minimum.
    Rejected(FileFit),
    Failed(String),
}

#[derive(Clone, Debug)]
pub struct FileFit {
    pub report: Report,
    pub params: Params,
}

impl Sequence {
    /// The position of the pattern that takes the files.
    fn member(&self, experiment: &Experiment) -> Result<usize, ProjectError> {
        let refuse = |reason: String| Err(ProjectError::Refused(reason));
        match (&self.pattern, &experiment.patterns[..]) {
            (None, [_]) => Ok(0),
            (None, _) => refuse("name the pattern that the files belong to".into()),
            (Some(name), patterns) => match patterns.iter().position(|m| m.name == *name) {
                Some(position) => Ok(position),
                None => refuse(format!("no pattern is named {name}")),
            },
        }
    }

    pub(crate) fn check(&self, snapshot: &Snapshot) -> Result<(), ProjectError> {
        self.member(&snapshot.experiment)?;
        if self.files.is_empty() {
            return Err(ProjectError::Refused("a sequence needs files".into()));
        }
        if let Some(table) = &self.table {
            let real = |path: &Path| path.canonicalize().ok();
            if real(table)
                .is_some_and(|table| self.files.iter().any(|f| real(f) == Some(table.clone())))
            {
                return Err(ProjectError::Refused(format!(
                    "{} is one of the files to refine",
                    table.display()
                )));
            }
        }
        Ok(())
    }

    pub(crate) fn run(
        &self,
        snapshot: &Snapshot,
        control: &Control,
        fit: impl Fn(&Snapshot) -> Result<Outcome, EngineError>,
        report: impl Fn(FileResult),
    ) -> End {
        let member = match self.member(&snapshot.experiment) {
            Ok(member) => member,
            Err(error) => return End::Failed(error.to_string()),
        };
        let mut table = None;
        if let Some(path) = &self.table {
            match Table::new(path, self.method, snapshot) {
                Ok(new) => table = Some(new),
                Err(error) => return End::Failed(error.to_string()),
            }
        }
        let mut broken = None;
        let mut last: Option<(usize, Snapshot)> = None;
        for (index, path) in self.files.iter().enumerate() {
            if control.is_cancelled() {
                return End::Sequence {
                    cancelled: true,
                    table: broken,
                };
            }
            let (start, from) = match (&last, self.start) {
                (Some((position, from)), Start::Last) => (Some(*position), from),
                _ => (None, snapshot),
            };
            let result = guarded::<_, String>(|| {
                let from = with_data(from, member, path)?;
                let outcome = fit(&from).map_err(|error| error.to_string())?;
                Ok((from, outcome))
            });
            let end = match result {
                Err(reason) => FileEnd::Failed(reason),
                Ok((_, outcome)) if outcome.status == Status::Cancelled => {
                    return End::Sequence {
                        cancelled: true,
                        table: broken,
                    };
                }
                Ok((from, outcome)) => {
                    let fitted = FileFit {
                        report: (&outcome).into(),
                        params: outcome.params.clone(),
                    };
                    let explained = outcome.factors.unexplained <= UNEXPLAINED;
                    if outcome.status == Status::Converged && explained {
                        last = Some((index, refined(&from, self.method, &outcome)));
                        FileEnd::Accepted(fitted)
                    } else {
                        FileEnd::Rejected(fitted)
                    }
                }
            };
            let result = FileResult {
                path: path.clone(),
                start,
                end,
            };
            if let Some(open) = &mut table
                && let Err(error) = open.add(&result, &self.files)
            {
                broken = Some(error.to_string());
                table = None;
            }
            report(result);
        }
        End::Sequence {
            cancelled: false,
            table: broken,
        }
    }
}

fn with_data(from: &Snapshot, member: usize, path: &Path) -> Result<Snapshot, String> {
    let read = Pattern::read(path).map_err(|error| error.to_string())?;
    let mut next = from.clone();
    let pattern = &from.experiment.patterns[member].name;
    let x = &from.measured(pattern).expect("a pattern of it").two_theta;
    // Half a step more, so that a grid moved by less than that keeps its number of points.
    let (first, last) = (0.5 * (x[1] - x[0]), 0.5 * (x[x.len() - 1] - x[x.len() - 2]));
    let data = read.window(x[0] - first, x[x.len() - 1] + last);
    if data.two_theta.len() < 2 {
        return Err("no data in the range of the pattern".into());
    }
    let regions = from.excluded(pattern).to_vec();
    next.observe(pattern, Arc::new(data), regions)
        .map_err(|error| error.to_string())?;
    Ok(next)
}

struct Table {
    file: File,
    path: PathBuf,
    values: Vec<String>,
    /// Pattern and phase.
    fractions: Vec<(String, String)>,
}

impl Table {
    fn new(path: &Path, method: Method, snapshot: &Snapshot) -> Result<Self, ProjectError> {
        let params = snapshot.params.iter();
        let refined = params.filter(|(_, param)| param.state != State::Fixed);
        let values: Vec<String> = refined.map(|(name, _)| name.clone()).collect();
        let mut fractions = Vec::new();
        if method == Method::Rietveld {
            for member in &snapshot.experiment.patterns {
                let phases = &member.setup.phases;
                for phase in phases.iter().filter(|_| phases.len() > 1) {
                    fractions.push((member.name.clone(), phase.name.clone()));
                }
            }
        }
        let mut names: Vec<String> = [
            "file",
            "result",
            "started_from",
            "iterations",
            "Rp_percent",
            "Rwp_percent",
            "Rexp_percent",
            "chi2",
        ]
        .map(str::to_owned)
        .into();
        let columns = values.iter().cloned();
        let columns = columns.chain(fractions.iter().map(|(p, f)| format!("{p}/{f}/fraction")));
        for name in columns {
            names.extend([name.clone(), format!("{name} esd")]);
        }
        names.push("message".into());
        let mut table = Self {
            file: File::create(path).map_err(ProjectError::io(path))?,
            path: path.to_owned(),
            values,
            fractions,
        };
        table.line(&names)?;
        Ok(table)
    }

    fn line(&mut self, fields: &[String]) -> Result<(), ProjectError> {
        let mut line = String::new();
        for (index, field) in fields.iter().enumerate() {
            let comma = if index == 0 { "" } else { "," };
            // RFC 4180.
            let _ = match field.contains([',', '"', '\n', '\r']) {
                true => write!(line, "{comma}\"{}\"", field.replace('"', "\"\"")),
                false => write!(line, "{comma}{field}"),
            };
        }
        line.push('\n');
        let written = self.file.write_all(line.as_bytes());
        written.map_err(ProjectError::io(&self.path))
    }

    fn add(&mut self, result: &FileResult, files: &[PathBuf]) -> Result<(), ProjectError> {
        let start = result
            .start
            .map_or_else(|| "snapshot".into(), |i| files[i].display().to_string());
        let (kind, fit, message) = match &result.end {
            FileEnd::Accepted(fit) => ("accepted", Some(fit), String::new()),
            FileEnd::Rejected(fit) => {
                let message = match &fit.report.status {
                    Status::NotConverged(reason) => reason.clone(),
                    _ => format!(
                        "false minimum: {:.0} % of the peaks unexplained",
                        100.0 * fit.report.factors.unexplained
                    ),
                };
                ("rejected", Some(fit), message)
            }
            FileEnd::Failed(reason) => ("failed", None, reason.clone()),
        };
        let mut fields = vec![result.path.display().to_string(), kind.into(), start];
        let pair = |value: f64, esd: Option<f64>| {
            [
                value.to_string(),
                esd.map_or_else(String::new, |esd| esd.to_string()),
            ]
        };
        if let Some(FileFit { report, .. }) = fit {
            let f = &report.factors;
            fields.push(report.iterations.to_string());
            fields.extend(
                [100.0 * f.rp, 100.0 * f.rwp, 100.0 * f.rexp, f.chi2].map(|v| v.to_string()),
            );
            for name in &self.values {
                let found = report.values.iter().find(|value| value.name == *name);
                fields.extend(found.map_or_else(Default::default, |v| pair(v.value, v.esd)));
            }
            for (pattern, phase) in &self.fractions {
                let mut patterns = report.patterns.iter().filter(|p| p.name == *pattern);
                let found = patterns.find_map(|p| p.fractions.iter().find(|f| f.phase == *phase));
                fields.extend(found.map_or_else(Default::default, |f| pair(f.value, f.esd)));
            }
        } else {
            let empty = 5 + 2 * (self.values.len() + self.fractions.len());
            fields.resize(fields.len() + empty, String::new());
        }
        fields.push(message);
        self.line(&fields)
    }
}

#[cfg(test)]
mod tests {
    use std::cell::RefCell;

    use super::*;
    use crate::Project;

    #[test]
    fn a_panic_fails_its_file_only() {
        let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/version-12.json");
        let snapshot = Project::open(&data).unwrap().snapshot();
        let x = &snapshot.experiment.patterns[0].setup.data.two_theta;
        let file = std::env::temp_dir().join(format!("hrpd-panic-{}.xy", std::process::id()));
        let lines: Vec<String> = x.iter().map(|x| format!("{x} 1")).collect();
        std::fs::write(&file, lines.join("\n")).unwrap();
        let sequence = Sequence {
            method: Method::Rietveld,
            pattern: Some(snapshot.experiment.patterns[0].name.clone()),
            files: vec![file.clone(); 2],
            start: Start::Last,
            table: None,
        };
        let messages = RefCell::new(Vec::new());
        let end = sequence.run(
            &snapshot,
            &Control::default(),
            |_| match messages.borrow().len() {
                0 => panic!("index {} is out of range", 7),
                _ => Err(EngineError::NoWeighting),
            },
            |result| match result.end {
                FileEnd::Failed(message) => messages.borrow_mut().push(message),
                other => panic!("{other:?}"),
            },
        );
        std::fs::remove_file(&file).unwrap();
        assert!(matches!(
            end,
            End::Sequence {
                cancelled: false,
                ..
            }
        ));
        assert_eq!(
            messages.into_inner(),
            [
                "the calculation panicked: index 7 is out of range".to_owned(),
                EngineError::NoWeighting.to_string(),
            ]
        );
    }
}
