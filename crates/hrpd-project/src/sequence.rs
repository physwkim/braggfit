//! One model refined against file after file.

use std::fmt::Write as _;
use std::fs::File;
use std::io::Write as _;
use std::path::{Path, PathBuf};
use std::sync::Arc;

use hrpd_engine::{Control, EngineError, Experiment, Outcome, Params, RFactors, State, Status};
use hrpd_io::Pattern;
use serde::{Deserialize, Serialize};

use crate::guard::guarded;
use crate::job::End;
use crate::nexus::{self, Data, Group};
use crate::{
    Method, ProjectError, Report, Snapshot, UNEXPLAINED, container, refined, results, units,
};

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Sequence {
    pub method: Method,
    /// Whose data the files take the place of; may be left out if there is only one.
    pub pattern: Option<String>,
    /// Each is cut to the range of the data it replaces.
    pub files: Vec<PathBuf>,
    pub start: Start,
    /// CSV file with a line for each file, written as soon as this is done. At the end the same
    /// goes into an HDF5 file at [`Sequence::beside`].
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
    /// The HDF5 file that is made with `table`. Its name is not the one that a project gets.
    #[must_use]
    pub fn beside(table: &Path) -> PathBuf {
        let stem = table.file_stem().unwrap_or_default().to_string_lossy();
        table.with_file_name(format!("{stem}-sequence.h5"))
    }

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
            let refuse = |path: &Path, reason: &str| {
                let text = format!("{} {reason}", path.display());
                Err(ProjectError::Refused(text))
            };
            let real = |path: &Path| path.canonicalize().ok();
            let beside = Self::beside(table);
            for made in [table, &beside] {
                let own = real(made);
                if own.is_some() && self.files.iter().any(|file| real(file) == own) {
                    return refuse(made, "is one of the files to refine");
                }
            }
            let filled = beside.metadata().is_ok_and(|file| file.len() > 0);
            if filled && !container::has_group(&beside, ENTRY) {
                let reason = "goes with the table, but there is a file of another kind already";
                return refuse(&beside, reason);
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
        let cancelled = self.each(snapshot, member, control, fit, |result| {
            if let Some(table) = &mut table {
                table.add(&result, &self.files);
            }
            report(result);
        });
        End::Sequence {
            cancelled,
            table: table.and_then(|table| table.finish(snapshot)),
        }
    }

    /// Whether it was cancelled.
    fn each(
        &self,
        snapshot: &Snapshot,
        member: usize,
        control: &Control,
        fit: impl Fn(&Snapshot) -> Result<Outcome, EngineError>,
        mut report: impl FnMut(FileResult),
    ) -> bool {
        let mut last: Option<(usize, Snapshot)> = None;
        for (index, path) in self.files.iter().enumerate() {
            if control.is_cancelled() {
                return true;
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
                    return true;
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
            report(result);
        }
        false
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

/// The entry of the HDF5 file.
const ENTRY: &str = "sequence";

/// With its esd.
type Measured = Option<(f64, Option<f64>)>;

struct Table {
    file: File,
    path: PathBuf,
    method: Method,
    values: Vec<String>,
    /// Pattern and phase.
    fractions: Vec<(String, String)>,
    done: Vec<Row>,
    /// Why the CSV file ends early.
    broken: Option<String>,
}

/// What became of one file.
struct Row {
    file: String,
    result: &'static str,
    started_from: String,
    /// The number of iterations and the R values.
    fit: Option<(usize, RFactors)>,
    /// Those of the parameters and then of the fractions, none without a fit.
    values: Vec<Measured>,
    message: String,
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
        let mut table = Self {
            file: File::create(path).map_err(ProjectError::io(path))?,
            path: path.to_owned(),
            method,
            values,
            fractions,
            done: Vec::new(),
            broken: None,
        };
        for name in table.columns() {
            names.extend([name.clone(), format!("{name} esd")]);
        }
        names.push("message".into());
        table.line(&names)?;
        Ok(table)
    }

    fn columns(&self) -> Vec<String> {
        let fractions = self.fractions.iter();
        let fractions = fractions.map(|(pattern, phase)| format!("{pattern}/{phase}/fraction"));
        self.values.iter().cloned().chain(fractions).collect()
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

    fn add(&mut self, result: &FileResult, files: &[PathBuf]) {
        let row = self.row(result, files);
        if self.broken.is_none() {
            let written = self.line(&row.fields());
            self.broken = written.err().map(|error| error.to_string());
        }
        self.done.push(row);
    }

    fn row(&self, result: &FileResult, files: &[PathBuf]) -> Row {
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
        let report = fit.map(|fit| &fit.report);
        let values = self.values.iter().map(|name| {
            let found = report?.values.iter().find(|value| value.name == *name)?;
            Some((found.value, found.esd))
        });
        let fractions = self.fractions.iter().map(|(pattern, phase)| {
            let mut patterns = report?.patterns.iter().filter(|p| p.name == *pattern);
            let found = patterns.find_map(|p| p.fractions.iter().find(|f| f.phase == *phase))?;
            Some((found.value, found.esd))
        });
        Row {
            file: result.path.display().to_string(),
            result: kind,
            started_from: result
                .start
                .map_or_else(|| "snapshot".into(), |i| files[i].display().to_string()),
            fit: report.map(|report| (report.iterations, report.factors)),
            values: values.chain(fractions).collect(),
            message,
        }
    }

    /// Makes the HDF5 file. What went wrong, there or with the CSV file.
    fn finish(self, snapshot: &Snapshot) -> Option<String> {
        let beside = Sequence::beside(&self.path);
        let made = crate::file::replace(&beside, |new| {
            let made = guarded(|| {
                let file = container::create(new)?;
                nexus::write_root(&file, &[self.entry(snapshot)])
                    .and_then(|()| file.close())
                    .map_err(|error| error.to_string())
            });
            made.map_err(|reason| ProjectError::File {
                path: beside.display().to_string(),
                reason: format!("not written: {reason}"),
            })
        });
        let reasons = [self.broken, made.err().map(|error| error.to_string())];
        let reasons: Vec<String> = reasons.into_iter().flatten().collect();
        (!reasons.is_empty()).then(|| reasons.join("; "))
    }

    fn entry(&self, snapshot: &Snapshot) -> Group {
        let texts = |of: fn(&Row) -> &str| {
            let texts = self.done.iter().map(|row| of(row).to_owned());
            Data::Texts(texts.collect())
        };
        let numbers = |of: &dyn Fn(&Row) -> Option<f64>| {
            let numbers = self.done.iter().map(|row| of(row).unwrap_or(f64::NAN));
            Data::Numbers(numbers.collect())
        };
        let mut entry = Group::new(ENTRY, "NXentry");
        entry.attribute("default", "data");
        entry.field(
            "title",
            Data::Text("one model refined against file after file".into()),
        );
        entry.add(results::process(self.method));

        let mut data = Group::new("data", "NXdata");
        data.attribute("axes", vec!["number".to_owned()]);
        let about = "position of the file in the sequence, from 1";
        let about = vec![("long_name", about.into())];
        data.described(
            "number",
            Data::Counts((1..=self.done.len() as u64).collect()),
            about,
        );
        let mut names = Vec::new();
        for (index, column) in self.columns().iter().enumerate() {
            let name = data.free_name(column);
            let mut about = vec![("long_name", column.clone())];
            let unit = match index < self.values.len() {
                true => units::unit(&snapshot.experiment, column).unwrap_or_default(),
                false => "",
            };
            if !unit.is_empty() {
                about.push(("units", unit.into()));
            }
            let own = |row: &Row| row.values[index];
            data.described(&name, numbers(&|row| Some(own(row)?.0)), about);
            let esds = numbers(&|row| own(row)?.1);
            data.field(&format!("{name}_errors"), esds);
            names.push(name);
        }
        let shown = names.split_first();
        if let Some((first, others)) = shown {
            data.attribute("signal", first.clone());
            data.attribute("auxiliary_signals", others.to_vec());
        }
        entry.add(data);

        let mut files = Group::new("files", "NXcollection");
        files.attribute("description", "one line for each file in every column");
        files.field("file", texts(|row| &row.file));
        files.field("result", texts(|row| row.result));
        files.field("started_from", texts(|row| &row.started_from));
        files.field("message", texts(|row| &row.message));
        let of = |factor: fn(&RFactors) -> f64| numbers(&|row| Some(factor(&row.fit.as_ref()?.1)));
        files.field(
            "iterations",
            numbers(&|row| Some(row.fit.as_ref()?.0 as f64)),
        );
        let about = || vec![("description", "as a fraction, not in percent".into())];
        files.described("Rp", of(|factors| factors.rp), about());
        files.described("Rwp", of(|factors| factors.rwp), about());
        files.described("Rexp", of(|factors| factors.rexp), about());
        files.field("chi2", of(|factors| factors.chi2));
        entry.add(files);
        entry
    }
}

impl Row {
    fn fields(&self) -> Vec<String> {
        let mut fields = vec![
            self.file.clone(),
            self.result.to_owned(),
            self.started_from.clone(),
        ];
        match &self.fit {
            Some((iterations, f)) => {
                fields.push(iterations.to_string());
                let factors = [100.0 * f.rp, 100.0 * f.rwp, 100.0 * f.rexp, f.chi2];
                fields.extend(factors.map(|value| value.to_string()));
            }
            None => fields.extend([const { String::new() }; 5]),
        }
        let text = |value: Option<f64>| value.map_or_else(String::new, |value| value.to_string());
        for value in &self.values {
            fields.extend([text(value.map(|v| v.0)), text(value.and_then(|v| v.1))]);
        }
        fields.push(self.message.clone());
        fields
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
