//! One model refined against file after file.

use std::collections::BTreeSet;
use std::fmt::Write as _;
use std::fs::File;
use std::hash::{DefaultHasher, Hash as _, Hasher as _};
use std::io::Write as _;
use std::path::{Path, PathBuf};
use std::sync::Arc;

use crate::engine::{
    Control, EngineError, Experiment, Outcome, Params, RFactors, State, Status, Value, Volume,
};
use crate::io::{Loaded, Quantity, quantities};
use serde::{Deserialize, Serialize};

use crate::project::azint::{self, Frames, Item};
use crate::project::beside_lines::with_lines;
use crate::project::bragg::held;
use crate::project::guard::guarded;
use crate::project::job::End;
use crate::project::nexus::{self, Data, Group};
use crate::project::notes::sorted;
use crate::project::summary::{self, Summary};
use crate::project::tally::NAMED;
use crate::project::{
    Axis, Method, ProjectError, Report, Snapshot, Tally, UNEXPLAINED, container, refined, results,
};

/// What [`Sequence::rwp_factor`] is unless someone chooses another.
pub const RWP_FACTOR: f64 = 1.5;

fn rwp_factor() -> f64 {
    RWP_FACTOR
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Sequence {
    pub method: Method,
    /// Whose data the files take the place of; may be left out if there is only one.
    pub pattern: Option<String>,
    /// Each is cut to the range of the data it replaces.
    pub files: Vec<PathBuf>,
    /// Of further patterns, whose data change together with those of `pattern`. A pattern that is
    /// not named keeps its data.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub others: Vec<FilesOf>,
    /// Of files with more than one frame, each frame being a pattern as if it had its own file;
    /// `None`: all.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub frames: Option<Frames>,
    pub start: Start,
    /// An accepted pattern gets a warning if its Rwp is above the lowest one before it times this.
    #[serde(default = "rwp_factor")]
    pub rwp_factor: f64,
    /// For files that do not say it themselves.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub x_axis: Option<XAxis>,
    /// CSV file with a line for each pattern, written as soon as this is done. At the end the same
    /// goes into an HDF5 file at [`Sequence::beside`].
    pub table: Option<PathBuf>,
    /// Keeps every iteration of every file for [`crate::project::Job::cycles_of`].
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub cycles: bool,
}

/// The files of one more pattern of a sequence, as many as [`Sequence::files`] has.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct FilesOf {
    pub pattern: String,
    pub files: Vec<PathBuf>,
}

/// The file, or frame of one, of each pattern that changes: that of [`Sequence::files`], then in
/// the order of [`Sequence::others`].
pub(crate) type Together = Vec<Item>;

/// A quantity of which someone gives the value for every pattern of a sequence, such as the
/// temperature.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct XAxis {
    pub name: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub unit: Option<String>,
    /// In the order of the patterns.
    pub values: Vec<f64>,
}

impl XAxis {
    pub(crate) fn quantity(&self) -> Quantity {
        Quantity {
            name: self.name.clone(),
            unit: self.unit.clone(),
        }
    }

    /// The name with the unit.
    #[must_use]
    pub fn title(&self) -> String {
        self.quantity().to_string()
    }

    /// A value for each of `count` patterns, under a name.
    pub(crate) fn counted(&self, count: usize) -> Result<(), String> {
        let name = &self.name;
        if name.trim().is_empty() {
            return Err("the values for the x axis need a name".into());
        }
        if self.values.len() != count {
            return Err(format!(
                "{name} has {} values for {count} patterns",
                self.values.len()
            ));
        }
        if let Some(at) = self.values.iter().position(|value| !value.is_finite()) {
            return Err(format!("value {} of {name} is not a number", at + 1));
        }
        Ok(())
    }

    fn check(&self, count: usize, files: &[Quantity]) -> Result<(), String> {
        self.counted(count)?;
        let own = self.quantity().to_string();
        let mut taken = files.iter().map(Quantity::to_string);
        if own == MESSAGE || COLUMNS.contains(&&*own) || taken.any(|name| name == own) {
            return Err(format!(
                "the table has {own} already: give the values for the x axis another name"
            ));
        }
        Ok(())
    }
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
    pub item: Item,
    /// Those of [`Sequence::others`] refined together with it.
    pub others: Vec<Item>,
    /// Position of the pattern whose result it started from; `None`: the snapshot.
    pub start: Option<usize>,
    pub end: FileEnd,
    /// What the files say beside the points, such as the temperature; those of [`Self::others`] with
    /// the pattern before the name.
    pub values: Vec<(Quantity, f64)>,
    /// That of [`Sequence::x_axis`].
    pub x: Option<(Quantity, f64)>,
    /// Of an accepted pattern that has another one before it.
    pub rise: Option<Rise>,
    /// What the file says that a person has to know, unless the results before this one have it.
    pub notes: Vec<String>,
}

/// The Rwp of a pattern beside the lowest of those accepted before it. The lowest and not the last,
/// as a slow rise never jumps.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Rise {
    pub rwp: f64,
    pub lowest: f64,
    /// Number of the pattern with the lowest, from 1.
    pub at: usize,
    /// [`Sequence::rwp_factor`].
    pub factor: f64,
    /// Whether the accepted pattern before it had no warning of this kind.
    pub starts: bool,
}

impl Rise {
    #[must_use]
    pub fn warned(&self) -> bool {
        self.rwp > self.factor * self.lowest
    }

    #[must_use]
    pub fn ratio(&self) -> f64 {
        self.rwp / self.lowest
    }
}

impl FileResult {
    /// What it can be plotted against.
    pub fn quantities(&self) -> impl Iterator<Item = &(Quantity, f64)> {
        self.x.iter().chain(&self.values)
    }

    /// One of [`Self::quantities`] by its name with the unit.
    #[must_use]
    pub fn given(&self, name: &str) -> Option<f64> {
        let mut own = self.quantities();
        own.find(|(quantity, _)| quantity.to_string() == name)
            .map(|(_, value)| *value)
    }

    /// Those of an accepted pattern that a limit holds.
    pub fn at_bounds(&self) -> impl Iterator<Item = &Value> {
        let fit = match &self.end {
            FileEnd::Accepted(fit) => Some(fit),
            FileEnd::Rejected(_) | FileEnd::Failed(_) => None,
        };
        let values = fit.into_iter().flat_map(|fit| &fit.report.values);
        values.filter(|value| value.at_bound)
    }

    /// What speaks against the result of an accepted pattern.
    #[must_use]
    pub fn warnings(&self) -> Vec<String> {
        let mut found = Vec::new();
        if let Some(rise) = self.rise.filter(Rise::warned) {
            let starts = if rise.starts { "starts here: " } else { "" };
            found.push(format!(
                "{starts}Rwp is {:.2} times the lowest so far, {:.2} % at number {}",
                rise.ratio(),
                100.0 * rise.lowest,
                rise.at
            ));
        }
        let bounds = self.at_bounds();
        found.extend(bounds.map(|value| {
            let short = format!("{:.5e}", value.value)
                .parse()
                .unwrap_or(value.value);
            format!("{} at its bound {short}", value.name)
        }));
        found
    }
}

#[derive(Clone, Debug)]
pub enum FileEnd {
    Accepted(FileFit),
    /// The fit ended, but without converging or on a false minimum.
    Rejected(FileFit),
    Failed(String),
}

impl FileEnd {
    /// Why it was not accepted.
    #[must_use]
    pub fn refusal(&self) -> Option<String> {
        match self {
            Self::Accepted(_) => None,
            Self::Rejected(fit) => Some(match &fit.report.status {
                Status::NotConverged(reason) if reason == "max_iterations" => {
                    "not converged at the iteration limit".into()
                }
                Status::NotConverged(reason) => reason.clone(),
                _ => format!(
                    "false minimum: {:.0} % of the peaks unexplained",
                    100.0 * fit.report.factors.unexplained
                ),
            }),
            Self::Failed(reason) => Some(reason.clone()),
        }
    }
}

#[derive(Clone, Debug)]
pub struct FileFit {
    pub report: Report,
    /// Of the cells that were refined.
    pub volumes: Vec<Volume>,
    /// Without the calculated curves, which take far more room than the rest: [`Self::open`]
    /// makes them again.
    outcome: Arc<Outcome>,
    /// Of the data it was fitted to.
    data: u64,
}

/// A pattern of a sequence as if it had been refined alone.
#[derive(Clone, Debug)]
pub struct Opened {
    /// That of the sequence with the data and the values of this pattern.
    pub snapshot: Arc<Snapshot>,
    pub outcome: Outcome,
}

impl FileFit {
    fn new(mut outcome: Outcome, volumes: Vec<Volume>, data: u64) -> Self {
        for fitted in &mut outcome.patterns {
            fitted.calculated = Vec::new();
            fitted.background = Vec::new();
        }
        Self {
            report: (&outcome).into(),
            volumes,
            outcome: Arc::new(outcome),
            data,
        }
    }

    #[must_use]
    pub fn params(&self) -> &Params {
        &self.outcome.params
    }

    fn open(
        &self,
        file: &FileResult,
        sequence: &Sequence,
        about: &Snapshot,
    ) -> Result<Opened, String> {
        let members = sequence.members(&about.experiment);
        let members = members.map_err(|error| error.to_string())?;
        let items = std::iter::once(&file.item).chain(&file.others);
        let mut from = about.clone();
        for (&member, item) in members.iter().zip(items.clone()) {
            let read = Loaded::read(&item.path, item.frame).map_err(|error| error.to_string())?;
            from = with_data(&from, about, member, read)?.0;
        }
        if of_data(&from, &members) != self.data {
            let names: Vec<String> = items.map(Item::to_string).collect();
            let names = names.join(" or ");
            return Err(format!("{names} was changed since it was refined"));
        }
        let mut outcome = Outcome::clone(&self.outcome);
        let snapshot = refined(&from, sequence.method, &outcome);
        let experiment = snapshot.as_fitted();
        let areas = snapshot.extracted();
        let curves = crate::engine::calculate_extracted(&*experiment, &snapshot.params, areas)
            .map_err(|error| error.to_string())?;
        for (member, own) in experiment.patterns.iter().zip(curves) {
            let mut patterns = outcome.patterns.iter_mut();
            let Some(fitted) = patterns.find(|fitted| fitted.name == member.name) else {
                continue;
            };
            fitted.calculated = own.calculated;
            fitted.background = own.background;
        }
        Ok(Opened {
            snapshot: Arc::new(snapshot),
            outcome,
        })
    }
}

/// Tells whether data are the same.
fn of_data(snapshot: &Snapshot, members: &[usize]) -> u64 {
    let mut hasher = DefaultHasher::new();
    for &member in members {
        let data = &snapshot.experiment.patterns[member].setup.data;
        let sigma = data.sigma.as_deref().unwrap_or_default();
        for values in [&data.two_theta, &data.intensity, sigma] {
            values.len().hash(&mut hasher);
            values.iter().for_each(|v| v.to_bits().hash(&mut hasher));
        }
    }
    hasher.finish()
}

impl Sequence {
    /// The HDF5 file that is made with `table`. Its name is not the one that a project gets.
    #[must_use]
    pub fn beside(table: &Path) -> PathBuf {
        let stem = table.file_stem().unwrap_or_default().to_string_lossy();
        table.with_file_name(format!("{stem}-sequence.h5"))
    }

    /// Looks into the files.
    pub(crate) fn steps(&self) -> Result<Vec<Together>, ProjectError> {
        let lost: Vec<_> = self.every_file().filter(|file| !file.is_file()).collect();
        if !lost.is_empty() {
            let shown = lost.iter().take(NAMED);
            let shown: Vec<_> = shown.map(|file| file.display().to_string()).collect();
            let more = match lost.len() - shown.len() {
                0 => String::new(),
                more => format!(" and {more} more"),
            };
            let reason = format!("there is no file {}{more}", shown.join(", "));
            return Err(ProjectError::Refused(reason));
        }
        let own = azint::items(&self.files, self.frames).into_iter();
        let mut steps: Vec<Together> = own.map(|item| vec![item]).collect();
        for other in &self.others {
            let items = azint::items(&other.files, self.frames);
            if items.len() != steps.len() {
                let reason = format!(
                    "{} has {} files or frames for {}: they are refined together",
                    other.pattern,
                    items.len(),
                    steps.len()
                );
                return Err(ProjectError::Refused(reason));
            }
            for (step, item) in steps.iter_mut().zip(items) {
                step.push(item);
            }
        }
        Ok(steps)
    }

    /// The positions of the patterns that take the files, in the order of a [`Together`].
    fn members(&self, experiment: &Experiment) -> Result<Vec<usize>, ProjectError> {
        let patterns = &experiment.patterns;
        let named = |name: &String| match patterns.iter().position(|m| m.name == *name) {
            Some(position) => Ok(position),
            None => Err(ProjectError::Refused(format!("no pattern is named {name}"))),
        };
        let mut members = vec![match &self.pattern {
            None if patterns.len() == 1 => 0,
            None => {
                let reason = "name the pattern that the files belong to";
                return Err(ProjectError::Refused(reason.into()));
            }
            Some(name) => named(name)?,
        }];
        for other in &self.others {
            let member = named(&other.pattern)?;
            if members.contains(&member) {
                let reason = format!("{} has its files twice", other.pattern);
                return Err(ProjectError::Refused(reason));
            }
            members.push(member);
        }
        Ok(members)
    }

    /// What the files say of each pattern. One that cannot be read fails in its turn.
    fn quantities(&self) -> Vec<Quantity> {
        let mut found = Vec::new();
        let mut add = |file: &PathBuf, named: &dyn Fn(Quantity) -> Quantity| {
            for quantity in quantities(file).unwrap_or_default() {
                let quantity = named(quantity);
                if !found.contains(&quantity) {
                    found.push(quantity);
                }
            }
        };
        self.files.iter().for_each(|file| add(file, &|own| own));
        for other in &self.others {
            let named = |own| of_pattern(&other.pattern, own);
            other.files.iter().for_each(|file| add(file, &named));
        }
        found
    }

    fn every_file(&self) -> impl Iterator<Item = &PathBuf> {
        let others = self.others.iter().flat_map(|other| &other.files);
        self.files.iter().chain(others)
    }

    pub(crate) fn check(
        &self,
        steps: &[Together],
        snapshot: &Snapshot,
    ) -> Result<(), ProjectError> {
        let members = self.members(&snapshot.experiment)?;
        let with_lines = with_lines(&snapshot.experiment);
        let left_out = members.iter().find(|own| !with_lines.contains(own));
        if let (Method::LeBail, false, Some(own)) = (self.method, with_lines.is_empty(), left_out) {
            let name = &snapshot.experiment.patterns[*own].name;
            let reason = format!("a Le Bail fit leaves out {name}, so its files change nothing");
            return Err(ProjectError::Refused(reason));
        }
        if !(self.rwp_factor.is_finite() && self.rwp_factor >= 1.0) {
            let reason = format!(
                "the factor of Rwp for a warning is 1 or more, not {}",
                self.rwp_factor
            );
            return Err(ProjectError::Refused(reason));
        }
        if self.files.is_empty() {
            return Err(ProjectError::Refused("a sequence needs files".into()));
        }
        if steps.is_empty() {
            let reason = "the files have none of the chosen frames";
            return Err(ProjectError::Refused(reason.into()));
        }
        if let Some(x_axis) = &self.x_axis {
            let checked = x_axis.check(steps.len(), &self.quantities());
            checked.map_err(ProjectError::Refused)?;
        }
        self.table
            .as_deref()
            .map_or(Ok(()), |table| self.check_table(table))
    }

    fn check_table(&self, table: &Path) -> Result<(), ProjectError> {
        let refuse = |path: &Path, reason: &str| {
            let text = format!("{} {reason}", path.display());
            Err(ProjectError::Refused(text))
        };
        let real = |path: &Path| path.canonicalize().ok();
        let beside = Self::beside(table);
        for made in [table, &beside] {
            let own = real(made);
            if own.is_some() && self.every_file().any(|file| real(file) == own) {
                return refuse(made, "is one of the files to refine");
            }
        }
        let filled = beside.metadata().is_ok_and(|file| file.len() > 0);
        if filled && !container::has_group(&beside, ENTRY) {
            let reason = "goes with the table, but there is a file of another kind already";
            return refuse(&beside, reason);
        }
        Ok(())
    }

    /// [`Self::table`] at `path`, of a run that is over.
    pub(crate) fn write_table(
        &self,
        path: &Path,
        steps: &[Together],
        done: &[Arc<FileResult>],
        about: &Snapshot,
    ) -> Result<(), ProjectError> {
        self.check_table(path)?;
        let mut table = Table::new(path, self, steps.len(), about)?;
        for result in done {
            table.add(result, steps);
        }
        let failed = table.finish(about);
        failed.map_or(Ok(()), |reason| Err(ProjectError::Refused(reason)))
    }

    /// The pattern `number`, from 1, of those done.
    pub(crate) fn open(
        &self,
        number: usize,
        done: &[Arc<FileResult>],
        about: &Snapshot,
    ) -> Result<Opened, String> {
        let file = number.checked_sub(1).and_then(|index| done.get(index));
        let file = file.ok_or_else(|| match done.len() {
            0 => "it has no file done yet".to_owned(),
            count => format!("it has no file {number}: 1 to {count} are done"),
        })?;
        match &file.end {
            FileEnd::Accepted(fit) | FileEnd::Rejected(fit) => {
                guarded(|| fit.open(file, self, about))
            }
            FileEnd::Failed(reason) => Err(format!("file {number} failed: {reason}")),
        }
    }

    pub(crate) fn run(
        &self,
        steps: &[Together],
        snapshot: &Snapshot,
        control: &Control,
        fit: impl Fn(usize, &Snapshot) -> Result<Outcome, EngineError>,
        report: impl Fn(Arc<FileResult>),
    ) -> End {
        let members = match self.members(&snapshot.experiment) {
            Ok(members) => members,
            Err(error) => return End::Failed(error.to_string()),
        };
        let mut table = None;
        if let Some(path) = &self.table {
            match Table::new(path, self, steps.len(), snapshot) {
                Ok(new) => table = Some(new),
                Err(error) => return End::Failed(error.to_string()),
            }
        }
        let cancelled = self.each(steps, snapshot, &members, control, fit, |result| {
            if let Some(table) = &mut table {
                table.add(&result, steps);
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
        steps: &[Together],
        snapshot: &Snapshot,
        members: &[usize],
        control: &Control,
        fit: impl Fn(usize, &Snapshot) -> Result<Outcome, EngineError>,
        mut report: impl FnMut(Arc<FileResult>),
    ) -> bool {
        let mut last: Option<(usize, Snapshot)> = None;
        let mut said = BTreeSet::new();
        let mut lowest: Option<(usize, f64)> = None;
        let mut risen = false;
        for (index, step) in steps.iter().enumerate() {
            if control.is_cancelled() {
                return true;
            }
            let (start, from) = match (&last, self.start) {
                (Some((position, from)), Start::Last) => (Some(*position), from),
                _ => (None, snapshot),
            };
            let mut notes = Vec::new();
            let mut values = Vec::new();
            let result = guarded::<_, String>(|| {
                let mut from = from.clone();
                for (at, (&member, item)) in members.iter().zip(step).enumerate() {
                    let read = Loaded::read(&item.path, item.frame).map_err(|e| e.to_string())?;
                    if let Some(azint) = &read.azint {
                        let pattern = &from.experiment.patterns[member].name;
                        let own = azint.values.iter().cloned();
                        values.extend(own.map(|(quantity, value)| match at {
                            0 => (quantity, value),
                            _ => (of_pattern(pattern, quantity), value),
                        }));
                    }
                    let (next, own) = with_data(&from, snapshot, member, read)?;
                    from = next;
                    notes.extend(own);
                }
                let outcome = fit(index + 1, &from).map_err(|error| error.to_string())?;
                notes.extend(sorted(&outcome.warnings, &from.experiment).1);
                let (model, covariance) = (&*from.experiment, outcome.covariance.as_ref());
                let volumes = crate::engine::volumes(model, &outcome.params, covariance);
                Ok((from, outcome, volumes.map_err(|error| error.to_string())?))
            });
            let end = match result {
                Err(reason) => FileEnd::Failed(reason),
                Ok((_, outcome, _)) if outcome.status == Status::Cancelled => {
                    return true;
                }
                Ok((from, outcome, volumes)) => {
                    let explained = outcome.factors.unexplained <= UNEXPLAINED;
                    let accepted = outcome.status == Status::Converged && explained;
                    if accepted {
                        last = Some((index, refined(&from, self.method, &outcome)));
                    }
                    let fitted = FileFit::new(outcome, volumes, of_data(&from, members));
                    match accepted {
                        true => FileEnd::Accepted(fitted),
                        false => FileEnd::Rejected(fitted),
                    }
                }
            };
            let rise = match &end {
                FileEnd::Accepted(fit) => {
                    let rwp = fit.report.factors.rwp;
                    let rise = lowest.map(|(at, lowest)| Rise {
                        rwp,
                        lowest,
                        at,
                        factor: self.rwp_factor,
                        starts: !risen,
                    });
                    risen = rise.is_some_and(|rise| rise.warned());
                    if lowest.is_none_or(|(_, lowest)| rwp < lowest) {
                        lowest = Some((index + 1, rwp));
                    }
                    rise
                }
                FileEnd::Rejected(_) | FileEnd::Failed(_) => None,
            };
            notes.retain(|note| said.insert(note.clone()));
            let result = FileResult {
                item: step[0].clone(),
                others: step[1..].to_vec(),
                start,
                end,
                values,
                x: (self.x_axis.as_ref()).map(|x| (x.quantity(), x.values[index])),
                rise,
                notes,
            };
            report(Arc::new(result));
        }
        false
    }
}

/// `from` with the file in place of its data, cut to the range that the pattern has in `whole`: the
/// files before this one may be shorter.
fn with_data(
    from: &Snapshot,
    whole: &Snapshot,
    member: usize,
    read: Loaded,
) -> Result<(Snapshot, Vec<String>), String> {
    let setup = &from.experiment.patterns[member].setup;
    if let Some(reason) = crate::project::misplaced(&read, Axis::of(setup)) {
        return Err(reason.into());
    }
    let mut next = from.clone();
    let pattern = &from.experiment.patterns[member].name;
    let x = &whole.measured(pattern).expect("a pattern of it").two_theta;
    // Half a step more, so that a grid moved by less than that keeps its number of points.
    let (first, last) = (0.5 * (x[1] - x[0]), 0.5 * (x[x.len() - 1] - x[x.len() - 2]));
    let data = read.pattern.window(x[0] - first, x[x.len() - 1] + last);
    if data.two_theta.len() < 2 {
        return Err("no data in the range of the pattern".into());
    }
    let regions = from.excluded(pattern).to_vec();
    next.observe(pattern, Arc::new(data), regions)
        .map_err(|error| error.to_string())?;
    let setup = &next.experiment.patterns[member].setup;
    let notes = azint::told(read, setup);
    Ok((next, notes))
}

/// Those of the CSV file that every table has before the quantities and the parameters.
const COLUMNS: [&str; 11] = [
    "file",
    "frame",
    "result",
    "started_from",
    "iterations",
    "Rp_percent",
    "Rwp_percent",
    "Rexp_percent",
    "chi2",
    "Rwp_over_lowest",
    "warning",
];
/// The last column.
const MESSAGE: &str = "message";

/// The column with the files of one of [`Sequence::others`].
fn of_other(pattern: &str) -> String {
    format!("file of {pattern}")
}

/// What a file of one of [`Sequence::others`] has a value of.
fn of_pattern(pattern: &str, own: Quantity) -> Quantity {
    let name = format!("{pattern}/{}", own.name);
    Quantity { name, ..own }
}

/// The entry of the HDF5 file.
const ENTRY: &str = "sequence";

/// With its esd.
type Measured = Option<(f64, Option<f64>)>;

struct Table {
    file: File,
    path: PathBuf,
    method: Method,
    /// [`Sequence::x_axis`] and then what the files say of each pattern.
    given: Vec<Quantity>,
    has_x_axis: bool,
    /// The patterns of [`Sequence::others`].
    others: Vec<String>,
    values: Vec<String>,
    /// Pattern and phase.
    fractions: Vec<(String, String)>,
    /// What [`Volume::phase`] is of the refined cells.
    cells: Vec<String>,
    done: Vec<Row>,
    results: Vec<Arc<FileResult>>,
    tally: Tally,
    count: usize,
    rwp_factor: f64,
    /// Why the CSV file ends early.
    broken: Option<String>,
}

/// What became of one file.
struct Row {
    file: String,
    frame: Option<usize>,
    result: &'static str,
    started_from: String,
    /// In the order of [`Table::others`].
    others: Vec<String>,
    /// The number of iterations and the R values.
    fit: Option<(usize, RFactors)>,
    /// In the order of [`Table::columns`], none without a fit.
    values: Vec<Measured>,
    /// In the order of [`Table::given`].
    given: Vec<Option<f64>>,
    rise: Option<Rise>,
    warnings: String,
    message: String,
}

impl Table {
    fn new(
        path: &Path,
        sequence: &Sequence,
        count: usize,
        snapshot: &Snapshot,
    ) -> Result<Self, ProjectError> {
        let method = sequence.method;
        let params = snapshot.params.iter();
        let held = held(snapshot, method)?;
        let refined = params.filter(|(_, param)| param.state != State::Fixed);
        let refined = refined.filter(|(name, _)| !held.contains(name));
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
        let cells = crate::engine::volumes(&*snapshot.experiment, &snapshot.params, None)?;
        let mut given: Vec<Quantity> = Vec::new();
        given.extend(sequence.x_axis.iter().map(XAxis::quantity));
        given.extend(sequence.quantities());
        let mut names: Vec<String> = COLUMNS.map(str::to_owned).into();

        let mut table = Self {
            file: File::create(path).map_err(ProjectError::io(path))?,
            path: path.to_owned(),
            method,
            given,
            has_x_axis: sequence.x_axis.is_some(),
            others: sequence
                .others
                .iter()
                .map(|own| own.pattern.clone())
                .collect(),
            values,
            fractions,
            cells: cells.into_iter().map(|cell| cell.phase).collect(),
            done: Vec::new(),
            results: Vec::new(),
            tally: Tally::default(),
            count,
            rwp_factor: sequence.rwp_factor,
            broken: None,
        };
        names.extend(table.given.iter().map(Quantity::to_string));
        names.extend(table.others.iter().map(|pattern| of_other(pattern)));
        for name in table.columns() {
            names.extend([name.clone(), format!("{name} esd")]);
        }
        names.push(MESSAGE.into());
        table.line(&names)?;
        Ok(table)
    }

    fn columns(&self) -> Vec<String> {
        let fractions = self.fractions.iter();
        let fractions = fractions.map(|(pattern, phase)| format!("{pattern}/{phase}/fraction"));
        let volumes = self.cells.iter().map(|phase| summary::volume(phase));
        let values = self.values.iter().cloned();
        values.chain(fractions).chain(volumes).collect()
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

    fn add(&mut self, result: &Arc<FileResult>, steps: &[Together]) {
        let row = self.row(result, steps);
        if self.broken.is_none() {
            let written = self.line(&row.fields());
            self.broken = written.err().map(|error| error.to_string());
        }
        self.tally.add(result);
        self.done.push(row);
        self.results.push(Arc::clone(result));
    }

    fn row(&self, result: &FileResult, steps: &[Together]) -> Row {
        let (kind, fit) = match &result.end {
            FileEnd::Accepted(fit) => ("accepted", Some(fit)),
            FileEnd::Rejected(fit) => ("rejected", Some(fit)),
            FileEnd::Failed(_) => ("failed", None),
        };
        let message = result.end.refusal().unwrap_or_default();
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
        let volumes = self.cells.iter().map(|phase| {
            let found = fit?.volumes.iter().find(|own| own.phase == *phase)?;
            Some((found.value, found.esd))
        });
        Row {
            file: result.item.path.display().to_string(),
            frame: result.item.frame,
            result: kind,
            started_from: result
                .start
                .map_or_else(|| "snapshot".into(), |i| steps[i][0].to_string()),
            others: result.others.iter().map(Item::to_string).collect(),
            fit: report.map(|report| (report.iterations, report.factors)),
            values: values.chain(fractions).chain(volumes).collect(),
            given: (self.given.iter())
                .map(|wanted| {
                    let mut own = result.quantities();
                    Some(own.find(|(quantity, _)| quantity == wanted)?.1)
                })
                .collect(),
            rise: result.rise,
            warnings: result.warnings().join("; "),
            message,
        }
    }

    /// Makes the HDF5 file. What went wrong, there or with the CSV file.
    fn finish(self, snapshot: &Snapshot) -> Option<String> {
        let beside = Sequence::beside(&self.path);
        let made = crate::project::file::replace(&beside, |new| {
            let made = guarded(|| {
                let file = container::create(new)?;
                let entry = self.entry(snapshot).map_err(|error| error.to_string())?;
                nexus::write_root(&file, &[entry])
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

    fn entry(&self, snapshot: &Snapshot) -> Result<Group, ProjectError> {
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
        entry.field("verdict", Data::Text(self.tally.verdict(self.count)));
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
            if let Some(unit) = summary::unit(&snapshot.experiment, column) {
                about.push(("units", unit.into()));
            }
            let own = |row: &Row| row.values[index];
            data.described(&name, numbers(&|row| Some(own(row)?.0)), about);
            let esds = numbers(&|row| own(row)?.1);
            data.field(&format!("{name}_errors"), esds);
            names.push(name);
        }
        for (index, quantity) in self.given.iter().enumerate() {
            let source = match index {
                0 if self.has_x_axis => "given for the patterns by hand",
                _ => "from the files of the patterns",
            };
            let mut about = vec![
                ("long_name", quantity.to_string()),
                ("description", source.into()),
            ];
            if let Some(unit) = &quantity.unit {
                about.push(("units", unit.clone()));
            }
            let name = data.free_name(&quantity.name);
            data.described(&name, numbers(&|row| row.given[index]), about);
        }
        let shown = names.split_first();
        if let Some((first, others)) = shown {
            data.attribute("signal", first.clone());
            data.attribute("auxiliary_signals", others.to_vec());
        }
        entry.add(data);

        let mut files = Group::new("files", "NXcollection");
        files.attribute(
            "description",
            "one line for each file, or frame of one, in every column",
        );
        files.field("file", texts(|row| &row.file));
        let about = "of a file with more than one, from 1".into();
        files.described(
            "frame",
            numbers(&|row| Some(row.frame? as f64)),
            vec![("description", about)],
        );
        for (index, pattern) in self.others.iter().enumerate() {
            let own = self.done.iter().map(|row| row.others[index].clone());
            let name = files.free_name(&of_other(pattern));
            files.field(&name, Data::Texts(own.collect()));
        }
        files.field("result", texts(|row| row.result));
        files.field("started_from", texts(|row| &row.started_from));
        files.field("message", texts(|row| &row.message));
        files.field("warning", texts(|row| &row.warnings));
        let about = "Rwp over the lowest of the accepted lines before";
        files.described(
            "Rwp_over_lowest",
            numbers(&|row| Some(row.rise?.ratio())),
            vec![("description", about.into())],
        );
        let about = format!("Rwp_over_lowest above {}", self.rwp_factor);
        let warned = |rise: Rise| rise.warned();
        let flags = |of: fn(Rise) -> bool| {
            let flags = self.done.iter().map(|row| row.rise.is_some_and(of));
            Data::Flags(flags.collect())
        };
        files.described("Rwp_risen", flags(warned), vec![("description", about)]);
        let about = "the first line of each run of Rwp_risen";
        files.described(
            "Rwp_rise_starts",
            flags(|rise| rise.warned() && rise.starts),
            vec![("description", about.into())],
        );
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
        let files = self.results.iter().map(|file| &**file);
        entry.add(Summary::new(files, &snapshot.experiment, None)?.group());
        Ok(entry)
    }
}

impl Row {
    fn fields(&self) -> Vec<String> {
        let mut fields = vec![
            self.file.clone(),
            self.frame
                .map_or_else(String::new, |frame| frame.to_string()),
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
        fields.push(text(self.rise.map(|rise| rise.ratio())));
        fields.push(self.warnings.clone());
        fields.extend(self.given.iter().copied().map(text));
        fields.extend(self.others.iter().cloned());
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
    use crate::project::Project;

    #[test]
    fn a_panic_fails_its_file_only() {
        let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/project/data/version-12.json");
        let snapshot = Project::open(&data).unwrap().snapshot();
        let x = &snapshot.experiment.patterns[0].setup.data.two_theta;
        let file = std::env::temp_dir().join(format!("braggfit-panic-{}.xy", std::process::id()));
        let lines: Vec<String> = x.iter().map(|x| format!("{x} 1")).collect();
        std::fs::write(&file, lines.join("\n")).unwrap();
        let sequence = Sequence {
            method: Method::Rietveld,
            pattern: Some(snapshot.experiment.patterns[0].name.clone()),
            files: vec![file.clone(); 2],
            others: Vec::new(),
            frames: None,
            start: Start::Last,
            rwp_factor: RWP_FACTOR,
            x_axis: None,
            table: None,
            cycles: false,
        };
        let messages = RefCell::new(Vec::new());
        let end = sequence.run(
            &sequence.steps().unwrap(),
            &snapshot,
            &Control::default(),
            |_, _| match messages.borrow().len() {
                0 => panic!("index {} is out of range", 7),
                _ => Err(EngineError::NoWeighting),
            },
            |result| match &result.end {
                FileEnd::Failed(message) => messages.borrow_mut().push(message.clone()),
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
