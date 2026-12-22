use std::collections::BTreeSet;
use std::path::{Path, PathBuf};
use std::sync::{Arc, PoisonError};

use base64::Engine as _;
use hrpd_engine::{Formula, Params, PeakShape, Radiation, State, Weighting};
use hrpd_pcr::{Data, Issue, Options, Pcr, convert};
use hrpd_project::{
    Author, Caller, Command, End, FileEnd, JobStatus, Method, Origin, Project, ProjectError, Reply,
    Report, Sequence, Snapshot, Start,
};
use rmcp::handler::server::wrapper::Parameters;
use rmcp::model::{CallToolResult, ContentBlock};
use rmcp::{ErrorData, ServerHandler, schemars, tool, tool_handler, tool_router};
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};

use crate::curves::{Curves, Region, marks, of_outcome, structures, worst_regions};
use crate::models::{background_parts, brief, brief_command, corrections, parts, terms};
use crate::plot::{Figure, draw};
use crate::result::{Factors, Judged, state, text};
use crate::{Opened, Server, cif};

#[derive(Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct OpenProject {
    /// A saved project (.json) or an input file of hrpd (.toml). A relative path starts from the
    /// project folder.
    path: PathBuf,
    /// The current revision; needed when a project is open, which this replaces.
    base_revision: Option<u64>,
}

#[derive(Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct LoadData {
    base_revision: u64,
    /// Text with the columns 2θ in degrees, intensity and, if known, its standard uncertainty.
    path: PathBuf,
    /// The pattern whose data these replace; not needed when there is only one.
    pattern: Option<String>,
    /// Leaves out the points below this 2θ.
    min: Option<f64>,
    /// Leaves out the points above this 2θ.
    max: Option<f64>,
}

#[derive(Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct ImportModel {
    /// A CIF, whose structure is added as a phase, or a control file of FullProf (.pcr), which
    /// replaces the whole model and the data.
    path: PathBuf,
    /// The current revision; not needed for a PCR when no project is open.
    base_revision: Option<u64>,
    /// CIF: the name of the new phase; without it the name of the file.
    name: Option<String>,
    /// PCR: the data file, in the format the control file names. Without it the observed
    /// intensities are zero.
    data: Option<PathBuf>,
    /// PCR: which of its patterns, from 1.
    pattern: Option<usize>,
    /// PCR: goniometer radius in mm.
    radius_mm: Option<f64>,
    /// PCR: leave out, with a note, what a project cannot hold, instead of refusing the file.
    #[serde(default)]
    drop_unsupported: bool,
}

#[derive(Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct ListParameters {
    /// Only names that match; * stands for any text.
    name: Option<String>,
    /// Only those that are refined.
    #[serde(default)]
    refined: bool,
    /// Those of an earlier snapshot.
    revision: Option<u64>,
}

#[derive(Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct SetParameters {
    base_revision: u64,
    /// Made in this order, all or none; each makes at least one snapshot.
    changes: Vec<Change>,
}

/// A new value, a new state or both.
#[derive(Clone, Debug, Default, PartialEq, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct Change {
    /// As in list_parameters. * stands for any text; a pattern with `refine` passes over tied
    /// parameters. `<pattern>/<phase>/a` gives one of several patterns its own copy of the shared
    /// `<phase>/a`.
    name: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    value: Option<f64>,
    /// true refines the parameter, within `min` and `max` if given; false fixes it.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    refine: Option<bool>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    min: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    max: Option<f64>,
    /// Ties the parameter to others by a formula, such as "pattern/S_L" or
    /// "1 - {LaB6/B/occ}": a name that is not a plain word goes in braces.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    tie: Option<String>,
    /// Returns a pattern from its own copy to the shared parameter; goes with nothing else.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    share: bool,
}

#[derive(Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct SetModel {
    base_revision: u64,
    /// Not needed when there is only one.
    pattern: Option<String>,
    /// Gives this phase its own peak shape instead of changing that of the pattern.
    phase: Option<String>,
    /// One of the shapes of list_models with its numbers, or "default": the default of a
    /// pattern, that of the pattern for a phase.
    shape: Option<Value>,
    /// How points without a standard uncertainty are weighted.
    weighting: Option<WeightingName>,
    /// How much the pattern counts among several.
    weight: Option<f64>,
    /// Replaces all corrections of the pattern (absorption, texture, strain, size, shifts); write
    /// out those that stay, as list_models shows them. `phase` in one is the position in the
    /// phases of the pattern, from 0.
    corrections: Option<Vec<Value>>,
    /// Adds the widths of the instrument from a file, in place of those of another file.
    resolution: Option<ResolutionName>,
    background: Option<BackgroundName>,
    /// A measured background (2θ, intensity), as of an empty holder, that is scaled and added to
    /// the others in place of another measured one.
    background_file: Option<PathBuf>,
}

#[derive(Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct ResolutionName {
    /// An instrumental resolution file of FullProf (.irf).
    path: PathBuf,
    /// The kind of the file, as Res in a control file of FullProf.
    res: i32,
    /// Which bank of the file, from 0.
    #[serde(default)]
    bank: usize,
    /// Those of the file where it holds one law for each.
    wavelengths: Option<[f64; 2]>,
}

/// Replaces the whole background of the pattern.
#[derive(Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct BackgroundName {
    /// Terms of the polynomial, at most 100.
    terms: usize,
    /// Parts on top of it, as list_models shows them.
    #[serde(default)]
    parts: Vec<Value>,
    /// Shortest wave, in points, that a Fourier filter takes from what the fit leaves; it has to
    /// be much longer than a peak is wide.
    filter: Option<usize>,
}

#[derive(Clone, Copy, Debug, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
enum WeightingName {
    Sqrt,
    Unit,
}

#[derive(Clone, Copy, Debug, Default, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
enum MethodName {
    #[default]
    Rietveld,
    /// The intensities are fitted without a structure.
    LeBail,
}

impl From<MethodName> for Method {
    fn from(name: MethodName) -> Self {
        match name {
            MethodName::Rietveld => Self::Rietveld,
            MethodName::LeBail => Self::LeBail,
        }
    }
}

#[derive(Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct Refine {
    base_revision: u64,
    #[serde(default)]
    method: MethodName,
}

#[derive(Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct JobId {
    job: u64,
}

#[derive(Clone, Debug, Default, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct Which {
    /// Of this refinement, also when it did not converge. Only the last job is kept.
    job: Option<u64>,
    /// Of this snapshot. Without `job` and `revision` it is the last refinement.
    revision: Option<u64>,
}

#[derive(Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct Plot {
    /// Not needed when there is only one.
    pattern: Option<String>,
    /// Lowest 2θ in degrees.
    min: Option<f64>,
    /// Highest 2θ in degrees.
    max: Option<f64>,
    /// Square roots of the intensities, to see weak peaks beside strong ones.
    #[serde(default)]
    square_root: bool,
    /// The result of this refinement, also when it did not converge.
    job: Option<u64>,
    /// This snapshot. Without `job` and `revision` it is the current one.
    revision: Option<u64>,
    /// In pixels, 480 to 3000.
    width: Option<u32>,
    /// In pixels, 400 to 3000, to which the rows of the reflection marks are added.
    height: Option<u32>,
}

#[derive(Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct Compare {
    from: u64,
    to: u64,
}

#[derive(Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct Revert {
    base_revision: u64,
    /// The snapshot to make current again. Those since then stay in the history.
    revision: u64,
}

#[derive(Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct RunSequence {
    base_revision: u64,
    #[serde(default)]
    method: MethodName,
    /// The data files, in order.
    files: Vec<PathBuf>,
    /// The pattern whose data they replace; not needed when there is only one.
    pattern: Option<String>,
    /// Where each file starts: at the result of the last accepted one, or at the current values.
    #[serde(default)]
    start: StartName,
    /// Also write a CSV file with a line for each file.
    table: Option<PathBuf>,
}

#[derive(Clone, Copy, Debug, Default, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
enum StartName {
    #[default]
    Last,
    Initial,
}

#[derive(Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct Export {
    kind: Kind,
    /// Where to write. A relative path starts from the export folder, or from the project folder
    /// if there is none. Files that this server did not write are never overwritten.
    path: PathBuf,
    /// Of this snapshot instead of the current one; not for a project, which has its history.
    revision: Option<u64>,
    /// For cif; not needed when there is only one.
    phase: Option<String>,
    /// For cif, xye and curves; not needed when there is only one.
    pattern: Option<String>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
enum Kind {
    /// The structure of a phase, with standard uncertainties after a refinement.
    Cif,
    /// The observed data: 2θ, intensity, standard uncertainty.
    Xye,
    /// 2θ, observed, calculated, background, difference.
    Curves,
    /// The result, all parameters and the history as text.
    Report,
    /// The project with its history (.json).
    Project,
}

type Answer = Result<CallToolResult, String>;

/// JSON text rather than structured content, whose fields a client may put in another order.
fn answer(value: &impl Serialize) -> Answer {
    let text = serde_json::to_string(value).map_err(|error| error.to_string())?;
    Ok(CallToolResult::success(vec![ContentBlock::text(text)]))
}

fn caller(base: u64) -> Caller {
    Caller {
        author: Author::Ai,
        base: Some(base),
    }
}

fn words(error: ProjectError) -> String {
    match error {
        ProjectError::Stale { .. } => format!(
            "{error}. Someone changed the project since; look at list_snapshots and compare \
             before trying again"
        ),
        _ => error.to_string(),
    }
}

/// `*` in a pattern stands for any text.
fn matches(pattern: &str, name: &str) -> bool {
    let mut parts = pattern.split('*');
    let first = parts.next().unwrap_or_default();
    let Some(mut rest) = name.strip_prefix(first) else {
        return false;
    };
    let mut parts = parts.peekable();
    if parts.peek().is_none() {
        return rest.is_empty();
    }
    while let Some(part) = parts.next() {
        if parts.peek().is_none() {
            return rest.ends_with(part);
        }
        let Some(at) = rest.find(part) else {
            return false;
        };
        rest = &rest[at + part.len()..];
    }
    true
}

impl Change {
    fn of(name: &str, state: &State) -> Self {
        let mut change = Self {
            name: name.to_owned(),
            ..Self::default()
        };
        match state {
            State::Fixed => change.refine = Some(false),
            State::Free { min, max } => {
                (change.refine, change.min, change.max) = (Some(true), *min, *max);
            }
            State::Tied(formula) => change.tie = Some(formula.to_string()),
        }
        change
    }

    fn state(&self) -> Result<Option<State>, String> {
        let name = &self.name;
        let bounds = self.min.is_some() || self.max.is_some();
        match (self.refine, &self.tie) {
            (Some(_), Some(_)) => Err(format!("{name}: `tie` and `refine` exclude each other")),
            (Some(true), None) => Ok(Some(State::Free {
                min: self.min,
                max: self.max,
            })),
            _ if bounds => Err(format!("{name}: `min` and `max` need `refine`: true")),
            (Some(false), None) => Ok(Some(State::Fixed)),
            (None, Some(formula)) => Formula::parse(formula)
                .map(|formula| Some(State::Tied(formula)))
                .map_err(|error| format!("{name}: {error}")),
            (None, None) => Ok(None),
        }
    }

    fn commands(&self, params: &Params, commands: &mut Vec<Command>) -> Result<(), String> {
        let state = self.state()?;
        if self.share {
            if state.is_some() || self.value.is_some() {
                return Err(format!("{}: `share` goes with nothing else", self.name));
            }
            let name = self.name.clone();
            commands.push(Command::Share { name });
            return Ok(());
        }
        if state.is_none() && self.value.is_none() {
            return Err(format!("{}: nothing to change", self.name));
        }
        let glob = self.name.contains('*');
        let names: Vec<&String> = match glob {
            true => (params.keys())
                .filter(|name| matches(&self.name, name))
                .collect(),
            false => vec![&self.name],
        };
        if names.is_empty() {
            return Err(format!("no parameter matches {}", self.name));
        }
        for name in names {
            if let Some(value) = self.value {
                let name = name.clone();
                commands.push(Command::Set { name, value });
            }
            let tied = (params.get(name)).is_some_and(|p| matches!(p.state, State::Tied(_)));
            if let Some(state) = &state
                && !(glob && tied && self.refine == Some(true))
            {
                let (name, state) = (name.clone(), state.clone());
                commands.push(Command::SetState { name, state });
            }
        }
        Ok(())
    }
}

fn origin(origin: &Origin) -> Value {
    match origin {
        Origin::Start => json!("start"),
        Origin::Changed(command) => brief_command(command),
        Origin::Refined { method, .. } => json!({ "refine": { "method": method } }),
        Origin::Imported { from } => json!({ "imported": from }),
    }
}

/// A line of the history.
#[derive(Serialize)]
struct Entry {
    revision: u64,
    author: Author,
    made_by: Value,
    #[serde(skip_serializing_if = "Option::is_none")]
    rwp_percent: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    chi2: Option<f64>,
}

impl Entry {
    fn new(snapshot: &Snapshot) -> Self {
        let factors = match &snapshot.origin {
            Origin::Refined { report, .. } => Some(Factors::from(report.factors)),
            _ => None,
        };
        Self {
            revision: snapshot.revision,
            author: snapshot.author,
            made_by: origin(&snapshot.origin),
            rwp_percent: factors.as_ref().map(|f| f.rwp_percent),
            chi2: factors.map(|f| f.chi2),
        }
    }
}

fn history(project: &Project) -> Result<Vec<Arc<Snapshot>>, String> {
    match project.execute(Command::History).map_err(words)? {
        Reply::History(history) => Ok(history),
        _ => unreachable!("the reply to this request"),
    }
}

fn shown(project: &Project, revision: Option<u64>) -> Result<Arc<Snapshot>, String> {
    let request = Command::Show { revision };
    match project.execute(request).map_err(words)? {
        Reply::Snapshot(snapshot) => Ok(snapshot),
        _ => unreachable!("the reply to this request"),
    }
}

fn job_status(project: &Project, id: u64) -> Result<JobStatus, String> {
    match project.execute(Command::Job { id }).map_err(words)? {
        Reply::Job(status) => Ok(status),
        _ => unreachable!("the reply to this request"),
    }
}

/// The one asked for, or the only one.
fn one<T>(
    items: Vec<T>,
    asked: Option<&str>,
    what: &str,
    name: impl Fn(&T) -> &str,
) -> Result<T, String> {
    let names = items.iter().map(&name).collect::<Vec<_>>().join(", ");
    let mut found = items
        .into_iter()
        .filter(|item| asked.is_none_or(|asked| name(item) == asked));
    match (found.next(), found.next()) {
        (Some(item), None) => Ok(item),
        (None, _) => Err(match asked {
            Some(asked) => format!("there is no {what} {asked}; there are: {names}"),
            None => format!("there is no {what}"),
        }),
        (Some(_), Some(_)) => Err(format!("say which {what}: {names}")),
    }
}

fn pattern_name(snapshot: &Snapshot, asked: Option<&str>) -> Result<String, String> {
    let patterns = snapshot.experiment.patterns.iter();
    let names = patterns.map(|member| member.name.clone()).collect();
    one(names, asked, "pattern", |name| name)
}

/// What a snapshot holds, without its parameters.
fn model(snapshot: &Snapshot) -> Value {
    let patterns = snapshot.experiment.patterns.iter().map(|member| {
        let setup = &member.setup;
        let two_theta = &setup.data.two_theta;
        let phases = setup.phases.iter().map(|phase| {
            let atoms = phase.sites().len();
            json!({ "name": phase.name, "atoms": atoms, "own_shape": phase.shape })
        });
        json!({
            "name": member.name,
            "points": two_theta.len(),
            "two_theta": [two_theta.first(), two_theta.last()],
            "wavelengths": setup.lines.iter().map(|line| line.wavelength).collect::<Vec<_>>(),
            "radiation": match setup.radiation {
                Radiation::Neutron => "neutron",
                Radiation::XRay { .. } => "xray",
            },
            "shape": setup.shape.as_ref().map_or_else(|| json!("default"), |shape| json!(shape)),
            "sigma_in_data": setup.data.sigma.is_some(),
            "weighting": setup.weighting,
            "weight": member.weight,
            "background_terms": setup.background_terms,
            "background_parts":
                setup.background_parts.iter().map(|part| brief(&part.spec())).collect::<Vec<_>>(),
            "background_filter": setup.background_filter,
            "corrections": setup.terms.iter().map(|term| brief(&term.spec())).collect::<Vec<_>>(),
            "max_iterations": setup.max_iterations,
            "phases": phases.collect::<Vec<_>>(),
        })
    });
    json!(patterns.collect::<Vec<_>>())
}

/// Every peak shape that set_model takes, as an example.
fn shapes() -> Vec<Value> {
    vec![
        json!({ "name": "thompson_cox_hastings" }),
        json!({ "name": "gaussian" }),
        json!({ "name": "lorentzian" }),
        json!({ "name": "modified_lorentzian" }),
        json!({ "name": "intermediate_lorentzian" }),
        json!({ "name": "pseudo_voigt", "eta": [0.5, 0.0] }),
        json!({ "name": "pearson_vii", "m": [2.0, 0.0, 0.0] }),
        json!({
            "name": "split_pseudo_voigt",
            "eta": [0.5, 0.0],
            "eta_right": [0.5, 0.0],
            "wider": [0.0, 0.0, 0.0],
        }),
    ]
}

fn open_stages(opened: &Opened) -> Vec<Vec<Change>> {
    let change = |(name, state): &(String, State)| Change::of(name, state);
    let stages = opened.stages.iter();
    stages
        .map(|stage| stage.iter().map(change).collect())
        .collect()
}

#[derive(Serialize)]
struct Changed {
    revision: u64,
    #[serde(skip_serializing_if = "Vec::is_empty")]
    notes: Vec<String>,
    model: Value,
    /// Each stage as the changes to give to set_parameters before a refinement.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    stages: Vec<Vec<Change>>,
}

/// A refinement and what it calculated.
struct Found {
    judged: Judged,
    snapshot: Arc<Snapshot>,
    params: Params,
    curves: Vec<Curves>,
}

fn regions(curves: &[Curves]) -> Vec<Region> {
    curves.iter().flat_map(worst_regions).collect()
}

fn of_job(status: &JobStatus) -> Result<Found, String> {
    let id = status.id;
    match &status.end {
        None => Err(format!("job {id} is still running: see job_status")),
        Some(End::Failed(reason)) => Err(format!("job {id} failed: {reason}")),
        Some(End::Sequence { .. }) => Err(format!("job {id} is a sequence: see job_status")),
        Some(End::Refined { outcome, committed }) => {
            let curves = of_outcome(&status.snapshot.experiment, outcome);
            let mut judged = Judged::new(&Report::from(&**outcome), &outcome.params);
            judged.job = Some(id);
            judged.revision = committed.as_ref().map(|snapshot| snapshot.revision);
            if let Some(Origin::Refined { method, .. }) = committed.as_ref().map(|s| &s.origin) {
                judged.method = Some(*method);
            }
            judged.worst_regions = regions(&curves);
            Ok(Found {
                judged,
                snapshot: Arc::clone(committed.as_ref().unwrap_or(&status.snapshot)),
                params: outcome.params.clone(),
                curves,
            })
        }
    }
}

impl Server {
    fn project(&self) -> Result<Project, String> {
        let project = self.slot().clone();
        project.ok_or_else(|| "no project is open: call open_project first".into())
    }

    /// Runs `work` where it may take its time.
    async fn run(
        &self,
        work: impl FnOnce(&Self) -> Answer + Send + 'static,
    ) -> Result<CallToolResult, ErrorData> {
        let server = self.clone();
        let done = tokio::task::spawn_blocking(move || work(&server)).await;
        let done = done.unwrap_or_else(|error| Err(format!("the server failed: {error}")));
        Ok(done.unwrap_or_else(|reason| CallToolResult::error(vec![ContentBlock::text(reason)])))
    }

    fn change(&self, base: u64, command: Command) -> Answer {
        let project = self.project()?;
        let snapshot = project.change(caller(base), vec![command]).map_err(words)?;
        answer(&Changed {
            revision: snapshot.revision,
            notes: Vec::new(),
            model: model(&snapshot),
            stages: Vec::new(),
        })
    }

    /// Puts `opened` in the place of what is open, by `replace` when there is something.
    fn put(
        &self,
        opened: &Opened,
        base: Option<u64>,
        replace: impl FnOnce(&Project, Caller) -> Result<Arc<Snapshot>, ProjectError>,
    ) -> Result<Arc<Snapshot>, String> {
        let mut slot = self.slot();
        let Some(project) = &*slot else {
            *slot = Some(opened.project.clone());
            return Ok(opened.project.snapshot());
        };
        let Some(base) = base else {
            return Err(format!(
                "a project is open: give base_revision, which is {} now",
                project.snapshot().revision
            ));
        };
        replace(project, caller(base)).map_err(words)
    }

    fn start(&self, base: u64, command: Command) -> Result<Value, String> {
        let project = self.project()?;
        // Held so that of two jobs the later one is remembered.
        let mut last = self.job.lock().unwrap_or_else(PoisonError::into_inner);
        let started = project.execute_as(caller(base), command).map_err(words)?;
        let Reply::Started(job) = started else {
            unreachable!("this request starts a job");
        };
        *last = Some(job.id());
        Ok(json!({ "job": job.id(), "base_revision": base }))
    }

    /// The curves of a snapshot: those of the refinement that made it, or calculated from its
    /// structure.
    fn curves(&self, project: &Project, snapshot: &Snapshot) -> Result<Vec<Curves>, String> {
        let last = *self.job.lock().unwrap_or_else(PoisonError::into_inner);
        if let Some(status) = last.and_then(|id| job_status(project, id).ok())
            && let Some(End::Refined {
                outcome,
                committed: Some(made),
            }) = &status.end
            && made.revision == snapshot.revision
        {
            return Ok(of_outcome(&status.snapshot.experiment, outcome));
        }
        if let Origin::Refined {
            method: Method::LeBail,
            ..
        } = snapshot.origin
        {
            return Err(format!(
                "snapshot {} is a Le Bail fit, whose intensities are only kept with its job: \
                 refine again to see it",
                snapshot.revision
            ));
        }
        let request = Command::Calculate {
            revision: Some(snapshot.revision),
        };
        let Reply::Calculated { patterns, .. } = project.execute(request).map_err(words)? else {
            unreachable!("the reply to this request");
        };
        let members = snapshot.experiment.patterns.iter().zip(patterns);
        Ok(members
            .map(|(member, done)| {
                Curves::new(
                    &member.name,
                    &member.setup,
                    &done.calculated,
                    &done.background,
                )
            })
            .collect())
    }

    /// The refinement that `which` means.
    fn found(&self, project: &Project, which: &Which) -> Result<Found, String> {
        if which.job.is_some() && which.revision.is_some() {
            return Err("give `job` or `revision`, not both".into());
        }
        if let Some(id) = which.job {
            return of_job(&job_status(project, id)?);
        }
        let current = shown(project, which.revision)?;
        if which.revision.is_none() {
            let last = *self.job.lock().unwrap_or_else(PoisonError::into_inner);
            // One that made no snapshot is the last word on the snapshot it started from.
            if let Some(status) = last.and_then(|id| job_status(project, id).ok())
                && status.snapshot.revision == current.revision
                && !matches!(status.end, Some(End::Sequence { .. }))
                && status.file_count == 0
            {
                return of_job(&status);
            }
        }
        let history = history(project)?;
        let earlier = history
            .iter()
            .rev()
            .skip_while(|s| s.revision > current.revision);
        for snapshot in earlier {
            let Origin::Refined { method, report } = &snapshot.origin else {
                if which.revision.is_some() {
                    return Err(format!(
                        "snapshot {} was not made by a refinement: see list_snapshots",
                        snapshot.revision
                    ));
                }
                continue;
            };
            let mut judged = Judged::new(report, &snapshot.params);
            judged.revision = Some(snapshot.revision);
            judged.method = Some(*method);
            if snapshot.revision != current.revision {
                judged.note = Some(format!(
                    "the project was changed since: its current snapshot is {}",
                    current.revision
                ));
            }
            let curves = self.curves(project, snapshot);
            if let Err(reason) = &curves {
                judged.note = Some(match judged.note.take() {
                    Some(note) => format!("{note}; no regions: {reason}"),
                    None => format!("no regions: {reason}"),
                });
            }
            let curves = curves.unwrap_or_default();
            judged.worst_regions = regions(&curves);
            return Ok(Found {
                judged,
                snapshot: Arc::clone(snapshot),
                params: snapshot.params.clone(),
                curves,
            });
        }
        Err("nothing was refined yet".into())
    }

    fn import_pcr(&self, asked: &ImportModel, path: &Path) -> Answer {
        let read = |path: &Path| {
            let bytes = std::fs::read(path).map_err(|e| format!("{}: {e}", path.display()))?;
            Ok::<_, String>(String::from_utf8_lossy(&bytes).into_owned())
        };
        let listed = |issues: &[Issue]| -> Vec<String> {
            let name = path.file_name().unwrap_or_default().to_string_lossy();
            issues
                .iter()
                .map(|issue| format!("{name}: {issue}"))
                .collect()
        };
        let reading = Pcr::parse(&read(path)?).map_err(|issue| listed(&[issue]).join("\n"))?;
        let observed = match &asked.data {
            Some(data) => {
                let data = self.folders.input(data);
                let index = asked.pattern.map_or(0, |n| n.saturating_sub(1));
                let pattern = reading.pcr.patterns.get(index);
                let format = pattern.map_or(0, |pattern| pattern.output.item.ins);
                let parsed = Data::parse(&read(&data)?, format);
                Some(parsed.map_err(|issue| format!("{}: {issue}", data.display()))?)
            }
            None => None,
        };
        let options = Options {
            pattern: asked.pattern,
            radius_mm: asked.radius_mm,
            drop_unsupported: asked.drop_unsupported,
        };
        let done = convert(&reading.pcr, observed.as_ref(), &options)
            .map_err(|issues| listed(&issues).join("\n"))?;
        let stem = path.file_stem().unwrap_or_default().to_string_lossy();
        let folder = self.folders.make(&format!("{stem}-converted"))?;
        let placed = (|| {
            for (name, text) in &done.files {
                self.folders.write_text(&folder.join(name), text)?;
            }
            let opened = (self.reader)(&folder.join("project.toml"))?;
            let snapshot = self.put(&opened, asked.base_revision, |project, caller| {
                project.import(caller, path.to_owned(), &opened.project)
            })?;
            Ok::<_, String>((opened, snapshot))
        })();
        let (opened, snapshot) = placed.inspect_err(|_| {
            // It is new and holds only what was just written.
            let _ = std::fs::remove_dir_all(&folder);
        })?;
        let mut notes = listed(&[reading.remarks, done.notes].concat());
        notes.push(format!("converted files are in {}", folder.display()));
        if asked.data.is_none() {
            notes.push("no data were given: the observed intensities are zero".into());
        }
        answer(&Changed {
            revision: snapshot.revision,
            notes,
            model: model(&snapshot),
            stages: open_stages(&opened),
        })
    }

    fn picture(&self, asked: &Plot) -> Answer {
        let project = self.project()?;
        let (snapshot, params, all, title) = match (asked.job, asked.revision) {
            (Some(_), Some(_)) => return Err("give `job` or `revision`, not both".into()),
            (Some(id), None) => {
                let found = of_job(&job_status(&project, id)?)?;
                let title = match found.judged.converged {
                    true => format!("job {id}"),
                    false => format!("job {id}, NOT CONVERGED"),
                };
                (found.snapshot, found.params, found.curves, title)
            }
            (None, revision) => {
                let snapshot = shown(&project, revision)?;
                let curves = self.curves(&project, &snapshot)?;
                let title = format!("snapshot {}", snapshot.revision);
                (
                    Arc::clone(&snapshot),
                    snapshot.params.clone(),
                    curves,
                    title,
                )
            }
        };
        let curves = one(all, asked.pattern.as_deref(), "pattern", |c| &c.pattern)?;
        let ends = [
            curves.two_theta.first().copied().unwrap_or_default(),
            curves.two_theta.last().copied().unwrap_or_default(),
        ];
        let range = [
            asked.min.unwrap_or(ends[0]).max(ends[0]),
            asked.max.unwrap_or(ends[1]).min(ends[1]),
        ];
        let start = curves.two_theta.partition_point(|t| *t < range[0]);
        let end = curves.two_theta.partition_point(|t| *t <= range[1]);
        if range[0] >= range[1] || end < start + 2 {
            return Err(format!(
                "fewer than two points in this range: the pattern goes from {} to {}",
                ends[0], ends[1]
            ));
        }
        let size = |asked: Option<u32>, least: u32, usual: u32| {
            let size = asked.unwrap_or(usual);
            match (least..=3000).contains(&size) {
                true => Ok(size),
                false => Err(format!("{size} pixels are not within {least} to 3000")),
            }
        };
        let (width, height) = (size(asked.width, 480, 1200)?, size(asked.height, 400, 760)?);
        let at = Snapshot {
            params: params.clone(),
            ..Snapshot::clone(&snapshot)
        };
        let mut rows = Vec::new();
        let members = &snapshot.experiment.patterns;
        let member = members.iter().find(|member| member.name == curves.pattern);
        for (pattern, phases) in structures(&at)? {
            let Some(member) = member.filter(|_| pattern == curves.pattern) else {
                continue;
            };
            for phase in &phases {
                let marks = marks(&member.setup, &params, &pattern, phase, range)?;
                rows.push((phase.name.clone(), marks));
            }
        }
        let title = match members.len() {
            1 => title,
            _ => format!("{}, {title}", curves.pattern),
        };
        let png = draw(&Figure {
            title: &title,
            range,
            two_theta: &curves.two_theta[start..end],
            observed: &curves.observed[start..end],
            calculated: &curves.calculated[start..end],
            background: &curves.background[start..end],
            marks: &rows,
            square_root: asked.square_root,
            width,
            height,
        })?;
        let words = format!(
            "{title}: 2theta {} to {}, {} points",
            range[0],
            range[1],
            end - start
        );
        let png = base64::engine::general_purpose::STANDARD.encode(png);
        Ok(CallToolResult::success(vec![
            ContentBlock::text(words),
            ContentBlock::image(png, "image/png"),
        ]))
    }

    fn write_out(&self, asked: &Export) -> Answer {
        let project = self.project()?;
        if asked.kind == Kind::Project {
            if asked.revision.is_some() {
                return Err("a project is written with its whole history, not one revision".into());
            }
            let (path, revision) = self.folders.write(&asked.path, |path| {
                let request = Command::Save {
                    path: path.to_owned(),
                };
                match project.execute(request).map_err(words)? {
                    Reply::Saved(snapshot) => Ok(snapshot.revision),
                    _ => unreachable!("the reply to this request"),
                }
            })?;
            return answer(&json!({ "path": path, "revision": revision }));
        }
        let snapshot = shown(&project, asked.revision)?;
        let pattern = asked.pattern.as_deref();
        let text = match asked.kind {
            Kind::Project => unreachable!("handled above"),
            Kind::Cif => structure(&snapshot, pattern, asked.phase.as_deref())?,
            Kind::Xye => {
                let name = pattern_name(&snapshot, pattern)?;
                let member = (snapshot.experiment.patterns.iter())
                    .find(|member| member.name == name)
                    .ok_or("no such pattern")?;
                let sigma = (member.setup.sigma())
                    .ok_or("the data have no standard uncertainty: choose a weighting first")?;
                let data = &member.setup.data;
                hrpd_io::table(
                    &["two_theta", "observed", "sigma"],
                    &[&data.two_theta, &data.intensity, &sigma],
                )
            }
            Kind::Curves => {
                let curves = self.curves(&project, &snapshot)?;
                let curves = one(curves, pattern, "pattern", |c| &c.pattern)?;
                hrpd_io::table(
                    &[
                        "two_theta",
                        "observed",
                        "calculated",
                        "background",
                        "difference",
                    ],
                    &[
                        &curves.two_theta,
                        &curves.observed,
                        &curves.calculated,
                        &curves.background,
                        &curves.difference(),
                    ],
                )
            }
            Kind::Report => {
                let which = Which {
                    job: None,
                    revision: asked.revision,
                };
                let found = self.found(&project, &which)?;
                let lines: Vec<String> = history(&project)?
                    .iter()
                    .map(|snapshot| {
                        let author = match snapshot.author {
                            Author::Human => "human",
                            Author::Ai => "AI",
                        };
                        let made = origin(&snapshot.origin);
                        format!("{} {author} {made}", snapshot.revision)
                    })
                    .collect();
                text(&found.judged, &found.params, &lines)
            }
        };
        let path = self.folders.write_text(&asked.path, &text)?;
        answer(&json!({ "path": path, "revision": snapshot.revision }))
    }
}

/// The CIF of a phase, of `pattern` where the patterns do not agree on it.
fn structure(
    snapshot: &Snapshot,
    pattern: Option<&str>,
    phase: Option<&str>,
) -> Result<String, String> {
    let values: &[_] = match &snapshot.origin {
        Origin::Refined { report, .. } => &report.values,
        _ => &[],
    };
    let mut found: Vec<(String, String)> = Vec::new();
    for (name, phases) in structures(snapshot)? {
        if pattern.is_some_and(|asked| asked != name) {
            continue;
        }
        for phase in &phases {
            let text = cif::write(phase, |parameter| {
                let shared = format!("{}/{parameter}", phase.name);
                let own = format!("{name}/{shared}");
                let used = match snapshot.params.contains_key(&own) {
                    true => own,
                    false => shared,
                };
                let value = values.iter().find(|value| value.name == used);
                value.and_then(|value| value.esd)
            })?;
            let made = (phase.name.clone(), text);
            if !found.contains(&made) {
                found.push(made);
            }
        }
    }
    let same = |name: &str| found.iter().filter(|(other, _)| other == name).count();
    if let Some((name, _)) = (found.iter())
        .filter(|(name, _)| phase.is_none_or(|asked| asked == name))
        .find(|(name, _)| same(name) > 1)
    {
        return Err(format!(
            "{name} is not the same in every pattern: say which pattern"
        ));
    }
    one(found, phase, "phase", |(name, _)| name).map(|(_, text)| text)
}

fn progress(status: &JobStatus) -> Value {
    let files = status.files.iter().map(|file| {
        let (end, fit) = match &file.end {
            FileEnd::Accepted(fit) => ("accepted", Ok(fit)),
            FileEnd::Rejected(fit) => ("rejected", Ok(fit)),
            FileEnd::Failed(reason) => ("failed", Err(reason)),
        };
        match fit {
            Ok(fit) => {
                let judged = Judged::new(&fit.report, &fit.params);
                json!({
                    "file": file.path,
                    "end": end,
                    "problems": judged.problems,
                    "result": judged.factors,
                    "values": judged.values,
                })
            }
            Err(reason) => json!({ "file": file.path, "end": end, "problems": [reason] }),
        }
    });
    let files: Vec<Value> = files.collect();
    let (state, detail) = match &status.end {
        None => ("running", Value::Null),
        Some(End::Failed(reason)) => ("failed", json!(reason)),
        Some(End::Refined { committed, .. }) => match committed {
            Some(snapshot) => (
                "converged",
                json!(format!("made snapshot {}", snapshot.revision)),
            ),
            None => (
                "not_converged",
                json!("no snapshot was made: see get_result"),
            ),
        },
        Some(End::Sequence { cancelled, table }) => (
            if *cancelled { "cancelled" } else { "done" },
            json!(
                table
                    .as_ref()
                    .map(|reason| format!("the table is incomplete: {reason}"))
            ),
        ),
    };
    let mut value = json!({
        "job": status.id,
        "state": state,
        "detail": detail,
        "base_revision": status.snapshot.revision,
        "iteration": status.step.as_ref().map(|step| step.iteration),
        "chi2": status.step.as_ref().map(|step| step.chi2),
    });
    if status.file_count > 0 {
        value["files_done"] = json!(files.len());
        value["file_count"] = json!(status.file_count);
        value["files"] = json!(files);
    }
    value
}

#[tool_router]
impl Server {
    #[tool(
        description = "Open a saved project (.json) or an input file of hrpd (.toml). The stages it returns are the changes for set_parameters before each refinement of a staged fit."
    )]
    async fn open_project(
        &self,
        Parameters(asked): Parameters<OpenProject>,
    ) -> Result<CallToolResult, ErrorData> {
        self.run(move |server| {
            let path = server.folders.input(&asked.path);
            let opened = (server.reader)(&path)?;
            let snapshot = server.put(&opened, asked.base_revision, |project, caller| {
                project.take_over(caller, &opened.project)
            })?;
            answer(&Changed {
                revision: snapshot.revision,
                notes: Vec::new(),
                model: model(&snapshot),
                stages: open_stages(&opened),
            })
        })
        .await
    }

    #[tool(
        description = "Put the merged data of a file (2theta, intensity, optional sigma) in the place of those of a pattern."
    )]
    async fn load_data(
        &self,
        Parameters(asked): Parameters<LoadData>,
    ) -> Result<CallToolResult, ErrorData> {
        self.run(move |server| {
            let snapshot = server.project()?.snapshot();
            let command = Command::LoadData {
                pattern: pattern_name(&snapshot, asked.pattern.as_deref())?,
                path: server.folders.input(&asked.path),
                min: asked.min,
                max: asked.max,
            };
            server.change(asked.base_revision, command)
        })
        .await
    }

    #[tool(
        description = "Add the structure of a CIF as a phase, or bring in the model of a FullProf control file (PCR). Read the notes of a PCR: they name, by line, what was changed or left out."
    )]
    async fn import_model(
        &self,
        Parameters(asked): Parameters<ImportModel>,
    ) -> Result<CallToolResult, ErrorData> {
        self.run(move |server| {
            let path = server.folders.input(&asked.path);
            let is = |end: &str| {
                path.extension()
                    .is_some_and(|e| e.eq_ignore_ascii_case(end))
            };
            if is("pcr") {
                if asked.name.is_some() {
                    return Err("`name` is for a CIF".into());
                }
                return server.import_pcr(&asked, &path);
            }
            if !is("cif") {
                return Err(format!("{}: neither .cif nor .pcr", path.display()));
            }
            let pcr = [
                asked.data.is_some(),
                asked.pattern.is_some(),
                asked.radius_mm.is_some(),
                asked.drop_unsupported,
            ];
            if pcr.contains(&true) {
                return Err(
                    "`data`, `pattern`, `radius_mm` and `drop_unsupported` are for a PCR".into(),
                );
            }
            let base = asked.base_revision.ok_or("give base_revision")?;
            let stem = path.file_stem().unwrap_or_default().to_string_lossy();
            let name = asked.name.unwrap_or_else(|| stem.into_owned());
            server.change(base, Command::AddPhase { name, path })
        })
        .await
    }

    #[tool(
        description = "The parameters with their values and states: fixed, refined within bounds, or tied by a formula."
    )]
    async fn list_parameters(
        &self,
        Parameters(asked): Parameters<ListParameters>,
    ) -> Result<CallToolResult, ErrorData> {
        self.run(move |server| {
            let snapshot = shown(&server.project()?, asked.revision)?;
            let wanted = |name: &str| (asked.name.iter()).all(|pattern| matches(pattern, name));
            let list: Vec<Change> = (snapshot.params.iter())
                .filter(|(name, _)| wanted(name))
                .filter(|(_, p)| !asked.refined || matches!(p.state, State::Free { .. }))
                .map(|(name, param)| Change {
                    value: Some(param.value),
                    ..Change::of(name, &param.state)
                })
                .collect();
            answer(&json!({ "revision": snapshot.revision, "parameters": list }))
        })
        .await
    }

    #[tool(
        description = "Change values, fix, refine within bounds, or tie parameters. All changes of a call are made or none."
    )]
    async fn set_parameters(
        &self,
        Parameters(asked): Parameters<SetParameters>,
    ) -> Result<CallToolResult, ErrorData> {
        self.run(move |server| {
            let project = server.project()?;
            let (base, current) = (asked.base_revision, project.snapshot());
            if current.revision != base {
                let current = current.revision;
                return Err(words(ProjectError::Stale { base, current }));
            }
            let mut commands = Vec::new();
            for change in &asked.changes {
                change.commands(&current.params, &mut commands)?;
            }
            if commands.is_empty() {
                return Err("no changes were given".into());
            }
            let count = commands.len();
            let snapshot = project.change(caller(base), commands).map_err(words)?;
            answer(&json!({ "revision": snapshot.revision, "snapshots_made": count }))
        })
        .await
    }

    #[tool(description = "The models that set_model can choose from and those in use.")]
    async fn list_models(&self) -> Result<CallToolResult, ErrorData> {
        self.run(move |server| {
            let snapshot = server.project()?.snapshot();
            answer(&json!({
                "revision": snapshot.revision,
                "in_use": model(&snapshot),
                "shapes": shapes(),
                "corrections": corrections(),
                "background_parts": background_parts(),
                "weightings": ["sqrt", "unit"],
            }))
        })
        .await
    }

    #[tool(
        description = "Choose the peak shape of a pattern or of one phase, its corrections (absorption, texture, strain, size, shifts), resolution file, background, weighting or weight. New parameters start fixed."
    )]
    async fn set_model(
        &self,
        Parameters(asked): Parameters<SetModel>,
    ) -> Result<CallToolResult, ErrorData> {
        self.run(move |server| {
            let project = server.project()?;
            let pattern = pattern_name(&project.snapshot(), asked.pattern.as_deref())?;
            let mut commands = Vec::new();
            if let Some(shape) = asked.shape {
                let shape = match shape.as_str() {
                    Some("default") => None,
                    _ => Some(
                        serde_json::from_value::<PeakShape>(shape)
                            .map_err(|error| format!("shape: {error}"))?,
                    ),
                };
                let (pattern, phase) = (pattern.clone(), asked.phase);
                commands.push(Command::SetShape {
                    pattern,
                    phase,
                    shape,
                });
            } else if asked.phase.is_some() {
                return Err("`phase` needs `shape`".into());
            }
            if let Some(weighting) = asked.weighting {
                commands.push(Command::SetWeighting {
                    pattern: pattern.clone(),
                    weighting: match weighting {
                        WeightingName::Sqrt => Weighting::Sqrt,
                        WeightingName::Unit => Weighting::Unit,
                    },
                });
            }
            if let Some(weight) = asked.weight {
                commands.push(Command::SetWeight {
                    pattern: pattern.clone(),
                    weight,
                });
            }
            let snapshot = project.snapshot();
            let members = &snapshot.experiment.patterns;
            let setup = members.iter().find(|member| member.name == pattern);
            let setup = &setup.ok_or("the project was changed meanwhile")?.setup;
            if let Some(asked) = asked.corrections {
                let loaded = setup.terms.iter().filter_map(|term| term.spec());
                commands.push(Command::SetTerms {
                    pattern: pattern.clone(),
                    terms: terms(asked, loaded.collect())?,
                });
            }
            if let Some(file) = asked.resolution {
                commands.push(Command::LoadResolution {
                    pattern: pattern.clone(),
                    path: server.folders.input(&file.path),
                    res: file.res,
                    bank: file.bank,
                    wavelengths: file.wavelengths,
                });
            }
            if let Some(asked) = asked.background {
                if asked.terms > 100 {
                    return Err("background: at most 100 terms".into());
                }
                let points = setup.data.two_theta.len();
                if asked
                    .filter
                    .is_some_and(|window| !(1..=points).contains(&window))
                {
                    return Err(format!("background: a filter from 1 to {points} points"));
                }
                let loaded = setup.background_parts.iter().filter_map(|part| part.spec());
                commands.push(Command::SetBackground {
                    pattern: pattern.clone(),
                    terms: asked.terms,
                    parts: parts(asked.parts, loaded.collect())?,
                    filter: asked.filter,
                });
            }
            if let Some(path) = &asked.background_file {
                commands.push(Command::LoadBackground {
                    pattern: pattern.clone(),
                    path: server.folders.input(path),
                });
            }
            if commands.is_empty() {
                return Err("nothing to change".into());
            }
            let snapshot = project
                .change(caller(asked.base_revision), commands)
                .map_err(words)?;
            answer(&Changed {
                revision: snapshot.revision,
                notes: Vec::new(),
                model: model(&snapshot),
                stages: Vec::new(),
            })
        })
        .await
    }

    #[tool(
        description = "Start a refinement and return its job number at once. The project refuses changes until it ends, and is changed only if it converges."
    )]
    async fn refine(
        &self,
        Parameters(asked): Parameters<Refine>,
    ) -> Result<CallToolResult, ErrorData> {
        self.run(move |server| {
            let method = asked.method.into();
            answer(&server.start(asked.base_revision, Command::Refine { method })?)
        })
        .await
    }

    #[tool(
        description = "How far a job is and how it ended: iteration, chi2, and the files of a sequence."
    )]
    async fn job_status(
        &self,
        Parameters(asked): Parameters<JobId>,
    ) -> Result<CallToolResult, ErrorData> {
        self.run(move |server| answer(&progress(&job_status(&server.project()?, asked.job)?)))
            .await
    }

    #[tool(description = "Stop a job at its next iteration. The project stays as it was.")]
    async fn cancel(
        &self,
        Parameters(asked): Parameters<JobId>,
    ) -> Result<CallToolResult, ErrorData> {
        self.run(move |server| {
            let request = Command::Cancel { id: asked.job };
            server.project()?.execute(request).map_err(words)?;
            answer(&json!({ "job": asked.job, "cancel_requested": true }))
        })
        .await
    }

    #[tool(
        description = "The result of a refinement. First what speaks against it (not converged, iteration limit, parameters at bounds, negative displacements, large correlations, warnings), then R values, values with standard uncertainties, and the regions with the largest misfit. A low R value does not make up for a problem."
    )]
    async fn get_result(
        &self,
        Parameters(asked): Parameters<Which>,
    ) -> Result<CallToolResult, ErrorData> {
        self.run(move |server| answer(&server.found(&server.project()?, &asked)?.judged))
            .await
    }

    #[tool(
        description = "A picture (PNG) of the observed and calculated patterns, their difference and the reflection marks of each phase, in a range of 2theta."
    )]
    async fn plot(&self, Parameters(asked): Parameters<Plot>) -> Result<CallToolResult, ErrorData> {
        self.run(move |server| server.picture(&asked)).await
    }

    #[tool(
        description = "The history: every snapshot with who made it (human or ai) and by which command."
    )]
    async fn list_snapshots(&self) -> Result<CallToolResult, ErrorData> {
        self.run(move |server| {
            let history = history(&server.project()?)?;
            let list: Vec<Entry> = history
                .iter()
                .map(|snapshot| Entry::new(snapshot))
                .collect();
            answer(&json!({
                "current": history.last().map(|snapshot| snapshot.revision),
                "snapshots": list,
            }))
        })
        .await
    }

    #[tool(description = "What differs between two snapshots: parameters, models and R values.")]
    async fn compare(
        &self,
        Parameters(asked): Parameters<Compare>,
    ) -> Result<CallToolResult, ErrorData> {
        self.run(move |server| {
            let project = server.project()?;
            let (from, to) = (
                shown(&project, Some(asked.from))?,
                shown(&project, Some(asked.to))?,
            );
            let names: BTreeSet<&String> = from.params.keys().chain(to.params.keys()).collect();
            let side = |params: &Params, name: &str| {
                let param = params.get(name);
                param.map(|p| json!({ "value": p.value, "state": state(&p.state) }))
            };
            let changes: Vec<Value> = names
                .into_iter()
                .filter(|name| from.params.get(*name) != to.params.get(*name))
                .map(|name| {
                    let (a, b) = (side(&from.params, name), side(&to.params, name));
                    json!({ "name": name, "from": a, "to": b })
                })
                .collect();
            let (before, after) = (model(&from), model(&to));
            let data = |snapshot: &Snapshot| -> Vec<Arc<hrpd_io::Pattern>> {
                let patterns = snapshot.experiment.patterns.iter();
                patterns.map(|m| Arc::clone(&m.setup.data)).collect()
            };
            let mut value = json!({
                "from": Entry::new(&from),
                "to": Entry::new(&to),
                "parameters": changes,
                "data_changed": data(&from) != data(&to),
            });
            if before != after {
                value["model"] = json!({ "from": before, "to": after });
            }
            answer(&value)
        })
        .await
    }

    #[tool(description = "Make an earlier snapshot the current one again.")]
    async fn revert(
        &self,
        Parameters(asked): Parameters<Revert>,
    ) -> Result<CallToolResult, ErrorData> {
        self.run(move |server| {
            let revision = asked.revision;
            server.change(asked.base_revision, Command::Restore { revision })
        })
        .await
    }

    #[tool(
        description = "Refine the current model against one data file after another and return the job number at once. The project stays as it is; job_status has the results."
    )]
    async fn run_sequence(
        &self,
        Parameters(asked): Parameters<RunSequence>,
    ) -> Result<CallToolResult, ErrorData> {
        self.run(move |server| {
            let files = asked.files.iter().map(|path| server.folders.input(path));
            let sequence = |table: Option<PathBuf>| {
                Command::Sequence(Sequence {
                    method: asked.method.into(),
                    pattern: asked.pattern.clone(),
                    files: files.clone().collect(),
                    start: match asked.start {
                        StartName::Last => Start::Last,
                        StartName::Initial => Start::Initial,
                    },
                    table,
                })
            };
            let base = asked.base_revision;
            let Some(table) = &asked.table else {
                return answer(&server.start(base, sequence(None))?);
            };
            let (path, mut started) = server.folders.write(table, |path| {
                server.start(base, sequence(Some(path.to_owned())))
            })?;
            started["table"] = json!(path);
            answer(&started)
        })
        .await
    }

    #[tool(
        description = "Write a CIF, the data (xye), the calculated curves, a text report or the whole project to a file in the project folder or the export folder."
    )]
    async fn export(
        &self,
        Parameters(asked): Parameters<Export>,
    ) -> Result<CallToolResult, ErrorData> {
        self.run(move |server| server.write_out(&asked)).await
    }
}

#[tool_handler(
    name = "hrpd",
    instructions = "Rietveld and Le Bail refinement of powder diffraction patterns. Every change names the revision it is meant for (base_revision) and is refused if someone changed the project since. Work in steps: open_project, set_parameters, refine, job_status until it ends, get_result, plot. Read the problems of get_result before its R values, and look at the plot. Nothing is overwritten that this server did not write; input data are only read."
)]
impl ServerHandler for Server {}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_star_stands_for_any_text() {
        for (pattern, name, expected) in [
            ("a/b", "a/b", true),
            ("a/b", "a/bc", false),
            ("a/*", "a/b/c", true),
            ("*/uiso", "g/Pb1/uiso", true),
            ("g/*/u*", "g/Pb1/uiso", true),
            ("ab*b", "ab", false),
            ("*", "", true),
        ] {
            assert_eq!(matches(pattern, name), expected, "{pattern} {name}");
        }
    }

    #[test]
    fn every_shape_that_is_offered_is_taken() {
        for shape in shapes() {
            serde_json::from_value::<PeakShape>(shape.clone()).unwrap_or_else(|error| {
                panic!("{shape}: {error}");
            });
        }
    }

    #[test]
    fn a_state_becomes_the_change_that_makes_it() {
        let tied = State::Tied(Formula::parse("2 * {a/b}").unwrap());
        let free = State::Free {
            min: Some(0.0),
            max: None,
        };
        for state in [State::Fixed, free, tied] {
            assert_eq!(Change::of("x", &state).state().unwrap(), Some(state));
        }
    }

    #[test]
    fn a_contradictory_change_is_refused() {
        let base = Change {
            name: "x".into(),
            ..Change::default()
        };
        let (tie, min) = (Some("y".to_owned()), Some(0.0));
        for change in [
            base.clone(),
            Change {
                refine: Some(true),
                tie: tie.clone(),
                ..base.clone()
            },
            Change {
                min,
                ..base.clone()
            },
            Change {
                refine: Some(false),
                min,
                ..base.clone()
            },
            Change {
                share: true,
                value: Some(1.0),
                ..base
            },
        ] {
            let mut commands = Vec::new();
            let refused = change.commands(&Params::new(), &mut commands);
            assert!(refused.is_err(), "{change:?}");
        }
    }
}
