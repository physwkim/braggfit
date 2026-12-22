//! Sole owner of project state. Whatever a user interface or a server asks for is a [`Command`],
//! which [`Project::execute`] carries out; each change adds an immutable [`Snapshot`] to the
//! history.

mod file;
mod job;
mod sequence;

use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex, MutexGuard, PoisonError};

use hrpd_engine::{
    Calculation, EngineError, Experiment, Fraction, Member, Outcome, Param, Params, PeakShape,
    RFactors, State, Status, Value, Weighting,
};
use serde::{Deserialize, Serialize};

pub use file::VERSION;
pub use job::{End, Job, JobStatus};
pub use sequence::{FileEnd, FileFit, FileResult, Sequence, Start};

/// A converged fit that leaves more than this share of the peaks unexplained is a false minimum
/// or a wrong structure.
pub const UNEXPLAINED: f64 = 0.5;

#[derive(Clone, Debug)]
pub struct Snapshot {
    /// Position in the history.
    pub revision: u64,
    pub origin: Origin,
    pub experiment: Arc<Experiment>,
    pub params: Params,
}

/// What made a snapshot out of the one before it.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Origin {
    Start,
    Changed(Command),
    Refined { method: Method, report: Report },
}

/// An [`Outcome`] without its curves and values of the fixed parameters.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Report {
    pub status: Status,
    pub iterations: usize,
    pub factors: RFactors,
    pub values: Vec<Value>,
    pub unresolved: Vec<(String, String)>,
    pub warnings: Vec<String>,
    pub patterns: Vec<PatternReport>,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct PatternReport {
    pub name: String,
    pub factors: RFactors,
    pub fractions: Vec<Fraction>,
}

impl From<&Outcome> for Report {
    fn from(outcome: &Outcome) -> Self {
        let patterns = outcome.patterns.iter().map(|fitted| PatternReport {
            name: fitted.name.clone(),
            factors: fitted.factors,
            fractions: fitted.fractions.clone(),
        });
        Self {
            status: outcome.status.clone(),
            iterations: outcome.iterations,
            factors: outcome.factors,
            values: outcome.values.clone(),
            unresolved: outcome.unresolved.clone(),
            warnings: outcome.warnings.clone(),
            patterns: patterns.collect(),
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Method {
    Rietveld,
    LeBail,
}

/// Paths are taken from the current directory of the process.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case", deny_unknown_fields)]
pub enum Command {
    /// The name `<pattern>/<phase>/a` of a shared parameter `<phase>/a`, here and in
    /// [`Self::SetState`], gives that pattern its own one.
    Set {
        name: String,
        value: f64,
    },
    SetState {
        name: String,
        state: State,
    },
    /// Returns a pattern from its own parameter `<pattern>/<phase>/a` to the shared one.
    Share {
        name: String,
    },
    SetWeighting {
        pattern: String,
        weighting: Weighting,
    },
    /// Weight of a pattern among several.
    SetWeight {
        pattern: String,
        weight: f64,
    },
    /// Peak shape of a pattern, or of one of its phases. Without one a pattern has the default and
    /// a phase that of its pattern. The parameters of the new shape start from its values, fixed;
    /// those of the old one are gone.
    SetShape {
        pattern: String,
        phase: Option<String>,
        shape: Option<PeakShape>,
    },
    /// Makes an earlier snapshot the current one again; those since then stay in the history.
    Restore {
        revision: u64,
    },
    /// The current snapshot, or an earlier one.
    Show {
        revision: Option<u64>,
    },
    History,
    /// The calculated patterns of the current snapshot, or of an earlier one.
    Calculate {
        revision: Option<u64>,
    },
    /// Starts a job. Until it ends the project refuses changes; it is changed by the result if
    /// this converges.
    Refine {
        method: Method,
    },
    /// Starts a job that leaves the project as it is.
    Sequence(Sequence),
    Job {
        id: u64,
    },
    /// The job ends at its next iteration.
    Cancel {
        id: u64,
    },
    /// Writes the whole history.
    Save {
        path: PathBuf,
    },
    /// Replaces the project and its history by those of a file.
    Open {
        path: PathBuf,
    },
}

#[derive(Clone, Debug)]
pub enum Reply {
    Snapshot(Arc<Snapshot>),
    History(Vec<Arc<Snapshot>>),
    Calculated {
        snapshot: Arc<Snapshot>,
        patterns: Vec<Calculation>,
    },
    Started(Arc<Job>),
    Job(JobStatus),
    /// Holds the history up to this snapshot.
    Saved(Arc<Snapshot>),
}

#[derive(Debug, thiserror::Error)]
pub enum ProjectError {
    #[error(transparent)]
    Engine(#[from] EngineError),
    #[error("job {0} is running: cancel it or wait for its end")]
    Busy(u64),
    #[error("there is no job {0}: only the last one is kept")]
    NoJob(u64),
    #[error("there is no revision {0}")]
    NoRevision(u64),
    #[error("{path}: {source}")]
    Io {
        path: String,
        source: std::io::Error,
    },
    #[error("{path}: {reason}")]
    File { path: String, reason: String },
    #[error("{0}")]
    Refused(String),
}

impl ProjectError {
    fn io(path: &Path) -> impl Fn(std::io::Error) -> Self {
        let path = path.display().to_string();
        move |source| Self::Io {
            path: path.clone(),
            source,
        }
    }
}

/// Clones act on the same project.
#[derive(Clone, Debug)]
pub struct Project {
    state: Arc<Mutex<Owned>>,
    /// Held while a file is written, so that the last of two saves is the one that stays.
    saving: Arc<Mutex<()>>,
}

#[derive(Debug)]
struct Owned {
    /// Never empty. The last one is current.
    history: Vec<Arc<Snapshot>>,
    /// The last one started.
    job: Option<Arc<Job>>,
}

impl Owned {
    fn current(&self) -> &Arc<Snapshot> {
        self.history.last().expect("never empty")
    }

    fn at(&self, revision: Option<u64>) -> Result<Arc<Snapshot>, ProjectError> {
        let Some(revision) = revision else {
            return Ok(Arc::clone(self.current()));
        };
        let mut history = self.history.iter();
        let found = history.find(|snapshot| snapshot.revision == revision);
        found.cloned().ok_or(ProjectError::NoRevision(revision))
    }

    fn commit(&mut self, mut next: Snapshot) -> Arc<Snapshot> {
        next.revision = self.current().revision + 1;
        self.history.push(Arc::new(next));
        Arc::clone(self.current())
    }

    fn job(&self, id: u64) -> Result<&Arc<Job>, ProjectError> {
        let job = self.job.as_ref().filter(|job| job.id() == id);
        job.ok_or(ProjectError::NoJob(id))
    }

    /// A refinement ends on the snapshot it started from.
    fn changeable(&self) -> Result<(), ProjectError> {
        let refining = self.job.iter().find(|job| job.refines() && job.running());
        refining.map_or(Ok(()), |job| Err(ProjectError::Busy(job.id())))
    }
}

impl Project {
    pub fn new(experiment: impl Into<Experiment>) -> Result<Self, ProjectError> {
        let experiment = experiment.into();
        let params = hrpd_engine::initial_parameters(&experiment)?;
        Ok(Self::with(vec![Arc::new(Snapshot {
            revision: 0,
            origin: Origin::Start,
            experiment: Arc::new(experiment),
            params,
        })]))
    }

    pub fn open(path: &Path) -> Result<Self, ProjectError> {
        Ok(Self::with(file::read(path)?))
    }

    fn with(history: Vec<Arc<Snapshot>>) -> Self {
        Self {
            state: Arc::new(Mutex::new(Owned { history, job: None })),
            saving: Arc::default(),
        }
    }

    /// Every change is one push or one assignment, so a panic leaves nothing half done.
    fn owned(&self) -> MutexGuard<'_, Owned> {
        self.state.lock().unwrap_or_else(PoisonError::into_inner)
    }

    #[must_use]
    pub fn snapshot(&self) -> Arc<Snapshot> {
        Arc::clone(self.owned().current())
    }

    pub fn execute(&self, command: Command) -> Result<Reply, ProjectError> {
        match command {
            Command::Set { .. }
            | Command::SetState { .. }
            | Command::Share { .. }
            | Command::SetWeighting { .. }
            | Command::SetWeight { .. }
            | Command::SetShape { .. }
            | Command::Restore { .. } => self.change(command).map(Reply::Snapshot),
            Command::Show { revision } => self.owned().at(revision).map(Reply::Snapshot),
            Command::History => Ok(Reply::History(self.owned().history.clone())),
            Command::Calculate { revision } => {
                let snapshot = self.owned().at(revision)?;
                let patterns = hrpd_engine::calculate_all(&*snapshot.experiment, &snapshot.params)?;
                Ok(Reply::Calculated { snapshot, patterns })
            }
            Command::Refine { method } => self.start(job::Task::Refine(method)),
            Command::Sequence(sequence) => {
                sequence.check(&self.snapshot())?;
                self.start(job::Task::Sequence(sequence))
            }
            Command::Job { id } => Ok(Reply::Job(self.owned().job(id)?.status())),
            Command::Cancel { id } => {
                let job = Arc::clone(self.owned().job(id)?);
                job.cancel();
                Ok(Reply::Job(job.status()))
            }
            Command::Save { path } => {
                let _alone = self.saving.lock().unwrap_or_else(PoisonError::into_inner);
                let history = self.owned().history.clone();
                file::write(&path, &history)?;
                Ok(Reply::Saved(Arc::clone(&history[history.len() - 1])))
            }
            Command::Open { path } => {
                let history = file::read(&path)?;
                let mut owned = self.owned();
                owned.changeable()?;
                owned.history = history;
                Ok(Reply::Snapshot(Arc::clone(owned.current())))
            }
        }
    }

    fn start(&self, task: job::Task) -> Result<Reply, ProjectError> {
        let mut owned = self.owned();
        if let Some(job) = owned.job.iter().find(|job| job.running()) {
            return Err(ProjectError::Busy(job.id()));
        }
        let id = owned.job.as_ref().map_or(1, |job| job.id() + 1);
        let job = Job::start(id, task, Arc::clone(owned.current()), self.clone())?;
        owned.job = Some(Arc::clone(&job));
        Ok(Reply::Started(job))
    }

    fn change(&self, command: Command) -> Result<Arc<Snapshot>, ProjectError> {
        let mut owned = self.owned();
        owned.changeable()?;
        let mut next = match command {
            Command::Restore { revision } => (*owned.at(Some(revision))?).clone(),
            _ => {
                let current = owned.current();
                changed(current, &command)
                    .map_err(|error| hrpd_engine::explain(&*current.experiment, error))?
            }
        };
        next.origin = Origin::Changed(command);
        Ok(owned.commit(next))
    }
}

fn changed(current: &Snapshot, command: &Command) -> Result<Snapshot, EngineError> {
    let mut next = current.clone();
    match command {
        Command::Set { name, value } => {
            if !value.is_finite() {
                return Err(EngineError::Unsupported(format!("{name}: {value}")));
            }
            parameter(&mut next, name)?.value = *value;
        }
        Command::SetState { name, state } => {
            parameter(&mut next, name)?.state = state.clone();
            hrpd_engine::check_ties(&next.params)?;
        }
        Command::Share { name } => {
            let shared = hrpd_engine::shared(&*next.experiment, name)?;
            if shared.is_none() || next.params.remove(name).is_none() {
                return Err(EngineError::Unsupported(format!(
                    "{name} is not a pattern's own value of a shared parameter"
                )));
            }
            hrpd_engine::check_ties(&next.params)?;
        }
        Command::SetWeighting { pattern, weighting } => {
            let setup = &mut member(&mut next, pattern)?.setup;
            if setup.data.sigma.is_some() {
                return Err(EngineError::Unsupported(
                    "the data carry their own uncertainties".into(),
                ));
            }
            setup.weighting = Some(*weighting);
        }
        Command::SetWeight { pattern, weight } => {
            member(&mut next, pattern)?.weight = *weight;
            hrpd_engine::initial_parameters(&*next.experiment)?;
        }
        Command::SetShape {
            pattern,
            phase,
            shape,
        } => {
            let mut with = |shape| {
                *slot(&mut next, pattern, phase.as_deref())? = shape;
                hrpd_engine::initial_parameters(&*next.experiment)
            };
            // The names that are there whatever the shape.
            let others = with(None)?;
            let wanted = with(*shape)?;
            let before = hrpd_engine::initial_parameters(&*current.experiment)?;
            next.params.retain(|name, _| {
                let stays = others.contains_key(name) && wanted.contains_key(name);
                stays || !before.contains_key(name)
            });
            for (name, param) in wanted {
                next.params.entry(name).or_insert(param);
            }
            hrpd_engine::check_ties(&next.params)?;
        }
        _ => unreachable!("not a change of the current snapshot"),
    }
    Ok(next)
}

/// The snapshot with the values of a fit that started from it.
fn refined(from: &Snapshot, method: Method, outcome: &Outcome) -> Snapshot {
    let mut next = from.clone();
    next.origin = Origin::Refined {
        method,
        report: outcome.into(),
    };
    next.params.clone_from(&outcome.params);
    let members = &mut Arc::make_mut(&mut next.experiment).patterns;
    for (member, fitted) in members.iter_mut().zip(&outcome.patterns) {
        member.setup.phases.clone_from(&fitted.phases);
    }
    next
}

fn parameter<'a>(snapshot: &'a mut Snapshot, name: &str) -> Result<&'a mut Param, EngineError> {
    if !snapshot.params.contains_key(name) {
        let shared = hrpd_engine::shared(&*snapshot.experiment, name)?;
        let value = shared.and_then(|shared| Some(snapshot.params.get(&shared)?.value));
        let value = value.ok_or_else(|| EngineError::UnknownParameter(name.to_owned()))?;
        let state = State::Fixed;
        (snapshot.params).insert(name.to_owned(), Param { value, state });
    }
    Ok(snapshot.params.get_mut(name).expect("inserted above"))
}

fn slot<'a>(
    snapshot: &'a mut Snapshot,
    pattern: &str,
    phase: Option<&str>,
) -> Result<&'a mut Option<PeakShape>, EngineError> {
    let setup = &mut member(snapshot, pattern)?.setup;
    let Some(name) = phase else {
        return Ok(&mut setup.shape);
    };
    let found = setup.phases.iter_mut().find(|phase| phase.name == name);
    let found = found.map(|phase| &mut phase.shape);
    found.ok_or_else(|| EngineError::Unsupported(format!("no phase is named {name}")))
}

fn member<'a>(snapshot: &'a mut Snapshot, name: &str) -> Result<&'a mut Member, EngineError> {
    let experiment = Arc::make_mut(&mut snapshot.experiment);
    let mut members = experiment.patterns.iter_mut();
    let found = members.find(|member| member.name == name);
    found.ok_or_else(|| EngineError::Unsupported(format!("no pattern is named {name}")))
}
