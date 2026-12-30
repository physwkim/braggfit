//! Long work, in a thread of its own.

use std::path::Path;
use std::sync::{Arc, Condvar, Mutex, MutexGuard, PoisonError};

use crate::engine::{
    Calculation, Control, EngineError, Outcome, Params, State, Status, Step, Watched,
};
use crate::search::Run;

use crate::project::beside_lines::Apart;
use crate::project::bragg::{Emptied, as_fitted, emptied, held};
use crate::project::compare::{Compare, Compared, Trial};
use crate::project::guard::guarded;
use crate::project::index::{self, Index, Stage};
use crate::project::notes::{not_refined, nothing_free};
use crate::project::search::{Found, Search};
use crate::project::sequence::{FileResult, Opened, Sequence, Together};
use crate::project::survey::{Survey, Surveyed};
use crate::project::waves::{self, Waves};
use crate::project::{Author, Method, Project, ProjectError, Reply, Snapshot, Tally, refined};

#[derive(Clone, Debug)]
pub(crate) enum Task {
    Refine(Method),
    Sequence(Box<Sequence>, Vec<Together>),
    Search(Box<Search>),
    Index(Box<Index>),
    Waves(Box<Waves>),
    Compare(Box<Compare>),
    Survey(Box<Survey>),
}

impl Task {
    /// Looks into the files.
    pub fn sequence(sequence: Sequence) -> Result<Self, ProjectError> {
        let steps = sequence.steps()?;
        Ok(Self::Sequence(Box::new(sequence), steps))
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Kind {
    Refinement,
    Sequence,
    Search,
    Index,
    Waves,
    Compare,
    Survey,
}

/// The last job of each kind and the last refinement that made a snapshot, in the order of their
/// start: one that leaves the project as it is takes nothing away from the results of the others.
#[derive(Debug, Default)]
pub(crate) struct Jobs(Vec<Arc<Job>>);

impl Jobs {
    pub fn last(&self) -> Option<&Arc<Job>> {
        self.0.last()
    }

    pub fn get(&self, id: u64) -> Option<&Arc<Job>> {
        self.0.iter().find(|job| job.id == id)
    }

    pub fn of(&self, kind: Kind) -> Option<&Arc<Job>> {
        self.0.iter().rfind(|job| job.kind() == kind)
    }

    pub fn made(&self, snapshot: &Arc<Snapshot>) -> Option<&Arc<Job>> {
        let of_it = |made: Arc<Snapshot>| Arc::ptr_eq(&made, snapshot);
        self.0.iter().find(|job| job.made().is_some_and(of_it))
    }

    pub fn add(&mut self, job: Arc<Job>) {
        let made = self.0.iter().rfind(|job| job.made().is_some());
        let made = made.map(|job| job.id);
        self.0
            .retain(|old| old.kind() != job.kind() || Some(old.id) == made);
        self.0.push(job);
    }
}

/// Clones of the [`Arc`] outlive the project's own reference to it.
#[derive(Debug)]
pub struct Job {
    id: u64,
    author: Author,
    task: Task,
    /// What it works on.
    snapshot: Arc<Snapshot>,
    control: Control,
    done: Mutex<Done>,
    changed: Condvar,
}

#[derive(Debug, Default)]
struct Done {
    fitting: Option<Fitting>,
    files: Vec<Arc<FileResult>>,
    /// Of each of `files`, if the sequence keeps them.
    cycles: Vec<Vec<(Step, Arc<Watched>)>>,
    runs: Vec<Run>,
    stages: Vec<Stage>,
    compared: usize,
    surveyed: Vec<Arc<Surveyed>>,
    tried: u64,
    end: Option<End>,
}

/// The file of a sequence that is being fitted.
#[derive(Debug)]
struct Fitting {
    /// From 1.
    file: usize,
    start: Arc<Snapshot>,
    /// What the fit before left in the job's control.
    stale: Option<Arc<Watched>>,
}

/// How a job ended.
#[derive(Clone, Debug)]
pub enum End {
    Refined {
        outcome: Arc<Outcome>,
        /// The current snapshot since then; `None` unless it converged.
        committed: Option<Arc<Snapshot>>,
    },
    /// The results are [`JobStatus::files`].
    Sequence {
        /// Then the files after them were not refined.
        cancelled: bool,
        /// Why the table ends early.
        table: Option<String>,
    },
    /// Each candidate has what [`crate::project::Command::TakeSolution`] takes.
    Search {
        /// Then `found` has only the runs that were done.
        cancelled: bool,
        found: Arc<Found>,
    },
    /// Of a search for the cell.
    Index {
        /// Then `found` has only the cells that were found by then.
        cancelled: bool,
        found: Arc<index::Found>,
    },
    /// Of a search for the propagation vector.
    Waves {
        /// Then `found` has only the vectors that were found by then.
        cancelled: bool,
        found: Arc<waves::Found>,
    },
    /// Of a comparison of cells and their space groups.
    Compare {
        /// Then the cells that were not done by then say so.
        cancelled: bool,
        compared: Arc<Compared>,
    },
    /// The results are [`JobStatus::surveyed`].
    Survey {
        /// Then the files after them were not looked at.
        cancelled: bool,
        /// See [`Survey::unused`]; empty if it was cancelled.
        unused: Vec<String>,
    },
    Failed(String),
}

#[derive(Clone, Debug)]
pub struct JobStatus {
    pub id: u64,
    /// Who started it.
    pub author: Author,
    pub kind: Kind,
    pub method: Method,
    /// What the job works on; its results belong to it.
    pub snapshot: Arc<Snapshot>,
    /// Of the fit that runs, or ran last.
    pub step: Option<Step>,
    /// Of a sequence, those done so far.
    pub files: Vec<Arc<FileResult>>,
    /// How many patterns the sequence has, each a file or a frame of one; 0 for any other job.
    pub file_count: usize,
    /// Whether a sequence keeps the iterations of its files, see [`Job::cycles_of`].
    pub keeps_cycles: bool,
    /// Of a search, those done so far, as they ended.
    pub runs: Vec<Run>,
    /// How many runs the search has; 0 for any other job.
    pub run_count: usize,
    /// Of a search for the cell, those begun so far.
    pub stages: Vec<Stage>,
    /// Of a comparison, how many cells are done.
    pub compared: usize,
    /// Of a search for the propagation vector, how many vectors were tried.
    pub tried: u64,
    /// How many cells the comparison has; 0 for any other job.
    pub cell_count: usize,
    /// Of a survey, those done so far.
    pub surveyed: Vec<Arc<Surveyed>>,
    /// How many files the survey has; 0 for any other job.
    pub survey_count: usize,
    /// `None` while it runs.
    pub end: Option<End>,
}

/// Where a running fit is.
#[derive(Clone, Debug)]
pub struct Reached {
    /// The one of a sequence, from 1; the values are then of its data.
    pub file: Option<usize>,
    pub step: Step,
    method: Method,
    model: Arc<Watched>,
    /// The snapshot it started from, with the values of this step.
    pub values: Arc<Snapshot>,
}

impl Reached {
    fn new(
        file: Option<usize>,
        start: &Snapshot,
        method: Method,
        (step, model): (Step, Arc<Watched>),
    ) -> Self {
        let mut values = start.clone();
        let model = match Apart::of(start, method) {
            Ok(Some(apart)) => Arc::new(Watched {
                params: apart.params(start, &model.params),
                extracted: apart.placed(start, &model.extracted),
            }),
            _ => model,
        };
        values.params = Params::clone(&model.params);
        // Those of the fit before.
        (values.fit, values.report) = (None, None);
        Self {
            file,
            step,
            method,
            model,
            values: Arc::new(values),
        }
    }

    /// The patterns there.
    pub fn calculated(&self) -> Result<Vec<Calculation>, EngineError> {
        let experiment = as_fitted(&self.values.experiment, self.method);
        let Watched { params, extracted } = &*self.model;
        crate::engine::calculate_extracted(&*experiment, params, extracted)
    }
}

impl Job {
    pub(crate) fn start(
        (id, author): (u64, Author),
        task: Task,
        snapshot: Arc<Snapshot>,
        project: Project,
    ) -> Result<Arc<Self>, ProjectError> {
        let job = Arc::new(Self {
            id,
            author,
            task,
            snapshot,
            control: Control::default(),
            done: Mutex::default(),
            changed: Condvar::new(),
        });
        if matches!(job.task, Task::Refine(_)) || job.keeps_cycles() {
            job.control.keep();
        }
        let own = Arc::clone(&job);
        let thread = std::thread::Builder::new().name(format!("job {id}"));
        let work = move || {
            let ended = guarded::<_, String>(|| Ok(own.run(&project)));
            let (mut end, next) = ended.unwrap_or_else(|reason| (End::Failed(reason), None));
            // Whoever sees the snapshot also finds the job that made it.
            let mut owned = project.owned();
            if let (End::Refined { committed, .. }, Some(next)) = (&mut end, next) {
                *committed = Some(owned.commit(next));
            }
            own.done().end = Some(end);
            own.changed.notify_all();
            owned.tell();
        };
        let started = thread.spawn(work);
        started.map_err(|error| ProjectError::Refused(format!("no thread for a job: {error}")))?;
        Ok(job)
    }

    /// How it ended and, of a refinement that converged, the snapshot to commit.
    fn run(&self, project: &Project) -> (End, Option<Snapshot>) {
        let end = match &self.task {
            Task::Refine(method) => {
                let outcome = match self.fit(*method, &self.snapshot) {
                    Ok(outcome) => outcome,
                    Err(error) => return (End::Failed(error.to_string()), None),
                };
                let next = (outcome.status == Status::Converged).then(|| {
                    let mut next = refined(&self.snapshot, *method, &outcome);
                    next.author = self.author;
                    next
                });
                let end = End::Refined {
                    outcome: Arc::new(outcome),
                    committed: None,
                };
                return (end, next);
            }
            Task::Sequence(sequence, steps) => sequence.run(
                steps,
                &self.snapshot,
                &self.control,
                |file, start| {
                    self.begin(file, start);
                    self.fit(sequence.method, start)
                },
                |result| {
                    let cycles = self.control.take_kept();
                    let mut done = self.done();
                    done.files.push(result);
                    if self.keeps_cycles() {
                        done.cycles.push(cycles);
                    }
                    drop(done);
                    self.changed.notify_all();
                    project.owned().tell();
                },
            ),
            Task::Search(search) => {
                let found = search.run(
                    &self.snapshot,
                    &self.control,
                    |snapshot| self.fit(Method::LeBail, snapshot),
                    &|run| {
                        self.done().runs.push(run.clone());
                        self.changed.notify_all();
                        project.owned().tell();
                    },
                );
                match found {
                    Ok((cancelled, found)) => End::Search {
                        cancelled,
                        found: Arc::new(found),
                    },
                    Err(reason) => End::Failed(reason),
                }
            }
            Task::Index(index) => {
                let mut told = |stage| {
                    self.done().stages.push(stage);
                    self.changed.notify_all();
                    project.owned().tell();
                };
                match index.run(&self.snapshot, &self.control, &mut told) {
                    Ok((cancelled, found)) => End::Index { cancelled, found },
                    Err(reason) => End::Failed(reason),
                }
            }
            Task::Waves(waves) => {
                let told = |count| {
                    let mut done = self.done();
                    done.tried = done.tried.max(count);
                    drop(done);
                    self.changed.notify_all();
                    project.owned().tell();
                };
                match waves.run(&self.snapshot, &self.control, &told) {
                    Ok((cancelled, found)) => End::Waves { cancelled, found },
                    Err(reason) => End::Failed(reason),
                }
            }
            Task::Compare(compare) => {
                let mut told = |count| {
                    self.done().compared = count;
                    self.changed.notify_all();
                    project.owned().tell();
                };
                match compare.run(&self.snapshot, &self.control, &mut told) {
                    Ok((cancelled, compared)) => End::Compare {
                        cancelled,
                        compared,
                    },
                    Err(reason) => End::Failed(reason),
                }
            }
            Task::Survey(survey) => {
                let cancelled = survey.run(&self.control, |row| {
                    self.done().surveyed.push(row);
                    self.changed.notify_all();
                    project.owned().tell();
                });
                let unused = match cancelled {
                    true => Vec::new(),
                    false => survey.unused(&self.done().surveyed),
                };
                End::Survey { cancelled, unused }
            }
        };
        (end, None)
    }

    fn fit(&self, method: Method, snapshot: &Snapshot) -> Result<Outcome, EngineError> {
        if let Some(apart) = Apart::of(snapshot, method)? {
            let outcome = self.fit(method, &apart.snapshot);
            return apart.whole(snapshot, outcome.map_err(|error| apart.refused(error))?);
        }
        let experiment = &*snapshot.experiment;
        let held = held(snapshot, method)?;
        let mut params = snapshot.params.clone();
        for (_, param) in params.iter_mut().filter(|(name, _)| held.contains(name)) {
            param.state = State::Fixed;
        }
        let outcome = match method {
            Method::Rietveld => crate::engine::rietveld(experiment, &params, &self.control),
            Method::LeBail => crate::engine::lebail(experiment, &params, &self.control),
        };
        let mut outcome = outcome.map_err(nothing_free)?;
        for (name, param) in &mut outcome.params {
            if held.contains(name) {
                param.state.clone_from(&snapshot.params[name].state);
            }
        }
        outcome.warnings.extend(not_refined(&held));
        if outcome.status == Status::Converged {
            let Emptied { members, all } = emptied(experiment, &outcome.params, method);
            let said = members.iter().map(|member| {
                let of = match experiment.patterns.len() {
                    1 => String::new(),
                    _ => format!(" of {}", member.name),
                };
                format!(
                    "the scale of every phase{of} went to 0, which leaves no calculated peaks; \
                     check the cell, the zero, the widths and the structure"
                )
            });
            let mut said = said.collect::<Vec<_>>();
            match all && !said.is_empty() {
                true => outcome.status = Status::NotConverged(said.swap_remove(0)),
                false => outcome.warnings.extend(said),
            }
        }
        Ok(outcome)
    }

    fn begin(&self, file: usize, start: &Snapshot) {
        let mut start = start.clone();
        start.revision = self.snapshot.revision;
        let mut done = self.done();
        done.fitting = Some(Fitting {
            file,
            start: Arc::new(start),
            stale: self.watched().map(|(_, model)| model),
        });
    }

    fn done(&self) -> MutexGuard<'_, Done> {
        self.done.lock().unwrap_or_else(PoisonError::into_inner)
    }

    #[must_use]
    pub fn id(&self) -> u64 {
        self.id
    }

    #[must_use]
    pub fn author(&self) -> Author {
        self.author
    }

    #[must_use]
    pub fn kind(&self) -> Kind {
        match self.task {
            Task::Refine(_) => Kind::Refinement,
            Task::Sequence(..) => Kind::Sequence,
            Task::Search(_) => Kind::Search,
            Task::Index(_) => Kind::Index,
            Task::Waves(_) => Kind::Waves,
            Task::Compare(_) => Kind::Compare,
            Task::Survey(_) => Kind::Survey,
        }
    }

    pub(crate) fn about(&self) -> &Arc<Snapshot> {
        &self.snapshot
    }

    fn made(&self) -> Option<Arc<Snapshot>> {
        match &self.done().end {
            Some(End::Refined { committed, .. }) => committed.clone(),
            _ => None,
        }
    }

    #[must_use]
    pub fn running(&self) -> bool {
        self.done().end.is_none()
    }

    pub fn cancel(&self) {
        self.control.cancel();
    }

    #[must_use]
    pub fn status(&self) -> JobStatus {
        self.report(&self.done())
    }

    /// From the next step of its fit on, keeps the model for [`Self::watched`].
    pub fn watch(&self) {
        self.control.watch();
    }

    /// The latest step of its fit and the model there, see [`Control::watched`].
    #[must_use]
    pub fn watched(&self) -> Option<(Step, Arc<Watched>)> {
        self.control.watched()
    }

    /// The latest step of a running refinement, or of the file that a running sequence is at;
    /// `None` between two files and for other jobs. Needs [`Self::watch`].
    #[must_use]
    pub fn reached(&self) -> Option<Reached> {
        let done = self.done();
        if done.end.is_some() {
            return None;
        }
        // Under the lock, so that no other file begins between the two.
        let (step, model) = self.watched()?;
        let (file, start) = match (&self.task, &done.fitting) {
            (Task::Refine(_), _) => (None, &self.snapshot),
            (Task::Sequence(..), Some(own)) => {
                let stale = own.stale.as_ref();
                if stale.is_some_and(|stale| Arc::ptr_eq(stale, &model)) {
                    return None;
                }
                (Some(own.file), &own.start)
            }
            _ => return None,
        };
        let start = Arc::clone(start);
        drop(done);
        Some(Reached::new(file, &start, self.method(), (step, model)))
    }

    /// The start and every step so far of a refinement that runs or has ended, without the first
    /// `seen`; nothing for other jobs.
    #[must_use]
    pub fn cycles(&self, seen: usize) -> Vec<Reached> {
        if !matches!(self.task, Task::Refine(_)) {
            return Vec::new();
        }
        let steps = self.control.kept(seen).into_iter();
        steps
            .map(|at| Reached::new(None, &self.snapshot, self.method(), at))
            .collect()
    }

    fn keeps_cycles(&self) -> bool {
        matches!(&self.task, Task::Sequence(sequence, _) if sequence.cycles)
    }

    /// As [`Self::cycles`], of the pattern `number`, from 1, of a sequence with
    /// [`Sequence::cycles`]. Reads its file again.
    pub fn cycles_of(&self, number: usize) -> Result<Vec<Reached>, ProjectError> {
        let opened = self.open(number)?;
        if !self.keeps_cycles() {
            let text = format!(
                "job {}: the iterations of its files were not kept, which has to be asked for \
                 before it starts",
                self.id
            );
            return Err(ProjectError::Refused(text));
        }
        let steps = self.done().cycles[number - 1].clone();
        let reached = |at| Reached::new(Some(number), &opened.snapshot, self.method(), at);
        Ok(steps.into_iter().map(reached).collect())
    }

    pub(crate) fn method(&self) -> Method {
        match &self.task {
            Task::Refine(method) => *method,
            Task::Sequence(sequence, _) => sequence.method,
            Task::Search(_)
            | Task::Index(_)
            | Task::Waves(_)
            | Task::Compare(_)
            | Task::Survey(_) => Method::LeBail,
        }
    }

    /// The pattern `number`, from 1, of a sequence. Reads its file again.
    pub fn open(&self, number: usize) -> Result<Opened, ProjectError> {
        let opened = match &self.task {
            Task::Sequence(sequence, _) => {
                let done = self.done().files.clone();
                sequence.open(number, &done, &self.snapshot)
            }
            Task::Refine(_)
            | Task::Search(_)
            | Task::Index(_)
            | Task::Waves(_)
            | Task::Compare(_)
            | Task::Survey(_) => Err("it is not a sequence".into()),
        };
        opened.map_err(|reason| ProjectError::Refused(format!("job {}: {reason}", self.id)))
    }

    pub(crate) fn write_table(&self, path: &Path) -> Result<(), ProjectError> {
        let refuse = |reason: &str| {
            let text = format!("job {}: {reason}", self.id);
            Err(ProjectError::Refused(text))
        };
        let Task::Sequence(sequence, steps) = &self.task else {
            return refuse("it is not a sequence");
        };
        let done = {
            let done = self.done();
            if done.end.is_none() {
                return refuse("its table is written when it has ended");
            }
            done.files.clone()
        };
        sequence.write_table(path, steps, &done, &self.snapshot)
    }

    /// Returns when more than `seen` files, runs, stages, cells or structures are there or the job has ended.
    #[must_use]
    pub fn wait_beyond(&self, seen: usize) -> JobStatus {
        let news = |done: &mut Done| {
            let count = (done.files.len())
                .max(done.runs.len())
                .max(done.stages.len())
                .max(done.compared)
                .max(done.surveyed.len());
            done.end.is_none() && count <= seen
        };
        let done = self.changed.wait_while(self.done(), news);
        self.report(&done.unwrap_or_else(PoisonError::into_inner))
    }

    /// Returns when the job has ended.
    #[must_use]
    pub fn wait(&self) -> JobStatus {
        self.wait_beyond(usize::MAX)
    }

    fn report(&self, done: &Done) -> JobStatus {
        JobStatus {
            id: self.id,
            author: self.author,
            kind: self.kind(),
            method: self.method(),
            snapshot: Arc::clone(&self.snapshot),
            step: self.control.step(),
            files: done.files.clone(),
            keeps_cycles: self.keeps_cycles(),
            file_count: match &self.task {
                Task::Sequence(_, steps) => steps.len(),
                Task::Refine(_)
                | Task::Search(_)
                | Task::Index(_)
                | Task::Waves(_)
                | Task::Compare(_)
                | Task::Survey(_) => 0,
            },
            runs: done.runs.clone(),
            run_count: match &self.task {
                Task::Search(search) => search.options.runs,
                Task::Refine(_)
                | Task::Sequence(..)
                | Task::Index(_)
                | Task::Waves(_)
                | Task::Compare(_)
                | Task::Survey(_) => 0,
            },
            stages: done.stages.clone(),
            compared: done.compared,
            tried: done.tried,
            cell_count: match &self.task {
                Task::Compare(compare) => compare.cells.len(),
                _ => 0,
            },
            surveyed: done.surveyed.clone(),
            survey_count: match &self.task {
                Task::Survey(survey) => survey.files.len(),
                _ => 0,
            },
            end: done.end.clone(),
        }
    }
}

impl JobStatus {
    /// The cells that it found or compared, for [`crate::project::Compare`] and [`crate::project::AddCell`], with
    /// the best group of each where it knows one. `None` for a cell that could not be compared.
    #[must_use]
    pub fn cells(&self) -> Vec<Option<(Trial, Option<String>)>> {
        match &self.end {
            Some(End::Index { found, .. }) => {
                let cells = found.cells.iter();
                cells.map(|own| Some((own.into(), None))).collect()
            }
            Some(End::Compare { compared, .. }) => {
                let group = |cell| Some(compared.best_of(cell)?.groups.first()?.hall.clone());
                let cells = compared.cells.iter().enumerate();
                cells
                    .map(|(i, own)| Some((own.as_ref().ok()?.trial, group(i))))
                    .collect()
            }
            _ => Vec::new(),
        }
    }

    /// Of a sequence.
    #[must_use]
    pub fn tally(&self) -> Tally {
        Tally::of(self.files.iter().map(|file| &**file))
    }
}

impl Reply {
    /// The job of [`Self::Started`].
    #[must_use]
    pub fn job(&self) -> Option<&Arc<Job>> {
        match self {
            Self::Started(job) => Some(job),
            _ => None,
        }
    }
}
