//! The project behind the window. The window sends actions and reads the last [`View`]; every
//! command, file and calculation runs on a thread of its own.

use std::collections::{BTreeMap, BTreeSet, HashSet};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::sync::mpsc::{Receiver, RecvTimeoutError, Sender, channel};
use std::sync::{Arc, Condvar, Mutex, MutexGuard, PoisonError};
use std::thread::JoinHandle;
use std::time::{Duration, Instant};

use braggfit_crystal::ReciprocalPlane;
use braggfit_engine::{
    Coordination, Experiment, Found, Member, Params, Soft, StackOrder, State, Synthesis, Valences,
};
use braggfit_mcp::absences::{GroupsFromReflections, from_reflections};
use braggfit_mcp::contrast::contrast;
use braggfit_mcp::correlation::Correlations;
use braggfit_mcp::density::{AskedSection, Cut, Drawn, density, given as given_density};
use braggfit_mcp::drawing::{Look, drawing};
use braggfit_mcp::paper::{self, Further};
use braggfit_mcp::planes;
use braggfit_mcp::plot::{Format, Plot, converted, picture};
use braggfit_mcp::reflections::{Pow, file_text, reflections};
use braggfit_mcp::simulate::{simulated, simulated_crystal};
use braggfit_mcp::structure::Painter;
use braggfit_mcp::view::{self, Judged};
use braggfit_mcp::{Created, Folders, Http, Opened, Reader, Server, Source as From};
use braggfit_mcp::{landscape, layers, polyhedra, restraints, survey, valence};
use braggfit_project::absences::Absences;
use braggfit_project::beside::{self, Seen};
use braggfit_project::change::Changed;
use braggfit_project::combine::Combination;
use braggfit_project::control::{self, Beside, Options};
use braggfit_project::control_file::ControlFile;
use braggfit_project::create::New;
use braggfit_project::given;
use braggfit_project::instrument::Given;
use braggfit_project::notes::lacks_length;
use braggfit_project::pairs;
use braggfit_project::resolution::{Resolution, file_of_pattern};
use braggfit_project::steps::{Steps, steps};
use braggfit_project::williamson_hall::WilliamsonHall;
use braggfit_project::{
    Author, Caller, Command, Compare, CrystalSimulation, End, Index, Job, JobStatus, Kind, Method,
    Opening, Project, ProjectError, Reached, Reply, Search, Sequence, Simulation, Snapshot, Survey,
    Waves, azint, guarded, index, waves,
};
use serde_json::Value;

use crate::edits::Edit;
use crate::picture::Rows;
use crate::search::Form;
use crate::table::{self, Line, Row};

/// When the next step of a running fit may be drawn, so that drawing takes at most one part in
/// [`Pace::SHARE`] of the time the fit has run.
pub struct Pace {
    job: Option<u64>,
    /// The end of the last drawing, or the start of the fit if that is later.
    from: Instant,
    cost: Duration,
}

impl Pace {
    pub const SHARE: u32 = 20;

    pub fn new() -> Self {
        Self {
            job: None,
            from: Instant::now(),
            cost: Duration::ZERO,
        }
    }

    pub fn drawn(&mut self, cost: Duration) {
        self.from = Instant::now();
        self.cost = cost;
    }

    /// What is left to wait before a step of this job is drawn.
    pub fn early(&mut self, job: u64) -> Duration {
        if self.job != Some(job) {
            self.job = Some(job);
            self.from = Instant::now();
        }
        (self.from + self.cost * Self::SHARE).saturating_duration_since(Instant::now())
    }
}

impl Default for Pace {
    fn default() -> Self {
        Self::new()
    }
}

/// How often a running job is looked at.
const POLL: Duration = Duration::from_millis(100);

const NO_MAP: &str = "no map was calculated yet";

pub enum Action {
    /// All of them or none.
    Change(Vec<Command>),
    /// Commands that hold parts of the model as they were in the snapshot `of`.
    Replace {
        commands: Vec<Command>,
        of: SnapshotId,
    },
    /// All bodies, as [`braggfit_mcp::view::bodies`] reads them from the snapshot `of`.
    Bodies {
        asked: Vec<Value>,
        of: SnapshotId,
    },
    Geometry {
        reach: f64,
    },
    /// Adds restraints to the present distances and angles.
    Restrain(Soft),
    Polyhedra {
        phase: Option<String>,
        asked: Coordination,
        /// Of the distribution of the distances (Å).
        step: Option<f64>,
    },
    /// Of a phase, the charges and the pairs as [`braggfit_mcp::valence`] reads them.
    Valences {
        phase: Option<String>,
        charges: String,
        pairs: String,
        table: Option<PathBuf>,
    },
    /// Finds them; `charges` has those that are known, the rest as for [`Self::Valences`].
    Charges {
        phase: Option<String>,
        charges: String,
        pairs: String,
        table: Option<PathBuf>,
    },
    ValenceMap(Box<landscape::Asked>),
    /// The space groups that go with extracted intensities.
    Absences(Box<GroupsFromReflections>),
    /// The map of a phase in a pattern.
    Density {
        pattern: String,
        phase: String,
        synthesis: Synthesis,
    },
    /// The map of coefficients in a file, in the cell of a phase.
    GivenDensity {
        phase: String,
        given: Box<given::Given>,
        synthesis: Synthesis,
    },
    /// A plane through the map in [`Place::density`].
    Section(AskedSection),
    Undo,
    Redo,
    /// Back to the last thing that a person did. A job of an AI that runs is cancelled.
    UndoAi,
    Refine(Method),
    /// Changes the model and refines.
    Stage(Vec<Command>, Method),
    /// One stage after the other, as long as each converges.
    Stages(Vec<Vec<Command>>, Method),
    Sequence(Sequence),
    Search(Box<Search>),
    Index(Box<Index>),
    Waves(Box<Waves>),
    Compare(Box<Compare>),
    Survey(Box<Survey>),
    Open(PathBuf),
    /// A file of [`Session::rescue`], which goes once its project is saved or given up.
    Recover(PathBuf),
    New(Box<New>),
    Save(PathBuf),
    Pcr(Pcr),
    /// The values from a file onto a pattern.
    Instrument {
        given: Box<Given>,
        path: PathBuf,
        pattern: String,
    },
    Export(Export, PathBuf),
    /// Of the snapshot whose losses were shown.
    ControlFile(Arc<Snapshot>, PathBuf),
    Combine(Combination, PathBuf),
    /// Writes that of a sequence that has ended.
    Table {
        job: u64,
        path: PathBuf,
    },
    Serve(u16),
    StopServing,
}

impl Action {
    /// Not of one that has all that it needs.
    fn reads_the_project(&self) -> bool {
        match self {
            Self::ControlFile(..) | Self::Combine(..) | Self::Serve(_) | Self::StopServing => false,
            Self::Export(export, _) => !matches!(
                export,
                Export::CrystalList(_)
                    | Export::PowderList(_)
                    | Export::Picture(_)
                    | Export::Cif(_)
                    | Export::Rod(_)
                    | Export::Layers(_)
                    | Export::Plane(..)
                    | Export::Resolution(_)
                    | Export::WilliamsonHall(_)
                    | Export::Changed(_)
            ),
            _ => true,
        }
    }
}

pub struct Pcr {
    pub path: PathBuf,
    pub data: Option<PathBuf>,
    /// Without `data`, whether they are looked for beside the file.
    pub seek: bool,
    pub magnetic_form_factors: Option<PathBuf>,
    pub geometry: Option<control::Geometry>,
    pub temperature: Option<f64>,
    pub options: Options,
}

#[derive(Clone, Debug, PartialEq)]
pub enum Export {
    Report,
    /// The whole refinement as a CIF with the items of another one, or as a report with a picture.
    Archive {
        items: Option<PathBuf>,
        picture: Option<PathBuf>,
    },
    Correlations,
    /// Those of a list of intensities.
    Merged {
        pattern: String,
        phase: String,
    },
    Reflections {
        pattern: String,
        phase: Option<String>,
    },
    /// For XLENS, but as FullProf writes them.
    FullProfPow {
        pattern: String,
        phase: String,
    },
    /// Those of a Le Bail fit, summed where they overlap.
    Overlapping {
        pattern: String,
        phase: String,
    },
    /// The map in [`Place::density`], or its peaks, by the name of the file.
    Density,
    /// The map in [`Place::landscape`], or its minima, by the name of the file.
    ValenceMap,
    /// Of the last survey of structures.
    Survey,
    /// The plane in [`Place::section`]: its picture, or its values, by the name of the file.
    Section,
    Curves {
        pattern: String,
    },
    /// Calculated after every iteration of the last refinement.
    Cycles {
        pattern: String,
    },
    /// The same of the file, from 1, of a sequence.
    CyclesOfFile {
        job: u64,
        file: usize,
        pattern: String,
    },
    Data {
        pattern: String,
    },
    /// Data with the noise of counting.
    Simulated {
        pattern: String,
        simulation: Simulation,
    },
    /// The reflections of a crystal, as a list to load.
    SimulatedCrystal {
        pattern: String,
        simulation: CrystalSimulation,
    },
    /// What resonant scattering changes against the pattern `reference`.
    AnomalousDifference {
        pattern: String,
        reference: String,
    },
    /// The list of its peaks.
    Peaks {
        pattern: String,
    },
    /// Those of a G(r), of all phases or of one, up to `reach` (Å).
    Pairs {
        pattern: String,
        phase: Option<String>,
        reach: Option<f64>,
    },
    /// The widths it has now, as a resolution file.
    Widths {
        pattern: String,
    },
    Structure {
        pattern: String,
        phase: String,
    },
    /// Merged intensities, which are not of the project.
    CrystalList(String),
    PowderList(String),
    /// Widths of an instrument, .irf or .json by the name of the file.
    Resolution(Arc<Resolution>),
    /// The breadths of the peaks, .whp or .ass by the name of the file.
    WilliamsonHall(Arc<WilliamsonHall>),
    /// A pattern made into other data, as text.
    Changed(Arc<Changed>),
    /// The intensity along a rod of layers.
    Rod(Arc<layers::Along>),
    /// One stack of layers, .cif or a drawing by the name of the file.
    Stack {
        of: layers::Of,
        order: StackOrder,
    },
    /// A plane of reciprocal space of layers.
    Layers(Arc<layers::Picture>),
    /// A plane of a reciprocal lattice as it was seen.
    Plane(Arc<ReciprocalPlane>, planes::View),
    /// The structure in 3D as the window showed it, a PNG.
    Picture(Vec<u8>),
    /// Made by a small calculation.
    Cif(String),
    /// For a program that draws structures, by the name of the file.
    Drawing {
        phase: Option<String>,
        look: Box<Look>,
    },
    /// Input of the program SHAPE.
    Shape {
        phase: Option<String>,
        asked: Coordination,
    },
    /// In the format of the name of the file.
    Plot(Plot),
}

/// Where an answer is shown.
#[derive(Clone, Debug, PartialEq)]
pub enum Subject {
    Field(Edit),
    /// The form that is open.
    Form,
    Window,
}

#[derive(Clone, Debug)]
pub struct Answer {
    pub subject: Subject,
    pub result: Result<Done, String>,
}

#[derive(Clone, Debug, Default)]
pub struct Done {
    pub words: Option<String>,
    /// Of an import, by line.
    pub notes: Vec<String>,
    /// The search that a file which was opened asks for.
    pub opened: Option<Box<Form>>,
}

/// A snapshot among those of every project that was open: the revisions of each count from its file.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct SnapshotId {
    pub opening: Opening,
    pub revision: u64,
}

impl SnapshotId {
    pub fn of(snapshot: &Snapshot) -> Self {
        Self {
            opening: snapshot.opening,
            revision: snapshot.revision,
        }
    }
}

/// What the watcher last saw of the project.
pub struct View {
    pub snapshot: Arc<Snapshot>,
    pub history: Vec<Arc<Snapshot>>,
    pub lines: Vec<Line>,
    pub rows: Vec<Row>,
    /// The last one, of whatever kind.
    pub job: Option<JobStatus>,
    pub refinement: Option<JobStatus>,
    pub sequence: Option<JobStatus>,
    pub search: Option<JobStatus>,
    pub index: Option<JobStatus>,
    /// The last search for a propagation vector.
    pub waves: Option<JobStatus>,
    /// The last comparison of cells.
    pub compare: Option<JobStatus>,
    pub survey: Option<JobStatus>,
    pub unsaved: bool,
    pub beside: beside::Beside,
    /// By job that a call of [`Self::beside`] started and that has ended: why, if it failed. The
    /// project forgets a job when the next one of its kind starts.
    pub ended: BTreeMap<u64, Option<String>>,
    /// `None` if a person had the last word.
    pub theirs: Option<Arc<Theirs>>,
    handle: Option<Arc<Job>>,
}

#[derive(Debug, PartialEq, Eq)]
pub enum CallState {
    Runs,
    Done,
    Refused(String),
    /// Its job did.
    Failed(String),
    /// Its job gave way to the next one before the window looked.
    Unknown,
}

/// What an AI changed since a person last did something.
pub struct Theirs {
    /// How the person left it.
    pub before: Arc<Snapshot>,
    pub names: BTreeSet<String>,
    /// Whether anything beside the parameters changed.
    pub model: bool,
}

impl View {
    pub fn running(&self) -> Option<&JobStatus> {
        self.job.as_ref().filter(|job| job.end.is_none())
    }

    /// What the last search for a cell gave.
    pub fn indexed(&self) -> Option<&index::Found> {
        match &self.index.as_ref()?.end {
            Some(End::Index { found, .. }) => Some(found),
            _ => None,
        }
    }

    /// What the last search for a propagation vector gave.
    pub fn vectors(&self) -> Option<&waves::Found> {
        match &self.waves.as_ref()?.end {
            Some(End::Waves { found, .. }) => Some(found),
            _ => None,
        }
    }

    /// The last comparison of cells, unless a later search found others.
    pub fn compared(&self) -> Option<&JobStatus> {
        let searched = self.index.as_ref().map(|job| job.id);
        (self.compare.as_ref()).filter(|job| searched.is_none_or(|id| id < job.id))
    }

    pub fn steps(&self) -> Steps {
        steps(&self.history)
    }

    /// A call that started a job ends with that job.
    pub fn state_of(&self, call: &beside::Call) -> CallState {
        match (&call.ended, call.job) {
            (None, _) => CallState::Runs,
            (Some(Err(reason)), _) => CallState::Refused(reason.clone()),
            (Some(Ok(())), None) => CallState::Done,
            (Some(Ok(())), Some(id)) => match self.ended.get(&id) {
                Some(None) => CallState::Done,
                Some(Some(reason)) => CallState::Failed(reason.clone()),
                None if self.job.as_ref().is_some_and(|job| job.id == id) => CallState::Runs,
                None => CallState::Unknown,
            },
        }
    }

    /// What tells the open project from those before it.
    pub fn project(&self) -> Opening {
        self.snapshot.opening
    }

    pub fn now(&self) -> SnapshotId {
        SnapshotId::of(&self.snapshot)
    }

    /// `None` for one of another project too.
    pub fn at(&self, id: SnapshotId) -> Option<&Arc<Snapshot>> {
        self.history.iter().find(|s| SnapshotId::of(s) == id)
    }
}

/// Which curves are drawn.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Source {
    #[default]
    Current,
    Revision(SnapshotId),
    /// The last refinement, whether or not it converged.
    Fit,
    /// One of a sequence, from 1.
    File {
        job: u64,
        file: usize,
    },
}

/// How far the running fit of the present model is.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct At {
    pub job: u64,
    /// The one of a sequence, from 1.
    pub file: Option<usize>,
    pub iteration: usize,
}

impl At {
    fn new(job: u64, reached: &Reached) -> Self {
        Self {
            job,
            file: reached.file,
            iteration: reached.step.iteration,
        }
    }

    pub fn text(&self) -> String {
        let iteration = self.iteration;
        match self.file {
            Some(file) => format!("File {file} of the series, step {iteration} of the running fit"),
            None => format!("Step {iteration} of the running fit"),
        }
    }
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Wanted {
    pub source: Source,
    /// The snapshot whose curves are laid over them.
    pub against: Option<SnapshotId>,
    /// The present one; `None` before the first look.
    pub now: Option<SnapshotId>,
    /// The last refinement, once it ended.
    pub ended: Option<u64>,
    pub step: Option<At>,
}

impl Wanted {
    /// A window that has not seen yet that another project is open may ask for one of its past.
    fn leave_former(&mut self) {
        let Some(now) = self.now else {
            return;
        };
        if matches!(self.source, Source::Revision(id) if id.opening != now.opening) {
            self.source = Source::Current;
        }
        self.against = self.against.filter(|id| id.opening == now.opening);
    }

    /// Without what changes by itself while a fit runs.
    pub fn at_rest(self) -> Self {
        Self { step: None, ..self }
    }
}

/// The curves of another snapshot.
#[derive(Clone)]
pub struct Overlay {
    pub snapshot: Arc<Snapshot>,
    pub curves: Vec<view::Curves>,
}

#[derive(Clone)]
pub struct Shown {
    pub wanted: Wanted,
    pub snapshot: Arc<Snapshot>,
    /// The snapshot with the values that the curves are calculated from.
    pub values: Arc<Snapshot>,
    pub curves: Result<Vec<view::Curves>, String>,
    /// Of `wanted.against`.
    pub overlay: Option<Result<Overlay, String>>,
    /// By pattern.
    pub marks: Vec<(String, Result<Rows, String>)>,
    /// The last refinement; `None` before the first.
    pub judged: Option<Result<Arc<Judged>, String>>,
    /// Nothing can be calculated from the structure before the length of an atom is given.
    pub lacks_length: bool,
    /// The curves are no longer those of the last refinement.
    pub moved: bool,
}

/// Where the project is kept and who else may reach it.
#[derive(Clone, Debug, Default)]
pub struct Place {
    /// With a snapshot of the project it is of: a client can open another one.
    file: Option<(PathBuf, SnapshotId)>,
    /// What the project was recovered from, as long as no other file holds it.
    recovered: Option<PathBuf>,
    pub folder: PathBuf,
    pub stages: Vec<Vec<(String, State)>>,
    /// The snapshot that the stages were read with.
    pub opened: Option<SnapshotId>,
    pub server: Option<Serving>,
    /// The project that all below was calculated in.
    opening: Option<Opening>,
    pub geometry: Option<Arc<Geometry>>,
    pub polyhedra: Option<Arc<polyhedra::Shown>>,
    /// With the snapshot that it was found in.
    pub absences: Option<(u64, Arc<Absences>)>,
    pub valences: Option<Arc<valence::Summed>>,
    pub charges: Option<Arc<valence::Charged>>,
    pub landscape: Option<Arc<landscape::Mapped>>,
    pub density: Option<Arc<Drawn>>,
    pub section: Option<Arc<Cut>>,
}

impl Place {
    fn enter(&mut self, opening: Opening) {
        self.opening = Some(opening);
        self.geometry = None;
        self.polyhedra = None;
        self.absences = None;
        self.valences = None;
        self.charges = None;
        self.landscape = None;
        self.density = None;
        self.section = None;
    }
}

/// The distances and angles in a snapshot.
#[derive(Debug, PartialEq)]
pub struct Geometry {
    pub revision: u64,
    pub found: Vec<Found>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Serving {
    pub port: u16,
    pub token: String,
}

struct Shared {
    view: Mutex<Arc<View>>,
    /// Held from the look at the project until `view` has it, so that no older look follows.
    looking: Mutex<()>,
    /// Requests without an answer.
    pending: AtomicUsize,
    shown: Mutex<Option<Arc<Shown>>>,
    place: Mutex<Arc<Place>>,
    answers: Mutex<Vec<Answer>>,
    wanted: Mutex<Option<Wanted>>,
    /// Where the refinement of `Wanted::step` is.
    reached: Mutex<Option<(At, Reached)>>,
    /// `wanted` changed, or there is nothing more to calculate (`None`).
    asked: Condvar,
    /// What still waits for the worker is dropped.
    closing: AtomicBool,
    repaint: Box<dyn Fn() + Send + Sync>,
}

fn locked<T>(mutex: &Mutex<T>) -> MutexGuard<'_, T> {
    mutex.lock().unwrap_or_else(PoisonError::into_inner)
}

impl Shared {
    fn want(&self, change: impl FnOnce(&mut Wanted)) {
        if let Some(wanted) = &mut *locked(&self.wanted) {
            change(wanted);
            wanted.leave_former();
        }
        self.asked.notify_all();
    }

    /// Returns whether a job runs.
    fn refresh(&self, project: &Project) -> bool {
        let looking = locked(&self.looking);
        let before = Arc::clone(&locked(&self.view));
        let view = look(project, Some(&before));
        let running = view.running().is_some();
        let now = view.now();
        let ended = view.refinement.as_ref().filter(|job| job.end.is_some());
        let ended = ended.map(|job| job.id);
        let step = self.reach(&view);
        {
            let mut place = locked(&self.place);
            if place.opening != Some(now.opening) {
                Arc::make_mut(&mut place).enter(now.opening);
            }
        }
        *locked(&self.view) = Arc::new(view);
        self.want(|wanted| {
            if wanted
                .now
                .is_some_and(|before| before.opening != now.opening)
            {
                wanted.source = Source::Current;
            }
            wanted.now = Some(now);
            wanted.ended = ended;
            wanted.step = step.filter(|_| wanted.source == Source::Current);
        });
        drop(looking);
        (self.repaint)();
        running
    }

    /// The one place where the values of a running fit come in.
    fn reach(&self, view: &View) -> Option<At> {
        let mut last = locked(&self.reached);
        let status = view.job.as_ref();
        let of_it = status.is_some_and(|job| job.snapshot.opening == view.project());
        let job = (view.handle.as_ref()).filter(|job| of_it && job.running());
        let reached = job.and_then(|job| {
            job.watch();
            // Before the first step it is the model itself.
            let reached = job.reached().filter(|own| own.step.iteration > 0);
            let reached = match reached {
                Some(reached) => (At::new(job.id(), &reached), reached),
                // A sequence that goes on to the next file.
                None => last.take().filter(|(at, _)| at.job == job.id())?,
            };
            // A change meanwhile has made another model of it.
            (reached.1.values.revision == view.snapshot.revision).then_some(reached)
        });
        *last = reached;
        last.as_ref().map(|(at, _)| *at)
    }

    fn answer(&self, answer: Answer) {
        locked(&self.answers).push(answer);
        self.pending.fetch_sub(1, Ordering::SeqCst);
        (self.repaint)();
    }

    /// Without a request that waits for it.
    fn tell(&self, answer: Answer) {
        locked(&self.answers).push(answer);
        (self.repaint)();
    }
}

enum Wake {
    Changed,
    /// For what the window tells, as it must not wait for the project itself.
    Do(Box<dyn FnOnce(&Project) + Send>),
    Stop,
}

struct Request {
    action: Action,
    base: SnapshotId,
    subject: Subject,
}

enum Asked {
    Do(Request),
    /// The job of the stage before has ended.
    Next(Stages, JobStatus),
    Stop,
}

struct Stages {
    left: std::vec::IntoIter<Vec<Command>>,
    count: usize,
    method: Method,
}

pub struct Session {
    /// `None` once closed.
    project: Option<Project>,
    shared: Arc<Shared>,
    requests: Option<Sender<Asked>>,
    wake: Sender<Wake>,
    /// The worker is the last.
    threads: Vec<JoinHandle<()>>,
}

pub fn empty() -> Result<Project, ProjectError> {
    Project::new(Experiment {
        patterns: Vec::new(),
        restraints: Vec::new(),
        restraints_by_chi2: false,
        bodies: Vec::new(),
    })
}

impl Session {
    /// `folder` is where files are looked for until a project is opened. `repaint` is called when
    /// there is something new to show.
    pub fn start(
        folder: PathBuf,
        reader: Reader,
        painter: Option<Painter>,
        repaint: impl Fn() + Send + Sync + 'static,
    ) -> Result<Self, String> {
        let project = empty().map_err(|error| error.to_string())?;
        project.attend();
        let changes = project.changes();
        let place = Place {
            folder,
            ..Place::default()
        };
        let shared = Arc::new(Shared {
            view: Mutex::new(Arc::new(look(&project, None))),
            looking: Mutex::default(),
            pending: AtomicUsize::new(0),
            shown: Mutex::default(),
            place: Mutex::new(Arc::new(place)),
            answers: Mutex::default(),
            wanted: Mutex::new(Some(Wanted::default())),
            reached: Mutex::default(),
            asked: Condvar::new(),
            closing: AtomicBool::new(false),
            repaint: Box::new(repaint),
        });
        let (wake, woken) = channel();
        let (requests, asked) = channel();
        let mut threads = Vec::new();
        let mut spawn = |name: &str, work: Box<dyn FnOnce() + Send>| {
            let thread = std::thread::Builder::new().name(name.into());
            let thread = thread.spawn(work).map_err(|error| error.to_string())?;
            threads.push(thread);
            Ok::<_, String>(())
        };
        {
            // Ends with the project, so nothing waits for it.
            let wake = wake.clone();
            let forward = move || {
                for () in changes {
                    if wake.send(Wake::Changed).is_err() {
                        break;
                    }
                }
            };
            let thread = std::thread::Builder::new().name("changes".into());
            thread.spawn(forward).map_err(|error| error.to_string())?;
        }
        {
            let (project, shared) = (project.clone(), Arc::clone(&shared));
            spawn("watch", Box::new(move || watch(&project, &shared, &woken)))?;
        }
        {
            let (project, shared) = (project.clone(), Arc::clone(&shared));
            spawn("calculate", Box::new(move || calculate(&project, &shared)))?;
        }
        {
            let worker = Worker {
                project: project.clone(),
                shared: Arc::clone(&shared),
                reader,
                painter: painter.map(Lent::new),
                own: HashSet::new(),
                http: None,
                requests: requests.clone(),
            };
            spawn("work", Box::new(move || worker.run(&asked)))?;
        }
        Ok(Self {
            project: Some(project),
            shared,
            requests: Some(requests),
            wake,
            threads,
        })
    }

    /// To read what `view` does not have.
    pub fn project(&self) -> Option<Project> {
        self.project.clone()
    }

    pub fn view(&self) -> Arc<View> {
        Arc::clone(&locked(&self.shared.view))
    }

    /// `None` until the first calculation ends.
    pub fn shown(&self) -> Option<Arc<Shown>> {
        locked(&self.shared.shown).clone()
    }

    pub fn place(&self) -> Arc<Place> {
        Arc::clone(&locked(&self.shared.place))
    }

    pub fn answers(&self) -> Vec<Answer> {
        std::mem::take(&mut locked(&self.shared.answers))
    }

    pub fn wanted(&self) -> Wanted {
        locked(&self.shared.wanted).unwrap_or_default()
    }

    pub fn show(&self, source: Source) {
        self.shared.want(|wanted| {
            wanted.source = source;
            wanted.against = None;
        });
    }

    /// Lays the curves of snapshot `against` over those that are shown.
    pub fn overlay(&self, against: Option<SnapshotId>) {
        self.shared.want(|wanted| wanted.against = against);
    }

    /// `base` is the snapshot that the person saw when they decided this.
    pub fn send(&self, action: Action, base: SnapshotId, subject: Subject) {
        let request = Request {
            action,
            base,
            subject,
        };
        if let Some(requests) = &self.requests {
            self.shared.pending.fetch_add(1, Ordering::SeqCst);
            // The worker only ends with this session.
            let _ = requests.send(Asked::Do(request));
        }
    }

    fn tell(&self, act: impl FnOnce(&Project) + Send + 'static) {
        // The watcher only ends with this session.
        let _ = self.wake.send(Wake::Do(Box::new(act)));
    }

    pub fn look(&self, seen: Seen) {
        self.tell(move |project| {
            let _ = project.execute(Command::Focus(seen));
        });
    }

    pub fn read_only(&self, on: bool) {
        self.tell(move |project| project.set_read_only(on));
    }

    pub fn point_at_nothing(&self) {
        self.tell(Project::point_at_nothing);
    }

    pub fn cancel(&self) {
        if let Some(job) = &self.view().handle {
            job.cancel();
        }
    }

    /// Whether something that was sent has not been done yet.
    pub fn pending(&self) -> bool {
        self.shared.pending.load(Ordering::SeqCst) > 0
    }

    /// Whether there is something that no file holds.
    pub fn unsaved(&self) -> bool {
        self.view().unsaved
    }

    /// Where the project was opened or saved last.
    pub fn file(&self) -> Option<PathBuf> {
        let place = self.place();
        let (path, id) = place.file.as_ref()?;
        self.view().at(*id).map(|_| path.clone())
    }

    /// Writes what no file holds into `folder`, for a window that ends without being closed.
    pub fn rescue(&self, folder: &Path) -> Option<Result<PathBuf, String>> {
        let project = self.project.as_ref().filter(|project| project.unsaved())?;
        let place = self.place();
        let path = place.recovered.clone().unwrap_or_else(|| {
            let file = self.file();
            let stem = file.as_ref().and_then(|path| path.file_stem());
            let name = stem.map_or("unnamed".into(), |stem| stem.to_string_lossy());
            let now = std::time::UNIX_EPOCH.elapsed().unwrap_or_default();
            folder.join(format!("{name}-{}.json", now.as_nanos()))
        });
        let write = || {
            std::fs::create_dir_all(folder).map_err(|error| error.to_string())?;
            let command = Command::Save { path: path.clone() };
            project.execute(command).map_err(words)
        };
        Some(write().map(|_| path.clone()))
    }

    /// For a project that the person gives up.
    pub fn forget_recovered(&self) {
        forget(&mut locked(&self.shared.place));
    }

    /// Cancels what runs and waits until every thread is done.
    pub fn close(&mut self) {
        let Some(project) = self.project.take() else {
            return;
        };
        self.shared.closing.store(true, Ordering::Relaxed);
        if let Some(requests) = self.requests.take() {
            let _ = requests.send(Asked::Stop);
        }
        let cancelled = project.job().inspect(|job| job.cancel());
        // The server ends with the worker; after that nobody can start another job.
        if let Some(worker) = self.threads.pop() {
            let _ = worker.join();
        }
        for job in cancelled.into_iter().chain(project.job()) {
            job.cancel();
            let _ = job.wait();
        }
        *locked(&self.shared.wanted) = None;
        self.shared.asked.notify_all();
        let _ = self.wake.send(Wake::Stop);
        for thread in self.threads.drain(..) {
            let _ = thread.join();
        }
    }
}

impl Drop for Session {
    fn drop(&mut self) {
        self.close();
    }
}

fn parameters(charges: &str, pairs: &str, table: Option<&Path>) -> Result<Valences, String> {
    let mut pairs = valence::pairs(pairs)?;
    if let Some(table) = table {
        pairs.extend(valence::read(table)?.pairs);
    }
    Ok(Valences {
        charges: valence::charges(charges)?,
        pairs,
        ..Valences::default()
    })
}

fn forget(place: &mut Arc<Place>) {
    if let Some(path) = Arc::make_mut(place).recovered.take() {
        // One that stays is only offered again.
        let _ = std::fs::remove_file(path);
    }
}

fn look(project: &Project, before: Option<&View>) -> View {
    let history = match project.execute(Command::History) {
        Ok(Reply::History(history)) => history,
        _ => unreachable!("the history is always there"),
    };
    let snapshot = Arc::clone(history.last().expect("a project has a snapshot"));
    let same = before.filter(|before| {
        before.history.len() == history.len() && Arc::ptr_eq(&before.snapshot, &snapshot)
    });
    let (lines, mut rows) = match same {
        Some(before) => (before.lines.clone(), before.rows.clone()),
        None => (table::lines(&history), table::rows(&history)),
    };
    let beside = project.beside();
    let theirs = match same.filter(|before| before.beside.touched == beside.touched) {
        Some(before) => before.theirs.clone(),
        None => theirs(&history, beside.touched).map(Arc::new),
    };
    for row in &mut rows {
        row.by_ai = (theirs.as_ref()).is_some_and(|theirs| theirs.names.contains(&row.name));
    }
    let started = beside.calls.iter().filter_map(|call| call.job);
    let ended = started.filter_map(|id| {
        let known = before.and_then(|before| before.ended.get(&id)).cloned();
        let why = known.or_else(|| match project.job_by_id(id).ok()?.status().end? {
            End::Failed(reason) => Some(Some(reason)),
            _ => Some(None),
        })?;
        Some((id, why))
    });
    let ended = ended.collect();
    let unsaved = project.unsaved();
    let handle = project.job();
    let last = |kind| project.last(kind).map(|job| job.status());
    View {
        snapshot,
        lines,
        rows,
        history,
        job: handle.as_ref().map(|job| job.status()),
        refinement: last(Kind::Refinement),
        sequence: last(Kind::Sequence),
        search: last(Kind::Search),
        index: last(Kind::Index),
        waves: last(Kind::Waves),
        compare: last(Kind::Compare),
        survey: last(Kind::Survey),
        unsaved,
        beside,
        ended,
        theirs,
        handle,
    }
}

fn theirs(history: &[Arc<Snapshot>], touched: u64) -> Option<Theirs> {
    let before = history.iter().find(|s| s.revision == touched)?;
    let current = history.last()?;
    let names = current.parameters_since(before);
    let model = beside::model_set_since(history, touched);
    (model || !names.is_empty()).then(|| Theirs {
        before: Arc::clone(before),
        names,
        model,
    })
}

fn watch(project: &Project, shared: &Shared, woken: &Receiver<Wake>) {
    let mut running = shared.refresh(project);
    loop {
        let next = match running {
            true => woken.recv_timeout(POLL),
            false => woken.recv().map_err(|_| RecvTimeoutError::Disconnected),
        };
        match next {
            Ok(Wake::Changed) => {
                // One look is enough for all that has come meanwhile.
                while let Ok(more) = woken.try_recv() {
                    match more {
                        Wake::Changed => {}
                        Wake::Do(act) => act(project),
                        Wake::Stop => return,
                    }
                }
            }
            Ok(Wake::Do(act)) => {
                act(project);
                // What it changes for the window comes as a change.
                if !running {
                    continue;
                }
            }
            Err(RecvTimeoutError::Timeout) => {}
            Ok(Wake::Stop) | Err(RecvTimeoutError::Disconnected) => return,
        }
        running = shared.refresh(project);
    }
}

fn calculate(project: &Project, shared: &Shared) {
    let mut done: Option<Wanted> = None;
    // Without the values of a running fit.
    let mut rest: Option<Arc<Shown>> = None;
    let mut pace = Pace::new();
    loop {
        let wanted = {
            let mut now = locked(&shared.wanted);
            loop {
                let Some(wanted) = *now else {
                    return;
                };
                let early = match wanted.step {
                    Some(At { job, .. }) if done.map(Wanted::at_rest) == Some(wanted.at_rest()) => {
                        pace.early(job)
                    }
                    _ => Duration::ZERO,
                };
                if done == Some(wanted) {
                    now = (shared.asked.wait(now)).unwrap_or_else(PoisonError::into_inner);
                } else if !early.is_zero() {
                    let waited = shared.asked.wait_timeout(now, early);
                    now = waited.unwrap_or_else(PoisonError::into_inner).0;
                } else {
                    break wanted;
                }
            }
        };
        let began = Instant::now();
        let still = wanted.at_rest();
        let base = match rest.take().filter(|rest| rest.wanted == still) {
            Some(rest) => rest,
            None => {
                let shown = guarded(|| Ok(draw(project, still)));
                Arc::new(shown.unwrap_or_else(|reason: String| Shown {
                    wanted: still,
                    curves: Err(reason),
                    overlay: None,
                    marks: Vec::new(),
                    judged: None,
                    lacks_length: false,
                    moved: false,
                    snapshot: project.snapshot(),
                    values: project.snapshot(),
                }))
            }
        };
        let reached = locked(&shared.reached).clone();
        let shown = match reached.filter(|_| wanted.step.is_some()) {
            Some((at, reached)) => {
                let drawn = guarded(|| Ok(at_step(&base, wanted, at, &reached)));
                // A step that cannot be drawn leaves what was there.
                drawn.map_or_else(|_: String| Arc::clone(&base), Arc::new)
            }
            None => Arc::clone(&base),
        };
        rest = Some(base);
        *locked(&shared.shown) = Some(shown);
        done = Some(wanted);
        pace.drawn(began.elapsed());
        (shared.repaint)();
    }
}

/// `base` with the values that a running fit has reached.
fn at_step(base: &Shown, wanted: Wanted, at: At, reached: &Reached) -> Shown {
    // A file of a sequence has data of its own.
    let snapshot = match reached.file {
        Some(_) => &reached.values,
        None => &base.snapshot,
    };
    Shown {
        wanted: Wanted {
            step: Some(at),
            ..wanted
        },
        snapshot: Arc::clone(snapshot),
        curves: view::curves_at(reached),
        marks: marks(&reached.values, &reached.values.params),
        values: Arc::clone(&reached.values),
        ..base.clone()
    }
}

fn draw(project: &Project, wanted: Wanted) -> Shown {
    let found = match view::found(project, None, None, None) {
        Err(_) if wanted.ended.is_none() && !refined(project) => None,
        found => Some(found),
    };
    let of = |id: SnapshotId| view::shown(&project.seen_in(id.opening), Some(id.revision));
    let overlay = wanted.against.map(|id| {
        let snapshot = of(id)?;
        let curves = view::curves(project, &snapshot)?;
        Ok(Overlay { snapshot, curves })
    });
    let fitted = |found: view::Found, overlay| Shown {
        wanted,
        marks: marks(&found.snapshot, &found.params),
        values: {
            let mut values = Snapshot::clone(&found.snapshot);
            values.params = found.params;
            Arc::new(values)
        },
        snapshot: found.snapshot,
        curves: Ok(found.curves),
        overlay,
        judged: Some(Ok(Arc::new(found.judged))),
        lacks_length: false,
        moved: false,
    };
    if wanted.source == Source::Fit
        && let Some(Ok(found)) = found
    {
        return fitted(found, overlay);
    }
    if let Source::File { job, file } = wanted.source {
        return match view::found(project, Some(job), Some(file), None) {
            Ok(found) => fitted(found, overlay),
            Err(reason) => Shown {
                wanted,
                curves: Err(reason),
                overlay,
                marks: Vec::new(),
                judged: None,
                lacks_length: false,
                moved: false,
                snapshot: project.snapshot(),
                values: project.snapshot(),
            },
        };
    }
    let past = match wanted.source {
        Source::Revision(id) => Some(id),
        Source::Current | Source::Fit | Source::File { .. } => None,
    };
    let snapshot = past.and_then(|id| of(id).ok());
    let snapshot = snapshot.unwrap_or_else(|| project.snapshot());
    let curves = view::curves(project, &snapshot);
    let moved = match (&found, &curves) {
        (Some(Ok(found)), Ok(now)) => {
            found.judged.revision.is_some() && past.is_none() && differ(&found.curves, now)
        }
        _ => false,
    };
    Shown {
        wanted,
        moved,
        curves,
        overlay,
        lacks_length: lacks_length(&snapshot.experiment),
        marks: marks(&snapshot, &snapshot.params),
        judged: found.map(|found| found.map(|found| Arc::new(found.judged))),
        values: Arc::clone(&snapshot),
        snapshot,
    }
}

/// Whether a model or its data gives other curves, beyond what rounding does.
fn differ(before: &[view::Curves], now: &[view::Curves]) -> bool {
    let far = |a: &[f64], b: &[f64]| {
        let largest = a.iter().fold(0.0_f64, |most, value| most.max(value.abs()));
        a.len() != b.len() || (a.iter().zip(b)).any(|(a, b)| (a - b).abs() > 1.0e-9 * largest)
    };
    let weights = |own: &view::Curves| own.weighted_by.clone().or_else(|| own.sigma.clone());
    before.len() != now.len()
        || before.iter().zip(now).any(|(a, b)| {
            far(&a.two_theta, &b.two_theta)
                || far(&a.observed, &b.observed)
                || far(&a.calculated, &b.calculated)
                || far(
                    &weights(a).unwrap_or_default(),
                    &weights(b).unwrap_or_default(),
                )
        })
}

fn marks(snapshot: &Snapshot, params: &Params) -> Vec<(String, Result<Rows, String>)> {
    let of = |member: &Member| {
        let angles = &member.setup.data.two_theta;
        let end = |angle: Option<&f64>| angle.copied().unwrap_or_default();
        let range = [end(angles.first()), end(angles.last())];
        let mut rows = view::mark_rows(snapshot, params, &member.name, range)?;
        for row in &mut rows {
            row.marks
                .sort_by(|a, b| a.two_theta.total_cmp(&b.two_theta));
        }
        Ok(rows)
    };
    let members = snapshot.experiment.patterns.iter();
    let members = members.filter(|_| snapshot.has_data());
    members.map(|m| (m.name.clone(), of(m))).collect()
}

fn refined(project: &Project) -> bool {
    let refined = |s: &Arc<Snapshot>| matches!(s.origin, braggfit_project::Origin::Refined { .. });
    view::history(project).is_ok_and(|history| history.iter().any(refined))
}

/// The server's threads may outlive the session, and a graphics driver that is shut down on one of
/// them while the program ends crashes it. So they only borrow the painter, and its drop waits for
/// a drawing they are at.
struct Lent(Arc<Mutex<Option<Painter>>>);

impl Lent {
    fn new(painter: Painter) -> Self {
        Self(Arc::new(Mutex::new(Some(painter))))
    }

    fn lend(&self) -> Painter {
        let lent = Arc::clone(&self.0);
        Arc::new(move |structure, sight| match &*locked(&lent) {
            Some(paint) => paint(structure, sight),
            None => Err("the window is closed".into()),
        })
    }
}

impl Drop for Lent {
    fn drop(&mut self) {
        *locked(&self.0) = None;
    }
}

struct Worker {
    project: Project,
    shared: Arc<Shared>,
    reader: Reader,
    /// Draws structures for a client.
    painter: Option<Lent>,
    /// The snapshots that this window made.
    own: HashSet<SnapshotId>,
    http: Option<Http>,
    /// To itself, for the stages that are left.
    requests: Sender<Asked>,
}

/// The project as a person knew it who decided something.
struct Basis {
    /// Refuses `at` once another project is open.
    project: Project,
    at: SnapshotId,
}

impl Basis {
    fn new(project: &Project, at: SnapshotId) -> Self {
        Self {
            project: project.seen_in(at.opening),
            at,
        }
    }

    fn caller(&self) -> Caller {
        Caller {
            base: Some(self.at.revision),
            ..Caller::default()
        }
    }
}

/// Said to a person who has the window in front of them.
fn words(error: ProjectError) -> String {
    match error {
        ProjectError::Stale { current, .. } => format!(
            "not applied: someone else changed the project meanwhile (snapshot {current}). \
             Look at the values it has now and enter this again"
        ),
        ProjectError::Replaced(_) => "not applied: another project was opened meanwhile. \
             Look at it and enter this again"
            .into(),
        ProjectError::Busy(_) => {
            "not applied: a refinement or a search is running. Cancel it or wait for its end".into()
        }
        other => other.to_string(),
    }
}

impl Worker {
    fn run(mut self, asked: &Receiver<Asked>) {
        for asked in asked {
            if self.shared.closing.load(Ordering::Relaxed) {
                break;
            }
            let request = match asked {
                Asked::Do(request) => request,
                Asked::Next(stages, before) => {
                    let result = guarded(|| self.next_stage(stages, &before));
                    self.shared.refresh(&self.project);
                    if result.is_err() {
                        self.shared.tell(Answer {
                            subject: Subject::Window,
                            result,
                        });
                    }
                    continue;
                }
                Asked::Stop => break,
            };
            let result = guarded(|| self.act(request.action, request.base));
            // Whoever has the answer sees what it did.
            self.shared.refresh(&self.project);
            self.shared.answer(Answer {
                subject: request.subject,
                result,
            });
        }
    }

    /// The own changes since `shown` do not make it out of date.
    fn basis(&self, shown: SnapshotId) -> Basis {
        self.basis_until(shown, u64::MAX)
    }

    fn basis_until(&self, shown: SnapshotId, last: u64) -> Basis {
        let mut at = shown;
        let next = |at: SnapshotId| SnapshotId {
            revision: at.revision + 1,
            ..at
        };
        while at.revision < last && self.own.contains(&next(at)) {
            at = next(at);
        }
        Basis::new(&self.project, at)
    }

    /// Whether what was read until now is of the project `seen` is of: none is opened twice.
    fn still(&self, seen: SnapshotId) -> Result<(), String> {
        if self.project.snapshot().opening == seen.opening {
            return Ok(());
        }
        Err(words(ProjectError::Replaced(seen.revision)))
    }

    /// Whatever its present snapshot is, but in no other project.
    fn execute_in(&self, seen: SnapshotId, command: &Command) -> Result<Reply, String> {
        loop {
            self.still(seen)?;
            let revision = self.project.snapshot().revision;
            let basis = Basis::new(&self.project, SnapshotId { revision, ..seen });
            match (basis.project).execute_as(basis.caller(), command.clone()) {
                Err(ProjectError::Stale { .. }) => {}
                done => return done.map_err(words),
            }
        }
    }

    fn change(&mut self, commands: Vec<Command>, basis: &Basis) -> Result<Done, String> {
        let count = commands.len() as u64;
        let anew = commands.iter().any(view::makes_parameters_anew);
        let loaded = commands.iter().filter_map(|command| match command {
            Command::LoadData {
                pattern,
                path,
                frame,
                layout,
                ..
            } => Some((pattern.clone(), path.clone(), (*frame, *layout))),
            _ => None,
        });
        let loaded: Vec<_> = loaded.collect();
        let changed = basis.project.change(basis.caller(), commands);
        let changed = changed.map_err(words)?;
        let last = changed.revision;
        let made = (last + 1 - count..=last).map(|revision| SnapshotId {
            revision,
            ..basis.at
        });
        self.own.extend(made);
        let mut done = Done::default();
        if anew {
            let before = view::shown(&basis.project, Some(last - count))?;
            done.notes = changed.lost_ties(&before);
        }
        done.notes.extend_from_slice(changed.notes());
        for (pattern, path, (frame, layout)) in loaded {
            let mut patterns = changed.experiment.patterns.iter();
            if let Some(own) = patterns.find(|own| own.name == pattern) {
                done.notes
                    .extend(azint::notes(&path, frame, layout, &own.setup));
            }
        }
        Ok(done)
    }

    fn step(&mut self, command: Command, base: SnapshotId) -> Result<(), String> {
        let basis = self.basis(base);
        let made = basis.project.execute_as(basis.caller(), command);
        if let Reply::Snapshot(snapshot) = made.map_err(words)? {
            self.own.insert(SnapshotId::of(&snapshot));
        }
        Ok(())
    }

    fn undo_ai(&mut self, base: SnapshotId) -> Result<(), String> {
        let job = self.project.job();
        let theirs = job.filter(|job| job.author() == Author::Ai && job.status().end.is_none());
        if let Some(job) = theirs {
            job.cancel();
            let _ = job.wait();
        }
        let revision = self.project.beside().touched;
        if revision == self.project.snapshot().revision {
            return Err("there is nothing of an AI to undo".into());
        }
        // Whatever the AI did meanwhile goes as well.
        let made = self.execute_in(base, &Command::Restore { revision })?;
        if let Reply::Snapshot(snapshot) = made {
            self.own.insert(SnapshotId::of(&snapshot));
        }
        Ok(())
    }

    fn start(&self, command: Command, base: SnapshotId) -> Result<Done, String> {
        let basis = self.basis(base);
        let started = basis.project.execute_as(basis.caller(), command);
        started.map(|_| Done::default()).map_err(words)
    }

    fn stage(&mut self, mut stages: Stages, mut basis: Basis) -> Result<Done, String> {
        let Some(commands) = stages.left.next() else {
            return Ok(Done::default());
        };
        let method = stages.method;
        let count = commands.len() as u64;
        let done = self.change(commands, &basis)?;
        basis.at.revision += count;
        let started = (basis.project).execute_as(basis.caller(), Command::Refine { method });
        let Reply::Started(job) = started.map_err(words)? else {
            unreachable!("a refinement starts a job");
        };
        // `close` only cancels the job that it finds.
        if self.shared.closing.load(Ordering::Relaxed) {
            job.cancel();
        }
        if stages.left.len() > 0 {
            let requests = self.requests.clone();
            let next = move || {
                let status = job.wait();
                let _ = requests.send(Asked::Next(stages, status));
            };
            let thread = std::thread::Builder::new().name("stages".into());
            thread.spawn(next).map_err(|error| error.to_string())?;
        }
        Ok(done)
    }

    fn next_stage(&mut self, stages: Stages, before: &JobStatus) -> Result<Done, String> {
        let number = stages.count - stages.left.len();
        let Some(End::Refined {
            committed: Some(snapshot),
            ..
        }) = &before.end
        else {
            return Err(format!(
                "stage {number} of {} gave no new values: the stages after it were not run",
                stages.count
            ));
        };
        self.stage(stages, Basis::new(&self.project, SnapshotId::of(snapshot)))
    }

    fn act(&mut self, action: Action, base: SnapshotId) -> Result<Done, String> {
        let of_project = action.reads_the_project();
        if of_project {
            self.still(base)?;
        }
        match action {
            Action::Change(commands) => return self.change(commands, &self.basis(base)),
            Action::Replace { commands, of } => {
                self.still(of)?;
                return self.change(commands, &self.basis_until(base, of.revision));
            }
            Action::Bodies { asked, of } => {
                self.still(of)?;
                let basis = self.basis_until(base, of.revision);
                let snapshot = view::shown(&basis.project, Some(of.revision))?;
                let bodies = view::bodies(&snapshot, asked)?;
                self.change(vec![Command::SetBodies(bodies)], &basis)?;
            }
            Action::Geometry { reach } => {
                let (snapshot, found) = view::geometry(&self.project, None, reach)?;
                let revision = snapshot.revision;
                let geometry = Some(Arc::new(Geometry { revision, found }));
                self.keep(base, |place| place.geometry = geometry)?;
            }
            Action::Restrain(soft) => {
                let snapshot = self.project.snapshot();
                let made = restraints::made(&self.project, Some(snapshot.revision), soft)?;
                let own = &snapshot.experiment.restraints;
                let all = restraints::joined(own, made);
                if all.len() == own.len() {
                    return Err("there is no distance or angle to restrain anew".into());
                }
                let commands = vec![Command::SetRestraints(all)];
                self.change(commands, &self.basis_until(base, snapshot.revision))?;
            }
            Action::Polyhedra { phase, asked, step } => {
                let found =
                    polyhedra::polyhedra(&self.project, None, phase.as_deref(), asked, step)?;
                self.keep(base, |place| place.polyhedra = Some(Arc::new(found)))?;
            }
            Action::Valences {
                phase,
                charges,
                pairs,
                table,
            } => {
                let asked = parameters(&charges, &pairs, table.as_deref())?;
                let found = valence::valences(&self.project, None, phase.as_deref(), asked)?;
                self.keep(base, |place| place.valences = Some(Arc::new(found)))?;
            }
            Action::Charges {
                phase,
                charges,
                pairs,
                table,
            } => {
                let asked = parameters(&charges, &pairs, table.as_deref())?;
                let found = valence::find_charges(&self.project, None, phase.as_deref(), asked)?;
                self.keep(base, |place| place.charges = Some(Arc::new(found)))?;
            }
            Action::Absences(asked) => {
                let of = self.project.snapshot().revision;
                let found = from_reflections(&asked, || Ok(self.project.clone()))?;
                self.keep(base, |place| place.absences = Some((of, Arc::new(found))))?;
            }
            Action::ValenceMap(asked) => {
                let found = landscape::landscape(&self.project, &asked)?;
                self.keep(base, |place| place.landscape = Some(Arc::new(found)))?;
            }
            Action::Density {
                pattern,
                phase,
                synthesis,
            } => {
                let (pattern, phase) = (Some(pattern.as_str()), Some(phase.as_str()));
                let drawn = density(&self.project, None, pattern, phase, synthesis)?;
                self.keep(base, |place| {
                    place.density = Some(Arc::new(drawn));
                    place.section = None;
                })?;
            }
            Action::GivenDensity {
                phase,
                given,
                synthesis,
            } => {
                let phase = Some(phase.as_str());
                let drawn = given_density(&self.project, None, None, phase, &given, synthesis)?;
                self.keep(base, |place| {
                    place.density = Some(Arc::new(drawn));
                    place.section = None;
                })?;
            }
            Action::Section(asked) => {
                let drawn = locked(&self.shared.place).density.clone();
                let cut = drawn.ok_or(NO_MAP)?.section(asked)?;
                self.keep(base, |place| place.section = Some(Arc::new(cut)))?;
            }
            Action::Undo => self.step(Command::Undo, base)?,
            Action::Redo => self.step(Command::Redo, base)?,
            Action::UndoAi => self.undo_ai(base)?,
            Action::Refine(method) => return self.start(Command::Refine { method }, base),
            Action::Stage(commands, method) => {
                self.change(commands, &self.basis(base))?;
                return self.start(Command::Refine { method }, base);
            }
            Action::Stages(stages, method) => {
                let stages = Stages {
                    count: stages.len(),
                    left: stages.into_iter(),
                    method,
                };
                return self.stage(stages, self.basis(base));
            }
            Action::Sequence(sequence) => return self.start(Command::Sequence(sequence), base),
            Action::Search(search) => return self.start(Command::Search(search), base),
            Action::Index(index) => return self.start(Command::Index(index), base),
            Action::Waves(waves) => return self.start(Command::Waves(waves), base),
            Action::Compare(compare) => return self.start(Command::Compare(compare), base),
            Action::Survey(survey) => return self.start(Command::Survey(survey), base),
            Action::Open(path) => return self.open(&path, base),
            Action::Recover(path) => {
                let opened = (self.reader)(From::File(&path))?;
                opened.project.without_file();
                let beside = self.folder().join("recovered");
                let done = self.take_over(opened, base, &beside, false)?;
                self.place(|place| place.recovered = Some(path));
                return Ok(Done {
                    words: Some("opened what was kept, which is not saved yet".into()),
                    ..done
                });
            }
            Action::New(new) => return self.create(&new, base),
            Action::Save(path) => {
                let saved = self.execute_in(base, &Command::Save { path: path.clone() })?;
                if let Reply::Saved(snapshot) = saved {
                    self.place(|place| {
                        place.file = Some((path.clone(), SnapshotId::of(&snapshot)));
                    });
                    forget(&mut locked(&self.shared.place));
                }
                return Ok(said(format!("saved {}", path.display())));
            }
            Action::Pcr(pcr) => return self.pcr(pcr, base),
            Action::Instrument {
                given,
                path,
                pattern,
            } => {
                let commands = given.commands(&self.project.snapshot(), &pattern)?;
                self.change(commands, &self.basis(base))?;
                return Ok(Done {
                    notes: given.notes,
                    ..said(format!("took the instrument of {}", path.display()))
                });
            }
            Action::Table { job: id, path } => {
                let text = format!("wrote {}", path.display());
                let written = self.project.execute(Command::WriteTable { id, path });
                return written.map(|_| said(text)).map_err(words);
            }
            Action::Export(export, path) => {
                let mut words = format!("wrote {}", path.display());
                let file = self.exported(&export, base, &path, &mut words)?;
                if of_project {
                    self.still(base)?;
                }
                std::fs::write(&path, file).map_err(|e| format!("{}: {e}", path.display()))?;
                return Ok(said(words));
            }
            Action::ControlFile(of, path) => {
                let made = ControlFile::new(&of, &path).map_err(|e| e.to_string())?;
                made.write(true)?;
                return Ok(said(format!("wrote {}", made.names())));
            }
            Action::Combine(asked, path) => {
                let made = asked.run()?;
                made.write(&path)?;
                let mut words = format!("wrote {}: {}", path.display(), made.title);
                for note in &made.notes {
                    words += &format!("; {note}");
                }
                return Ok(said(words));
            }
            Action::Serve(port) => {
                self.serve(port, braggfit_mcp::new_token().map_err(|e| e.to_string())?)?
            }
            Action::StopServing => {
                self.http = None;
                self.place(|place| place.server = None);
            }
        }
        Ok(Done::default())
    }

    fn place(&self, change: impl FnOnce(&mut Place)) {
        let mut place = locked(&self.shared.place);
        change(Arc::make_mut(&mut place));
        drop(place);
        (self.shared.repaint)();
    }

    /// For what was calculated in the project that `seen` is of.
    fn keep(&self, seen: SnapshotId, change: impl FnOnce(&mut Place)) -> Result<(), String> {
        let mut place = locked(&self.shared.place);
        // A project that comes later clears the place, which waits for this lock.
        self.still(seen)?;
        change(Arc::make_mut(&mut place));
        drop(place);
        (self.shared.repaint)();
        Ok(())
    }

    fn folder(&self) -> PathBuf {
        locked(&self.shared.place).folder.clone()
    }

    fn open(&mut self, path: &Path, base: SnapshotId) -> Result<Done, String> {
        let opened = (self.reader)(From::File(path))?;
        let done = self.take_over(opened, base, path, true)?;
        Ok(Done {
            words: Some(format!("opened {}", path.display())),
            ..done
        })
    }

    fn create(&mut self, new: &New, base: SnapshotId) -> Result<Done, String> {
        let Created { opened, notes } = braggfit_mcp::create(new, &self.reader)?;
        let mut files = new
            .patterns
            .iter()
            .chain(&new.pairs)
            .chain(new.structures.iter().map(|one| &one.path));
        let beside = files
            .next()
            .ok_or("neither data nor a structure was given")?;
        let done = self.take_over(opened, base, beside, false)?;
        Ok(Done {
            words: Some("made a new refinement, which is not saved yet".into()),
            notes: done.notes.into_iter().chain(notes).collect(),
            ..done
        })
    }

    /// Puts `opened` in the place of what is open; the files beside `path` are the next offered.
    fn take_over(
        &mut self,
        opened: Opened,
        base: SnapshotId,
        path: &Path,
        is_project: bool,
    ) -> Result<Done, String> {
        let search = opened.search.unwrap_or_default();
        let (form, mut notes) = Form::of(search, &opened.project.snapshot());
        notes.extend(opened.notes);
        let basis = self.basis(base);
        let taken = (basis.project).take_over(basis.caller(), &opened.project, true);
        let id = SnapshotId::of(&*taken.map_err(words)?);
        self.own.clear();
        let folder = match path.parent() {
            Some(folder) if !folder.as_os_str().is_empty() => folder.to_owned(),
            _ => PathBuf::from("."),
        };
        let moved = folder != self.folder();
        forget(&mut locked(&self.shared.place));
        self.place(|place| {
            place.file = is_project.then(|| (path.to_owned(), id));
            place.folder = folder;
            place.stages = opened.stages;
            place.opened = Some(id);
        });
        // The folders of a server are those it was started with.
        if moved && let Some(http) = self.http.take() {
            let (port, token) = (http.port(), http.token().to_owned());
            drop(http);
            self.place(|place| place.server = None);
            self.serve(port, token)?;
        }
        Ok(Done {
            opened: Some(Box::new(form)),
            notes,
            words: None,
        })
    }

    fn pcr(&mut self, asked: Pcr, base: SnapshotId) -> Result<Done, String> {
        let folders = Folders::new(&self.folder(), None)?;
        let basis = self.basis(base);
        let converted = braggfit_mcp::read_pcr(
            &asked.path,
            Beside {
                data: asked.data.as_slice(),
                seek: asked.seek,
                magnetic_form_factors: asked.magnetic_form_factors.as_deref(),
                table_with: "“Choose table…”",
                place: control::Place::Behind,
                geometry: asked.geometry,
                temperature: asked.temperature,
            },
            &asked.options,
            &folders,
            &self.reader,
            |opened| {
                let from = asked.path.clone();
                let placed = (basis.project).import(basis.caller(), from, &opened.project);
                placed.map_err(words)
            },
        )?;
        let placed = SnapshotId::of(&converted.placed);
        self.own.insert(placed);
        self.place(|place| {
            place.stages = converted.opened.stages;
            place.opened = Some(placed);
        });
        Ok(Done {
            notes: converted.notes,
            ..said(format!("imported {}", asked.path.display()))
        })
    }

    /// With what there is to say of the file put after `words`.
    fn exported(
        &self,
        export: &Export,
        base: SnapshotId,
        path: &Path,
        words: &mut String,
    ) -> Result<Vec<u8>, String> {
        let snapshot = self.project.snapshot();
        let text = match export {
            Export::Plot(plot) => {
                let project = self.project.seen_in(base.opening);
                let picture = picture(&project, plot, Format::of(path)?)?;
                return Ok(picture.file);
            }
            Export::CrystalList(text) | Export::PowderList(text) => {
                return Ok(text.clone().into_bytes());
            }
            Export::Picture(file) => return converted(file, path),
            Export::Cif(text) => return Ok(text.clone().into_bytes()),
            Export::Rod(found) => return Ok(found.file(path).into_bytes()),
            Export::Layers(found) => return found.file(path),
            Export::Plane(found, view) => return planes::file(found, view, path),
            Export::Resolution(found) => return Ok(found.file(path)?.into_bytes()),
            Export::WilliamsonHall(found) => return Ok(found.file(path)?.into_bytes()),
            Export::Changed(made) => return Ok(made.file(path)?.into_bytes()),
            Export::Density => {
                let drawn = locked(&self.shared.place).density.clone();
                return drawn.ok_or(NO_MAP)?.file(path);
            }
            Export::Survey => {
                let job = self.project.last(Kind::Survey).map(|job| job.status());
                let job = job.filter(|job| job.end.is_some());
                Ok(survey::table(
                    &job.ok_or("no survey of structures has ended yet")?,
                ))
            }
            Export::ValenceMap => {
                let found = locked(&self.shared.place).landscape.clone();
                return found
                    .ok_or("no bond valence map was calculated yet")?
                    .file(path);
            }
            Export::Section => {
                let cut = locked(&self.shared.place).section.clone();
                return cut.ok_or("no plane was drawn yet")?.file(path);
            }
            Export::Report => view::report_text(&self.project, None),
            Export::Archive { items, picture } => {
                let further = Further {
                    items: items.as_deref(),
                    picture: picture.as_deref(),
                };
                paper::file(&self.project, None, further, path)
            }
            Export::Correlations => Correlations::of(&snapshot).map(|found| found.text()),
            Export::Overlapping { pattern, phase } => snapshot.overlap_list(pattern, phase),
            Export::Merged { pattern, phase } => {
                reflections(&self.project, None, Some(pattern), Some(phase))
                    .and_then(|found| file_text(&self.project, None, &found, path, Pow::Manual))
            }
            Export::Reflections { pattern, phase } => {
                let project = &self.project;
                reflections(project, None, Some(pattern), phase.as_deref())
                    .and_then(|found| file_text(project, None, &found, path, Pow::Manual))
            }
            Export::FullProfPow { pattern, phase } => {
                reflections(&self.project, None, Some(pattern), Some(phase))
                    .and_then(|found| file_text(&self.project, None, &found, path, Pow::FullProf))
            }
            Export::Curves { pattern } => {
                view::curves_text(&self.project, &snapshot, Some(pattern), path)
            }
            Export::Cycles { pattern } => view::cycles_text(&self.project, None, Some(pattern)),
            Export::CyclesOfFile { job, file, pattern } => {
                view::cycles_of_file(&self.project, *job, *file, Some(pattern))
            }
            Export::Data { pattern } => view::data_text(&snapshot, Some(pattern)),
            Export::Simulated {
                pattern,
                simulation,
            } => {
                simulated(&self.project, None, Some(pattern), *simulation).map(|found| found.text())
            }
            Export::SimulatedCrystal {
                pattern,
                simulation,
            } => simulated_crystal(&self.project, None, Some(pattern), simulation.clone())
                .and_then(|found| found.text()),
            Export::AnomalousDifference { pattern, reference } => {
                contrast(&self.project, None, pattern, reference).map(|found| found.text())
            }
            Export::Peaks { pattern } => braggfit_mcp::peaks::file(&snapshot, Some(pattern), path),
            Export::Pairs {
                pattern,
                phase,
                reach,
            } => pairs::listed(&snapshot, pattern, phase.as_deref(), *reach)
                .map(|found| pairs::text(&found)),
            Export::Widths { pattern } => file_of_pattern(&snapshot, pattern),
            Export::Drawing { phase, look } => {
                drawing(&self.project, None, phase.as_deref(), look, path).map(|made| {
                    *words = format!("{words}: {}", made.about);
                    made.text
                })
            }
            Export::Stack { of, order } => {
                layers::structure(&snapshot, of, order, None, path).map(|made| {
                    *words = format!("{words}: {}", made.about);
                    made.text
                })
            }
            Export::Shape { phase, asked } => {
                polyhedra::shape(&self.project, None, phase.as_deref(), asked.clone()).map(|made| {
                    *words = format!("{words}: {}", made.about);
                    made.text
                })
            }
            Export::Structure { pattern, phase } => {
                return view::structure_file(&snapshot, Some(pattern), Some(phase), path);
            }
        };
        text.map(String::into_bytes)
    }

    fn serve(&mut self, port: u16, token: String) -> Result<(), String> {
        self.http = None;
        let folders = Folders::new(&self.folder(), None)?;
        let project = Some(self.project.clone());
        let mut server = Server::new(project, folders, Arc::clone(&self.reader));
        if let Some(painter) = &self.painter {
            server = server.with_painter(painter.lend());
        }
        let http = Http::start(server, port, token, &[]).map_err(|error| error.to_string())?;
        let serving = Serving {
            port: http.port(),
            token: http.token().to_owned(),
        };
        self.http = Some(http);
        self.place(|place| place.server = Some(serving));
        Ok(())
    }
}

fn said(words: String) -> Done {
    Done {
        words: Some(words),
        ..Done::default()
    }
}
