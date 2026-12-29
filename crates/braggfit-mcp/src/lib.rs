//! MCP server for a project of powder diffraction refinements: the tools of the design, over
//! stdio or over HTTP on this computer. Every change goes through [`braggfit_project::Project`].

use std::path::Path;
use std::sync::{Arc, Mutex, PoisonError};

use braggfit_engine::State;
use braggfit_project::{Opening, Project, Snapshot};
use rmcp::ServiceExt as _;
use serde_json::Value;

pub mod absences;
pub mod archive;
mod bodies;
pub mod cells;
mod change;
pub mod charge_flipping;
mod cif;
pub mod contrast;
pub mod conventional;
pub mod correlation;
mod create;
pub mod crystal;
mod curves;
pub mod density;
pub mod drawing;
mod folders;
pub mod groups;
mod http;
mod irreps;
pub mod landscape;
pub mod layers;
pub mod magnetic;
mod magnetic_cif;
mod models;
pub mod modulated;
pub mod paper;
mod pcr;
pub mod peaks;
pub mod planes;
pub mod plot;
pub mod polyhedra;
mod postscript;
mod programs;
pub mod reflections;
pub mod resolution;
pub mod restraints;
mod result;
pub mod search;
mod shelxs;
pub mod simulate;
pub mod site_waves;
pub mod stack;
pub mod structure;
pub mod survey;
mod tools;
pub mod trial;
pub mod valence;
pub mod view;
pub mod waves;
pub mod williamson_hall;
mod xlens;
pub mod zone;

pub use create::{Created, create};
pub use folders::Folders;
pub use http::{Http, new_token};
pub use pcr::{Converted, read_pcr};

/// A project read from a file.
#[derive(Debug)]
pub struct Opened {
    pub project: Project,
    /// The parameters that each stage of the input frees, with their bounds.
    pub stages: Vec<Vec<(String, State)>>,
    /// What the input asks of a search, with the full path of a list.
    pub search: Option<braggfit_project::Search>,
    /// What a person has to know about the files of data.
    pub notes: Vec<String>,
}

/// Where a [`Reader`] finds a project.
#[derive(Debug)]
pub enum Source<'a> {
    File(&'a Path),
    /// What an input file would say.
    Input(Value),
}

/// Reads the input of the program that runs the server.
pub type Reader = Arc<dyn Fn(Source<'_>) -> Result<Opened, String> + Send + Sync>;

/// Clones serve the same project.
#[derive(Clone)]
pub struct Server {
    project: Arc<Mutex<Option<Project>>>,
    folders: Arc<Folders>,
    reader: Reader,
    painter: Option<structure::Painter>,
    /// Whose revisions the client knows: it opened that project or was shown its state.
    known: Arc<Mutex<Option<Known>>>,
    /// What was open when the call began that this clone is for.
    called_on: Option<Opening>,
    /// The number of that call.
    call: Option<u64>,
}

#[derive(Clone, Copy)]
/// What a client was told of the open project.
struct Known {
    opening: Opening,
    revision: u64,
    /// The last one that the client started.
    job: Option<u64>,
}

impl Known {
    fn of(snapshot: &Snapshot) -> Self {
        Self {
            opening: snapshot.opening,
            revision: snapshot.revision,
            job: None,
        }
    }
}

impl std::fmt::Debug for Server {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Server")
            .field("project", &self.project)
            .field("folders", &self.folders)
            .finish_non_exhaustive()
    }
}

impl Server {
    /// Without a `project` the client has to open one first. Commands that others give to a
    /// clone of `project` meanwhile are seen here, and the other way round.
    #[must_use]
    pub fn new(project: Option<Project>, folders: Folders, reader: Reader) -> Self {
        let known = project
            .as_ref()
            .map(|project| Known::of(&project.snapshot()));
        Self {
            known: Arc::new(Mutex::new(known)),
            called_on: None,
            call: None,
            project: Arc::new(Mutex::new(project)),
            folders: Arc::new(folders),
            reader,
            painter: None,
        }
    }

    /// With who draws structures; without, a client gets them as numbers only.
    #[must_use]
    pub fn with_painter(self, painter: structure::Painter) -> Self {
        Self {
            painter: Some(painter),
            ..self
        }
    }

    /// For another client. It may have had revisions from a server before this one, of what was open
    /// then.
    fn for_client(&self) -> Self {
        Self {
            known: Arc::default(),
            ..self.clone()
        }
    }

    fn known(&self) -> std::sync::MutexGuard<'_, Option<Known>> {
        self.known.lock().unwrap_or_else(PoisonError::into_inner)
    }

    /// The client is told of `snapshot`, or made it.
    fn knows(&self, snapshot: &Snapshot) {
        let mut known = self.known();
        match &mut *known {
            Some(own) if own.opening == snapshot.opening => {
                own.revision = own.revision.max(snapshot.revision);
            }
            _ => *known = Some(Known::of(snapshot)),
        }
    }

    fn has_seen(&self, opening: Opening) -> bool {
        self.known().is_some_and(|known| known.opening == opening)
    }

    /// The current snapshot of `project`, if others made changes up to it of which the client was
    /// not told.
    fn unseen(&self, project: &Project) -> Option<Arc<Snapshot>> {
        let current = project.snapshot();
        let mut known = self.known();
        let own = (known.as_mut()).filter(|known| known.opening == current.opening)?;
        if own.revision < current.revision {
            let next = own.revision + 1;
            let job = project.refinement_of(next).map(|job| job.id());
            if job.is_some() && job == own.job {
                own.revision = next;
            }
        }
        (own.revision < current.revision).then_some(current)
    }

    /// Serves one client on the standard input and output until it closes them.
    pub fn stdio(self) -> std::io::Result<()> {
        let runtime = tokio::runtime::Builder::new_multi_thread()
            .worker_threads(2)
            .enable_all()
            .build()?;
        let ended = runtime.block_on(async {
            let running = self.serve(rmcp::transport::stdio()).await;
            let running = running.map_err(std::io::Error::other)?;
            running.waiting().await.map_err(std::io::Error::other)
        });
        // Reading the standard input cannot be interrupted.
        runtime.shutdown_background();
        ended.map(|_| ())
    }

    fn slot(&self) -> std::sync::MutexGuard<'_, Option<Project>> {
        self.project.lock().unwrap_or_else(PoisonError::into_inner)
    }
}
