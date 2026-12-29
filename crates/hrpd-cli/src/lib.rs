//! What the `hrpd` command and other front ends share.

pub mod input;
mod mode;

use std::io::{ErrorKind, Write};
use std::path::{Path, PathBuf};

use hrpd_engine::MapKind;
use hrpd_mcp::{Opened, Source};
use hrpd_project::moments::without_form_factors;
use hrpd_project::{Command, Origin, Project, Reply, Search, is_project};

use crate::input::{Error, Input};
pub use crate::mode::{ModeAlone, own};

/// Of every program: that of the system gives the many large columns of an evaluation back to the
/// kernel each time.
#[global_allocator]
static ALLOCATOR: mimalloc::MiMalloc = mimalloc::MiMalloc;

/// The macros of std panic when the reader has gone, as `head` does. A run goes on without one, for
/// the files it still has to write.
#[macro_export]
macro_rules! print {
    ($($words:tt)*) => {
        $crate::say(&mut std::io::stdout(), format_args!($($words)*))
    };
}

/// See [`print!`].
#[macro_export]
macro_rules! println {
    () => { $crate::print!("\n") };
    ($($words:tt)*) => {
        $crate::print!("{}\n", format_args!($($words)*))
    };
}

/// See [`print!`].
#[macro_export]
macro_rules! eprintln {
    ($($words:tt)*) => {
        $crate::say(&mut std::io::stderr(), format_args!("{}\n", format_args!($($words)*)))
    };
}

/// # Panics
///
/// On every error of the output but a reader that has gone.
pub fn say(out: &mut impl Write, words: std::fmt::Arguments) {
    match out.write_fmt(words) {
        Err(error) if error.kind() != ErrorKind::BrokenPipe => panic!("no output: {error}"),
        _ => {}
    }
}

#[must_use]
pub fn folder(file: &Path) -> &Path {
    file.parent().unwrap_or_else(|| Path::new("."))
}

/// What `file` asks of a search, whose files are relative to the folder of the file.
#[must_use]
pub fn search_of(file: &Path, search: Search) -> Search {
    let beside = |list: PathBuf| folder(file).join(list);
    Search {
        intensities: search.intensities.map(beside),
        points: search.points.map(beside),
        contacts: (search.contacts.into_iter())
            .map(|contact| contact.with_table(beside))
            .collect(),
        ..search
    }
}

/// A Fourier map by its name on the command line.
pub fn map_kind(text: &str) -> Result<MapKind, String> {
    let found = MapKind::ALL.into_iter().find(|kind| kind.name() == text);
    found.ok_or_else(|| MapKind::ALL.map(MapKind::name).join(", ") + " are the maps there are")
}

/// The input is `None` for a saved project, which has no stages.
pub fn open(path: &Path) -> Result<(Option<Input>, Project), Error> {
    if is_project(path) {
        return Ok((None, Project::open(path)?));
    }
    let (input, project) = open_to_search(path, None)?;
    Ok((Some(input), project))
}

/// The project of [`open`], of an input without data, or of a CIF: for work on the structure alone.
pub fn open_structure(path: &Path) -> Result<Project, Error> {
    if is_project(path) {
        return Ok(Project::open(path)?);
    }
    Input::read_or_structure(path)?
        .without_data()
        .project(folder(path))
}

/// The input at `path` and its project for `search`, which needs no `[data]` if it has its own list.
pub fn open_to_search(path: &Path, search: Option<&Search>) -> Result<(Input, Project), Error> {
    let mut input = Input::read(path)?;
    if search.is_some_and(|search| search.intensities.is_some()) {
        input = input.without_data();
    }
    let project = input.project(folder(path))?;
    Ok((input, project))
}

/// The [`hrpd_mcp::Reader`] of the files that [`open`] takes, and of their content. Without `[data]`
/// the project has none, and refuses what needs them.
pub fn read(source: Source<'_>) -> Result<Opened, String> {
    let read = || -> Result<Opened, Error> {
        let (path, input) = match source {
            Source::File(path) if is_project(path) => (path, None),
            Source::File(path) => (path, Some(Input::read_or_structure(path)?)),
            Source::Input(input) => (Path::new(""), Some(serde_json::from_value(input)?)),
        };
        let (input, project) = match input {
            None => (None, Project::open(path)?),
            Some(input) => {
                let input = input.without_data();
                let project = input.project(folder(path))?;
                (Some(input), project)
            }
        };
        let mut stages = Vec::new();
        let mut search = None;
        let mut notes = Vec::new();
        if let Some(input) = input {
            notes = input.notes(folder(path), &project);
            if Input::is_structure(path) {
                notes.push(
                    "a CIF has no instrument: neutrons of 1 Å are taken until you set another"
                        .into(),
                );
            }
            let scratch = input.project(folder(path))?;
            for stage in &input.stages {
                let before = scratch.snapshot().revision;
                input.free_stage(&scratch, stage)?;
                let Reply::History(history) = scratch.execute(Command::History)? else {
                    unreachable!("the reply to this request");
                };
                let made = history.iter().filter(|snapshot| snapshot.revision > before);
                stages.push(
                    made.filter_map(|snapshot| match &snapshot.origin {
                        Origin::Changed(Command::SetState { name, state }) => {
                            Some((name.clone(), state.clone()))
                        }
                        _ => None,
                    })
                    .collect(),
                );
            }
            search = input.search.map(|search| search_of(path, search));
        } else {
            let snapshot = project.snapshot();
            notes.extend_from_slice(snapshot.notes());
            let members = snapshot.experiment.patterns.iter();
            for phase in members.flat_map(|member| &member.setup.phases) {
                for note in phase.cif_notes() {
                    let note = format!("{}: {note}", phase.name);
                    if !notes.contains(&note) {
                        notes.push(note);
                    }
                }
            }
        }
        notes.extend(without_form_factors(&project.snapshot().experiment));
        Ok(Opened {
            project,
            stages,
            search,
            notes,
        })
    };
    read().map_err(|error| error.to_string())
}
