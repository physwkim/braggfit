//! What the `hrpd` command and other front ends share.

pub mod input;

use std::path::{Path, PathBuf};

use hrpd_mcp::Opened;
use hrpd_project::{Command, Origin, Project, Reply, Search};

use crate::input::{Error, Input};

#[must_use]
pub fn folder(file: &Path) -> &Path {
    file.parent().unwrap_or_else(|| Path::new("."))
}

/// What `file` asks of a search, whose list is relative to the folder of the file.
#[must_use]
pub fn search_of(file: &Path, search: Search) -> Search {
    let beside = |list: PathBuf| folder(file).join(list);
    Search {
        intensities: search.intensities.map(beside),
        ..search
    }
}

/// The input is `None` for a saved project, which has no stages.
pub fn open(path: &Path) -> Result<(Option<Input>, Project), Error> {
    if is_saved(path) {
        return Ok((None, Project::open(path)?));
    }
    let (input, project) = open_to_search(path, None)?;
    Ok((Some(input), project))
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

fn is_saved(path: &Path) -> bool {
    path.extension()
        .is_some_and(|extension| extension == "json")
}

/// The [`hrpd_mcp::Reader`] of the files that [`open`] takes.
pub fn read(path: &Path) -> Result<Opened, String> {
    let read = || -> Result<Opened, Error> {
        let (input, project) = match is_saved(path) {
            true => (None, Project::open(path)?),
            false => {
                let search = Input::read(path)?.search;
                let (input, project) = open_to_search(path, search.as_ref())?;
                (Some(input), project)
            }
        };
        let mut stages = Vec::new();
        let mut search = None;
        if let Some(input) = input {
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
        }
        Ok(Opened {
            project,
            stages,
            search,
        })
    };
    read().map_err(|error| error.to_string())
}
