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
    if path
        .extension()
        .is_some_and(|extension| extension == "json")
    {
        return Ok((None, Project::open(path)?));
    }
    let input = Input::read(path)?;
    let project = input.project(folder(path))?;
    Ok((Some(input), project))
}

/// The [`hrpd_mcp::Reader`] of the files that [`open`] takes.
pub fn read(path: &Path) -> Result<Opened, String> {
    let read = || -> Result<Opened, Error> {
        let (input, project) = open(path)?;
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
