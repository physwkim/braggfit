//! What the `hrpd` command and other front ends share.

pub mod input;

use std::path::Path;

use hrpd_project::Project;

use crate::input::{Error, Input};

/// The input is `None` for a saved project, which has no stages.
pub fn open(path: &Path) -> Result<(Option<Input>, Project), Error> {
    if path
        .extension()
        .is_some_and(|extension| extension == "json")
    {
        return Ok((None, Project::open(path)?));
    }
    let input = Input::read(path)?;
    let project = input.project(path.parent().unwrap_or_else(|| Path::new(".")))?;
    Ok((Some(input), project))
}
