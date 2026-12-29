//! What the window remembers from one time to the next.

use std::cmp::Reverse;
use std::path::{Path, PathBuf};
use std::time::SystemTime;

use serde::{Deserialize, Serialize};

use crate::notation::Notation;
use crate::words::Language;

#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct Settings {
    pub notation: Notation,
    pub language: Language,
    /// Of the last new refinement, in ångströms.
    pub wavelength: Option<f64>,
}

/// Where programs keep the settings of the person, with a folder for this one.
pub fn folder() -> Option<PathBuf> {
    let from = |name: &str| std::env::var_os(name).map(PathBuf::from);
    let base = match cfg!(windows) {
        true => from("APPDATA"),
        false => from("XDG_CONFIG_HOME").or_else(|| Some(from("HOME")?.join(".config"))),
    };
    let base = base.filter(|base| base.is_absolute());
    base.map(|base| base.join("braggfit"))
}

/// Where a window that ends without being closed leaves what was not saved.
pub fn recovered(folder: &Path) -> PathBuf {
    folder.join("recovered")
}

/// What lies there, the newest first.
pub fn kept(folder: &Path) -> Vec<(PathBuf, SystemTime)> {
    let entries = std::fs::read_dir(recovered(folder)).into_iter().flatten();
    let mut found: Vec<_> = entries
        .flatten()
        .map(|entry| entry.path())
        .filter(|path| path.extension().is_some_and(|kind| kind == "json"))
        .filter_map(|path| {
            let written = path.metadata().and_then(|about| about.modified()).ok()?;
            Some((path, written))
        })
        .collect();
    found.sort_by_key(|(_, written)| Reverse(*written));
    found
}

fn file(folder: &Path) -> PathBuf {
    folder.join("window.json")
}

/// The usual ones if there are none yet.
pub fn read(folder: &Path) -> Result<Settings, String> {
    let path = file(folder);
    let fail = |error: &dyn std::fmt::Display| {
        format!("{}: {error}; the usual settings are used", path.display())
    };
    match std::fs::read(&path) {
        Err(error) if error.kind() == std::io::ErrorKind::NotFound => Ok(Settings::default()),
        Err(error) => Err(fail(&error)),
        Ok(text) => serde_json::from_slice(&text).map_err(|error| fail(&error)),
    }
}

pub fn write(folder: &Path, settings: &Settings) -> Result<(), String> {
    let path = file(folder);
    let half = path.with_extension("new");
    let text = serde_json::to_string_pretty(settings).map_err(|error| error.to_string())?;
    let write = || {
        std::fs::create_dir_all(folder)?;
        std::fs::write(&half, text)?;
        std::fs::rename(&half, &path)
    };
    write().map_err(|error| format!("The settings were not kept: {}: {error}", path.display()))
}
