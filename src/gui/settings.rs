//! What the window remembers from one time to the next.

use std::cmp::Reverse;
use std::path::{Path, PathBuf};
use std::time::SystemTime;

use serde::{Deserialize, Serialize};

use crate::gui::notation::Notation;
use crate::gui::words::Language;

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

/// Up to the first start under the name BraggFit the folder beside `folder` was the one in use.
/// It stays as it is; `folder` appears with everything in it or not at all.
fn take_over(folder: &Path) -> Result<(), String> {
    let old = folder.with_file_name("hrpd");
    if folder.exists() || !old.is_dir() {
        return Ok(());
    }
    let half = folder.with_file_name(format!(".braggfit.{}.new", std::process::id()));
    let copied = copy(&old, &half).and_then(|()| std::fs::rename(&half, folder));
    let Err(error) = copied else {
        return Ok(());
    };
    let _ = std::fs::remove_dir_all(&half);
    // Another window may have been faster.
    match folder.exists() {
        true => Ok(()),
        false => Err(format!(
            "The settings, instruments and unsaved work in {} were not taken over: {error}",
            old.display()
        )),
    }
}

/// With the times of the files, by which [`kept`] sorts.
fn copy(from: &Path, to: &Path) -> std::io::Result<()> {
    std::fs::create_dir(to)?;
    for entry in std::fs::read_dir(from)? {
        let from = entry?.path();
        let to = to.join(from.file_name().unwrap_or_default());
        if from.is_dir() {
            copy(&from, &to)?;
            continue;
        }
        std::fs::copy(&from, &to)?;
        // Windows keeps the time itself, and would want a file that is open for writing.
        if cfg!(not(windows)) {
            std::fs::File::open(&to)?.set_modified(from.metadata()?.modified()?)?;
        }
    }
    Ok(())
}

/// The usual ones if there are none yet, not even in the folder of the old name.
pub fn read(folder: &Path) -> Result<Settings, String> {
    take_over(folder)?;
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
