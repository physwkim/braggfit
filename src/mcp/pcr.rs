use std::path::Path;

use crate::project::control::{self, Beside, Options};
use crate::project::guarded;

use crate::mcp::{Folders, Opened, Reader, Source};

/// A control file of FullProf as a project.
#[derive(Debug)]
pub struct Converted<T> {
    pub opened: Opened,
    /// By line, what was changed or left out.
    pub notes: Vec<String>,
    /// What the caller made of it.
    pub placed: T,
}

/// Converts the control file at `path` with the files `beside` it into a new folder of `folders`,
/// which goes again if `place` does not take the project.
pub fn read_pcr<T>(
    path: &Path,
    beside: Beside<'_>,
    options: &Options,
    folders: &Folders,
    reader: &Reader,
    place: impl FnOnce(&Opened) -> Result<T, String>,
) -> Result<Converted<T>, String> {
    let name = path.file_name().unwrap_or_default().to_string_lossy();
    let done = control::convert(path, &name, beside, options)?;
    let stem = path.file_stem().unwrap_or_default().to_string_lossy();
    let folder = folders.make(&format!("{stem}-converted"))?;
    let placed = guarded(|| {
        for (name, text) in &done.files {
            folders.write_text(&folder.join(name), text)?;
        }
        let opened = reader(Source::File(&folder.join("project.toml")))?;
        let placed = place(&opened)?;
        Ok::<_, String>((opened, placed))
    });
    let (opened, placed) = placed.inspect_err(|_| {
        // It is new and holds only what was just written.
        let _ = std::fs::remove_dir_all(&folder);
    })?;
    let mut notes = done.notes;
    notes.push(format!("converted files are in {}", folder.display()));
    Ok(Converted {
        opened,
        notes,
        placed,
    })
}
