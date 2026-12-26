//! A project as a control file of FullProf, the way back from [`crate::control`].

use std::path::{Path, PathBuf};

use hrpd_pcr::Source;
pub use hrpd_pcr::{ExportError, Left, Loss};

use crate::Snapshot;

#[derive(Debug)]
pub struct ControlFile {
    /// Path and text, the control file first.
    pub files: Vec<(PathBuf, String)>,
    pub left: Vec<Left>,
}

impl ControlFile {
    /// Writes nothing. The files beside it get their names from that of `path`. With `anyway` also
    /// where the calculated curve is not that of the project.
    pub fn new(snapshot: &Snapshot, path: &Path, anyway: bool) -> Result<Self, ExportError> {
        let stem = path.file_stem().unwrap_or_default().to_string_lossy();
        let experiment = &*snapshot.experiment;
        let names = || experiment.patterns.iter().map(|member| &member.name);
        let written = hrpd_pcr::export(
            &Source {
                stem: &stem,
                title: &stem,
                experiment,
                params: &snapshot.params,
                excluded: (names())
                    .map(|name| (name.clone(), snapshot.excluded(name).to_vec()))
                    .collect(),
                measured: (names())
                    .filter_map(|name| Some((name.clone(), snapshot.measured(name)?.clone())))
                    .collect(),
            },
            anyway,
        )?;
        let mut files = vec![(path.to_owned(), written.control)];
        let beside = written.files.into_iter();
        files.extend(beside.map(|(name, text)| (path.with_file_name(name), text)));
        Ok(Self {
            files,
            left: written.left,
        })
    }

    /// What is lost, without a file; [`Loss::File`] among it means that there is none.
    pub fn left(snapshot: &Snapshot) -> Result<Vec<Left>, String> {
        match Self::new(snapshot, Path::new("project.pcr"), true) {
            Ok(made) => Ok(made.left),
            Err(ExportError::Left(left)) => Ok(left),
            Err(error) => Err(error.to_string()),
        }
    }

    /// All files or none where one is there with other contents: a control file holds the results
    /// of the program, and the others may be data. With `replace` the control file itself may be.
    pub fn write(&self, replace: bool) -> Result<(), String> {
        for (at, (path, text)) in self.files.iter().enumerate() {
            let is_other = std::fs::read(path).is_ok_and(|there| there != text.as_bytes());
            if is_other && !(replace && at == 0) {
                let path = path.display();
                return Err(format!("{path} is there already; choose another name"));
            }
        }
        for (path, text) in &self.files {
            std::fs::write(path, text).map_err(|e| format!("{}: {e}", path.display()))?;
        }
        Ok(())
    }

    /// The names of the files.
    #[must_use]
    pub fn names(&self) -> String {
        let names = self.files.iter().filter_map(|(path, _)| path.file_name());
        let names: Vec<_> = names.map(|name| name.to_string_lossy()).collect();
        names.join(", ")
    }
}
