use std::path::Path;

use hrpd_pcr::{Left, Source};
use hrpd_project::Snapshot;

use crate::Error;

pub fn write(snapshot: &Snapshot, out: &Path, anyway: bool) -> Result<Vec<Left>, Error> {
    let stem = (out.file_stem().and_then(|stem| stem.to_str()))
        .ok_or_else(|| format!("{}: not the name of a file", out.display()))?;
    let experiment = &*snapshot.experiment;
    let names = || experiment.patterns.iter().map(|member| &member.name);
    let source = Source {
        stem,
        title: stem,
        experiment,
        params: &snapshot.params,
        excluded: (names())
            .map(|name| (name.clone(), snapshot.excluded(name).to_vec()))
            .collect(),
        measured: (names())
            .filter_map(|name| Some((name.clone(), snapshot.measured(name)?.clone())))
            .collect(),
    };
    let written = hrpd_pcr::export(&source, anyway)?;
    let mut files = vec![(out.to_owned(), written.control)];
    files.extend((written.files.into_iter()).map(|(name, text)| (out.with_file_name(name), text)));
    // The program writes its results into the control file.
    for (path, text) in &files {
        if std::fs::read(path).is_ok_and(|there| there != text.as_bytes()) {
            let path = path.display();
            return Err(format!("{path} is there already; give --out another name").into());
        }
    }
    for (path, text) in files {
        std::fs::write(path, text)?;
    }
    Ok(written.left)
}
