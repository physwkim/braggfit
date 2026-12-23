use std::path::Path;

use hrpd_pcr::{Data, Input, Issue, IssueKind, Options, Pcr, convert_with};

use hrpd_project::guarded;

use crate::{Folders, Opened, Reader};

/// Files that a control file does not hold.
#[derive(Clone, Copy, Debug, Default)]
pub struct Beside<'a> {
    pub data: Option<&'a Path>,
    /// The table that `scripts/fetch-magnetic-form-factors.sh` makes, for phases with moments.
    pub magnetic_form_factors: Option<&'a Path>,
    /// How the user gives that table.
    pub table_with: &'a str,
}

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
    let read = |path: &Path| {
        let bytes = std::fs::read(path).map_err(|e| format!("{}: {e}", path.display()))?;
        Ok::<_, String>(String::from_utf8_lossy(&bytes).into_owned())
    };
    let listed = |issues: &[Issue]| -> Vec<String> {
        let name = path.file_name().unwrap_or_default().to_string_lossy();
        let lines = issues.iter().map(|issue| {
            let remedy = match issue.kind {
                IssueKind::FormFactorTableMissing => "; give it with ",
                IssueKind::FormFactorTableUnfit => ", given with ",
                IssueKind::Other => return format!("{name}: {issue}"),
            };
            format!("{name}: {issue}{remedy}{}", beside.table_with)
        });
        lines.collect()
    };
    let reading = Pcr::parse(&read(path)?).map_err(|issue| listed(&[issue]).join("\n"))?;
    let observed = match beside.data {
        Some(data) => {
            let index = options.pattern.map_or(0, |n| n.saturating_sub(1));
            let pattern = reading.pcr.patterns.get(index);
            let format = pattern.map_or(0, |pattern| pattern.output.item.ins);
            let parsed = Data::parse(&read(data)?, format);
            Some(parsed.map_err(|issue| format!("{}: {issue}", data.display()))?)
        }
        None => None,
    };
    let table = beside.magnetic_form_factors.map(read).transpose()?;
    let count = (options.patterns(&reading.pcr)).map_or(1, |patterns| patterns.len());
    let input = Input {
        magnetic_form_factors: table,
        ..Input::default()
    };
    let mut inputs = vec![input; count];
    inputs[0].data = observed;
    let done = convert_with(&reading.pcr, &inputs, options)
        .map_err(|issues| listed(&issues).join("\n"))?;
    let stem = path.file_stem().unwrap_or_default().to_string_lossy();
    let folder = folders.make(&format!("{stem}-converted"))?;
    let placed = guarded(|| {
        for (name, text) in &done.files {
            folders.write_text(&folder.join(name), text)?;
        }
        let opened = reader(&folder.join("project.toml"))?;
        let placed = place(&opened)?;
        Ok::<_, String>((opened, placed))
    });
    let (opened, placed) = placed.inspect_err(|_| {
        // It is new and holds only what was just written.
        let _ = std::fs::remove_dir_all(&folder);
    })?;
    let mut notes = listed(&[reading.remarks, done.notes].concat());
    notes.push(format!("converted files are in {}", folder.display()));
    if beside.data.is_none() {
        notes.push("no data were given: the observed intensities are zero".into());
    }
    Ok(Converted {
        opened,
        notes,
        placed,
    })
}
