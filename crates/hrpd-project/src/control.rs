//! Control files of FullProf with the files they need, for every way to import one.

use std::path::{Path, PathBuf};

use hrpd_pcr::{Background, Data, Input, Issue, IssueKind, Pattern, Pcr, Reading, convert_with};

pub use hrpd_pcr::{Geometry, Options};

/// What a control file does not name. The rest (`.irf`, `.bac`, `.shp`, `.hkl`) is looked for
/// beside it.
#[derive(Clone, Copy, Debug, Default)]
pub struct Beside<'a> {
    /// One for each pattern that is converted, in their order: a profile or, for a pattern of
    /// integrated intensities, their list. Without its file a profile is zero.
    pub data: &'a [PathBuf],
    /// The table that `scripts/fetch-magnetic-form-factors.sh` makes, for phases with moments.
    pub magnetic_form_factors: Option<&'a Path>,
    /// How the user gives that table.
    pub table_with: &'a str,
    /// Whether the file and the line of a remark come before its words or, as people read it, the
    /// line behind them.
    pub place: Place,
    /// How the specimen was held, where the user knows it; it holds for all patterns.
    pub geometry: Option<Geometry>,
    /// Of the sample, in K, where the user knows it; without it, that of the data.
    pub temperature: Option<f64>,
}

#[derive(Clone, Copy, Debug, Default)]
pub enum Place {
    #[default]
    Before,
    Behind,
}

/// An input of hrpd made from a control file.
#[derive(Clone, Debug)]
pub struct Converted {
    /// Names and texts; the input itself is `project.toml`.
    pub files: Vec<(String, String)>,
    /// By line, what was changed or left out.
    pub notes: Vec<String>,
}

/// Converts the control file at `path`, which messages call `name`.
pub fn convert(
    path: &Path,
    name: &str,
    beside: Beside<'_>,
    options: &Options,
) -> Result<Converted, String> {
    if let Some(kelvin) = beside.temperature
        && !(kelvin.is_finite() && kelvin > 0.0)
    {
        return Err(format!("a temperature of {kelvin} K is not above 0"));
    }
    let source = Source { path, name, beside };
    let (reading, inputs) = source.read(options)?;
    let done = convert_with(&reading.pcr, &inputs, options)
        .map_err(|issues| source.listed(&issues).join("\n"))?;
    Ok(Converted {
        files: done.files,
        notes: source.listed(&[reading.remarks, done.notes].concat()),
    })
}

struct Source<'a> {
    path: &'a Path,
    name: &'a str,
    beside: Beside<'a>,
}

impl Source<'_> {
    fn listed(&self, issues: &[Issue]) -> Vec<String> {
        let lines = issues.iter().map(|issue| {
            let remedy = match issue.kind {
                IssueKind::FormFactorTableMissing => "; give it with ",
                IssueKind::FormFactorTableUnfit => ", given with ",
                IssueKind::Other => "",
            };
            let with = match issue.kind {
                IssueKind::Other => "",
                _ => self.beside.table_with,
            };
            match self.beside.place {
                Place::Before => format!("{}: {issue}{remedy}{with}", self.name),
                Place::Behind => format!(
                    "{}: {}{remedy}{with} (line {})",
                    issue.item, issue.reason, issue.line
                ),
            }
        });
        lines.collect()
    }

    fn read(&self, options: &Options) -> Result<(Reading, Vec<Input>), String> {
        let (path, name, beside) = (self.path, self.name, self.beside);
        let one = |issue| self.listed(&[issue]).join("\n");
        let reading = Pcr::parse(&read(path)?).map_err(one)?;
        let pcr = &reading.pcr;
        let chosen = options.patterns(pcr).map_err(one)?;
        let (given, wanted) = (beside.data.len(), chosen.len());
        if given > wanted {
            return Err(format!("{name}: {given} data files for {wanted} patterns"));
        }
        let table = beside.magnetic_form_factors.map(read).transpose()?;
        let inputs = chosen.iter().enumerate().map(|(place, &index)| {
            let data = beside.data.get(place).map(PathBuf::as_path);
            Ok(Input {
                magnetic_form_factors: table.clone(),
                geometry: beside.geometry,
                temperature: beside.temperature,
                ..input(&pcr.patterns[index], pcr.phases.len(), path, data)?
            })
        });
        let inputs = inputs.collect::<Result<Vec<_>, String>>()?;
        Ok((reading, inputs))
    }
}

fn read(path: &Path) -> Result<String, String> {
    match std::fs::read(path) {
        Ok(bytes) => Ok(String::from_utf8_lossy(&bytes).into_owned()),
        Err(error) => Err(format!("{}: {error}", path.display())),
    }
}

/// The files of one pattern.
fn input(
    pattern: &Pattern,
    phases: usize,
    control: &Path,
    data: Option<&Path>,
) -> Result<Input, String> {
    let named = |path: &Path, parsed: Result<Data, Issue>| {
        parsed.map_err(|issue| format!("{}: {issue}", path.display()))
    };
    let first = |paths: &[PathBuf]| paths.iter().find(|path| path.is_file()).cloned();
    let mut input = Input::default();
    match data {
        Some(data) if pattern.list.is_some() => input.list = Some(read(data)?),
        Some(data) => {
            let format = pattern.output.item.ins;
            input.data = Some(named(data, Data::parse(&read(data)?, format))?);
        }
        None => {}
    }
    if let Some(name) = &pattern.resolution {
        let path = first(&[control.with_file_name(&name.item)]);
        input.resolution = path.as_deref().map(read).transpose()?;
    }
    if let Background::File(_) | Background::Filter(_) = pattern.background {
        let places = [Some(control), data].into_iter().flatten();
        let places: Vec<PathBuf> = places.map(|path| path.with_extension("bac")).collect();
        if let Some(path) = first(&places) {
            input.background = Some(named(&path, Data::parse_background(&read(&path)?))?);
        }
    }
    let shapes = [
        control.with_extension("shp"),
        control.with_file_name("global.shp"),
    ];
    input.profile = first(&shapes).as_deref().map(read).transpose()?;
    let stem = control.file_stem().unwrap_or_default().to_string_lossy();
    for number in 1..=phases {
        let names = [stem.as_ref(), "hkl", "HKL"];
        let paths = names.map(|name| control.with_file_name(format!("{name}{number}.hkl")));
        if let Some(path) = first(&paths) {
            input.intensities.insert(number, read(&path)?);
        }
    }
    Ok(input)
}
