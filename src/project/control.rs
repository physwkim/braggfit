//! Control files of FullProf with the files they need, for every way to import one.

use std::path::{Path, PathBuf};

use crate::pcr::{
    Background, Data, Input, Issue, IssueKind, Pcr, Rewritten, asks_for_pairs, asks_for_pawley,
    asks_for_search, convert_pairs, convert_search, convert_with, rewrite_pawley,
};

pub use crate::pcr::{Geometry, Options};

/// What a control file does not say for certain. The rest (`.irf`, `.cor`, `.bac`, `.shp`, `.hkl`) is looked for
/// beside it.
#[derive(Clone, Copy, Debug, Default)]
pub struct Beside<'a> {
    /// One for each pattern that is converted, in their order: a profile or, for a pattern of
    /// integrated intensities, their list. Without its file a profile is zero.
    pub data: &'a [PathBuf],
    /// Whether the data of a pattern that has none in `data` are looked for with [`data_beside`].
    pub seek: bool,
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

/// What a control file leaves open and only the user can know, by the remarks on it. Each is empty
/// where the answer would change nothing.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Questions {
    pub geometry: Vec<String>,
    pub temperature: Vec<String>,
}

/// An input of BraggFit made from a control file.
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
    if is_crystal(path) {
        let text = read(path)?;
        if asks_for_search(&text) || asks_for_pairs(&text) || !asks_for_pawley(&text) {
            return source.search(options);
        }
    }
    let given = source.read(options)?;
    let done = convert_with(&given.pcr, &given.inputs, options)
        .map_err(|issues| source.listed(&given.placed(issues)).join("\n"))?;
    let notes = [given.remarks.clone(), given.placed(done.notes)].concat();
    Ok(Converted {
        files: done.files,
        notes: source.listed(&notes),
    })
}

/// What is to be asked before the control file at `path` is converted, whatever `beside` says of
/// it. As long as the conversion fails for other reasons, some of it is not known.
pub fn questions(path: &Path, beside: Beside<'_>, options: &Options) -> Result<Questions, String> {
    if is_crystal(path) {
        return Ok(Questions::default());
    }
    let beside = Beside {
        geometry: None,
        temperature: None,
        ..beside
    };
    let source = Source {
        path,
        name: &path.file_name().unwrap_or_default().to_string_lossy(),
        beside,
    };
    let Given { pcr, inputs, .. } = source.read(options)?;
    let converted = |drop_unsupported, geometry, temperature| {
        let options = Options {
            drop_unsupported,
            ..*options
        };
        let inputs = inputs.iter().map(|input| Input {
            geometry,
            temperature,
            ..input.clone()
        });
        convert_with(&pcr, &inputs.collect::<Vec<_>>(), &options)
    };
    let notes = |geometry| converted(true, geometry, None).map_or_else(|_| Vec::new(), |d| d.notes);
    let refused = |temperature| {
        converted(false, None, temperature)
            .err()
            .unwrap_or_default()
    };

    let mut geometry = notes(None);
    for known in [Geometry::Plate, Geometry::Capillary] {
        if !geometry.is_empty() {
            let left = notes(Some(known));
            geometry.retain(|issue| !left.contains(issue));
        }
    }
    let mut temperature = refused(None);
    if !temperature.is_empty() {
        // Any will do: whether a restraint acts at it is no question.
        let left = refused(Some(300.0));
        temperature.retain(|issue| !left.contains(issue));
    }
    let geometry = grouped(&geometry)
        .map(|(items, reason, lines)| sentence(&format!("{reason} ({items}, {lines})")));
    let temperature = grouped(&temperature)
        .map(|(items, reason, lines)| sentence(&format!("{items}: {reason} ({lines})")));
    Ok(Questions {
        geometry: geometry.collect(),
        temperature: temperature.collect(),
    })
}

fn is_crystal(path: &Path) -> bool {
    path.extension()
        .is_some_and(|end| end.eq_ignore_ascii_case("cfl"))
}

/// Whether [`convert`] makes a project of the file at `path`: a control file, or a crystal file
/// (.cfl) that says how to search for its structure, refine a pattern without one or refine G(r).
pub fn converts(path: &Path) -> bool {
    let is_control = path
        .extension()
        .is_some_and(|end| end.eq_ignore_ascii_case("pcr"));
    let asks = |text: String| asks_for_search(&text) || asks_for_pawley(&text);
    is_control || is_crystal(path) && read(path).is_ok_and(asks)
}

fn sentence(text: &str) -> String {
    let mut letters = text.chars();
    let first = letters.next().into_iter().flat_map(char::to_uppercase);
    first.chain(letters).collect()
}

/// The items, the reason and the lines of those with the same reason.
fn grouped(issues: &[Issue]) -> impl Iterator<Item = (String, &str, String)> {
    let mut groups: Vec<(&str, Vec<&str>, Vec<String>)> = Vec::new();
    for issue in issues {
        let place = groups.iter().position(|group| group.0 == issue.reason);
        let place = place.unwrap_or_else(|| {
            groups.push((&issue.reason, Vec::new(), Vec::new()));
            groups.len() - 1
        });
        let (_, items, lines) = &mut groups[place];
        if !items.contains(&&*issue.item) {
            items.push(&issue.item);
        }
        lines.push(issue.line.to_string());
    }
    groups.into_iter().map(|(reason, items, lines)| {
        let word = if lines.len() > 1 { "lines" } else { "line" };
        (
            items.join(", "),
            reason,
            format!("{word} {}", lines.join(", ")),
        )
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

    fn search(&self, options: &Options) -> Result<Converted, String> {
        let beside = &self.beside;
        let given = [
            !beside.data.is_empty(),
            beside.magnetic_form_factors.is_some(),
            beside.geometry.is_some(),
            beside.temperature.is_some(),
            options.pattern.is_some(),
            options.radius_mm.is_some(),
        ];
        if given.contains(&true) {
            return Err(format!(
                "{}: a crystal file names its own data; the options are for a control file",
                self.name
            ));
        }
        let text = read(self.path)?;
        let of_pairs = asks_for_pairs(&text);
        if !(of_pairs || asks_for_search(&text)) {
            return Err(format!(
                "{}: neither a search nor a pattern is here; a crystal file alone starts a phase",
                self.name
            ));
        }
        let stem = self.path.file_stem().unwrap_or_default().to_string_lossy();
        let named = |name: &str| {
            let name = Path::new(name).file_name()?;
            read(&self.path.with_file_name(name)).ok()
        };
        let make = if of_pairs {
            convert_pairs
        } else {
            convert_search
        };
        let done = make(&stem, &text, &named).map_err(|issue| self.listed(&[issue]).join("\n"))?;
        Ok(Converted {
            files: done.files,
            notes: self.listed(&done.notes),
        })
    }

    fn read(&self, options: &Options) -> Result<Given, String> {
        let (path, name, beside) = (self.path, self.name, self.beside);
        let one = |issue| self.listed(&[issue]).join("\n");
        let text = read(path)?;
        let made = is_crystal(path).then(|| {
            let named = |name: &str| read(&path.with_file_name(name)).ok();
            rewrite_pawley(&text, &named)
        });
        let made = made.transpose().map_err(one)?;
        let reading = match &made {
            Some(made) => Pcr::parse(&made.text).map_err(|issue| one(made.placed(issue)))?,
            None => Pcr::parse(&text).map_err(one)?,
        };
        let mut remarks = reading.remarks;
        if let Some(made) = &made {
            if !(options.drop_unsupported || made.unsupported.is_empty()) {
                return Err(self.listed(&made.unsupported).join("\n"));
            }
            remarks = [&made.unsupported[..], &made.notes].concat();
        }
        let pcr = reading.pcr;
        let chosen = options.patterns(&pcr).map_err(one)?;
        let (given, wanted) = (beside.data.len(), chosen.len());
        if given > wanted {
            return Err(format!("{name}: {given} data files for {wanted} patterns"));
        }
        let table = (beside
            .magnetic_form_factors
            .map(crate::project::magnetic::ion_table))
        .transpose()?;
        let inputs = chosen.iter().enumerate().map(|(place, &index)| {
            let given = beside.data.get(place).map(PathBuf::as_path);
            let of = |data| match &made {
                Some(made) => rewritten(made, &pcr, index, path, data),
                None => input(&pcr, index, path, data),
            };
            // A crystal file names its data itself, and a list that `Cry` 4 has calculated is none.
            let is_calculated = pcr.control.item.cry == 4;
            let seek = beside.seek && given.is_none() && made.is_none() && !is_calculated;
            let found = seek.then(|| sought(path, &text, &pcr, index)).flatten();
            let own = match &found {
                None => of(given)?,
                Some((line, data)) => {
                    let own = of(Some(data));
                    let file = data.file_name().unwrap_or_default().to_string_lossy();
                    let reason = match &own {
                        Ok(_) => format!("read from {file}, beside the control file"),
                        Err(reason) => {
                            format!("{file} beside the control file is not read: {reason}")
                        }
                    };
                    remarks.push(Issue {
                        line: *line,
                        item: "data".into(),
                        reason,
                        kind: IssueKind::Other,
                    });
                    own.or_else(|_| of(None))?
                }
            };
            Ok(Input {
                magnetic_form_factors: table.clone(),
                geometry: beside.geometry,
                temperature: beside.temperature,
                ..own
            })
        });
        let inputs = inputs.collect::<Result<Vec<_>, String>>()?;
        Ok(Given {
            pcr,
            remarks,
            inputs,
            made,
        })
    }
}

/// A control file with what is beside it.
struct Given {
    pcr: Pcr,
    remarks: Vec<Issue>,
    inputs: Vec<Input>,
    /// Where it was made of a crystal file.
    made: Option<Rewritten>,
}

impl Given {
    /// With the lines of the file that the user has.
    fn placed(&self, issues: Vec<Issue>) -> Vec<Issue> {
        let Some(made) = &self.made else {
            return issues;
        };
        issues.into_iter().map(|issue| made.placed(issue)).collect()
    }
}

/// The data of a pattern of a crystal file, which names them itself.
fn rewritten(
    made: &Rewritten,
    pcr: &Pcr,
    index: usize,
    crystal: &Path,
    data: Option<&Path>,
) -> Result<Input, String> {
    let named = made.data[index]
        .as_ref()
        .map(|name| crystal.with_file_name(name));
    let data = data.map(Path::to_path_buf).or(named);
    let data = data.map(|path| {
        let parsed = pcr.data(index, &read(&path)?);
        parsed.map_err(|issue| format!("{}: {}: {}", path.display(), issue.item, issue.reason))
    });
    Ok(Input {
        data: data.transpose()?,
        extraction: made.extraction.clone(),
        shifts_with_cos_theta: true,
        peak_forms: (made.peak_forms.iter())
            .filter(|((_, pattern), _)| *pattern == index)
            .map(|((phase, _), forms)| (*phase, forms.clone()))
            .collect(),
        size_shares: (made.sizes.iter())
            .filter(|((_, pattern), _)| *pattern == index)
            .map(|((phase, _), share)| (*phase, *share))
            .collect(),
        sample_widths: (made.sample_widths.iter())
            .filter(|((_, pattern), _)| *pattern == index)
            .map(|((phase, _), own)| (*phase, *own))
            .collect(),
        background_peaks: made.background_peaks[index].clone(),
        further_background: made.further_background[index].clone(),
        least_background: made.least_background,
        held_background: made.held_background,
        background_below_zero: true,
        folded: made.folded[index],
        split_over_times: made.split_over_times[index],
        ratio_code: made.ratio_codes[index],
        magnetic_operations: made.magnetic_operations.clone(),
        ..Input::default()
    })
}

fn read(path: &Path) -> Result<String, String> {
    crate::io::text(path).map_err(|error| format!("{}: {error}", path.display()))
}

/// The data of each pattern that is converted, in their order, as far as a file of the name that
/// the control file at `path` gives them, or of its own name, lies beside it.
pub fn data_beside(path: &Path, options: &Options) -> Vec<Option<PathBuf>> {
    let found = || {
        let text = read(path).ok()?;
        let pcr = Pcr::parse(&text).ok()?.pcr;
        let chosen = options.patterns(&pcr).ok()?;
        let files = chosen.iter().map(|&index| sought(path, &text, &pcr, index));
        Some(files.map(|found| Some(found?.1)).collect())
    };
    match is_crystal(path) {
        true => Vec::new(),
        false => found().unwrap_or_default(),
    }
}

fn beside(control: &Path) -> Vec<PathBuf> {
    let folder = match control.parent() {
        Some(folder) if !folder.as_os_str().is_empty() => folder,
        _ => Path::new("."),
    };
    let there = std::fs::read_dir(folder).into_iter().flatten().flatten();
    there.map(|entry| entry.path()).collect()
}

/// On Windows, where many of these files are made, case makes no difference.
fn named<'a>(there: &'a [PathBuf], control: &Path, name: &str) -> Option<&'a PathBuf> {
    let is = |path: &&PathBuf, same: fn(&str, &str) -> bool| {
        let own = path.file_name().unwrap_or_default().to_string_lossy();
        path.is_file() && path.as_path() != control && same(&own, name)
    };
    let exact = there.iter().find(|path| is(path, |a, b| a == b));
    exact.or_else(|| {
        there
            .iter()
            .find(|path| is(path, str::eq_ignore_ascii_case))
    })
}

/// The data of a pattern beside the control file, with the line that names them. EdPCR and WinPLOTR
/// name those of a single pattern in a comment, `! Files => DAT-file: a.dat,  PCR-file: b`.
fn sought(control: &Path, text: &str, pcr: &Pcr, index: usize) -> Option<(usize, PathBuf)> {
    const PROFILES: [&str; 7] = ["dat", "xye", "xys", "xy", "gsa", "gss", "uxd"];
    let pattern = &pcr.patterns[index];
    let ends = match pattern.is_list {
        true => &["int"][..],
        false => &PROFILES,
    };
    let there = beside(control);
    let of = |name: &str| named(&there, control, name);
    let with_ends = |name: &str| {
        let named = ends.iter().find_map(|end| of(&format!("{name}.{end}")));
        named.cloned()
    };

    let commented = text.lines().enumerate().find_map(|(line, words)| {
        let name = words.strip_prefix('!')?.split_once("DAT-file:")?.1;
        Some((line + 1, name.split(',').next()?.trim()))
    });
    let single = pcr.patterns.len() == 1;
    let named = match &pattern.data {
        Some(name) => Some((name.line, name.item.trim())),
        None => commented.filter(|_| single),
    };
    if let Some((line, name)) = named {
        let name = name.rsplit(['/', '\\']).next().unwrap_or_default();
        if let Some(path) = of(name).cloned().or_else(|| with_ends(name)) {
            return Some((line, path));
        }
    }
    let stem = control.file_stem()?.to_string_lossy();
    with_ends(&stem).filter(|_| single).map(|path| (1, path))
}

/// The files of one pattern.
fn input(pcr: &Pcr, index: usize, control: &Path, data: Option<&Path>) -> Result<Input, String> {
    let pattern = &pcr.patterns[index];
    let named = |path: &Path, parsed: Result<Data, Issue>| {
        parsed.map_err(|issue| format!("{}: {issue}", path.display()))
    };
    let first = |paths: &[PathBuf]| paths.iter().find(|path| path.is_file()).cloned();
    let mut input = Input::default();
    match data {
        Some(data) if pattern.is_list => input.list = Some(read(data)?),
        Some(data) => {
            input.data = Some(named(data, pcr.data(index, &read(data)?))?);
        }
        None => {}
    }
    if let Some(name) = &pattern.resolution {
        let path = first(&[control.with_file_name(&name.item)]);
        input.resolution = path.as_deref().map(read).transpose()?;
    }
    let points = match (pattern.output.item.ipr, &pattern.points) {
        (-1, _) => Some(control.with_extension("spr")),
        (-2, Some(name)) => {
            let name = name.item.trim();
            let there = beside(control);
            let of = |name: &str| self::named(&there, control, name).cloned();
            of(name).or_else(|| of(&format!("{name}.spr")))
        }
        _ => None,
    };
    if let Some(path) = first(&points.into_iter().collect::<Vec<_>>()) {
        input.points = Some(read(&path)?);
    }
    if pattern.control.item.cor != 0 {
        let place = match pcr.patterns.len() {
            1 => String::new(),
            _ => format!("_{}", index + 1),
        };
        let stem = control.file_stem().unwrap_or_default().to_string_lossy();
        let names = [stem.as_ref(), "cor"];
        let paths = names.map(|name| control.with_file_name(format!("{name}{place}.cor")));
        input.correction = first(&paths).as_deref().map(read).transpose()?;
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
    for number in 1..=pcr.phases.len() {
        let names = [stem.as_ref(), "hkl", "HKL"];
        let kind = if pattern.is_list { "int" } else { "hkl" };
        let of =
            |end: String| names.map(|name| control.with_file_name(format!("{name}{end}.{kind}")));
        // Of several patterns, each may have its own.
        let of_pattern = (pcr.patterns.len() > 1).then(|| of(format!("{number}_{}", index + 1)));
        let paths = of_pattern
            .into_iter()
            .flatten()
            .chain(of(number.to_string()));
        let paths = match pcr.phases[number - 1].named_list(index + 1) {
            Some(name) => vec![control.with_file_name(name)],
            None => paths.collect(),
        };
        if let Some(path) = first(&paths) {
            input.intensities.insert(number, read(&path)?);
        }
    }
    Ok(input)
}
