//! Structure files of SHELXL (.ins, .res), by its public list of instructions.

use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write;
use std::path::Path;

use crate::engine::{
    Body, EngineError, Formula, Image, Phase, Quantity, Restraint, centring, identity_first,
    inversion, parse_operation, space_group,
};
use phasesmith_crystallography::{CellGeometry, SpaceGroup, SymmetryOperation, UnitCell};
use phasesmith_workflows::SiteCoordinateModel;

use crate::pcr::convert::{COMPONENTS, directions, tensors, written};
use crate::pcr::elements::covalent_radius;
use crate::pcr::text::Issue;

mod equal;
use equal::Equal;

/// Instructions that are known and not taken over, by what is said of them.
const LEFT: [(&str, &[&str]); 9] = [
    (
        "restraints without a counterpart here",
        &["BUMP", "CHIV", "FLAT", "NCSY", "XNPD"],
    ),
    (
        "they belong to the data of the single crystal and their refinement",
        &[
            "ABIN", "ANIS", "ANSC", "ANSR", "BASF", "BLOC", "CGLS", "DAMP", "EXTI", "HOPE", "L.S.",
            "MERG", "OMIT", "PRIG", "SHEL", "STIR", "SWAT", "TWIN", "TWST", "WGHT", "WIGL",
        ],
    ),
    ("scattering factors come from the tables", &["DISP", "NEUT"]),
    (
        "they describe the crystal or the file",
        &["REM", "SIZE", "TEMP", "TIME", "TITL", "UNIT", "ZERR"],
    ),
    (
        "they ask for tables, maps or files",
        &[
            "CONF", "HTAB", "LIST", "MOLE", "MORE", "MPLA", "RTAB", "WPDB",
        ],
    ),
    ("a CIF comes from `braggfit cif`", &["ACTA"]),
    (
        "distances and angles come from `braggfit geometry`",
        &["BOND"],
    ),
    (
        "a map and its peaks come from `braggfit density`",
        &["FMAP", "GRID", "PLAN"],
    ),
    (
        "the radii alone say what is bonded",
        &["BIND", "CONN", "FREE"],
    ),
];
/// Instructions that are followed.
const TAKEN: &[&str] = &[
    "DANG", "DEFS", "DELU", "DFIX", "EADP", "EQIV", "EXYZ", "ISOR", "RIGU", "SADI", "SAME", "SIMU",
    "SUMP",
];
/// Last digits of AFIX for atoms that move with the one before.
const RIDING: [i32; 4] = [3, 4, 7, 8];
/// How near (Å) an atom is taken to be on a special position without `SPEC`.
const NEAR: f64 = 0.2;
/// The order of the components in a CIF.
const PAIRS: [(usize, usize); 6] = [(0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1)];
const AXES: [&str; 3] = ["x", "y", "z"];
const WITHOUT_U: f64 = 0.05;
/// Fractions of a cell by which the engine tells two images of an atom apart.
const APART: f64 = 1.0e-4;
/// Å by which a bond may be longer than the two radii.
const LOOSE: f64 = 0.5;
/// Å, of an element without a radius.
const RADIUS: f64 = 1.6;

/// A structure to begin with.
#[derive(Debug)]
pub struct Structure {
    pub phase: Phase,
    /// Parameters that follow others, by name.
    pub ties: Vec<(String, Formula)>,
    pub restraints: Vec<Restraint>,
    pub bodies: Vec<Body>,
    /// What the file says and the rest does not hold.
    pub notes: Vec<String>,
}

/// From a CIF, which may be a magnetic one, or, by the ending of the file, from a structure file of SHELXL, a crystal file
/// (.cfl) of the programs around `FullProf` or a file of `PowderCell` (.cel).
pub fn structure(name: &str, path: &Path) -> Result<Structure, EngineError> {
    let ending = path.extension().and_then(|own| own.to_str()).unwrap_or("");
    let read = match ending.to_ascii_lowercase().as_str() {
        "ins" | "res" => read,
        "cfl" => crate::pcr::cfl::read,
        "cel" => crate::pcr::cel::read,
        "cif" | "mcif" if holds_moments(path) => crate::pcr::mcif::read,
        _ => {
            let phase = Phase::from_cif(name, path)?;
            return Ok(Structure {
                notes: cif_notes(&phase),
                phase,
                ties: Vec::new(),
                restraints: Vec::new(),
                bodies: Vec::new(),
            });
        }
    };
    let refuse = |error: String| EngineError::Unsupported(format!("{}: {error}", path.display()));
    let text = crate::io::text(path).map_err(|error| refuse(error.to_string()))?;
    let made = read(name, &text);
    let mut made = made.map_err(|error| refuse(error.to_string()))?;
    let file = path.file_name().unwrap_or_default().to_string_lossy();
    for note in &mut made.notes {
        *note = format!("{file}: {note}");
    }
    made.notes.extend(cif_notes(&made.phase));
    Ok(made)
}

/// What was read of the CIF of a phase otherwise than it is written, with the name of the phase.
#[must_use]
pub fn cif_notes(phase: &Phase) -> Vec<String> {
    let notes = phase.cif_notes().iter();
    notes
        .map(|note| format!("{}: {note}", phase.name))
        .collect()
}

/// A file that cannot be read is left to the reader of it.
fn holds_moments(path: &Path) -> bool {
    crate::pcr::mcif::is_magnetic(&crate::io::text(path).unwrap_or_default())
}

#[derive(Debug, thiserror::Error)]
pub(crate) enum Refusal {
    #[error(transparent)]
    Issue(#[from] Issue),
    #[error(transparent)]
    Engine(#[from] EngineError),
}

/// Like the readers of the other kinds it leaves [`Phase::cif_notes`] to [`structure`].
fn read(name: &str, text: &str) -> Result<Structure, Refusal> {
    let listed = instructions(text)?;
    let all = &listed.found;
    let crystal = crystal(all)?;
    let phase = Phase::from_cif_text(name, crystal.cif().into())?;
    let mut links = Links::new(name, &crystal);
    links.constraints(all, &phase)?;
    links.restraints(all)?;
    let mut notes = links.notes;
    notes.extend(left(&listed));
    let ties = links.ties.into_iter();
    let ties = ties.map(|(name, to)| Ok((name, to.formula()?)));
    Ok(Structure {
        phase,
        ties: ties.collect::<Result<_, EngineError>>()?,
        restraints: links.restraints,
        bodies: links.bodies,
        notes,
    })
}

/// The instructions that nothing here follows, one note for each kind.
fn left(listed: &Listed) -> Vec<String> {
    let every = listed
        .found
        .iter()
        .map(|own| (own.keyword.as_str(), own.line));
    let every: Vec<_> = every.chain(listed.passed.iter().copied()).collect();
    let mut notes = Vec::new();
    for (reason, keywords) in LEFT {
        let mut named = Vec::new();
        for keyword in keywords {
            let lines = every.iter().filter(|own| own.0 == *keyword);
            let lines: Vec<usize> = lines.map(|own| own.1).collect();
            if !lines.is_empty() {
                named.push(at_lines(keyword, &lines));
            }
        }
        if !named.is_empty() {
            notes.push(format!("not taken over, {reason}: {}", named.join(", ")));
        }
    }
    notes.extend(listed.unread.iter().cloned());
    notes
}

pub(crate) fn at_lines(text: &str, lines: &[usize]) -> String {
    match lines {
        [line] => format!("{text} (line {line})"),
        [first, .., last] if lines.len() > 4 => {
            format!("{text} ({} lines from {first} to {last})", lines.len())
        }
        _ => {
            let lines: Vec<String> = lines.iter().map(ToString::to_string).collect();
            format!("{text} (lines {})", lines.join(", "))
        }
    }
}

struct Instruction<'a> {
    line: usize,
    /// Without what follows `_`, in upper case.
    keyword: String,
    words: Vec<&'a str>,
}

impl Instruction<'_> {
    fn refuse(&self, reason: impl Into<String>) -> Issue {
        Issue::new(self.line, self.words[0], reason)
    }

    fn numbers(&self, from: usize) -> Result<Vec<f64>, Issue> {
        let read = |word: &&str| {
            let value = word.parse().ok().filter(|value: &f64| value.is_finite());
            value.ok_or_else(|| self.refuse(format!("{word:?} is not a number")))
        };
        self.words[from.min(self.words.len())..]
            .iter()
            .map(read)
            .collect()
    }
}

impl<'a> Instruction<'a> {
    fn numbers_and_names(&self) -> (Vec<f64>, Vec<&'a str>) {
        let (numbers, names): (Vec<&str>, Vec<&str>) =
            (self.words[1..].iter()).partition(|word| word.parse::<f64>().is_ok());
        let numbers = numbers.iter().flat_map(|word| word.parse()).collect();
        (numbers, names)
    }
}

struct Listed<'a> {
    found: Vec<Instruction<'a>>,
    /// Lines of text.
    passed: Vec<(&'static str, usize)>,
    /// Notes on what is not read.
    unread: Vec<String>,
}

/// The instructions before the end of the atom list: what follows `HKLF` or `END` are peaks of a
/// map and reflections.
fn instructions(text: &str) -> Result<Listed<'_>, Issue> {
    let mut found: Vec<Instruction> = Vec::new();
    let mut passed = Vec::new();
    let mut unread = Vec::new();
    let mut continued = false;
    let mut in_fragment = false;
    for (line, raw) in (1..).zip(text.lines()) {
        if raw.trim().is_empty() && !continued {
            continue;
        }
        let begins = raw.starts_with(char::is_whitespace);
        if begins != continued {
            if continued {
                return Err(Issue::new(
                    line,
                    "=",
                    "the line that goes on does not begin with a blank",
                ));
            }
            continue;
        }
        let keyword: String = (raw.split_whitespace().next().unwrap_or(""))
            .split('_')
            .next()
            .unwrap_or("")
            .to_ascii_uppercase();
        if !continued {
            if let Some(file) = raw.strip_prefix('+') {
                unread.push(format!(
                    "line {line}: the file {:?} is not read",
                    file.trim()
                ));
                continue;
            }
            if let Some(own) = ["TITL", "REM"].into_iter().find(|own| *own == keyword) {
                passed.push((own, line));
                continue;
            }
        }
        let bare = raw.split(['!', '=']).next().unwrap_or("");
        let goes_on = raw.split('!').next().unwrap_or("").contains('=');
        if continued {
            if let Some(last) = found.last_mut() {
                last.words.extend(bare.split_whitespace());
            }
        } else {
            let words: Vec<&str> = bare.split_whitespace().collect();
            if words.is_empty() {
                continue;
            }
            found.push(Instruction {
                line,
                keyword,
                words,
            });
        }
        continued = goes_on;
        if goes_on {
            continue;
        }
        let Some(last) = found.last() else { continue };
        match last.keyword.as_str() {
            "HKLF" | "END" => {
                let keyword = last.keyword.clone();
                found.pop();
                if text.lines().skip(line).any(|own| !own.trim().is_empty()) {
                    unread.push(format!(
                        "line {line}: what follows {keyword}, peaks or reflections, is not read"
                    ));
                }
                break;
            }
            "FRAG" => {
                in_fragment = true;
                unread.push(format!(
                    "line {line}: the fragment up to FEND is not taken over; `braggfit calculator \
                     molecule FILE --body NAME` makes a rigid body of it"
                ));
            }
            "FEND" => {
                in_fragment = false;
                found.pop();
            }
            _ => {}
        }
        if in_fragment {
            found.pop();
        }
    }
    Ok(Listed {
        found,
        passed,
        unread,
    })
}

/// `constant + factor · fv(variable)`
#[derive(Clone, Copy, Debug, PartialEq)]
struct Coded {
    value: f64,
    constant: f64,
    factor: f64,
    variable: Option<usize>,
    is_held: bool,
}

impl Coded {
    /// `shift + factor · self`
    fn moved(self, shift: f64, factor: f64) -> Self {
        Self {
            value: shift + factor * self.value,
            constant: shift + factor * self.constant,
            factor: factor * self.factor,
            ..self
        }
    }
}

/// Values written as 10m + p: p itself, p held (m = 1), p·fv(m), or p·(fv(−m) − 1) for m < 0.
struct FreeVariables(Vec<f64>);

impl FreeVariables {
    fn read(&self, code: f64) -> Result<Coded, String> {
        let round = |value: f64| (value * 1.0e9).round() / 1.0e9;
        let variable = (code / 10.0).round();
        let share = round(code - 10.0 * variable);
        if variable == 0.0 || variable == 1.0 {
            return Ok(Coded {
                value: share,
                constant: share,
                factor: 0.0,
                variable: None,
                is_held: variable == 1.0,
            });
        }
        let number = variable.abs() as usize;
        let own = (number >= 2).then(|| self.0.get(number - 1)).flatten();
        let own = own.ok_or_else(|| {
            format!("{code} asks for free variable {number}, which FVAR does not give")
        })?;
        let constant = if variable > 0.0 { 0.0 } else { -share };
        Ok(Coded {
            value: round(constant + share * own),
            constant,
            factor: share,
            variable: Some(number),
            is_held: false,
        })
    }
}

struct Atom {
    label: String,
    kind: String,
    xyz: [f64; 3],
    /// None for an atom that fills its site.
    occupancy: Option<f64>,
    u: Displacement,
    name: String,
    residue: Option<Residue>,
    part: i32,
    /// By the last part of the name of the parameter, as the file gives them.
    codes: Vec<(&'static str, Coded)>,
    /// The atom whose equivalent U this one has a multiple of.
    of_u: Option<(usize, f64)>,
    /// The atom whose shifts this one follows.
    rides_on: Option<usize>,
    /// The line of the AFIX that begins its rigid group.
    group: Option<usize>,
    line: usize,
}

#[derive(Clone, Debug, PartialEq)]
struct Residue {
    number: String,
    class: String,
}

enum Displacement {
    Isotropic(f64),
    /// U11 U22 U33 U23 U13 U12, as in a CIF.
    Tensor([f64; 6]),
}

impl Displacement {
    fn equivalent(&self, cell: &CellGeometry) -> f64 {
        match self {
            Self::Isotropic(u) => *u,
            Self::Tensor([u11, u22, u33, u23, u13, u12]) => {
                let tensor = [[u11, u12, u13], [u12, u22, u23], [u13, u23, u33]];
                let mut sum = 0.0;
                for (i, row) in tensor.iter().enumerate() {
                    for (j, u) in row.iter().enumerate() {
                        let own = cell.reciprocal_metric[i][i] * cell.reciprocal_metric[j][j];
                        sum += *u * own.sqrt() * cell.direct_metric[i][j];
                    }
                }
                sum / 3.0
            }
        }
    }
}

/// What the instructions before an atom say of it.
struct Setting {
    part: i32,
    of_part: Option<f64>,
    afix: i32,
    of_afix: Option<f64>,
    u_of_afix: Option<f64>,
    shift: [f64; 3],
    sign: f64,
    residue: Option<Residue>,
    near: f64,
}

struct Crystal {
    edges: [f64; 6],
    cell: CellGeometry,
    group: SpaceGroup,
    atoms: Vec<Atom>,
}

impl Crystal {
    fn cif(&self) -> String {
        cif_text(self)
    }

    fn product(&self, one: [f64; 3], other: [f64; 3]) -> f64 {
        let metric = self.cell.direct_metric;
        (0..3)
            .flat_map(|i| (0..3).map(move |j| one[i] * metric[i][j] * other[j]))
            .sum()
    }

    fn length(&self, by: [f64; 3]) -> f64 {
        self.product(by, by).max(0.0).sqrt()
    }

    fn cosine(&self, one: [f64; 3], other: [f64; 3]) -> f64 {
        self.product(one, other) / (self.length(one) * self.length(other))
    }

    /// The form that gives eᵀ·U·f of an image of an atom by the U of the atom itself, for the
    /// unit vectors e and f along two directions.
    fn form(&self, directions: [[f64; 3]; 2], rotation: &[[f64; 3]; 3]) -> [f64; 6] {
        let [e, f] = directions.map(|own| {
            let plane =
                (self.cell.direct_metric).map(|row| (0..3).map(|k| row[k] * own[k]).sum::<f64>());
            let length = self.length(own);
            [0, 1, 2].map(|i| {
                let turned: f64 = (0..3).map(|k| rotation[k][i] * plane[k]).sum();
                turned * self.cell.reciprocal_metric[i][i].sqrt() / length
            })
        });
        let mixed = |i: usize, j: usize| e[i] * f[j] + e[j] * f[i];
        [
            e[0] * f[0],
            e[1] * f[1],
            e[2] * f[2],
            mixed(1, 2),
            mixed(0, 2),
            mixed(0, 1),
        ]
    }

    /// Two directions at right angles to `off` and to each other.
    fn across(&self, off: [f64; 3]) -> [[f64; 3]; 2] {
        let mut frame = vec![off];
        while frame.len() < 3 {
            let rest = [0, 1, 2].map(|axis| {
                let mut own = [0.0; 3];
                own[axis] = self.cell.reciprocal_metric[axis][axis].sqrt();
                for given in &frame {
                    let part = self.product(own, *given) / self.product(*given, *given);
                    own = [0, 1, 2].map(|k| own[k] - part * given[k]);
                }
                own
            });
            let longest = |one: [f64; 3], own| {
                if self.length(own) > self.length(one) {
                    own
                } else {
                    one
                }
            };
            frame.push(rest.into_iter().fold([0.0; 3], longest));
        }
        [frame[1], frame[2]]
    }

    /// U11 U22 U33 U23 U13 U12 of a sphere of U = 1.
    fn sphere(&self) -> [f64; 6] {
        let metric = self.cell.reciprocal_metric;
        PAIRS.map(|(i, j)| metric[i][j] / (metric[i][i] * metric[j][j]).sqrt())
    }

    /// The atoms but hydrogen that are bonded to each, their images too.
    fn bonds(&self) -> Vec<Vec<Bonded>> {
        let radius = |atom: &Atom| covalent_radius(&atom.kind).unwrap_or(RADIUS);
        let mut all = Vec::new();
        for (i, one) in self.atoms.iter().enumerate() {
            let mut found: Vec<Bonded> = Vec::new();
            let others = self.atoms.iter().enumerate();
            for (j, other) in others.filter(|(_, other)| !one.is_hydrogen() && !other.is_hydrogen())
            {
                if !one.may_bond(other) {
                    continue;
                }
                let reach = radius(one) + radius(other) + LOOSE;
                for operation in self.group.operations() {
                    let is_same = operation == &SymmetryOperation::identity();
                    // The identity too brings an atom beyond the cell back into it.
                    let image = if is_same {
                        other.xyz
                    } else {
                        operation.apply_fractional(other.xyz)
                    };
                    let off = [0, 1, 2].map(|k| image[k] - one.xyz[k]);
                    let near = off.map(|x| x - x.round());
                    for step in 0..27 {
                        let step = [step % 3, step / 3 % 3, step / 9].map(|n| f64::from(n) - 1.0);
                        let off_now = [0, 1, 2].map(|k| near[k] + step[k]);
                        let is_moved =
                            !is_same || (0..3).any(|k| (off_now[k] - off[k]).abs() > 0.5);
                        let has_part = one.part != 0 && other.part != 0;
                        if (i == j && !is_moved)
                            || (is_moved && has_part && one.part.min(other.part) < 0)
                            || self.length(off_now) >= reach
                        {
                            continue;
                        }
                        let is_known = found.iter().any(|own| {
                            own.atom == j && (0..3).all(|k| (own.off[k] - off_now[k]).abs() < APART)
                        });
                        let is_itself = self.length(off_now) < APART;
                        if !is_known && !is_itself {
                            found.push(Bonded {
                                atom: j,
                                off: off_now,
                                rotation: operation.rotation().map(|row| row.map(f64::from)),
                            });
                        }
                    }
                }
            }
            all.push(found);
        }
        all
    }
}

struct Bonded {
    atom: usize,
    /// From the atom that it is bonded to.
    off: [f64; 3],
    /// Of the operation that makes this image.
    rotation: [[f64; 3]; 3],
}

impl Atom {
    fn is_hydrogen(&self) -> bool {
        matches!(self.kind.as_str(), "H" | "D")
    }

    fn may_bond(&self, other: &Self) -> bool {
        self.part == other.part || self.part == 0 || other.part == 0
    }
}

fn crystal(all: &[Instruction]) -> Result<Crystal, Issue> {
    let one = |keyword: &str| {
        let mut own = all.iter().filter(|own| own.keyword == keyword);
        match (own.next(), own.next()) {
            (Some(own), None) => Ok(own),
            (_, Some(second)) => Err(second.refuse("stands twice")),
            (None, _) => Err(Issue::new(1, keyword, "is missing")),
        }
    };
    let cell_line = one("CELL")?;
    let numbers = cell_line.numbers(1)?;
    let [_, a, b, c, alpha, beta, gamma] = numbers[..] else {
        return Err(cell_line.refuse("needs the wavelength, three lengths and three angles"));
    };
    let edges = [a, b, c, alpha, beta, gamma];
    let cell = UnitCell {
        a_angstrom: a,
        b_angstrom: b,
        c_angstrom: c,
        alpha_deg: alpha,
        beta_deg: beta,
        gamma_deg: gamma,
    };
    let cell = (cell.geometry()).map_err(|error| cell_line.refuse(error.to_string()))?;
    let group = group(one("LATT")?, all)?;
    let atoms = atoms(all, &cell, &group)?;
    Ok(Crystal {
        edges,
        cell,
        group,
        atoms,
    })
}

fn group(latt: &Instruction, all: &[Instruction]) -> Result<SpaceGroup, Issue> {
    let numbers = latt.numbers(1)?;
    let number = match numbers[..] {
        [] => 1.0,
        [number] => number,
        _ => return Err(latt.refuse("takes one number")),
    };
    let letters = ['P', 'I', 'R', 'F', 'A', 'B', 'C'];
    let lattice = (1..)
        .zip(letters)
        .find(|(own, _)| f64::from(*own) == number.abs());
    let (_, letter) = lattice.ok_or_else(|| latt.refuse(format!("no lattice {number}")))?;
    let engine = |error: EngineError| latt.refuse(error.to_string());
    let translations = centring(letter).map_err(engine)?;
    let lattice = space_group(&translations).map_err(engine)?;
    let mut expected = lattice.operations().len();
    let mut generators = translations;
    if number > 0.0 {
        generators.push(inversion().map_err(engine)?);
        expected *= 2;
    }
    let mut last = latt;
    let mut given = 1;
    for own in all.iter().filter(|own| own.keyword == "SYMM") {
        let operation = parse_operation(&own.words[1..].join(" "));
        let operation = operation.map_err(|error| own.refuse(error.to_string()))?;
        if operation != SymmetryOperation::identity() {
            generators.push(operation);
            given += 1;
        }
        last = own;
    }
    let group = space_group(&generators).map_err(|error| last.refuse(error.to_string()))?;
    let order = group.operations().len();
    if order != given * expected {
        return Err(last.refuse(format!(
            "LATT and SYMM list {} operations, the group they generate has {order}",
            given * expected
        )));
    }
    Ok(group)
}

/// The labels of `SFAC`, with a capital first letter only.
fn elements(all: &[Instruction]) -> Result<Vec<String>, Issue> {
    let mut found = Vec::new();
    for own in all.iter().filter(|own| own.keyword == "SFAC") {
        let words = &own.words[1..];
        let with_curve = words.get(1).is_some_and(|word| word.parse::<f64>().is_ok());
        if with_curve && own.numbers(2)?.len() != 14 {
            return Err(own.refuse("a scattering factor of its own needs 14 numbers"));
        }
        for word in &words[..if with_curve { 1 } else { words.len() }] {
            let word = word.trim_start_matches('$').to_ascii_lowercase();
            let mut letters = word.chars();
            let Some(first) = letters.next().filter(char::is_ascii_alphabetic) else {
                return Err(own.refuse(format!("{word:?} is not an element")));
            };
            found.push(first.to_ascii_uppercase().to_string() + letters.as_str());
        }
    }
    Ok(found)
}

fn atoms(all: &[Instruction], cell: &CellGeometry, group: &SpaceGroup) -> Result<Vec<Atom>, Issue> {
    let elements = elements(all)?;
    let mut variables = FreeVariables(Vec::new());
    for own in all.iter().filter(|own| own.keyword == "FVAR") {
        variables.0.extend(own.numbers(1)?);
    }
    let mut now = Setting {
        part: 0,
        of_part: None,
        afix: 0,
        of_afix: None,
        u_of_afix: None,
        shift: [0.0; 3],
        sign: 1.0,
        residue: None,
        near: NEAR,
    };
    let mut labels = BTreeSet::new();
    let mut found: Vec<Atom> = Vec::new();
    let mut before = None;
    let mut pivot = None;
    let mut rigid = None;
    for own in all {
        match own.keyword.as_str() {
            "CELL" | "LATT" | "SYMM" | "SFAC" | "FVAR" => {}
            "PART" => {
                let numbers = own.numbers(1)?;
                now.part = whole(own, numbers.first().copied())?;
                now.of_part = numbers.get(1).copied();
            }
            "AFIX" => {
                let numbers = own.numbers(1)?;
                now.afix = whole(own, numbers.first().copied())?;
                now.of_afix = numbers.get(2).copied();
                now.u_of_afix = numbers.get(3).copied();
                match now.afix.rem_euclid(10) {
                    6 | 9 => rigid = Some(own.line),
                    5 => {}
                    way if RIDING.contains(&way) => {}
                    _ => rigid = None,
                }
            }
            "MOVE" => {
                let numbers = own.numbers(1)?;
                let at = |i: usize, default: f64| numbers.get(i).copied().unwrap_or(default);
                now.shift = [at(0, 0.0), at(1, 0.0), at(2, 0.0)];
                now.sign = at(3, 1.0);
                if now.sign.abs() != 1.0 {
                    return Err(own.refuse("the sign is neither 1 nor -1"));
                }
            }
            "RESI" => {
                let number = own.words[1..].iter().find(|word| {
                    word.rsplit(':')
                        .next()
                        .is_some_and(|word| word.parse::<i32>().is_ok())
                });
                let number = number.ok_or_else(|| own.refuse("has no number"))?;
                let class = own.words[1..].iter().find(|word| *word != number);
                now.residue = (*number != "0").then(|| Residue {
                    number: number.replace(':', ""),
                    class: class.map_or_else(String::new, |own| own.to_ascii_uppercase()),
                });
            }
            "SPEC" => now.near = own.numbers(1)?.first().copied().unwrap_or(NEAR),
            "HFIX" => {
                return Err(own.refuse(
                    "hydrogen atoms are left to SHELXL: take the .res file that it writes",
                ));
            }
            "LAUE" => return Err(own.refuse("not supported")),
            keyword if is_known(keyword) => {}
            _ => {
                let mut atom = atom(own, &elements, &variables, &now, before)?;
                if atom.of_u.is_none() {
                    before = Some((found.len(), atom.u.equivalent(cell)));
                }
                atom.group = rigid;
                if RIDING.contains(&(now.afix % 10)) {
                    atom.rides_on = pivot;
                    atom.group = pivot.and_then(|on: usize| found[on].group);
                } else {
                    pivot = Some(found.len());
                }
                place(own, &mut atom, &now, cell, group)?;
                if labels.contains(&atom.label) && now.part != 0 {
                    let _ = write!(atom.label, "_p{}", now.part.abs());
                }
                if !labels.insert(atom.label.clone()) {
                    return Err(own.refuse(format!("a second atom {:?}", atom.label)));
                }
                found.push(atom);
            }
        }
    }
    if found.is_empty() {
        return Err(Issue::new(1, "atoms", "the file has none"));
    }
    Ok(found)
}

fn is_known(keyword: &str) -> bool {
    TAKEN.contains(&keyword) || LEFT.iter().any(|(_, own)| own.contains(&keyword))
}

fn whole(own: &Instruction, number: Option<f64>) -> Result<i32, Issue> {
    let number = number.ok_or_else(|| own.refuse("has no number"))?;
    let is_whole = number.fract() == 0.0 && number.abs() < 1.0e6;
    is_whole
        .then_some(number as i32)
        .ok_or_else(|| own.refuse(format!("{number} is no whole number")))
}

/// The atom as it is written, its occupancy still divided by the multiplicity of the site.
fn atom(
    own: &Instruction,
    elements: &[String],
    variables: &FreeVariables,
    now: &Setting,
    before: Option<(usize, f64)>,
) -> Result<Atom, Issue> {
    let name = own.words[0];
    let kind = own.words.get(1).and_then(|word| word.parse::<usize>().ok());
    let (Some(kind), true) = (kind, name.len() <= 4) else {
        return Err(own.refuse("not an instruction that is known, and no atom"));
    };
    let element = kind.checked_sub(1).and_then(|kind| elements.get(kind));
    let element = element.ok_or_else(|| own.refuse(format!("SFAC has no element {kind}")))?;
    let value = |code: f64| variables.read(code).map_err(|error| own.refuse(error));
    let numbers = own.numbers(2)?;
    let (&[x, y, z], rest) = numbers
        .split_first_chunk()
        .ok_or_else(|| own.refuse("needs x, y and z"))?;
    if now.afix != 0 && [x, y, z] == [0.0; 3] {
        return Err(
            own.refuse("AFIX leaves its place to SHELXL: take the .res file that it writes")
        );
    }
    let mut codes = Vec::new();
    let mut xyz = [x, y, z];
    for ((x, shift), axis) in xyz.iter_mut().zip(now.shift).zip(["x", "y", "z"]) {
        let own = value(*x)?.moved(shift, now.sign);
        codes.push((axis, own));
        *x = own.value;
    }
    let share = now.of_part.or(now.of_afix).or(rest.first().copied());
    let mut of_u = None;
    let u = match rest.get(1..).unwrap_or(&[]) {
        &[u11, u22, u33, u23, u13, u12] => {
            let given = [u11, u22, u33, u23, u13, u12];
            let mut tensor = [0.0; 6];
            for ((u, code), component) in tensor.iter_mut().zip(given).zip(COMPONENTS) {
                let own = value(code)?;
                codes.push((component, own));
                *u = own.value;
            }
            Displacement::Tensor(tensor)
        }
        single @ ([] | [_]) => {
            let code = now
                .u_of_afix
                .or(single.first().copied())
                .unwrap_or(WITHOUT_U);
            if code > -5.0 && code < -0.5 {
                let (parent, before) = before.ok_or_else(|| {
                    own.refuse(format!(
                        "U {code} is a multiple of that of an atom before, and there is none"
                    ))
                })?;
                of_u = Some((parent, -code));
                Displacement::Isotropic(-code * before)
            } else {
                let own = value(code)?;
                codes.push(("uiso", own));
                Displacement::Isotropic(own.value)
            }
        }
        _ => return Err(own.refuse("has neither one U nor six")),
    };
    let label = match &now.residue {
        Some(residue) => format!("{name}_{}", residue.number),
        None => name.to_owned(),
    };
    let occupancy = share.map(value).transpose()?;
    codes.extend(occupancy.map(|own| ("occ", own)));
    Ok(Atom {
        label,
        kind: element.clone(),
        xyz,
        occupancy: occupancy.map(|own| own.value),
        u,
        name: name.to_ascii_uppercase(),
        residue: now.residue.clone(),
        part: now.part,
        codes,
        of_u,
        rides_on: None,
        group: None,
        line: own.line,
    })
}

/// Puts an atom near a special position onto it and makes its occupancy that of the site.
fn place(
    own: &Instruction,
    atom: &mut Atom,
    now: &Setting,
    cell: &CellGeometry,
    group: &SpaceGroup,
) -> Result<(), Issue> {
    let nearest = |operation: &SymmetryOperation, xyz: [f64; 3]| {
        let mut image = operation.apply_fractional(xyz);
        for (image, x) in image.iter_mut().zip(xyz) {
            *image -= (*image - x).round();
        }
        image
    };
    let is_same = |image: [f64; 3], xyz: [f64; 3]| {
        image
            .iter()
            .zip(xyz)
            .all(|(image, x)| (image - x).abs() <= APART)
    };
    let length = |by: [f64; 3]| {
        let mut square = 0.0;
        for (i, row) in cell.direct_metric.iter().enumerate() {
            for (j, metric) in row.iter().enumerate() {
                square += by[i] * by[j] * metric;
            }
        }
        square.max(0.0).sqrt()
    };
    let operations = group.operations();
    let count = if now.part < 0 {
        operations
            .iter()
            .filter(|one| is_same(nearest(one, atom.xyz), atom.xyz))
            .count()
    } else {
        let distance = |image: [f64; 3]| length([0, 1, 2].map(|i| image[i] - atom.xyz[i]));
        let near: Vec<_> = (operations.iter())
            .filter(|one| distance(nearest(one, atom.xyz)) <= now.near)
            .collect();
        let mut mean = [0.0; 3];
        for one in &near {
            for (mean, x) in mean.iter_mut().zip(nearest(one, atom.xyz)) {
                *mean += x / near.len() as f64;
            }
        }
        if near.iter().any(|one| !is_same(nearest(one, mean), mean)) {
            return Err(own.refuse(format!(
                "within {} Å of special positions that are not one: SPEC sets the distance",
                now.near
            )));
        }
        if near.len() > 1 {
            atom.xyz = mean;
        }
        near.len()
    };
    let count = count as f64;
    let occupancy = atom.occupancy.map(|share| share * count);
    for (_, code) in atom.codes.iter_mut().filter(|own| own.0 == "occ") {
        *code = code.moved(0.0, count);
    }
    // Shares such as 1/3 are written with five decimals.
    atom.occupancy = occupancy.filter(|own| (own - 1.0).abs() > 1.0e-5 * count);
    match atom.occupancy {
        Some(own_share) if own_share < 0.0 => {
            Err(own.refuse(format!("its occupancy is {own_share}")))
        }
        _ => Ok(()),
    }
}

/// `constant + Σ factor × parameter`
struct Linear {
    constant: f64,
    terms: Vec<(f64, String)>,
}

impl Linear {
    fn same(name: String) -> Self {
        Self {
            constant: 0.0,
            terms: vec![(1.0, name)],
        }
    }

    fn sources(&self) -> impl Iterator<Item = &str> {
        self.terms.iter().map(|(_, name)| name.as_str())
    }

    fn formula(&self) -> Result<Formula, EngineError> {
        let mut text = match self.constant.abs() < 1.0e-9 {
            true => String::new(),
            false => rounded(self.constant),
        };
        for (factor, name) in &self.terms {
            let sign = match (*factor < 0.0, text.is_empty()) {
                (true, true) => "-",
                (true, false) => " - ",
                (false, true) => "",
                (false, false) => " + ",
            };
            text += sign;
            if (factor.abs() - 1.0).abs() > 1.0e-9 {
                let _ = write!(text, "{} * ", rounded(factor.abs()));
            }
            let _ = write!(text, "{{{name}}}");
        }
        Formula::parse(&text)
    }
}

fn rounded(value: f64) -> String {
    format!("{}", (value * 1.0e9).round() / 1.0e9)
}

/// What this project does not hold as the instruction does.
fn afix(own: &Instruction) -> Option<&'static str> {
    let number = own.numbers(1).ok().and_then(|own| own.first().copied());
    Some(match number.map_or(0, |own| own as i32).rem_euclid(10) {
        1 => "what it holds is free to be refined here",
        2 => "the occupancy and U that it holds are free to be refined here",
        4 | 8 => "the distance to the hydrogen atoms is kept, not refined",
        7 => "the angle by which the group turns is kept, not refined",
        _ => return None,
    })
}

/// The atoms of an instruction, or why they are not known.
type Named = Result<Vec<(usize, Image)>, String>;

/// What the instructions say of several atoms together.
struct Links<'a> {
    phase: &'a str,
    crystal: &'a Crystal,
    /// By atom: the axes and the tensor components that are parameters, with what each moves.
    axes: Vec<Vec<(usize, [f64; 3])>>,
    components: Vec<Vec<(usize, [f64; 6])>>,
    ties: BTreeMap<String, Linear>,
    /// By free variable: the parameter that stands for it, and that as a function of it.
    carriers: BTreeMap<usize, (String, Coded)>,
    restraints: Vec<Restraint>,
    bodies: Vec<Body>,
    notes: Vec<String>,
}

impl<'a> Links<'a> {
    fn new(phase: &'a str, crystal: &'a Crystal) -> Self {
        let group = &crystal.group;
        let axes = crystal.atoms.iter().map(|atom| {
            let model = SiteCoordinateModel::new(group, atom.xyz, APART);
            model.map_or_else(|_| Vec::new(), |model| directions(model.basis()))
        });
        let components = crystal.atoms.iter().map(|atom| match atom.u {
            Displacement::Isotropic(_) => Vec::new(),
            Displacement::Tensor(_) => tensors(group, atom.xyz),
        });
        Self {
            phase,
            crystal,
            axes: axes.collect(),
            components: components.collect(),
            ties: BTreeMap::new(),
            carriers: BTreeMap::new(),
            restraints: Vec::new(),
            bodies: Vec::new(),
            notes: Vec::new(),
        }
    }

    fn parameter(&self, atom: usize, field: &str) -> String {
        format!("{}/{}/{field}", self.phase, self.crystal.atoms[atom].label)
    }

    fn has(&self, atom: usize, field: &str) -> bool {
        match field {
            "x" | "y" | "z" => (self.axes[atom].iter()).any(|(axis, _)| AXES[*axis] == field),
            "uiso" | "occ" => true,
            _ => (self.components[atom].iter()).any(|(own, _)| COMPONENTS[*own] == field),
        }
    }

    fn note(&mut self, own: &Instruction, reason: impl std::fmt::Display) {
        let note = format!("line {}: {}: {reason}", own.line, own.words.join(" "));
        self.notes.push(note);
    }

    /// Unless `name` is tied already or `to` is calculated from it.
    fn tie(&mut self, name: String, to: Linear) {
        let mut open: Vec<&str> = to.sources().collect();
        while let Some(source) = open.pop() {
            if source == name {
                return;
            }
            open.extend(self.ties.get(source).into_iter().flat_map(Linear::sources));
        }
        self.ties.entry(name).or_insert(to);
    }

    fn constraints(&mut self, all: &[Instruction], phase: &Phase) -> Result<(), Refusal> {
        let mut held: BTreeMap<_, Vec<usize>> = BTreeMap::new();
        for own in all {
            match own.keyword.as_str() {
                "EXYZ" | "EADP" => self.equal(own, all),
                "AFIX" => {
                    if let Some(reason) = afix(own) {
                        let text = own.words.join(" ").to_ascii_uppercase();
                        held.entry((text, reason)).or_default().push(own.line);
                    }
                }
                _ => {}
            }
        }
        for ((text, reason), lines) in held {
            let note = format!("{}: {reason}", at_lines(&text, &lines));
            self.notes.push(note);
        }
        for own in all.iter().filter(|own| own.keyword == "AFIX") {
            self.rigid(own, phase)?;
        }
        for atom in 0..self.crystal.atoms.len() {
            self.ride(atom);
            self.multiple(atom);
        }
        self.variables();
        self.held();
        Ok(())
    }

    /// AFIX with 6 or 9 at the end: the atoms of the group, which turns about the first.
    fn rigid(&mut self, own: &Instruction, phase: &Phase) -> Result<(), Refusal> {
        let crystal = self.crystal;
        let atoms: Vec<usize> = (0..crystal.atoms.len())
            .filter(|atom| crystal.atoms[*atom].group == Some(own.line))
            .collect();
        let Some(&pivot) = atoms.first() else {
            return Ok(());
        };
        let follows = atoms.iter().any(|atom| {
            let names = AXES.map(|axis| self.parameter(*atom, axis));
            let is_named = |name: &str| names.iter().any(|own| own == name);
            let codes = &crystal.atoms[*atom].codes;
            (codes.iter()).any(|(field, code)| AXES.contains(field) && code.variable.is_some())
                || (self.ties.iter()).any(|(name, to)| is_named(name) || to.sources().any(is_named))
        });
        if follows {
            self.note(
                own,
                "the group is not rigid here: a coordinate of it is tied",
            );
            return Ok(());
        }
        let labels: Vec<&str> = (atoms.iter())
            .map(|atom| crystal.atoms[*atom].label.as_str())
            .collect();
        let own_letter = |c: char| if c.is_ascii_alphanumeric() { c } else { '_' };
        let name: String = labels[0].chars().map(own_letter).collect();
        let name = format!("{name}_group");
        let centre = crystal.atoms[pivot].xyz;
        let off = |atom: usize| [0, 1, 2].map(|i| crystal.atoms[atom].xyz[i] - centre[i]);
        // Near θ = 0 the other two angles turn the group alike.
        let mut best: Option<(f64, Body)> = None;
        for &along in &atoms[1..] {
            for &beside in &atoms[1..] {
                let axes = [along, beside].map(|atom| crystal.atoms[atom].label.as_str());
                let Ok(body) = Body::from_atoms(&name, phase, &labels, centre, axes) else {
                    continue;
                };
                let cosine = crystal.cosine(off(along), off(beside));
                let score = body.angles[0].to_radians().sin().abs() * (1.0 - cosine * cosine);
                if best
                    .as_ref()
                    .is_none_or(|(least, _)| score > least + 1.0e-6)
                {
                    best = Some((score, body));
                }
            }
        }
        let Some((_, mut body)) = best else {
            self.note(
                own,
                "the group is not rigid here: its atoms are on one line",
            );
            return Ok(());
        };
        let is_scaled = own.numbers(1)?.first().is_some_and(|own| own % 10.0 == 9.0);
        if is_scaled {
            body.internal = body.internal.spherical()?;
        }
        if let Err(error) = body.parameters(std::slice::from_ref(phase)) {
            self.note(own, format!("the group is not rigid here: {error}"));
            return Ok(());
        }
        if is_scaled {
            let radius = |atom: usize| {
                let label = crystal.atoms[atom].label.replace('/', "_");
                format!("{}/{name}/{label}/distance", self.phase)
            };
            let first = atoms[1];
            let ties: Vec<_> = (atoms[2..].iter())
                .map(|atom| {
                    let factor = crystal.length(off(*atom)) / crystal.length(off(first));
                    let to = Linear {
                        constant: 0.0,
                        terms: vec![(factor, radius(first))],
                    };
                    (radius(*atom), to)
                })
                .collect();
            self.ties.extend(ties);
        }
        self.bodies.push(body);
        Ok(())
    }

    /// `EXYZ`, `EADP`: the atoms after the first take its values.
    fn equal(&mut self, own: &Instruction, all: &[Instruction]) {
        for (_, atoms) in self.named(own, &own.words[1..], all) {
            let atoms: Vec<usize> = match atoms {
                Ok(atoms) => atoms.into_iter().map(|own| own.0).collect(),
                Err(reason) => {
                    self.note(own, format!("not taken over, {reason}"));
                    continue;
                }
            };
            let Some((&first, others)) = atoms.split_first() else {
                continue;
            };
            let fields = |links: &Self, atom: usize| -> Vec<&'static str> {
                let axes = || links.axes[atom].iter().map(|(axis, _)| AXES[*axis]);
                let components = || links.components[atom].iter().map(|(k, _)| COMPONENTS[*k]);
                match (own.keyword.as_str(), &links.crystal.atoms[atom].u) {
                    ("EXYZ", _) => axes().collect(),
                    (_, Displacement::Isotropic(_)) => vec!["uiso"],
                    _ => components().collect(),
                }
            };
            let wanted = fields(self, first);
            for &other in others {
                let label = &self.crystal.atoms[other].label;
                if fields(self, other) != wanted {
                    let reason = format!("{label} has other parameters than the first atom");
                    self.note(own, format!("not taken over, {reason}"));
                    continue;
                }
                for field in &wanted {
                    let to = Linear::same(self.parameter(first, field));
                    self.tie(self.parameter(other, field), to);
                }
            }
        }
    }

    fn ride(&mut self, atom: usize) {
        let Some(on) = self.crystal.atoms[atom].rides_on else {
            return;
        };
        let label = &self.crystal.atoms[atom].label;
        if (self.bodies.iter()).any(|body| body.atoms.iter().flatten().any(|own| own == label)) {
            return;
        }
        let (own, other) = (self.crystal.atoms[atom].xyz, self.crystal.atoms[on].xyz);
        let own_axes: Vec<usize> = self.axes[atom].iter().map(|own| own.0).collect();
        for axis in own_axes {
            let mut to = Linear {
                constant: own[axis],
                terms: Vec::new(),
            };
            for (free, direction) in &self.axes[on] {
                if direction[axis] != 0.0 {
                    to.constant -= direction[axis] * other[*free];
                    let name = self.parameter(on, AXES[*free]);
                    to.terms.push((direction[axis], name));
                }
            }
            if !to.terms.is_empty() {
                self.tie(self.parameter(atom, AXES[axis]), to);
            }
        }
    }

    fn multiple(&mut self, atom: usize) {
        let Some((of, factor)) = self.crystal.atoms[atom].of_u else {
            return;
        };
        let terms = match self.crystal.atoms[of].u {
            Displacement::Isotropic(_) => vec![(factor, self.parameter(of, "uiso"))],
            Displacement::Tensor(_) => {
                let own = self.components[of].iter().map(|(free, direction)| {
                    let share = Displacement::Tensor(*direction).equivalent(&self.crystal.cell);
                    (factor * share, self.parameter(of, COMPONENTS[*free]))
                });
                own.filter(|(factor, _)| factor.abs() > 1.0e-9).collect()
            }
        };
        let to = Linear {
            constant: 0.0,
            terms,
        };
        self.tie(self.parameter(atom, "uiso"), to);
    }

    /// The first parameter with a free variable stands for it, the others follow.
    fn variables(&mut self) {
        let crystal = self.crystal;
        for (i, atom) in crystal.atoms.iter().enumerate() {
            for (field, code) in &atom.codes {
                let (Some(variable), true) = (code.variable, self.has(i, field)) else {
                    continue;
                };
                let name = self.parameter(i, field);
                if self.ties.contains_key(&name) || code.factor == 0.0 {
                    continue;
                }
                let Some((carrier, of)) = self.carriers.get(&variable) else {
                    self.carriers.insert(variable, (name, *code));
                    continue;
                };
                let factor = code.factor / of.factor;
                let to = Linear {
                    constant: code.constant - of.constant * factor,
                    terms: vec![(factor, carrier.clone())],
                };
                self.tie(name, to);
            }
        }
    }

    /// Coordinates and displacements that the file holds although symmetry leaves them free.
    fn held(&mut self) {
        let mut held = Vec::new();
        for (i, atom) in self.crystal.atoms.iter().enumerate() {
            let own = atom.codes.iter().filter(|(field, code)| {
                code.is_held
                    && *field != "occ"
                    && self.has(i, field)
                    && !self.ties.contains_key(&self.parameter(i, field))
            });
            held.extend(own.map(|(field, _)| format!("{}/{field}", atom.label)));
        }
        if !held.is_empty() {
            let held = held.join(", ");
            self.notes
                .push(format!("the file holds {held}: keep them fixed here"));
        }
    }

    fn restraints(&mut self, all: &[Instruction]) -> Result<(), Issue> {
        let (mut sigma, mut along, mut similar) = (0.02, 0.01, 0.04);
        let mut equal = Equal::default();
        for own in all {
            match own.keyword.as_str() {
                "DEFS" => {
                    let given = own.numbers(1)?;
                    for (at, own) in [(0, &mut sigma), (2, &mut along), (3, &mut similar)] {
                        *own = given.get(at).copied().unwrap_or(*own);
                    }
                }
                "DELU" => self.rigid_bonds(own, all, along, false)?,
                "RIGU" => self.rigid_bonds(own, all, 0.004, true)?,
                "ISOR" => self.round(own, all)?,
                "SIMU" => self.similar(own, all, similar)?,
                "DFIX" => self.distances(own, all, sigma)?,
                "DANG" => self.distances(own, all, 2.0 * sigma)?,
                "SADI" => self.equal_distances(own, all, sigma, &mut equal)?,
                "SAME" => self.same_shapes(own, all, sigma, &mut equal)?,
                "SUMP" => self.sum(own)?,
                _ => {}
            }
        }
        for (atoms, sigma) in equal.pairs() {
            self.restraints.push(Restraint {
                quantity: Quantity::Difference {
                    phase: self.phase.to_owned(),
                    atoms,
                },
                target: 0.0,
                sigma,
            });
        }
        let (ties, restraints) = (self.ties.len(), self.restraints.len());
        let names: Vec<&str> = self.bodies.iter().map(|body| body.name.as_str()).collect();
        if ties + restraints + names.len() > 0 {
            let mut own =
                format!("taken over: {ties} ties between parameters, {restraints} restraints");
            if !names.is_empty() {
                let _ = write!(own, ", the rigid bodies {}", names.join(", "));
            }
            self.notes.insert(0, own);
        }
        Ok(())
    }

    fn distances(
        &mut self,
        own: &Instruction,
        all: &[Instruction],
        sigma: f64,
    ) -> Result<(), Issue> {
        // Real files have the numbers behind the atoms as well.
        let (numbers, atoms) = own.numbers_and_names();
        let (target, sigma) = match numbers[..] {
            [target] => (target, sigma),
            [target, sigma] => (target, sigma),
            _ => return Err(own.refuse("needs a distance and at most one deviation")),
        };
        if target <= 0.0 {
            self.note(own, "not taken over, it only keeps atoms apart");
            return Ok(());
        }
        if target > 5.0 {
            self.note(own, "not taken over, the distance is a free variable");
            return Ok(());
        }
        if sigma <= 0.0 {
            return Err(own.refuse(format!("a standard deviation of {sigma}")));
        }
        for (is_one_of_many, atoms) in self.named(own, &atoms, all) {
            let atoms = match atoms {
                Ok(atoms) if atoms.len() % 2 == 0 && !atoms.is_empty() => atoms,
                Ok(_) => return Err(own.refuse("does not name pairs of atoms")),
                Err(_) if is_one_of_many => continue,
                Err(reason) => {
                    self.note(own, format!("not taken over, {reason}"));
                    continue;
                }
            };
            for [one, other] in atoms.as_chunks().0 {
                self.restraints.push(Restraint {
                    quantity: Quantity::Distance {
                        phase: self.phase.to_owned(),
                        atoms: [one.1.clone(), other.1.clone()],
                    },
                    target,
                    sigma,
                });
            }
        }
        Ok(())
    }

    fn equal_distances(
        &mut self,
        own: &Instruction,
        all: &[Instruction],
        sigma: f64,
        equal: &mut Equal,
    ) -> Result<(), Issue> {
        let (numbers, names) = own.numbers_and_names();
        let sigma = match numbers[..] {
            [] => sigma,
            [sigma] => sigma,
            _ => return Err(own.refuse("needs at most one deviation")),
        };
        if sigma <= 0.0 {
            return Err(own.refuse(format!("a standard deviation of {sigma}")));
        }
        if names.is_empty() {
            self.note(own, "not taken over, it names no atoms");
            return Ok(());
        }
        for (is_one_of_many, atoms) in self.named(own, &names, all) {
            let atoms = match atoms {
                Ok(atoms) if atoms.len() % 2 == 0 => atoms,
                Ok(_) => return Err(own.refuse("does not name pairs of atoms")),
                Err(_) if is_one_of_many => continue,
                Err(reason) => {
                    self.note(own, format!("not taken over, {reason}"));
                    continue;
                }
            };
            let mut pairs = (atoms.as_chunks().0.iter())
                .map(|[one, other]: &[(usize, Image); 2]| [one.1.clone(), other.1.clone()]);
            let Some(first) = pairs.next() else { continue };
            for pair in pairs {
                equal.link(first.clone(), pair, sigma);
            }
        }
        Ok(())
    }

    /// `SAME`: the bonds between the atoms that it names, and the distances between two bonded to
    /// the same one, are those between the atoms that follow it. With the name of a residue they are
    /// those between the atoms of each such residue, in the order of the file.
    fn same_shapes(
        &mut self,
        own: &Instruction,
        all: &[Instruction],
        sigma: f64,
        equal: &mut Equal,
    ) -> Result<(), Issue> {
        let (numbers, names) = own.numbers_and_names();
        let near = numbers.first().copied().unwrap_or(sigma);
        let far = numbers.get(1).copied().unwrap_or(2.0 * sigma);
        if numbers.len() > 2 || near < 0.0 || far < 0.0 {
            return Err(own.refuse("needs at most two deviations, none below 0"));
        }
        if names.is_empty() {
            self.note(own, "not taken over, it names no atoms");
            return Ok(());
        }
        let crystal = self.crystal;
        let heavy = |atom: &usize| !crystal.atoms[*atom].is_hydrogen();
        let mut lists = self.lists(own, &names, all);
        for list in &mut lists {
            list.retain(heavy);
        }
        let Some(first) = lists.first().cloned() else {
            return Ok(());
        };
        let suffix = own.words[0].split_once('_').map(|own| own.1);
        let followers = if suffix.is_some_and(|own| own.parse::<u32>().is_err()) {
            for list in &mut lists {
                list.sort_unstable();
            }
            lists
        } else {
            let after = |atom: &usize| crystal.atoms[*atom].line > own.line;
            let atoms = (0..crystal.atoms.len()).filter(after).filter(heavy);
            vec![atoms.take(first.len()).collect()]
        };
        if followers.iter().any(|list| list.len() != first.len()) {
            self.note(own, "not taken over, it has not as many atoms to compare");
            return Ok(());
        }
        let bonds = crystal.bonds();
        // Bonds to images by symmetry have no counterpart among the atoms of the other list.
        let is_bonded = |one: usize, other: usize| {
            bonds[one].iter().any(|own| {
                let apart = |k: usize| crystal.atoms[other].xyz[k] - crystal.atoms[one].xyz[k];
                own.atom == other && (0..3).all(|k| (own.off[k] - apart(k)).abs() < APART)
            })
        };
        for (i, &one) in first.iter().enumerate() {
            for (j, &other) in first.iter().enumerate().skip(i + 1) {
                let is_shared = |atom: &usize| is_bonded(*atom, one) && is_bonded(*atom, other);
                let sigma = if is_bonded(one, other) {
                    near
                } else if first.iter().any(is_shared) {
                    far
                } else {
                    continue;
                };
                if sigma == 0.0 {
                    continue;
                }
                let ends =
                    |list: &[usize]| [i, j].map(|k| Image::new(&crystal.atoms[list[k]].label));
                for list in &followers {
                    equal.link(ends(&first), ends(list), sigma);
                }
            }
        }
        Ok(())
    }

    /// By the restraint: the atoms that it names, or all but hydrogen.
    fn lists(&mut self, own: &Instruction, names: &[&str], all: &[Instruction]) -> Vec<Vec<usize>> {
        let mut lists = Vec::new();
        for (is_one_of_many, atoms) in self.named(own, names, all) {
            let atoms = atoms.and_then(|atoms| {
                let label = |atom: usize| &self.crystal.atoms[atom].label;
                let mut list = Vec::new();
                for (atom, image) in atoms {
                    if image != Image::new(label(atom)) {
                        return Err(format!("{} is asked for by symmetry", label(atom)));
                    }
                    if !list.contains(&atom) {
                        list.push(atom);
                    }
                }
                Ok(list)
            });
            match atoms {
                Ok(list) => lists.push(list),
                Err(_) if is_one_of_many => {}
                Err(reason) => self.note(own, format!("not taken over, {reason}")),
            }
        }
        if names.is_empty() {
            return vec![lists.concat()];
        }
        lists
    }

    /// Σ form · U of an atom.
    fn displacement(&self, atom: usize, form: [f64; 6]) -> Vec<(f64, String)> {
        let along = |u: &[f64; 6]| form.iter().zip(u).map(|(form, u)| form * u).sum::<f64>();
        match self.crystal.atoms[atom].u {
            Displacement::Isotropic(_) => {
                vec![(along(&self.crystal.sphere()), self.parameter(atom, "uiso"))]
            }
            Displacement::Tensor(_) => (self.components[atom].iter())
                .map(|(free, u)| (along(u), self.parameter(atom, COMPONENTS[*free])))
                .collect(),
        }
    }

    /// The difference of two of them, unless it is zero by symmetry or by the ties.
    fn difference(&self, [one, other]: [Vec<(f64, String)>; 2]) -> Option<Quantity> {
        let mut sum: BTreeMap<String, f64> = BTreeMap::new();
        let other = other.into_iter().map(|(factor, name)| (-factor, name));
        for (factor, name) in one.into_iter().chain(other) {
            *sum.entry(name).or_default() += factor;
        }
        sum.retain(|_, factor| factor.abs() > 1.0e-6);
        let mut open: Vec<(f64, &str)> = sum.iter().map(|own| (*own.1, own.0.as_str())).collect();
        let mut free: BTreeMap<&str, f64> = BTreeMap::new();
        while let Some((factor, name)) = open.pop() {
            match self.ties.get(name) {
                Some(to) => {
                    open.extend(to.terms.iter().map(|own| (factor * own.0, own.1.as_str())))
                }
                None => *free.entry(name).or_default() += factor,
            }
        }
        if free.values().all(|factor| factor.abs() < 1.0e-6) {
            return None;
        }
        // A bond between two images of an atom comes from both its ends.
        let sign = (sum.values().next()).map_or(1.0, |first| first.signum());
        let round = |factor: f64| (sign * factor * 1.0e6).round() / 1.0e6;
        let terms = sum.into_iter().map(|own| (round(own.1), own.0));
        Some(Quantity::Sum(terms.collect()))
    }

    fn alike(&mut self, sides: [Vec<(f64, String)>; 2], sigma: f64) {
        let Some(quantity) = self.difference(sides) else {
            return;
        };
        let restraint = Restraint {
            quantity,
            target: 0.0,
            sigma,
        };
        if !self.restraints.contains(&restraint) {
            self.restraints.push(restraint);
        }
    }

    /// `ISOR`: every component as in the sphere of the same equivalent U.
    fn round(&mut self, own: &Instruction, all: &[Instruction]) -> Result<(), Issue> {
        let (numbers, names) = own.numbers_and_names();
        let inside = numbers.first().copied().unwrap_or(0.1);
        let at_end = numbers.get(1).copied().unwrap_or(2.0 * inside);
        if inside < 0.0 || at_end < 0.0 {
            return Err(own.refuse("a standard deviation below 0"));
        }
        let crystal = self.crystal;
        let bonds = crystal.bonds();
        let sphere = crystal.sphere();
        let equivalent = [0, 1, 2, 3, 4, 5].map(|own| {
            let mut unit = [0.0; 6];
            unit[own] = 1.0;
            Displacement::Tensor(unit).equivalent(&crystal.cell)
        });
        for atom in self.lists(own, &names, all).into_iter().flatten() {
            let sigma = if bonds[atom].len() < 2 {
                at_end
            } else {
                inside
            };
            if sigma == 0.0 {
                continue;
            }
            for component in 0..6 {
                let mut form = equivalent.map(|own| -sphere[component] * own);
                form[component] += 1.0;
                self.alike([self.displacement(atom, form), Vec::new()], sigma);
            }
        }
        Ok(())
    }

    /// `SIMU`: the components of atoms near each other.
    fn similar(&mut self, own: &Instruction, all: &[Instruction], sigma: f64) -> Result<(), Issue> {
        let (numbers, names) = own.numbers_and_names();
        let inside = numbers.first().copied().unwrap_or(sigma);
        let at_end = numbers.get(1).copied().unwrap_or(2.0 * inside);
        let reach = numbers.get(2).copied().unwrap_or(2.0);
        if inside < 0.0 || at_end < 0.0 {
            return Err(own.refuse("a standard deviation below 0"));
        }
        let crystal = self.crystal;
        let bonds = crystal.bonds();
        for atoms in self.lists(own, &names, all) {
            for (i, &one) in atoms.iter().enumerate() {
                for &other in &atoms[i + 1..] {
                    let places = [one, other].map(|atom| crystal.atoms[atom].xyz);
                    let off = [0, 1, 2].map(|k| places[1][k] - places[0][k]);
                    let is_end = [one, other].iter().any(|atom| bonds[*atom].len() < 2);
                    let sigma = if is_end { at_end } else { inside };
                    if crystal.length(off) >= reach || sigma == 0.0 {
                        continue;
                    }
                    let is_round =
                        |atom: usize| matches!(crystal.atoms[atom].u, Displacement::Isotropic(_));
                    let count = if is_round(one) && is_round(other) {
                        1
                    } else {
                        6
                    };
                    for component in 0..count {
                        let mut form = [0.0; 6];
                        form[component] = 1.0;
                        self.alike(
                            [one, other].map(|atom| self.displacement(atom, form)),
                            sigma,
                        );
                    }
                }
            }
        }
        Ok(())
    }

    /// `DELU`: the mean squares of the displacements along bonds, and along the lines between
    /// atoms bonded to the same one. The directions stay as they are in the file.
    /// `RIGU` is `across` too: with z along such a line, U13 and U23 are to be equal as U33 is
    /// (Thorn, Dittrich and Sheldrick 2012, Acta Cryst. A68, 448).
    fn rigid_bonds(
        &mut self,
        own: &Instruction,
        all: &[Instruction],
        sigma: f64,
        across: bool,
    ) -> Result<(), Issue> {
        let (numbers, names) = own.numbers_and_names();
        let near = numbers.first().copied().unwrap_or(sigma);
        let far = numbers.get(1).copied().unwrap_or(near);
        if near < 0.0 || far < 0.0 {
            return Err(own.refuse("a standard deviation below 0"));
        }
        let crystal = self.crystal;
        let bonds = crystal.bonds();
        let is_tensor = |atom: usize| matches!(crystal.atoms[atom].u, Displacement::Tensor(_));
        let unmoved = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        for atoms in self.lists(own, &names, all) {
            let mut pairs = Vec::new();
            for &centre in &atoms {
                let around = bonds[centre].iter().filter(|own| atoms.contains(&own.atom));
                let around: Vec<&Bonded> = around.collect();
                for (i, one) in around.iter().enumerate() {
                    if centre <= one.atom {
                        pairs.push((near, one.off, [(centre, unmoved), (one.atom, one.rotation)]));
                    }
                    for other in &around[i + 1..] {
                        if crystal.atoms[one.atom].may_bond(&crystal.atoms[other.atom]) {
                            let off = [0, 1, 2].map(|k| other.off[k] - one.off[k]);
                            let ends = [(one.atom, one.rotation), (other.atom, other.rotation)];
                            pairs.push((far, off, ends));
                        }
                    }
                }
            }
            pairs
                .retain(|(sigma, _, ends)| *sigma > 0.0 && ends.iter().all(|end| is_tensor(end.0)));
            let mut taken = Vec::new();
            for (sigma, off, ends) in pairs {
                let sides = |to| {
                    ends.map(|(atom, rotation)| {
                        self.displacement(atom, crystal.form([off, to], &rotation))
                    })
                };
                let mut wanted = vec![sides(off)];
                if across {
                    // Seen from its other end the same line has other axes across it.
                    let along = self.difference(wanted[0].clone());
                    if along.is_some() && taken.contains(&along) {
                        continue;
                    }
                    taken.push(along);
                    wanted.extend(crystal.across(off).map(sides));
                }
                for sides in wanted {
                    self.alike(sides, sigma);
                }
            }
        }
        Ok(())
    }

    /// `SUMP c σ c₁ m₁ c₂ m₂ …`: Σ cᵢ·fv(mᵢ) = c
    fn sum(&mut self, own: &Instruction) -> Result<(), Issue> {
        let numbers = own.numbers(1)?;
        let (Some((&[mut target, sigma], parts)), true) =
            (numbers.split_first_chunk(), numbers.len() % 2 == 0)
        else {
            return Err(own.refuse("needs a sum, its deviation and pairs of numbers"));
        };
        let mut terms = Vec::new();
        for [factor, variable] in parts.as_chunks().0 {
            let carrier = self.carriers.get(&(variable.abs() as usize));
            let Some((name, code)) = carrier else {
                let reason = format!("no parameter stands for free variable {variable}");
                self.note(own, format!("not taken over, {reason}"));
                return Ok(());
            };
            let factor = factor / code.factor;
            target += factor * code.constant;
            terms.push((factor, name.clone()));
        }
        if sigma <= 0.0 || terms.is_empty() {
            return Err(own.refuse("needs a deviation above 0 and free variables"));
        }
        self.restraints.push(Restraint {
            quantity: Quantity::Sum(terms),
            target,
            sigma,
        });
        Ok(())
    }

    /// The atoms that `words` name, for each residue that the instruction is for, and whether
    /// it is for several.
    fn named(&self, own: &Instruction, words: &[&str], all: &[Instruction]) -> Vec<(bool, Named)> {
        let suffix = own.words[0].split_once('_').map(|own| own.1);
        let numbers: Vec<Option<&str>> = match suffix {
            None => vec![None],
            Some(suffix) => {
                let residues = self.crystal.atoms.iter().map(|atom| atom.residue.as_ref());
                let mut wanted = Vec::new();
                for residue in residues {
                    let is_meant = suffix == "*"
                        || residue.is_some_and(|own| {
                            own.number == suffix || own.class.eq_ignore_ascii_case(suffix)
                        });
                    let number = residue.map(|own| own.number.as_str());
                    if is_meant && !wanted.contains(&number) {
                        wanted.push(number);
                    }
                }
                if wanted.is_empty() {
                    return vec![(false, Err(format!("there is no residue {suffix}")))];
                }
                wanted
            }
        };
        let read = |number: &Option<&str>| (numbers.len() > 1, self.list(words, *number, all));
        numbers.iter().map(read).collect()
    }

    /// Without words, all atoms of the residue but hydrogen; `$C` is all of an element, `>` and `<`
    /// are those between two but hydrogen, forwards and backwards.
    fn list(&self, words: &[&str], residue: Option<&str>, all: &[Instruction]) -> Named {
        let atoms = &self.crystal.atoms;
        let own = |is_meant: &dyn Fn(&Atom) -> bool| -> Vec<(usize, Image)> {
            let is_own = |atom: &Atom| {
                atom.residue.as_ref().map(|own| own.number.as_str()) == residue && is_meant(atom)
            };
            let found = atoms.iter().enumerate().filter(|(_, atom)| is_own(atom));
            found
                .map(|(i, atom)| (i, Image::new(&atom.label)))
                .collect()
        };
        if words.is_empty() {
            return Ok(own(&|atom| !atom.is_hydrogen()));
        }
        let text = words.join(" ").replace('>', " > ").replace('<', " < ");
        let mut words = text.split_whitespace();
        let mut found: Vec<(usize, Image)> = Vec::new();
        while let Some(word) = words.next() {
            if let Some(element) = word.strip_prefix('$') {
                found.extend(own(&|atom| atom.kind.eq_ignore_ascii_case(element)));
                continue;
            }
            if word != ">" && word != "<" {
                found.push(self.atom(word, residue, all)?);
                continue;
            }
            let (Some(from), Some(to)) = (found.last().map(|own| own.0), words.next()) else {
                return Err(format!("{word} is not between two atoms"));
            };
            let last = self.atom(to, residue, all)?;
            let mut between: Vec<usize> = match word {
                ">" => (from + 1..last.0).collect(),
                _ => (last.0 + 1..from).rev().collect(),
            };
            if (word == ">") != (from < last.0) {
                return Err(format!("{to} does not lie in the direction of {word}"));
            }
            between.retain(|atom| !atoms[*atom].is_hydrogen());
            let between = between.into_iter();
            found.extend(between.map(|atom| (atom, Image::new(&atoms[atom].label))));
            found.push(last);
        }
        Ok(found)
    }

    /// `C1`, `C1_3` of a residue, `C1^a` of a part, `C1_$2` by an operation of `EQIV`.
    fn atom(
        &self,
        word: &str,
        residue: Option<&str>,
        all: &[Instruction],
    ) -> Result<(usize, Image), String> {
        let mut pieces = word.split('_');
        let bare = pieces.next().unwrap_or("").to_ascii_uppercase();
        let (mut residue, mut operation) = (residue, None);
        for piece in pieces {
            if piece.starts_with('$') {
                let given = all
                    .iter()
                    .find(|own| own.keyword == "EQIV" && own.words.get(1) == Some(&piece));
                let given = given.ok_or_else(|| format!("there is no EQIV {piece}"))?;
                operation = Some(given.words[2..].join(" "));
            } else if piece.parse::<u32>().is_ok() {
                residue = (piece != "0").then_some(piece);
            } else {
                return Err(format!("{word} is not one atom"));
            }
        }
        let (name, part) = match bare.split_once('^') {
            Some((name, part)) => {
                let part = part.bytes().next().map(|own| i32::from(own) - 64);
                (name, part)
            }
            None => (bare.as_str(), None),
        };
        let atoms = self.crystal.atoms.iter().enumerate();
        let mut found = atoms.filter(|(_, atom)| {
            atom.name == name
                && atom.residue.as_ref().map(|own| own.number.as_str()) == residue
                && part.is_none_or(|part| atom.part.abs() == part)
        });
        let (index, atom) = match (found.next(), found.next()) {
            (Some(one), None) => one,
            (None, _) => return Err(format!("there is no atom {word}")),
            _ => return Err(format!("{word} is not one atom")),
        };
        let image = match operation {
            Some(own) => {
                Image::parse(&format!("{} {own}", atom.label)).map_err(|error| error.to_string())?
            }
            None => Image::new(&atom.label),
        };
        Ok((index, image))
    }
}

/// The cell and the operations.
pub(crate) fn cif_head(edges: &[f64; 6], group: &SpaceGroup) -> String {
    let mut text = "data_crystal\n".to_owned();
    let tags = [
        "length_a",
        "length_b",
        "length_c",
        "angle_alpha",
        "angle_beta",
        "angle_gamma",
    ];
    for (tag, value) in tags.iter().zip(edges) {
        let _ = writeln!(text, "_cell_{tag} {value}");
    }
    text += "loop_\n_space_group_symop_operation_xyz\n";
    for operation in identity_first(group) {
        let _ = writeln!(text, "'{}'", written(operation));
    }
    text
}

fn cif_text(crystal: &Crystal) -> String {
    let mut text = cif_head(&crystal.edges, &crystal.group);
    text += "loop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n\
             _atom_site_fract_y\n_atom_site_fract_z\n_atom_site_occupancy\n\
             _atom_site_U_iso_or_equiv\n_atom_site_adp_type\n";
    let mut tensors = String::new();
    for Atom {
        label,
        kind,
        xyz: [x, y, z],
        occupancy,
        u,
        ..
    } in &crystal.atoms
    {
        let occupancy = occupancy.unwrap_or(1.0);
        let _ = write!(text, "{label} {kind} {x:.9} {y:.9} {z:.9} {occupancy} ");
        match u {
            Displacement::Isotropic(u) => {
                let _ = writeln!(text, "{u} Uiso");
            }
            Displacement::Tensor(tensor) => {
                let _ = writeln!(text, "{} Uani", u.equivalent(&crystal.cell));
                tensors += label;
                for u in tensor {
                    let _ = write!(tensors, " {u}");
                }
                tensors.push('\n');
            }
        }
    }
    if !tensors.is_empty() {
        text += "loop_\n_atom_site_aniso_label\n";
        for own in ["11", "22", "33", "23", "13", "12"] {
            let _ = writeln!(text, "_atom_site_aniso_U_{own}");
        }
        text += &tensors;
    }
    text
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_identity_is_the_first_operation() {
        let phase = super::read(
            "p",
            "TITL f\nCELL 0.7 5 5 5 90 90 90\nZERR 1 0 0 0 0 0 0\nLATT 4\nSYMM -X, Y, -Z\n\
                        SFAC C\nUNIT 8\nC1 1 0.1 0.2 0.3 11.0 0.02\nEND\n",
        );
        let phase = phase.unwrap_or_else(|issue| panic!("{issue}")).phase;
        let text = phase.cif();
        let (_, list) = text.split_once("_operation_xyz\n").unwrap();
        assert!(list.starts_with("'x,y,z'\n"), "{text}");
    }

    const HEAD: &str = "TITL a = made up\nCELL 0.7 5 6 7 90 90 90\nZERR 1 0 0 0 0 0 0\n";

    fn made(rest: &str) -> Structure {
        super::read("p", &format!("{HEAD}{rest}")).unwrap_or_else(|issue| panic!("{issue}"))
    }

    fn read(rest: &str) -> Phase {
        made(rest).phase
    }

    fn refusal(rest: &str) -> String {
        match super::read("p", &format!("{HEAD}{rest}")) {
            Ok(made) => panic!("{made:?}"),
            Err(issue) => issue.to_string(),
        }
    }

    fn near(found: f64, expected: f64) {
        assert!((found - expected).abs() < 1e-7, "{found} is not {expected}");
    }

    #[test]
    fn the_symmetry_is_that_of_lattice_centre_and_operations() {
        let atom = "SFAC C\nC1 1 0.1 0.2 0.3 11 0.02\n";
        for (lines, order) in [
            ("LATT -1\n", 1),
            ("LATT 1\n", 2),
            ("LATT 2\nSYMM -X, 0.5+Y, 1/2-Z\n", 8),
            ("LATT -4\n", 4),
            ("LATT -7\nSYMM -x,y,-z\n", 4),
        ] {
            let phase = read(&format!("{lines}{atom}"));
            assert_eq!(phase.space_group().operations().len(), order, "{lines}");
        }
    }

    #[test]
    fn operations_that_are_no_group_are_refused() {
        let lines = "LATT -1\nSYMM -X, -Y, Z\nSYMM -X, Y, -Z\nSFAC C\nC1 1 0.1 0.2 0.3\n";
        let refusal = refusal(lines);
        assert!(refusal.starts_with("line 6: SYMM: "), "{refusal}");
    }

    #[test]
    fn held_values_and_free_variables_are_undone() {
        let phase = read(
            "LATT -1\nSFAC C $O\nFVAR 0.3 0.6\nFVAR 0.04\n\
             C1 1 10.25 0.2 10.1 21 31 ! 0.6 of U = fv(3)\nO1 2 0.1 0.2 0.5 -21 10.03\n\
             O2 2 30.5 0.2 0.5 =\n  11 0.02\n",
        );
        let sites = phase.sites();
        near(sites[0].xyz[0], 0.25);
        near(sites[0].xyz[2], 0.1);
        near(sites[0].occupancy, 0.6);
        near(sites[0].u_iso.unwrap(), 0.04);
        assert_eq!(sites[1].element, "O");
        near(sites[1].occupancy, 0.4);
        near(sites[1].u_iso.unwrap(), 0.03);
        near(sites[2].xyz[0], 0.02);
    }

    #[test]
    fn an_atom_near_a_special_position_is_put_onto_it() {
        let phase = read(
            "LATT -1\nSYMM -X, Y, -Z\nSFAC C\nC1 1 0.501 0.2 -0.002 10.5 0.02\n\
             C2 1 0.501 0.7 -0.002 0.25 0.02\nC3 1 0.1 0.2 0.3 11 0.02\nC4 1 0 0.4 0\n",
        );
        let sites = phase.sites();
        near(sites[0].xyz[0], 0.5);
        near(sites[0].xyz[1], 0.2);
        near(sites[0].xyz[2], 0.0);
        let shares: Vec<f64> = sites.iter().map(|site| site.occupancy).collect();
        assert_eq!(shares, [1.0, 0.5, 1.0, 1.0]);
        near(sites[3].u_iso.unwrap(), 0.05);
    }

    #[test]
    fn a_negative_part_leaves_an_atom_beside_the_special_position() {
        let phase = read(
            "LATT -1\nSYMM -X, Y, -Z\nSFAC C\nPART -1 10.5\nC1 1 0.51 0.2 0 11 0.02\nPART 0\n\
             SPEC 0.001\nC2 1 0.51 0.7 0 11 0.02\n",
        );
        let sites = phase.sites();
        near(sites[0].xyz[0], 0.51);
        near(sites[0].occupancy, 0.5);
        near(sites[1].xyz[0], 0.51);
        near(sites[1].occupancy, 1.0);
    }

    #[test]
    fn special_positions_that_exclude_each_other_are_refused() {
        let refusal = refusal("LATT 1\nSYMM -X, 0.5+Y, -Z\nSFAC C\nSPEC 2\nC1 1 0 0.1 0 11 0.02\n");
        assert!(refusal.starts_with("line 8: C1: within 2 Å"), "{refusal}");
    }

    #[test]
    fn a_negative_u_is_a_multiple_of_that_of_the_atom_before() {
        let phase = read(
            "LATT -1\nSFAC C H\nC1 1 0.1 0.2 0.3 11 0.01 0.02 =\n 0.03 0.001 0.002 0.003\n\
             H1 2 0.1 0.2 0.4 11 -1.5\nH2 2 0.1 0.3 0.4 11 -1.2\n",
        );
        let sites = phase.sites();
        assert_eq!(
            sites[0].u_aniso.unwrap(),
            [0.01, 0.02, 0.03, 0.001, 0.002, 0.003]
        );
        near(sites[1].u_iso.unwrap(), 0.03);
        near(sites[2].u_iso.unwrap(), 0.024);
    }

    #[test]
    fn afix_part_move_and_residues_act_on_the_atoms_that_follow() {
        let phase = read(
            "LATT -1\nSFAC C\nFVAR 1 0.3\nAFIX 3 0.98 10.5 10.08\nC1 1 0.1 0.2 0.3 11 0.02\n\
             AFIX 0\nMOVE 1 1 1 -1\nC2 1 0.1 0.2 0.3 11 0.02\nMOVE\nRESI 3 ABC\nPART 1 21\n\
             C1 1 0.4 0.2 0.3 11 0.02\nPART 2 -21\nC1 1 0.5 0.2 0.3 11 0.02\n",
        );
        let sites = phase.sites();
        near(sites[0].occupancy, 0.5);
        near(sites[0].u_iso.unwrap(), 0.08);
        near(sites[1].xyz[2], 0.7);
        near(sites[2].occupancy, 0.3);
        near(sites[3].occupancy, 0.7);
        let labels: Vec<&str> = sites.iter().map(|site| site.label.as_str()).collect();
        assert_eq!(labels, ["C1", "C2", "C1_3", "C1_3_p2"]);
    }

    fn ties(made: &Structure) -> Vec<String> {
        let one = |(name, formula): &(String, Formula)| format!("{name} = {formula}");
        made.ties.iter().map(one).collect()
    }

    fn restraints(made: &Structure) -> Vec<String> {
        let one = |own: &Restraint| format!("{} = {} ± {}", own.quantity, own.target, own.sigma);
        made.restraints.iter().map(one).collect()
    }

    const PLAIN: &str = "LATT -1\nSFAC C H\n";

    #[test]
    fn distances_become_restraints() {
        let made = made(&format!(
            "{PLAIN}EQIV $1 1-x, y, z\nDFIX 1.5 C1 C2 C2 C1_$1\nDFIX C1 C2 1.4 0.01\nDEFS 0.03\n\
             DANG 2.5 C1_1 C2_1\nDFIX_ABC 1.3 C1 C2\nDFIX -3 C1 C2\nDFIX 21 C1 C2\n\
             DFIX 1.5 C1 C9\nDFIX_XYZ 1.5 C1 C2\nDFIX 1.5 C1 C2_+\n\
             C1 1 0.1 0.2 0.3\nC2 1 0.3 0.2 0.3\n\
             RESI 1 ABC\nC1 1 0.1 0.5 0.3\nC2 1 0.3 0.5 0.3\n\
             RESI abc 2\nC1 1 0.1 0.8 0.3\nC2 1 0.3 0.8 0.3\n"
        ));
        assert_eq!(
            restraints(&made),
            [
                "p: C1 – C2 = 1.5 ± 0.02",
                "p: C2 – C1 -x+1,y,z = 1.5 ± 0.02",
                "p: C1 – C2 = 1.4 ± 0.01",
                "p: C1_1 – C2_1 = 2.5 ± 0.06",
                "p: C1_1 – C2_1 = 1.3 ± 0.03",
                "p: C1_2 – C2_2 = 1.3 ± 0.03",
            ]
        );
        let [_, notes @ ..] = &made.notes[..] else {
            panic!()
        };
        let named = ["DFIX -3", "DFIX 21", "DFIX 1.5 C1 C9", "DFIX_XYZ", "C2_+"];
        for (note, name) in notes.iter().zip(named) {
            assert!(
                note.contains(name) && note.contains("not taken over"),
                "{note}"
            );
        }
    }

    #[test]
    fn atoms_that_share_a_place_or_a_displacement_are_tied() {
        let atoms = "C1 1 0.1 0.2 0.3 10.5 0.02\nH1 2 0.1 0.2 0.3 10.5 0.02\n\
                     C2 1 0.5 0.2 0.3 11 0.01 0.02 0.03 0 0 0\n";
        let made = made(&format!(
            "{PLAIN}EXYZ C1 H1\nEADP C1 H1\nEADP H1 C1\nEADP C1 C2\n{atoms}"
        ));
        assert_eq!(
            ties(&made),
            [
                "p/H1/uiso = {p/C1/uiso}",
                "p/H1/x = {p/C1/x}",
                "p/H1/y = {p/C1/y}",
                "p/H1/z = {p/C1/z}",
            ]
        );
        assert!(made.notes[1].contains("EADP C1 C2"), "{:?}", made.notes);
    }

    #[test]
    fn hydrogen_atoms_ride_on_the_atom_before() {
        let made = made(&format!(
            "{PLAIN}C1 1 0.1 0.2 0.3 11 0.01 0.02 0.03 0.001 0 0\nAFIX 137\n\
             H1 2 0.15 0.2 0.3 11 -1.5\nH2 2 0.1 0.15 0.3 11 -1.5\nAFIX 0\n\
             C2 1 0.5 0.2 0.3 11 0.04\nH3 2 0.5 0.2 0.4 11 -1.2\n"
        ));
        let ties = ties(&made);
        assert_eq!(ties.len(), 9, "{ties:?}");
        assert_eq!(
            ties[0],
            "p/H1/uiso = 0.5 * {p/C1/u11} + 0.5 * {p/C1/u22} + 0.5 * {p/C1/u33}"
        );
        assert_eq!(ties[1], "p/H1/x = 0.05 + {p/C1/x}");
        assert_eq!(ties[6], "p/H2/y = -0.05 + {p/C1/y}");
        assert_eq!(ties[8], "p/H3/uiso = 1.2 * {p/C2/uiso}");
        assert!(made.notes[1].contains("AFIX 137"), "{:?}", made.notes);
    }

    #[test]
    fn a_free_variable_ties_the_parameters_it_stands_in() {
        let made = made(
            "LATT -1\nSYMM -X, Y, -Z\nSFAC C H\nFVAR 1 0.3 0.7 0.05\n\
             SUMP 1 0.01 1 2 1 3\nSUMP 1 0.01 1 5\n\
             C1 1 0.1 0.2 0.3 21 41\nH1 2 0.1 0.3 0.3 -21 40.5\nC2 1 0.5 0.7 0 20.5 0.02\n\
             H2 2 0.3 0.3 0.3 31 0.02\n",
        );
        assert_eq!(
            ties(&made),
            [
                "p/C2/occ = {p/C1/occ}",
                "p/H1/occ = 1 - {p/C1/occ}",
                "p/H1/uiso = 0.5 * {p/C1/uiso}",
            ]
        );
        assert_eq!(restraints(&made), ["1 p/C1/occ + 1 p/H2/occ = 1 ± 0.01"]);
        assert!(
            made.notes[1].contains("SUMP 1 0.01 1 5"),
            "{:?}",
            made.notes
        );
    }

    #[test]
    fn sadi_makes_every_two_distances_equal() {
        let atoms = "C1 1 0.1 0.2 0.3\nC2 1 0.3 0.2 0.3\nC3 1 0.1 0.4 0.3\nC4 1 0.1 0.2 0.5\n";
        let made = made(&format!(
            "{PLAIN}EQIV $1 1-x, y, z\nSADI C1 C2 C1 C3 0.05\nDEFS 0.03\nSADI C3 C1 C1 C4_$1\n\
             SADI\nSADI C1 C2 C1 C9\n{atoms}"
        ));
        assert_eq!(
            restraints(&made),
            [
                "p: C1 – C3 minus C1 – C4 -x+1,y,z = 0 ± 0.03",
                "p: C1 – C2 minus C1 – C3 = 0 ± 0.05",
                "p: C1 – C2 minus C1 – C4 -x+1,y,z = 0 ± 0.05",
            ]
        );
        assert!(told(&made, "names no atoms") && told(&made, "C9"));
        for (line, reason) in [
            ("SADI 0 C1 C2 C1 C3", "deviation of 0"),
            ("SADI C1 C2 C3", "pairs"),
            ("SADI 0.1 0.2 C1 C2 C1 C3", "at most one"),
            ("SAME 0.1 -0.2 C1 C2", "below 0"),
        ] {
            let refusal = refusal(&format!("{PLAIN}{line}\n{atoms}"));
            assert!(refusal.contains(reason), "{refusal}");
        }
    }

    #[test]
    fn same_gives_a_molecule_the_distances_of_another() {
        // C1 and C3 are bonded to C2, the hydrogen atom does not count.
        let molecule = |name: char, y: f64, hydrogen: &str| {
            format!(
                "C1{name} 1 0.1 {y} 0.3\nC2{name} 1 0.35 {y} 0.4\n{hydrogen}C3{name} 1 0.6 {y} 0.3\n"
            )
        };
        let first = molecule('A', 0.1, "H1A 2 0.35 0.1 0.5\n");
        let same = made(&format!(
            "{PLAIN}{first}SAME C1A > C3A\n{}SAME 0.01 0 C3A < C1A\n{}",
            molecule('B', 0.45, ""),
            molecule('C', 0.75, ""),
        ));
        assert_eq!(
            restraints(&same),
            [
                "p: C2A – C3A minus C1C – C2C = 0 ± 0.01",
                "p: C1A – C2A minus C2C – C3C = 0 ± 0.01",
                "p: C1A – C2A minus C1B – C2B = 0 ± 0.02",
                "p: C1B – C2B minus C2C – C3C = 0 ± 0.02",
                "p: C2A – C3A minus C2B – C3B = 0 ± 0.02",
                "p: C2B – C3B minus C1C – C2C = 0 ± 0.02",
                "p: C1A – C3A minus C1B – C3B = 0 ± 0.04",
            ]
        );
        let short = made(&format!("{PLAIN}{first}SAME C1A > C3A\nC9 1 0.1 0.6 0.3\n"));
        assert!(short.restraints.is_empty() && told(&short, "as many atoms"));
    }

    #[test]
    fn what_the_file_gives_is_not_called_missing() {
        let made = made(&format!(
            "{PLAIN}C1 1 0.1 0.2 0.3 11 0.01 0.02 0.03 0 0 0\n"
        ));
        assert!(!told(&made, "missing"), "{:?}", made.notes);
        near(made.phase.sites()[0].u_iso.unwrap(), 0.02);
    }

    #[test]
    fn a_bond_across_the_edge_of_the_cell_is_one_within_the_molecule() {
        let molecule = |name: char, x: f64, y: f64| {
            let end = x + 0.25;
            format!("C1{name} 1 {x} {y} 0.3 11 0.02\nC2{name} 1 {end} {y} 0.4 11 0.02\n")
        };
        let made = made(&format!(
            "{PLAIN}PART -1\n{}SAME C1A C2A\n{}",
            molecule('A', 0.85, 0.1),
            molecule('B', -0.1, 0.5)
        ));
        assert_eq!(
            restraints(&made),
            ["p: C1A – C2A minus C1B – C2B = 0 ± 0.02"]
        );
    }

    #[test]
    fn same_of_a_residue_compares_all_of_that_name() {
        let residue = |number: u32, y: f64| {
            format!("RESI {number} ABC\nC1 1 0.1 {y} 0.3\nC2 1 0.35 {y} 0.4\nC3 1 0.6 {y} 0.3\n")
        };
        let text = [residue(1, 0.1), residue(2, 0.45), residue(3, 0.75)].concat();
        let whole = made(&format!("{PLAIN}{text}SAME_ABC C1 > C3\n"));
        assert_eq!(whole.restraints.len(), 9, "{:?}", restraints(&whole));
        // Turned round, both bonds of all three are one length.
        let turned = made(&format!("{PLAIN}SAME_ABC C3 < C1\n{text}"));
        let of = |sigma: f64| {
            let own = turned.restraints.iter().filter(|own| own.sigma == sigma);
            own.count()
        };
        assert_eq!((of(0.02), of(0.04)), (15, 3), "{:?}", restraints(&turned));
    }

    fn told(made: &Structure, words: &str) -> bool {
        made.notes.iter().any(|note| note.contains(words))
    }

    #[test]
    fn what_another_command_makes_is_named_with_it() {
        let made = made(&format!(
            "{PLAIN}ACTA\nBOND 0.5\nFMAP 2\nPLAN 20\nFRAG 17\nC9 1 1 1 1\nFEND\n\
             C1 1 10.1 0.2 0.3\nHKLF 4\n"
        ));
        for words in [
            "`braggfit cif`: ACTA",
            "`braggfit geometry`: BOND",
            "`braggfit density`: FMAP",
            "`braggfit calculator molecule",
        ] {
            assert!(told(&made, words), "{words}: {:?}", made.notes);
        }
    }

    #[test]
    fn what_is_left_behind_is_named() {
        let made = made(&format!(
            "{PLAIN}REM text\nTWIN\nBASF 0.2\nFLAT C1\nFLAT C1\nC1 1 10.1 0.2 0.3\n\
             HKLF 4\nREM more\n"
        ));
        assert_eq!(
            made.notes,
            [
                "the file holds C1/x: keep them fixed here",
                "not taken over, restraints without a counterpart here: FLAT (lines 9, 10)",
                "not taken over, they belong to the data of the single crystal and their \
                 refinement: BASF (line 8), TWIN (line 7)",
                "not taken over, they describe the crystal or the file: REM (line 6), \
                 TITL (line 1), ZERR (line 3)",
                "line 12: what follows HKLF, peaks or reflections, is not read",
            ]
        );
    }

    #[test]
    fn the_list_ends_before_the_reflections_and_the_peaks() {
        let phase = read(
            "LATT -1\nSFAC CA2+ 1 2 3 4 5 6 7 8 9 =\n 0 0 1 1 40\nSFAC C\nFRAG 17\n\
             C9 1 1 1 1\nFEND\nREM C8 = 1\nSADI_ABC C1 C2\n+other.ins\n\
             C1 1 0.1 0.2 0.3 11 0.02\nC2 2 0.1 0.2 0.5 11 0.02\nHKLF 4\n\
             Q1 1 0.1 0.2 0.3 11 0.05 1.2\nEND\n",
        );
        let sites = phase.sites();
        assert_eq!(sites.len(), 2);
        assert_eq!(
            (sites[0].element.as_str(), sites[1].element.as_str()),
            ("Ca", "C")
        );
    }

    #[test]
    fn what_is_not_understood_is_refused_by_name() {
        let atom = "LATT -1\nSFAC C\nC1 1 0.1 0.2 0.3 11 0.02\n";
        for (lines, expected) in [
            (
                "SFAC C\nC1 1 0.1 0.2 0.3\n".to_owned(),
                "line 1: LATT: is missing",
            ),
            ("LATT 8\n".into(), "line 4: LATT: no lattice 8"),
            (
                format!("{atom}HFIX 43 C1\n"),
                "line 7: HFIX: hydrogen atoms",
            ),
            (format!("{atom}XYZW 1\n"), "line 7: XYZW: "),
            (format!("{atom}LAUE C\n"), "line 7: LAUE: "),
            (
                format!("{atom}C2 2 0.1 0.2 0.4\n"),
                "line 7: C2: SFAC has no element 2",
            ),
            (
                format!("{atom}C2 1 0.1 0.2 0.4 21\n"),
                "line 7: C2: 21 asks for free variable 2",
            ),
            (
                format!("{atom}C2 1 0.1 0.2 0.4 11 1 1\n"),
                "line 7: C2: has neither one U nor six",
            ),
            (
                format!("{atom}C1 1 0.1 0.2 0.4\n"),
                "line 7: C1: a second atom",
            ),
            (
                format!("{atom}AFIX 43\nH1 1 0 0 0\n"),
                "line 8: H1: AFIX leaves",
            ),
            (
                format!("{atom}C2 1 0.1 0.2 0.4 =\nC3 1 0 0 0\n"),
                "line 8: =: ",
            ),
            (
                "LATT -1\nSFAC C\nC1 1 0.1 0.2 0.3 11 -1.2\n".into(),
                "line 6: C1: U -1.2",
            ),
            (
                "LATT -1\nSFAC C\nC1 1 0.1 0.2 0.3 -0.5\n".into(),
                "line 6: C1: its occupancy",
            ),
        ] {
            let found = refusal(&lines);
            assert!(found.starts_with(expected), "{found}");
        }
    }

    const RING: &str = "C1 1 0.1 0.2 0.3 11 0.02\nAFIX 65\nC2 1 0.38 0.2 0.3 11 0.02\n\
                        C3 1 0.52 0.4 0.3 11 0.02\nAFIX 43\nH3 2 0.71 0.4 0.3 11 -1.2\nAFIX 65\n\
                        C4 1 0.38 0.6 0.32 11 0.02\nAFIX 0\nC5 1 0.1 0.6 0.7 11 0.02\n";

    #[test]
    fn a_rigid_group_is_a_body_with_its_hydrogen_atoms() {
        let made = made(&format!("LATT -1\nSFAC C H\nAFIX 66\n{RING}"));
        let [body] = &made.bodies[..] else {
            panic!("{:?}", made.notes);
        };
        let atoms: Vec<&str> = body.atoms.iter().flatten().map(String::as_str).collect();
        assert_eq!(atoms, ["C1", "C2", "C3", "H3", "C4"]);
        assert_eq!(ties(&made), ["p/H3/uiso = 1.2 * {p/C3/uiso}"]);
        assert!(
            made.notes[0].ends_with("the rigid bodies C1_group"),
            "{:?}",
            made.notes
        );
        assert!((10.0..170.0).contains(&body.angles[0]), "{:?}", body.angles);

        let phases = [made.phase];
        let own = body.parameters(&phases).unwrap().into_iter();
        let cell = ["a", "b", "c", "alpha", "beta", "gamma"].into_iter();
        let cell = cell.zip([5.0, 6.0, 7.0, 90.0, 90.0, 90.0]);
        let cell = cell.map(|(name, value)| (format!("p/{name}"), value));
        let mut params = crate::engine::Params::new();
        for (name, value) in own.map(|own| (own.name, own.default)).chain(cell) {
            let state = crate::engine::State::Fixed;
            params.insert(name, crate::engine::Param { value, state });
        }
        let placed = body.place(&phases, &params).unwrap();
        for site in phases[0].sites().iter().filter(|site| site.label != "C5") {
            for (axis, x) in AXES.iter().zip(site.xyz) {
                near(placed.atoms[&format!("p/{}/{axis}", site.label)].value, x);
            }
        }
    }

    #[test]
    fn afix_9_lets_the_group_grow_evenly() {
        let made = made(&format!("LATT -1\nSFAC C H\nAFIX 9\n{RING}"));
        let grows = ties(&made);
        // 0.42 · 5 Å and 0.2 · 6 Å against 0.28 · 5 Å
        let third = format!(
            "p/C1_group/C3/distance = {} * {{p/C1_group/C2/distance}}",
            rounded(2.1_f64.hypot(1.2) / 1.4)
        );
        assert!(grows.contains(&third), "{grows:?}");
        assert_eq!(
            grows
                .iter()
                .filter(|own| own.contains("distance ="))
                .count(),
            3
        );
    }

    #[test]
    fn a_group_that_cannot_turn_freely_is_not_rigid() {
        for (own, reason) in [
            ("EXYZ C5 C4\nAFIX 66\n", "a coordinate of it is tied"),
            (
                "AFIX 66\nC7 1 0.1 0.1 0.1 11 0.02\nAFIX 0\nAFIX 1\n",
                "on one line",
            ),
        ] {
            let made = made(&format!("LATT -1\nSFAC C H\n{own}{RING}"));
            assert!(made.bodies.is_empty());
            assert!(
                made.notes.iter().any(|note| note.ends_with(reason)),
                "{:?}",
                made.notes
            );
        }
    }

    fn sums(made: &Structure) -> Vec<(String, f64)> {
        let one = |own: &Restraint| (own.quantity.to_string(), own.sigma);
        made.restraints.iter().map(one).collect()
    }

    #[test]
    fn simu_makes_near_atoms_alike() {
        let text = "LATT -1\nSFAC C H\nSIMU 0.03\nC1 1 0.1 0.2 0.3 11 0.02\n\
                    C2 1 0.38 0.2 0.3 11 0.02\nH2 2 0.4 0.3 0.3 11 0.02\nC3 1 0.52 0.4 0.3 11 0.02\n\
                    C4 1 0.38 0.6 0.3 11 0.02\n";
        // C1 and C4 are ends; the next but one are farther than 2 Å.
        let expected = [("C1", "C2", 0.06), ("C2", "C3", 0.03), ("C3", "C4", 0.06)];
        let expected = expected.map(|(a, b, s)| (format!("1 p/{a}/uiso + -1 p/{b}/uiso"), s));
        assert_eq!(sums(&made(text)), expected);
        for (own, count) in [
            ("SIMU 0.03 C1 > C3", 2),
            ("SIMU 0.03 C3 < C1", 2),
            ("SIMU 0.03 $C", 3),
            ("SIMU 0.03 0 $C", 1),
            ("SIMU 0.03 0.06 3 $C", 6),
            ("EADP C1 C2\nSIMU 0.03", 2),
        ] {
            let made = made(&text.replace("SIMU 0.03", own));
            assert_eq!(made.restraints.len(), count, "{own}");
        }
        let backwards = made(&text.replace("SIMU 0.03", "SIMU C3 > C1"));
        assert!(backwards.restraints.is_empty());
        let note = "line 6: SIMU C3 > C1: not taken over, C1 does not lie in the direction of >";
        assert!(
            backwards.notes.iter().any(|own| own == note),
            "{:?}",
            backwards.notes
        );
    }

    #[test]
    fn simu_compares_a_tensor_with_a_sphere() {
        let made = made(
            "LATT -1\nSFAC C\nSIMU\nC1 1 0.1 0.2 0.3 11 0.02\n\
             C2 1 0.38 0.2 0.3 11 0.01 0.02 0.03 0.001 0.002 0.003\n",
        );
        let expected =
            ["u11", "u22", "u33"].map(|own| (format!("1 p/C1/uiso + -1 p/C2/{own}"), 0.08));
        assert_eq!(sums(&made)[..3], expected);
        assert_eq!(made.restraints.len(), 6);
    }

    #[test]
    fn delu_takes_a_bond_between_images_of_an_atom_once() {
        // 2.77 Å from two images along x, by the one screw axis.
        let made = made(
            "LATT -1\nSYMM 0.5+X, -Y, -Z\nSFAC FE\nDELU\n\
             FE1 1 0.1 0.1 0.0 11 0.01 0.02 0.03 0.001 0.004 0.003\n",
        );
        assert_eq!(made.restraints.len(), 1, "{:?}", sums(&made));
    }

    #[test]
    fn delu_takes_the_displacements_along_bonds() {
        // C2 is bonded to the image of C1 by the screw axis, and C3 to C2.
        let text = "TITL a\nCELL 0.7 5 3 7 90 110 90\nZERR 1 0 0 0 0 0 0\nLATT -1\n\
                    SYMM -X, 0.5+Y, -Z\nSFAC C\nDELU 0.01 0.02\n\
                    C1 1 -0.1 -0.3 0.0 11 0.01 0.02 0.03 0.001 0.004 0.003\n\
                    C2 1 0.38 0.2 0.05 11 0.03 0.01 0.02 0.002 0.001 -0.004\n\
                    C3 1 0.6 0.3 0.2 11 0.02 0.015 0.03 -0.002 0.003 0.001\n";
        let made = super::read("p", text).unwrap_or_else(|issue| panic!("{issue}"));
        let sites = made.phase.sites();
        let cell = UnitCell {
            a_angstrom: 5.0,
            b_angstrom: 3.0,
            c_angstrom: 7.0,
            alpha_deg: 90.0,
            beta_deg: 110.0,
            gamma_deg: 90.0,
        };
        let cell = cell.geometry().unwrap();
        let place = |xyz: [f64; 3]| {
            (cell.direct_basis).map(|row| (0..3).map(|k| row[k] * xyz[k]).sum::<f64>())
        };
        // Of `u` along the line between two places, in Cartesian axes; the image by the screw
        // axis has the x and z of the displacement turned round.
        let along = |site: usize, is_image: bool, [from, to]: [[f64; 3]; 2]| {
            let [u11, u22, u33, u23, u13, u12] = sites[site].u_aniso.unwrap();
            let u = [[u11, u12, u13], [u12, u22, u23], [u13, u23, u33]];
            let line = [0, 1, 2].map(|k| place(to)[k] - place(from)[k]);
            let length = line.iter().map(|x| x * x).sum::<f64>().sqrt();
            let part = [0, 1, 2].map(|k: usize| {
                let sign = if is_image && k != 1 { -1.0 } else { 1.0 };
                let edge: f64 = (0..3).map(|n| cell.direct_basis[n][k] * line[n]).sum();
                sign * edge * cell.reciprocal_metric[k][k].sqrt() / length
            });
            let turned = u.map(|row| row.iter().zip(part).map(|(u, own)| u * own).sum::<f64>());
            turned
                .iter()
                .zip(part)
                .map(|(own, part)| own * part)
                .sum::<f64>()
        };
        let xyz = [[0.1, 0.2, 0.0], sites[1].xyz, sites[2].xyz];
        let expected = [
            (
                along(0, true, [xyz[0], xyz[1]]) - along(1, false, [xyz[0], xyz[1]]),
                0.01,
            ),
            (
                along(1, false, [xyz[1], xyz[2]]) - along(2, false, [xyz[1], xyz[2]]),
                0.01,
            ),
            (
                along(0, true, [xyz[0], xyz[2]]) - along(2, false, [xyz[0], xyz[2]]),
                0.02,
            ),
        ];
        let value = |name: &str| {
            let parts: Vec<&str> = name.split('/').collect();
            let site = sites.iter().find(|site| site.label == parts[1]).unwrap();
            let at = COMPONENTS.iter().position(|own| *own == parts[2]).unwrap();
            site.u_aniso.unwrap()[at]
        };
        let found: Vec<(f64, f64)> = (made.restraints.iter())
            .map(|own| {
                let Quantity::Sum(terms) = &own.quantity else {
                    panic!("{}", own.quantity);
                };
                (
                    terms
                        .iter()
                        .map(|(factor, name)| factor * value(name))
                        .sum(),
                    own.sigma,
                )
            })
            .collect();
        for (difference, sigma) in expected {
            let is_there = found.iter().any(|(own, at)| {
                (own.abs() - difference.abs()).abs() < 1.0e-6 && (at - sigma).abs() < 1.0e-9
            });
            assert!(is_there, "{difference} {sigma} in {found:?}");
        }
    }

    const SCREW: &str = "TITL a\nCELL 0.7 5 3 7 90 110 90\nZERR 1 0 0 0 0 0 0\nLATT -1\n\
                         SYMM -X, 0.5+Y, -Z\nSFAC C\nOWN\n\
                         C1 1 -0.1 -0.3 0.0 11 0.01 0.02 0.03 0.001 0.004 0.003\n\
                         C2 1 0.38 0.2 0.05 11 0.03 0.01 0.02 0.002 0.001 -0.004\n\
                         C3 1 0.6 0.3 0.2 11 0.02 0.015 0.03 -0.002 0.003 0.001\n";

    fn screw(own: &str) -> Structure {
        super::read("p", &SCREW.replace("OWN", own)).unwrap_or_else(|issue| panic!("{issue}"))
    }

    /// What the restraints on sums give at the values of the file, by their standard deviation.
    fn found(made: &Structure) -> Vec<(f64, f64)> {
        let value = |name: &str| {
            let parts: Vec<&str> = name.split('/').collect();
            let sites = made.phase.sites();
            let site = sites.iter().find(|site| site.label == parts[1]).unwrap();
            let at = COMPONENTS.iter().position(|own| *own == parts[2]).unwrap();
            site.u_aniso.unwrap()[at]
        };
        let one = |own: &Restraint| {
            let Quantity::Sum(terms) = &own.quantity else {
                panic!("{}", own.quantity);
            };
            let sum = terms
                .iter()
                .map(|(factor, name)| factor * value(name))
                .sum();
            (sum, own.sigma)
        };
        made.restraints.iter().map(one).collect()
    }

    fn basis() -> ([[f64; 3]; 3], [f64; 3]) {
        let beta = 110.0_f64.to_radians();
        let basis = [
            [5.0, 0.0, 7.0 * beta.cos()],
            [0.0, 3.0, 0.0],
            [0.0, 0.0, 7.0 * beta.sin()],
        ];
        (
            basis,
            [
                1.0 / (5.0 * beta.sin()),
                1.0 / 3.0,
                1.0 / (7.0 * beta.sin()),
            ],
        )
    }

    /// The tensor of a site in Cartesian axes with y along the twofold screw axis.
    fn cartesian(made: &Structure, site: usize) -> [[f64; 3]; 3] {
        let (basis, reciprocal) = basis();
        let [u11, u22, u33, u23, u13, u12] = made.phase.sites()[site].u_aniso.unwrap();
        let u = [[u11, u12, u13], [u12, u22, u23], [u13, u23, u33]];
        [0, 1, 2].map(|i| {
            [0, 1, 2].map(|j| {
                let mut sum = 0.0;
                for k in 0..3 {
                    for l in 0..3 {
                        let own = basis[i][k] * reciprocal[k] * basis[j][l] * reciprocal[l];
                        sum += own * u[k][l];
                    }
                }
                sum
            })
        })
    }

    #[test]
    fn rigu_makes_the_displacements_across_a_line_go_along_with_it() {
        let made = screw("RIGU 0.01 0.02");
        let found = found(&made);
        // C1 is bonded to its images along the screw axis too.
        assert_eq!(found.len(), 18, "{:?}", sums(&made));
        let (basis, _) = basis();
        let sites = made.phase.sites();
        let places = [[0.1, 0.2, 0.0], sites[1].xyz, sites[2].xyz]
            .map(|xyz| basis.map(|row| (0..3).map(|k| row[k] * xyz[k]).sum::<f64>()));
        // The screw axis turns C1 round y.
        let mut tensors = [0, 1, 2].map(|site| cartesian(&made, site));
        for (i, j) in [(0, 1), (1, 0), (1, 2), (2, 1)] {
            tensors[0][i][j] *= -1.0;
        }
        for (one, other, sigma) in [(0, 1, 0.01), (1, 2, 0.01), (0, 2, 0.02)] {
            let line = [0, 1, 2].map(|k| places[other][k] - places[one][k]);
            let length = line.iter().map(|x| x * x).sum::<f64>().sqrt();
            let pull = [0, 1, 2].map(|i| {
                (0..3)
                    .map(|j| (tensors[one][i][j] - tensors[other][i][j]) * line[j] / length)
                    .sum::<f64>()
            });
            // However the axes across the line are chosen, the three add up to this.
            let all: f64 = pull.iter().map(|x| x * x).sum();
            let along: f64 = (0..3).map(|k| pull[k] * line[k] / length).sum();
            let is_there = found.chunks(3).any(|own| {
                let sum: f64 = own.iter().map(|own| own.0 * own.0).sum();
                own.iter().all(|own| own.1 == sigma)
                    && (sum - all).abs() < 1.0e-7
                    && (own[0].0.abs() - along.abs()).abs() < 1.0e-6
            });
            assert!(is_there, "{one} {other}: {all} {along} in {found:?}");
        }
        assert_eq!(screw("RIGU 0.01 0").restraints.len(), 9);
        assert_eq!(screw("DELU 0.01\nRIGU").restraints.len(), 24);
    }

    #[test]
    fn rigu_takes_a_bond_between_images_of_an_atom_once() {
        let made = made(
            "LATT -1\nSYMM 0.5+X, -Y, -Z\nSFAC FE\nRIGU\n\
             FE1 1 0.1 0.1 0.0 11 0.01 0.02 0.03 0.001 0.004 0.003\n",
        );
        assert_eq!(made.restraints.len(), 3, "{:?}", sums(&made));
    }

    #[test]
    fn isor_draws_a_tensor_towards_a_sphere() {
        let one = screw("ISOR 0.05 0.3 C2");
        let found = found(&one);
        assert_eq!(found.len(), 6);
        assert!(found.iter().all(|own| own.1 == 0.05), "{found:?}");
        let tensor = cartesian(&one, 1);
        let mean = (tensor[0][0] + tensor[1][1] + tensor[2][2]) / 3.0;
        // cos β* = sin 20°, and it is only between a* and c* that a sphere has a component.
        let sphere = [1.0, 1.0, 1.0, 0.0, 20.0_f64.to_radians().sin(), 0.0];
        let own = one.phase.sites()[1].u_aniso.unwrap();
        for component in 0..6 {
            let expected = own[component] - mean * sphere[component];
            assert!(
                (found[component].0.abs() - expected.abs()).abs() < 1.0e-6,
                "{component}: {found:?} {expected}"
            );
        }
        // C3 alone has a single bond.
        assert_eq!(screw("ISOR").restraints.len(), 18);
        assert_eq!(screw("ISOR 0.1 0").restraints.len(), 12);
        assert!(
            made("LATT -1\nSFAC C\nISOR\nC1 1 0.1 0.2 0.3 11 0.02\n")
                .restraints
                .is_empty()
        );
    }
}
