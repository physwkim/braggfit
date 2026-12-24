//! Structure files of SHELXL (.ins, .res), by its public list of instructions.

use std::collections::BTreeSet;
use std::fmt::Write;
use std::path::Path;

use hrpd_engine::{
    EngineError, Phase, centring, identity_first, inversion, parse_operation, space_group,
};
use phasesmith_crystallography::{CellGeometry, SpaceGroup, SymmetryOperation, UnitCell};

use crate::convert::written;
use crate::text::Issue;

/// Instructions that say nothing of the structure an atom list starts with: restraints and
/// constraints between atoms among them.
const PASSED: &[&str] = &[
    "ABIN", "ACTA", "ANIS", "ANSC", "ANSR", "BASF", "BIND", "BLOC", "BOND", "BUMP", "CGLS", "CHIV",
    "CONF", "CONN", "DAMP", "DANG", "DEFS", "DELU", "DFIX", "DISP", "EADP", "EQIV", "EXTI", "EXYZ",
    "FLAT", "FMAP", "FREE", "GRID", "HOPE", "HTAB", "ISOR", "L.S.", "LIST", "MERG", "MOLE", "MORE",
    "MPLA", "NCSY", "NEUT", "OMIT", "PLAN", "PRIG", "REM", "RIGU", "RTAB", "SADI", "SAME", "SHEL",
    "SIMU", "SIZE", "STIR", "SUMP", "SWAT", "TEMP", "TIME", "TITL", "TWIN", "TWST", "UNIT", "WGHT",
    "WIGL", "WPDB", "XNPD", "ZERR",
];
/// How near (Å) an atom is taken to be on a special position without `SPEC`.
const NEAR: f64 = 0.2;
const WITHOUT_U: f64 = 0.05;
/// Fractions of a cell by which the engine tells two images of an atom apart.
const APART: f64 = 1.0e-4;

/// A phase from a CIF or, by the ending of the file, from a structure file of SHELXL.
pub fn phase(name: &str, path: &Path) -> Result<Phase, EngineError> {
    let ending = path.extension().and_then(|own| own.to_str()).unwrap_or("");
    if !["ins", "res"]
        .map(|own| ending.eq_ignore_ascii_case(own))
        .contains(&true)
    {
        return Phase::from_cif(name, path);
    }
    let refuse = |error: String| EngineError::Unsupported(format!("{}: {error}", path.display()));
    let bytes = std::fs::read(path).map_err(|error| refuse(error.to_string()))?;
    let cif = cif(&String::from_utf8_lossy(&bytes)).map_err(|issue| refuse(issue.to_string()))?;
    Phase::from_cif_text(name, cif.into())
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

/// The instructions before the end of the atom list: what follows `HKLF` or `END` are peaks of a
/// map and reflections.
fn instructions(text: &str) -> Result<Vec<Instruction<'_>>, Issue> {
    let mut found: Vec<Instruction> = Vec::new();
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
        let is_text = ["TITL", "REM"].contains(&keyword.as_str()) || raw.starts_with('+');
        if is_text && !continued {
            continue;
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
                found.pop();
                return Ok(found);
            }
            "FRAG" => in_fragment = true,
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
    Ok(found)
}

/// Values written as 10m + p: p itself, p held (m = 1), p·fv(m), or p·(fv(−m) − 1) for m < 0.
struct FreeVariables(Vec<f64>);

impl FreeVariables {
    fn value(&self, code: f64) -> Result<f64, String> {
        let variable = (code / 10.0).round();
        let share = code - 10.0 * variable;
        let value = if variable == 0.0 || variable == 1.0 {
            share
        } else {
            let number = variable.abs() as usize;
            let own = (number >= 2).then(|| self.0.get(number - 1)).flatten();
            let own = own.ok_or_else(|| {
                format!("{code} asks for free variable {number}, which FVAR does not give")
            })?;
            share * if variable > 0.0 { *own } else { own - 1.0 }
        };
        Ok((value * 1.0e9).round() / 1.0e9)
    }
}

struct Atom {
    label: String,
    kind: String,
    xyz: [f64; 3],
    /// None for an atom that fills its site.
    occupancy: Option<f64>,
    u: Displacement,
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
    residue: Option<String>,
    near: f64,
}

fn cif(text: &str) -> Result<String, Issue> {
    let all = instructions(text)?;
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
    let group = group(one("LATT")?, &all)?;
    let atoms = atoms(&all, &cell, &group)?;
    Ok(cif_text(&edges, &group, &atoms))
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
    let mut found = Vec::new();
    let mut before = None;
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
                now.residue = (*number != "0").then(|| number.replace(':', ""));
            }
            "SPEC" => now.near = own.numbers(1)?.first().copied().unwrap_or(NEAR),
            "HFIX" => {
                return Err(own.refuse(
                    "hydrogen atoms are left to SHELXL: take the .res file that it writes",
                ));
            }
            "LAUE" => return Err(own.refuse("not supported")),
            keyword if PASSED.contains(&keyword) => {}
            _ => {
                let (mut atom, is_tied) = atom(own, &elements, &variables, &now, before)?;
                if !is_tied {
                    before = Some(atom.u.equivalent(cell));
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

fn whole(own: &Instruction, number: Option<f64>) -> Result<i32, Issue> {
    let number = number.ok_or_else(|| own.refuse("has no number"))?;
    let is_whole = number.fract() == 0.0 && number.abs() < 1.0e6;
    is_whole
        .then_some(number as i32)
        .ok_or_else(|| own.refuse(format!("{number} is no whole number")))
}

/// The atom as it is written, its occupancy still divided by the multiplicity of the site, and
/// whether its displacement is a multiple of that of the atom before.
fn atom(
    own: &Instruction,
    elements: &[String],
    variables: &FreeVariables,
    now: &Setting,
    before: Option<f64>,
) -> Result<(Atom, bool), Issue> {
    let name = own.words[0];
    let kind = own.words.get(1).and_then(|word| word.parse::<usize>().ok());
    let (Some(kind), true) = (kind, name.len() <= 4) else {
        return Err(own.refuse("not an instruction that is known, and no atom"));
    };
    let element = kind.checked_sub(1).and_then(|kind| elements.get(kind));
    let element = element.ok_or_else(|| own.refuse(format!("SFAC has no element {kind}")))?;
    let value = |code: f64| variables.value(code).map_err(|error| own.refuse(error));
    let numbers = own.numbers(2)?;
    let (&[x, y, z], rest) = numbers
        .split_first_chunk()
        .ok_or_else(|| own.refuse("needs x, y and z"))?;
    if now.afix != 0 && [x, y, z] == [0.0; 3] {
        return Err(
            own.refuse("AFIX leaves its place to SHELXL: take the .res file that it writes")
        );
    }
    let mut xyz = [value(x)?, value(y)?, value(z)?];
    for (x, shift) in xyz.iter_mut().zip(now.shift) {
        *x = shift + now.sign * *x;
    }
    let share = now.of_part.or(now.of_afix).or(rest.first().copied());
    let (u, is_tied) = match rest.get(1..).unwrap_or(&[]) {
        &[u11, u22, u33, u23, u13, u12] => {
            let codes = [u11, u22, u33, u23, u13, u12];
            let mut tensor = [0.0; 6];
            for (u, code) in tensor.iter_mut().zip(codes) {
                *u = value(code)?;
            }
            (Displacement::Tensor(tensor), false)
        }
        single @ ([] | [_]) => {
            let code = now
                .u_of_afix
                .or(single.first().copied())
                .unwrap_or(WITHOUT_U);
            if code > -5.0 && code < -0.5 {
                let before = before.ok_or_else(|| {
                    own.refuse(format!(
                        "U {code} is a multiple of that of an atom before, and there is none"
                    ))
                })?;
                (Displacement::Isotropic(-code * before), true)
            } else {
                (Displacement::Isotropic(value(code)?), false)
            }
        }
        _ => return Err(own.refuse("has neither one U nor six")),
    };
    let label = match &now.residue {
        Some(residue) => format!("{name}_{residue}"),
        None => name.to_owned(),
    };
    let occupancy = share.map(value).transpose()?;
    Ok((
        Atom {
            label,
            kind: element.clone(),
            xyz,
            occupancy,
            u,
        },
        is_tied,
    ))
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
    // Shares such as 1/3 are written with five decimals.
    atom.occupancy = occupancy.filter(|own| (own - 1.0).abs() > 1.0e-5 * count);
    match atom.occupancy {
        Some(own_share) if own_share < 0.0 => {
            Err(own.refuse(format!("its occupancy is {own_share}")))
        }
        _ => Ok(()),
    }
}

fn cif_text(edges: &[f64; 6], group: &SpaceGroup, atoms: &[Atom]) -> String {
    let mut text = "data_shelx\n".to_owned();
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
    } in atoms
    {
        let occupancy = occupancy.unwrap_or(1.0);
        let _ = write!(text, "{label} {kind} {x:.9} {y:.9} {z:.9} {occupancy} ");
        match u {
            Displacement::Isotropic(u) => {
                let _ = writeln!(text, "{u} Uiso");
            }
            Displacement::Tensor(tensor) => {
                text += ". Uani\n";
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
        let text = cif(
            "TITL f\nCELL 0.7 5 5 5 90 90 90\nZERR 1 0 0 0 0 0 0\nLATT 4\nSYMM -X, Y, -Z\n\
                        SFAC C\nUNIT 8\nC1 1 0.1 0.2 0.3 11.0 0.02\nEND\n",
        );
        let text = text.unwrap_or_else(|issue| panic!("{issue}"));
        let (_, list) = text.split_once("_operation_xyz\n").unwrap();
        assert!(list.starts_with("'x,y,z'\n"), "{text}");
    }

    const HEAD: &str = "TITL a = made up\nCELL 0.7 5 6 7 90 90 90\nZERR 1 0 0 0 0 0 0\n";

    fn read(rest: &str) -> Phase {
        let cif = cif(&format!("{HEAD}{rest}")).unwrap_or_else(|issue| panic!("{issue}"));
        Phase::from_cif_text("p", cif.into()).unwrap()
    }

    fn refusal(rest: &str) -> String {
        match cif(&format!("{HEAD}{rest}")) {
            Ok(text) => panic!("{text}"),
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
}
