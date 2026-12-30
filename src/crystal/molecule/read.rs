//! Molecules of files: xyz, the connection tables of MDL (V2000 and V3000), PDB, CIF and the `FRAG`
//! blocks of SHELXL.

use std::collections::BTreeSet;
use std::ops::Range;
use std::path::Path;

use crate::pcr::{atomic_number, covalent_radius};
use nalgebra::{Matrix3, Vector3};

use crate::crystal::{CrystalError, lattice, refuse};

/// Å; an atom of a crystal is found again within this.
const SAME: f64 = 0.05;
/// Atoms of a molecule that symmetry builds.
const MOST: usize = 1000;
/// Atoms of a disordered group with a lower occupancy are left out.
const OCCUPIED: f64 = 0.45;
/// Of the sum of two radii; closer atoms are no bonded pair.
const TOO_CLOSE: f64 = 0.5;

#[derive(Clone, Debug, PartialEq)]
pub struct Atom {
    pub label: String,
    pub element: String,
    /// Å
    pub place: Vector3<f64>,
    /// An image, by the symmetry of a crystal, of another atom of the same molecule.
    pub image: bool,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Bond {
    pub atoms: [usize; 2],
    /// `None` where the file has no orders.
    pub single: Option<bool>,
}

/// What stands together in a file, which may be more than one molecule.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Entry {
    pub name: String,
    pub atoms: Vec<Atom>,
    /// Of the file; `None` if they are to be found from the distances.
    pub bonds: Option<Vec<Bond>>,
}

#[derive(Debug, Default)]
pub struct Read {
    pub entries: Vec<Entry>,
    pub warnings: Vec<String>,
}

/// What of a CIF is wanted, and how far a bond reaches beyond the two radii (Å).
pub struct Wanted<'a> {
    pub reach: f64,
    /// Labels; all if empty.
    pub only: &'a [String],
    pub hydrogens: bool,
}

pub fn is_hydrogen(element: &str) -> bool {
    matches!(element, "H" | "D")
}

fn element(word: &str) -> Option<String> {
    let mut letters = word.chars();
    let first = letters.next()?.to_uppercase();
    let name: String = first.chain(letters.flat_map(char::to_lowercase)).collect();
    let name = if name == "T" { "H".into() } else { name };
    atomic_number(&name).map(|_| name)
}

/// Of a label such as C12 or CL1.
pub fn element_of(label: &str) -> Option<String> {
    let letters: String = label
        .chars()
        .take_while(char::is_ascii_alphabetic)
        .collect();
    element(&letters).or_else(|| element(letters.get(..1)?))
}

fn number(word: Option<&str>) -> Option<f64> {
    word?
        .trim()
        .parse()
        .ok()
        .filter(|own: &f64| own.is_finite())
}

fn place<'a>(mut words: impl Iterator<Item = &'a str>) -> Option<Vector3<f64>> {
    let mut next = || number(words.next());
    Some(Vector3::new(next()?, next()?, next()?))
}

impl Entry {
    /// Labels as C1, C2, H1.
    fn numbered(name: &str, atoms: Vec<(String, Vector3<f64>)>, bonds: Option<Vec<Bond>>) -> Self {
        let mut own = Self {
            name: name.trim().to_owned(),
            bonds,
            ..Self::default()
        };
        for (element, place) in atoms {
            let earlier = own.atoms.iter().filter(|atom| atom.element == element);
            own.atoms.push(Atom {
                label: format!("{element}{}", earlier.count() + 1),
                element,
                place,
                image: false,
            });
        }
        own
    }
}

type Lines<'a> = Vec<&'a str>;

fn at<T>(line: usize, reason: &str) -> Result<T, CrystalError> {
    refuse(format!("line {}: {reason}", line + 1))
}

fn field(line: &str, columns: Range<usize>) -> &str {
    let end = columns.end.min(line.len());
    line.get(columns.start.min(end)..end).unwrap_or("").trim()
}

fn xyz(lines: &Lines<'_>) -> Result<Read, CrystalError> {
    let mut read = Read::default();
    let mut start = 0;
    while start < lines.len() {
        if lines[start].trim().is_empty() {
            start += 1;
            continue;
        }
        let Ok(count) = lines[start].trim().parse::<usize>() else {
            return at(start, "the number of atoms is needed");
        };
        let name = lines.get(start + 1).copied().unwrap_or_default();
        let mut atoms = Vec::new();
        for line in (start + 2..).take(count) {
            let Some(text) = lines.get(line) else {
                return at(start, &format!("fewer than {count} atoms follow"));
            };
            let mut words = text.split_whitespace();
            let first = words.next().unwrap_or_default();
            let own = match first.parse::<usize>() {
                Ok(number) => crate::pcr::element(number).map(str::to_owned),
                Err(_) => element_of(first),
            };
            let Some(own) = own else {
                return at(line, &format!("“{first}” is no element"));
            };
            let Some(place) = place(words) else {
                return at(line, "x, y and z are needed");
            };
            atoms.push((own, place));
        }
        read.entries.push(Entry::numbered(name, atoms, None));
        start += count + 2;
    }
    Ok(read)
}

/// One record of a connection table from its first line to the one before `$$$$`.
fn connected(lines: &Lines<'_>, start: usize, end: usize) -> Result<Entry, CrystalError> {
    let name = lines[start];
    let line = |own: usize| (own < end).then(|| lines[own]);
    let Some(counts) = line(start + 3) else {
        return at(start, "the record has no line of counts");
    };
    let drawn = line(start + 1).is_some_and(|own| field(own, 20..22) == "2D");
    let mut atoms = Vec::new();
    let mut bonds = Vec::new();
    let atom = |line: usize, symbol: &str, place: Option<Vector3<f64>>| {
        let Some(place) = place else {
            return at(line, "x, y and z are needed");
        };
        match element(symbol) {
            Some(own) => Ok((own, place)),
            None => at(line, &format!("“{symbol}” is no element")),
        }
    };
    let bond = |line: usize, order: Option<usize>, ends: [Option<usize>; 2], count: usize| {
        let place = |own: Option<usize>| own?.checked_sub(1).filter(|own| *own < count);
        match (order, ends.map(place)) {
            (Some(order), [Some(a), Some(b)]) if a != b => Ok(Bond {
                atoms: [a, b],
                single: Some(order == 1),
            }),
            _ => at(line, "a bond needs its order and two of the atoms"),
        }
    };
    if counts.contains("V3000") {
        let mut statement = String::new();
        let (mut block, mut numbers) = (String::new(), Vec::new());
        for (own, text) in lines.iter().enumerate().take(end).skip(start + 4) {
            let Some(text) = text.strip_prefix("M  V30 ") else {
                continue;
            };
            if let Some(text) = text.strip_suffix('-') {
                statement += text;
                continue;
            }
            statement += text;
            let words: Vec<&str> = statement.split_whitespace().collect();
            let whole = |at: usize| words.get(at)?.parse::<usize>().ok();
            match (words.as_slice(), block.as_str()) {
                (["BEGIN", kind, ..], _) => block = (*kind).to_owned(),
                (["END", ..], _) => block.clear(),
                ([_, symbol, ..], "ATOM") => {
                    numbers.push(whole(0));
                    atoms.push(atom(own, symbol, place(words[2..].iter().copied()))?);
                }
                (_, "BOND") => {
                    let end = |at: usize| {
                        let named = whole(at)?;
                        let own = numbers.iter().position(|own| *own == Some(named))?;
                        Some(own + 1)
                    };
                    bonds.push(bond(own, whole(1), [end(2), end(3)], atoms.len())?);
                }
                _ => {}
            }
            statement.clear();
        }
    } else {
        let count = |columns| field(counts, columns).parse::<usize>().ok();
        let (Some(of_atoms), Some(of_bonds)) = (count(0..3), count(3..6)) else {
            return at(start + 3, "the numbers of atoms and bonds are needed");
        };
        for own in (start + 4..).take(of_atoms) {
            let Some(text) = line(own) else {
                return at(start + 3, &format!("fewer than {of_atoms} atoms follow"));
            };
            let place = place(
                [0..10, 10..20, 20..30]
                    .map(|own| field(text, own))
                    .into_iter(),
            );
            atoms.push(atom(own, field(text, 31..34), place)?);
        }
        for own in (start + 4 + of_atoms..).take(of_bonds) {
            let Some(text) = line(own) else {
                return at(start + 3, &format!("fewer than {of_bonds} bonds follow"));
            };
            let whole = |columns| field(text, columns).parse::<usize>().ok();
            let ends = [whole(0..3), whole(3..6)];
            bonds.push(bond(own, whole(6..9), ends, atoms.len())?);
        }
    }
    if drawn && atoms.len() > 1 {
        let reason = "the coordinates are those of a drawing (2D), not of a molecule in space";
        return at(start + 1, reason);
    }
    Ok(Entry::numbered(name, atoms, Some(bonds)))
}

/// A record that cannot be read is left out where there are others.
fn table(lines: &Lines<'_>) -> Result<Read, CrystalError> {
    let mut read = Read::default();
    let mut refused = Vec::new();
    let mut start = 0;
    while start < lines.len() {
        let ends = (start..lines.len()).find(|own| lines[*own].starts_with("$$$$"));
        let end = ends.unwrap_or(lines.len());
        if lines[start..end].iter().any(|own| !own.trim().is_empty()) {
            match connected(lines, start, end) {
                Ok(own) => read.entries.push(own),
                Err(error) => refused.push(error),
            }
        }
        start = end + 1;
    }
    if read.entries.is_empty()
        && let Some(first) = refused.into_iter().next()
    {
        return Err(first);
    }
    Ok(read)
}

fn pdb(lines: &Lines<'_>, wanted: &Wanted<'_>) -> Result<Read, CrystalError> {
    let mut read = Read::default();
    let mut entry = Entry::default();
    let mut serials = Vec::new();
    let mut links = BTreeSet::new();
    let (mut others, mut ended) = (0, false);
    for (own, text) in lines.iter().enumerate() {
        match field(text, 0..6) {
            "COMPND" | "HEADER" if entry.name.is_empty() => {
                entry.name = field(text, 10..70).to_owned();
            }
            "ENDMDL" => ended = true,
            "ATOM" | "HETATM" if ended => {}
            "ATOM" | "HETATM" => {
                if !matches!(field(text, 16..17), "" | "A" | "1") {
                    others += 1;
                    continue;
                }
                let name = field(text, 12..16);
                let letters = |own| str::trim_start_matches(own, |c: char| c.is_ascii_digit());
                let kind = match field(text, 76..78) {
                    // A name of four that begins with H is a hydrogen, not mercury; else the
                    // symbol ends in column 14.
                    "" if name.len() == 4 && letters(name).starts_with('H') => Some("H".into()),
                    "" => {
                        element(letters(field(text, 12..14))).or_else(|| element_of(letters(name)))
                    }
                    symbol => element(symbol),
                };
                let Some(element) = kind else {
                    return at(own, &format!("no element is known of the atom “{name}”"));
                };
                let columns = [30..38, 38..46, 46..54].map(|own| field(text, own));
                let Some(place) = place(columns.into_iter()) else {
                    return at(own, "x, y and z are needed");
                };
                serials.push(field(text, 6..11));
                entry.atoms.push(Atom {
                    label: name.to_owned(),
                    element,
                    place,
                    image: false,
                });
            }
            "CONECT" => {
                let place = |columns| {
                    let own = field(text, columns);
                    serials.iter().position(|serial| *serial == own)
                };
                let Some(from) = place(6..11) else { continue };
                let to = [11..16, 16..21, 21..26, 26..31].map(place);
                for to in to.into_iter().flatten().filter(|to| *to != from) {
                    links.insert([from.min(to), from.max(to)]);
                }
            }
            _ => {}
        }
    }
    if others > 0 {
        let reason = format!("{others} atoms at alternate places are left out");
        read.warnings.push(reason);
    }
    if ended && lines.iter().filter(|own| own.starts_with("MODEL")).count() > 1 {
        read.warnings.push("only the first model is read".into());
    }
    let mut bonds = near(&entry.atoms, wanted.reach);
    for atoms in links {
        if !bonds.iter().any(|own| own.atoms == atoms) {
            bonds.push(Bond {
                atoms,
                single: None,
            });
        }
    }
    entry.bonds = Some(bonds);
    distinct(&mut entry.atoms);
    read.entries.push(entry);
    Ok(read)
}

/// Gives a number to labels that are there more than once.
/// Blocks from `FRAG` to `FEND`, as SHELXL takes them, or in a library between `<name>` and
/// `</name>`. What is no atom is passed over.
fn fragments(lines: &Lines<'_>) -> Result<Read, CrystalError> {
    let mut read = Read::default();
    let mut name = String::new();
    let mut open: Option<(Entry, Matrix3<f64>)> = None;
    let mut goes_on = false;
    for (line, text) in lines.iter().enumerate() {
        let of_last = std::mem::replace(&mut goes_on, text.ends_with('='));
        let mut words = text.split_whitespace();
        let Some(first) = words.next().filter(|_| !of_last) else {
            continue;
        };
        if first.starts_with('<') {
            close(&mut read, open.take());
            let tag = text.trim().trim_matches(['<', '>']);
            name = tag.strip_prefix('/').map_or(tag, |_| "").to_owned();
        } else if first.eq_ignore_ascii_case("FEND") {
            close(&mut read, open.take());
        } else if first.eq_ignore_ascii_case("FRAG") {
            close(&mut read, open.take());
            let code = words.next().unwrap_or("17");
            let mut cell = [1.0, 1.0, 1.0, 90.0, 90.0, 90.0];
            for (own, word) in cell.iter_mut().zip(words) {
                let Some(value) = number(Some(word)) else {
                    return at(
                        line,
                        "a, b, c, α, β and γ are needed after FRAG and its number",
                    );
                };
                *own = value;
            }
            let axes = axes(cell).or_else(|error| at(line, &error.to_string()))?;
            let name = match name.as_str() {
                "" => format!("FRAG {code}"),
                own => own.to_owned(),
            };
            let entry = Entry {
                name,
                ..Entry::default()
            };
            open = Some((entry, axes));
        } else if let Some((entry, axes)) = &mut open
            && let Some(kind) = words.next().and_then(|own| own.parse::<i32>().ok())
            && let Some(place) = place(words)
        {
            // A type below zero is the atomic number.
            let own = match usize::try_from(-i64::from(kind)) {
                Ok(number) if number > 0 => crate::pcr::element(number).map(str::to_owned),
                _ => element_of(first),
            };
            let Some(element) = own else {
                return at(line, &format!("no element for “{first}”"));
            };
            entry.atoms.push(Atom {
                label: first.to_owned(),
                element,
                place: *axes * place,
                image: false,
            });
        }
    }
    close(&mut read, open);
    if read.entries.is_empty() {
        return refuse("no fragment: FRAG, its number and cell are needed before the atoms");
    }
    Ok(read)
}

fn close(read: &mut Read, open: Option<(Entry, Matrix3<f64>)>) {
    let Some((mut entry, _)) = open else {
        return;
    };
    // Zeros also stand for “not known”.
    let unknown = |own: &Atom| own.place == Vector3::zeros();
    if entry.atoms.iter().filter(|own| unknown(own)).count() > 1 {
        entry.atoms.retain(|own| !unknown(own));
        read.warnings.push(format!(
            "{}: atoms with the coordinates 0 0 0 are left out",
            entry.name
        ));
    }
    distinct(&mut entry.atoms);
    read.entries.push(entry);
}

fn distinct(atoms: &mut [Atom]) {
    let mut taken: BTreeSet<String> = BTreeSet::new();
    for atom in atoms {
        let first = atom.label.clone();
        let mut next = 2;
        while !taken.insert(atom.label.clone()) {
            atom.label = format!("{first}_{next}");
            next += 1;
        }
    }
}

fn bonded(elements: [&str; 2], distance: f64, reach: f64) -> bool {
    /// Å, of an element without one in the table.
    const RADIUS: f64 = 1.6;
    /// Å, beyond twice the largest radius.
    const FAR: f64 = 6.0;
    if distance > FAR + reach {
        return false;
    }
    let [a, b] = elements.map(|own| covalent_radius(own).unwrap_or(RADIUS));
    distance > TOO_CLOSE * (a + b) && distance <= a + b + reach
}

/// The bonds that the distances leave.
pub fn near(atoms: &[Atom], reach: f64) -> Vec<Bond> {
    let mut found = Vec::new();
    for (j, b) in atoms.iter().enumerate() {
        for (i, a) in atoms[..j].iter().enumerate() {
            if bonded([&a.element, &b.element], (a.place - b.place).norm(), reach) {
                found.push(Bond {
                    atoms: [i, j],
                    single: None,
                });
            }
        }
    }
    found
}

pub fn axes(cell: [f64; 6]) -> Result<Matrix3<f64>, CrystalError> {
    lattice::metric(cell)?;
    let geometry = lattice::unit_cell(cell)
        .geometry()
        .map_err(|error| CrystalError::Refused(error.to_string()))?;
    let rows = geometry.direct_basis;
    Ok(Matrix3::from_fn(|i, j| rows[i][j]))
}

struct Site {
    label: String,
    element: String,
    listed: Vector3<f64>,
    orbit: Vec<Vector3<f64>>,
}

/// The sets of bonded atoms that the symmetry of a crystal makes of the atoms of its CIF.
fn cif(text: &str, wanted: &Wanted<'_>) -> Result<(Read, [f64; 6]), CrystalError> {
    let refused = |error: String| CrystalError::Refused(error);
    let given = crate::engine::read_filled(text).map_err(|error| refused(error.to_string()))?;
    let structure = given.structure;
    let own = structure.cell;
    let cell = [
        own.a_angstrom,
        own.b_angstrom,
        own.c_angstrom,
        own.alpha_deg,
        own.beta_deg,
        own.gamma_deg,
    ];
    let axes = axes(cell)?;
    let mut warnings = Vec::new();
    let mut left = Vec::new();
    let mut sites = Vec::new();
    for site in &structure.sites {
        let label = &site.source_label;
        let named = wanted.only.is_empty() || wanted.only.contains(label);
        if !named || (!wanted.hydrogens && is_hydrogen(&site.element_symbol)) {
            continue;
        }
        let group = site.disorder_group.as_deref().map(str::parse::<i32>);
        let second = matches!(group, Some(Ok(own)) if own.abs() > 1);
        if second || site.occupancy < OCCUPIED {
            left.push(label.as_str());
            continue;
        }
        let expanded = (structure.space_group)
            .expand_sites(&[site.fractional_xyz], 1.0e-4)
            .map_err(|error| refused(error.to_string()))?;
        sites.push(Site {
            label: label.clone(),
            element: site.element_symbol.clone(),
            listed: Vector3::from(site.fractional_xyz),
            orbit: (expanded.fractional_xyz.into_iter())
                .map(Vector3::from)
                .collect(),
        });
    }
    if let Some(unknown) = (wanted.only.iter()).find(|label| {
        !structure
            .sites
            .iter()
            .any(|own| own.source_label == **label)
    }) {
        return refuse(format!("the structure has no atom {unknown}"));
    }
    if !left.is_empty() {
        warnings.push(format!(
            "left out, with a lower occupancy or of a further group of the disorder: {}",
            left.join(", ")
        ));
    }
    let mut read = Read {
        warnings,
        ..Read::default()
    };
    let mut taken = vec![false; sites.len()];
    let mut endless = None;
    for first in 0..sites.len() {
        if taken[first] {
            continue;
        }
        match grown(&sites, first, &axes, wanted.reach, &mut taken)? {
            Grown::Molecule(atoms) => read.entries.push(Entry {
                atoms,
                ..Entry::default()
            }),
            Grown::Endless(site) => {
                endless.get_or_insert(site);
            }
        }
    }
    if let Some(site) = endless {
        let reason = format!(
            "the atoms bonded to {} go on without end through the crystal",
            sites[site].label
        );
        if read.entries.iter().all(|own| own.atoms.len() < 2) {
            return refuse(format!(
                "{reason}; name the atoms of the molecule, or let the bonds reach less far"
            ));
        }
        read.warnings.push(format!("{reason} and are left out"));
    }
    Ok((read, cell))
}

enum Grown {
    Molecule(Vec<Atom>),
    /// The site that comes back in another cell.
    Endless(usize),
}

/// All that hangs together with an atom. Atoms where the file lists them come first.
fn grown(
    sites: &[Site],
    first: usize,
    axes: &Matrix3<f64>,
    reach: f64,
    taken: &mut [bool],
) -> Result<Grown, CrystalError> {
    let mut atoms: Vec<Atom> = Vec::new();
    let mut found: Vec<(usize, Vector3<f64>)> = Vec::new();
    // The last is next.
    let mut waiting = vec![(first, sites[first].listed)];
    while let Some((site, place)) = waiting.pop() {
        let mut known = false;
        for (_, other) in found.iter().filter(|own| own.0 == site) {
            let apart = place - other;
            if (axes * apart).norm() < SAME {
                known = true;
                break;
            }
            let whole = apart.map(f64::round);
            if (axes * (apart - whole)).norm() < SAME {
                return Ok(Grown::Endless(site));
            }
        }
        if known {
            continue;
        }
        if found.len() == MOST {
            return refuse(format!("a molecule of more than {MOST} atoms"));
        }
        let own = &sites[site];
        let image = std::mem::replace(&mut taken[site], true);
        let count = found.iter().filter(|own| own.0 == site).count();
        atoms.push(Atom {
            label: match image {
                false => own.label.clone(),
                true => format!("{}_{}", own.label, count + 1),
            },
            element: own.element.clone(),
            place: axes * place,
            image,
        });
        found.push((site, place));
        let (mut listed, mut images) = (Vec::new(), Vec::new());
        for (next, other) in sites.iter().enumerate() {
            for start in &other.orbit {
                let nearest = start - (start - place).map(f64::round);
                for step in 0..27 {
                    let step = [step / 9, step / 3 % 3, step % 3].map(|own| f64::from(own - 1));
                    let there = nearest + Vector3::from(step);
                    let distance = (axes * (there - place)).norm();
                    if bonded([&own.element, &other.element], distance, reach) {
                        let is_listed = (axes * (there - other.listed)).norm() < SAME;
                        let list = if is_listed { &mut listed } else { &mut images };
                        list.push((next, there));
                    }
                }
            }
        }
        waiting.splice(0..0, images);
        waiting.extend(listed);
    }
    Ok(Grown::Molecule(atoms))
}

/// By the ending of the file; the cell is that of a CIF.
pub fn read(
    path: &Path,
    text: &str,
    wanted: &Wanted<'_>,
) -> Result<(Read, Option<[f64; 6]>), CrystalError> {
    let lines: Lines<'_> = text.lines().map(str::trim_end).collect();
    let ending = path.extension().and_then(|own| own.to_str()).unwrap_or("");
    let read = match ending.to_ascii_lowercase().as_str() {
        "xyz" => xyz(&lines)?,
        "mol" | "sdf" | "sd" => table(&lines)?,
        "pdb" | "ent" => pdb(&lines, wanted)?,
        "cif" => {
            let (read, cell) = cif(text, wanted)?;
            return Ok((read, Some(cell)));
        }
        "txt" | "res" | "ins" => fragments(&lines)?,
        "fpdb" => {
            return refuse(
                "the layout of .fpdb is not public; a library is read from .txt or .sdf",
            );
        }
        _ => {
            return refuse(
                "a molecule is read from an .xyz, .mol, .sdf, .pdb or .cif file, or from the \
                 FRAG blocks of a .txt, .res or .ins file",
            );
        }
    };
    Ok((read, None))
}
