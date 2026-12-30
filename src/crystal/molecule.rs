//! A molecule of a file as a Z-matrix whose torsions turn about bonds.

use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;
use std::path::PathBuf;

use crate::engine::{Internal, Link};
use nalgebra::Vector3;
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};

use crate::crystal::{CrystalError, refuse};

mod body;
mod read;

pub use body::{AsBody, AskBody};

use read::{Atom, Bond, Entry, Wanted, is_hydrogen};

/// Å beyond the sum of two covalent radii.
const REACH: f64 = 0.45;
/// Sine of an angle below which three atoms are on a line.
const ON_A_LINE: f64 = 0.05;
/// Molecules in a text.
const LISTED: usize = 100;

#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct AskMolecule {
    /// .xyz, .mol, .sdf (V2000 and V3000), .pdb or .cif, of which the symmetry completes the
    /// molecules; or a library with the `FRAG` blocks of SHELXL, as .txt, .res or .ins.
    pub file: PathBuf,
    /// Its number, its name or its formula, where the file has more than one; without it they are
    /// listed.
    #[serde(default)]
    pub which: Option<String>,
    /// Of a CIF: only the atoms of these labels.
    #[serde(default)]
    pub atoms: Vec<String>,
    /// Label of the first atom [default: the one with most bonds, nearest to the centre].
    #[serde(default)]
    pub first: Option<String>,
    #[serde(default)]
    pub without_hydrogens: bool,
    /// How far a bond may exceed the sum of the covalent radii, Å [default: 0.45]. A .mol or .sdf
    /// file has its own bonds.
    #[serde(default)]
    pub reach: Option<f64>,
    /// Gives the molecule as a rigid body too.
    #[serde(default)]
    pub body: Option<AskBody>,
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Molecules {
    /// All of the file, or those that agree with what was asked for.
    pub molecules: Vec<Listed>,
    /// If there is only one.
    pub molecule: Option<Molecule>,
    pub body: Option<Box<AsBody>>,
    pub warnings: Vec<String>,
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Listed {
    pub number: usize,
    pub name: String,
    pub formula: String,
    pub atoms: usize,
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Molecule {
    /// Empty for a point without an atom, which a molecule on a line needs.
    pub labels: Vec<String>,
    pub elements: Vec<String>,
    /// Labels of images by symmetry; the crystal already has them.
    pub images: Vec<String>,
    /// Å and degrees; `to` counts from 0.
    pub z_matrix: Vec<Link>,
    /// About bonds that are in no ring and not known to be double.
    pub torsions: Vec<Torsion>,
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Torsion {
    /// Whose torsion in the Z-matrix it is.
    pub atom: String,
    pub about: [String; 2],
    /// Degrees
    pub value: f64,
    /// Labels of the atoms that turn.
    pub turns: Vec<String>,
    /// Nothing but hydrogen turns.
    pub only_hydrogen: bool,
}

/// An atom of a drawing or of a list of its own.
#[derive(Clone, Debug, PartialEq)]
pub struct Given {
    pub label: String,
    pub element: String,
    /// Å; in a crystal with x along a and z along c*.
    pub place: [f64; 3],
    /// By symmetry of an atom that the crystal lists: a point without an atom in the body.
    pub image: bool,
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct AskFragment {
    pub atoms: Vec<Given>,
    /// Pairs of places in `atoms`; without them those that the distances leave.
    pub bonds: Option<Vec<[usize; 2]>>,
    /// Of the crystal that the atoms are in.
    pub cell: Option<[f64; 6]>,
    /// As in [`AskMolecule`], also the two below.
    pub first: Option<String>,
    pub reach: Option<f64>,
    pub body: Option<AskBody>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Fragment {
    pub molecule: Molecule,
    pub body: Option<Box<AsBody>>,
    pub warnings: Vec<String>,
}

/// The elements with their numbers, carbon and hydrogen first.
fn formula<'a>(elements: impl Iterator<Item = &'a str>) -> BTreeMap<(u8, String), usize> {
    let mut counts = BTreeMap::new();
    for own in elements {
        let first = match own {
            "C" => 0,
            "H" => 1,
            _ => 2,
        };
        *counts.entry((first, own.to_owned())).or_default() += 1;
    }
    counts
}

fn written(counts: &BTreeMap<(u8, String), usize>) -> String {
    let words = counts.iter().map(|((_, own), count)| match count {
        1 => own.clone(),
        _ => format!("{own}{count}"),
    });
    words.collect::<Vec<_>>().join(" ")
}

/// Elements in any order, with or without spaces.
fn as_formula(text: &str) -> Option<BTreeMap<(u8, String), usize>> {
    let mut elements = Vec::new();
    let letters: Vec<char> = text.chars().filter(|own| !own.is_whitespace()).collect();
    let mut rest = letters.as_slice();
    while let [first, then @ ..] = rest {
        if !first.is_ascii_uppercase() {
            return None;
        }
        let small = then
            .iter()
            .take_while(|own| own.is_ascii_lowercase())
            .count();
        let digits = then[small..]
            .iter()
            .take_while(|own| own.is_ascii_digit())
            .count();
        let name: String = rest[..=small].iter().collect();
        let count: String = then[small..small + digits].iter().collect();
        crate::pcr::atomic_number(&name)?;
        let count = if count.is_empty() {
            1
        } else {
            count.parse().ok()?
        };
        if count > 10_000 {
            return None;
        }
        elements.extend(std::iter::repeat_n(name, count));
        rest = &then[small + digits..];
    }
    (!elements.is_empty()).then(|| formula(elements.iter().map(String::as_str)))
}

/// Atoms that hang together.
#[derive(Clone, Debug)]
struct Piece {
    name: String,
    atoms: Vec<Atom>,
    bonds: Vec<Bond>,
}

fn pieces(entry: &Entry, hydrogens: bool, reach: f64) -> Vec<Piece> {
    let mut place = vec![None; entry.atoms.len()];
    let mut atoms = Vec::new();
    for (own, atom) in entry.atoms.iter().enumerate() {
        if hydrogens || !is_hydrogen(&atom.element) {
            place[own] = Some(atoms.len());
            atoms.push(atom.clone());
        }
    }
    let bonds = match &entry.bonds {
        Some(own) => (own.iter())
            .filter_map(|bond| {
                let [a, b] = bond.atoms.map(|own| place[own]);
                Some(Bond {
                    atoms: [a?, b?],
                    single: bond.single,
                })
            })
            .collect(),
        None => read::near(&atoms, reach),
    };
    let near = neighbours(atoms.len(), &bonds);
    let mut of = vec![usize::MAX; atoms.len()];
    let mut found: Vec<Piece> = Vec::new();
    for first in 0..atoms.len() {
        if of[first] != usize::MAX {
            continue;
        }
        let mut waiting = vec![first];
        while let Some(own) = waiting.pop() {
            if of[own] == usize::MAX {
                of[own] = found.len();
                waiting.extend(&near[own]);
            }
        }
        found.push(Piece {
            name: entry.name.clone(),
            atoms: Vec::new(),
            bonds: Vec::new(),
        });
    }
    let mut places = Vec::with_capacity(atoms.len());
    for (atom, of) in atoms.into_iter().zip(&of) {
        places.push(found[*of].atoms.len());
        found[*of].atoms.push(atom);
    }
    for bond in bonds {
        found[of[bond.atoms[0]]].bonds.push(Bond {
            atoms: bond.atoms.map(|own| places[own]),
            ..bond
        });
    }
    found
}

fn neighbours(count: usize, bonds: &[Bond]) -> Vec<Vec<usize>> {
    let mut near = vec![Vec::new(); count];
    for Bond { atoms: [a, b], .. } in bonds {
        near[*a].push(*b);
        near[*b].push(*a);
    }
    near
}

fn reach(asked: Option<f64>) -> Result<f64, CrystalError> {
    let reach = asked.unwrap_or(REACH);
    match (0.0..=2.0).contains(&reach) {
        true => Ok(reach),
        false => refuse(format!("a reach of {reach} Å; from 0 to 2 Å has a meaning")),
    }
}

/// The Z-matrix, and the body if one is asked for, of atoms that hang together.
pub fn fragment(asked: &AskFragment) -> Result<Fragment, CrystalError> {
    let reach = reach(asked.reach)?;
    let mut taken = BTreeSet::new();
    for own in asked.atoms.iter().filter(|own| !own.image) {
        if !taken.insert(own.label.clone()) {
            return refuse(format!("two atoms have the label {}", own.label));
        }
    }
    let mut atoms = Vec::with_capacity(asked.atoms.len());
    for own in &asked.atoms {
        if own.label.is_empty() || own.place.iter().any(|v| !v.is_finite()) {
            return refuse("an atom needs a label and a place");
        }
        let mut label = own.label.clone();
        let mut next = 2;
        while own.image && !taken.insert(label.clone()) {
            label = format!("{}_{next}", own.label);
            next += 1;
        }
        atoms.push(Atom {
            label,
            element: own.element.clone(),
            place: own.place.into(),
            image: own.image,
        });
    }
    let mut bonds = BTreeSet::new();
    for &[a, b] in asked.bonds.iter().flatten() {
        if a == b || a.max(b) >= atoms.len() {
            return refuse(format!("no bond is between the atoms {a} and {b}"));
        }
        bonds.insert([a.min(b), a.max(b)]);
    }
    let bonds = bonds.into_iter().map(|atoms| Bond {
        atoms,
        single: None,
    });
    let entry = Entry {
        name: String::new(),
        atoms,
        bonds: asked.bonds.is_some().then(|| bonds.collect()),
    };
    match pieces(&entry, true, reach).as_slice() {
        [] => refuse("no atoms"),
        [only] if only.atoms.len() == 1 => refuse("one atom is no molecule"),
        [only] => finished(
            only,
            asked.cell,
            asked.first.as_deref(),
            asked.body.as_ref(),
        ),
        [one, other, ..] => refuse(format!(
            "the atoms do not hang together: nothing leads from {} to {}",
            one.atoms[0].label, other.atoms[0].label
        )),
    }
}

fn finished(
    piece: &Piece,
    cell: Option<[f64; 6]>,
    first: Option<&str>,
    wanted: Option<&AskBody>,
) -> Result<Fragment, CrystalError> {
    let mut warnings = Vec::new();
    if let Some([a, b]) = too_close(piece) {
        warnings.push(format!("{a} and {b} are too close to be two atoms"));
    }
    let (molecule, places) = built(piece, first)?;
    let mut body = None;
    if let Some(wanted) = wanted {
        let axes = cell.map(read::axes).transpose()?;
        body = Some(Box::new(body::placed(&molecule, &places, axes, wanted)?));
        if axes.is_some() && wanted.cell.is_none() && !molecule.images.is_empty() {
            warnings.push(format!(
                "{} are images by symmetry: in the body they are points without an atom",
                molecule.images.join(", ")
            ));
        }
    }
    Ok(Fragment {
        molecule,
        body,
        warnings,
    })
}

pub fn molecules(asked: &AskMolecule) -> Result<Molecules, CrystalError> {
    let named = |error: String| CrystalError::Refused(format!("{}: {error}", asked.file.display()));
    let text = crate::io::text(&asked.file).map_err(|error| named(error.to_string()))?;
    let reach = reach(asked.reach)?;
    let wanted = Wanted {
        reach,
        only: &asked.atoms,
        hydrogens: !asked.without_hydrogens,
    };
    let (given, cell) =
        read::read(&asked.file, &text, &wanted).map_err(|error| named(error.to_string()))?;
    if cell.is_none() && !asked.atoms.is_empty() {
        return refuse("atoms are chosen by their labels in a CIF only");
    }
    let mut warnings = given.warnings;
    let mut all: Vec<Piece> = (given.entries.iter())
        .flat_map(|entry| pieces(entry, !asked.without_hydrogens, reach))
        .collect();
    let before = all.len();
    all.retain(|own| own.atoms.len() > 1);
    if before > all.len() {
        warnings.push(format!("{} single atoms are left out", before - all.len()));
    }
    if all.is_empty() {
        return Err(named("no atoms that are bonded to each other".into()));
    }
    let stem = asked.file.file_stem().unwrap_or_default().to_string_lossy();
    for own in &mut all {
        if own.name.is_empty() {
            own.name = stem.to_string();
        }
    }
    let formulas: Vec<_> = (all.iter())
        .map(|own| formula(own.atoms.iter().map(|atom| atom.element.as_str())))
        .collect();
    let mut chosen: Vec<usize> = (0..all.len()).collect();
    if let Some(which) = asked.which.as_deref().map(str::trim) {
        chosen = choose(&all, &formulas, which);
        if chosen.is_empty() {
            let reason = format!("none of the {} molecules is “{which}”", all.len());
            return Err(named(reason));
        }
    }
    let molecules = chosen.iter().map(|own| Listed {
        number: own + 1,
        name: all[*own].name.clone(),
        formula: written(&formulas[*own]),
        atoms: all[*own].atoms.len(),
    });
    let (molecule, body) = match (chosen.as_slice(), &asked.body) {
        ([only], wanted) => {
            let first = asked.first.as_deref();
            let own = finished(&all[*only], cell, first, wanted.as_ref())?;
            warnings.extend(own.warnings);
            (Some(own.molecule), own.body)
        }
        (_, None) => (None, None),
        (_, Some(_)) => return refuse("a body is one molecule: say which of them"),
    };
    Ok(Molecules {
        molecules: molecules.collect(),
        molecule,
        body,
        warnings,
    })
}

fn too_close(piece: &Piece) -> Option<[&str; 2]> {
    /// Å
    const SHORT: f64 = 0.6;
    let atoms = &piece.atoms;
    (0..atoms.len()).find_map(|i| {
        let other = (0..i).find(|j| (atoms[i].place - atoms[*j].place).norm() < SHORT)?;
        Some([atoms[other].label.as_str(), atoms[i].label.as_str()])
    })
}

/// By number, else by name, else by formula, else by a part of the name.
fn choose(all: &[Piece], formulas: &[BTreeMap<(u8, String), usize>], which: &str) -> Vec<usize> {
    if let Ok(number) = which.parse::<usize>()
        && (1..=all.len()).contains(&number)
    {
        return vec![number - 1];
    }
    let small = which.to_lowercase();
    let by = |agrees: &dyn Fn(usize) -> bool| -> Vec<usize> {
        (0..all.len()).filter(|own| agrees(*own)).collect()
    };
    let named = by(&|own| all[own].name.to_lowercase() == small);
    if !named.is_empty() {
        return named;
    }
    if let Some(wanted) = as_formula(which) {
        let found = by(&|own| formulas[own] == wanted);
        if !found.is_empty() {
            return found;
        }
    }
    by(&|own| all[own].name.to_lowercase().contains(&small))
}

/// Which bonds are in a ring: those that their ends stay connected without.
fn in_rings(count: usize, bonds: &[Bond]) -> Vec<bool> {
    let near = neighbours(count, bonds);
    let joined = |[from, to]: [usize; 2]| {
        let mut seen = vec![false; count];
        let mut waiting = vec![from];
        seen[from] = true;
        while let Some(own) = waiting.pop() {
            for &next in &near[own] {
                let is_bond = [own, next] == [from, to] || [own, next] == [to, from];
                if !is_bond && !std::mem::replace(&mut seen[next], true) {
                    waiting.push(next);
                }
            }
        }
        seen[to]
    };
    bonds.iter().map(|own| joined(own.atoms)).collect()
}

/// Of the angle at the second place.
fn sine([a, b, c]: [Vector3<f64>; 3]) -> f64 {
    let (one, other) = (a - b, c - b);
    one.cross(&other).norm() / (one.norm() * other.norm())
}

fn angle([a, b, c]: [Vector3<f64>; 3]) -> f64 {
    (a - b).angle(&(c - b)).to_degrees()
}

/// Of the first about the bond of the next two from the last, as [`Link::Further`] has it.
fn torsion([own, first, second, third]: [Vector3<f64>; 4]) -> f64 {
    let (axis, bond, arm) = (first - second, own - first, third - second);
    let normal = axis.cross(&arm);
    let sine = bond.dot(&normal) * axis.norm();
    let cosine = axis.cross(&bond).dot(&normal);
    sine.atan2(cosine).to_degrees()
}

/// The atoms in the order of the Z-matrix, each with the ones it refers to.
struct Tree<'a> {
    piece: &'a Piece,
    near: Vec<Vec<usize>>,
    /// `None` is a point without an atom.
    order: Vec<Option<usize>>,
    places: Vec<Vector3<f64>>,
    /// Of the atoms.
    row: Vec<Option<usize>>,
    /// Row of the atom it hangs on.
    parent: Vec<Option<usize>>,
    to: Vec<[usize; 3]>,
}

impl Tree<'_> {
    fn put(&mut self, atom: Option<usize>, place: Vector3<f64>, parent: usize, to: [usize; 3]) {
        if let Some(own) = atom {
            self.row[own] = Some(self.order.len());
        }
        self.order.push(atom);
        self.places.push(place);
        self.parent.push(Some(parent));
        self.to.push(to);
    }

    fn free(&self, a: usize, b: usize, c: Vector3<f64>) -> bool {
        sine([self.places[a], self.places[b], c]) > ON_A_LINE
    }

    /// Neighbours that have no row yet, heavy ones first.
    fn children(&self, row: usize) -> Vec<usize> {
        let Some(atom) = self.order[row] else {
            return Vec::new();
        };
        let mut own: Vec<usize> = self.near[atom].clone();
        own.retain(|next| self.row[*next].is_none());
        own.sort_by_key(|next| (is_hydrogen(&self.piece.atoms[*next].element), *next));
        own
    }

    /// The third reference of an atom on `parent`, which itself hangs on `before`.
    fn third(&self, parent: usize, before: usize) -> usize {
        let fits = |own: &usize| {
            *own != parent && *own != before && self.free(parent, before, self.places[*own])
        };
        let first = self.parent[before].filter(|own| fits(own));
        let siblings = || (0..self.order.len()).filter(|own| self.parent[*own] == Some(before));
        let ancestors = || std::iter::successors(self.parent[before], |own| self.parent[*own]);
        first
            .or_else(|| siblings().find(|own| fits(own)))
            .or_else(|| ancestors().find(|own| fits(own)))
            .or_else(|| (0..self.order.len()).rev().find(|own| fits(own)))
            .expect("the first three are not on a line")
    }

    fn links(&self) -> Vec<Link> {
        let p = &self.places;
        let rows = (0..p.len()).map(|own| {
            let to = self.to[own];
            let distance = (p[own] - p[to[0]]).norm();
            match own {
                0 => Link::First,
                1 => Link::Second { distance },
                2 => Link::Third {
                    distance,
                    to: to[0],
                    angle: angle([p[own], p[to[0]], p[to[1]]]),
                },
                _ => Link::Further {
                    distance,
                    angle: angle([p[own], p[to[0]], p[to[1]]]),
                    torsion: torsion([p[own], p[to[0]], p[to[1]], p[to[2]]]),
                    to,
                },
            }
        });
        rows.collect()
    }

    fn label(&self, row: usize) -> String {
        self.order[row].map_or(String::new(), |own| self.piece.atoms[own].label.clone())
    }
}

fn first_atom(
    piece: &Piece,
    near: &[Vec<usize>],
    label: Option<&str>,
) -> Result<usize, CrystalError> {
    let atoms = &piece.atoms;
    if let Some(label) = label {
        let own = atoms.iter().position(|own| own.label == label);
        return own
            .ok_or_else(|| CrystalError::Refused(format!("the molecule has no atom {label}")));
    }
    let centre = atoms.iter().map(|own| own.place).sum::<Vector3<f64>>() / atoms.len() as f64;
    let heavy = |own: usize| !is_hydrogen(&atoms[own].element);
    let bonds = |own: usize| near[own].iter().filter(|other| heavy(**other)).count();
    let away = |own: usize| (atoms[own].place - centre).norm();
    let best = (0..atoms.len()).min_by(|a, b| {
        let order = |own: usize| (!heavy(own), std::cmp::Reverse(bonds(own)));
        order(*a)
            .cmp(&order(*b))
            .then(away(*a).total_cmp(&away(*b)))
    });
    Ok(best.expect("a molecule has atoms"))
}

fn tree<'a>(piece: &'a Piece, first: Option<&str>) -> Result<Tree<'a>, CrystalError> {
    let near = neighbours(piece.atoms.len(), &piece.bonds);
    let root = first_atom(piece, &near, first)?;
    let place = |own: usize| piece.atoms[own].place;
    let mut tree = Tree {
        piece,
        near,
        order: vec![Some(root)],
        places: vec![place(root)],
        row: vec![None; piece.atoms.len()],
        parent: vec![None],
        to: vec![[0; 3]],
    };
    tree.row[root] = Some(0);
    let second = tree.children(0)[0];
    tree.put(Some(second), place(second), 0, [0; 3]);
    if piece.atoms.len() == 2 {
        return Ok(tree);
    }
    // The third has to be off the line of the first two: a neighbour of one of them, or a point.
    let third = [0, 1].into_iter().find_map(|parent| {
        let own = (tree.children(parent).into_iter())
            .find(|own| tree.free(parent, 1 - parent, place(*own)))?;
        Some((own, parent))
    });
    match third {
        Some((own, parent)) => tree.put(Some(own), place(own), parent, [parent, 1 - parent, 0]),
        None => {
            let along = place(second) - place(root);
            let least = along.map(f64::abs).imin();
            let across = along.cross(&Vector3::ith(least, 1.0)).normalize();
            tree.put(None, place(root) + across, 0, [0, 1, 0]);
        }
    }
    let mut parent = 0;
    while parent < tree.order.len() {
        let (before, mut leader) = match tree.parent[parent] {
            None => (1, Some(2)),
            Some(before) => {
                let mut rows = 0..tree.order.len();
                let leads = |own: &usize| {
                    tree.parent[*own] == Some(parent)
                        && tree.free(parent, before, tree.places[*own])
                };
                (before, rows.find(leads))
            }
        };
        let mut children = tree.children(parent);
        children.sort_by_key(|own| !tree.free(parent, before, place(*own)));
        for own in children {
            let third = leader.unwrap_or_else(|| tree.third(parent, before));
            tree.put(Some(own), place(own), parent, [parent, before, third]);
            if leader.is_none() && tree.free(parent, before, place(own)) {
                leader = Some(tree.order.len() - 1);
            }
        }
        parent += 1;
    }
    Ok(tree)
}

fn built(
    piece: &Piece,
    first: Option<&str>,
) -> Result<(Molecule, Vec<Vector3<f64>>), CrystalError> {
    let tree = tree(piece, first)?;
    let z_matrix = tree.links();
    let torsions = torsions(&tree, &z_matrix);
    check(&tree, &z_matrix)?;
    let atoms = || {
        tree.order
            .iter()
            .map(|own| own.map(|own| &piece.atoms[own]))
    };
    let text = |own: fn(&Atom) -> &String| -> Vec<String> {
        atoms()
            .map(|atom| atom.map_or(String::new(), |atom| own(atom).clone()))
            .collect()
    };
    let molecule = Molecule {
        labels: text(|own| &own.label),
        elements: text(|own| &own.element),
        images: (atoms().flatten())
            .filter(|own| own.image)
            .map(|own| own.label.clone())
            .collect(),
        z_matrix,
        torsions,
    };
    Ok((molecule, tree.places))
}

/// The matrix has to give back the distances between all atoms and their handedness.
fn check(tree: &Tree<'_>, links: &[Link]) -> Result<(), CrystalError> {
    /// Å
    const AWAY: f64 = 1.0e-4;
    let made = Internal::ZMatrix(links.to_vec())
        .cartesian()
        .map_err(|error| CrystalError::Refused(error.to_string()))?;
    let made: Vec<Vector3<f64>> = made.into_iter().map(Vector3::from).collect();
    let Some(frames) = Frame::of(&tree.places).zip(Frame::of(&made)) else {
        return Ok(());
    };
    let far = (tree.places.iter().zip(&made))
        .any(|(own, made)| (frames.0.inner(own) - frames.1.inner(made)).norm() > AWAY);
    if far {
        return refuse("the Z-matrix does not give the molecule back");
    }
    Ok(())
}

/// Axes of the first three atoms of a Z-matrix: z to the second, x towards the third.
struct Frame {
    origin: Vector3<f64>,
    axes: [Vector3<f64>; 3],
}

impl Frame {
    fn of(places: &[Vector3<f64>]) -> Option<Self> {
        let [first, second, third, ..] = places else {
            return None;
        };
        let z = (second - first).normalize();
        let y = z.cross(&(third - first)).try_normalize(1.0e-6)?;
        Some(Self {
            origin: *first,
            axes: [y.cross(&z), y, z],
        })
    }

    fn inner(&self, place: &Vector3<f64>) -> Vector3<f64> {
        let own = place - self.origin;
        Vector3::from(self.axes.map(|axis| axis.dot(&own)))
    }
}

fn torsions(tree: &Tree<'_>, links: &[Link]) -> Vec<Torsion> {
    let bonds = &tree.piece.bonds;
    let rings = in_rings(tree.piece.atoms.len(), bonds);
    let mut found: Vec<Torsion> = Vec::new();
    let mut seen = Vec::new();
    for (own, link) in links.iter().enumerate() {
        let Link::Further { torsion, to, .. } = link else {
            continue;
        };
        let [parent, before, _] = *to;
        let [Some(a), Some(b)] = [before, parent].map(|own| tree.order[own]) else {
            continue;
        };
        if parent == 0 || seen.contains(&parent) || !tree.free(parent, before, tree.places[own]) {
            continue;
        }
        seen.push(parent);
        let bond = bonds
            .iter()
            .position(|own| own.atoms == [a, b] || own.atoms == [b, a]);
        let Some(bond) = bond.filter(|own| !rings[*own]) else {
            continue;
        };
        // Beyond atoms on a line the turn is that of the whole line.
        let line =
            tree.parent[before].is_some_and(|own| !tree.free(before, parent, tree.places[own]));
        if bonds[bond].single == Some(false) && !line {
            continue;
        }
        let mut turned = vec![false; tree.order.len()];
        for next in own..turned.len() {
            turned[next] = tree.parent[next].is_some_and(|up| up == parent || turned[up]);
        }
        let turns: Vec<usize> = (own..turned.len()).filter(|own| turned[*own]).collect();
        let element = |row: &usize| {
            tree.order[*row].is_some_and(|own| is_hydrogen(&tree.piece.atoms[own].element))
        };
        found.push(Torsion {
            atom: tree.label(own),
            about: [tree.label(before), tree.label(parent)],
            value: *torsion,
            only_hydrogen: turns.iter().all(element),
            turns: turns.iter().map(|own| tree.label(*own)).collect(),
        });
    }
    found
}

impl Molecules {
    pub(crate) fn write(&self, text: &mut String) -> std::fmt::Result {
        for warning in &self.warnings {
            writeln!(text, "warning: {warning}")?;
        }
        for own in self.molecules.iter().take(LISTED) {
            let Listed {
                number,
                name,
                formula,
                atoms,
            } = own;
            writeln!(text, "{number:>4}  {name}: {formula}, {atoms} atoms")?;
        }
        if self.molecules.len() > LISTED {
            writeln!(text, "      and {} more", self.molecules.len() - LISTED)?;
        }
        if let Some(own) = &self.molecule {
            own.write(text)?;
        }
        if let Some(own) = &self.body {
            write!(text, "\n{}", own.input)?;
        }
        Ok(())
    }
}

impl Molecule {
    fn write(&self, text: &mut String) -> std::fmt::Result {
        let label = |own: usize| match self.labels[own].as_str() {
            "" => "(point)",
            label => label,
        };
        let head = ["atom", "", "to", "Å", "angle to", "°", "torsion to", "°"];
        let [a, b, c, d, e, f, g, h] = head;
        writeln!(
            text,
            "\n{a:<8} {b:<2} {c:<8} {d:>8}  {e:<8} {f:>8}  {g:<10} {h:>9}"
        )?;
        for (own, link) in self.z_matrix.iter().enumerate() {
            write!(text, "{:<8} {:<2}", label(own), self.elements[own])?;
            match *link {
                Link::First => {}
                Link::Second { distance } => write!(text, " {:<8} {distance:8.4}", label(0))?,
                Link::Third {
                    distance,
                    to,
                    angle,
                } => write!(
                    text,
                    " {:<8} {distance:8.4}  {:<8} {angle:8.3}",
                    label(to),
                    label(1 - to)
                )?,
                Link::Further {
                    distance,
                    angle,
                    torsion,
                    to: [a, b, c],
                } => write!(
                    text,
                    " {:<8} {distance:8.4}  {:<8} {angle:8.3}  {:<10} {torsion:9.3}",
                    label(a),
                    label(b),
                    label(c)
                )?,
            }
            writeln!(text)?;
        }
        if self.torsions.is_empty() {
            return Ok(());
        }
        writeln!(text, "\ntorsions about bonds outside rings")?;
        for own in &self.torsions {
            let [a, b] = &own.about;
            let turns = match own.only_hydrogen {
                true => " (hydrogen only)".to_owned(),
                false => format!(" ({} atoms turn)", own.turns.len()),
            };
            writeln!(
                text,
                "{:<8} about {a}–{b} {:9.3}°{turns}",
                own.atom, own.value
            )?;
        }
        Ok(())
    }
}
