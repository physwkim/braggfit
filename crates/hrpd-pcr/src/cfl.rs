//! Crystal files (.cfl) of the programs around FullProf, by the guides of `Bond_Str` and
//! `GLOpSAnn`.

mod pairs;
mod pawley;
mod search;
mod valence;

use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write;

use hrpd_engine::{
    Body, Image, Internal, Lattice, Link, Phase, Quantity, Restraint, cell_axes, parse_operation,
};
use phasesmith_crystallography::{SpaceGroup, SymmetryOperation, UnitCell};
use phasesmith_io::{space_group_by_hall_symbol, space_group_by_number};

use crate::convert::{
    Matrix, TOLERANCE, Vector, apply, asked_for, between, constants, cross, dot, plain_name,
    space_group, species, sum, times, turn, z_place,
};
use crate::shelx::{Refusal, Structure, at_lines, cif_head};
use crate::text::{Issue, Number};

pub use pairs::{asks_for_pairs, convert_pairs};
pub use pawley::{Rewritten, asks_for_pawley, rewrite_pawley};
pub use search::{asks_for_search, convert_search};

/// Instructions of the crystal that are known and not taken over, by what is said of them.
const LEFT: [(&str, &[&str]); 6] = [
    (
        "they ask for tables, maps or drawings",
        &[
            "BVELPAR",
            "BVRS",
            "HKL_LIM",
            "MAP",
            "RESTRAINS",
            "RESTRAINTS",
            "TITLE",
            "TOL",
        ],
    ),
    (
        "a map of bond valences comes from `hrpd valence-map`",
        &["BVS_MAP"],
    ),
    (
        "distances and angles come from `hrpd geometry`",
        &["DISTANCE", "DMAX"],
    ),
    ("a drawing comes from `hrpd draw`", &["FST_CMD"]),
    (
        "they act where the file is converted into a project",
        &[
            "ALGOR_T",
            "CHARGES",
            "COMMANDS",
            "COORDINATION",
            "DAMIN",
            "EQUAL",
            "FIX",
            "GLOPSANN",
            "HKL-OBS",
            "INITCON",
            "LOCAL_OPTIMIZATION",
            "LOCAL_REF",
            "MIN-DSPACING",
            "OPTIMIZE",
            "PAWLEY",
            "PROFILE-OBS",
            "RADIATION",
            "REF_WITHIN",
            "ROT_WITHIN",
            "SEEDVAL",
            "SIM_ANN",
            "TEMPARM",
            "THRESHOLD",
            "VARY",
            "WAVE",
        ],
    ),
    ("only a name", &["COSTNAM"]),
];
/// Å, for a restraint without one: what the programs put there.
const SIGMA: f64 = 1.0e-4;
/// Å by which an image may miss the distance that a restraint gives it.
const ASTRAY: f64 = 0.5;
/// Å that tell two images apart.
const ALIKE: f64 = 0.02;
/// Å, about a bond: what a radian of an angle is counted as.
const ARM: f64 = 1.5;

/// A line without its comment.
#[derive(Clone, Debug)]
pub struct Statement<'a> {
    pub line: usize,
    /// In upper case.
    pub keyword: String,
    /// The keyword as it stands there.
    first: &'a str,
    pub words: Vec<&'a str>,
}

impl<'a> Statement<'a> {
    pub fn refuse(&self, reason: impl Into<String>) -> Issue {
        Issue::new(self.line, self.keyword.as_str(), reason)
    }

    pub fn number(&self, place: usize, name: &str) -> Result<f64, Issue> {
        let word = self.words.get(place);
        let word = word.ok_or_else(|| self.refuse(format!("{name} is missing")))?;
        value(word).ok_or_else(|| self.refuse(format!("{name}: {word:?} is not a number")))
    }

    pub fn numbers<const N: usize>(&self, from: usize, name: &str) -> Result<[f64; N], Issue> {
        let mut all = [0.0; N];
        for (i, own) in all.iter_mut().enumerate() {
            *own = self.number(from + i, name)?;
        }
        Ok(all)
    }

    pub fn word(&self, place: usize, name: &str) -> Result<&'a str, Issue> {
        let word = self.words.get(place).copied();
        word.ok_or_else(|| self.refuse(format!("{name} is missing")))
    }
}

/// A number whose standard deviation may stand behind it in brackets.
pub fn value(word: &str) -> Option<f64> {
    let own = word.split_once('(').map_or(word, |(own, _)| own);
    Number::parse(own).map(Number::get)
}

#[derive(Clone, Debug)]
pub enum Item<'a> {
    Line(Statement<'a>),
    Block(Block<'a>),
}

/// What stands between `KIND_name` and `END_KIND_name`.
#[derive(Clone, Debug)]
pub struct Block<'a> {
    pub head: Statement<'a>,
    /// Without the name, in upper case.
    pub kind: String,
    pub name: &'a str,
    pub items: Vec<Item<'a>>,
}

impl<'a> Block<'a> {
    pub fn lines(&self) -> impl Iterator<Item = &Statement<'a>> {
        self.items.iter().filter_map(|item| match item {
            Item::Line(line) => Some(line),
            Item::Block(_) => None,
        })
    }

    pub fn blocks(&self, kind: &str) -> impl Iterator<Item = &Block<'a>> {
        self.items.iter().filter_map(move |item| match item {
            Item::Block(block) if block.kind == kind => Some(block),
            _ => None,
        })
    }

    pub fn line(&self, keyword: &str) -> Option<&Statement<'a>> {
        self.lines().find(|line| line.keyword == keyword)
    }
}

fn statements(text: &str) -> Vec<Statement<'_>> {
    let lines = text.lines().enumerate().filter_map(|(i, text)| {
        let end = text.find(['!', '#']).unwrap_or(text.len());
        let mut words = text[..end].split_whitespace();
        let first = words.next()?;
        let mut words: Vec<&str> = words.collect();
        // A line of numbers has no keyword.
        let keyword = if value(first).is_some() {
            words.insert(0, first);
            String::new()
        } else {
            first.to_uppercase()
        };
        Some(Statement {
            line: i + 1,
            keyword,
            first,
            words,
        })
    });
    lines.collect()
}

/// The whole file as one block without a name.
pub fn parse(text: &str) -> Result<Block<'_>, Issue> {
    let all = statements(text);
    let head = Statement {
        line: 1,
        keyword: String::new(),
        first: "",
        words: Vec::new(),
    };
    block(head, "", &all)
}

fn block<'a>(
    head: Statement<'a>,
    name: &'a str,
    all: &[Statement<'a>],
) -> Result<Block<'a>, Issue> {
    let kind = &head.keyword[..head.keyword.len() - name.len()];
    let kind = kind.trim_end_matches('_').to_owned();
    let mut items = Vec::new();
    let mut next = 0;
    while let Some(own) = all.get(next) {
        next += 1;
        if own.keyword.starts_with("END_") {
            return Err(own.refuse("closes what is not open"));
        }
        let end = format!("END_{}", own.keyword);
        let is_end = |line: &Statement| {
            let is_other =
                own.keyword == "EXCLUDED_REGIONS" && line.keyword == "END_EXCLUDED_REGION";
            line.keyword == end || is_other
        };
        let Some(length) = all[next..].iter().position(is_end) else {
            items.push(Item::Line(own.clone()));
            continue;
        };
        let named = ["PHASE_", "PATTERN_", "MOLEX_"]
            .iter()
            .find(|kind| own.keyword.starts_with(*kind))
            .map_or("", |kind| &own.first[kind.len()..]);
        let inside = &all[next..next + length];
        items.push(Item::Block(block(own.clone(), named, inside)?));
        next += length + 1;
    }
    Ok(Block {
        head,
        kind,
        name,
        items,
    })
}

#[derive(Clone, Debug)]
pub struct Atom {
    line: usize,
    pub written: String,
    pub label: String,
    /// As in the tables.
    pub kind: String,
    pub xyz: Vector,
    biso: f64,
    /// m/M times the occupancy.
    occ: f64,
    /// Of its species or of its own column.
    pub charge: Option<f64>,
}

/// One phase.
pub struct Crystal {
    pub name: String,
    cell: UnitCell,
    group: SpaceGroup,
    pub atoms: Vec<Atom>,
    /// With the names that the file gives them.
    pub bodies: Vec<(String, Body)>,
    /// The lines of molecules without a block.
    bare: BTreeSet<usize>,
    pub notes: Vec<Issue>,
}

impl Crystal {
    /// `phase` has the cell and the atoms; without a block of its own it is the whole file.
    pub fn read(name: &str, phase: &Block) -> Result<Self, Issue> {
        let missing =
            |what: &str| Issue::new(phase.head.line, what, "missing: the file has no crystal");
        let cell = phase.line("CELL").ok_or_else(|| missing("Cell"))?;
        let edges: [f64; 6] = cell.numbers(0, "a b c alpha beta gamma")?;
        let mut notes = Vec::new();
        let group = match symmetry(phase)? {
            Some(group) => group,
            None => {
                let reason = "missing; the crystal is taken as P 1";
                notes.push(Issue::new(cell.line, "Spgr", reason));
                space_group("P 1")
                    .expect("a symbol of the tables")
                    .space_group
            }
        };
        let [a, b, c, alpha, beta, gamma] = edges;
        let given = UnitCell {
            a_angstrom: a,
            b_angstrom: b,
            c_angstrom: c,
            alpha_deg: alpha,
            beta_deg: beta,
            gamma_deg: gamma,
        };
        let (_, own): (Lattice, UnitCell) = asked_for(&group, given)
            .ok_or_else(|| cell.refuse("no cell of the space group can be made of it"))?;
        let edges = constants(own);
        if (0..6).any(|i| (edges[i] - constants(given)[i]).abs() > 1.0e-3) {
            let words = edges.map(|v| v.to_string()).join(" ");
            let reason = format!("made to go with the space group: {words}");
            notes.push(Issue::new(cell.line, "Cell", reason));
        }
        let mut made = Self {
            name: name.to_owned(),
            cell: own,
            group,
            atoms: Vec::new(),
            bodies: Vec::new(),
            bare: BTreeSet::new(),
            notes,
        };
        for line in phase.lines().filter(|line| line.keyword == "ATOM") {
            made.atom(line)?;
        }
        for molecule in phase.blocks("MOLEX") {
            let lines: Vec<&Statement> = molecule.lines().collect();
            let kind = molecule.head.word(0, "the kind of coordinates")?;
            made.molecule(&molecule.head, molecule.name, kind, &lines, edges)?;
        }
        made.bare_molecules(phase, edges)?;
        if made.atoms.is_empty() {
            return Err(Issue::new(
                phase.head.line,
                "Atom",
                "the crystal has no atoms",
            ));
        }
        made.occupancies()?;
        Ok(made)
    }

    fn atom(&mut self, line: &Statement) -> Result<(), Issue> {
        let label = line.word(0, "the label")?;
        let kind = line.word(1, "the species")?;
        let xyz = line.numbers(2, "x y z")?;
        let biso = if line.words.len() > 5 {
            line.number(5, "Biso")?
        } else {
            0.0
        };
        let occ = if line.words.len() > 6 {
            line.number(6, "occ")?
        } else {
            f64::NAN
        };
        if line.words.len() > 7 && line.number(7, "the moment")? != 0.0 {
            let reason = "it is no part of the crystal here";
            let item = format!("the moment or spin of {label}");
            self.notes.push(Issue::new(line.line, item, reason));
        }
        self.push(line, label, kind, xyz, [biso, occ])?;
        if line.words.len() > 8 {
            let charge = line.number(8, "the charge")?;
            if let Some(atom) = self.atoms.last_mut().filter(|_| charge != 0.0) {
                atom.charge = Some(charge);
            }
        }
        Ok(())
    }

    /// The label in the project.
    fn push(
        &mut self,
        line: &Statement,
        label: &str,
        kind: &str,
        xyz: Vector,
        [biso, occ]: [f64; 2],
    ) -> Result<String, Issue> {
        let known = if kind.eq_ignore_ascii_case("D") {
            Some("D".to_owned())
        } else {
            species(kind)
        };
        let charge = charge(kind);
        let kind = known.ok_or_else(|| line.refuse(format!("{kind} is not in the tables")))?;
        if self.atoms.iter().any(|atom| atom.written == label) {
            return Err(line.refuse(format!("{label} is there twice")));
        }
        let taken: Vec<String> = self.atoms.iter().map(|atom| atom.label.clone()).collect();
        let own = plain_name(label, "atom", &taken);
        if own != label {
            let reason = format!("is called {own}");
            self.notes.push(Issue::new(line.line, label, reason));
        }
        self.atoms.push(Atom {
            line: line.line,
            written: label.to_owned(),
            label: own.clone(),
            kind,
            xyz,
            biso,
            occ,
            charge,
        });
        Ok(own)
    }

    /// Of files without blocks: the number of atoms says where a molecule ends.
    fn bare_molecules(&mut self, phase: &Block, edges: [f64; 6]) -> Result<(), Issue> {
        let lines: Vec<&Statement> = phase.lines().collect();
        let mut next = 0;
        while let Some(head) = lines.get(next) {
            next += 1;
            if head.keyword != "MOLEX" {
                continue;
            }
            let count = head.number(0, "the number of atoms")?;
            let name = head.word(1, "the name")?;
            let kind = head.word(2, "the kind of coordinates")?;
            // The place, its codewords, the atoms, and the axes where they are given.
            let last = (count.max(0.0) as usize).saturating_add(next + 2);
            let mut own = lines
                .get(next..last)
                .ok_or_else(|| head.refuse("the file ends before its last atom"))?
                .to_vec();
            next = last;
            if let Some(frame) = lines.get(next)
                && frame.keyword == "XYZ_FRAME"
            {
                own.push(frame);
                next += 1;
            }
            self.bare.extend(own.iter().map(|line| line.line));
            self.molecule(head, name, kind, &own, edges)?;
        }
        Ok(())
    }

    fn molecule(
        &mut self,
        head: &Statement,
        name: &str,
        kind: &str,
        lines: &[&Statement],
        edges: [f64; 6],
    ) -> Result<(), Issue> {
        let frame = lines.iter().find(|line| line.keyword == "XYZ_FRAME");
        let mut numeric = lines.iter().filter(|line| line.keyword.is_empty());
        let place = numeric
            .next()
            .ok_or_else(|| head.refuse("the line with its place is missing"))?;
        let centre: Vector = place.numbers(0, "Xc Yc Zc")?;
        let euler: Vector = place.numbers(3, "the angles")?;
        if let Some(own) = place.words.get(6)
            && !own.eq_ignore_ascii_case("P")
            && frame.is_none()
        {
            return Err(place.refuse(format!("angles of the type {own} are not known")));
        }
        if let Some(own) = place.words.get(7)
            && !own.eq_ignore_ascii_case("ISO")
        {
            let reason = "only the isotropic displacements of the atoms are taken over";
            self.notes.push(Issue::new(place.line, *own, reason));
        }
        if let Some(codes) = numeric.next()
            && (0..codes.words.len()).any(|i| codes.number(i, "").is_ok_and(|code| code != 0.0))
        {
            let reason = "codewords of a molecule are not followed";
            self.notes.push(Issue::new(codes.line, name, reason));
        }
        let (to, back) = cell_axes(edges);
        // Columns: the axes of the molecule in those of the engine.
        let turned = match frame {
            Some(frame) => framed(frame, &to)?,
            None => {
                let own = turn([euler[1], euler[0], euler[2]]);
                let columns = transposed(&own).map(|v| from_axes_along_c(v, edges, &to));
                transposed(&columns)
            }
        };
        let z_matrix = match kind.to_uppercase().as_str() {
            "Z" => true,
            "F" => false,
            _ => return Err(head.refuse(format!("coordinates of the kind {kind} are not known"))),
        };
        let mut links = Vec::new();
        let mut places: Vec<Vector> = Vec::new();
        let mut atoms: Vec<Option<String>> = Vec::new();
        let members = lines
            .iter()
            .filter(|line| !line.keyword.is_empty() && line.keyword != "XYZ_FRAME");
        for (i, line) in members.enumerate() {
            let values: Vector = line.numbers(1, "its three coordinates")?;
            let written: [f64; 3] = line.numbers(4, "N1 N2 N3")?;
            let own = if z_matrix {
                let to = connected(line, i, written)?;
                links.push(link(values, &to));
                z_place(&places, values, &to)
            } else {
                apply(&transposed(&turned), apply(&to, between(centre, values)))
            };
            if own.iter().any(|v| !v.is_finite()) {
                return Err(line.refuse("the atoms it refers to are on one line"));
            }
            places.push(own);
            // An atom's label is the first word of its line.
            let species = line.word(0, "the species")?;
            if species.eq_ignore_ascii_case("ZE") {
                atoms.push(None);
                continue;
            }
            let shift = apply(&back, apply(&turned, own));
            let biso = line.number(7, "Biso")?;
            let occ = line.number(8, "Occ")?;
            let label = self.push(line, line.first, species, sum(centre, shift), [biso, occ])?;
            atoms.push(Some(label));
        }
        if atoms.iter().flatten().count() < 2 {
            return Ok(());
        }
        // The Z-matrix of the engine starts along z and goes on in the plane xz.
        let (turned, internal) = if z_matrix {
            let [x, y, z] = transposed(&turned);
            (transposed(&[y, z, x]), Internal::ZMatrix(links))
        } else {
            (turned, Internal::Cartesian(places))
        };
        let mut taken: Vec<String> = self.atoms.iter().map(|atom| atom.label.clone()).collect();
        taken.extend(self.bodies.iter().map(|(_, body)| body.name.clone()));
        let body = Body {
            name: plain_name(name, "body", &taken),
            phase: self.name.clone(),
            atoms,
            internal,
            centre,
            angles: angles(&turned),
            tls: None,
        };
        self.bodies.push((name.to_owned(), body));
        Ok(())
    }

    /// Those of the file count the images of a site too.
    fn occupancies(&mut self) -> Result<(), Issue> {
        let order = self.group.operations().len() as f64;
        let mut orbits = Vec::new();
        for atom in &mut self.atoms {
            let orbit = self.group.expand_sites(&[atom.xyz], TOLERANCE);
            let orbit = orbit
                .map_err(|error| Issue::new(atom.line, &*atom.written, error.to_string()))?
                .fractional_xyz;
            let images = order / orbit.len() as f64;
            // Without one the site is full.
            atom.occ = if atom.occ.is_nan() {
                1.0
            } else {
                atom.occ * images
            };
            orbits.push(orbit);
        }
        let is_at = |orbit: &[Vector], xyz: Vector| {
            orbit.iter().any(|own| {
                let apart = between(xyz, *own);
                apart.iter().all(|v| (v - v.round()).abs() < 1.0e-3)
            })
        };
        let full = self.atoms.iter().map(|atom| {
            let there = self.atoms.iter().zip(&orbits);
            there
                .filter(|(_, orbit)| is_at(orbit, atom.xyz))
                .map(|(own, _)| own.occ)
                .sum::<f64>()
        });
        let fullest = full.fold(0.0, f64::max);
        if fullest > 1.01 {
            for atom in &mut self.atoms {
                atom.occ /= fullest;
            }
            let reason = format!("is {fullest:.4} times m/M; the fullest site is taken as full");
            self.notes
                .push(Issue::new(self.atoms[0].line, "occ", reason));
        }
        Ok(())
    }

    pub fn cif(&self) -> String {
        let mut text = cif_head(&constants(self.cell), &self.group);
        text += "loop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n\
                 _atom_site_fract_y\n_atom_site_fract_z\n_atom_site_occupancy\n\
                 _atom_site_B_iso_or_equiv\n";
        for atom in &self.atoms {
            let [x, y, z] = atom.xyz;
            let _ = writeln!(
                text,
                "{} {} {x:.9} {y:.9} {z:.9} {} {}",
                atom.label,
                atom.kind,
                (atom.occ * 1.0e9).round() / 1.0e9,
                atom.biso
            );
        }
        text
    }

    /// Of `DFIX`, `AFIX` and, at 0° and 180°, `TFIX`.
    pub fn restraints<'a>(
        &mut self,
        lines: impl Iterator<Item = &'a Statement<'a>>,
    ) -> Result<Vec<Restraint>, Issue> {
        let mut wanted = Vec::new();
        let (mut exact, mut turned) = (Vec::new(), Vec::new());
        for line in lines {
            let count = match line.keyword.as_str() {
                "DFIX" => 2,
                "AFIX" => 3,
                "TFIX" => 4,
                _ => continue,
            };
            let target = line.number(0, "the target")?;
            if count == 4 && target.rem_euclid(180.0) != 0.0 {
                turned.push(line.line);
                continue;
            }
            let mut sigma = line.number(1, "sigma")?;
            if sigma == 0.0 {
                sigma = SIGMA;
                exact.push(line.line);
            }
            let mut ends = Vec::new();
            for place in 0..count {
                ends.push(self.end(line, line.word(2 + place, "an atom")?)?);
            }
            wanted.push(Wanted {
                line: line.line,
                target,
                sigma,
                ends,
            });
        }
        if let Some(line) = exact.first() {
            let item = at_lines("a sigma of 0", &exact);
            let reason = format!("taken as {SIGMA}, as the programs do");
            self.notes.push(Issue::new(*line, item, reason));
        }
        if let Some(line) = turned.first() {
            let reason = "not taken over: the guide does not say which way round is positive. A \
                          restraint of a `torsion` holds it, positive for a last bond turned \
                          clockwise";
            let item = at_lines("TFIX", &turned);
            self.notes.push(Issue::new(*line, item, reason));
        }
        let operations = self.operations(&wanted);
        let made = wanted.iter().map(|own| own.restraint(self, &operations));
        Ok(made.collect())
    }

    fn end(&self, line: &Statement, word: &str) -> Result<End, Issue> {
        let known = |label: &str| {
            let is = |atom: &Atom| atom.written.eq_ignore_ascii_case(label);
            self.atoms.iter().position(is)
        };
        if let Some(atom) = known(word) {
            return Ok(End {
                atom,
                number: 1,
                cells: [0; 3],
            });
        }
        let code = |(label, code): (&str, &str)| {
            let atom = known(label)?;
            let (number, cells) = code.split_once('.').unwrap_or((code, "555"));
            let digits: Vec<i32> = cells
                .chars()
                .map(|c| c.to_digit(10).map(|d| d as i32 - 5))
                .collect::<Option<_>>()?;
            let number: usize = number.parse().ok()?;
            (1..=self.group.operations().len())
                .contains(&number)
                .then_some(End {
                    atom,
                    number,
                    cells: digits.try_into().ok()?,
                })
        };
        word.rsplit_once('_')
            .and_then(code)
            .ok_or_else(|| line.refuse(format!("{word} is no atom of the crystal")))
    }

    /// What the numbers of operations stand for. The files count them in the order of the program
    /// that wrote them, which differs between its versions: the distances tell. In a group with
    /// inversion the proper rotations come first, then the others, then each centring of these.
    fn operations(&mut self, wanted: &[Wanted]) -> BTreeMap<usize, SymmetryOperation> {
        let identity = parse_operation("x,y,z").expect("the identity");
        let mut known = BTreeMap::from([(1, identity)]);
        let numbers = wanted
            .iter()
            .flat_map(|own| &own.ends)
            .map(|end| end.number);
        let mut open: Vec<usize> = numbers.filter(|number| *number != 1).collect();
        open.sort_unstable();
        open.dedup();
        let all = self.group.operations().to_vec();
        let turns: BTreeSet<[[i32; 3]; 3]> = all.iter().map(|own| own.rotation()).collect();
        let is_centred = turns.contains(&[[-1, 0, 0], [0, -1, 0], [0, 0, -1]]);
        while let Some(place) = open
            .iter()
            .position(|number| wanted.iter().any(|own| own.shows(*number, &known)))
        {
            let number = open.remove(place);
            let shown: Vec<&Wanted> = wanted
                .iter()
                .filter(|own| own.shows(number, &known))
                .collect();
            let is_proper = (number - 1) % turns.len() < turns.len() / 2;
            let free = |own: &&SymmetryOperation| {
                !known.values().any(|other| other == *own)
                    && (!is_centred || is_proper == (determinant(own.rotation()) > 0))
            };
            let mut tried: Vec<(f64, SymmetryOperation)> = all
                .iter()
                .filter(free)
                .map(|operation| {
                    let mut with = known.clone();
                    with.insert(number, *operation);
                    let misses = shown.iter().map(|own| own.miss(self, &with).powi(2));
                    let mean = misses.sum::<f64>() / shown.len() as f64;
                    (mean.sqrt(), *operation)
                })
                .collect();
            tried.sort_by(|a, b| a.0.total_cmp(&b.0));
            let Some(&(best, operation)) = tried.first() else {
                continue;
            };
            known.insert(number, operation);
            let images = |operation: &SymmetryOperation| -> Vec<Vector> {
                let ends = shown.iter().flat_map(|own| &own.ends);
                ends.filter(|end| end.number == number)
                    .map(|end| end.place(self, operation))
                    .collect()
            };
            let own = images(&operation);
            let differs = |other: &SymmetryOperation| {
                images(other)
                    .iter()
                    .zip(&own)
                    .any(|(a, b)| self.length(between(*a, *b)) > ALIKE)
            };
            let is_doubtful = tried[1..]
                .iter()
                .any(|(miss, other)| miss - best < ALIKE && differs(other));
            if best > ASTRAY || is_doubtful {
                let reason = format!(
                    "taken as {}, with which the coordinates miss its restraints by {best:.2} Å{}",
                    crate::convert::written(operation),
                    if is_doubtful {
                        "; another does as well"
                    } else {
                        ""
                    }
                );
                let item = format!("the operation {number}");
                self.notes.push(Issue::new(shown[0].line, item, reason));
            }
        }
        known
    }

    /// Å.
    fn length(&self, by: Vector) -> f64 {
        let v = apply(&cell_axes(constants(self.cell)).0, by);
        dot(v, v).sqrt()
    }
}

/// An atom of a restraint.
struct End {
    atom: usize,
    /// Of the operation, from 1.
    number: usize,
    cells: [i32; 3],
}

impl End {
    fn place(&self, crystal: &Crystal, operation: &SymmetryOperation) -> Vector {
        // Not brought back into the cell: the cells count from here.
        let xyz = crystal.atoms[self.atom].xyz;
        std::array::from_fn(|i| {
            let row = operation.rotation()[i];
            let turned: f64 = (0..3).map(|j| f64::from(row[j]) * xyz[j]).sum();
            turned + operation.translation()[i].as_f64() + f64::from(self.cells[i])
        })
    }
}

struct Wanted {
    line: usize,
    target: f64,
    sigma: f64,
    ends: Vec<End>,
}

impl Wanted {
    /// Whether it depends on the operation of this number and else on known ones alone.
    fn shows(&self, number: usize, known: &BTreeMap<usize, SymmetryOperation>) -> bool {
        let mut own = self.ends.iter().map(|end| end.number);
        own.clone().any(|n| n == number) && own.all(|n| n == number || known.contains_key(&n))
    }

    /// Å between what it asks for and what the coordinates give.
    fn miss(&self, crystal: &Crystal, known: &BTreeMap<usize, SymmetryOperation>) -> f64 {
        let place = |end: &End| end.place(crystal, &known[&end.number]);
        let places: Vec<Vector> = self.ends.iter().map(place).collect();
        let length = |a: usize, b: usize| crystal.length(between(places[a], places[b]));
        let mut target = self.target.to_radians();
        let found = match places.len() {
            2 => return (length(0, 1) - self.target).abs(),
            3 => {
                let (a, b, c) = (length(0, 1), length(1, 2), length(0, 2));
                (a * a + b * b - c * c) / (2.0 * a * b)
            }
            _ => {
                // The cosine alone: a torsion is taken at 0° and 180° only.
                target = target.cos().acos();
                let square = |a: usize, b: usize| length(a, b).powi(2);
                let (first, axis, last) = (square(0, 1), square(1, 2), square(2, 3));
                let of_first = 0.5 * (square(0, 2) - first - axis);
                let of_last = 0.5 * (square(1, 3) - axis - last);
                let ends = 0.5 * (square(0, 3) + axis - square(0, 2) - square(1, 3));
                let size = (first * axis - of_first.powi(2)) * (axis * last - of_last.powi(2));
                (of_first * of_last - ends * axis) / size.sqrt()
            }
        };
        let angle = found.clamp(-1.0, 1.0).acos();
        ARM * (angle - target).abs()
    }

    fn restraint(
        &self,
        crystal: &Crystal,
        known: &BTreeMap<usize, SymmetryOperation>,
    ) -> Restraint {
        let is_plain = self.ends.iter().any(|end| !known.contains_key(&end.number));
        let image = |end: &End| {
            let label = &crystal.atoms[end.atom].label;
            match known.get(&end.number) {
                Some(operation) if !is_plain => Image::moved(label, operation, end.cells),
                _ => Image::new(label),
            }
        };
        let phase = crystal.name.clone();
        let quantity = match self.ends.as_slice() {
            [a, b] => Quantity::Distance {
                phase,
                atoms: [image(a), image(b)],
            },
            [a, b, c] => Quantity::Angle {
                phase,
                atoms: [image(a), image(b), image(c)],
            },
            [a, b, c, d] => Quantity::Torsion {
                phase,
                atoms: [image(a), image(b), image(c), image(d)],
            },
            _ => unreachable!("a restraint has two to four atoms"),
        };
        Restraint {
            quantity,
            target: self.target,
            sigma: self.sigma,
        }
    }
}

fn symmetry(phase: &Block) -> Result<Option<SpaceGroup>, Issue> {
    let mut found = None;
    for line in phase.lines() {
        let symbol = line.words.join(" ");
        let group = match line.keyword.as_str() {
            "SPGR" | "SPACEG" => match symbol.parse() {
                Ok(number) => space_group_by_number(number).ok(),
                Err(_) => space_group(&symbol),
            },
            "HALL" => space_group_by_hall_symbol(&symbol).ok(),
            "GEN" | "SHUB" | "SSG" | "SUPER" => {
                return Err(line.refuse("only the symbol or number of a space group is read"));
            }
            _ => continue,
        };
        let group = group.ok_or_else(|| line.refuse(format!("{symbol} is no space group")))?;
        found = found.or(Some(group.space_group));
    }
    Ok(found)
}

/// The atoms, from 0, that a line of a Z-matrix refers to.
fn connected(line: &Statement, place: usize, written: [f64; 3]) -> Result<Vec<usize>, Issue> {
    let mut to = Vec::new();
    for own in &written[..place.min(3)] {
        let number = *own as usize;
        if !(1..=place).contains(&number) || to.contains(&(number - 1)) {
            return Err(line.refuse("N1 N2 N3 are not different atoms before it"));
        }
        to.push(number - 1);
    }
    Ok(to)
}

fn link([distance, angle, torsion]: Vector, to: &[usize]) -> Link {
    match *to {
        [] => Link::First,
        [_] => Link::Second { distance },
        [to, _] => Link::Third {
            distance,
            to,
            angle,
        },
        // The programs count the torsion the other way round.
        [a, b, c, ..] => Link::Further {
            distance,
            angle,
            torsion: -torsion,
            to: [a, b, c],
        },
    }
}

fn transposed(m: &Matrix) -> Matrix {
    std::array::from_fn(|i| m.map(|row| row[i]))
}

/// From the axes of the programs, z along c and x along a*, into those of the engine.
fn from_axes_along_c(v: Vector, [a, b, c, alpha, beta, gamma]: [f64; 6], to: &Matrix) -> Vector {
    // Those of the engine for the cell read backwards: its x is along c and its z along a*.
    let (_, back) = cell_axes([c, b, a, gamma, beta, alpha]);
    let [z, y, x] = apply(&back, [v[2], v[1], v[0]]);
    apply(to, [x, y, z])
}

/// The axes of a molecule from three points: z points from the third to the first, and the second
/// is in the plane xz.
fn framed(line: &Statement, to: &Matrix) -> Result<Matrix, Issue> {
    let [along, beside, origin] = [0, 3, 6].map(|from| line.numbers::<3>(from, "the three points"));
    let (along, beside, origin) = (along?, beside?, origin?);
    let unit = |v: Vector| times(v, 1.0 / dot(v, v).sqrt());
    let z = unit(apply(to, between(origin, along)));
    let y = unit(cross(z, apply(to, between(origin, beside))));
    if y.iter().chain(&z).any(|v| !v.is_finite()) {
        return Err(line.refuse("the three points are on one line"));
    }
    Ok(transposed(&[cross(y, z), y, z]))
}

fn determinant([a, b, c]: [[i32; 3]; 3]) -> i32 {
    a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
        + a[2] * (b[0] * c[1] - b[1] * c[0])
}

/// θ, φ, χ of a rotation Rz(φ) Ry(θ) Rz(χ).
fn angles(m: &Matrix) -> Vector {
    let across = m[0][2].hypot(m[1][2]);
    let theta = across.atan2(m[2][2]);
    let (phi, chi) = if across < 1.0e-9 {
        ((m[1][0] * m[2][2].signum()).atan2(m[1][1]), 0.0)
    } else {
        (m[1][2].atan2(m[0][2]), m[2][1].atan2(-m[2][0]))
    };
    [theta, phi, chi].map(f64::to_degrees)
}

/// Of a species as `LA+3`, `O-2` or `Li1+`.
fn charge(kind: &str) -> Option<f64> {
    let kind = kind.trim_start_matches(|c: char| c.is_ascii_alphabetic());
    let sign = kind.find(['+', '-'])?;
    let size = [&kind[..sign], &kind[sign + 1..]].concat();
    let size: f64 = if size.is_empty() {
        1.0
    } else {
        size.parse().ok()?
    };
    Some(if kind[sign..].starts_with('-') {
        -size
    } else {
        size
    })
}

/// The first crystal of a file.
pub fn read(name: &str, text: &str) -> Result<Structure, Refusal> {
    let file = parse(text)?;
    let mut phases = file.blocks("PHASE");
    let own = phases.next().unwrap_or(&file);
    let mut crystal = Crystal::read(name, own)?;
    let mut lines: Vec<&Statement> = own.lines().chain(file.lines()).collect();
    if let Some(search) = file.blocks("GLOPSANN").next() {
        lines.extend(search.lines());
    }
    lines.sort_by_key(|line| line.line);
    lines.dedup_by_key(|line| line.line);
    let restraints = crystal.restraints(lines.iter().copied())?;
    let mut notes: Vec<String> = crystal.notes.iter().map(ToString::to_string).collect();
    if let Some(next) = phases.next() {
        let reason =
            "only the first phase of the file is read; converted into a project it keeps all";
        notes.push(Issue::new(next.head.line, next.name, reason).to_string());
    }
    lines.retain(|line| !crystal.bare.contains(&line.line));
    let asked = valence::commands(&crystal, &lines)?;
    notes.extend(asked.iter().map(ToString::to_string));
    let taken = [&["AFIX", "DFIX", "TFIX"][..], &valence::KEYWORDS].concat();
    let others = left(&file, own, &lines, &taken).into_iter();
    notes.extend(others.map(|(_, named, reason)| match reason {
        Some(reason) => format!("not taken over, {reason}: {named}"),
        None => format!("not known and passed over: {named}"),
    }));
    let phase = Phase::from_cif_text(name, crystal.cif().into())?;
    notes.extend_from_slice(phase.cif_notes());
    Ok(Structure {
        phase,
        ties: Vec::new(),
        restraints,
        bodies: crystal.bodies.into_iter().map(|(_, body)| body).collect(),
        notes,
    })
}

/// What `taken` and the crystal leave over: the first line, the keywords and the reason, which is
/// missing for those that nothing is known of.
fn left(
    file: &Block,
    own: &Block,
    lines: &[&Statement],
    taken: &[&str],
) -> Vec<(usize, String, Option<&'static str>)> {
    let blocks = [file, own].into_iter().flat_map(|block| &block.items);
    let blocks = blocks.filter_map(|item| match item {
        Item::Block(block) => Some((block.kind.clone(), block.head.line)),
        Item::Line(_) => None,
    });
    let crystal = [
        "ATOM",
        "CELL",
        "HALL",
        "MOLEX",
        "PHASE",
        "SPACEG",
        "SPGR",
        "XYZ_FRAME",
        "",
    ];
    let mut every: BTreeMap<String, Vec<usize>> = BTreeMap::new();
    let written = lines.iter();
    for (keyword, line) in blocks.chain(written.map(|own| (own.keyword.clone(), own.line))) {
        if !crystal.contains(&&*keyword) && !taken.contains(&&*keyword) {
            let lines = every.entry(keyword).or_default();
            if !lines.contains(&line) {
                lines.push(line);
            }
        }
    }
    let mut found = Vec::new();
    let mut say = |own: BTreeMap<String, Vec<usize>>, reason| {
        if let Some(first) = own.values().flatten().min() {
            let named = own.iter().map(|(keyword, lines)| at_lines(keyword, lines));
            found.push((*first, named.collect::<Vec<_>>().join(", "), reason));
        }
    };
    for (reason, keywords) in LEFT {
        let own = keywords
            .iter()
            .filter_map(|&keyword| every.remove_entry(keyword));
        say(own.collect(), Some(reason));
    }
    say(every, None);
    found
}

#[cfg(test)]
mod tests {
    use hrpd_engine::{Image, Param, Params, Quantity, State};

    use super::{Structure, read};

    const HEAD: &str = "Title made up\nCell 8.1(2) 6.3 7.2 90 90 90 ! a comment\nSPGR P n m a\n";

    fn made(rest: &str) -> Structure {
        match read("p", &format!("{HEAD}{rest}")) {
            Ok(made) => made,
            Err(error) => panic!("{error}"),
        }
    }

    fn refusal(text: &str) -> String {
        match read("p", text) {
            Ok(_) => panic!("it is read"),
            Err(error) => error.to_string(),
        }
    }

    fn told(made: &Structure, text: &str) -> bool {
        made.notes.iter().any(|note| note.contains(text))
    }

    #[test]
    fn a_crystal_keeps_its_composition() {
        let made = made(
            "Atom Ni NI2+ 0 0 0 0.4 0.5 # color\n\
             atom P1 P5+ 0.37(1) 0.25 0.14 0.5 0.5\n\
             ATOM O1 O-2 0.37 0.06 0.26 0.6 0.5\n\
             ATOM O2 O-2 0.1 0.25 0.4 0.6 0.5 2.0 -2.0\n",
        );
        let sites = made.phase.sites();
        let full: Vec<f64> = sites.iter().map(|site| site.occupancy).collect();
        assert_eq!(full, [1.0, 1.0, 0.5, 1.0]);
        assert_eq!(sites[1].xyz, [0.37, 0.25, 0.14]);
        let u = sites[0].u_iso.unwrap();
        assert!((u * 8.0 * std::f64::consts::PI.powi(2) - 0.4).abs() < 1.0e-9);
        assert!(told(&made, "the moment or spin of O2"));
        assert!(told(&made, "TITLE"));
    }

    #[test]
    fn what_another_command_makes_is_named_with_it() {
        let made = made("Atom Ni Ni 0 0 0 0.4 0.5\nDMAX 3.0\nBVS_MAP 40 40 40\n");
        assert!(told(&made, "`hrpd geometry`: DMAX"));
        assert!(told(&made, "`hrpd valence-map`: BVS_MAP"));
    }

    #[test]
    fn a_number_of_an_operation_is_told_by_the_distances() {
        let atoms = "Atom Ni Ni 0 0 0 0.4 0.5\nAtom O1 O 0.37 0.06 0.26 0.6 1\n";
        // -x+1/2, -y, z-1/2 of O1 by hand; x and y as they stand would be another image.
        let away: [f64; 3] = [0.13 * 8.1, 0.06 * 6.3, 0.24 * 7.2];
        let far = away.iter().map(|v| v * v).sum::<f64>().sqrt();
        let near = 0.12 * 6.3;
        let made = made(&format!(
            "{atoms}DFIX {far:.6} 0.02 Ni O1_2.554\nDFIX {near} 0 O1 O1_2.554\n"
        ));
        let Quantity::Distance { atoms, .. } = &made.restraints[0].quantity else {
            panic!("a distance");
        };
        assert_eq!(atoms[0], Image::parse("Ni x,y,z").unwrap());
        assert_eq!(atoms[1], Image::parse("O1 1/2-x,-y,z-1/2").unwrap());
        assert!((made.restraints[1].sigma - 1.0e-4).abs() < 1.0e-12);
        assert!(told(&made, "a sigma of 0"));
    }

    #[test]
    fn parameters_of_bond_valences_go_to_their_commands() {
        let text = "Atom La La+3 0.1 0.25 0.2\nAtom O O 0.3 0.25 0.4 0.5 0.5 0 -2\n\
                    BVPARM LA+3 O-2 2.1 0.36\nBVEL 27 7 24 LA3+ 14 2.5\nPERCOLATION 3\n";
        let made = made(text);
        let asked = "--charges \"La=3,O=-2\" --pair \"La3+ O2- 2.1 0.36\"";
        assert!(told(
            &made,
            &format!("`hrpd valences` gives the sums, with {asked}")
        ));
        let map = format!("--ion La3+ --step 0.900 --reach 12 {asked}");
        assert!(told(&made, &map) && told(&made, "and --above 2.5"));
        assert!(!told(&made, "passed over"));

        let made = self::made("Atom O O-2 0.3 0.25 0.4\nSOFTBVS\n");
        assert!(told(&made, "with --charges \"O=-2\"; other pairs"));
        let error = refusal(&format!("{HEAD}Atom O O-2 0 0 0\nBVPARM La O-2 2.1\n"));
        assert!(error.contains("La is no ion"));
    }

    #[test]
    fn an_angle_names_three_atoms() {
        let made = made(
            "Atom C1 C 0.1 0.1 0.1 1 1\nAtom C2 C 0.2 0.1 0.1 1 1\nAtom C3 C 0.2 0.2 0.1 1 1\n\
             AFIX 90 0.5 C1 C2 C3\n",
        );
        let Quantity::Angle { atoms, .. } = &made.restraints[0].quantity else {
            panic!("an angle");
        };
        let labels: Vec<&str> = atoms.iter().map(|own| own.label.as_str()).collect();
        assert_eq!(labels, ["C1", "C2", "C3"]);
        assert!((made.restraints[0].target - 90.0).abs() < 1.0e-12);
    }

    fn close(a: [f64; 3], b: [f64; 3], within: f64) {
        let is = (0..3).all(|i| (a[i] - b[i]).abs() < within);
        assert!(is, "{a:?} {b:?}");
    }

    /// The engine puts the atoms of the bodies where the crystal has them.
    fn holds(made: &Structure, cell: [f64; 6]) {
        let phases = [made.phase.clone()];
        let sites = made.phase.sites();
        for body in &made.bodies {
            let own = body.parameters(&phases).unwrap().into_iter();
            let own = own.map(|own| (own.name, own.default));
            let names = ["a", "b", "c", "alpha", "beta", "gamma"].into_iter();
            let cell = names.map(|name| format!("p/{name}")).zip(cell);
            let mut params = Params::new();
            for (name, value) in own.chain(cell) {
                let state = State::Fixed;
                params.insert(name, Param { value, state });
            }
            let placed = body.place(&phases, &params).unwrap();
            for label in body.atoms.iter().flatten() {
                let site = sites.iter().find(|site| site.label == *label).unwrap();
                let at =
                    ["x", "y", "z"].map(|axis| placed.atoms[&format!("p/{label}/{axis}")].value);
                close(at, site.xyz, 1.0e-6);
            }
        }
    }

    const SKEW: [f64; 6] = [7.3, 8.4, 9.1, 80.0, 97.0, 105.0];
    const TRICLINIC: &str = "Cell 7.3 8.4 9.1 80 97 105\n";

    #[test]
    fn a_molecule_becomes_a_body() {
        let text = format!(
            "PHASE_a 1\n{TRICLINIC}Spgr 2\nMOLEX_mol Z 1\n0.2 0.3 0.4 35 70 -20 P ISO\n\
             C1 C 0 0 0 0 0 0 0.5 1\nC2 C 1.4 0 0 1 0 0 0.5 1\nCl3 Cl 1.3 110 0 2 1 0 0.5 1\n\
             O4 O 1.2 120 40 3 2 1 0.5 1\nEND_MOLEX_mol\nEND_PHASE_a\n"
        );
        let made = read("p", &text).unwrap_or_else(|error| panic!("{error}"));
        // By hand from Rz(35) Ry(70) Rz(-20) with z along c and x along a*.
        let known = [
            [0.2, 0.3, 0.4],
            [0.291_521, 0.303_273, 0.272_573],
            [0.243_559, 0.411_488, 0.164_249],
            [0.082_187, 0.424_468, 0.144_435],
        ];
        for (site, at) in made.phase.sites().iter().zip(known) {
            close(site.xyz, at, 2.0e-6);
        }
        assert_eq!(made.phase.sites()[2].label, "Cl3");
        assert_eq!(made.bodies[0].name, "mol");
        holds(&made, SKEW);
    }

    #[test]
    fn a_molecule_of_an_older_file_has_its_axes_from_three_points() {
        let atoms = "0.1 0.2 0.3 0 0 0 P ISO\n0 0 0 0 0 0\n\
                     X1 ZE 0 0 0 0 0 0 0.5 1\nC2 C 0.7 0 0 1 0 0 0.5 1\n\
                     C3 C 1.4 120 0 2 1 0 0.5 1\nC4 C 1.4 120 0 3 2 1 0.5 1\n\
                     XYZ_Frame 0.1 0.2 1.3 1.1 0.2 0.3 0.1 0.2 0.3\n";
        let made = read(
            "p",
            &format!("CELL 8 6 7 90 90 90\nMOLEX 4 ring Z\n{atoms}"),
        )
        .unwrap_or_else(|error| panic!("{error}"));
        assert!(told(&made, "taken as P 1"));
        assert!(!told(&made, "not known"), "{:?}", made.notes);
        let sites = made.phase.sites();
        assert_eq!(sites.len(), 3);
        close(sites[0].xyz, [0.1 + 0.7 / 8.0, 0.2, 0.3], 1.0e-9);
        let across = 1.4 * 60.0_f64.to_radians().sin() / 6.0;
        close(sites[1].xyz, [0.1 + 1.4 / 8.0, 0.2 + across, 0.3], 1.0e-9);
        assert_eq!(made.bodies[0].atoms[0], None);
        holds(&made, [8.0, 6.0, 7.0, 90.0, 90.0, 90.0]);
    }

    #[test]
    fn a_molecule_in_fractional_coordinates_keeps_them() {
        let made = read(
            "p",
            &format!(
                "{TRICLINIC}Spgr P -1\nMOLEX 3 water F\n0.1 0.2 0.3 0 0 0 P ISO\n0 0 0 0 0 0\n\
                 O1 O 0.1 0.2 0.3 0 0 0 0.5 1\nH1 H 0.2 0.2 0.3 0 0 0 0.5 1\n\
                 H2 H 0.1 0.3 0.4 0 0 0 0.5 1\n"
            ),
        )
        .unwrap_or_else(|error| panic!("{error}"));
        close(made.phase.sites()[2].xyz, [0.1, 0.3, 0.4], 1.0e-9);
        holds(&made, SKEW);
    }

    #[test]
    fn what_cannot_be_read_names_its_line() {
        let cell = "Cell 5 5 5 90 90 90\n";
        for (text, own) in [
            ("Title x\n".to_owned(), "Cell"),
            (format!("{cell}Spgr P 1\n"), "no atoms"),
            (format!("{cell}Spgr P 9\nAtom C C 0 0 0\n"), "line 2: SPGR"),
            (format!("{cell}Gen x,y,z\nAtom C C 0 0 0\n"), "line 2: GEN"),
            (format!("{cell}Atom C C 0 0 q\n"), "line 2: ATOM"),
            (
                format!("{cell}Atom C Qq 0 0 0\n"),
                "Qq is not in the tables",
            ),
            (format!("{cell}Atom C C 0 0 0\nEND_PHASE_a\n"), "not open"),
            (
                format!("{cell}Atom C C 0 0 0\nDFIX 1 0.1 C C_9\n"),
                "C_9 is no atom",
            ),
        ] {
            let error = refusal(&text);
            assert!(error.contains(own), "{error}");
        }
        let error = refusal(&format!("{HEAD}Atom C C 0 0 0\nAtom C C 0.1 0 0\n"));
        assert!(error.contains("twice"), "{error}");
    }

    #[test]
    fn a_cell_goes_with_its_group() {
        let text = "Cell 5 5 6 90 90 90\nSpgr F m -3 m\nAtom C C 0 0 0\n";
        let made = read("p", text).unwrap_or_else(|error| panic!("{error}"));
        assert!(told(&made, "5 5 5 90 90 90"), "{:?}", made.notes);
    }
}
