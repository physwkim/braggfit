//! Searches for a structure as the guide of `GLOpSAnn` describes them.

use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write;

use crate::engine::Internal;
use phasesmith_workflows::SiteCoordinateModel;

use super::{Block, Crystal, Item, Statement, left, parse, read, statements, value};
use crate::pcr::convert::{Conversion, TOLERANCE, constants, directions, plain_name};
use crate::pcr::shelx::Refusal;
use crate::pcr::text::Issue;

/// What the structure file of the project keeps.
const STRUCTURE: [&str; 6] = ["CELL", "SPGR", "SPACEG", "HALL", "ATOM", "XYZ_FRAME"];
/// Å: how far a distance or a least distance may be off during the search.
const LOOSE: f64 = 0.05;
const APART: f64 = 0.1;
/// The same in degrees and neighbours.
const LOOSE_ANGLE: f64 = 2.0;
const FEW_NEIGHBOURS: f64 = 0.5;
/// Valence units. The sums grow steeply as atoms come close: held tighter, they keep most runs
/// from ever getting to the structure.
const VALENCE: f64 = 1.0;
/// e²/Å, for the repulsion of ions of like charge.
const REPULSION: f64 = 1.0;
/// Where a table of bond valence parameters is looked for.
const TABLE: &str = "bvparm.cif";
/// The costs that are contacts here.
const KINDS: [(&str, &str); 6] = [
    ("DIS-", "nearest"),
    ("ANG-", "angle"),
    ("TOR-", "torsion"),
    ("ANTI_BUMP", "apart"),
    ("COORDINATION", "coordination"),
    ("BOND-VALENCE", "valences"),
];
/// Å, where the file has no wavelength.
const WAVELENGTH: [(&str, f64); 3] = [("neutron", 1.0), ("xray", 1.5406), ("electron", 0.0251)];

/// What a parameter of the file does here.
#[derive(Clone, Copy)]
struct Asked {
    limits: Option<[f64; 2]>,
}

struct Search<'a> {
    phase: String,
    crystal: Crystal,
    /// By number, the atoms of the bodies.
    inside: Vec<Option<usize>>,
    /// Every position parameter that can move.
    names: BTreeSet<String>,
    varied: BTreeMap<String, Asked>,
    fixed: BTreeSet<String>,
    ties: BTreeMap<String, String>,
    contacts: Vec<String>,
    notes: Vec<Issue>,
    beside: &'a dyn Fn(&str) -> Option<String>,
}

/// Whether a crystal file (.cfl) says how its structure is to be searched.
pub fn asks_for_search(text: &str) -> bool {
    let of = |line: &Statement| ["HKL-OBS", "OPTIMIZE"].contains(&&*line.keyword);
    statements(text).iter().any(of)
}

/// A project that searches as the crystal file (.cfl) `text` asks for. `beside` has the texts of
/// the files that it names.
pub fn convert_search(
    name: &str,
    text: &str,
    beside: &dyn Fn(&str) -> Option<String>,
) -> Result<Conversion, Issue> {
    let file = parse(text)?;
    let mut phases = file.blocks("PHASE");
    let own = phases.next().unwrap_or(&file);
    let named = Some(own.name).filter(|name| !name.is_empty());
    let phase = plain_name(named.unwrap_or(name), "phase", &[]);
    if let Some(next) = phases.next() {
        return Err(next
            .head
            .refuse("a second phase: a search is for one structure"));
    }
    let crystal = Crystal::read(&phase, own)?;
    let structure = structure(text, &file, own, &crystal);
    let mut search = Search::new(phase, crystal, &structure, beside)?;

    let mut lines: Vec<&Statement> = own.lines().chain(file.lines()).collect();
    if let Some(options) = file.blocks("GLOPSANN").next() {
        lines.extend(options.lines());
    }
    lines.sort_by_key(|line| line.line);
    lines.dedup_by_key(|line| line.line);
    lines.retain(|line| !search.crystal.bare.contains(&line.line));

    for line in &lines {
        search.moves(line)?;
    }
    let commands = file.blocks("COMMANDS").flat_map(|block| {
        let inner = block.blocks("PHASE").flat_map(Block::lines);
        block.lines().chain(inner)
    });
    for line in commands {
        search.moves(line)?;
    }
    search.windows(&lines)?;
    search.finish(&file, own, &lines, structure)
}

/// The lines of the file that say what the crystal is.
fn structure(text: &str, file: &Block, own: &Block, crystal: &Crystal) -> String {
    fn keep(block: &Block, crystal: &Crystal, whole: bool, kept: &mut Vec<(usize, String)>) {
        for item in &block.items {
            match item {
                Item::Line(line) => {
                    let known = STRUCTURE.contains(&&*line.keyword) || line.keyword == "MOLEX";
                    if whole || known || crystal.bare.contains(&line.line) {
                        kept.push((line.line, String::new()));
                    }
                }
                Item::Block(inner) if inner.kind == "MOLEX" => {
                    kept.push((inner.head.line, String::new()));
                    keep(inner, crystal, true, kept);
                    let last = kept.last().map_or(inner.head.line, |last| last.0);
                    kept.push((last, format!("END_{}", inner.head.first)));
                }
                Item::Block(_) => {}
            }
        }
    }
    let mut kept = Vec::new();
    keep(own, crystal, false, &mut kept);
    let lines: Vec<&str> = text.lines().collect();
    let kept = kept.iter().map(|(line, end)| match end.is_empty() {
        true => lines[line - 1].trim(),
        false => end,
    });
    let body = kept.collect::<Vec<_>>().join("\n");
    if std::ptr::eq(file, own) {
        return body + "\n";
    }
    let head = lines[own.head.line - 1].trim();
    format!("{head}\n{body}\nEND_{}\n", own.head.first)
}

impl<'a> Search<'a> {
    fn new(
        phase: String,
        crystal: Crystal,
        structure: &str,
        beside: &'a dyn Fn(&str) -> Option<String>,
    ) -> Result<Self, Issue> {
        let engine = |error: String| Issue::new(1, "the crystal", error);
        let made = read(&phase, structure).map_err(|refusal| match refusal {
            Refusal::Issue(issue) => issue,
            Refusal::Engine(error) => engine(error.to_string()),
        })?;
        let place = |atom: &super::Atom| {
            let holds = |(_, body): &(String, crate::engine::Body)| {
                (body.atoms.iter().flatten()).any(|label| *label == atom.label)
            };
            crystal.bodies.iter().position(holds)
        };
        let inside: Vec<Option<usize>> = crystal.atoms.iter().map(place).collect();
        let mut names = BTreeSet::new();
        let free = crystal
            .atoms
            .iter()
            .zip(&inside)
            .filter(|own| own.1.is_none());
        for (atom, _) in free {
            let site = SiteCoordinateModel::new(&crystal.group, atom.xyz, TOLERANCE)
                .map_err(|error| Issue::new(atom.line, atom.label.as_str(), error.to_string()))?;
            for (axis, _) in directions::<3>(site.basis()) {
                names.insert(format!("{phase}/{}/{}", atom.label, ["x", "y", "z"][axis]));
            }
        }
        for (_, body) in &crystal.bodies {
            let own = body.parameters(std::slice::from_ref(&made.phase));
            let own = own.map_err(|error| engine(error.to_string()))?;
            names.extend(own.into_iter().map(|own| own.name));
        }
        Ok(Self {
            phase,
            notes: crystal.notes.clone(),
            crystal,
            inside,
            names,
            varied: BTreeMap::new(),
            fixed: BTreeSet::new(),
            ties: BTreeMap::new(),
            contacts: Vec::new(),
            beside,
        })
    }

    fn atom(&self, label: &str) -> Option<usize> {
        let is = |atom: &super::Atom| atom.written.eq_ignore_ascii_case(label);
        self.crystal.atoms.iter().position(is)
    }

    fn molecule(&self, word: &str) -> Option<usize> {
        let number = word.to_uppercase().strip_prefix("MOL")?.parse::<usize>();
        let place = number.ok()?.checked_sub(1)?;
        (place < self.crystal.bodies.len()).then_some(place)
    }

    /// The parameters that the words of a line name, and the numbers behind them.
    fn named<'w>(&self, line: &Statement<'w>) -> Result<(Vec<Name>, Vec<&'w str>), Issue> {
        let numbers = line
            .words
            .iter()
            .rev()
            .take_while(|word| value(word).is_some());
        let split = line.words.len() - numbers.count();
        let (words, numbers) = line.words.split_at(split);
        let unknown = |word: &str| line.refuse(format!("{word} is no position of this crystal"));
        let mut names = Vec::new();
        let mut words = words.iter().peekable();
        while let Some(&word) = words.next() {
            let upper = word.to_uppercase();
            if upper == "XYZ" {
                let mut atoms = Vec::new();
                while let Some(atom) = words.peek().and_then(|word| self.atom(word)) {
                    atoms.push(atom);
                    words.next();
                }
                if atoms.is_empty() {
                    let free = |place: &usize| self.inside[*place].is_none();
                    atoms.extend((0..self.inside.len()).filter(free));
                }
                for atom in atoms {
                    names.extend((0..3).map(|axis| Name::Coordinate { atom, axis }));
                }
                continue;
            }
            if let Some((axis, label)) = word.split_once('_')
                && let Some(axis) = ["X", "Y", "Z"]
                    .iter()
                    .position(|own| own.eq_ignore_ascii_case(axis))
                && let Some(atom) = self.atom(label)
            {
                names.push(Name::Coordinate { atom, axis });
                continue;
            }
            // CENTRE MOL1, THETA PHI MOL1, XC_MOL1, TORSION_MOL1 C7 C8 or TORSION_C7_MOL1.
            let (kind, rest) = upper.split_once('_').unwrap_or((&upper, ""));
            if let Some(internal) = INTERNAL.iter().position(|own| own.0 == kind) {
                let (label, molecule) = match rest.rsplit_once('_') {
                    Some((label, molecule)) => (Some(label), molecule),
                    None => (None, rest),
                };
                let body = self.molecule(molecule).ok_or_else(|| unknown(word))?;
                let mut labels: Vec<&str> = label.into_iter().collect();
                if labels.is_empty() {
                    while let Some(next) = words.next_if(|word| self.atom(word).is_some()) {
                        labels.push(next);
                    }
                }
                for label in labels {
                    let atom = self.atom(label).ok_or_else(|| unknown(word))?;
                    names.push(Name::Internal {
                        body,
                        atom,
                        internal,
                    });
                }
                continue;
            }
            let ends = ["CENTRE", "CENTER"];
            let is = |own: &str| {
                PLACED.iter().any(|(name, _)| *name == own) || ends.contains(&own) || own == "EULER"
            };
            if !is(kind) {
                return Err(unknown(word));
            }
            let mut kinds = vec![kind.to_owned()];
            let mut molecule = self.molecule(rest);
            while molecule.is_none() {
                let next = words.next().ok_or_else(|| unknown(word))?;
                molecule = self.molecule(next);
                if molecule.is_none() {
                    let next = next.to_uppercase();
                    if !is(&next) {
                        return Err(unknown(&next));
                    }
                    kinds.push(next);
                }
            }
            let body = molecule.expect("the loop ends with one");
            for kind in kinds {
                let places = match &*kind {
                    "CENTRE" | "CENTER" => 0..3,
                    "EULER" => 3..6,
                    kind => {
                        let place = PLACED.iter().position(|own| own.0 == kind);
                        let place = place.expect("one of them");
                        place..place + 1
                    }
                };
                names.extend(places.map(|place| Name::Placed { body, place }));
            }
        }
        Ok((names, numbers.to_vec()))
    }

    fn parameter(&self, name: Name) -> String {
        let phase = &self.phase;
        let of = |body: usize| &self.crystal.bodies[body].1.name;
        match name {
            Name::Coordinate { atom, axis } => {
                let label = &self.crystal.atoms[atom].label;
                format!("{phase}/{label}/{}", ["x", "y", "z"][axis])
            }
            Name::Placed { body, place } => format!("{phase}/{}/{}", of(body), PLACED[place].1),
            Name::Internal {
                body,
                atom,
                internal,
            } => {
                let label = &self.crystal.atoms[atom].label;
                format!("{phase}/{}/{label}/{}", of(body), INTERNAL[internal].1)
            }
        }
    }

    /// Between the limits of the file and ours.
    fn limits(&mut self, line: usize, name: Name, [low, high]: [f64; 2]) -> Option<[f64; 2]> {
        let whole = match name {
            Name::Coordinate { .. } | Name::Placed { place: 0..3, .. } => 1.0,
            Name::Internal {
                internal: 0 | 1, ..
            } => f64::INFINITY,
            Name::Placed { .. } | Name::Internal { .. } => 360.0,
        };
        if high - low >= whole * (1.0 - 1.0e-9) {
            return None;
        }
        match name {
            Name::Placed { place: 3.., .. } if !self.is_square() => {
                let reason = "limits of an angle of a molecule are not taken over in a cell with \
                              oblique angles, where its angles are others here";
                self.notes
                    .push(Issue::new(line, self.parameter(name), reason));
                None
            }
            // Torsions count the other way round.
            Name::Internal { internal: 2, .. } => Some([-high, -low]),
            _ => Some([low, high]),
        }
    }

    fn is_square(&self) -> bool {
        (constants(self.crystal.cell)[3..].iter()).all(|angle| (angle - 90.0).abs() < 1.0e-9)
    }

    fn moves(&mut self, line: &Statement) -> Result<(), Issue> {
        match line.keyword.as_str() {
            "VARY" => {
                let (names, numbers) = self.named(line)?;
                let given = match numbers[..] {
                    [low, high, ..] => value(low).zip(value(high)).map(|(low, high)| [low, high]),
                    _ => None,
                };
                for name in names {
                    let limits = given.and_then(|given| self.limits(line.line, name, given));
                    self.varied.insert(self.parameter(name), Asked { limits });
                }
            }
            "FIX" => {
                for name in self.named(line)?.0 {
                    self.fixed.insert(self.parameter(name));
                }
            }
            "LIMITS" => {
                let (names, numbers) = self.named(line)?;
                let [low, high, ..] = numbers[..] else {
                    return Err(line.refuse("two limits are needed"));
                };
                let given = [low, high].map(|word| value(word).unwrap_or_default());
                if given[0] >= given[1] {
                    return Err(line.refuse("the lower limit is not below the upper"));
                }
                for name in names {
                    let limits = self.limits(line.line, name, given);
                    let parameter = self.parameter(name);
                    match self.varied.get_mut(&parameter) {
                        Some(own) => own.limits = limits,
                        None => {
                            let reason = "limits of what does not vary do nothing";
                            self.notes.push(Issue::new(line.line, parameter, reason));
                        }
                    }
                }
            }
            "EQUAL" => {
                let (names, numbers) = self.named(line)?;
                let factor = numbers.first().and_then(|word| value(word)).unwrap_or(1.0);
                let [first, second] = names[..] else {
                    return Err(line.refuse("two positions are needed"));
                };
                let [first, second] = [first, second].map(|name| self.parameter(name));
                if self.names.contains(&first) && self.names.contains(&second) && first != second {
                    self.ties
                        .insert(second, format!("{factor:?} * {{{first}}}"));
                } else {
                    let reason = "symmetry holds one of the two already; the tie is left out";
                    self.notes.push(line.refuse(reason));
                }
            }
            _ => {}
        }
        Ok(())
    }

    /// What `REF_WITHIN` and `ROT_WITHIN` leave of the ranges without limits of their own.
    fn windows(&mut self, lines: &[&Statement]) -> Result<(), Issue> {
        let given = |keyword: &str| {
            let line = lines.iter().find(|line| line.keyword == keyword);
            line.map(|line| line.number(0, "the window")).transpose()
        };
        let near = given("REF_WITHIN")?;
        let turned = given("ROT_WITHIN")?.or(near.map(|_| 30.0));
        let edges = constants(self.crystal.cell);
        let mut set = Vec::new();
        for (atom, own) in self.crystal.atoms.iter().enumerate() {
            for (axis, (from, edge)) in own.xyz.into_iter().zip(edges).enumerate() {
                let by = near.map(|d| d / edge);
                set.push((Name::Coordinate { atom, axis }, from, by));
            }
        }
        for (body, (_, own)) in self.crystal.bodies.iter().enumerate() {
            let centre = own.centre.into_iter().zip(edges);
            let centre = centre.map(|(from, edge)| (from, near.map(|d| d / edge)));
            let angles = own.angles.into_iter().map(|from| (from, turned));
            for (place, (from, by)) in centre.chain(angles).enumerate() {
                set.push((Name::Placed { body, place }, from, by));
            }
            let Internal::ZMatrix(links) = &own.internal else {
                continue;
            };
            for (label, link) in own.atoms.iter().zip(links) {
                let atom = label.as_ref().and_then(|label| {
                    (self.crystal.atoms.iter()).position(|atom| atom.label == *label)
                });
                let Some(atom) = atom else { continue };
                use crate::engine::Link;
                let values = match *link {
                    Link::First => vec![],
                    Link::Second { distance } => vec![distance],
                    Link::Third {
                        distance, angle, ..
                    } => vec![distance, angle],
                    Link::Further {
                        distance,
                        angle,
                        torsion,
                        ..
                    } => vec![distance, angle, torsion],
                };
                let by = [near.map(|d| d / 4.0), near.map(|_| 10.0), turned];
                for (internal, from) in values.into_iter().enumerate() {
                    let name = Name::Internal {
                        body,
                        atom,
                        internal,
                    };
                    set.push((name, from, by[internal]));
                }
            }
        }
        for (name, from, by) in set {
            let whole = match name {
                Name::Coordinate { .. } | Name::Placed { place: 0..3, .. } => 0.5,
                _ => 180.0,
            };
            let parameter = self.parameter(name);
            if let Some(by) = by.filter(|by| *by < whole)
                && let Some(Asked { limits }) = self.varied.get_mut(&parameter)
                && limits.is_none()
            {
                *limits = Some([from - by, from + by]);
            }
        }
        Ok(())
    }

    /// Distances of `DFIX` between two atoms, whatever images the file names: which ones they are
    /// is known only when the structure is found.
    fn distances(&mut self, lines: &[Statement]) -> Result<(), Issue> {
        let mut pairs: Vec<([usize; 2], Vec<f64>, f64)> = Vec::new();
        let mut first = None;
        for line in lines.iter().filter(|line| line.keyword == "DFIX") {
            first.get_or_insert(line.line);
            let distance = line.number(0, "the target")?;
            let sigma = line.number(1, "sigma")?;
            let mut atoms = [0; 2];
            for (place, atom) in atoms.iter_mut().enumerate() {
                let word = line.word(2 + place, "an atom")?;
                *atom = self.crystal.end(line, word)?.atom;
            }
            match pairs.iter_mut().find(|own| own.0 == atoms) {
                Some((_, distances, loose)) => {
                    distances.push(distance);
                    *loose = loose.max(sigma);
                }
                None => pairs.push((atoms, vec![distance], sigma)),
            }
        }
        let Some(first) = first else {
            return Ok(());
        };
        for ([atom, to], distances, sigma) in pairs {
            let number = distances.len();
            let mean = distances.iter().sum::<f64>() / number as f64;
            let off = distances
                .iter()
                .map(|d| (d - mean).abs())
                .fold(0.0, f64::max);
            let label = |place: usize| &self.crystal.atoms[place].label;
            self.contacts.push(format!(
                "nearest = {{ atom = {:?}, to = [{:?}], number = {number}, distance = {}, sigma = \
                 {} }}",
                label(atom),
                label(to),
                (mean * 1.0e5).round() / 1.0e5,
                (sigma.max(off).max(LOOSE) * 1.0e5).round() / 1.0e5,
            ));
        }
        let reason = format!(
            "each holds the nearest images of its atoms, whatever symmetry codes stand there; \
             several of the same two atoms count as one with their mean, and none is held closer \
             than {LOOSE} Å while the search runs"
        );
        self.notes.push(Issue::new(first, "DFIX", reason));
        Ok(())
    }

    /// `AFIX` and `TFIX`, among the nearest images as the distances are.
    fn angles(&mut self, lines: &[Statement], keyword: &str) -> Result<(), Issue> {
        let count = if keyword == "AFIX" { 3 } else { 4 };
        let (mut first, mut turned) = (None, Vec::new());
        for line in lines.iter().filter(|line| line.keyword == keyword) {
            let target = line.number(0, "the target")?;
            let sigma = line.number(1, "sigma")?.max(LOOSE_ANGLE);
            let mut atoms = Vec::new();
            for place in 0..count {
                let word = line.word(2 + place, "an atom")?;
                atoms.push(&self.crystal.atoms[self.crystal.end(line, word)?.atom].label);
            }
            if keyword == "TFIX" && target.rem_euclid(180.0) != 0.0 {
                turned.push(line.line);
                continue;
            }
            first.get_or_insert(line.line);
            let kind = if keyword == "AFIX" {
                "angle"
            } else {
                "torsion"
            };
            self.contacts.push(format!(
                "{kind} = {{ atoms = {atoms:?}, {kind} = {target:?}, sigma = {sigma:?} }}"
            ));
        }
        if let Some(first) = first {
            let reason = format!(
                "each holds the nearest images of its atoms, whatever symmetry codes stand there, \
                 and none is held closer than {LOOSE_ANGLE}° while the search runs"
            );
            self.notes.push(Issue::new(first, keyword, reason));
        }
        if let Some(first) = turned.first() {
            let reason = "not taken over: the guide does not say which way round is positive. A \
                          contact `torsion` holds it, positive for a last bond turned clockwise";
            let item = super::at_lines("TFIX", &turned);
            self.notes.push(Issue::new(*first, item, reason));
        }
        Ok(())
    }

    /// By label, of the atoms and of `CHARGES`.
    fn charges(&self, line: Option<&Statement>) -> Result<BTreeMap<String, f64>, Issue> {
        let mut of_kinds = BTreeMap::new();
        if let Some(line) = line {
            for (place, pair) in line.words.chunks(2).enumerate() {
                let kind = super::species(pair[0]);
                let kind = kind.ok_or_else(|| line.refuse(format!("{} is no element", pair[0])))?;
                of_kinds.insert(kind, line.number(2 * place + 1, "a charge")?);
            }
        }
        let own = self.crystal.atoms.iter().filter_map(|atom| {
            let charge = atom.charge.or_else(|| of_kinds.get(&atom.kind).copied());
            Some((atom.label.clone(), charge?))
        });
        Ok(own.collect())
    }

    fn coordination(
        &mut self,
        line: &Statement,
        charges: &BTreeMap<String, f64>,
    ) -> Result<(), Issue> {
        if line.words.len() > self.crystal.atoms.len() {
            return Err(line.refuse("more numbers than atoms"));
        }
        let mut lacking = Vec::new();
        for (place, atom) in self.crystal.atoms.iter().enumerate().take(line.words.len()) {
            let number = line.number(place, "a number")?;
            if number == 0.0 {
                continue;
            }
            let own = charges.get(&atom.label).copied().unwrap_or(0.0);
            let is_opposite = |other: &&super::Atom| {
                let charge = charges.get(&other.label).copied().unwrap_or(0.0);
                own * charge < 0.0
            };
            let to = self.crystal.atoms.iter().filter(is_opposite);
            let to: Vec<&str> = to.map(|other| other.label.as_str()).collect();
            if to.is_empty() {
                lacking.push(atom.label.clone());
                continue;
            }
            self.contacts.push(format!(
                "coordination = {{ atom = {:?}, to = {to:?}, number = {number:?}, sigma = \
                 {FEW_NEIGHBOURS} }}",
                atom.label
            ));
        }
        let reason = format!(
            "each is held to its effective coordination number by the atoms of opposite charge, \
             within {FEW_NEIGHBOURS}"
        );
        self.notes.push(line.refuse(reason));
        if !lacking.is_empty() {
            let reason = "left out: without charges it is open which atoms are to be counted";
            self.notes
                .push(Issue::new(line.line, lacking.join(", "), reason));
        }
        Ok(())
    }

    /// The table that the valences come from, if there is one to take them from.
    /// The charges as an input file has them.
    fn whole(&mut self, costs: &Statement, charges: &BTreeMap<String, f64>) -> Option<String> {
        let reason = if charges.len() < self.crystal.atoms.len() {
            "not every atom has a charge"
        } else if charges.values().any(|charge| charge.fract() != 0.0) {
            "they need whole charges"
        } else {
            let own = charges
                .iter()
                .map(|(label, charge)| format!("{label:?} = {charge:.0}"));
            return Some(own.collect::<Vec<_>>().join(", "));
        };
        let reason = format!("left out of the search: {reason}");
        self.notes
            .push(Issue::new(costs.line, "bond valences", reason));
        None
    }

    fn repulsion(&mut self, costs: &Statement, charges: &str) {
        self.contacts.push(format!(
            "repulsion = {{ charges = {{ {charges} }}, sigma = {REPULSION} }}"
        ));
        let reason = "ions of like charge push each other within 3.2 Å as there, but over each \
                      atom and without the steep part by the radii of the ions: `apart` holds a \
                      least distance";
        self.notes.push(Issue::new(
            costs.line,
            "the Coulomb part of bvs_coulomb",
            reason,
        ));
    }

    fn valences(&mut self, costs: &Statement, charges: &str) -> Option<(String, String)> {
        let Some(table) = (self.beside)(TABLE) else {
            let reason = format!(
                "left out of the search: no parameters come with this program; with the table of \
                 the IUCr as {TABLE} beside this file they are taken over"
            );
            self.notes
                .push(Issue::new(costs.line, "bond valences", reason));
            return None;
        };
        self.contacts.push(format!(
            "valences = {{ charges = {{ {charges} }}, table = {TABLE:?}, sigma = {VALENCE} }}"
        ));
        let reason = format!("every sum is held to its charge within {VALENCE} valence units");
        self.notes
            .push(Issue::new(costs.line, "bond valences", reason));
        Some((TABLE.to_owned(), table))
    }

    fn bumps(&mut self, lines: &[&Statement]) -> Result<(), Issue> {
        let mut first = None;
        for line in lines.iter().filter(|line| line.keyword == "DAMIN") {
            first.get_or_insert(line.line);
            let kinds = [0, 1].map(|place| line.words.get(place).copied().unwrap_or_default());
            let least = line.number(2, "the least distance")?;
            let kinds = kinds.map(|kind| super::species(kind).unwrap_or_else(|| kind.to_owned()));
            let atoms = &self.crystal.atoms;
            let mut found = false;
            for (a, one) in atoms.iter().enumerate() {
                for (b, other) in atoms.iter().enumerate().skip(a) {
                    let is = |x: usize, y: usize| one.kind == kinds[x] && other.kind == kinds[y];
                    if !(is(0, 1) || is(1, 0)) {
                        continue;
                    }
                    found = true;
                    if self.inside[a].is_some() && self.inside[a] == self.inside[b] {
                        let reason = "between atoms of one molecule and its images it is left out";
                        let item = format!("Damin {} {}", one.label, other.label);
                        self.notes.push(Issue::new(line.line, item, reason));
                        continue;
                    }
                    self.contacts.push(format!(
                        "apart = {{ atoms = [{:?}, {:?}], least = {least:?}, sigma = {APART} }}",
                        one.label, other.label
                    ));
                }
            }
            if !found {
                let reason = format!("no atoms of {} and {}", kinds[0], kinds[1]);
                self.notes.push(line.refuse(reason));
            }
        }
        if let Some(first) = first {
            let reason = format!(
                "a distance below the least counts by its square over {APART} Å, one above it not \
                 at all, whatever the power"
            );
            self.notes.push(Issue::new(first, "Damin", reason));
        }
        Ok(())
    }

    fn finish(
        mut self,
        file: &Block,
        own: &Block,
        lines: &[&Statement],
        structure: String,
    ) -> Result<Conversion, Issue> {
        let line = |keyword: &str| lines.iter().rfind(|line| line.keyword == keyword).copied();
        let costs = line("OPTIMIZE");
        let has = |starts: &[&str]| {
            let words = costs.iter().flat_map(|line| &line.words);
            words
                .map(|word| word.to_uppercase())
                .any(|word| starts.iter().any(|own| word.starts_with(own)))
        };

        let list = line("HKL-OBS").ok_or_else(|| {
            let line = costs.map_or(1, |line| line.line);
            let reason = "missing: a search goes by intensities, not by distances alone";
            Issue::new(line, "HKL-OBS", reason)
        })?;
        let radiation = match line("RADIATION") {
            None => {
                let reason = "missing; taken as neutrons";
                self.notes.push(Issue::new(1, "RADIATION", reason));
                "neutron"
            }
            Some(line) => match line.word(0, "the radiation")?.to_uppercase() {
                word if word.starts_with('N') => "neutron",
                word if word.starts_with('X') => "xray",
                word if word.starts_with('E') => "electron",
                word => return Err(line.refuse(format!("{word} is not known"))),
            },
        };
        let profile = has(&["POWDER_"]);
        let points = match line("PROFILE-OBS") {
            Some(line) if profile => Some((line, self.file(line)?)),
            _ if profile => {
                let line = costs.map_or(1, |line| line.line);
                let reason = "missing, which the profile is to be compared with";
                return Err(Issue::new(line, "PROFILE-OBS", reason));
            }
            _ => None,
        };
        let kind = if has(&["FOFC-POWDER"]) || (profile && !has(&["FOBS-", "F2OBS-"])) {
            [0, 1]
        } else if has(&["FOBS-"]) {
            [1, 0]
        } else if has(&["F2OBS-"]) {
            [0, 0]
        } else {
            let line = costs.map_or(list.line, |line| line.line);
            let reason = "none of the measured intensities: a search needs them";
            return Err(Issue::new(line, "OPTIMIZE", reason));
        };
        let wave = line("WAVE").map(|line| line.number(0, "the wavelength"));
        let least = line("MIN-DSPACING").map(|line| line.number(0, "d"));
        let listed = List {
            line: list,
            text: &self.file(list)?,
            kind,
            wavelength: wave.transpose()?,
            least: least.transpose()?,
            cell: constants(self.crystal.cell),
            is_index: points.is_some(),
        };
        let nominal = WAVELENGTH.iter().find(|own| own.0 == radiation);
        let (list_text, wavelength) =
            listed.written(nominal.map_or(1.0, |own| own.1), &mut self.notes)?;

        let named = line("RESTR_FILE");
        let more = named.map(|line| self.file(line)).transpose()?;
        let mut fixed_distances: Vec<Statement> = lines.iter().map(|&line| line.clone()).collect();
        fixed_distances.extend(more.iter().flat_map(|text| statements(text)));
        if has(&["DIS-"]) {
            self.distances(&fixed_distances)?;
        }
        if has(&["ANTI_BUMP"]) {
            self.bumps(lines)?;
        }

        if has(&["ANG-"]) {
            self.angles(&fixed_distances, "AFIX")?;
        }
        if has(&["TOR-"]) {
            self.angles(&fixed_distances, "TFIX")?;
        }
        let charges = self.charges(line("CHARGES"))?;
        match line("COORDINATION") {
            Some(line) if has(&["COORDINATION"]) => self.coordination(line, &charges)?,
            _ => {}
        }
        let mut files = Vec::new();
        if let Some(costs) = costs.filter(|_| has(&["BOND-VALENCE", "BVS_COULOMB"])) {
            let whole = self.whole(costs, &charges);
            files.extend(whole.as_ref().and_then(|own| self.valences(costs, own)));
            if let Some(own) = whole.filter(|_| has(&["BVS_COULOMB"])) {
                self.repulsion(costs, &own);
            }
        }

        let mut options = Vec::new();
        options.extend(costs.and_then(|costs| self.weights(costs)));
        if let Some(line) = line("ALGOR_T") {
            let runs = line.number(1, "Nconf")?.max(1.0);
            let cycles = line.number(2, "nm_cycl")?.max(1.0);
            options.push(format!("runs = {runs:.0}, cycles = {cycles:.0}"));
            if line.words.len() > 4 && line.number(4, "accept%")? > 0.0 {
                let reason = "the last number is not taken over: the steps shrink until about half \
                              of them are accepted, and the search ends when nothing moves any more";
                self.notes.push(line.refuse(reason));
            }
        }
        if let Some(line) = line("TEMPARM") {
            let cooling = line.number(1, "anneal")?;
            if cooling > 0.0 && cooling < 1.0 {
                options.push(format!("cooling = {cooling:?}"));
            }
            let reason = "the first temperature and the number of them are not taken over, as they \
                          go by the size of the costs there: the search finds the first by trial \
                          and cools down until nothing moves, unless `first_temperature` and \
                          `temperatures` say otherwise";
            self.notes.push(line.refuse(reason));
        }
        if let Some(line) = line("SEEDVAL") {
            let seed = line.number(0, "the seed")?;
            if seed > 0.0 {
                options.push(format!("seed = {seed:.0}"));
            }
        }

        let stem = self.phase.clone();
        let mut toml = format!(
            "[instrument]\nradiation = \"{radiation}\"\nwavelength = {wavelength:?}\n\n[[phase]]\n\
             name = \"{stem}\"\ncif = \"{stem}.cfl\"\n"
        );
        if !self.ties.is_empty() {
            toml += "\n[parameters]\n";
            for (name, to) in &self.ties {
                let _ = writeln!(toml, "{name:?} = {{ tie = {to:?} }}");
            }
        }
        let _ = write!(
            toml,
            "\n[search]\nphase = \"{stem}\"\nintensities = \"{stem}.int\"\n"
        );
        if let Some((_, text)) = points {
            let _ = writeln!(toml, "points = \"{stem}.spr\"");
            files.push((format!("{stem}.spr"), text));
        }
        let internal = |name: &str| name.ends_with("/distance") || name.ends_with("/angle");
        let mut still = Vec::new();
        let mut limits = Vec::new();
        for name in &self.names {
            if self.ties.contains_key(name) {
                continue;
            }
            match self.varied.get(name) {
                Some(asked) if !self.fixed.contains(name) => match asked.limits {
                    Some([low, high]) => {
                        let [low, high] = [low, high].map(|v| (v * 1.0e6).round() / 1.0e6);
                        limits.push(format!("{name:?} = [{low:?}, {high:?}]"));
                    }
                    None if internal(name) => {
                        let reason = "a distance or an angle inside a molecule is searched only \
                                      between limits: it stays";
                        self.notes.push(Issue::new(1, name.as_str(), reason));
                    }
                    None => {}
                },
                _ if internal(name) => {}
                _ => still.push(format!("{name:?}")),
            }
        }
        if self.varied.is_empty() {
            return Err(Issue::new(list.line, "VARY", "missing: nothing would move"));
        }
        if !still.is_empty() {
            let _ = writeln!(toml, "fixed = [{}]", still.join(", "));
        }
        if !limits.is_empty() {
            let _ = writeln!(toml, "limits = {{ {} }}", limits.join(", "));
        }
        if !options.is_empty() {
            let _ = writeln!(toml, "options = {{ {} }}", options.join(", "));
        }
        for contact in &self.contacts {
            let _ = write!(toml, "\n[[search.contacts]]\n{contact}\n");
        }
        files.push(("project.toml".to_owned(), toml));
        files.push((format!("{stem}.cfl"), structure));
        files.push((format!("{stem}.int"), list_text));
        self.notes
            .extend(self.unused(file, own, &fixed_distances, lines, &has));
        self.notes.sort_by_key(|note| note.line);
        Ok(Conversion {
            files,
            notes: self.notes,
        })
    }

    fn file(&self, line: &Statement) -> Result<String, Issue> {
        let name = line.word(0, "the file")?;
        (self.beside)(name).ok_or_else(|| line.refuse(format!("{name} is not beside this file")))
    }

    /// The option for the kinds of contacts that are there, and what is said of the costs that count
    /// differently here.
    fn weights(&mut self, costs: &Statement) -> Option<String> {
        let known = ["FOBS-", "F2OBS-", "FOFC-", "POWDER_"];
        let (mut taken, mut lost, mut kinds) = (0, Vec::new(), Vec::new());
        for (place, word) in costs.words.iter().enumerate() {
            if value(word).is_some() {
                continue;
            }
            let upper = word.to_uppercase();
            let own = match KINDS.iter().find(|own| upper.starts_with(own.0)) {
                Some((_, kind)) => vec![*kind],
                None if upper == "BVS_COULOMB" => vec!["valences", "repulsion"],
                None => Vec::new(),
            };
            taken += own.len();
            for (kind, place) in own.iter().zip(place + 1..) {
                let weight = costs.words.get(place).and_then(|word| value(word));
                let is_there = |own: &String| own.starts_with(&format!("{kind} "));
                if self.contacts.iter().any(is_there) {
                    kinds.push((*kind, weight.unwrap_or(1.0)));
                }
            }
            if !own.is_empty() {
                continue;
            }
            if known.iter().any(|own| upper.starts_with(own)) {
                taken += 1;
            } else {
                lost.push(*word);
            }
        }
        if !lost.is_empty() {
            let reason = "no such cost exists here: the search goes without it";
            self.notes
                .push(Issue::new(costs.line, lost.join(", "), reason));
        }
        let reason = "the data count by their σ, as a sum of squares";
        self.notes.push(costs.refuse(reason));
        if taken > 1 {
            let reason = "the weights hold among the contacts, the largest as 1; against the data \
                          they are not taken over: `contact_weight` sets that";
            self.notes.push(costs.refuse(reason));
        }
        let most = kinds.iter().fold(0.0_f64, |most, own| most.max(own.1));
        if most <= 0.0 || kinds.iter().all(|own| own.1 == most) {
            return None;
        }
        let own = kinds.iter().map(|(kind, weight)| {
            let weight = (weight.max(0.0) / most * 1.0e4).round() / 1.0e4;
            format!("{kind} = {weight:?}")
        });
        Some(format!(
            "weights = {{ {} }}",
            own.collect::<Vec<_>>().join(", ")
        ))
    }

    fn unused(
        &self,
        file: &Block,
        own: &Block,
        distances: &[Statement],
        lines: &[&Statement],
        has: &dyn Fn(&[&str]) -> bool,
    ) -> Vec<Issue> {
        let mut notes = Vec::new();
        let mut say = |keywords: &[&str], reason: &str| {
            let of = |line: &&Statement| keywords.contains(&&*line.keyword);
            let found: Vec<&Statement> = distances.iter().filter(of).collect();
            if let Some(first) = found.first() {
                let mut named: Vec<&str> = found.iter().map(|line| line.first).collect();
                named.dedup();
                notes.push(Issue::new(first.line, named.join(", "), reason));
            }
        };
        if !has(&["DIS-"]) {
            say(&["DFIX"], "no cost asks for it: not taken over");
        }
        if !has(&["ANTI_BUMP"]) {
            say(&["DAMIN"], "no cost asks for it: not taken over");
        }
        if !has(&["ANG-"]) {
            say(&["AFIX"], "no cost asks for it: not taken over");
        }
        if !has(&["TOR-"]) {
            say(&["TFIX"], "no cost asks for it: not taken over");
        }
        if !has(&["COORDINATION"]) {
            say(&["COORDINATION"], "no cost asks for it: not taken over");
        }
        say(
            &["INITCON", "LOCAL_OPTIMIZATION", "THRESHOLD", "LOCAL_REF"],
            "every run starts at random and ends with a fit of its best place",
        );
        let mut taken = vec![
            "AFIX",
            "ALGOR_T",
            "CHARGES",
            "COMMANDS",
            "COORDINATION",
            "DAMIN",
            "DFIX",
            "EQUAL",
            "FIX",
            "GLOPSANN",
            "HKL-OBS",
            "INITCON",
            "LIMITS",
            "LOCAL_OPTIMIZATION",
            "LOCAL_REF",
            "MIN-DSPACING",
            "OPTIMIZE",
            "RADIATION",
            "REF_WITHIN",
            "RESTR_FILE",
            "ROT_WITHIN",
            "SEEDVAL",
            "SIM_ANN",
            "TEMPARM",
            "TFIX",
            "THRESHOLD",
            "TITLE",
            "VARY",
            "WAVE",
        ];
        if has(&["POWDER_"]) {
            taken.push("PROFILE-OBS");
        } else {
            say(&["PROFILE-OBS"], "no cost asks for it: not taken over");
            taken.push("PROFILE-OBS");
        }
        for (first, named, reason) in left(file, own, lines, &taken) {
            let reason = reason.map_or("not known and passed over".to_owned(), |reason| {
                format!("not taken over: {reason}")
            });
            notes.push(Issue::new(first, named, reason));
        }
        notes
    }
}

const PLACED: [(&str, &str); 6] = [
    ("XC", "x"),
    ("YC", "y"),
    ("ZC", "z"),
    // The programs turn about z by Theta and then about y by Phi.
    ("PHI", "theta"),
    ("THETA", "phi"),
    ("CHI", "chi"),
];
const INTERNAL: [(&str, &str); 3] = [
    ("DIST", "distance"),
    ("ANGLE", "angle"),
    ("TORSION", "torsion"),
];

/// A parameter of the file.
#[derive(Clone, Copy)]
enum Name {
    Coordinate {
        atom: usize,
        axis: usize,
    },
    /// By place in [`PLACED`].
    Placed {
        body: usize,
        place: usize,
    },
    /// By place in [`INTERNAL`].
    Internal {
        body: usize,
        atom: usize,
        internal: usize,
    },
}

/// The measured intensities.
struct List<'a> {
    line: &'a Statement<'a>,
    text: &'a str,
    /// What our reader is to take the values for: |F| or not, and a crystal or sums of |F|.
    kind: [u8; 2],
    wavelength: Option<f64>,
    /// Å.
    least: Option<f64>,
    cell: [f64; 6],
    /// Whether another file counts its reflections.
    is_index: bool,
}

impl List<'_> {
    /// The program goes by the cost, not by what the head of the list says.
    fn written(&self, nominal: f64, notes: &mut Vec<Issue>) -> Result<(String, f64), Issue> {
        let lines: Vec<&str> = self.text.lines().collect();
        let formatted = lines
            .get(1)
            .is_some_and(|line| line.trim_start().starts_with('('));
        let head = lines.get(2).filter(|_| formatted);
        let own = head.and_then(|line| value(line.split_whitespace().next()?));
        let wavelength = self.wavelength.or(own.filter(|own| *own > 0.0));
        let wavelength = wavelength.unwrap_or_else(|| {
            let reason = format!("missing; taken as {nominal} Å");
            notes.push(Issue::new(1, "WAVE", reason));
            nominal
        });
        let [amplitude, sum] = self.kind;
        let head = format!("{wavelength} {amplitude} {sum}");
        let (mut text, rows) = if formatted {
            (format!("{}\n{}\n{head}\n", lines[0], lines[1]), &lines[3..])
        } else {
            let title = "Reflections: h, k, l, value, sigma";
            (format!("{title}\n(3i5,2f16.5)\n{head}\n"), &lines[..])
        };
        let mut kept = Vec::new();
        let mut waiting = Vec::new();
        let mut dropped = 0;
        let mut without = 0;
        for row in rows.iter().filter(|row| !row.trim().is_empty()) {
            let (hkl, row, value) = if formatted {
                let hkl = self.formatted(lines[1], row);
                let hkl = hkl.ok_or_else(|| self.refuse("a line does not follow its format"))?;
                let rest: Vec<&str> = row.split_whitespace().collect();
                let first = rest.iter().find(|word| word.contains('.'));
                let first = first.and_then(|word| value(word)).unwrap_or(1.0);
                (hkl, (*row).to_owned(), first)
            } else {
                let end = row.find(['!', '#']).unwrap_or(row.len());
                let words: Vec<f64> = row[..end].split_whitespace().map_while(value).collect();
                let [h, k, l, value, ref rest @ ..] = words[..] else {
                    if kept.is_empty() && dropped == 0 {
                        continue;
                    }
                    return Err(self.refuse(format!("{row:?} is not h, k, l and a value")));
                };
                let sigma = rest.first().copied().filter(|sigma| *sigma > 0.0);
                if sigma.is_none() && value >= 0.0 {
                    without += 1;
                }
                let hkl = [h, k, l].map(|v| v as i32);
                let [a, b, c] = hkl;
                let sigma = sigma.unwrap_or(1.0);
                (
                    hkl,
                    format!("{a:5}{b:5}{c:5}{value:16.5}{sigma:16.5}"),
                    value,
                )
            };
            if hkl == [0; 3] {
                break;
            }
            let near = self.least.is_some_and(|least| self.spacing(hkl) < least);
            waiting.push((row, near));
            if value < 0.0 {
                continue;
            }
            // Values that lie together are one measured number: they stay or go together.
            if waiting.iter().any(|(_, near)| *near) {
                dropped += waiting.len();
                waiting.clear();
            } else {
                if dropped > 0 && self.is_index {
                    let reason = "a reflection beyond the least d stands before one that is used: \
                                  the points of the profile count them by their place";
                    return Err(self.refuse(reason));
                }
                kept.extend(waiting.drain(..).map(|(row, _)| row));
            }
        }
        if kept.is_empty() {
            return Err(self.refuse("no reflection is left"));
        }
        if without > 0 {
            let reason = format!("{without} values without a σ; it is taken as 1");
            notes.push(self.refuse(reason));
        }
        text += &kept.join("\n");
        text.push('\n');
        Ok((text, wavelength))
    }

    fn refuse(&self, reason: impl Into<String>) -> Issue {
        let name = self.line.words.first().copied().unwrap_or_default();
        Issue::new(self.line.line, name, reason)
    }

    fn formatted(&self, format: &str, row: &str) -> Option<[i32; 3]> {
        let inner = format.trim().trim_start_matches('(').to_lowercase();
        let (count, rest) = inner.trim().split_once('i')?;
        let digits = rest.find(|c: char| !c.is_ascii_digit());
        let width: usize = rest[..digits.unwrap_or(rest.len())].parse().ok()?;
        if count.trim() != "3" {
            return None;
        }
        let mut hkl = [0; 3];
        for (place, own) in hkl.iter_mut().enumerate() {
            *own = row
                .get(place * width..(place + 1) * width)?
                .trim()
                .parse()
                .ok()?;
        }
        Some(hkl)
    }

    fn spacing(&self, hkl: [i32; 3]) -> f64 {
        let [a, b, c, alpha, beta, gamma] = self.cell;
        let cell = phasesmith_crystallography::UnitCell {
            a_angstrom: a,
            b_angstrom: b,
            c_angstrom: c,
            alpha_deg: alpha,
            beta_deg: beta,
            gamma_deg: gamma,
        };
        let Ok(geometry) = cell.geometry() else {
            return f64::INFINITY;
        };
        let h = hkl.map(f64::from);
        let m = geometry.reciprocal_metric;
        let squared: f64 = (0..3)
            .flat_map(|i| (0..3).map(move |j| (i, j)))
            .map(|(i, j)| h[i] * m[i][j] * h[j])
            .sum();
        squared.sqrt().recip()
    }
}
