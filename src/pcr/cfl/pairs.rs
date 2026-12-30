//! Crystal files (.cfl) of `MolPDF` by its short guide: refinements against G(r).

use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write;

use crate::engine::{Lattice, Quantity, Restraint};
use phasesmith_workflows::SiteCoordinateModel;

use super::{Block, Crystal, Item, Statement, statements, value};
use crate::pcr::convert::{Conversion, TOLERANCE, directions, plain_name};
use crate::pcr::text::Issue;

const OF_PATTERN: [&str; 14] = [
    "BROAD",
    "DAMP",
    "GFIX",
    "GLOBAL_ITERATIONS",
    "GVARY",
    "JOBTYPE",
    "JUST_CALC",
    "NO_WRITE_SIGMA",
    "PDFFORMAT",
    "PDFGETFILE",
    "PDF_RANGE",
    "QMAX",
    "SCALE_FACTOR",
    "TITLE",
];
const OF_PHASE: [&str; 20] = [
    "ATOM",
    "CELL",
    "CHEM_FORM",
    "DELTAS",
    "EQUAL",
    "FIX",
    "FST_CMD",
    "GFIX",
    "GVARY",
    "HALL",
    "MODEL_SHARPF",
    "RESTR_FILE",
    "SHARPF",
    "SPACEG",
    "SPGR",
    "SPHSIZE",
    "SUPCEL",
    "TITLE",
    "VARY",
    "VIEW",
];

/// Å: the least width of a peak that G(r) can be calculated with.
const NARROWEST: f64 = 0.01;
/// Å: nearer images are the same atom.
const SAME: f64 = 0.1;

/// Whether a crystal file (.cfl) is a refinement against a pair distribution function.
pub fn asks_for_pairs(text: &str) -> bool {
    let of = |line: &Statement| ["PDFGETFILE", "PDF_RANGE"].contains(&&*line.keyword);
    statements(text).iter().any(of)
}

/// A project that refines what the crystal file (.cfl) `text` does. `beside` has the texts of the
/// files that it names.
pub fn convert_pairs(
    name: &str,
    text: &str,
    beside: &dyn Fn(&str) -> Option<String>,
) -> Result<Conversion, Issue> {
    let mut made = Pairs {
        beside,
        notes: Vec::new(),
        files: Vec::new(),
    };
    let (patterns, phases) = made.sections(text);
    let missing = |what| Issue::new(1, what, "missing: a refinement needs both");
    if patterns.is_empty() {
        return Err(missing("PATTERN"));
    }
    if phases.is_empty() {
        return Err(missing("PHASE"));
    }
    let mut taken = Vec::new();
    let phases = phases.iter().enumerate().map(|(i, block)| {
        let fallback = match phases.len() {
            1 => plain_name(name, "phase", &[]),
            _ => format!("phase{}", i + 1),
        };
        // A sentence is no name.
        let title = last(block, "TITLE").filter(|line| line.words.len() == 1);
        let title = title.map_or("", |line| line.words[0]);
        let own = plain_name(title, &fallback, &taken);
        taken.push(own.clone());
        made.phase(own, block)
    });
    let phases = phases.collect::<Result<Vec<_>, _>>()?;
    let patterns = patterns.iter().map(|block| made.pattern(block));
    let patterns = patterns.collect::<Result<Vec<_>, _>>()?;
    made.project(&patterns, &phases)
}

struct Pairs<'a> {
    beside: &'a dyn Fn(&str) -> Option<String>,
    notes: Vec<Issue>,
    files: Vec<(String, String)>,
}

#[derive(Clone, Copy, PartialEq)]
enum Sharpened {
    /// The width of near pairs times a factor.
    Factor,
    /// 1 - exp(-s r).
    Exponent,
}

struct Pattern<'a> {
    line: usize,
    weight: f64,
    /// r, G and its esd, as they are written into the project.
    points: String,
    range: [f64; 2],
    qmax: Option<f64>,
    radiation: &'static str,
    scale: f64,
    damp: f64,
    broad: f64,
    free: BTreeSet<&'a str>,
}

struct Phase<'a> {
    line: usize,
    name: String,
    fraction: f64,
    deltas: [f64; 2],
    /// Degree and mean diameter.
    sphere: Option<(u32, f64)>,
    /// The model, its value and the atoms of `molecules`.
    sharpened: Option<(Sharpened, f64, String)>,
    free: BTreeSet<&'a str>,
    /// Lines of `[parameters]` for the structure.
    parameters: Vec<String>,
    restraints: Vec<Restraint>,
}

/// What `GVARY` and `GFIX` leave free, of the words in `known`.
fn free<'k>(block: &Block, known: &[&'k str]) -> Result<BTreeSet<&'k str>, Issue> {
    let mut free = BTreeSet::new();
    for line in block.lines() {
        let varies = match &*line.keyword {
            "GVARY" => true,
            "GFIX" => false,
            _ => continue,
        };
        for word in &line.words {
            let own = known.iter().find(|own| own.eq_ignore_ascii_case(word));
            let own = own.ok_or_else(|| line.refuse(format!("{word} is not known here")))?;
            if varies {
                free.insert(*own);
            } else {
                free.remove(own);
            }
        }
    }
    Ok(free)
}

/// The last of the lines with a keyword counts.
fn last<'b, 'a>(block: &'b Block<'a>, keyword: &str) -> Option<&'b Statement<'a>> {
    block.lines().filter(|line| line.keyword == keyword).last()
}

fn number(block: &Block, keyword: &str) -> Result<Option<f64>, Issue> {
    let line = last(block, keyword);
    line.map(|line| line.number(0, "its value")).transpose()
}

impl Pairs<'_> {
    fn note(&mut self, line: usize, item: &str, reason: impl Into<String>) {
        self.notes.push(Issue::new(line, item, reason));
    }

    fn file(&self, line: &Statement) -> Result<String, Issue> {
        let name = line.word(0, "the file")?;
        (self.beside)(name).ok_or_else(|| line.refuse(format!("{name} is not beside this file")))
    }

    /// A pattern and a phase end where the next one or the conditions of the fit begin.
    fn sections<'t>(&mut self, text: &'t str) -> (Vec<Block<'t>>, Vec<Block<'t>>) {
        let (mut patterns, mut phases) = (Vec::new(), Vec::new());
        // Whether lines go to the last phase or the last pattern.
        let mut open = None;
        for line in statements(text) {
            let kind = ["PATTERN_", "PHASE_"]
                .into_iter()
                .find(|kind| line.keyword.starts_with(kind));
            if let Some(kind) = kind {
                let is_phase = kind == "PHASE_";
                open = Some(is_phase);
                let block = Block {
                    kind: kind.trim_end_matches('_').to_owned(),
                    name: &line.first[kind.len()..],
                    head: line,
                    items: Vec::new(),
                };
                if is_phase { &mut phases } else { &mut patterns }.push(block);
                continue;
            }
            if line.keyword == "LSQ_CONDITIONS" {
                open = None;
                self.note(
                    line.line,
                    "lsq_conditions",
                    "they steer the program and are not taken over",
                );
            }
            let (block, known): (_, &[&str]) = match open {
                Some(true) => (phases.last_mut(), &OF_PHASE),
                Some(false) => (patterns.last_mut(), &OF_PATTERN),
                None => continue,
            };
            if line.keyword.starts_with("END_") {
                continue;
            }
            if !known.contains(&&*line.keyword) {
                self.notes.push(line.refuse("not known and passed over"));
            }
            let block: &mut Block = block.expect("one is open");
            block.items.push(Item::Line(line));
        }
        (patterns, phases)
    }

    fn pattern(&mut self, block: &Block) -> Result<Pattern<'static>, Issue> {
        let line = block.head.line;
        let missing = |keyword: &str| Issue::new(line, keyword, "missing");
        let weight = match block.head.words.first() {
            Some(_) => block.head.number(0, "the weight")?,
            None => 1.0,
        };
        let data = last(block, "PDFGETFILE").ok_or_else(|| {
            let reason = "missing: without a measured G(r) there is nothing to refine";
            Issue::new(line, "PDFGETFILE", reason)
        })?;
        let format = last(block, "PDFFORMAT").ok_or_else(|| missing("PDFFORMAT"))?;
        let esd = match format.word(0, "the format")?.to_uppercase().as_str() {
            "PDFGUI" => 3,
            "XYDATA" | "ASCII" => 2,
            other => return Err(format.refuse(format!("{other} is not known"))),
        };
        let points = points(&self.file(data)?, esd);
        let points = points.ok_or_else(|| data.refuse("has no two numbers r and G in a line"))?;
        let range = last(block, "PDF_RANGE").ok_or_else(|| missing("PDF_RANGE"))?;
        let [from, _, to] = range.numbers(0, "its start, step and end")?;
        let radiation = match last(block, "JOBTYPE") {
            None => "xray",
            Some(line) => match line.word(0, "the radiation")?.to_uppercase() {
                word if word.starts_with('N') => "neutron",
                word if word.starts_with('X') => "xray",
                word => return Err(line.refuse(format!("{word} is not known"))),
            },
        };
        if let Some(line) = last(block, "JUST_CALC") {
            self.notes
                .push(line.refuse("not taken over: the project has what is free to refine"));
        }
        let qmax = number(block, "QMAX")?.filter(|qmax| *qmax > 0.0);
        Ok(Pattern {
            line,
            weight,
            points,
            range: [from, to],
            qmax,
            radiation,
            scale: number(block, "SCALE_FACTOR")?.unwrap_or(1.0),
            damp: number(block, "DAMP")?.unwrap_or(0.0),
            broad: number(block, "BROAD")?.unwrap_or(0.0),
            free: free(block, &["scalef", "qdamp", "qbroad"])?,
        })
    }

    fn phase(&mut self, name: String, block: &Block) -> Result<Phase<'static>, Issue> {
        let line = block.head.line;
        let fraction = match block.head.words.first() {
            Some(_) => block.head.number(0, "the fraction")?,
            None => 1.0,
        };
        if fraction <= 0.0 {
            return Err(block.head.refuse("a fraction must be above 0"));
        }
        if let Some(cells) = last(block, "SUPCEL")
            && cells.numbers::<3>(0, "the numbers of cells")? != [1.0; 3]
        {
            self.notes.push(cells.refuse(
                "left out: the program makes the cell larger without filling it with atoms, and here \
                 G(r) needs no larger cell",
            ));
        }
        let mut crystal = Crystal::read(&name, block)?;
        let mut names = BTreeSet::new();
        for atom in &mut crystal.atoms {
            let element = atom
                .kind
                .trim_end_matches(|c: char| "+-0123456789".contains(c));
            if element.len() < atom.kind.len() && !element.is_empty() {
                atom.kind = element.to_owned();
            }
            let site = SiteCoordinateModel::new(&crystal.group, atom.xyz, TOLERANCE)
                .map_err(|error| Issue::new(atom.line, &*atom.label, error.to_string()))?;
            for (axis, _) in directions::<3>(site.basis()) {
                names.insert(format!("{name}/{}/{}", atom.label, ["x", "y", "z"][axis]));
            }
            names.insert(format!("{name}/{}/uiso", atom.label));
        }
        if crystal.atoms.iter().any(|atom| atom.occ < 0.999) {
            let reason = "the program divides by the number of its sites, not by that of its \
                          atoms: with partly occupied ones its G(r) is lower than the one here";
            self.note(line, &name, reason);
        }

        let known = [
            "xfract", "delta1", "delta2", "cell", "sharpf", "size", "sphsize",
        ];
        let mut free = free(block, &known)?;
        if free.remove("sphsize") {
            free.insert("size");
        }
        let mut parameters = moved(&mut self.notes, block, &crystal, &names)?;
        if free.contains("cell") {
            let lattice = Lattice::new(crystal.group.clone(), crystal.cell)
                .map_err(|error| Issue::new(line, "Cell", error.to_string()))?;
            for own in lattice.parameter_names() {
                let own = own.split('_').next().unwrap_or(own);
                let own = format!("{name}/{own}");
                parameters.push(format!("{own:?} = {{ refine = true }}"));
            }
        }

        let deltas = last(block, "DELTAS").map(|line| line.numbers(0, "delta1 and delta2"));
        let list = last(block, "RESTR_FILE");
        let list = list.map(|line| self.file(line)).transpose()?;
        let list = list.as_deref().map(statements).unwrap_or_default();
        let is_known = |line: &&Statement| ["DFIX", "AFIX", "TFIX"].contains(&&*line.keyword);
        let restraints = crystal.restraints(list.iter().filter(is_known))?;
        let sphere = self.sphere(block)?;
        let sharpened = self.sharpened(block, &restraints)?;
        for (word, is_there) in [("sharpf", sharpened.is_some()), ("size", sphere.is_some())] {
            if !is_there && free.remove(word) {
                self.note(line, word, "stays: the phase has none");
            }
        }
        let deltas = deltas.transpose()?.unwrap_or_default();
        if let Some((r, u)) = nearest(&crystal) {
            let sharp = match &sharpened {
                Some((Sharpened::Factor, factor, _)) => *factor,
                Some((Sharpened::Exponent, own, _)) => 1.0 - (-own * r).exp(),
                None => 1.0,
            };
            let square = u * sharp * sharp * (1.0 - deltas[0] / r - deltas[1] / (r * r));
            if square < NARROWEST * NARROWEST {
                let reason = format!(
                    "with these delta1, delta2 and SHARPF the peak of the shortest pair, at {r:.3} Å, \
                     has no width to speak of: the program leaves such a peak out, here it stops \
                     the calculation, so start from a smaller delta1"
                );
                self.note(line, &name, reason);
            }
        }
        self.notes.append(&mut crystal.notes);
        self.files.push((format!("{name}.cif"), crystal.cif()));
        Ok(Phase {
            line,
            name,
            fraction,
            deltas,
            sphere,
            sharpened,
            free,
            parameters,
            restraints,
        })
    }

    fn sphere(&mut self, block: &Block) -> Result<Option<(u32, f64)>, Issue> {
        let Some(line) = last(block, "SPHSIZE") else {
            return Ok(None);
        };
        let [degree, size] = line.numbers(0, "the degree and the size")?;
        if degree == 0.0 || size == 0.0 {
            return Ok(None);
        }
        if degree.fract() != 0.0 || !(3.0..=100.0).contains(&degree) || size < 0.0 {
            return Err(line.refuse("the degree goes from 3 to 100, the size is above 0"));
        }
        if degree >= 5.0 {
            self.notes.push(line.refuse(
                "from degree 5 on the program adds up the term in r\u{b3} with the other sign: a size \
                 refined there does not fit here, refine it again",
            ));
        }
        Ok(Some((degree as u32, (degree + 1.0) * size)))
    }

    fn sharpened(
        &mut self,
        block: &Block,
        restraints: &[Restraint],
    ) -> Result<Option<(Sharpened, f64, String)>, Issue> {
        let model = last(block, "MODEL_SHARPF");
        let Some(line) = last(block, "SHARPF") else {
            if let Some(model) = model {
                self.notes
                    .push(model.refuse("left out: SHARPF with its value is missing"));
            }
            return Ok(None);
        };
        let own = line.number(0, "the value")?;
        let words: Vec<String> = model
            .iter()
            .flat_map(|line| &line.words)
            .map(|word| word.to_uppercase())
            .collect();
        let said = model.unwrap_or(line);
        let has = |word: &str| words.iter().any(|own| own == word);
        let known = [
            "FACTOR",
            "EXPONENT",
            "RESTR_DIST",
            "INTRA_DIST",
            "ALL_DIST",
            "OUT_DIST",
        ];
        if let Some(other) = words.iter().find(|word| !known.contains(&word.as_str())) {
            return Err(said.refuse(format!("{other} is not known")));
        }
        let kind = if has("EXPONENT") {
            Sharpened::Exponent
        } else {
            Sharpened::Factor
        };
        let atoms = if has("RESTR_DIST") {
            let pairs = restraints
                .iter()
                .filter_map(|restraint| match &restraint.quantity {
                    Quantity::Distance { atoms, .. } => {
                        let [a, b] = atoms
                            .each_ref()
                            .map(|atom| format!("{:?}", atom.to_string()));
                        Some(format!("[{a}, {b}]"))
                    }
                    _ => None,
                });
            let pairs: Vec<String> = pairs.collect();
            if pairs.is_empty() {
                return Err(said.refuse("Restr_Dist without a DFIX in RESTR_FILE"));
            }
            format!("[{}]", pairs.join(", "))
        } else {
            "\"all\"".to_owned()
        };
        if !has("ALL_DIST") {
            self.notes.push(said.refuse(
                "the program sharpens one half of each of these peaks, the pair counted from its \
                 first atom; here the whole peak is, so refine the value again",
            ));
        }
        Ok(Some((kind, own, atoms)))
    }

    fn project(mut self, patterns: &[Pattern], phases: &[Phase]) -> Result<Conversion, Issue> {
        let kinds = phases.iter().filter_map(|phase| {
            let (kind, ..) = phase.sharpened.as_ref()?;
            Some((phase.line, *kind))
        });
        let kinds: Vec<_> = kinds.collect();
        if let Some((line, _)) = kinds.iter().find(|own| own.1 != kinds[0].1) {
            let reason = "Factor in one phase and Exponent in another do not go together here";
            return Err(Issue::new(*line, "MODEL_SHARPF", reason));
        }
        let is_exponential = kinds
            .first()
            .is_some_and(|own| own.1 == Sharpened::Exponent);
        let alone = patterns.len() == 1;
        let mut toml = String::new();
        for (i, pattern) in patterns.iter().enumerate() {
            let head = if alone { "" } else { "pattern." };
            let file = if alone {
                "data.gr".to_owned()
            } else {
                let _ = writeln!(toml, "[[pattern]]\nname = \"p{}\"", i + 1);
                if pattern.weight <= 0.0 {
                    let reason = "a weight must be above 0";
                    return Err(Issue::new(pattern.line, "PATTERN", reason));
                }
                let _ = writeln!(toml, "weight = {:?}", pattern.weight);
                format!("p{}.gr", i + 1)
            };
            let [from, to] = pattern.range;
            let _ = write!(
                toml,
                "[{head}data]\nfile = {file:?}\nmin = {from:?}\nmax = {to:?}\n\
                 [{head}data.pair_distribution]\n"
            );
            if let Some(qmax) = pattern.qmax {
                let _ = writeln!(toml, "qmax = {qmax:?}");
            }
            let molecules = phases.iter().filter_map(|phase| {
                let (_, _, atoms) = phase.sharpened.as_ref()?;
                Some(format!("{} = {atoms}", phase.name))
            });
            let molecules = molecules.collect::<Vec<_>>().join(", ");
            if !molecules.is_empty() {
                let _ = writeln!(toml, "molecules = {{ {molecules} }}");
            }
            if is_exponential {
                toml += "exponential = true\n";
            }
            let spheres = phases.iter().filter_map(|phase| {
                let (degree, mean) = phase.sphere?;
                let name = &phase.name;
                Some(format!("{name} = {{ mean = {mean:?}, degree = {degree} }}"))
            });
            let spheres = spheres.collect::<Vec<_>>().join(", ");
            if !spheres.is_empty() {
                let _ = writeln!(toml, "diameters = {{ {spheres} }}");
            }
            let _ = writeln!(
                toml,
                "[{head}instrument]\nradiation = {:?}\n",
                pattern.radiation
            );
            self.files.push((file, pattern.points.clone()));
        }
        for phase in phases {
            let name = &phase.name;
            let _ = writeln!(toml, "[[phase]]\nname = {name:?}\ncif = \"{name}.cif\"\n");
        }
        toml += "[parameters]\n";
        for (i, pattern) in patterns.iter().enumerate() {
            let of = |i: usize, phase: &Phase, own: &str| match alone {
                true => format!("{}/{own}", phase.name),
                false => format!("p{}/{}/{own}", i + 1, phase.name),
            };
            let head = if alone {
                "pattern".to_owned()
            } else {
                format!("p{}", i + 1)
            };
            for (own, word, value) in [
                ("qdamp", "qdamp", pattern.damp),
                ("qbroad", "qbroad", pattern.broad),
            ] {
                let is_free = pattern.free.contains(word);
                let _ = writeln!(toml, "\"{head}/{own}\" = {}", entry(value, is_free));
            }
            for (phase, scale) in phases.iter().zip(scales(patterns, phases, i, &of)) {
                let _ = writeln!(toml, "{:?} = {scale}", of(i, phase, "scale"));
                let [delta1, delta2] = phase.deltas;
                let mut own = vec![("delta1", "delta1", delta1), ("delta2", "delta2", delta2)];
                if let Some((kind, value, _)) = &phase.sharpened {
                    let name = match kind {
                        Sharpened::Factor => "ratio",
                        Sharpened::Exponent => "sharpening",
                    };
                    own.push((name, "sharpf", *value));
                }
                if let Some((_, mean)) = phase.sphere {
                    own.push(("diameter", "size", mean));
                }
                for (name, word, value) in own {
                    let value = if i == 0 {
                        entry(value, phase.free.contains(word))
                    } else {
                        format!("{{ tie = {:?} }}", of(0, phase, name))
                    };
                    let _ = writeln!(toml, "{:?} = {value}", of(i, phase, name));
                }
            }
        }
        for line in phases.iter().flat_map(|phase| &phase.parameters) {
            let _ = writeln!(toml, "{line}");
        }
        for phase in phases {
            for restraint in &phase.restraints {
                let (what, atoms) = match &restraint.quantity {
                    Quantity::Distance { atoms, .. } => ("distance", &atoms[..]),
                    Quantity::Angle { atoms, .. } => ("angle", &atoms[..]),
                    Quantity::Torsion { atoms, .. } => ("torsion", &atoms[..]),
                    _ => continue,
                };
                let atoms = atoms.iter().map(|atom| format!("{:?}", atom.to_string()));
                let _ = write!(
                    toml,
                    "\n[[restraint]]\nphase = {:?}\n{what} = [{}]\ntarget = {:?}\nsigma = {:?}\n",
                    phase.name,
                    atoms.collect::<Vec<_>>().join(", "),
                    restraint.target,
                    restraint.sigma
                );
            }
        }
        if phases.len() > 1 {
            let reason = "in a refinement the program adds to G(r) a small part of the first phase \
                          that falls as 1/r and belongs to no model; the values come out a little \
                          different here";
            self.note(phases[1].line, "a second phase", reason);
        }
        let mut reason = "the program divides each peak by r, the project by the distance of the \
                          pair: they differ at the flanks of the first peaks"
            .to_owned();
        if patterns.iter().any(|pattern| pattern.qmax.is_some()) {
            reason += "; the program applies QMAX to the range of PDF_RANGE alone, which differs at \
                       its ends";
        }
        self.note(patterns[0].line, "G(r)", reason);
        self.files.insert(0, ("project.toml".to_owned(), toml));
        self.notes.sort_by_key(|note| note.line);
        Ok(Conversion {
            files: self.files,
            notes: self.notes,
        })
    }
}

/// The distance of the nearest two atoms and the sum of their mean square displacements.
fn nearest(crystal: &Crystal) -> Option<(f64, f64)> {
    let mut best: Option<(f64, f64)> = None;
    for one in &crystal.atoms {
        for other in &crystal.atoms {
            for operation in crystal.group.operations() {
                let image = operation.apply_fractional(other.xyz);
                let by: [f64; 3] = std::array::from_fn(|k| {
                    let by = image[k] - one.xyz[k];
                    by - by.round()
                });
                for cell in 0..27 {
                    let step = [cell / 9, cell / 3 % 3, cell % 3].map(|n| f64::from(n) - 1.0);
                    let r = crystal.length(std::array::from_fn(|k| by[k] + step[k]));
                    if r > SAME && best.is_none_or(|own| r < own.0) {
                        let square = 8.0 * std::f64::consts::PI.powi(2);
                        best = Some((r, (one.biso + other.biso) / square));
                    }
                }
            }
        }
    }
    best
}

fn entry(value: f64, is_free: bool) -> String {
    match is_free {
        true => format!("{{ value = {value:?}, refine = true }}"),
        false => format!("{value:?}"),
    }
}

/// The scale of each phase in the pattern `i`: its own factor times the share of the phase. The
/// shares add up to 1, belong to all patterns, and the last phase has what the others leave.
fn scales(
    patterns: &[Pattern],
    phases: &[Phase],
    i: usize,
    of: &dyn Fn(usize, &Phase, &str) -> String,
) -> Vec<String> {
    let pattern = &patterns[i];
    let sum: f64 = phases.iter().map(|phase| phase.fraction).sum();
    let shares: Vec<f64> = phases.iter().map(|phase| phase.fraction / sum).collect();
    let end = phases.len() - 1;
    let varies = |place: usize| place < end && phases[place].free.contains("xfract");
    let scale_varies = pattern.free.contains("scalef");
    let named = |i: usize, place: usize| format!("{{{}}}", of(i, &phases[place], "scale"));
    let tied = |formula: String| format!("{{ tie = {formula:?} }}");
    let any = (0..end).any(varies);
    let one = |place: usize| -> String {
        let value = pattern.scale * shares[place];
        if any && i > 0 {
            let first = named(0, place);
            if scale_varies && place == end {
                return entry(value, true);
            }
            if scale_varies {
                let (own, other) = (named(i, end), named(0, end));
                return tied(format!("{first} * {own} / {other}"));
            }
            let whole: Vec<String> = (0..=end).map(|place| named(0, place)).collect();
            let (scale, whole) = (pattern.scale, whole.join(" + "));
            return tied(format!("{scale:?} * {first} / ({whole})"));
        }
        if varies(place) {
            return entry(value, true);
        }
        if scale_varies {
            if place == end {
                return entry(value, true);
            }
            // The fixed shares are a constant part of the sum of the others.
            let others: Vec<usize> = (0..=end).filter(|&k| varies(k) || k == end).collect();
            let factor = shares[place] / others.iter().map(|&k| shares[k]).sum::<f64>();
            let others: Vec<String> = others.iter().map(|&k| named(i, k)).collect();
            return tied(format!("{factor:?} * ({})", others.join(" + ")));
        }
        if any && place == end {
            let others = (0..end).map(|k| format!(" - {}", named(i, k)));
            let scale = pattern.scale;
            return tied(format!("{scale:?}{}", others.collect::<String>()));
        }
        entry(value, false)
    };
    (0..=end).map(one).collect()
}

/// r, G and the esd in the column `esd`, of the longest run of lines with numbers alone.
fn points(text: &str, esd: usize) -> Option<String> {
    let mut best: Vec<Vec<f64>> = Vec::new();
    let mut run: Vec<Vec<f64>> = Vec::new();
    for line in text.lines().chain(std::iter::once("end")) {
        let numbers: Option<Vec<f64>> = line.split_whitespace().map(value).collect();
        match numbers.filter(|numbers| numbers.len() >= 2) {
            Some(numbers) if run.first().is_none_or(|own| own.len() == numbers.len()) => {
                run.push(numbers);
            }
            other => {
                if run.len() > best.len() {
                    best = std::mem::take(&mut run);
                }
                run = other.into_iter().collect();
            }
        }
    }
    let has_esd = best
        .iter()
        .all(|own| own.get(esd).is_some_and(|esd| *esd > 0.0));
    let mut text = String::new();
    for own in &best {
        let _ = write!(text, "{:?} {:?}", own[0], own[1]);
        if has_esd {
            let _ = write!(text, " {:?}", own[esd]);
        }
        text.push('\n');
    }
    Some(text).filter(|text| !text.is_empty())
}

/// Lines of `[parameters]` for what `VARY`, `FIX` and `EQUAL` do to the atoms.
fn moved(
    notes: &mut Vec<Issue>,
    block: &Block,
    crystal: &Crystal,
    names: &BTreeSet<String>,
) -> Result<Vec<String>, Issue> {
    fn root(leaders: &BTreeMap<String, String>, name: &str) -> String {
        let mut name = name;
        while let Some(leader) = leaders.get(name) {
            name = leader;
        }
        name.to_owned()
    }
    let label = |word: &str| {
        let is = |atom: &&super::Atom| atom.written.eq_ignore_ascii_case(word);
        crystal.atoms.iter().find(is).map(|atom| &atom.label)
    };
    let mut free: BTreeSet<String> = BTreeSet::new();
    let mut leaders: BTreeMap<String, String> = BTreeMap::new();
    for line in block.lines() {
        if !["VARY", "FIX", "EQUAL"].contains(&&*line.keyword) {
            continue;
        }
        let mut meant = Vec::new();
        let mut words = line.words.iter().peekable();
        while let Some(word) = words.next() {
            let upper = word.to_uppercase();
            let kinds: &[&str] = match upper.as_str() {
                "XYZ" => &["x", "y", "z"],
                "BISO" => &["uiso"],
                _ => &[],
            };
            if !kinds.is_empty() {
                let mut atoms = Vec::new();
                while let Some(atom) = words.peek().and_then(|word| label(word)) {
                    atoms.push(atom);
                    words.next();
                }
                if atoms.is_empty() {
                    atoms.extend(crystal.atoms.iter().map(|atom| &atom.label));
                }
                for atom in atoms {
                    meant.extend(kinds.iter().map(|kind| (false, kind.to_string(), atom)));
                }
                continue;
            }
            let own = word.split_once('_').and_then(|(kind, atom)| {
                let kind = match kind.to_uppercase().as_str() {
                    "X" => "x",
                    "Y" => "y",
                    "Z" => "z",
                    "B" => "uiso",
                    _ => return None,
                };
                Some((true, kind.to_owned(), label(atom)?))
            });
            meant.push(own.ok_or_else(|| {
                line.refuse(format!("{word} is no parameter of an atom of this phase"))
            })?);
        }
        // Equal atoms have their x in common, their y and their z.
        let mut known: BTreeMap<String, Vec<String>> = BTreeMap::new();
        for (is_single, kind, atom) in meant {
            let name = format!("{}/{atom}/{kind}", crystal.name);
            if names.contains(&name) {
                let is_shared = is_single || kind == "uiso";
                let own = if is_shared { String::new() } else { kind };
                known.entry(own).or_default().push(name);
            } else if is_single && line.keyword != "FIX" {
                let reason = format!("{name} is held by the symmetry of its site: left out");
                notes.push(line.refuse(reason));
            }
        }
        match &*line.keyword {
            "VARY" => free.extend(known.into_values().flatten()),
            "FIX" => free.retain(|name| !known.values().flatten().any(|own| own == name)),
            _ => {
                for (first, others) in known.values().filter_map(|own| own.split_first()) {
                    let first = root(&leaders, first);
                    for other in others {
                        let other = root(&leaders, other);
                        if other != first {
                            leaders.insert(other, first.clone());
                        }
                    }
                }
            }
        }
    }
    let free: BTreeSet<String> = free.iter().map(|name| root(&leaders, name)).collect();
    let refined = free
        .iter()
        .map(|name| format!("{name:?} = {{ refine = true }}"));
    let tied = leaders.keys().map(|name| {
        let leader = root(&leaders, name);
        format!("{name:?} = {{ tie = {leader:?} }}")
    });
    Ok(refined.chain(tied).collect())
}
