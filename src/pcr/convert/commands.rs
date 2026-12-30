//! `VARY`, `FIX`, `PEQU_pat`, `PEQU_pha`, `EQUAL`, `MVARY` and `MFIX` as codewords.
//!
//! What the manual does not say, above all the order and the names that act, is measured with the
//! program: the lines before `NCY` come first, then the names of the phases and their `VARY` and
//! `FIX`, and after all phases the commands that share and list by name.

use std::collections::{BTreeMap, BTreeSet};

use super::links::LAST;
use super::{Log, Setting, energy, flight};
use crate::pcr::model::{
    Amplitudes, Atom, Background, Beta, Coded, Contribution, Param, Pcr, Phase,
};
use crate::pcr::text::{At, Number};

const FREE: f64 = 1.0;
const FIXED: f64 = 0.0;

/// The file with the commands carried out and, with `Aut` = 1, the atoms of one place held together;
/// none where the file stays as it is.
pub fn applied(pcr: &Pcr, log: &mut Log) -> Option<Pcr> {
    let is_named = |phase: &Phase| NameLine::read(&phase.name.item).is_some();
    let has = |phase: &Phase| !phase.commands.is_empty() || is_named(phase);
    let automatic = pcr.control.item.aut != 0;
    let is_automatic =
        |phase: &Phase| automatic && (shares_a_place(phase) || has_half_tensor(phase));
    if pcr.commands.is_empty() && !pcr.phases.iter().any(|p| has(p) || is_automatic(p)) {
        return None;
    }
    let mut pcr = pcr.clone();
    let mut table = Table {
        next: pcr.numbered.range(..=LAST).next_back().map_or(0, |n| *n.0) + 1,
        pcr: &mut pcr,
        equal: Vec::new(),
        scales: BTreeMap::new(),
        log,
    };
    let global = std::mem::take(&mut table.pcr.commands);
    let mut late = Vec::new();
    let mut early = Vec::new();
    let mut species = Vec::new();
    for index in 0..table.pcr.phases.len() {
        let mut steps = Vec::new();
        let lines = std::mem::take(&mut table.pcr.phases[index].commands);
        let mut others = Vec::new();
        for command in lines {
            let Some(verb) = Verb::of(&command.item) else {
                let is_limit = is_limit(&command.item);
                if is_limit && !automatic {
                    table.idle(&command);
                } else if is_limit && spacings(&command.item).is_empty() {
                    let why = "it takes the number of a pattern and a spacing";
                    table.nothing(command.line, &command.item, why);
                } else if !command.item.starts_with('-') {
                    others.push(command);
                }
                continue;
            };
            if !automatic {
                table.idle(&command);
            } else if matches!(verb, Verb::Vary | Verb::Fix) {
                steps.push((verb == Verb::Vary, command));
            } else if matches!(verb, Verb::OneDisplacement | Verb::FixSpecies) {
                species.push((index, verb, command));
            } else {
                late.push((index, verb, command));
            }
        }
        table.pcr.phases[index].commands = others;
        early.push(steps);
    }
    if !automatic {
        global.iter().for_each(|command| table.idle(command));
        return Some(pcr);
    }
    for is_vary in [true, false] {
        for command in &global {
            if (Verb::of(&command.item) == Some(Verb::Vary)) == is_vary {
                table.global(is_vary, command);
            }
        }
    }
    for (index, steps) in early.iter().enumerate() {
        table.phase(index, steps);
    }
    for (index, _, command) in species.iter().filter(|s| s.1 == Verb::OneDisplacement) {
        table.one_displacement(
            *index,
            command,
            is_fixed_b(&table.pcr.phases[*index], &early[*index]),
        );
    }
    for (index, _, command) in species.iter().filter(|s| s.1 == Verb::FixSpecies) {
        table.fix_species(*index, command);
    }
    for index in 0..table.pcr.phases.len() {
        table.hold_together(index);
    }
    let equal = late.iter().filter(|(_, verb, _)| *verb == Verb::Equal);
    table.equal = equal.map(|(_, _, command)| command.item.clone()).collect();
    for (index, verb, command) in &late {
        match verb {
            Verb::ShareInPatterns => table.share_in_patterns(*index, command),
            Verb::ShareInPhases => table.share_in_phases(command),
            Verb::Equal => table.equal(command),
            Verb::VaryListed => table.vary_listed(command),
            Verb::FixListed => table.fix_listed(command),
            Verb::Vary | Verb::Fix | Verb::OneDisplacement | Verb::FixSpecies => {}
        }
    }
    Some(pcr)
}

/// The first atom at the place of each atom, by runs of the program: every coordinate within 0.001
/// as written, both atoms with a tensor or both without, and neither with a moment.
fn first_at(atoms: &[Atom], index: usize) -> Option<usize> {
    let is_plain = |atom: &Atom| {
        let of_a_body = atom.rigid.is_some() || atom.object.is_some() || atom.density.is_some();
        atom.moment.is_none() && !of_a_body
    };
    let place = |atom: &Atom| [atom.site.x, atom.site.y, atom.site.z].map(|p| p.item.value.get());
    let own = &atoms[index];
    let is_same = |other: &Atom| {
        let near = |(a, b): (f64, f64)| (a - b).abs() < 0.001 - 1e-9;
        is_plain(other)
            && other.beta.is_some() == own.beta.is_some()
            && place(other).into_iter().zip(place(own)).all(near)
    };
    atoms[..index]
        .iter()
        .position(|other| is_plain(own) && is_same(other))
}

/// Whether a phase is one in which the program looks for atoms at one place.
fn has_common_places(phase: &Phase) -> bool {
    [0, 10, -10].contains(&phase.control.item.jbt)
}

fn shares_a_place(phase: &Phase) -> bool {
    let mut atoms = 0..phase.atoms.len();
    has_common_places(phase) && atoms.any(|index| first_at(&phase.atoms, index).is_some())
}

fn has_half_tensor(phase: &Phase) -> bool {
    let is_half = |beta: &Beta| {
        let free = beta.values().iter().filter(|p| is_free(p)).count();
        (1..6).contains(&free)
    };
    phase
        .atoms
        .iter()
        .any(|atom| atom.beta.as_ref().is_some_and(is_half))
}

#[derive(Clone, Copy, PartialEq)]
enum Verb {
    Vary,
    Fix,
    ShareInPatterns,
    ShareInPhases,
    Equal,
    VaryListed,
    FixListed,
    /// One displacement parameter for all atoms of an element.
    OneDisplacement,
    /// All of the atoms of an element.
    FixSpecies,
}

impl Verb {
    fn of(command: &str) -> Option<Self> {
        let word = command.split_whitespace().next()?.to_uppercase();
        Some(match word.as_str() {
            "VARY" => Self::Vary,
            "FIX" => Self::Fix,
            "PEQU_PAT" => Self::ShareInPatterns,
            "PEQU_PHA" => Self::ShareInPhases,
            "EQUAL" => Self::Equal,
            "MVARY" => Self::VaryListed,
            "MFIX" => Self::FixListed,
            "SAME_BISO" => Self::OneDisplacement,
            "FIX_SPC" => Self::FixSpecies,
            _ => return None,
        })
    }
}

/// Whether a command limits the spacings of a phase, `MDLIM` those of its magnetic reflections.
fn is_limit(command: &str) -> bool {
    let word = command.split_whitespace().next().unwrap_or_default();
    ["DLIM", "MDLIM"].contains(&word.to_uppercase().as_str())
}

/// The number of a pattern and the spacing after every `DLIM` or `MDLIM`.
fn spacings(text: &str) -> Vec<(usize, f64)> {
    let words: Vec<&str> = text.split_whitespace().collect();
    let pairs = words.windows(3).filter(|w| is_limit(w[0]));
    pairs
        .filter_map(|w| Some((w[1].parse().ok()?, number(w[2])?)))
        .collect()
}

/// The spacing below which the program lists no reflection of the phase in a pattern, from 1, and
/// that below which its moments scatter nothing.
///
/// By calculations with the program a command counts over the name of the phase, the last of
/// several over the others, and the name holds `DLIM` inside a word as well, thus `MDLIM`.
pub fn smallest_spacings(phase: &Phase, pattern: usize) -> [Option<f64>; 2] {
    let commands = phase.commands.iter().map(|command| &command.item);
    let (magnetic, for_all): (Vec<_>, Vec<_>) =
        commands.partition(|command| command.to_uppercase().starts_with('M'));
    let last = |texts: Vec<&String>| {
        let all = texts.into_iter().flat_map(|text| spacings(text));
        let own = all.filter(|(number, d)| *number == pattern && *d > 0.0);
        own.map(|(_, d)| d).next_back()
    };
    let named = std::iter::once(&phase.name.item).chain(for_all);
    [last(named.collect()), last(magnetic)]
}

/// The spacing of the cell down to which the program has reflections with the `limit` of a phase.
///
/// By calculations with the program a reflection has to be above the limit twice: by the cell, and
/// by its place in the pattern read without the zero and the other shifts.
pub fn spacing_of_cell(setting: &Setting, limit: f64) -> Option<f64> {
    let value = |param: Param| param.item.value.get();
    let of_place: Box<dyn Fn(f64) -> f64> = if let Some(flight) = &setting.pattern.flight {
        let c = value(flight.law.dtt1);
        Box::new(move |d| d + limit - flight::time(flight, d) / c)
    } else if setting.pattern.energy.is_some() {
        let law = energy::law(setting, &mut Log::default())?;
        Box::new(move |d| law.spacing(limit, d))
    } else {
        let shifts = setting.pattern.shifts;
        let [zero, cosine, sine] = [shifts.zero, shifts.sycos, shifts.sysin].map(value);
        let wavelength = setting.wavelength()?;
        let is_about_axis = setting.shifts_about_an_axis;
        let angle = move |d: f64| 2.0 * (wavelength / (2.0 * d)).min(1.0).asin();
        Box::new(move |d| {
            let own = angle(d);
            let cos = if is_about_axis { own } else { own / 2.0 }.cos();
            let shift = zero + cosine * cos + sine * own.sin();
            wavelength / (2.0 * ((angle(limit) - shift.to_radians()) / 2.0).sin())
        })
    };
    let d = (0..20).fold(limit, |d, _| of_place(d));
    Some(if d.is_finite() { d.max(limit) } else { limit })
}

/// The words after the first, without a comment.
fn words(command: &str) -> Vec<&str> {
    let end = command.find(['!', '#']).unwrap_or(command.len());
    command[..end].split_whitespace().skip(1).collect()
}

/// What the multipliers of the values that follow `parent` take to be below 10, as a codeword
/// holds no others.
fn scale(parent: &str, commands: &[String]) -> f64 {
    let mut names = BTreeSet::from([parent]);
    let mut largest: f64 = 0.0;
    for command in commands {
        let words = words(command);
        let Some((name, children)) = words.split_first() else {
            continue;
        };
        if !names.contains(name) {
            continue;
        }
        for pair in children.chunks(2) {
            let Some(by) = pair.get(1).and_then(|word| number(word)) else {
                break;
            };
            largest = largest.max(by.abs());
            names.insert(pair[0]);
        }
    }
    let mut scale = 1.0;
    while largest * scale >= 10.0 {
        scale /= 10.0;
    }
    scale
}

fn number(word: &str) -> Option<f64> {
    word.parse().ok().filter(|v: &f64| v.is_finite())
}

/// `VARY` and `FIX` in the name of a phase, where the rest of the line can be any text.
#[derive(Clone, Copy, Default)]
struct Asked {
    xyz: bool,
    b: bool,
    cell: bool,
    moments: bool,
    waves: bool,
    /// By [`NUCLEAR`].
    nuclear: [bool; 5],
}

/// The words for the waves of positions, occupancies and displacements and for crenels.
const NUCLEAR: [&str; 5] = ["DcosDsin", "OcosOsin", "BcosBsin", "UcosUsin", "CrenLeg"];

struct NameLine {
    vary: Asked,
    fix: Asked,
}

impl NameLine {
    fn read(name: &str) -> Option<Self> {
        let vary = name.find("VARY");
        let fix = name.find("FIX");
        if vary.is_none() && fix.is_none() {
            return None;
        }
        let asked = |text: &str| Asked {
            xyz: text.contains("xyz"),
            b: text.contains(" b"),
            cell: text.contains("cell"),
            moments: text.contains("mxmymz"),
            waves: text.contains("McosMsin"),
            nuclear: NUCLEAR.map(|word| text.contains(word)),
        };
        let vary = vary.map_or("", |start| {
            let end = fix.filter(|end| *end > start).unwrap_or(name.len());
            &name[start..end]
        });
        Some(Self {
            vary: asked(vary),
            fix: asked(fix.map_or("", |start| &name[start..])),
        })
    }
}

/// Codewords of a kind that a phase has in each pattern.
type Field = fn(&mut Contribution) -> Option<&mut Param>;

/// The words for them, with those of a pattern by time of flight after those of the others.
const TERMS: [(&str, Field); 25] = [
    ("scale", |c| Some(&mut c.sample.scale)),
    ("bov", |c| Some(&mut c.sample.bov)),
    ("uu", |c| match &mut c.flight {
        Some(flight) => Some(&mut flight.sigma2),
        None => Some(&mut c.widths.u),
    }),
    ("vv", |c| match &mut c.flight {
        Some(flight) => Some(&mut flight.sigma1),
        None => Some(&mut c.widths.v),
    }),
    ("ww", |c| match &mut c.flight {
        Some(flight) => Some(&mut flight.sigma0),
        None => Some(&mut c.widths.w),
    }),
    ("xx", |c| match &mut c.flight {
        Some(flight) => Some(&mut flight.sigma_q),
        None => Some(&mut c.widths.x),
    }),
    ("yy", |c| match &mut c.flight {
        Some(flight) => Some(&mut flight.g_strain),
        None => Some(&mut c.widths.y),
    }),
    ("gsz", |c| match &mut c.flight {
        Some(flight) => Some(&mut flight.g_size),
        None => Some(&mut c.widths.gau_siz),
    }),
    ("sigma2", |c| c.flight.as_mut().map(|f| &mut f.sigma2)),
    ("sigma1", |c| c.flight.as_mut().map(|f| &mut f.sigma1)),
    ("sigma0", |c| c.flight.as_mut().map(|f| &mut f.sigma0)),
    ("sigmaQ", |c| c.flight.as_mut().map(|f| &mut f.sigma_q)),
    ("isoGstr", |c| c.flight.as_mut().map(|f| &mut f.g_strain)),
    ("isoGsz", |c| c.flight.as_mut().map(|f| &mut f.g_size)),
    ("gam2", |c| c.flight.as_mut().map(|f| &mut f.gamma2)),
    ("gam1", |c| c.flight.as_mut().map(|f| &mut f.gamma1)),
    ("gam0", |c| c.flight.as_mut().map(|f| &mut f.gamma0)),
    ("isoLstr", |c| c.flight.as_mut().map(|f| &mut f.l_str)),
    ("isoLsz", |c| c.flight.as_mut().map(|f| &mut f.l_siz)),
    ("alfa0", |c| c.flight.as_mut().map(|f| &mut f.alph0)),
    ("alfa1", |c| c.flight.as_mut().map(|f| &mut f.alph1)),
    ("alfaQ", |c| c.flight.as_mut().map(|f| &mut f.alph_q)),
    ("beta0", |c| c.flight.as_mut().map(|f| &mut f.beta0)),
    ("beta1", |c| c.flight.as_mut().map(|f| &mut f.beta1)),
    ("betaQ", |c| c.flight.as_mut().map(|f| &mut f.beta_q)),
];

fn term(word: &str) -> Option<Field> {
    let entry = TERMS.iter().find(|(name, _)| *name == word);
    entry.map(|(_, field)| *field)
}

/// `uu_2`: the word and the pattern, from 1.
fn suffixed(word: &str) -> (&str, Option<usize>) {
    let split = word.rsplit_once('_');
    let split = split.and_then(|(name, number)| Some((name, number.parse().ok()?)));
    split.map_or((word, None), |(name, number)| (name, Some(number)))
}

fn edges(contribution: &mut Contribution) -> [&mut Param; 6] {
    let cell = &mut contribution.cell;
    [
        &mut cell.a,
        &mut cell.b,
        &mut cell.c,
        &mut cell.alpha,
        &mut cell.beta,
        &mut cell.gamma,
    ]
}

/// What a word after `VARY` or `FIX` stands for.
#[derive(Clone)]
enum Target {
    Coordinates,
    /// Atoms with this label, and whether x, y and z.
    Coordinate(String, [bool; 3]),
    Displacements,
    Displacement(String),
    Occupancy(String),
    Cell,
    Moments,
    Waves,
    /// One of [`NUCLEAR`].
    Nuclear(usize),
    Term(Field, Option<usize>),
}

enum Word {
    Target(Target),
    /// Something that the program passes over.
    Nothing(&'static str),
    Unknown,
}

fn target(word: &str, phase: &Phase, patterns: usize) -> Word {
    let is_atom = |label: &str| phase.atoms.iter().any(|atom| atom.label == label);
    for (prefix, axes) in [
        ("xyz_", [true; 3]),
        ("x_", [true, false, false]),
        ("y_", [false, true, false]),
        ("z_", [false, false, true]),
    ] {
        if let Some(label) = word.strip_prefix(prefix).filter(|l| is_atom(l)) {
            return Word::Target(Target::Coordinate(label.to_owned(), axes));
        }
    }
    if let Some(label) = word.strip_prefix("occ_").filter(|l| is_atom(l)) {
        return Word::Target(Target::Occupancy(label.to_owned()));
    }
    if let Some(label) = word.strip_prefix("b_").filter(|l| is_atom(l)) {
        return Word::Target(Target::Displacement(label.to_owned()));
    }
    let (name, pattern) = suffixed(word);
    // The program looks for its words inside the one given, and takes a word that begins with b
    // and holds no other for the displacements.
    let has = |key: &str| name.contains(key);
    let field = term(name).or_else(|| {
        let entry = (TERMS.iter()).find(|(key, _)| has(key) && !name.contains('_'));
        entry.map(|(_, field)| *field)
    });
    Word::Target(match field {
        Some(_) if pattern.is_some_and(|n| n == 0 || n > patterns) => return Word::Unknown,
        Some(field) => Target::Term(field, pattern),
        None if has("mxmymz") => Target::Moments,
        None if has("McosMsin") => Target::Waves,
        None if has("cell") => Target::Cell,
        None if has(NUCLEAR[0]) => Target::Nuclear(0),
        None if NUCLEAR.into_iter().any(has) => {
            return Word::Nothing("the program takes this word in the name of the phase alone");
        }
        None if word.contains('_') => return Word::Unknown,
        None if has("xyz") => Target::Coordinates,
        None if name.starts_with('b') => Target::Displacements,
        None => return Word::Unknown,
    })
}

/// Whether the phase has a `FIX` of all displacements, which holds over [`Verb::OneDisplacement`].
fn is_fixed_b(phase: &Phase, steps: &[(bool, At<String>)]) -> bool {
    let is_named = NameLine::read(&phase.name.item).is_some_and(|own| own.fix.b);
    let mut fixes = steps.iter().filter(|(is_vary, _)| !is_vary);
    let is_b = |word| matches!(target(word, phase, 1), Word::Target(Target::Displacements));
    is_named || fixes.any(|(_, command)| words(&command.item).into_iter().any(is_b))
}

fn is_free(param: &Param) -> bool {
    param.item.is_refined()
}

fn put(param: &mut Param, code: f64) {
    param.item.code = Number::new(code).unwrap_or_default();
}

/// `VARY` leaves a codeword of the file as it is.
fn vary(param: &mut Param) {
    if !is_free(param) {
        put(param, FREE);
    }
}

fn set(param: &mut Param, is_vary: bool) {
    if is_vary {
        vary(param);
    } else {
        put(param, FIXED);
    }
}

fn components(beta: &mut Beta) -> [&mut Param; 6] {
    [
        &mut beta.b11,
        &mut beta.b22,
        &mut beta.b33,
        &mut beta.b12,
        &mut beta.b13,
        &mut beta.b23,
    ]
}

/// Gives the codeword of one value to another, and says whether that changes it.
fn share(from: &mut Param, to: &mut Param, next: &mut u32) -> bool {
    if from.item.code.get() == FREE {
        put(from, 10.0 * f64::from(*next) + 1.0);
        *next += 1;
    }
    let is_changed = from.item.code != to.item.code;
    to.item.code = from.item.code;
    is_changed
}

fn displacement(atom: &mut Atom, is_vary: bool) {
    match &mut atom.beta {
        Some(beta) => {
            let own = components(beta).into_iter();
            own.for_each(|param| set(param, is_vary));
        }
        None => set(&mut atom.site.biso, is_vary),
    }
}

/// Why the program finds no value by a name.
enum Miss {
    /// It does not know this one; the file means nothing by it.
    PassedOver(&'static str),
    Unsupported(String),
}

struct Table<'a> {
    pcr: &'a mut Pcr,
    /// The next number of a parameter that values share.
    next: u32,
    /// The `EQUAL` commands, and by what these scale the multipliers of the numbers they give out.
    equal: Vec<String>,
    scales: BTreeMap<u32, f64>,
    log: &'a mut Log,
}

impl Table<'_> {
    fn idle(&mut self, command: &At<String>) {
        let reason = format!("{:?} acts with Aut = 1 only", command.item);
        self.log.note(command.line, "command", reason);
    }

    fn unknown(&mut self, line: usize, word: &str) {
        let reason = format!("{word:?} is no known target here; the program passes over it");
        self.log.note(line, "command", reason);
    }

    fn nothing(&mut self, line: usize, word: &str, why: &str) {
        let reason = format!("{word:?} has no effect: {why}");
        self.log.note(line, "command", reason);
    }

    fn fresh(&mut self) -> u32 {
        self.next += 1;
        self.next - 1
    }

    /// The lines before `NCY`, where a word acts by what it contains. With several patterns the
    /// program takes them for the last one.
    fn global(&mut self, is_vary: bool, command: &At<String>) {
        let line = command.line;
        let count = self.pcr.patterns.len();
        let Some(last) = count.checked_sub(1) else {
            return;
        };
        let words = words(&command.item);
        if count > 1 && !words.is_empty() {
            let reason = "the lines before NCY act on the last pattern only";
            self.log.note(line, "command", reason);
        }
        for word in words {
            if number(word).is_some() {
                continue;
            }
            let has = |key: &str| word.contains(key);
            let of_phases: &[(&str, Field)] = &[
                ("Scale_Factors", |c| Some(&mut c.sample.scale)),
                ("Boveralls", |c| Some(&mut c.sample.bov)),
                ("Ysize", |c| c.flight.is_none().then_some(&mut c.widths.y)),
                ("Gsize", |c| {
                    c.flight.is_none().then_some(&mut c.widths.gau_siz)
                }),
                ("Xstrain", |c| c.flight.is_none().then_some(&mut c.widths.x)),
                ("Ustrain", |c| c.flight.is_none().then_some(&mut c.widths.u)),
            ];
            if let Some((_, field)) = of_phases.iter().find(|(key, _)| has(key)) {
                let phases = self.pcr.phases.iter_mut();
                let own = phases.filter_map(|p| p.contributions.get_mut(last)?.as_mut());
                own.filter_map(field).for_each(|param| set(param, is_vary));
                continue;
            }
            if has("Cells") {
                for index in 0..self.pcr.phases.len() {
                    self.cell(index, Some(last), is_vary);
                }
                continue;
            }
            let pattern = &mut self.pcr.patterns[last];
            if let Some((_, count)) = word.split_once("back_") {
                let Ok(count) = count.parse::<usize>() else {
                    self.unknown(line, word);
                    continue;
                };
                match &mut pattern.background {
                    Background::Polynomial(values)
                    | Background::Cosine(values)
                    | Background::Chebyshev(values)
                    | Background::Debye {
                        polynomial: values, ..
                    } => {
                        let first = values.iter_mut().take(count);
                        first.for_each(|param| set(param, is_vary));
                    }
                    Background::Linear(_) | Background::Spline(_) => {
                        self.nothing(line, word, "the background is given by points");
                    }
                    Background::File(_) | Background::Filter(_) => {
                        let reason = format!("{word:?} for a background from a file");
                        self.log.drop(line, "command", reason);
                    }
                }
            } else if has("backgd") {
                let excluded: Vec<[f64; 2]> = (pattern.excluded.iter())
                    .map(|range| range.item.map(Number::get))
                    .collect();
                let is_used = |x: f64| !excluded.iter().any(|[a, b]| (*a..=*b).contains(&x));
                match &mut pattern.background {
                    Background::Linear(points) => (points.iter_mut())
                        .filter(|point| is_used(point.two_theta.get()))
                        .for_each(|point| set(&mut point.value, is_vary)),
                    Background::Spline(points) => {
                        (points.iter_mut()).for_each(|point| set(&mut point.value, is_vary));
                    }
                    _ => self.nothing(line, word, "the background is not given by points"),
                }
            } else if has("ratio") {
                let optics = pattern.optics.item;
                if pattern.flight.is_some()
                    || optics.ratio.get() == 0.0
                    || optics.lambda1.get() == optics.lambda2.get()
                {
                    self.nothing(line, word, "there is one wavelength only");
                } else {
                    set(&mut pattern.ratio, is_vary);
                }
            } else if let Some(flight) = &mut pattern.flight {
                let (law, thermal) = (&mut flight.law, flight.thermal.as_mut());
                match () {
                    () if has("zero") => set(&mut law.zero, is_vary),
                    () if has("dtt1") || has("dtt2") => {
                        let is_first = has("dtt1");
                        let [of_all, of_thermal] = if is_first {
                            [Some(&mut law.dtt1), thermal.map(|t| &mut t.dtt1)]
                        } else if thermal.is_some() {
                            [None, thermal.map(|t| &mut t.dtt2)]
                        } else {
                            [Some(&mut law.dtt2), None]
                        };
                        let is_thermal = has("dtt1t") || has("dtt2t");
                        for param in of_all.into_iter().chain(of_thermal.filter(|_| is_thermal)) {
                            set(param, is_vary);
                        }
                    }
                    () => {
                        let param = thermal.and_then(|t| match () {
                            () if has("Zt") => Some(&mut t.zero),
                            () if has("xcross") => Some(&mut t.x_cross),
                            () if has("width") => Some(&mut t.width),
                            () => None,
                        });
                        match param {
                            Some(param) => set(param, is_vary),
                            None => self.unknown_or_idle(line, word),
                        }
                    }
                }
            } else if let Some(energy) = &mut pattern.energy {
                let law = &mut energy.law;
                match () {
                    () if has("zero") => set(&mut law.zero, is_vary),
                    () if has("dtt1") || has("sycos") => set(&mut law.ste1, is_vary),
                    () if has("dtt2") || has("sysin") => set(&mut law.ste2, is_vary),
                    () => self.unknown_or_idle(line, word),
                }
            } else {
                let shifts = &mut pattern.shifts;
                match () {
                    () if has("zero") => set(&mut shifts.zero, is_vary),
                    () if has("sycos") => set(&mut shifts.sycos, is_vary),
                    () if has("sysin") => set(&mut shifts.sysin, is_vary),
                    () => self.unknown_or_idle(line, word),
                }
            }
        }
    }

    fn unknown_or_idle(&mut self, line: usize, word: &str) {
        const IDLE: [&str; 14] = [
            "add_back", "Microabs", "P0", "Cp", "Tau", "lambda", "Zt", "dtt1", "dtt2", "xcross",
            "width", "zero", "sycos", "sysin",
        ];
        if IDLE.contains(&word) {
            self.nothing(line, word, "the program leaves this one as it is");
        } else {
            self.unknown(line, word);
        }
    }

    /// Free or fix the cell in one pattern or all. Several have cells of their own.
    fn cell(&mut self, index: usize, pattern: Option<usize>, is_vary: bool) {
        let is_single = self.pcr.patterns.len() < 2;
        for place in 0..self.pcr.phases[index].contributions.len() {
            if pattern.is_some_and(|only| only != place) {
                continue;
            }
            for edge in 0..6 {
                let number = self.next;
                let own = &mut self.pcr.phases[index].contributions[place];
                let Some(own) = own else {
                    break;
                };
                let param = &mut *edges(own)[edge];
                if !is_vary || is_single {
                    set(param, is_vary);
                } else if !is_free(param) {
                    put(param, 10.0 * f64::from(number) + FREE);
                    self.next += 1;
                }
            }
        }
    }

    /// `VARY` and `FIX` of a phase, those of its name first.
    fn phase(&mut self, index: usize, steps: &[(bool, At<String>)]) {
        let name = self.pcr.phases[index].name.clone();
        let count = self.pcr.patterns.len();
        let mut asked: Vec<(bool, usize, Target)> = Vec::new();
        if let Some(own) = NameLine::read(&name.item) {
            for (is_vary, words) in [(true, own.vary), (false, own.fix)] {
                for (is_there, target) in [
                    (words.xyz, Target::Coordinates),
                    (words.b, Target::Displacements),
                    (words.cell, Target::Cell),
                    (words.moments, Target::Moments),
                    (words.waves, Target::Waves),
                ] {
                    if is_there {
                        asked.push((is_vary, name.line, target));
                    }
                }
                // By runs of the program a `FIX` of these takes back the `VARY`; codewords of the
                // file it clears for the positions alone.
                for (kind, is_there) in words.nuclear.into_iter().enumerate() {
                    let is_taken_back = is_vary && own.fix.nuclear[kind];
                    if is_there && !is_taken_back && (is_vary || kind == 0) {
                        asked.push((is_vary, name.line, Target::Nuclear(kind)));
                    }
                }
            }
        }
        for (is_vary, command) in steps {
            for word in words(&command.item) {
                // A second command on the line is one more word to the program.
                if number(word).is_some() || Verb::of(word).is_some() {
                    continue;
                }
                match target(word, &self.pcr.phases[index], count) {
                    Word::Target(Target::Nuclear(_)) if !is_vary => {
                        let why = "the program takes this in the name of the phase alone";
                        self.nothing(command.line, word, why);
                    }
                    Word::Target(target) => asked.push((*is_vary, command.line, target)),
                    Word::Nothing(why) => self.nothing(command.line, word, why),
                    Word::Unknown => self.unknown(command.line, word),
                }
            }
        }
        let is_all = (asked.iter()).any(|(vary, _, t)| *vary && matches!(t, Target::Displacements));
        let of_atom = |t: &Target| matches!(t, Target::Displacement(_));
        // A `FIX` of these holds wherever it stands; for the others the last word counts.
        let is_final = |t: &Target| !matches!(t, Target::Term(..) | Target::Displacement(_));
        let (last, first): (Vec<_>, Vec<_>) =
            (asked.into_iter()).partition(|(is_vary, _, t)| !is_vary && is_final(t));
        for (is_vary, line, target) in first.into_iter().chain(last) {
            if !is_vary && is_all && of_atom(&target) {
                self.nothing(line, "FIX b_…", "VARY b frees all atoms");
                continue;
            }
            self.act(index, is_vary, line, &target);
        }
    }

    /// Elements and values in turn: a negative value takes the place of those of the atoms, and any
    /// value makes one free parameter of them.
    fn one_displacement(&mut self, index: usize, command: &At<String>, is_fixed: bool) {
        let words = words(&command.item);
        let mut done = Vec::new();
        for pair in words.chunks(2) {
            let (&[kind, value], line) = (pair, command.line) else {
                self.nothing(command.line, pair[0], "it has no value behind it");
                continue;
            };
            let start = number(value).filter(|b| *b < 0.0);
            let start = start.and_then(|b| Number::new(-b));
            if done.contains(&kind) {
                self.nothing(line, kind, "the first value of an element counts");
                continue;
            }
            done.push(kind);
            let code = 10.0 * f64::from(self.fresh()) + 1.0;
            let atoms = self.pcr.phases[index].atoms.iter_mut();
            let own: Vec<&mut Atom> = atoms.filter(|atom| atom.kind == kind).collect();
            if own.is_empty() {
                self.nothing(line, kind, "no atom of the phase has this scattering type");
                continue;
            }
            for atom in own {
                if atom.beta.is_some() {
                    let reason = format!("{}: its tensor stays as it is", atom.label);
                    self.log.note(line, "command", reason);
                    continue;
                }
                if let Some(start) = start {
                    atom.site.biso.item.value = start;
                }
                put(&mut atom.site.biso, if is_fixed { FIXED } else { code });
            }
        }
    }

    fn fix_species(&mut self, index: usize, command: &At<String>) {
        for kind in words(&command.item) {
            let atoms = self.pcr.phases[index].atoms.iter_mut();
            let own: Vec<&mut Atom> = atoms.filter(|atom| atom.kind == kind).collect();
            if own.is_empty() {
                let why = "no atom of the phase has this scattering type";
                self.nothing(command.line, kind, why);
                continue;
            }
            for atom in own {
                displacement(atom, false);
                let site = &mut atom.site;
                for param in [&mut site.x, &mut site.y, &mut site.z, &mut site.occ] {
                    put(param, FIXED);
                }
                let moment = atom.moment.iter().flat_map(|moment| &moment.values);
                if moment.into_iter().any(is_free) {
                    let reason = format!("{}: its moment stays free", atom.label);
                    self.log.note(command.line, "command", reason);
                }
            }
        }
    }

    /// What the program does by itself with `Aut` = 1: a tensor with one free component is free in
    /// all of them, and an atom takes the place and the codewords of the first atom there.
    fn hold_together(&mut self, index: usize) {
        for atom in &mut self.pcr.phases[index].atoms {
            let is_open = |beta: &Beta| beta.values().iter().any(is_free);
            if atom.beta.as_ref().is_some_and(is_open) {
                displacement(atom, true);
            }
        }
        if !has_common_places(&self.pcr.phases[index]) {
            return;
        }
        for later in 1..self.pcr.phases[index].atoms.len() {
            let Some(first) = first_at(&self.pcr.phases[index].atoms, later) else {
                continue;
            };
            let next = &mut self.next;
            let (before, after) = self.pcr.phases[index].atoms.split_at_mut(later);
            let (from, to) = (&mut before[first], &mut after[0]);
            let places = [
                (&mut from.site.x, &mut to.site.x),
                (&mut from.site.y, &mut to.site.y),
                (&mut from.site.z, &mut to.site.z),
            ];
            let mut is_changed = false;
            for (from, to) in places {
                is_changed |= from.item.value != to.item.value;
                to.item.value = from.item.value;
                is_changed |= share(from, to, next);
            }
            is_changed |= match (&mut from.beta, &mut to.beta) {
                (Some(from), Some(to)) => {
                    let pairs = components(from).into_iter().zip(components(to));
                    pairs.fold(false, |is, (from, to)| share(from, to, next) || is)
                }
                _ => share(&mut from.site.biso, &mut to.site.biso, next),
            };
            if is_changed {
                let reason = format!(
                    "{} is at the place of {} and takes its coordinates and codewords, as the \
                     program does with Aut = 1",
                    to.label, from.label
                );
                self.log.note(to.site.x.line, "atoms", reason);
            }
        }
    }

    fn act(&mut self, index: usize, is_vary: bool, line: usize, target: &Target) {
        let phase = &mut self.pcr.phases[index];
        let is_of_atoms = matches!(
            target,
            Target::Coordinates
                | Target::Coordinate(..)
                | Target::Displacements
                | Target::Displacement(_)
                | Target::Occupancy(_)
        );
        if is_of_atoms && phase.control.item.jbt.abs() == 4 {
            let why = "in a phase with rigid bodies the program leaves the atoms as they are";
            self.nothing(line, if is_vary { "VARY" } else { "FIX" }, why);
            return;
        }
        let sites: Option<(Option<&str>, [bool; 3])> = match target {
            Target::Coordinates => Some((None, [true; 3])),
            Target::Coordinate(label, axes) => Some((Some(label), *axes)),
            _ => None,
        };
        if let Some((label, axes)) = sites {
            if phase.modes.is_some() {
                if is_vary {
                    let why = "the amplitudes of the modes give the coordinates";
                    self.nothing(line, "xyz", why);
                }
                return;
            }
            let atoms = phase.atoms.iter_mut();
            for atom in atoms.filter(|atom| label.is_none_or(|l| l == atom.label)) {
                let own = [&mut atom.site.x, &mut atom.site.y, &mut atom.site.z];
                let own = own.into_iter().zip(axes).filter(|(_, asked)| *asked);
                own.for_each(|(param, _)| set(param, is_vary));
            }
            return;
        }
        match target {
            Target::Displacements => {
                (phase.atoms.iter_mut()).for_each(|atom| displacement(atom, is_vary));
            }
            Target::Displacement(label) => (phase.atoms.iter_mut())
                .filter(|atom| atom.label == *label)
                .for_each(|atom| displacement(atom, is_vary)),
            Target::Occupancy(label) => (phase.atoms.iter_mut())
                .filter(|atom| atom.label == *label)
                .for_each(|atom| set(&mut atom.site.occ, is_vary)),
            Target::Cell => self.cell(index, None, is_vary),
            Target::Moments | Target::Waves if !is_vary => {
                self.nothing(line, "FIX", "the program does not fix moments by it");
            }
            Target::Moments | Target::Waves => {
                let is_wave = matches!(target, Target::Waves);
                let is_modulated = phase.superspace.is_some();
                let has_mean = phase.control.item.jbt.abs() == 10 || is_modulated;
                if (is_wave && !is_modulated) || !has_mean || phase.modes.is_some() {
                    self.nothing(line, "VARY", "the phase has no such components");
                    return;
                }
                for moment in phase.atoms.iter_mut().filter_map(|a| a.moment.as_mut()) {
                    let count = moment.values.len().min(3);
                    let (mean, waves) = moment.values.split_at_mut(count);
                    let own = if is_wave { waves } else { mean };
                    own.iter_mut().for_each(vary);
                }
            }
            Target::Nuclear(kind) => {
                let mut found = false;
                for waves in phase.atoms.iter_mut().filter_map(|a| a.modulation.as_mut()) {
                    let own: Vec<&mut Param> = match (kind, &mut waves.crenel) {
                        (0, _) => waves.positions.iter_mut().collect(),
                        (1, _) => waves.occupancies.iter_mut().collect(),
                        (2, _) => waves.displacements.iter_mut().collect(),
                        (3, _) => waves.tensors.iter_mut().collect(),
                        (_, Some(crenel)) => [&mut crenel.centre, &mut crenel.width]
                            .into_iter()
                            .chain(&mut crenel.positions)
                            .chain(&mut crenel.tensors)
                            .collect(),
                        (_, None) => Vec::new(),
                    };
                    found |= !own.is_empty();
                    own.into_iter().for_each(|param| set(param, is_vary));
                }
                if !found {
                    let why = "the phase has no such waves";
                    self.nothing(line, NUCLEAR[*kind], why);
                }
            }
            Target::Term(field, pattern) => {
                let mut found = false;
                for (place, own) in phase.contributions.iter_mut().enumerate() {
                    let is_asked = pattern.is_none_or(|n| n == place + 1);
                    let own = own.as_mut().filter(|c| is_asked && c.list.is_none());
                    if let Some(param) = own.and_then(field) {
                        set(param, is_vary);
                        found = true;
                    }
                }
                if !found {
                    let why = "no pattern of the phase has such a parameter";
                    self.nothing(line, "VARY", why);
                }
            }
            Target::Coordinates | Target::Coordinate(..) => {}
        }
    }

    /// One number for a value in all patterns of the phase.
    fn share_in_patterns(&mut self, index: usize, command: &At<String>) {
        for word in words(&command.item) {
            if word == "cell" {
                let numbers: [u32; 6] = std::array::from_fn(|_| self.fresh());
                let phase = &mut self.pcr.phases[index];
                for own in phase.contributions.iter_mut().flatten() {
                    for (param, number) in edges(own).into_iter().zip(numbers) {
                        put(param, 10.0 * f64::from(number) + FREE);
                    }
                }
                continue;
            }
            let Some(field) = term(word) else {
                self.unknown(command.line, word);
                continue;
            };
            if matches!(word, "scale" | "bov") {
                self.nothing(
                    command.line,
                    word,
                    "the program shares widths and cells only",
                );
                continue;
            }
            let number = self.fresh();
            let phase = &mut self.pcr.phases[index];
            for param in (phase.contributions.iter_mut().flatten()).filter_map(field) {
                put(param, 10.0 * f64::from(number) + FREE);
            }
        }
    }

    /// One number for a width in all phases and patterns, with the value of the first phase. The
    /// program takes `vv` alone as it stands, and any other with `_1` or after a word with it.
    fn share_in_phases(&mut self, command: &At<String>) {
        let mut is_open = false;
        for word in words(&command.item) {
            let (name, suffix) = match suffixed(word) {
                (name, Some(1)) => (name, true),
                _ => (word, false),
            };
            let Some(field) = term(name) else {
                self.unknown(command.line, word);
                continue;
            };
            is_open |= suffix;
            if matches!(name, "scale" | "bov") || !(is_open || name == "vv") {
                let why = "the program shares widths only, and only vv without _1";
                self.nothing(command.line, word, why);
                continue;
            }
            let number = self.fresh();
            let mut values: Vec<Option<Number>> = vec![None; self.pcr.patterns.len()];
            for phase in &mut self.pcr.phases {
                for (own, first) in phase.contributions.iter_mut().zip(&mut values) {
                    let Some(param) = own.as_mut().and_then(field) else {
                        continue;
                    };
                    let code = Number::new(10.0 * f64::from(number) + FREE).unwrap_or_default();
                    let value = *first.get_or_insert(param.item.value);
                    param.item = Coded { value, code };
                }
            }
        }
    }

    /// The value with a name, or a report why there is none.
    fn find(&mut self, line: usize, name: &str) -> Option<&mut Param> {
        match named(self.pcr, name) {
            Ok(param) => {
                if let (_, Some(_), Some(2..)) = placed(name) {
                    let reason = format!(
                        "{name:?} is taken for the value it names; the program takes that of \
                         another pattern"
                    );
                    self.log.note(line, "command", reason);
                }
                Some(param)
            }
            Err(Miss::PassedOver(why)) => {
                let reason = format!("{name:?} has no effect: {why}");
                self.log.note(line, "command", reason);
                None
            }
            Err(Miss::Unsupported(why)) => {
                let reason = format!("{name:?}: {why}");
                self.log.drop(line, "command", reason);
                None
            }
        }
    }

    /// `EQUAL parent child multiplier …`
    fn equal(&mut self, command: &At<String>) {
        let line = command.line;
        let words = words(&command.item);
        let Some((&name, children)) = words.split_first() else {
            return;
        };
        if children.len() < 2 {
            self.nothing(line, name, "no value with a multiplier follows");
            return;
        }
        let (next, scale) = (self.next, scale(name, &self.equal));
        let Some(parent) = self.find(line, name) else {
            return;
        };
        if parent.item.parameter() == 0 {
            let multiplier = match parent.item.multiplier() {
                0.0 => FREE * scale,
                own => own * scale,
            };
            put(
                parent,
                multiplier.signum() * (10.0 * f64::from(next) + multiplier.abs()),
            );
            let parent = *parent;
            self.pcr.numbered.insert(next, parent);
            self.scales.insert(next, scale);
            self.next += 1;
        }
        let Ok(parent) = named(self.pcr, name) else {
            return;
        };
        let own = parent.item.parameter();
        let shared = 10.0 * f64::from(own);
        let scale = self.scales.get(&own).copied().unwrap_or(1.0);
        for pair in children.chunks(2) {
            let Some(multiplier) = pair.get(1).and_then(|word| number(word)) else {
                self.nothing(line, pair[0], "no multiplier follows, which ends the line");
                return;
            };
            if multiplier.abs() * scale >= 10.0 {
                let reason = format!(
                    "the multiplier {multiplier} of {:?} is not below 10, and {name:?} has the \
                     number {own} already; without a codeword of its own it can be converted",
                    pair[0]
                );
                self.log.drop(line, "command", reason);
                continue;
            }
            if multiplier.abs() >= 10.0 {
                let reason = format!(
                    "{:?} follows {name:?} with {multiplier}, as written; the program reads the \
                     number of another parameter into a multiplier from 10",
                    pair[0]
                );
                self.log.note(line, "command", reason);
            }
            let code = match multiplier * scale {
                0.0 => FIXED,
                by => by.signum() * (shared + by.abs()),
            };
            if pair[0] == name {
                continue;
            }
            if let Some(param) = self.find(line, pair[0]) {
                put(param, code);
            }
        }
    }

    /// `MVARY name multiplier …`
    fn vary_listed(&mut self, command: &At<String>) {
        for pair in words(&command.item).chunks(2) {
            let Some(multiplier) = pair.get(1).and_then(|word| number(word)) else {
                let why = "no multiplier follows, which ends the line";
                return self.nothing(command.line, pair[0], why);
            };
            // One value alone is as free with any multiplier.
            let is_code = multiplier.abs() < 10.0;
            if let Some(param) = self.find(command.line, pair[0]) {
                put(param, if is_code { multiplier } else { FREE });
            }
        }
    }

    /// `MFIX name multiplier …`
    fn fix_listed(&mut self, command: &At<String>) {
        for pair in words(&command.item).chunks(2) {
            if let Some(param) = self.find(command.line, pair[0]) {
                put(param, FIXED);
            }
        }
    }
}

/// `name_ph1_pat2` as the name and the two numbers.
fn placed(name: &str) -> (&str, Option<usize>, Option<usize>) {
    let cut = |text: &'_ str, key: &str| -> Option<(usize, usize)> {
        let start = text.rfind(key)?;
        Some((start, text[start + key.len()..].parse().ok()?))
    };
    let (rest, pattern) = match cut(name, "_pat") {
        Some((end, number)) => (&name[..end], Some(number)),
        None => (name, None),
    };
    match cut(rest, "_ph") {
        Some((end, number)) => (&rest[..end], Some(number), pattern),
        None => (rest, None, pattern),
    }
}

/// The value with a name of the program's list of parameters.
fn named<'a>(pcr: &'a mut Pcr, name: &str) -> Result<&'a mut Param, Miss> {
    const IGNORED: [&str; 11] = [
        "U-Cagl", "V-Cagl", "W-Cagl", "L-Size", "S_L", "D_L", "Pref1", "Pref2", "Shap1", "Gam-1",
        "occ",
    ];
    let unknown = || Miss::Unsupported("no known name of a value here".to_owned());
    let (rest, phase, pattern) = placed(name);
    let is_amplitude =
        |own: &str| own == name || own == rest && phase.is_some() && pattern.is_some();
    let place = pcr.phases.iter().enumerate().find_map(|(i, own)| {
        let modes = own.modes.as_ref()?;
        let is_here = phase.is_none_or(|n| n == i + 1);
        let amplitudes = [&modes.displacive, &modes.magnetic];
        let at = |a: &&Amplitudes| a.values.iter().position(|v| is_amplitude(&v.0));
        let found = amplitudes
            .iter()
            .enumerate()
            .find_map(|(k, a)| Some((k, at(a)?)));
        found.filter(|_| is_here).map(|(k, at)| (i, k, at))
    });
    if let Some((i, k, at)) = place {
        let modes = pcr.phases[i].modes.as_mut().ok_or_else(unknown)?;
        let own = if k == 0 {
            &mut modes.displacive
        } else {
            &mut modes.magnetic
        };
        return own.values.get_mut(at).map(|v| &mut v.1).ok_or_else(unknown);
    }
    let kind = rest.split('_').next().unwrap_or_default();
    if IGNORED.contains(&rest) || IGNORED.contains(&kind) {
        return Err(Miss::PassedOver("the program does not find this name"));
    }
    let atom = |prefix: &str| rest.strip_prefix(prefix).map(str::to_owned);
    let kinds = [
        "X_", "Y_", "Z_", "Biso_", "Occ_", "Rx_", "Ry_", "Rz_", "Ix_", "Iy_", "Iz_",
    ];
    let found = kinds
        .iter()
        .enumerate()
        .find_map(|(i, p)| Some((i, atom(p)?)));
    if let (Some((kind, label)), None) = (found, pattern) {
        let phase = phase.and_then(|n| pcr.phases.get_mut(n.checked_sub(1)?));
        let phase = phase.ok_or(Miss::PassedOver("there is no such phase"))?;
        let is_modulated = phase.superspace.is_some();
        let has_modes = phase.modes.is_some();
        let atom = phase.atoms.iter_mut().find(|atom| atom.label == label);
        let atom = atom.ok_or(Miss::PassedOver("the phase has no such atom"))?;
        if kind < 3 && (has_modes || atom.rigid.is_some()) {
            let why = "modes or a rigid body give the coordinate";
            return Err(Miss::PassedOver(why));
        }
        if kind == 3 && atom.beta.is_some() {
            return Err(Miss::PassedOver("the atom has β in place of B"));
        }
        return match kind {
            0 => Ok(&mut atom.site.x),
            1 => Ok(&mut atom.site.y),
            2 => Ok(&mut atom.site.z),
            3 => Ok(&mut atom.site.biso),
            4 => Ok(&mut atom.site.occ),
            kind => (atom.moment.as_mut())
                .filter(|moment| !is_modulated && !moment.spherical)
                .and_then(|moment| moment.values.get_mut(kind - 5))
                .ok_or_else(unknown),
        };
    }
    let place = pattern.and_then(|n| n.checked_sub(1)).ok_or_else(unknown)?;
    let Some(phase) = phase else {
        let own = pcr.patterns.get_mut(place).ok_or_else(unknown)?;
        if let Some(number) = rest.strip_prefix("Bck_") {
            let number: usize = number.parse().map_err(|_| unknown())?;
            let value = match &mut own.background {
                Background::Polynomial(values)
                | Background::Cosine(values)
                | Background::Chebyshev(values)
                | Background::Debye {
                    polynomial: values, ..
                } => values.get_mut(number),
                Background::Linear(points) | Background::Spline(points) => {
                    points.get_mut(number).map(|point| &mut point.value)
                }
                Background::File(_) | Background::Filter(_) => None,
            };
            return value.ok_or_else(unknown);
        }
        if let Some(energy) = &mut own.energy {
            return match rest {
                "Zero" => Ok(&mut energy.law.zero),
                "Dtt1" => Ok(&mut energy.law.ste1),
                "Dtt2" => Ok(&mut energy.law.ste2),
                _ => Err(unknown()),
            };
        }
        let law = own.flight.as_mut().map(|flight| &mut flight.law);
        return match (rest, law) {
            ("Zero", Some(law)) => Ok(&mut law.zero),
            ("Dtt1", Some(law)) => Ok(&mut law.dtt1),
            ("Dtt2", Some(law)) => Ok(&mut law.dtt2),
            ("Zero", None) => Ok(&mut own.shifts.zero),
            ("SyCos", None) => Ok(&mut own.shifts.sycos),
            ("SySin", None) => Ok(&mut own.shifts.sysin),
            ("Cp_mabs", None) => {
                let own = own.microabsorption.as_mut();
                own.map(|own| &mut own.cp).ok_or_else(unknown)
            }
            // By either name the program refines the first wavelength.
            ("Lambda" | "Lambda_rat", None) => Ok(&mut own.shifts.lambda),
            _ => Err(unknown()),
        };
    };
    let phase = phase.checked_sub(1).and_then(|n| pcr.phases.get_mut(n));
    let own = phase.and_then(|phase| phase.contributions.get_mut(place)?.as_mut());
    let own = own.ok_or_else(unknown)?;
    let is_flight = own.flight.is_some();
    let field: Field = match rest {
        "Scale" => |c| Some(&mut c.sample.scale),
        "Bover" => |c| Some(&mut c.sample.bov),
        "Cell_A" => |c| Some(&mut c.cell.a),
        "Cell_B" => |c| Some(&mut c.cell.b),
        "Cell_C" => |c| Some(&mut c.cell.c),
        "Cell_D" => |c| Some(&mut c.cell.alpha),
        "Cell_E" => |c| Some(&mut c.cell.beta),
        "Cell_F" => |c| Some(&mut c.cell.gamma),
        "X-tan" if !is_flight => |c| Some(&mut c.widths.x),
        "Y-cos" if !is_flight => |c| Some(&mut c.widths.y),
        "G-Size" => |c| match &mut c.flight {
            Some(flight) => Some(&mut flight.g_size),
            None => Some(&mut c.widths.gau_siz),
        },
        "Asym1" if !is_flight => |c| Some(&mut c.shape.asy1),
        "Asym2" if !is_flight => |c| Some(&mut c.shape.asy2),
        "Asym3" if !is_flight => |c| Some(&mut c.shape.asy3),
        "Asym4" if !is_flight => |c| Some(&mut c.shape.asy4),
        "Sig-2" => |c| c.flight.as_mut().map(|f| &mut f.sigma2),
        "Sig-1" => |c| c.flight.as_mut().map(|f| &mut f.sigma1),
        "Sig-0" => |c| c.flight.as_mut().map(|f| &mut f.sigma0),
        "Sig-Q" => |c| c.flight.as_mut().map(|f| &mut f.sigma_q),
        "G-Str" => |c| c.flight.as_mut().map(|f| &mut f.g_strain),
        "Alpha1" => |c| c.flight.as_mut().map(|f| &mut f.alph1),
        _ => return Err(unknown()),
    };
    field(own).ok_or_else(unknown)
}
