//! Values and codewords as the parameters of a project.

use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write;

use super::background::{Series, Term};
use super::{Broadening, Log};
use crate::pcr::model::{Constraint, Limit, Param};
use crate::pcr::text::At;

/// What refines a value: a numbered parameter of the control file, or one of its own.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum Owner {
    Number(u32),
    Own(usize),
}

/// A refined value: it moves by `slope` when the parameter of the control file moves by one.
#[derive(Clone)]
struct Link {
    line: usize,
    /// Those with one number here were given together.
    call: usize,
    name: String,
    multiplier: f64,
    /// The program's value.
    given: f64,
    /// Our value is `gain`·givenⁿ + `shift`.
    gain: f64,
    value: f64,
    shift: f64,
    /// n, or none where no such formula holds beyond the present values.
    power: Option<i32>,
    /// Limits of our value that no line of the control file gives.
    ends: Option<[f64; 2]>,
}

impl Link {
    /// Whether a straight line gives this value from that of `master` wherever they move.
    fn follows(&self, master: &Link) -> bool {
        let parameter = |link: &Link| link.given / link.multiplier;
        let (a, b) = (parameter(self), parameter(master));
        match self.power {
            Some(1) => master.power == Some(1),
            Some(n) => master.power == Some(n) && (a - b).abs() <= 1.0e-6 * a.abs().max(b.abs()),
            None => false,
        }
    }

    /// Whether both are from one value of the control file, whose first is `other`.
    fn is_of_one_with(&self, other: &Link) -> bool {
        let label = |link: &Link| link.name.rsplit('/').next().map(str::to_owned);
        (self.line, self.given, self.multiplier) == (other.line, other.given, other.multiplier)
            && (self.call == other.call || label(self) == label(other))
    }

    /// The state of a power, by a value with the same number that is a multiple of the program's.
    fn by_line(&self, master: &Link) -> Option<String> {
        let n = self.power.filter(|n| *n > 1)?;
        if master.power != Some(1) || master.gain == 0.0 {
            return None;
        }
        let by = self.multiplier / (master.multiplier * master.gain);
        let start = self.given - by * master.value;
        let base = format!("({start:?} + {by:?} * {{{}}})", master.name);
        let product = vec![base; usize::try_from(n).ok()?].join(" * ");
        let (gain, shift) = (self.gain, self.shift);
        Some(format!("tie = \"{shift:?} + {gain:?} * {product}\""))
    }

    /// Whether it is the same function of the same value, as in another phase or pattern.
    fn equals(&self, other: &Link) -> bool {
        let label = |link: &Link| link.name.rsplit('/').next().map(str::to_owned);
        self.value == other.value
            && self.multiplier == other.multiplier
            && label(self) == label(other)
    }
}

/// How a value of the control file becomes ours: `gain`·value + `shift`.
#[derive(Clone, Copy)]
pub struct Unit {
    pub gain: f64,
    pub shift: f64,
}

impl Unit {
    pub fn scale(gain: f64) -> Self {
        Self { gain, shift: 0.0 }
    }

    /// The one that makes `value` into `ours`.
    pub fn meeting(gain: f64, value: f64, ours: f64) -> Self {
        Self {
            gain,
            shift: ours - gain * value,
        }
    }

    pub fn of(self, value: f64) -> f64 {
        self.gain * value + self.shift
    }
}

/// The refined amplitudes of modes, and what they move.
#[derive(Default)]
pub struct Amplitudes {
    /// By the place of the phase in the file and the name there.
    pub values: Vec<(usize, String, Param)>,
    /// For the number of a coordinate or component, the amplitudes that it is a sum of and how it
    /// moves with each.
    pub followers: BTreeMap<u32, Vec<(Param, f64)>>,
}

/// A value of the control file by those of the project: Σ factor × parameter + `constant`.
pub struct Sum {
    /// The value at the start.
    pub given: f64,
    pub terms: Vec<(f64, String)>,
    pub constant: f64,
    pub multiplier: f64,
}

/// What one number of the control file moves.
pub struct Searched<'a> {
    pub names: Vec<&'a str>,
    /// The one that the others are tied to.
    pub first: &'a str,
    pub limit: Option<&'a Limit>,
}

/// A change of a curve with one parameter of the control file.
pub struct Move {
    /// The first of the values with its number.
    pub param: Param,
    /// The change of each term when the parameter moves by one.
    pub rates: Vec<f64>,
}

struct Curve {
    names: Vec<String>,
    series: Series,
    /// What makes each move of the series.
    params: Vec<Param>,
}

/// The last number that a control file can use; those above are of the converter's own, for what
/// amplitudes of modes move.
pub const LAST: u32 = 1_000_000;

pub struct Links {
    /// Whether `Aut` lets a bare 1.00 stand for a parameter of its own.
    automatic: bool,
    /// Number of the last parameter that is refined; `Aut` counts them itself.
    last: u32,
    /// Parameters with a codeword after the last one.
    beyond: BTreeSet<u32>,
    /// The amplitudes of modes in the project.
    amplitudes: Vec<String>,
    followers: BTreeMap<u32, Vec<(Param, f64)>>,
    /// The first value in the file with each number.
    numbered: BTreeMap<u32, Param>,
    /// Numbers that others give.
    constraints: Vec<At<Constraint>>,
    calls: usize,
    values: BTreeMap<String, f64>,
    /// Coordinates and angles that symmetry leaves free and no codeword moves.
    at_rest: BTreeSet<String>,
    owned: BTreeMap<Owner, Vec<Link>>,
    /// The states of values that a formula gives.
    computed: BTreeMap<String, String>,
    count: usize,
    /// Backgrounds whose terms are not the program's.
    curves: Vec<Curve>,
    /// The pattern whose values come, when there are several.
    scope: Option<String>,
    /// The phase whose values come, when an earlier pattern has given those they share.
    known: Option<String>,
}

pub const CELL: [&str; 6] = ["a", "b", "c", "alpha", "beta", "gamma"];

impl Links {
    pub fn new(automatic: bool, count: i32) -> Self {
        Self {
            automatic,
            last: if automatic {
                u32::MAX
            } else {
                count.unsigned_abs()
            },
            beyond: BTreeSet::new(),
            amplitudes: Vec::new(),
            followers: BTreeMap::new(),
            numbered: BTreeMap::new(),
            constraints: Vec::new(),
            calls: 0,
            values: BTreeMap::new(),
            at_rest: BTreeSet::new(),
            owned: BTreeMap::new(),
            computed: BTreeMap::new(),
            count: 0,
            curves: Vec::new(),
            scope: None,
            known: None,
        }
    }

    /// `names` are those of the phases in the project, by their places in the file.
    pub fn with_amplitudes(
        mut self,
        amplitudes: Amplitudes,
        names: &[Option<String>],
        log: &mut Log,
    ) -> Self {
        self.followers = amplitudes.followers;
        for (phase, own, param) in amplitudes.values {
            let Some(Some(phase)) = names.get(phase) else {
                continue;
            };
            let own = own.replace(['/', '{', '}', '*', '"', '\\'], "_");
            let numbered = (2..).map(|i| format!("{phase}/amplitude_{own}_{i}"));
            let mut names = std::iter::once(format!("{phase}/amplitude_{own}")).chain(numbered);
            let is_new = |name: &String| !self.amplitudes.contains(name);
            let name = names.find(is_new).expect("endless");
            self.amplitudes.push(name.clone());
            self.set(&name, param.item.value.get());
            self.refine(name, param, Unit::scale(1.0), log);
        }
        self
    }

    /// The names of the amplitudes that a phase has.
    pub fn amplitudes(&self, phase: &str) -> Vec<&str> {
        let names = self.amplitudes.iter();
        names
            .filter_map(|name| name.strip_prefix(phase)?.strip_prefix("/amplitude_"))
            .collect()
    }

    pub fn with_numbered(self, numbered: BTreeMap<u32, Param>) -> Self {
        Self { numbered, ..self }
    }

    pub fn with_constraints(self, constraints: Vec<At<Constraint>>) -> Self {
        Self {
            constraints,
            ..self
        }
    }

    fn counts(&self, number: u32) -> bool {
        number <= self.last || number > LAST
    }

    /// The names from here on are of this pattern: `pattern/x` and what a phase has in each
    /// pattern take its name.
    pub fn enter(&mut self, scope: Option<String>) {
        self.scope = scope;
        self.known = None;
    }

    pub fn reenter(&mut self, known: Option<String>) {
        self.known = known;
    }

    /// The name in the project, or none for a shared value that is there already.
    fn placed(&self, name: String) -> Option<String> {
        let Some(scope) = &self.scope else {
            return Some(name);
        };
        let (owner, rest) = name.split_once('/')?;
        if owner == "pattern" {
            return Some(format!("{scope}/{rest}"));
        }
        if owner != scope && !rest.contains('/') && !CELL.contains(&rest) {
            return Some(format!("{scope}/{name}"));
        }
        (self.known.as_deref() != Some(owner)).then_some(name)
    }

    /// Give the terms that one pattern has for a phase the value without effect in the others, but
    /// for those `apart`, which the others do not have.
    pub fn neutral(&mut self, scopes: &[String], phase: &str, apart: &[Broadening]) {
        let is_term = |label: &str| {
            let coefficient = |rest: &str| rest.starts_with(|c: char| c.is_ascii_digit());
            ["march", "strain_mixing", "extinction", "b_overall"].contains(&label)
                || [
                    "size_",
                    "texture_",
                    "pole",
                    "shift_",
                    "variance_",
                    "lorentzian_",
                    "rise_",
                    "fall_",
                ]
                .iter()
                .any(|p| label.starts_with(p))
                || ["s", "strain"]
                    .iter()
                    .any(|p| label.strip_prefix(p).is_some_and(coefficient))
        };
        let owned = scopes.iter().map(|scope| format!("{scope}/{phase}/"));
        let labels: BTreeSet<String> = (owned.clone())
            .flat_map(|owner| {
                let names = self.values.keys();
                names.filter_map(move |name| name.strip_prefix(&owner))
            })
            .filter(|label| is_term(label) && !apart.iter().any(|own| own.has(label)))
            .map(str::to_owned)
            .collect();
        for owner in owned {
            for label in &labels {
                let is_flat_at_one = label == "march"
                    || label.starts_with("pole") && !label.starts_with("pole_share");
                let value = if is_flat_at_one { 1.0 } else { 0.0 };
                self.values
                    .entry(format!("{owner}{label}"))
                    .or_insert(value);
            }
        }
    }

    pub fn is_active(&self) -> bool {
        self.last != 0
    }

    /// Whether the codeword of a value moves it.
    pub fn refines(&mut self, param: Param) -> bool {
        let number = param.item.parameter();
        if !self.counts(number) && self.is_active() {
            self.beyond.insert(number);
        }
        self.can_move(param)
    }

    /// [`Links::refines`] without a record of a codeword beyond the last.
    pub fn can_move(&self, param: Param) -> bool {
        self.is_coded(param) && self.is_active() && self.counts(param.item.parameter())
    }

    /// Whether the codeword of a value names a parameter: a multiplier alone does with `Aut` only.
    pub fn is_coded(&self, param: Param) -> bool {
        param.item.is_refined() && (self.automatic || param.item.parameter() != 0)
    }

    pub fn set(&mut self, name: impl Into<String>, value: f64) {
        if let Some(name) = self.placed(name.into()) {
            self.values.insert(name, value);
        }
    }

    /// Add to a value, which stays as free as it is; what it was before.
    pub fn add(&mut self, name: impl Into<String>, more: f64) -> f64 {
        let Some(name) = self.placed(name.into()) else {
            return 0.0;
        };
        for link in self.owned.values_mut().flatten() {
            if link.name == name {
                link.value += more;
                link.shift += more;
            }
        }
        let value = self.values.entry(name).or_default();
        let before = *value;
        *value += more;
        before
    }

    /// Let `name` follow from `sources`, which stand in the formula in braces.
    pub fn compute(&mut self, name: &str, formula: &str, sources: &[&str]) {
        let Some(name) = self.placed(name.into()).filter(|_| self.is_active()) else {
            return;
        };
        let mut text = formula.to_owned();
        for source in sources {
            if let Some(placed) = self.placed((*source).into()) {
                text = text.replace(&format!("{{{source}}}"), &format!("{{{placed}}}"));
            }
        }
        self.computed.insert(name, format!("tie = \"{text}\""));
    }

    /// The values other than 0 that nothing refines, of those whose names begin with `stem`.
    pub fn fixed(&self, stem: &str) -> Vec<(String, f64)> {
        let Some(stem) = self.placed(stem.into()) else {
            return Vec::new();
        };
        let is_refined = |name: &str| {
            let mut links = self.owned.values().flatten();
            links.any(|link| link.name == name)
        };
        let all = self.values.range(stem.clone()..);
        all.take_while(|(name, _)| name.starts_with(&stem))
            .filter(|(name, value)| **value != 0.0 && !is_refined(name))
            .map(|(name, value)| (name.clone(), *value))
            .collect()
    }

    /// Free `name`, unless its codeword refines nothing.
    pub fn refine(&mut self, name: impl Into<String>, param: Param, unit: Unit, log: &mut Log) {
        self.link(vec![(name.into(), unit)], param, Some(1), log);
    }

    /// The same for several values that one codeword moves at once.
    pub fn refine_together(&mut self, names: Vec<(String, Unit)>, param: Param, log: &mut Log) {
        self.link(names, param, Some(1), log);
    }

    /// The same for a value that no straight line gives; no other can be tied to it.
    pub fn refine_alone(
        &mut self,
        name: impl Into<String>,
        param: Param,
        ours: f64,
        log: &mut Log,
    ) {
        let unit = Unit {
            gain: 0.0,
            shift: ours,
        };
        self.link(vec![(name.into(), unit)], param, None, log);
    }

    /// The same for a value that is `gain`·xⁿ and a constant, x the program's.
    pub fn refine_power(
        &mut self,
        name: impl Into<String>,
        param: Param,
        (gain, n): (f64, i32),
        ours: f64,
        log: &mut Log,
    ) {
        let unit = Unit::meeting(gain, param.item.value.get().powi(n), ours);
        self.link(vec![(name.into(), unit)], param, Some(n), log);
    }

    /// Set the terms of a curve, and free as many as it has moves.
    pub fn curve(
        &mut self,
        coefficients: Vec<f64>,
        moves: Vec<Move>,
        name: impl Fn(usize) -> String,
    ) {
        let names = (0..coefficients.len()).filter_map(|i| self.placed(name(i)));
        let names: Vec<String> = names.collect();
        for (name, value) in names.iter().zip(&coefficients) {
            self.values.insert(name.clone(), *value);
        }
        let (params, moves) = moves.into_iter().map(|m| (m.param, m.rates)).unzip();
        self.curves.push(Curve {
            names,
            series: Series {
                coefficients,
                deviation: 0.0,
                moves,
            },
            params,
        });
    }

    /// Whether the number moves something besides the terms of the curve at `index`.
    fn is_tied(&self, index: usize, number: u32) -> bool {
        let others = self.curves.iter().enumerate().filter(|(i, _)| *i != index);
        let mut others = others.flat_map(|(_, curve)| &curve.params);
        let has = |n: i32| u32::try_from(n) == Ok(number);
        let mut constraints = self.constraints.iter().map(|c| &c.item);
        number != 0
            && (self.owned.contains_key(&Owner::Number(number))
                || others.any(|param| param.item.parameter() == number)
                || constraints.any(|c| has(c.number) || c.terms.iter().any(|t| has(t.1))))
    }

    /// Give the states of the curves; one with a number of something else becomes as many values
    /// with numbers of their own.
    fn draw(&mut self, states: &mut BTreeMap<String, String>) {
        let tied = |(i, curve): (usize, &Curve)| {
            let mut numbers = curve.params.iter().map(|p| p.item.parameter());
            numbers.any(|number| self.is_tied(i, number))
        };
        let tied: Vec<bool> = self.curves.iter().enumerate().map(tied).collect();
        let curves = std::mem::take(&mut self.curves);
        for (
            Curve {
                names,
                series,
                params,
            },
            is_tied,
        ) in curves.into_iter().zip(tied)
        {
            if !is_tied {
                for (name, term) in names.iter().zip(series.terms()) {
                    let state = match term {
                        Term::Fixed => continue,
                        Term::Free => "refine = true".to_owned(),
                        Term::Tied(tie) => {
                            let terms = tie.terms.into_iter();
                            formula(tie.constant, terms.map(|(by, i)| (by, names[i].clone())))
                        }
                    };
                    states.insert(name.clone(), state);
                }
                continue;
            }
            for (param, rates) in params.iter().zip(&series.moves) {
                let coded = param.item;
                let (given, multiplier) = (coded.value.get(), coded.multiplier());
                self.calls += 1;
                let call = self.calls;
                let largest = rates.iter().fold(0.0, |m: f64, v| m.max(v.abs()));
                let of = |(i, rate): (usize, &f64)| Link {
                    line: param.line,
                    call,
                    name: names[i].clone(),
                    multiplier,
                    given,
                    gain: rate / multiplier,
                    value: series.coefficients[i],
                    shift: series.coefficients[i] - rate / multiplier * given,
                    power: Some(1),
                    ends: None,
                };
                let moved = rates.iter().enumerate();
                let moved = moved.filter(|(_, rate)| rate.abs() > 1.0e-10 * largest);
                let mut links: Vec<Link> = moved.map(of).collect();
                links.sort_by(|a, b| b.gain.abs().total_cmp(&a.gain.abs()));
                let owner = match coded.parameter() {
                    0 => {
                        self.count += 1;
                        Owner::Own(self.count)
                    }
                    number => Owner::Number(number),
                };
                self.owned.entry(owner).or_default().extend(links);
            }
        }
    }

    /// Free `name` in a way of the project's own.
    pub fn free(&mut self, name: String, value: f64) {
        self.free_together(vec![name], value);
    }

    /// The same for several that keep one value.
    pub fn free_together(&mut self, names: Vec<String>, value: f64) {
        let names = names.into_iter().map(|name| (name, value));
        self.free_within(names.collect(), None);
    }

    /// The same for several that keep their distances, with limits of the first.
    pub fn free_within(&mut self, names: Vec<(String, f64)>, ends: Option<[f64; 2]>) {
        if !self.is_active() {
            return;
        }
        let Some(&(_, given)) = names.first() else {
            return;
        };
        self.calls += 1;
        let call = self.calls;
        let placed = |(name, value)| Some((self.placed(name)?, value));
        let of = |(name, value)| Link {
            line: 0,
            call,
            name,
            multiplier: 1.0,
            given,
            gain: 1.0,
            value,
            shift: value - given,
            power: Some(1),
            ends,
        };
        let links: Vec<Link> = names.into_iter().filter_map(placed).map(of).collect();
        if !links.is_empty() {
            self.count += 1;
            self.owned.insert(Owner::Own(self.count), links);
        }
    }

    fn link(
        &mut self,
        names: Vec<(String, Unit)>,
        param: Param,
        power: Option<i32>,
        log: &mut Log,
    ) {
        let placed = |(name, unit)| Some((self.placed(name)?, unit));
        let names: Vec<(String, Unit)> = names.into_iter().filter_map(placed).collect();
        let coded = param.item;
        let Some((first, _)) = names.first() else {
            return;
        };
        if coded.is_refined() && !self.is_coded(param) && self.is_active() {
            let reason = format!("{first} has a multiplier but no parameter; it stays fixed");
            log.note(param.line, "codeword", reason);
        }
        if !self.refines(param) || coded.multiplier() == 0.0 {
            return;
        }
        self.calls += 1;
        let call = self.calls;
        let given = coded.value.get();
        let link = |(name, unit): (String, Unit)| Link {
            line: param.line,
            call,
            name,
            multiplier: coded.multiplier(),
            given,
            gain: unit.gain,
            value: unit.of(given.powi(power.unwrap_or(1))),
            shift: unit.shift,
            power,
            ends: None,
        };
        if let Some(terms) = self.followers.get(&coded.parameter()) {
            if power != Some(1) {
                let reason = format!("{first} is no multiple of a sum of amplitudes");
                log.drop(param.line, "codeword", reason);
                return;
            }
            for (amplitude, slope) in terms {
                let given = amplitude.item.value.get();
                let number = Owner::Number(amplitude.item.parameter());
                let links = self.owned.entry(number).or_default();
                links.extend(names.iter().map(|(name, unit)| {
                    let gain = unit.gain * slope * coded.multiplier();
                    let value = unit.of(coded.value.get());
                    Link {
                        line: amplitude.line,
                        call,
                        name: name.clone(),
                        multiplier: amplitude.item.multiplier(),
                        given,
                        gain,
                        value,
                        shift: value - gain * given,
                        power,
                        ends: None,
                    }
                }));
            }
            return;
        }
        let owner = match coded.parameter() {
            0 => {
                self.count += 1;
                Owner::Own(self.count)
            }
            number => Owner::Number(number),
        };
        let links = self.owned.entry(owner).or_default();
        for named in names {
            if !links.iter().any(|link| link.name == named.0) {
                links.push(link(named));
            }
        }
    }

    /// Whether more than one number moves this value.
    fn is_sum(&self, name: &str) -> bool {
        let movers = self.owned.values();
        let movers = movers.filter(|links| links.iter().any(|link| link.name == name));
        movers.count() > 1
    }

    /// Take out the numbers that add in one value, with all that these move, and give the states:
    /// as many of the values are free as the numbers can move apart, the others follow from them.
    fn sums(&mut self, limits: &[At<Limit>], states: &mut BTreeMap<String, String>, log: &mut Log) {
        let names = self.owned.values().flatten().map(|link| link.name.clone());
        let names: BTreeSet<String> = names.collect();
        for name in names {
            if !self.is_sum(&name) {
                continue;
            }
            let mut together = BTreeSet::from([name]);
            let mut owners: BTreeSet<Owner> = BTreeSet::new();
            loop {
                let more = (self.owned.iter())
                    .filter(|(_, links)| links.iter().any(|link| together.contains(&link.name)));
                let more: BTreeSet<Owner> = more.map(|(owner, _)| *owner).collect();
                if more == owners {
                    break;
                }
                owners = more;
                let links = owners.iter().flat_map(|owner| &self.owned[owner]);
                together.extend(links.map(|link| link.name.clone()));
            }
            let shared: BTreeSet<String> = (together.iter())
                .filter(|name| self.is_sum(name))
                .cloned()
                .collect();
            let moved: Vec<Vec<Link>> = (owners.iter())
                .filter_map(|owner| self.owned.remove(owner))
                .collect();
            let mut limited: BTreeMap<String, String> = BTreeMap::new();
            for (owner, links) in owners.iter().zip(&moved) {
                let is_own = |limit: &&At<Limit>| {
                    u32::try_from(limit.item.parameter).is_ok_and(|n| *owner == Owner::Number(n))
                };
                if let Some(limit) = limits.iter().find(is_own) {
                    let whole = links.iter().filter(|link| link.multiplier == 1.0);
                    let first = whole.clone().min_by_key(|link| link.line);
                    let mut same = whole.filter(|link| {
                        first.is_some_and(|first| link.given == first.given)
                            && link.power == Some(1)
                            && link.gain != 0.0
                            && !shared.contains(&link.name)
                    });
                    if let Some(link) = same.next() {
                        limited.insert(link.name.clone(), bounds(link, &limit.item));
                    } else {
                        let name = &links[0].name;
                        let reason = format!("{name} is a sum; those of one part are left out");
                        log.note(limit.line, "limits", reason);
                    }
                }
                let alone = links.iter().find(|link| {
                    link.power == Some(1) && link.gain != 0.0 && !shared.contains(&link.name)
                });
                for link in links.iter().filter(|link| link.power != Some(1)) {
                    let state = alone.filter(|_| !shared.contains(&link.name));
                    if let Some(state) = state.and_then(|master| link.by_line(master)) {
                        self.values.entry(link.name.clone()).or_insert(link.value);
                        states.insert(link.name.clone(), state);
                        continue;
                    }
                    let reason = format!("{} is no multiple of what adds to it", link.name);
                    log.drop(link.line, "codeword", reason);
                }
            }
            let slope = |name: &str, links: &Vec<Link>| {
                let link = links.iter().find(|link| link.name == name);
                let link = link.filter(|link| link.power == Some(1));
                link.map_or(0.0, |link| link.gain * link.multiplier)
            };
            // Each row with its first column that is not zero, and how it is made of the free ones.
            let mut rows: Vec<(usize, Vec<f64>, Vec<f64>)> = Vec::new();
            let mut free: Vec<(String, f64)> = Vec::new();
            let mut together: Vec<String> = together.into_iter().collect();
            together.sort_by_key(|name| !self.amplitudes.contains(name));
            for name in together {
                let mut row: Vec<f64> = moved.iter().map(|links| slope(&name, links)).collect();
                let size = row.iter().fold(0.0, |a: f64, b| a.max(b.abs()));
                let mut of = vec![0.0; free.len()];
                for (column, other, made) in &rows {
                    let by = row[*column] / other[*column];
                    row.iter_mut().zip(other).for_each(|(a, b)| *a -= by * b);
                    of.iter_mut().zip(made).for_each(|(a, b)| *a += by * b);
                }
                let link = moved.iter().flatten().find(|link| link.name == name);
                let Some(link) = link.filter(|_| size > 0.0) else {
                    continue;
                };
                self.values.entry(name.clone()).or_insert(link.value);
                if let Some(column) = row.iter().position(|v| v.abs() > 1.0e-9 * size) {
                    of.iter_mut().for_each(|v| *v = -*v);
                    of.push(1.0);
                    rows.push((column, row, of));
                    let ends = limited.remove(&name).unwrap_or_else(|| unlimited(link));
                    states.insert(name.clone(), format!("refine = true{ends}"));
                    free.push((name, link.value));
                    continue;
                }
                let constant = (of.iter().zip(&free))
                    .fold(link.value, |sum, (by, (_, start))| sum - by * start);
                let terms = of.iter().zip(&free).filter(|(by, _)| by.abs() > 1.0e-9);
                let terms = terms.map(|(by, (name, _))| (*by, name.clone()));
                let ends = limited.remove(&name).unwrap_or_default();
                states.insert(name, formula(constant, terms) + &ends);
            }
        }
    }

    /// Take out the numbers that the constraints give, and give the states of what these move.
    fn constrain(
        &mut self,
        limits: &[At<Limit>],
        states: &mut BTreeMap<String, String>,
        log: &mut Log,
    ) {
        const WHAT: &str = "linear constraint";
        let mut waiting = std::mem::take(&mut self.constraints);
        if !self.is_active() {
            return;
        }
        let of = |number: i32| u32::try_from(number).unwrap_or(0);
        let mut given: BTreeMap<u32, Result<Sum, String>> = BTreeMap::new();
        loop {
            let left: BTreeSet<i32> = waiting.iter().map(|c| c.item.number).collect();
            let is_ready = |c: &At<Constraint>| c.item.terms.iter().all(|t| !left.contains(&t.1));
            let (ready, rest): (Vec<_>, Vec<_>) = waiting.into_iter().partition(is_ready);
            waiting = rest;
            if ready.is_empty() {
                break;
            }
            for constraint in ready {
                let Constraint { number, terms, .. } = &constraint.item;
                let sum = self.combined(terms.iter().map(|(by, n)| (by.get(), of(*n))), &given);
                let sum = match self.follow_sum(of(*number), sum, states) {
                    Ok((sum, still)) => {
                        if !still.is_empty() {
                            let reason = format!(
                                "the program moves only the first value with number {number}; \
                                 fixed: {}",
                                still.join(", ")
                            );
                            log.note(constraint.line, WHAT, reason);
                        }
                        if let Some(limit) = limits.iter().find(|l| l.item.parameter == *number) {
                            let reason = format!("a constraint gives number {number}; left out");
                            log.note(limit.line, "limits", reason);
                        }
                        Ok(sum)
                    }
                    Err(reason) => {
                        log.drop(constraint.line, WHAT, reason);
                        Err(format!(
                            "number {number} is of a constraint that is left out"
                        ))
                    }
                };
                given.insert(of(*number), sum);
            }
        }
        for constraint in waiting {
            let number = constraint.item.number;
            let reason = format!("number {number} is given by numbers that depend on it");
            log.drop(constraint.line, WHAT, reason);
        }
    }

    /// Σ factor × value of the first bearer of a number.
    fn combined(
        &self,
        terms: impl Iterator<Item = (f64, u32)>,
        given: &BTreeMap<u32, Result<Sum, String>>,
    ) -> Result<Sum, String> {
        let mut factors: BTreeMap<String, f64> = BTreeMap::new();
        let (mut start, mut constant) = (0.0, 0.0);
        for (by, number) in terms {
            let own;
            let sum = match given.get(&number) {
                Some(sum) => sum.as_ref().map_err(Clone::clone)?,
                None => {
                    own = self.sum(number)?;
                    &own
                }
            };
            start += by * sum.given;
            constant += by * sum.constant;
            for (factor, name) in &sum.terms {
                *factors.entry(name.clone()).or_default() += by * factor;
            }
        }
        factors.retain(|_, factor| *factor != 0.0);
        Ok(Sum {
            given: start,
            terms: factors.into_iter().map(|(name, by)| (by, name)).collect(),
            constant,
            multiplier: 1.0,
        })
    }

    /// Make the first value with this number `sum`. By runs of the program its multiplier is
    /// without effect, and the other values with the number keep still; their names are returned.
    fn follow_sum(
        &mut self,
        number: u32,
        sum: Result<Sum, String>,
        states: &mut BTreeMap<String, String>,
    ) -> Result<(Sum, Vec<String>), String> {
        let sum = sum?;
        let first = self.sum(number)?;
        let own = self.first_of(number)?.clone();
        let (links, others): (Vec<Link>, Vec<Link>) = self.owned[&Owner::Number(number)]
            .iter()
            .cloned()
            .partition(|link| link.is_of_one_with(&own));
        for link in &links {
            if self.is_sum(&link.name) {
                return Err(format!("{} moves with another number too", link.name));
            }
            if link.power != Some(1) {
                return Err(format!("{} is no multiple of number {number}", link.name));
            }
        }
        self.owned.remove(&Owner::Number(number));
        for link in links {
            let by = link.gain;
            let constant = link.value + by * (sum.constant - first.given);
            let terms = sum.terms.iter();
            let terms = terms.map(|(factor, name)| (by * factor, name.clone()));
            states.insert(link.name.clone(), formula(constant, terms));
            let value = link.value + by * (sum.given - first.given);
            self.values.insert(link.name, value);
        }
        let mut still = Vec::new();
        for link in others {
            self.values.entry(link.name.clone()).or_insert(link.value);
            still.push(link.name);
        }
        Ok((sum, still))
    }

    /// The value that the program restrains under this number: the first in the file that has it.
    pub fn sum(&self, number: u32) -> Result<Sum, String> {
        let sum = self.moved(number)?;
        if let Some(first) = self.numbered.get(&number)
            && (first.item.value.get(), first.item.multiplier()) != (sum.given, sum.multiplier)
        {
            return Err(format!(
                "the first value with the number {number}, {} on line {}, is not converted, and \
                 the restraint is of that one",
                first.item.value, first.line
            ));
        }
        Ok(sum)
    }

    /// The first value converted with this number.
    fn first_of(&self, number: u32) -> Result<&Link, String> {
        // One value of the program can be in several of ours.
        let is_other =
            |link: &Link| link.power != Some(1) || link.gain == 0.0 || self.is_sum(&link.name);
        let links = self.owned.get(&Owner::Number(number));
        let first =
            links.and_then(|links| links.iter().min_by_key(|link| (link.line, is_other(link))));
        first.ok_or_else(|| format!("nothing here is refined as number {number}"))
    }

    fn moved(&self, number: u32) -> Result<Sum, String> {
        let link = self.first_of(number)?;
        if link.power != Some(1) || link.gain == 0.0 {
            return Err(format!(
                "{}, number {number}, is no multiple of the program's value",
                link.name
            ));
        }
        if self.is_sum(&link.name) {
            return Err(format!("{} moves with another number too", link.name));
        }
        let factor = 1.0 / link.gain;
        Ok(Sum {
            given: link.given,
            terms: vec![(factor, link.name.clone())],
            constant: link.given - factor * link.value,
            multiplier: link.multiplier,
        })
    }

    pub fn rest(&mut self, names: impl IntoIterator<Item = String>) {
        self.at_rest.extend(names);
    }

    pub fn at_rest(&self) -> impl Iterator<Item = &str> {
        self.at_rest.iter().map(String::as_str)
    }

    /// The names of all values so far.
    pub fn names(&self) -> impl Iterator<Item = &str> {
        self.values.keys().map(String::as_str)
    }

    pub fn searched<'a>(&'a self, limits: &'a [At<Limit>]) -> Vec<Searched<'a>> {
        let found = self.owned.iter().map(|(owner, links)| {
            let limit = limit_of(owner, limits);
            Searched {
                names: links.iter().map(|link| &*link.name).collect(),
                first: &links[self.first(owner, links, limit)].name,
                limit,
            }
        });
        found.collect()
    }

    /// The place of the value that the others with its number are tied to.
    fn first(&self, owner: &Owner, links: &[Link], limit: Option<&Limit>) -> usize {
        let is_line = |l: &Link| l.power == Some(1) && l.gain != 0.0;
        let whole = |l: &Link| l.multiplier == 1.0;
        // Limits are of the first value in the file with the number.
        let first = match owner {
            Owner::Number(number) if limit.is_some() => self.numbered.get(number),
            _ => None,
        };
        let is_first = |l: &Link| first.is_some_and(|p| p.item.value.get() == l.given);
        (links.iter())
            .position(|l| is_line(l) && whole(l) && is_first(l))
            .or_else(|| links.iter().position(|l| is_line(l) && whole(l)))
            .or_else(|| links.iter().position(is_line))
            .or_else(|| links.iter().position(whole))
            .unwrap_or(0)
    }

    /// The tables of `[parameters]`.
    pub fn toml(mut self, count: usize, limits: &[At<Limit>], log: &mut Log) -> String {
        if let (Some(first), Some(end)) = (self.beyond.first(), self.beyond.last()) {
            let reason = format!(
                "numbers {first} to {end} are above the number of refined parameters, {}; their \
                 values stay fixed",
                self.last
            );
            log.note(count, "codewords", reason);
        }
        let mut states = std::mem::take(&mut self.computed);
        let params = self.curves.iter().flat_map(|curve| &curve.params);
        let smooth: BTreeSet<u32> = params.map(|param| param.item.parameter()).collect();
        self.draw(&mut states);
        for limit in limits.iter().filter(|_| self.is_active()) {
            let number = u32::try_from(limit.item.parameter).unwrap_or(0);
            if !self.owned.contains_key(&Owner::Number(number)) {
                let reason = match smooth.contains(&number) {
                    true => format!("those of number {number}, a background term, are left out"),
                    false => format!("nothing here is refined as number {number}"),
                };
                log.note(limit.line, "limits", reason);
            }
        }
        self.constrain(limits, &mut states, log);
        self.sums(limits, &mut states, log);
        for (owner, links) in std::mem::take(&mut self.owned) {
            let limit = limit_of(&owner, limits);
            let place = self.first(&owner, &links, limit);
            let mut masters = vec![&links[place]];
            for (i, link) in links.iter().enumerate() {
                if i != place
                    && let Some(master) = masters.iter().find(|m| link.follows(m) || link.equals(m))
                {
                    let mut state = format!("tie = \"{{{}}}\"", master.name);
                    if link.follows(master) {
                        let n = link.power.unwrap_or(1);
                        let factor =
                            (link.multiplier / master.multiplier).powi(n) * link.gain / master.gain;
                        // Values of the control file have the digits it prints them with.
                        let offset = link.value - factor * master.value;
                        write!(state, ", factor = {factor:?}").expect("a String takes all");
                        if offset.abs() >= 1.0e-9 {
                            write!(state, ", offset = {offset:?}").expect("a String takes all");
                        }
                    }
                    states.insert(link.name.clone(), state);
                    continue;
                }
                if let Some(state) = link.by_line(&links[place]) {
                    states.insert(link.name.clone(), state);
                    continue;
                }
                let mut state = "refine = true".to_owned();
                match limit.filter(|_| i == place) {
                    Some(limit) => state.push_str(&bounds(link, limit)),
                    None => state.push_str(&unlimited(link)),
                }
                if i != place {
                    let reason = format!(
                        "{} is refined without its tie to {}",
                        link.name, links[place].name
                    );
                    log.note(link.line, "codeword", reason);
                    masters.push(link);
                }
                states.insert(link.name.clone(), state);
            }
            for link in links {
                self.values.entry(link.name).or_insert(link.value);
            }
        }
        let mut text = String::from("[parameters]\n");
        for (name, value) in &self.values {
            let state = states
                .remove(name)
                .map(|s| format!(", {s}"))
                .unwrap_or_default();
            writeln!(text, "\"{name}\" = {{ value = {value:?}{state} }}")
                .expect("a String takes all");
        }
        text
    }
}

fn limit_of<'a>(owner: &Owner, limits: &'a [At<Limit>]) -> Option<&'a Limit> {
    let of = |l: &At<Limit>| Owner::Number(u32::try_from(l.item.parameter).unwrap_or(0));
    let found = limits.iter().find(|l| *owner == of(l));
    found.map(|limit| &limit.item)
}

/// The state of a value that is Σ factor × another + `constant`.
fn formula(constant: f64, terms: impl IntoIterator<Item = (f64, String)>) -> String {
    let mut text = format!("tie = \"{constant:?}");
    for (factor, name) in terms {
        let sign = if factor < 0.0 { '-' } else { '+' };
        write!(text, " {sign} {:?} * {{{name}}}", factor.abs()).expect("a String takes all");
    }
    text + "\""
}

/// Limits of the program hold for the first value that moves one to one with the parameter.
fn bounds(link: &Link, limit: &Limit) -> String {
    let ours = |v: f64| match link.power {
        Some(n) => link.gain * v.powi(n) + link.shift,
        None => v,
    };
    let (low, high) = (limit.low.get(), limit.high.get());
    let turns = link.power == Some(2) && low < 0.0 && high > 0.0;
    let (a, b) = match turns {
        true => (ours(0.0), ours(low.abs().max(high))),
        false => (ours(low), ours(high)),
    };
    if a == b {
        return String::new();
    }
    format!(", min = {:?}, max = {:?}", a.min(b), a.max(b))
}

/// The program lets a B or an occupancy that has no limits go below zero, where the engine stops
/// without a `min`.
fn unlimited(link: &Link) -> String {
    if let Some([low, high]) = link.ends {
        let end = |name: &str, end: f64| match end.is_finite() {
            true => format!(", {name} = {end:?}"),
            false => String::new(),
        };
        return end("min", low) + &end("max", high);
    }
    let below = if link.name.ends_with("/uiso") {
        0.1
    } else if link.name.ends_with("/occ") {
        1.0
    } else {
        return String::new();
    };
    format!(", min = {:?}", link.value.min(0.0) - below)
}
