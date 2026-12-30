//! The search for a cell through both methods, all systems and volumes.

use std::sync::atomic::{AtomicU64, Ordering};

use serde::{Deserialize, Serialize};

use crate::index::form::{Lattice, System};
use crate::index::limits::Limits;
use crate::index::merit::{Cell, Line, Rules, polish};
use crate::index::reduce::{monoclinic, niggli, same_lattice};
use crate::index::zones::{Among, Known, Zone};
use crate::index::{IndexError, dichotomy, form, refuse, trial, zones};

/// What one method is to look for.
pub struct Task<'a> {
    pub system: System,
    pub lines: &'a [Line],
    pub rules: Rules,
    /// Å³, of the cells looked for.
    pub volume: [f64; 2],
    pub limits: &'a Limits,
    /// Zero shifts and the zones at each, if they are known.
    pub zones: Option<(&'a [f64], &'a [Vec<Zone>])>,
    /// A cell of this rank ends the search in a system of more than two constants.
    pub enough: f64,
    pub control: &'a Control<'a>,
}

pub struct Control<'a> {
    pub threads: usize,
    pub stop: &'a (dyn Fn() -> bool + Sync),
    pub tried: AtomicU64,
}

impl Control<'_> {
    pub fn stopped(&self) -> bool {
        (self.stop)()
    }

    pub fn note(&self, tried: u64) {
        self.tried.fetch_add(tried, Ordering::Relaxed);
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum Method {
    /// Boxes in the space of the constants, halved.
    Dichotomy,
    /// Small indices tried on base lines.
    Trial,
    /// Planes of the reciprocal lattice, put together.
    Zones,
}

impl Method {
    pub const ALL: [Self; 3] = [Self::Trial, Self::Dichotomy, Self::Zones];

    /// Zones are put together without the symmetry of the higher systems.
    pub fn finds(self, system: System) -> bool {
        self != Self::Zones || system >= System::Orthorhombic
    }
    /// Those of a search that names none.
    pub const USUAL: [Self; 2] = [Self::Trial, Self::Dichotomy];
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct Options {
    pub methods: Vec<Method>,
    pub systems: Vec<System>,
    /// How many of the first lines are used; the method of zones takes more where one zone holds
    /// nearly all of them, up to three times as many.
    pub lines: usize,
    /// How many of them may belong to something else.
    pub impurities: usize,
    /// The largest zero shift, in the unit of the pattern; 0 for none, and three times the usual
    /// tolerance of a line if it is not given.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub zero: Option<f64>,
    /// The largest volume in Å³; found from where the lines are densest if it is not given.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub volume: Option<f64>,
    pub limits: Limits,
    pub zones: Known,
    /// The least M(N) of a cell that is told.
    pub merit: f64,
}

impl Default for Options {
    fn default() -> Self {
        Self {
            methods: Method::USUAL.to_vec(),
            systems: System::ALL.to_vec(),
            lines: 20,
            impurities: 5,
            zero: None,
            volume: None,
            limits: Limits::default(),
            zones: Known::default(),
            merit: 5.0,
        }
    }
}

impl Options {
    pub const LEAST_LINES: usize = 5;

    pub fn check(&self) -> Result<(), IndexError> {
        if self.methods.is_empty() || self.systems.is_empty() {
            return refuse("name a method and a crystal system");
        }
        let found = |system: &System| self.methods.iter().any(|method| method.finds(*system));
        if !self.systems.iter().any(found) {
            return refuse(
                "zones give orthorhombic, monoclinic and triclinic cells: name one of them",
            );
        }
        if !(Self::LEAST_LINES..=40).contains(&self.lines) {
            return refuse("a cell is looked for with 5 to 40 lines");
        }
        if self.impurities + Self::LEAST_LINES > self.lines {
            return refuse(format!(
                "of {} lines at most {} may be left over: a cell needs five",
                self.lines,
                self.lines - Self::LEAST_LINES
            ));
        }
        if self.zero.is_some_and(|z| !(z >= 0.0 && z.is_finite())) {
            return refuse("the largest zero shift is a number not below zero");
        }
        if self.volume.is_some_and(|v| !(v > 0.0 && v.is_finite())) {
            return refuse("the largest volume is a number above zero");
        }
        self.limits.check(self.volume)?;
        self.zones.check()?;
        if !self.zones.is_empty() && !self.methods.contains(&Method::Zones) {
            return refuse("zones are given: name the method that puts them together");
        }
        if !(self.merit > 0.0 && self.merit.is_finite()) {
            return refuse("the least M(N) is a number above zero");
        }
        Ok(())
    }
}

/// Where a search is.
#[derive(Clone, Copy, Debug, PartialEq, Serialize)]
pub struct Stage {
    pub method: Method,
    pub system: System,
    pub impurities: usize,
    pub cells: usize,
    /// The best M(N) so far.
    pub best: Option<f64>,
}

/// A cell of this rank leaves lower systems and more impurities untried.
const SURE: f64 = 20.0;
/// With more lines left over than by a cell of this rank, only smaller ones are looked for.
const GOOD: f64 = 15.0;
/// A cell of this rank from one method is confirmed by the other, and not looked for anew.
const LIKELY: f64 = 10.0;
/// By how much more than zero, where cells of chance end, and than any other cell.
const STANDS: f64 = 2.0;
/// A cell that chance explains better by this much is a much worse one.
const BETTER: f64 = 5.0;
const KEPT: usize = 20;

/// Cells that a search holds at most, or up to twice as many until the worst are dropped: with
/// many lines left over there is no end of chance cells.
const HELD: usize = 200;

/// Adds a cell that a search found, unless one like it is there.
pub(crate) fn hold(found: &mut Vec<Cell>, cell: Cell) {
    if found.iter().any(|known| known.is_near(&cell)) {
        return;
    }
    found.push(cell);
    if found.len() >= 2 * HELD {
        found.sort_by(|a, b| b.rank.total_cmp(&a.rank));
        found.truncate(HELD);
    }
}

/// The cells that explain the lines, the best first. The first call of `told` at every stage; a
/// search that `stop` ends gives what it has.
pub fn index(
    lines: &[Line],
    options: &Options,
    threads: usize,
    told: &mut dyn FnMut(Stage),
    stop: &(dyn Fn() -> bool + Sync),
) -> Result<Vec<Cell>, IndexError> {
    let (mut lines, rest, zero) = divided(lines, options)?;
    let known = options.zones.among(&lines)?;
    if options.methods.contains(&Method::Zones) {
        zones::reach(&mut lines, rest, zero, options, threads);
    }
    let control = Control {
        threads,
        stop,
        tried: AtomicU64::new(0),
    };
    let mut hunt = Hunt {
        lines: &lines,
        options,
        zero,
        known,
        control,
        told,
        cells: Vec::new(),
        zones: (Vec::new(), Vec::new()),
    };
    for method in Method::ALL {
        if options.methods.contains(&method) {
            hunt.by(method);
        }
        if hunt.control.stopped() {
            break;
        }
    }
    hunt.cells.truncate(KEPT);
    Ok(hunt.cells)
}

/// The lines that count, by rising 1/d², and the largest zero shift.
pub(crate) fn prepared(lines: &[Line], options: &Options) -> Result<(Vec<Line>, f64), IndexError> {
    let (lines, _, zero) = divided(lines, options)?;
    Ok((lines, zero))
}

/// As [`prepared`], with the lines behind those that count.
fn divided(lines: &[Line], options: &Options) -> Result<(Vec<Line>, Vec<Line>, f64), IndexError> {
    let mut lines = lines.to_vec();
    if lines.iter().any(|l| {
        let sound = [l.q, l.tolerance, l.slope.abs(), l.weight]
            .iter()
            .all(|v| *v > 0.0 && v.is_finite());
        !(sound && l.place.is_finite())
    }) {
        return refuse("a line has a place, and 1/d², a tolerance and a weight above zero");
    }
    options.check()?;
    lines.sort_by(|a, b| a.q.total_cmp(&b.q));
    let rest = lines.split_off(options.lines.min(lines.len()));
    if lines.len() < Options::LEAST_LINES {
        return refuse(format!(
            "a cell needs five lines at least, and there are {}",
            lines.len()
        ));
    }
    let mut tolerances: Vec<f64> = lines.iter().map(|l| l.tolerance).collect();
    tolerances.sort_by(f64::total_cmp);
    let zero = options
        .zero
        .unwrap_or(3.0 * tolerances[tolerances.len() / 2]);
    Ok((lines, rest, zero))
}

impl Task<'_> {
    fn search(&self, method: Method) -> Vec<Cell> {
        match method {
            Method::Dichotomy => dichotomy::search(self),
            Method::Trial => trial::search(self),
            Method::Zones => zones::search(self),
        }
    }

    /// Whether some volume of these is in question.
    pub fn has(&self, [from, to]: [f64; 2]) -> bool {
        let volume = [from.max(self.volume[0]), to.min(self.volume[1])];
        volume[0] <= volume[1] && self.limits.volumes(volume)
    }

    /// Whether a cell that was found is told: the limits are on its usual setting.
    pub fn admits(&self, cell: &Cell) -> bool {
        if self.limits.depend_on_setting() {
            self.limits
                .admit(&usual(cell.clone(), self.lines, &self.rules))
        } else {
            self.limits.admit(cell)
        }
    }
}

struct Hunt<'a, 'b> {
    lines: &'a [Line],
    options: &'a Options,
    zero: f64,
    known: Among,
    control: Control<'a>,
    told: &'b mut dyn FnMut(Stage),
    cells: Vec<Cell>,
    /// Zero shifts and the zones at each, once they are looked for.
    zones: (Vec<f64>, Vec<Vec<Zone>>),
}

impl Hunt<'_, '_> {
    /// The systems of one or two constants take no time, and what lines left over keep from one
    /// of them would fit one of the others: they come with all numbers of impurities first.
    fn stages(&self) -> Vec<(usize, System)> {
        let mut all = Vec::new();
        let most = self.options.impurities;
        // More and more of them at a time: what fits with fewer is found again with more.
        let step = |spare: &usize| Some(spare + 1 + spare / 4).filter(|s| *s < most);
        let spares = std::iter::successors(Some(0), step).chain((most > 0).then_some(most));
        for simple in [true, false] {
            for spare in spares.clone() {
                let systems = System::ALL
                    .into_iter()
                    .filter(|s| (s.size() <= 2) == simple);
                all.extend(systems.map(|system| (spare, system)));
            }
        }
        all.retain(|(spare, system)| {
            self.options.systems.contains(system) && self.lines.len() >= system.size() + spare + 3
        });
        all
    }

    fn by(&mut self, method: Method) {
        let above = |cells: &[Cell], rank: f64| cells.first().filter(|c| c.rank >= rank).cloned();
        let left = |cell: &Cell| cell.lines.len() - cell.explained;
        let known = self.likely().cloned();
        if method == Method::Zones {
            let zeros = trial::zeros(self.lines, self.zero);
            let (own, spare) = (&self.known, self.options.impurities);
            let found = zones::all(self.lines, &zeros, own, spare, self.control.threads);
            self.zones = (zeros, found);
        }
        let stages = self.stages().into_iter();
        for (spare, system) in stages.filter(|(_, system)| method.finds(*system)) {
            let size = system.size();
            // What the other method found is only looked for where it is.
            let place = known
                .as_ref()
                .filter(|cell| cell.system == system && size > 2 && spare == left(cell));
            if size > 2 {
                let sure = above(&self.cells, SURE);
                if known.is_some() && place.is_none()
                    || known.is_none() && sure.is_some_and(|cell| size > cell.system.size())
                {
                    continue;
                }
            }
            (self.told)(Stage {
                method,
                system,
                impurities: spare,
                cells: self.cells.len(),
                best: self.cells.first().map(|cell| cell.m),
            });
            match place.cloned() {
                Some(cell) => self.confirm(method, &cell, spare),
                None => self.search(method, system, spare),
            }
            if self.control.stopped() {
                return;
            }
        }
    }

    /// The first cell if it is worth confirming only. Six constants cost so much of the rank that
    /// few triclinic cells reach `LIKELY`: a cell of a low system may stand out of all others.
    fn likely(&self) -> Option<&Cell> {
        let first = self.cells.first()?;
        let others = self.cells[1..].iter();
        let next = others
            .filter(|cell| !cell.is_multiple_of(first))
            .map(|cell| cell.rank)
            .fold(0.0, f64::max);
        let out = first.system.size() > 2 && first.rank >= next + STANDS;
        (first.rank >= LIKELY || out).then_some(first)
    }

    /// The volume at which the asymptotic number of places is that of the lines, where the lines
    /// are densest: at higher angles more and more of them are weak or merged, and the last ones
    /// say how far the data go, not how large the cell is.
    fn even(&self, system: System) -> f64 {
        let sphere = 4.0 / 3.0 * std::f64::consts::PI;
        let counted = self.lines.iter().zip(1..).skip(Options::LEAST_LINES - 1);
        counted
            .map(|(line, n)| f64::from(n) * system.multiplicity() / (sphere * line.q.powf(1.5)))
            .fold(0.0, f64::max)
    }

    fn search(&mut self, method: Method, system: System, spare: usize) {
        let even = self.even(system);
        // With fewer lines left over a cell was looked for before, by the steps of `stages`.
        let left = 4 * spare.saturating_sub(1) / 5;
        let own = 1.0 - left as f64 / self.lines.len() as f64;
        let largest = own * even / system.seen() * system.centred();
        let largest = self.options.volume.unwrap_or(largest);
        let largest = match self.cells.first() {
            Some(cell) if cell.rank >= GOOD && spare > cell.lines.len() - cell.explained => {
                largest.min(cell.primitive_volume() * system.centred())
            }
            Some(cell) if cell.rank >= SURE => {
                largest.min(2.0 * cell.primitive_volume() * system.centred())
            }
            _ => largest,
        };
        let mut shells = vec![[0.0, largest]];
        let mut to = 0.5 * even;
        // Lines at spacings next to nothing leave no volume to begin with.
        if method == Method::Dichotomy && system >= System::Orthorhombic && to > 0.0 {
            let mut from = 0.0;
            shells.clear();
            while from < largest {
                shells.push([from, to.min(largest)]);
                (from, to) = (to, 1.5 * to);
            }
        }
        for volume in shells {
            let rules = Rules {
                spare,
                zero: self.zero,
                least: self.options.merit,
            };
            let task = Task {
                system,
                lines: self.lines,
                rules,
                volume,
                limits: &self.options.limits,
                zones: Some((&self.zones.0, &self.zones.1)),
                enough: SURE,
                control: &self.control,
            };
            let mut sure = false;
            for cell in task.search(method) {
                let mut cell = usual(cell, self.lines, &rules);
                cell.methods = vec![method];
                sure |= cell.rank >= SURE;
                self.keep(cell);
            }
            self.sort();
            self.thin();
            if self.control.stopped() || sure {
                break;
            }
        }
    }

    /// Looks for the cell that another method found, near its volume and zero shift.
    fn confirm(&mut self, method: Method, known: &Cell, spare: usize) {
        let mut lines = self.lines.to_vec();
        for line in &mut lines {
            line.q -= line.slope * known.zero;
        }
        let rules = Rules {
            spare,
            zero: self.zero,
            least: self.options.merit,
        };
        let task = Task {
            system: known.system,
            lines: &lines,
            rules: Rules {
                zero: self.zero.min(lines[lines.len() / 2].tolerance),
                ..rules
            },
            volume: [0.95 * known.volume, 1.05 * known.volume],
            limits: &self.options.limits,
            zones: None,
            enough: known.rank - 1.0,
            control: &self.control,
        };
        for cell in task.search(method) {
            let own = cell.form().map(|full| cell.system.own(&full));
            let zero = cell.zero + known.zero;
            let again = own
                .and_then(|own| polish(cell.system, &own, zero, self.lines, &rules, (1.0, None)));
            if let Some(cell) = again {
                let mut cell = usual(cell, self.lines, &rules);
                cell.methods = vec![method];
                self.keep(cell);
            }
        }
        self.sort();
        self.thin();
    }

    /// The best first, but for the multiples of a cell that only explain a line or two
    /// more: one of many does so by chance.
    fn sort(&mut self) {
        self.cells.sort_by(|a, b| b.rank.total_cmp(&a.rank));
        let mut sorted: Vec<Cell> = Vec::new();
        for cell in std::mem::take(&mut self.cells) {
            let before = |known: &Cell| {
                known.explained > cell.explained
                    && known.rank < cell.rank + BETTER
                    && known.is_multiple_of(&cell)
            };
            let at = sorted.iter().position(before).unwrap_or(sorted.len());
            sorted.insert(at, cell);
        }
        self.cells = sorted;
    }

    /// Drops the larger cells that explain no more than a much better one: every multiple of a
    /// cell explains what it does.
    fn thin(&mut self) {
        let mut kept: Vec<Cell> = Vec::new();
        for cell in std::mem::take(&mut self.cells) {
            let better = |known: &Cell| {
                cell.primitive_volume() > 1.5 * known.primitive_volume()
                    && cell.explained <= known.explained
                    && cell.rank + BETTER < known.rank
            };
            if !kept.iter().any(better) {
                kept.push(cell);
            }
        }
        kept.truncate(HELD);
        self.cells = kept;
    }

    /// Of one lattice found twice, in two systems as well, the cell that chance explains less stays.
    fn keep(&mut self, cell: Cell) {
        let same = |known: &Cell| {
            same_lattice(
                (known.cell, known.lattice),
                (cell.cell, cell.lattice),
                2.0e-3,
            )
        };
        let Some(at) = self.cells.iter().position(same) else {
            self.cells.push(cell);
            return;
        };
        let known = &mut self.cells[at];
        let better = cell.rank > known.rank;
        let (mut stays, goes) = if better {
            (cell, known.clone())
        } else {
            (known.clone(), cell)
        };
        for method in goes.methods {
            if !stays.methods.contains(&method) {
                stays.methods.push(method);
            }
        }
        *known = stays;
    }
}

/// The cell in its usual setting.
pub(crate) fn usual(cell: Cell, lines: &[Line], rules: &Rules) -> Cell {
    let [a, b, c, ..] = cell.cell;
    let own = match cell.system {
        System::Orthorhombic => {
            let mut edges = match cell.lattice {
                Lattice::A => [b, c, a],
                Lattice::B => [a, c, b],
                _ => [a, b, c],
            };
            let sorted = if cell.lattice.points() == 2.0 && cell.lattice != Lattice::I {
                2
            } else {
                3
            };
            edges[..sorted].sort_by(f64::total_cmp);
            let [a, b, c] = edges;
            [a, b, c, 90.0, 90.0, 90.0]
        }
        System::Monoclinic => monoclinic(cell.cell, cell.lattice).0,
        System::Triclinic => niggli(cell.cell, cell.lattice),
        _ => return cell,
    };
    let form = form::inverse(own).map(|full| cell.system.own(&full));
    let again =
        form.and_then(|own| polish(cell.system, &own, cell.zero, lines, rules, (1.0, None)));
    match again {
        Some(again) if again.explained >= cell.explained => again,
        _ => cell,
    }
}
