//! The walk of a run over the positions of atoms and bodies.

use std::collections::BTreeMap;

use crate::search::SearchError;
use crate::search::anneal::{Move, Options, Run, Searched, Start, Walk};
use crate::search::geometry::{Vector, about, compose};
use crate::search::problem::{Exchange, Moving, Point, Problem, Variable};
use crate::search::random::Random;
use crate::search::scattering::{Sums, Tables, Total};

/// Where a run is, with what it takes to calculate the next move from there.
pub(crate) struct Now<'a> {
    problem: &'a Problem,
    /// Of the sum of the squared deviations of the contacts.
    weight: f64,
    /// By rule, against one another.
    weights: Vec<f64>,
    point: Point,
    xyz: Vec<Vector>,
    /// By atom and row.
    sums: Vec<Vec<Sums>>,
    total: Vec<Total>,
    /// By rule.
    penalties: Vec<f64>,
    cost: f64,
    next: Next,
}

/// The move that is being tried.
struct Next {
    xyz: Vec<Vector>,
    moved: Vec<usize>,
    sums: Vec<Vec<Sums>>,
    total: Vec<Total>,
    penalties: Vec<f64>,
    calculated: Vec<f64>,
    tables: Tables,
    cost: f64,
}

impl<'a> Now<'a> {
    pub fn new(problem: &'a Problem, point: Point, options: &Options) -> Result<Self, SearchError> {
        let deviations: usize = problem
            .rules
            .iter()
            .map(crate::search::contacts::Rule::count)
            .sum();
        let atoms = problem.images.len();
        let mut now = Self {
            problem,
            weight: options.contact_weight / deviations.max(1) as f64,
            weights: (problem.rules.iter())
                .map(|rule| rule.weight(&options.weights))
                .collect(),
            xyz: vec![[f64::NAN; 3]; atoms],
            sums: vec![Vec::new(); atoms],
            total: problem.scattering.nothing(),
            penalties: vec![0.0; problem.rules.len()],
            cost: f64::INFINITY,
            next: Next {
                xyz: vec![[0.0; 3]; atoms],
                moved: Vec::new(),
                sums: vec![Vec::new(); atoms],
                total: Vec::new(),
                penalties: Vec::new(),
                calculated: vec![0.0; problem.target.count()],
                tables: Tables::default(),
                cost: 0.0,
            },
            point,
        };
        now.restart()?;
        Ok(now)
    }

    fn restart(&mut self) -> Result<(), SearchError> {
        self.settle()?;
        self.cost += self.problem.misfit(&self.total, &mut self.next.calculated);
        Ok(())
    }

    /// Calculates all but the misfit, which the cost is without.
    fn settle(&mut self) -> Result<(), SearchError> {
        self.xyz = self.problem.places(&self.point)?;
        self.total = self.problem.scattering.nothing();
        for (atom, sums) in self.sums.iter_mut().enumerate() {
            let scattering = &self.problem.scattering;
            scattering.atom(self.xyz[atom], &mut self.next.tables, sums);
            scattering.add(atom, sums, &mut self.total);
        }
        for i in 0..self.penalties.len() {
            self.penalties[i] = self.penalty(i, &self.xyz);
        }
        self.cost = self.weight * self.penalties.iter().sum::<f64>();
        Ok(())
    }

    /// For a problem whose misfit is found elsewhere: what [`Self::place`] does without it.
    pub fn settled(&mut self, point: Point) -> Result<(), SearchError> {
        self.point = point;
        self.settle()
    }

    /// What [`Self::attempt`] does without the misfit.
    pub fn advance(&mut self, point: &Point, by: Move) -> Result<(), SearchError> {
        let mut next = std::mem::replace(
            &mut self.next,
            Next {
                xyz: Vec::new(),
                moved: Vec::new(),
                sums: Vec::new(),
                total: Vec::new(),
                penalties: Vec::new(),
                calculated: Vec::new(),
                tables: Tables::default(),
                cost: 0.0,
            },
        );
        next.xyz.clone_from(&self.xyz);
        let units = match by {
            Move::Variable(i) => &self.problem.variables[i].units,
            Move::Exchange(i) => &self.problem.exchanges[i].units,
        };
        for &unit in units {
            self.problem.place(unit, point, &mut next.xyz)?;
        }
        next.moved.clear();
        (next.moved).extend((0..self.xyz.len()).filter(|&i| next.xyz[i] != self.xyz[i]));
        next.total.clone_from(&self.total);
        for &atom in &next.moved {
            let scattering = &self.problem.scattering;
            scattering.atom(next.xyz[atom], &mut next.tables, &mut next.sums[atom]);
            let sums = [&self.sums[atom][..], &next.sums[atom]];
            scattering.replace(atom, sums, &mut next.total);
        }
        next.penalties.clone_from(&self.penalties);
        for (i, rule) in self.problem.rules.iter().enumerate() {
            if next.moved.iter().any(|&atom| rule.concerns(atom)) {
                next.penalties[i] = self.penalty(i, &next.xyz);
            }
        }
        next.cost = self.weight * next.penalties.iter().sum::<f64>();
        self.next = next;
        Ok(())
    }

    pub fn total(&self) -> &[Total] {
        &self.total
    }

    pub fn xyz(&self) -> &[Vector] {
        &self.xyz
    }

    /// Of the last [`Self::advance`]: the structure factors and the cost.
    pub fn advanced(&self) -> (&[Total], f64) {
        (&self.next.total, self.next.cost)
    }

    /// The atoms that the last [`Self::advance`] moved, and where to.
    pub fn moved_atoms(&self) -> impl Iterator<Item = (usize, Vector)> {
        self.next.moved.iter().map(|&i| (i, self.next.xyz[i]))
    }

    /// Of the contacts, as squares to add up.
    pub fn deviations(&self, list: &mut Vec<f64>) {
        let problem = self.problem;
        for (rule, weight) in problem.rules.iter().zip(&self.weights) {
            let root = (self.weight * weight).sqrt();
            rule.deviations(&problem.cell, &problem.images, &self.xyz, |v| {
                list.push(root * v);
            });
        }
    }

    /// The mean of the contacts, as in [`Run::contacts`].
    pub fn contacts(&self) -> f64 {
        let rules = &self.problem.rules;
        let deviations: usize = rules.iter().map(crate::search::contacts::Rule::count).sum();
        self.penalties.iter().sum::<f64>() / deviations.max(1) as f64
    }

    fn penalty(&self, rule: usize, xyz: &[Vector]) -> f64 {
        let (problem, mut sum) = (self.problem, 0.0);
        let own = &problem.rules[rule];
        own.deviations(&problem.cell, &problem.images, xyz, |v| sum += v * v);
        self.weights[rule] * sum
    }
}

impl Walk for Now<'_> {
    type Point = Point;

    fn value(&self, point: &Point, at: usize) -> f64 {
        point.scalars[at]
    }

    fn moves(&self) -> [usize; 2] {
        [self.problem.variables.len(), self.problem.exchanges.len()]
    }

    /// As many as there are atoms and bodies.
    fn exchanges(&self) -> usize {
        let problem = self.problem;
        problem.units.len().min(problem.exchanges.len())
    }

    fn point(&self) -> &Point {
        &self.point
    }

    fn cost(&self) -> f64 {
        self.cost
    }

    fn moved(&self, by: Move, step: f64, random: &mut Random) -> Point {
        match by {
            Move::Variable(i) => moved(&self.point, &self.problem.variables[i], step, random),
            Move::Exchange(i) => exchanged(&self.point, &self.problem.exchanges[i]),
        }
    }

    fn attempt(&mut self, point: &Point, by: Move) -> Result<f64, SearchError> {
        self.advance(point, by)?;
        let next = &mut self.next;
        next.cost += self.problem.misfit(&next.total, &mut next.calculated);
        Ok(next.cost)
    }

    fn accept(&mut self, point: Point) {
        self.point = point;
        std::mem::swap(&mut self.xyz, &mut self.next.xyz);
        std::mem::swap(&mut self.total, &mut self.next.total);
        std::mem::swap(&mut self.penalties, &mut self.next.penalties);
        for &atom in &self.next.moved {
            std::mem::swap(&mut self.sums[atom], &mut self.next.sums[atom]);
        }
        self.cost = self.next.cost;
    }

    fn place(&mut self, point: Point) -> Result<(), SearchError> {
        self.point = point;
        self.restart()
    }

    fn freedom(&self) -> usize {
        self.problem.freedom()
    }

    fn shifted(&self, point: &Point, by: &[f64]) -> Point {
        shifted(self.problem, point, by)
    }

    fn residuals(&mut self) -> Vec<f64> {
        let problem = self.problem;
        let calculated = &mut self.next.calculated;
        problem.scattering.intensities(&self.total, calculated);
        let mut list = problem.target.residuals(calculated);
        self.deviations(&mut list);
        list
    }
}

impl Searched for Problem {
    type Walk<'a> = Now<'a>;

    fn start<'a>(&'a self, random: &mut Random, options: &Options) -> Result<Now<'a>, SearchError> {
        let point = match options.start {
            Start::Anywhere => self.anywhere(random),
            Start::Present => self.present()?,
        };
        Now::new(self, point, options)
    }

    fn anywhere(&self, random: &mut Random) -> Point {
        Problem::anywhere(self, random)
    }

    fn places_tried(&self, random: &mut Random) -> Result<Vec<Vector>, SearchError> {
        self.places(&self.anywhere(random))
    }

    fn ranges(&self) -> Vec<Vec<(String, f64)>> {
        Problem::ranges(self)
    }

    fn place_of(&self, name: &str) -> Option<usize> {
        Problem::place_of(self, name)
    }

    fn ended(&self, now: &Now<'_>, number: usize, temperatures: usize) -> Run {
        Run {
            number,
            misfit: now.cost - now.weight * now.penalties.iter().sum::<f64>(),
            contacts: now.contacts(),
            cost: now.cost,
            temperatures,
            undetermined: Vec::new(),
            misfits: Vec::new(),
            values: self.values(&now.point),
        }
    }

    fn difference(
        &self,
        a: &BTreeMap<String, f64>,
        b: &BTreeMap<String, f64>,
        within: f64,
    ) -> Result<Option<f64>, SearchError> {
        Problem::difference(self, a, b, within)
    }
}

fn moved(point: &Point, moving: &Moving, step: f64, random: &mut Random) -> Point {
    let mut point = point.clone();
    match moving.variable {
        Variable::Scalar { at, low, high, .. } => {
            let half = 0.5 * (high - low);
            let value = point.scalars[at] + step * half * random.signed();
            point.scalars[at] = within(&moving.variable, value);
        }
        Variable::Turn { body } => {
            let turn = about(random.direction(), 180.0 * step * random.unit());
            point.turns[body] = compose(turn, point.turns[body]);
        }
    }
    point
}

fn within(variable: &Variable, value: f64) -> f64 {
    match *variable {
        Variable::Scalar {
            low, high, repeats, ..
        } => folded([low, high], repeats, value),
        Variable::Turn { .. } => value,
    }
}

/// Goes on at the other end of a range that repeats, and turns back at a limit.
pub(crate) fn folded([low, high]: [f64; 2], repeats: bool, value: f64) -> f64 {
    let range = high - low;
    if repeats {
        low + (value - low).rem_euclid(range)
    } else {
        let off = (value - low).rem_euclid(2.0 * range);
        low + off.min(2.0 * range - off)
    }
}

/// Atoms that scatter alike in each other's places are a minimum that no path of small steps
/// leaves at a low temperature.
fn exchanged(point: &Point, exchange: &Exchange) -> Point {
    let mut point = point.clone();
    for &[a, b] in &exchange.pairs {
        point.scalars.swap(a, b);
    }
    point
}

impl Problem {
    /// As [`Walk::freedom`].
    pub(crate) fn freedom(&self) -> usize {
        (self.variables.iter())
            .map(|own| match own.variable {
                Variable::Scalar { .. } => 1,
                Variable::Turn { .. } => 3,
            })
            .sum()
    }
}

/// By small steps of all variables, a turn having three.
fn shifted(problem: &Problem, point: &Point, by: &[f64]) -> Point {
    let (mut point, mut by) = (point.clone(), by.iter().copied());
    let mut next = || by.next().unwrap_or_default();
    for moving in &problem.variables {
        match moving.variable {
            Variable::Scalar {
                at,
                low,
                high,
                repeats,
            } => {
                let value = point.scalars[at] + next() * (high - low);
                point.scalars[at] = if repeats {
                    within(&moving.variable, value)
                } else {
                    value.clamp(low, high)
                };
            }
            Variable::Turn { body } => {
                for axis in [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]] {
                    let turn = about(axis, 360.0 * next());
                    point.turns[body] = compose(turn, point.turns[body]);
                }
            }
        }
    }
    point
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_move_beyond_a_limit_turns_back_or_goes_on_from_the_other() {
        let of = |repeats| Variable::Scalar {
            at: 0,
            low: 10.0,
            high: 130.0,
            repeats,
        };
        for (value, joined, apart) in [
            (135.0, 15.0, 125.0),
            (7.0, 127.0, 13.0),
            (260.0, 20.0, 20.0),
            (50.0, 50.0, 50.0),
        ] {
            assert_eq!(within(&of(true), value), joined);
            assert_eq!(within(&of(false), value), apart);
        }
    }
}
