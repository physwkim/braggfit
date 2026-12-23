use std::collections::BTreeMap;
use std::panic::{AssertUnwindSafe, catch_unwind, resume_unwind};
use std::sync::Mutex;
use std::sync::atomic::{AtomicUsize, Ordering};

use hrpd_engine::Control;
use serde::{Deserialize, Serialize};

use crate::geometry::{Vector, about, compose};
use crate::problem::{Exchange, Moving, Point, Problem, Variable};
use crate::random::Random;
use crate::scattering::Complex;
use crate::{SearchError, input};

/// Moves tried to find the first temperature.
const TRIALS: usize = 200;
/// Of the moves for the worse at the first temperature.
const FIRST_ACCEPTED: f64 = 0.85;
/// Rounds over all variables between two changes of the step sizes.
const ROUNDS: usize = 20;
/// Of the whole range: with all steps this small a run is over.
const LAST_STEP: f64 = 1.0e-2;
const POLISHING: usize = 30;

#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct Options {
    pub seed: u64,
    pub runs: usize,
    /// 0 for one on each processor. The result does not depend on it.
    pub threads: usize,
    /// How often each variable is moved at one temperature.
    pub cycles: usize,
    /// The ratio of one temperature to the one before.
    pub cooling: f64,
    /// At most.
    pub temperatures: usize,
    /// Of the mean squared deviation of the contacts, against the misfit of the data.
    pub contact_weight: f64,
    /// Two runs with no atom farther apart than this (Å) have found the same structure.
    pub same_within: f64,
}

impl Default for Options {
    fn default() -> Self {
        Self {
            seed: 1,
            runs: 10,
            threads: 0,
            cycles: 400,
            cooling: 0.95,
            temperatures: 400,
            contact_weight: 0.05,
            same_within: 0.3,
        }
    }
}

impl Options {
    fn check(&self) -> Result<(), SearchError> {
        if self.runs == 0 || self.cycles == 0 || self.temperatures == 0 {
            return Err(input("a search needs runs, cycles and temperatures"));
        }
        if !(self.cooling > 0.0 && self.cooling < 1.0) {
            return Err(input("the cooling has to be between 0 and 1"));
        }
        let fits = |v: f64| v.is_finite() && v >= 0.0;
        if !fits(self.contact_weight) || !fits(self.same_within) {
            return Err(input(
                "the weight of the contacts and the distance between equal structures cannot be \
                 below 0",
            ));
        }
        Ok(())
    }
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Run {
    /// From 0.
    pub number: usize,
    /// Σw(Iₒ − kI_c)² / ΣwIₒ², w = 1/σ²
    pub misfit: f64,
    /// Mean squared deviation of the contacts, in σ.
    pub contacts: f64,
    /// What the search makes small: the misfit and the weighted contacts.
    pub cost: f64,
    pub temperatures: usize,
    /// Of the free parameters, as a `Set` of each takes them into a project.
    pub values: BTreeMap<String, f64>,
}

/// Runs that found one structure.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Solution {
    /// Indices in [`Report::runs`], the best first: its values are those of the solution.
    pub runs: Vec<usize>,
    pub cost: f64,
    /// Å between the atoms of the best run and those of the farthest of the others.
    pub spread: f64,
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Report {
    /// The finished ones, by number.
    pub runs: Vec<Run>,
    /// The best first.
    pub solutions: Vec<Solution>,
    pub cancelled: bool,
}

impl Report {
    #[must_use]
    pub fn best(&self) -> Option<&Run> {
        let first = self.solutions.first()?;
        self.runs.get(*first.runs.first()?)
    }
}

/// Where a run is, with what it takes to calculate the next move from there.
struct Now<'a> {
    problem: &'a Problem,
    /// Of the sum of the squared deviations of the contacts.
    weight: f64,
    /// √w Iₒ, over the square root of their sum of squares, and √w.
    observed: Vec<f64>,
    roots: Vec<f64>,
    point: Point,
    xyz: Vec<Vector>,
    /// By atom and row.
    sums: Vec<Vec<Complex>>,
    total: Vec<[Complex; 2]>,
    /// By rule.
    penalties: Vec<f64>,
    cost: f64,
    next: Next,
}

/// The move that is being tried.
struct Next {
    xyz: Vec<Vector>,
    moved: Vec<usize>,
    sums: Vec<Vec<Complex>>,
    total: Vec<[Complex; 2]>,
    penalties: Vec<f64>,
    calculated: Vec<f64>,
    tables: Vec<Complex>,
    cost: f64,
}

impl<'a> Now<'a> {
    fn new(problem: &'a Problem, point: Point, weight: f64) -> Result<Self, SearchError> {
        let deviations: usize = problem.rules.iter().map(crate::contacts::Rule::count).sum();
        let roots: Vec<f64> = problem.observed.iter().map(|own| 1.0 / own.sigma).collect();
        let values = problem.observed.iter().map(|own| own.value);
        let observed: Vec<f64> = values
            .zip(&roots)
            .map(|(value, root)| value * root)
            .collect();
        let size = observed.iter().map(|v| v * v).sum::<f64>().sqrt();
        let atoms = problem.images.len();
        let rows = problem.scattering.rows();
        let mut now = Self {
            problem,
            weight: weight / deviations.max(1) as f64,
            observed: observed.into_iter().map(|v| v / size).collect(),
            roots,
            xyz: vec![[f64::NAN; 3]; atoms],
            sums: vec![Vec::new(); atoms],
            total: vec![[[0.0; 2]; 2]; rows],
            penalties: vec![0.0; problem.rules.len()],
            cost: f64::INFINITY,
            next: Next {
                xyz: vec![[0.0; 3]; atoms],
                moved: Vec::new(),
                sums: vec![Vec::new(); atoms],
                total: Vec::new(),
                penalties: Vec::new(),
                calculated: vec![0.0; problem.observed.len()],
                tables: Vec::new(),
                cost: 0.0,
            },
            point,
        };
        now.restart()?;
        Ok(now)
    }

    /// Calculates everything anew, so that the errors of the additions do not pile up.
    fn restart(&mut self) -> Result<(), SearchError> {
        self.xyz = self.problem.places(&self.point)?;
        self.total.fill([[0.0; 2]; 2]);
        for (atom, sums) in self.sums.iter_mut().enumerate() {
            let scattering = &self.problem.scattering;
            scattering.atom(self.xyz[atom], &mut self.next.tables, sums);
            scattering.add(atom, 1.0, sums, &mut self.total);
        }
        for i in 0..self.penalties.len() {
            self.penalties[i] = self.penalty(i, &self.xyz);
        }
        let misfit = misfit(
            self.problem,
            &self.observed,
            &self.roots,
            &self.total,
            &mut self.next.calculated,
        );
        self.cost = misfit + self.weight * self.penalties.iter().sum::<f64>();
        Ok(())
    }

    fn penalty(&self, rule: usize, xyz: &[Vector]) -> f64 {
        let (problem, mut sum) = (self.problem, 0.0);
        let rule = &problem.rules[rule];
        rule.deviations(&problem.cell, &problem.images, xyz, |v| sum += v * v);
        sum
    }

    /// The cost at `point`, which differs from the present one only in these units.
    fn attempt(&mut self, point: &Point, units: &[usize]) -> Result<f64, SearchError> {
        let mut next = std::mem::replace(
            &mut self.next,
            Next {
                xyz: Vec::new(),
                moved: Vec::new(),
                sums: Vec::new(),
                total: Vec::new(),
                penalties: Vec::new(),
                calculated: Vec::new(),
                tables: Vec::new(),
                cost: 0.0,
            },
        );
        next.xyz.clone_from(&self.xyz);
        for &unit in units {
            self.problem.place(unit, point, &mut next.xyz)?;
        }
        next.moved.clear();
        (next.moved).extend((0..self.xyz.len()).filter(|&i| next.xyz[i] != self.xyz[i]));
        next.total.clone_from(&self.total);
        for &atom in &next.moved {
            let scattering = &self.problem.scattering;
            scattering.atom(next.xyz[atom], &mut next.tables, &mut next.sums[atom]);
            scattering.add(atom, -1.0, &self.sums[atom], &mut next.total);
            scattering.add(atom, 1.0, &next.sums[atom], &mut next.total);
        }
        next.penalties.clone_from(&self.penalties);
        for (i, rule) in self.problem.rules.iter().enumerate() {
            if next.moved.iter().any(|&atom| rule.concerns(atom)) {
                next.penalties[i] = self.penalty(i, &next.xyz);
            }
        }
        let misfit = misfit(
            self.problem,
            &self.observed,
            &self.roots,
            &next.total,
            &mut next.calculated,
        );
        next.cost = misfit + self.weight * next.penalties.iter().sum::<f64>();
        self.next = next;
        Ok(self.next.cost)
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

    /// Metropolis et al., J. Chem. Phys. 21 (1953) 1087. Whether it was taken.
    fn step(
        &mut self,
        point: Point,
        units: &[usize],
        temperature: f64,
        random: &mut Random,
    ) -> Result<bool, SearchError> {
        let worse = self.attempt(&point, units)? - self.cost;
        let taken = worse <= 0.0 || random.unit() < (-worse / temperature).exp();
        if taken {
            self.accept(point);
        }
        Ok(taken)
    }

    /// Its squares add up to the cost.
    fn residuals(&mut self) -> Vec<f64> {
        let problem = self.problem;
        let calculated = &mut self.next.calculated;
        problem.scattering.intensities(&self.total, calculated);
        let scale = scale(&self.observed, &self.roots, calculated);
        let pairs = self.observed.iter().zip(&self.roots).zip(&*calculated);
        let mut list: Vec<f64> = pairs.map(|((o, root), c)| o - scale * root * c).collect();
        let root = self.weight.sqrt();
        for rule in &problem.rules {
            rule.deviations(&problem.cell, &problem.images, &self.xyz, |v| {
                list.push(root * v);
            });
        }
        list
    }
}

struct Best {
    cost: f64,
    point: Point,
}

impl Best {
    fn keep(&mut self, now: &Now) {
        if now.cost < self.cost {
            self.cost = now.cost;
            self.point.clone_from(&now.point);
        }
    }
}

/// The best k of Σ(o − k√w c)², which is not below 0 as no value of c is.
fn scale(observed: &[f64], roots: &[f64], calculated: &[f64]) -> f64 {
    let (mut both, mut square) = (0.0, 0.0);
    for ((o, root), c) in observed.iter().zip(roots).zip(calculated) {
        let c = root * c;
        both += o * c;
        square += c * c;
    }
    if square > 0.0 {
        (both / square).max(0.0)
    } else {
        0.0
    }
}

fn misfit(
    problem: &Problem,
    observed: &[f64],
    roots: &[f64],
    total: &[[Complex; 2]],
    calculated: &mut [f64],
) -> f64 {
    problem.scattering.intensities(total, calculated);
    let scale = scale(observed, roots, calculated);
    let pairs = observed.iter().zip(roots).zip(&*calculated);
    pairs
        .map(|((o, root), c)| (o - scale * root * c).powi(2))
        .sum()
}

/// A point one step of at most `step`, a part of the whole range, away.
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

/// Goes on at the other end of a range that repeats, and turns back at a limit.
fn within(variable: &Variable, value: f64) -> f64 {
    let Variable::Scalar {
        low, high, repeats, ..
    } = *variable
    else {
        return value;
    };
    let range = high - low;
    if repeats {
        low + (value - low).rem_euclid(range)
    } else {
        let off = (value - low).rem_euclid(2.0 * range);
        low + off.min(2.0 * range - off)
    }
}

/// The temperature at which that part of the moves for the worse is taken: Johnson, Aragon,
/// McGeoch & Schevon, Oper. Res. 37 (1989) 865.
fn first_temperature(now: &mut Now, random: &mut Random) -> Result<f64, SearchError> {
    let (mut sum, mut count) = (0.0, 0);
    for trial in 0..TRIALS {
        let moving = &now.problem.variables[trial % now.problem.variables.len()];
        let point = moved(&now.point, moving, 1.0, random);
        let before = now.cost;
        let cost = now.attempt(&point, &moving.units)?;
        if cost > before {
            sum += cost - before;
            count += 1;
        }
        now.accept(point);
    }
    Ok(sum / f64::from(count.max(1)) / -FIRST_ACCEPTED.ln())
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

/// Metropolis steps of one variable at a time, their size kept so that about half are taken, and
/// as many exchanges of two places as there are atoms and bodies.
fn anneal(
    problem: &Problem,
    options: &Options,
    number: usize,
    control: &Control,
) -> Result<Option<Run>, SearchError> {
    let mut random = Random::new(options.seed, number as u64 + 1);
    let start = problem.anywhere(&mut random);
    let mut now = Now::new(problem, start, options.contact_weight)?;
    let mut temperature = first_temperature(&mut now, &mut random)?;
    let count = problem.variables.len();
    let mut steps = vec![1.0_f64; count];
    let exchanges = problem.units.len().min(problem.exchanges.len());
    let mut best = Best {
        cost: now.cost,
        point: now.point.clone(),
    };
    let mut done = 0;
    while done < options.temperatures && steps.iter().any(|step| *step > LAST_STEP) {
        now.restart()?;
        let mut taken = vec![0_usize; count];
        let mut tried = 0;
        for cycle in 0..options.cycles {
            if control.is_cancelled() {
                return Ok(None);
            }
            for (i, moving) in problem.variables.iter().enumerate() {
                let point = moved(&now.point, moving, steps[i], &mut random);
                if now.step(point, &moving.units, temperature, &mut random)? {
                    taken[i] += 1;
                    best.keep(&now);
                }
            }
            for _ in 0..exchanges {
                let any = random.unit() * problem.exchanges.len() as f64;
                let exchange = &problem.exchanges[any as usize];
                let point = exchanged(&now.point, exchange);
                if now.step(point, &exchange.units, temperature, &mut random)? {
                    best.keep(&now);
                }
            }
            tried += 1;
            if tried == ROUNDS || cycle + 1 == options.cycles {
                for (step, taken) in steps.iter_mut().zip(&mut taken) {
                    *step = resized(*step, *taken as f64 / tried as f64);
                    *taken = 0;
                }
                tried = 0;
            }
        }
        temperature *= options.cooling;
        done += 1;
    }
    now.point = best.point;
    now.restart()?;
    polish(&mut now)?;
    let contacts = now.penalties.iter().sum::<f64>();
    let deviations: usize = problem.rules.iter().map(crate::contacts::Rule::count).sum();
    Ok(Some(Run {
        number,
        misfit: now.cost - now.weight * contacts,
        contacts: contacts / deviations.max(1) as f64,
        cost: now.cost,
        temperatures: done,
        values: problem.values(&now.point),
    }))
}

/// Corana, Marchesi, Martini & Ridella, ACM Trans. Math. Softw. 13 (1987) 262, step 3, c = 2.
fn resized(step: f64, accepted: f64) -> f64 {
    let step = if accepted > 0.6 {
        step * (1.0 + 2.0 * (accepted - 0.6) / 0.4)
    } else if accepted < 0.4 {
        step / (1.0 + 2.0 * (0.4 - accepted) / 0.4)
    } else {
        step
    };
    step.min(1.0)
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

/// Least squares from the end of a run: Levenberg–Marquardt with numerical derivatives.
fn polish(now: &mut Now) -> Result<(), SearchError> {
    const STEP: f64 = 1.0e-6;
    let problem = now.problem;
    let count: usize = (problem.variables.iter())
        .map(|own| match own.variable {
            Variable::Scalar { .. } => 1,
            Variable::Turn { .. } => 3,
        })
        .sum();
    let mut damping = 1.0e-3;
    for _ in 0..POLISHING {
        let (start, cost) = (now.point.clone(), now.cost);
        let residuals = now.residuals();
        let mut slopes = Vec::with_capacity(count);
        for i in 0..count {
            let mut ends = [Vec::new(), Vec::new()];
            for (end, sign) in ends.iter_mut().zip([-1.0, 1.0]) {
                let mut by = vec![0.0; count];
                by[i] = sign * STEP;
                now.point = shifted(problem, &start, &by);
                now.restart()?;
                *end = now.residuals();
            }
            let [low, high] = &ends;
            let pairs = low.iter().zip(high);
            slopes.push(
                pairs
                    .map(|(a, b)| (b - a) / (2.0 * STEP))
                    .collect::<Vec<_>>(),
            );
        }
        let dot = |a: &[f64], b: &[f64]| a.iter().zip(b).map(|(a, b)| a * b).sum::<f64>();
        let normal: Vec<Vec<f64>> = (slopes.iter())
            .map(|a| slopes.iter().map(|b| dot(a, b)).collect())
            .collect();
        let right: Vec<f64> = slopes.iter().map(|a| -dot(a, &residuals)).collect();
        let mut better = false;
        while damping < 1.0e6 {
            let by = solve(&normal, &right, damping);
            now.point = shifted(problem, &start, &by);
            now.restart()?;
            better = now.cost < cost;
            if better {
                damping = (0.1 * damping).max(1.0e-9);
                break;
            }
            damping *= 10.0;
        }
        if !better {
            now.point = start;
            now.restart()?;
            return Ok(());
        }
        if cost - now.cost < 1.0e-9 * cost {
            return Ok(());
        }
    }
    Ok(())
}

/// Cholesky's method, with the diagonal enlarged. A variable of no effect gets no shift.
fn solve(normal: &[Vec<f64>], right: &[f64], damping: f64) -> Vec<f64> {
    let count = right.len();
    let largest = (0..count).map(|i| normal[i][i]).fold(0.0, f64::max);
    let mut factor = vec![vec![0.0; count]; count];
    let mut x = right.to_vec();
    for i in 0..count {
        for j in 0..=i {
            let mut sum = normal[i][j];
            if i == j {
                sum += damping * normal[i][i] + 1.0e-12 * largest;
            }
            sum -= (0..j).map(|k| factor[i][k] * factor[j][k]).sum::<f64>();
            factor[i][j] = if i == j {
                sum.max(1.0e-15 * largest).sqrt()
            } else {
                sum / factor[j][j]
            };
        }
    }
    if largest == 0.0 {
        return vec![0.0; count];
    }
    for i in 0..count {
        let sum: f64 = (0..i).map(|k| factor[i][k] * x[k]).sum();
        x[i] = (x[i] - sum) / factor[i][i];
    }
    for i in (0..count).rev() {
        let sum: f64 = (i + 1..count).map(|k| factor[k][i] * x[k]).sum();
        x[i] = (x[i] - sum) / factor[i][i];
    }
    x
}

/// Simulated annealing (Kirkpatrick, Gelatt & Vecchi, Science 220 (1983) 671) from as many random
/// starts as there are runs. `finished` is told of each run as it ends, in any order. A panic in
/// a run goes on in the caller, and no further run is started.
pub fn search(
    problem: &Problem,
    options: &Options,
    control: &Control,
    finished: &(dyn Fn(&Run) + Sync),
) -> Result<Report, SearchError> {
    options.check()?;
    let threads = match options.threads {
        0 => std::thread::available_parallelism().map_or(1, usize::from),
        threads => threads,
    };
    let next = AtomicUsize::new(0);
    let results = Mutex::new(Vec::new());
    let work = || {
        loop {
            let number = next.fetch_add(1, Ordering::Relaxed);
            if number >= options.runs || control.is_cancelled() {
                break;
            }
            let run = anneal(problem, options, number, control).transpose();
            if let Some(Ok(run)) = &run {
                finished(run);
            }
            let mut results = results
                .lock()
                .unwrap_or_else(std::sync::PoisonError::into_inner);
            results.extend(run);
        }
    };
    let worker = || {
        catch_unwind(AssertUnwindSafe(work)).inspect_err(|_| {
            next.store(options.runs, Ordering::Relaxed);
        })
    };
    let ended = std::thread::scope(|scope| {
        let workers = 0..threads.min(options.runs);
        let workers: Vec<_> = workers.map(|_| scope.spawn(worker)).collect();
        let ended = workers.into_iter().map(|worker| worker.join().flatten());
        ended.collect::<Vec<_>>()
    });
    // The scope itself would replace what the panic says.
    if let Some(panic) = ended.into_iter().find_map(Result::err) {
        resume_unwind(panic);
    }
    let results = results
        .into_inner()
        .unwrap_or_else(std::sync::PoisonError::into_inner);
    let mut runs = results.into_iter().collect::<Result<Vec<_>, _>>()?;
    runs.sort_by_key(|run| run.number);
    Ok(Report {
        cancelled: runs.len() < options.runs,
        solutions: solutions(problem, &runs, options.same_within)?,
        runs,
    })
}

/// Each run belongs to the best one that it equals.
fn solutions(problem: &Problem, runs: &[Run], within: f64) -> Result<Vec<Solution>, SearchError> {
    let mut order: Vec<usize> = (0..runs.len()).collect();
    order.sort_by(|&a, &b| runs[a].cost.total_cmp(&runs[b].cost));
    let mut list: Vec<Solution> = Vec::new();
    'runs: for i in order {
        for own in &mut list {
            let best = &runs[own.runs[0]];
            if let Some(off) = problem.difference(&runs[i].values, &best.values, within)? {
                own.runs.push(i);
                own.spread = own.spread.max(off);
                continue 'runs;
            }
        }
        list.push(Solution {
            runs: vec![i],
            cost: runs[i].cost,
            spread: 0.0,
        });
    }
    Ok(list)
}
