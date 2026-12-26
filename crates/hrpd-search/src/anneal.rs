use std::collections::BTreeMap;
use std::panic::{AssertUnwindSafe, catch_unwind, resume_unwind};
use std::sync::Mutex;
use std::sync::atomic::{AtomicUsize, Ordering};

use hrpd_engine::Control;
use serde::{Deserialize, Serialize};

use crate::geometry::Vector;
use crate::held::{Held, HeldSum};
use crate::problem::Problem;
use crate::random::Random;
use crate::{SearchError, Weights, input};

/// Moves tried to find the first temperature.
const TRIALS: usize = 200;
/// Of the moves for the worse at the first temperature.
const FIRST_ACCEPTED: f64 = 0.85;
/// Rounds over all variables between two changes of the step sizes.
const ROUNDS: usize = 20;
const POLISHING: usize = 30;

/// Where the runs begin.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Start {
    /// Each at random within the limits.
    #[default]
    Anywhere,
    /// All at the present values.
    Present,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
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
    /// In units of the cost; with 0 no move for the worse is taken. Left out, it is where 85 % of
    /// the moves for the worse are taken.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub first_temperature: Option<f64>,
    pub start: Start,
    /// Not 0: a run is no annealing but this many points at random, of which the best is refined.
    /// The best of the runs are then the solutions.
    pub trials: usize,
    /// The largest first change of a parameter, in its own unit; of the others it is half the way
    /// between their limits.
    #[serde(skip_serializing_if = "BTreeMap::is_empty")]
    pub steps: BTreeMap<String, f64>,
    /// Held by the runs, each as a contact is by `contact_weight`.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub sums: Vec<HeldSum>,
    /// The steps stay as they are at first. Otherwise they follow the share of the moves taken.
    pub fixed_steps: bool,
    /// Of the way between the limits: a run whose steps have all become this small is over.
    pub last_step: f64,
    /// A run is over at a temperature where no more than this share of the changes of single
    /// parameters is taken. With 0 that is so for `fixed_steps` alone.
    pub least_accepted: f64,
    /// Of the cycles at one temperature, how many first ones do not count in that share.
    pub settling: usize,
    /// Of the mean squared deviation of the contacts, against the misfit of the data.
    pub contact_weight: f64,
    pub weights: Weights,
    /// Two runs with no atom farther apart than this (Å), or no component of a moment (μB), have
    /// found the same structure.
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
            first_temperature: None,
            start: Start::Anywhere,
            trials: 0,
            steps: BTreeMap::new(),
            sums: Vec::new(),
            fixed_steps: false,
            last_step: 1.0e-2,
            least_accepted: 0.0,
            settling: 0,
            contact_weight: 0.05,
            weights: Weights::default(),
            same_within: 0.3,
        }
    }
}

impl Options {
    pub fn check(&self) -> Result<(), SearchError> {
        if self.runs == 0 || self.cycles == 0 || self.temperatures == 0 {
            return Err(input("a search needs runs, cycles and temperatures"));
        }
        if !(self.cooling > 0.0 && self.cooling < 1.0) {
            return Err(input("the cooling has to be between 0 and 1"));
        }
        if (self.first_temperature).is_some_and(|own| !(own >= 0.0 && own.is_finite())) {
            return Err(input("the first temperature cannot be below 0"));
        }
        let steps = self.steps.values();
        if !(steps.chain([&self.last_step])).all(|own| *own > 0.0 && own.is_finite()) {
            return Err(input("the steps have to be above 0"));
        }
        self.sums.iter().try_for_each(HeldSum::check)?;
        if !(0.0..1.0).contains(&self.least_accepted) {
            return Err(input(
                "the least share of accepted moves has to be from 0 to below 1",
            ));
        }
        if self.settling >= self.cycles {
            return Err(input(
                "the cycles that do not count have to be fewer than those at one temperature",
            ));
        }
        if self.trials > 0 && self.start == Start::Present {
            return Err(input("trials at random do not start at the present values"));
        }
        let fits = |v: f64| v.is_finite() && v >= 0.0;
        if !self.weights.all().into_iter().all(fits) {
            return Err(input("the weight of a kind of contact cannot be below 0"));
        }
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
    /// Σw(Iₒ − kI_c)² / ΣwIₒ², w = 1/σ²; of a whole profile the same of its points, without the
    /// background and the other phases.
    pub misfit: f64,
    /// Of each pattern, where there are several: [`Self::misfit`] is their mean by the weights.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub misfits: Vec<f64>,
    /// Mean squared deviation of the contacts, in σ, each with the weight of its kind, and that of
    /// the sums held.
    pub contacts: f64,
    /// What the search makes small: the misfit and the weighted contacts.
    pub cost: f64,
    pub temperatures: usize,
    /// Of the free parameters, as a `Set` of each takes them into a project.
    pub values: BTreeMap<String, f64>,
    /// The shares of domains that the data do not tell where the run ended.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub undetermined: Vec<String>,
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

/// A change of the point of a run.
#[derive(Clone, Copy)]
pub(crate) enum Move {
    Variable(usize),
    Exchange(usize),
}

/// Where a run is, with what it takes to calculate the next move from there.
pub(crate) trait Walk {
    type Point: Clone;

    /// How many variables there are, and how many other moves.
    fn moves(&self) -> [usize; 2];
    /// Of the other moves, in a round over the variables.
    fn exchanges(&self) -> usize;
    fn point(&self) -> &Self::Point;
    fn cost(&self) -> f64;
    /// Of the parameter that [`Searched::place_of`] says.
    fn value(&self, point: &Self::Point, at: usize) -> f64;
    /// A point `by` away from the present one; of a variable at most `step`, a part of its whole
    /// range.
    fn moved(&self, by: Move, step: f64, random: &mut Random) -> Self::Point;
    /// The cost at `point`, which `by` made of the present one.
    fn attempt(&mut self, point: &Self::Point, by: Move) -> Result<f64, SearchError>;
    /// Goes to the point of the last attempt.
    fn accept(&mut self, point: Self::Point);
    /// Calculates everything anew at `point`, so that the errors of the additions do not pile up.
    fn place(&mut self, point: Self::Point) -> Result<(), SearchError>;
    /// Of small steps.
    fn freedom(&self) -> usize;
    fn shifted(&self, point: &Self::Point, by: &[f64]) -> Self::Point;
    /// Their squares add up to the cost.
    fn residuals(&mut self) -> Vec<f64>;
}

/// What runs look for.
pub(crate) trait Searched: Sync {
    type Walk<'a>: Walk
    where
        Self: 'a;

    /// Where the options say.
    fn start<'a>(
        &'a self,
        random: &mut Random,
        options: &Options,
    ) -> Result<Self::Walk<'a>, SearchError>;
    fn anywhere(&self, random: &mut Random) -> <Self::Walk<'_> as Walk>::Point;
    /// Of the atoms at [`Self::anywhere`], where they move.
    fn places_tried(&self, _: &mut Random) -> Result<Vec<Vector>, SearchError> {
        Ok(Vec::new())
    }
    /// Of each variable the names and the ways between the limits, in the order of the moves.
    fn ranges(&self) -> Vec<Vec<(String, f64)>>;
    /// Of a parameter that moves by itself.
    fn place_of(&self, name: &str) -> Option<usize>;
    fn ended<'a>(&'a self, now: &Self::Walk<'a>, number: usize, temperatures: usize) -> Run;
    /// Variables of which it is told whether the data determine them: the place among those of
    /// [`Walk::shifted`], the name and the way between the limits.
    fn watched(&self) -> Vec<(usize, String, f64)> {
        Vec::new()
    }
    /// How far apart two solutions are, if they are the same one.
    fn difference(
        &self,
        a: &BTreeMap<String, f64>,
        b: &BTreeMap<String, f64>,
        within: f64,
    ) -> Result<Option<f64>, SearchError>;
}

struct Best<P> {
    cost: f64,
    point: P,
}

impl<P: Clone> Best<P> {
    fn keep(&mut self, now: &impl Walk<Point = P>) {
        if now.cost() < self.cost {
            self.cost = now.cost();
            self.point.clone_from(now.point());
        }
    }
}

/// Metropolis et al., J. Chem. Phys. 21 (1953) 1087. Whether it was taken.
fn step(
    now: &mut impl Walk,
    by: Move,
    size: f64,
    temperature: f64,
    random: &mut Random,
) -> Result<bool, SearchError> {
    let point = now.moved(by, size, random);
    let worse = now.attempt(&point, by)? - now.cost();
    let taken = worse <= 0.0 || random.unit() < (-worse / temperature).exp();
    if taken {
        now.accept(point);
    }
    Ok(taken)
}

/// The temperature at which that part of the moves for the worse is taken: Johnson, Aragon,
/// McGeoch & Schevon, Oper. Res. 37 (1989) 865.
fn first_temperature(now: &mut impl Walk, random: &mut Random) -> Result<f64, SearchError> {
    let (mut sum, mut count) = (0.0, 0);
    for trial in 0..TRIALS {
        let by = Move::Variable(trial % now.moves()[0]);
        let point = now.moved(by, 1.0, random);
        let before = now.cost();
        let cost = now.attempt(&point, by)?;
        if cost > before {
            sum += cost - before;
            count += 1;
        }
        now.accept(point);
    }
    Ok(sum / f64::from(count.max(1)) / -FIRST_ACCEPTED.ln())
}

/// The first steps, each a part of the way between the limits.
fn first_steps(
    problem: &impl Searched,
    given: &BTreeMap<String, f64>,
) -> Result<Vec<f64>, SearchError> {
    let ranges = problem.ranges();
    let mut names = given.keys();
    if let Some(name) = names.find(|name| !ranges.iter().flatten().any(|(own, _)| own == *name)) {
        return Err(input(format!("{name} has a step, but does not move")));
    }
    let step = |own: &Vec<(String, f64)>| {
        let steps = own
            .iter()
            .filter_map(|(name, range)| Some(2.0 * given.get(name)? / range));
        steps.reduce(f64::max).map_or(1.0, |step| step.min(1.0))
    };
    Ok(ranges.iter().map(step).collect())
}

/// The best of points anywhere.
fn tried(
    problem: &impl Searched,
    options: &Options,
    number: usize,
    control: &Control,
) -> Result<Option<Run>, SearchError> {
    let mut random = Random::new(options.seed, number as u64 + 1);
    let mut now = problem.start(&mut random, options)?;
    let mut best = Best {
        cost: now.cost(),
        point: now.point().clone(),
    };
    for _ in 1..options.trials {
        if control.is_cancelled() {
            return Ok(None);
        }
        now.place(problem.anywhere(&mut random))?;
        best.keep(&now);
    }
    now.place(best.point)?;
    ended(problem, &mut now, number, 0).map(Some)
}

/// Metropolis steps of one variable at a time, their size kept so that about half are taken, and
/// as many exchanges of two places as there are atoms and bodies.
fn anneal(
    problem: &impl Searched,
    options: &Options,
    number: usize,
    control: &Control,
) -> Result<Option<Run>, SearchError> {
    let mut random = Random::new(options.seed, number as u64 + 1);
    let mut now = problem.start(&mut random, options)?;
    let first = now.point().clone();
    let found = first_temperature(&mut now, &mut random)?;
    if options.start == Start::Present {
        now.place(first)?;
    }
    let mut temperature = options.first_temperature.unwrap_or(found);
    let [count, others] = now.moves();
    let mut steps = first_steps(problem, &options.steps)?;
    let mut best = Best {
        cost: now.cost(),
        point: now.point().clone(),
    };
    let mut done = 0;
    while done < options.temperatures
        && (options.fixed_steps || steps.iter().any(|step| *step > options.last_step))
    {
        now.place(now.point().clone())?;
        let mut taken = vec![0_usize; count];
        let (mut tried, mut all) = (0, 0);
        for cycle in 0..options.cycles {
            if control.is_cancelled() {
                return Ok(None);
            }
            for i in 0..count {
                let by = Move::Variable(i);
                if step(&mut now, by, steps[i], temperature, &mut random)? {
                    taken[i] += 1;
                    all += usize::from(cycle >= options.settling);
                    best.keep(&now);
                }
            }
            for _ in 0..now.exchanges() {
                let by = Move::Exchange((random.unit() * others as f64) as usize);
                if step(&mut now, by, 1.0, temperature, &mut random)? {
                    best.keep(&now);
                }
            }
            tried += 1;
            if tried == ROUNDS || cycle + 1 == options.cycles {
                if !options.fixed_steps {
                    for (step, taken) in steps.iter_mut().zip(&taken) {
                        *step = resized(*step, *taken as f64 / tried as f64);
                    }
                }
                taken.fill(0);
                tried = 0;
            }
        }
        temperature *= options.cooling;
        done += 1;
        let share = all as f64 / ((options.cycles - options.settling) * count) as f64;
        let ends = options.fixed_steps || options.least_accepted > 0.0;
        if ends && share <= options.least_accepted {
            break;
        }
    }
    now.place(best.point)?;
    ended(problem, &mut now, number, done).map(Some)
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

fn ended<'a, S: Searched>(
    problem: &'a S,
    now: &mut S::Walk<'a>,
    number: usize,
    temperatures: usize,
) -> Result<Run, SearchError> {
    polish(now)?;
    Ok(Run {
        undetermined: undetermined(now, &problem.watched())?,
        ..problem.ended(now, number, temperatures)
    })
}

/// The derivatives of the residuals by each variable, whose range is 1.
fn slopes(now: &mut impl Walk) -> Result<Vec<Vec<f64>>, SearchError> {
    const STEP: f64 = 1.0e-6;
    let (start, count) = (now.point().clone(), now.freedom());
    let mut slopes = Vec::with_capacity(count);
    for i in 0..count {
        let mut ends = [Vec::new(), Vec::new()];
        for (end, sign) in ends.iter_mut().zip([-1.0, 1.0]) {
            let mut by = vec![0.0; count];
            by[i] = sign * STEP;
            now.place(now.shifted(&start, &by))?;
            *end = now.residuals();
        }
        let [low, high] = &ends;
        let pairs = low.iter().zip(high);
        slopes.push(pairs.map(|(a, b)| (b - a) / (2.0 * STEP)).collect());
    }
    now.place(start)?;
    Ok(slopes)
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(a, b)| a * b).sum()
}

/// Of `watched` those whose standard deviation, all other variables following, is that of a value
/// anywhere between 0 and 1.
fn undetermined(
    now: &mut impl Walk,
    watched: &[(usize, String, f64)],
) -> Result<Vec<String>, SearchError> {
    /// 1 / √12.
    const ANYWHERE: f64 = 0.289;
    /// Below this misfit the rest is rounding.
    const EXACT: f64 = 1.0e-6;
    if watched.is_empty() {
        return Ok(Vec::new());
    }
    let slopes = slopes(now)?;
    let count = now.residuals().len();
    let Some(over) = count.checked_sub(slopes.len()).filter(|over| *over > 0) else {
        return Ok(watched.iter().map(|own| own.1.clone()).collect());
    };
    let variance = now.cost().max(EXACT) / over as f64;
    let is_open = |(at, _, range): &&(usize, String, f64)| {
        let own = &slopes[*at];
        let others: Vec<&Vec<f64>> = (slopes.iter().enumerate())
            .filter_map(|(i, slope)| (i != *at).then_some(slope))
            .collect();
        let normal: Vec<Vec<f64>> = (others.iter())
            .map(|a| others.iter().map(|b| dot(a, b)).collect())
            .collect();
        let right: Vec<f64> = others.iter().map(|a| dot(a, own)).collect();
        let by = solve(&normal, &right, 0.0);
        let mut rest = own.clone();
        for (by, other) in by.iter().zip(&others) {
            rest.iter_mut().zip(*other).for_each(|(v, o)| *v -= by * o);
        }
        let left = dot(&rest, &rest) / range.powi(2);
        variance > ANYWHERE.powi(2) * left
    };
    let open = watched.iter().filter(is_open);
    Ok(open.map(|own| own.1.clone()).collect())
}

/// Least squares from the end of a run: Levenberg–Marquardt with numerical derivatives.
fn polish(now: &mut impl Walk) -> Result<(), SearchError> {
    let mut damping = 1.0e-3;
    for _ in 0..POLISHING {
        let (start, cost) = (now.point().clone(), now.cost());
        let residuals = now.residuals();
        let slopes = slopes(now)?;
        let normal: Vec<Vec<f64>> = (slopes.iter())
            .map(|a| slopes.iter().map(|b| dot(a, b)).collect())
            .collect();
        let right: Vec<f64> = slopes.iter().map(|a| -dot(a, &residuals)).collect();
        let mut better = false;
        while damping < 1.0e6 {
            let by = solve(&normal, &right, damping);
            now.place(now.shifted(&start, &by))?;
            better = now.cost() < cost;
            if better {
                damping = (0.1 * damping).max(1.0e-9);
                break;
            }
            damping *= 10.0;
        }
        if !better {
            return now.place(start);
        }
        if cost - now.cost() < 1.0e-9 * cost {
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

/// Simulated annealing (Kirkpatrick, Gelatt & Vecchi, Science 220 (1983) 671) as often as there
/// are runs, or as many choices of the best of [`Options::trials`]. `finished` is told of each run as it ends, in any order. A panic in
/// a run goes on in the caller, and no further run is started.
pub fn search(
    problem: &Problem,
    options: &Options,
    control: &Control,
    finished: &(dyn Fn(&Run) + Sync),
) -> Result<Report, SearchError> {
    runs(problem, options, control, finished)
}

pub(crate) fn runs(
    problem: &impl Searched,
    options: &Options,
    control: &Control,
    finished: &(dyn Fn(&Run) + Sync),
) -> Result<Report, SearchError> {
    options.check()?;
    match options.sums.is_empty() {
        true => all_runs(problem, options, control, finished),
        false => all_runs(&Held::new(problem, options)?, options, control, finished),
    }
}

fn all_runs(
    problem: &impl Searched,
    options: &Options,
    control: &Control,
    finished: &(dyn Fn(&Run) + Sync),
) -> Result<Report, SearchError> {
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
            let run = match options.trials {
                0 => anneal(problem, options, number, control),
                _ => tried(problem, options, number, control),
            };
            let run = run.transpose();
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
fn solutions(
    problem: &impl Searched,
    runs: &[Run],
    within: f64,
) -> Result<Vec<Solution>, SearchError> {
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
