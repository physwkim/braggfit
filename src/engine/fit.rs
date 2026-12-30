//! Weighted least squares with analytic derivatives and box limits.

mod form;

use std::collections::VecDeque;

use self::form::Form;
use crate::engine::EngineError;
use crate::engine::model::{Control, Step, Watched};
use crate::engine::pattern::Column;

/// Largest distance to the minimum, in standard uncertainties, accepted as converged.
const DISTANCE: f64 = 1.0e-3;
/// The same where no step lowers χ² any more, or the last [`CREEPING`] together by no more than the
/// square of this: an esd is written with two digits, a value to no less than a twentieth of it.
const BLURRED: f64 = 0.05;
/// Pivot of the normalized normal matrix below which a parameter is not determined; the
/// pivot is 1 - R², R being its multiple correlation with the parameters before it.
const PIVOT: f64 = 1.0e-10;
/// Added to the normalized diagonal of degenerate unknowns: an exactly shared contribution
/// is then divided evenly and the others are unaffected.
const RIDGE: f64 = 1.0e-9;
const FIRST_DAMPING: f64 = 1.0e-3;
const LARGEST_DAMPING: f64 = 1.0e12;
/// Share of the predicted decrease of χ² that a step must bring to be taken.
const ACCEPTED: f64 = 1.0e-4;
/// Least damping, and the largest factor by which one step lowers it.
const LEAST_DAMPING: f64 = 1.0e-12;
const EASING: f64 = 10.0;
/// Most of the damping of a fit that the next one starts with.
const CARRIED: f64 = 1.0;
/// Steps whose bend is remembered.
const REMEMBERED: usize = 40;
/// In esd. A longer step that is refused has met a wall and says nothing of the curvature before it.
const NEAR: f64 = 0.1;
/// Share of the curvature along a refused step above which one unknown answers for it.
const ALONE: f64 = 0.5;
/// Least factor by which the curvature of such an unknown is raised.
const STIFFER: f64 = 4.0;
/// Largest factor by which a step taken lowers it where a longer one was refused.
const LOOSENED: f64 = 3.0;
/// Share of the room before a condition that one step may take. On the condition a width is 0, where
/// the slope of χ² tells nothing of what lies beside it.
const APPROACH: f64 = 0.75;
/// In esd. A step may take all of a room no longer than this.
const ARRIVED: f64 = 0.01;
/// Curvature along a step, over that of JᵀJ, beyond which the step is not remembered. It belongs to
/// some of the unknowns that the step moves, and would hide how far the others have to go.
const WALL: f64 = 100.0;
/// Over that of JᵀJ, the least that is believed, since a step is lengthened by its inverse.
const LEAST_CURVATURE: f64 = 0.01;
/// Share of a step's square that must be conjugate to the later ones to measure anything new.
const LEAST_NEW: f64 = 0.01;
/// Relative error of a calculated intensity: a position near 100° is rounded by 10⁻¹⁴°, which is
/// 10⁻¹² of a peak's width. Twice Σ (r/σ)(δy/σ) is then at most twice this times √(χ² Σ (y/σ)²).
const ROUNDING: f64 = 1.0e-12;
/// Slope at a limit, in normalized unknowns, that still counts as none.
const SLACK: f64 = 1.0e-9;
/// Share of χ² below which the decrease that a step promises is slow.
const SLOW: f64 = 0.01;
/// Of an unknown, or of 1 if that is more: how far beside a point without slope the slope is read.
const BESIDE: f64 = 1.0e-4;
/// Iterations in which a fit on its way lowers χ² by more than the square of one uncertainty.
const CREEPING: usize = 15;
/// In uncertainties of the unknown where those iterations began: one that has gone farther for so
/// little is not determined by the data.
const LOST: f64 = 3.0;
/// Esd over the uncertainty of an unknown by itself beyond which the data hardly tell it from
/// others.
const ALL_BUT_ONE: f64 = 1.0e3;
/// Cosine of two columns above which one unknown may move for the sake of the other.
const RELATED: f64 = 0.5;

#[derive(Clone, Copy, Debug)]
pub(crate) struct Unknown {
    pub value: f64,
    pub limits: [f64; 2],
    /// May be inseparable from others without making the fit fail.
    pub degenerate: bool,
}

/// `offset + Σ coefficient × unknown ≥ 0`.
#[derive(Clone, Debug)]
pub(crate) struct Constraint {
    pub offset: f64,
    pub terms: Vec<(usize, f64)>,
    /// Those it holds when a fit ends here; the others only move it.
    pub held: Vec<usize>,
    /// What is wrong below 0.
    pub broken: String,
}

impl Constraint {
    fn slack(&self, values: &[f64]) -> f64 {
        self.offset + self.terms.iter().map(|&(i, c)| c * values[i]).sum::<f64>()
    }
}

pub(crate) struct Point<T> {
    pub y: Vec<f64>,
    pub columns: Vec<Column>,
    /// Linearized at this point, where they must hold.
    pub constraints: Vec<Constraint>,
    /// Unknowns that mean nothing here. Without a slope they stay where they are, and the fit does
    /// not count as undetermined for it.
    pub idle: Vec<usize>,
    pub detail: T,
}

/// What is fitted.
pub(crate) trait Calculated<T> {
    fn point(&mut self, values: &[f64]) -> Result<Point<T>, EngineError>;

    /// [`Point::y`] alone.
    fn y(&mut self, values: &[f64]) -> Result<Vec<f64>, EngineError> {
        Ok(self.point(values)?.y)
    }
}

impl<T, F: FnMut(&[f64]) -> Result<Point<T>, EngineError>> Calculated<T> for F {
    fn point(&mut self, values: &[f64]) -> Result<Point<T>, EngineError> {
        self(values)
    }
}

#[derive(Clone, Debug, PartialEq)]
pub(crate) enum End {
    Converged,
    Iterations,
    /// No step lowers χ² although the predicted minimum is this many uncertainties away: the next
    /// one would be too short to tell.
    Stalled(f64),
    /// They can move together without a change of what is calculated, and no iteration was left to
    /// go on with one of them held; or nothing else is refined.
    Undetermined(Vec<usize>),
    Cancelled,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) enum Hold {
    Low,
    High,
    /// Of [`Point::constraints`].
    Constraint(usize),
}

pub(crate) struct Fit<T> {
    pub values: Vec<f64>,
    pub point: Point<T>,
    pub iterations: usize,
    pub end: End,
    /// Inverse normal matrix over `active`, not scaled by χ²; empty when singular.
    pub covariance: Vec<f64>,
    /// Unknowns not held at a limit.
    pub active: Vec<usize>,
    /// Unknowns that a limit or a constraint holds where they are.
    pub held: Vec<(usize, Hold)>,
    /// Unknowns left where nothing calculated has a slope in them, though it has one beside.
    pub still: Vec<usize>,
    /// Unknowns held where the data last had a say in them.
    pub loose: Vec<Loose>,
    pub curvature: Curvature,
    /// One of `still` and a value that fits better, where no iteration was left to go on from it.
    pub better: Option<(usize, f64)>,
}

#[derive(Clone, Debug, PartialEq)]
pub(crate) struct Loose {
    pub unknown: usize,
    /// Those that can make up for it.
    pub apart_from: Vec<usize>,
}

/// A point that the fit has passed.
#[derive(Clone)]
struct Passed {
    iteration: usize,
    chi2: f64,
    values: Vec<f64>,
    /// Diagonal of JᵀJ.
    curvature: Vec<f64>,
}

/// What lies beside a point where unknowns have no slope.
struct Beside<T> {
    lower: Option<Lower<T>>,
    /// Unknowns with a slope there, as where a symmetry of the model takes it away at the point.
    sloped: Vec<usize>,
}

/// The lowest point found with another value of one unknown.
struct Lower<T> {
    unknown: usize,
    value: f64,
    point: Point<T>,
}

impl<T> Default for Beside<T> {
    fn default() -> Self {
        Self {
            lower: None,
            sloped: Vec::new(),
        }
    }
}

/// ½ sᵀAs - gᵀs over normalized unknowns: A has a unit diagonal, before `ridge`.
#[derive(Clone)]
struct Quadratic {
    matrix: Form,
    gradient: Vec<f64>,
    ridge: Vec<f64>,
    /// Lowest and highest step the limits leave.
    room: Vec<[f64; 2]>,
    rows: Vec<Row>,
}

/// A row of a matrix that is mostly 0, by column.
type Sparse = Vec<(usize, f64)>;

/// `Σ coefficient × s + slack ≥ 0`. The limits of an unknown that takes part in a constraint are
/// rows as well, so that no unknown is subject to both `room` and a row.
#[derive(Clone)]
struct Row {
    /// None of them 0, and each unknown once.
    coefficients: Sparse,
    slack: f64,
    source: Source,
}

impl Row {
    fn has(&self, unknown: usize) -> bool {
        self.coefficients.iter().any(|(i, _)| *i == unknown)
    }

    /// Over the unknowns that `places` gives a new number.
    fn among(&self, places: &[Option<usize>]) -> Sparse {
        let own = self.coefficients.iter();
        own.filter_map(|&(i, c)| Some((places[i]?, c))).collect()
    }
}

/// Where each of `n` is in `chosen`.
fn numbered(chosen: &[usize], n: usize) -> Vec<Option<usize>> {
    let mut places = vec![None; n];
    for (a, &i) in chosen.iter().enumerate() {
        places[i] = Some(a);
    }
    places
}

fn along(row: &[(usize, f64)], step: &[f64]) -> f64 {
    row.iter().map(|&(i, c)| c * step[i]).sum()
}

fn whole(row: &[(usize, f64)], n: usize) -> Vec<f64> {
    let mut all = vec![0.0; n];
    for &(i, c) in row {
        all[i] = c;
    }
    all
}

#[derive(Clone, Copy)]
enum Source {
    Constraint(usize),
    Low(usize),
    High(usize),
}

#[derive(Clone, Copy, PartialEq)]
enum Place {
    Free,
    Low,
    High,
}

/// Minimum of a `Quadratic` within its limits and constraints.
struct Minimum {
    step: Vec<f64>,
    places: Vec<Place>,
    free: Vec<usize>,
    /// Factor of A over `free`.
    factor: Vec<f64>,
    /// Rows with a positive multiplier.
    binding: Vec<usize>,
    /// No unknown is left on the wrong side of a limit.
    settled: bool,
}

pub(crate) struct Problem<'a> {
    pub observed: &'a [f64],
    pub sigma: &'a [f64],
    /// The σ are relative: uncertainties scale with the reduced χ².
    pub relative: bool,
    pub max_iterations: usize,
    pub control: &'a Control,
    /// What the unknowns stand for, for who watches.
    pub model: &'a dyn Fn(&[f64]) -> Option<Watched>,
}

/// What a fit has measured of the second derivative of χ², for the next one with the same unknowns
/// too.
#[derive(Clone, Debug, Default)]
pub(crate) struct Curvature {
    /// Along the steps taken, latest first, each with the χ² where it was measured.
    bends: VecDeque<(f64, Bend)>,
    /// Along short steps from the present point.
    refused: VecDeque<(f64, Bend)>,
    /// How many of `bends` are of a fit before this one, whose χ² was another.
    earlier: usize,
    damping: Damping,
}

impl Curvature {
    /// For a fit that starts where this one ended.
    fn following(&self) -> Self {
        Self {
            bends: self.bends.clone(),
            refused: VecDeque::new(),
            earlier: self.bends.len(),
            damping: Damping {
                value: self.damping.value.min(CARRIED),
                ..Damping::default()
            },
        }
    }

    /// Whether this fit has measured anything.
    fn is_own(&self) -> bool {
        !self.refused.is_empty() || self.bends.len() > self.earlier
    }

    fn took(&mut self, bend: (f64, Bend)) {
        self.bends.push_front(bend);
        self.earlier = self.earlier.min(REMEMBERED - 1);
        self.bends.truncate(REMEMBERED);
    }

    fn refuse(&mut self, bend: (f64, Bend)) {
        self.refused.push_front(bend);
        self.refused.truncate(REMEMBERED);
    }
}

/// A step taken and how much more the slope of ½χ² changed along it than JᵀJ says:
/// Σ (y - observed) ∇²y / σ² times `step`.
#[derive(Clone, Debug)]
struct Bend {
    step: Vec<f64>,
    change: Vec<f64>,
}

impl Bend {
    fn add(&mut self, factor: f64, other: &Self) {
        for (to, from) in [
            (&mut self.step, &other.step),
            (&mut self.change, &other.change),
        ] {
            to.iter_mut()
                .zip(from)
                .for_each(|(to, from)| *to += factor * from);
        }
    }
}

struct Normal {
    chi2: f64,
    matrix: Vec<f64>,
    gradient: Vec<f64>,
}

impl Problem<'_> {
    /// Covariance C B C of a fit whose weights are not 1/σ²: B is the normal matrix with the
    /// squares of the weights times σ², which `scale`, σ over the factor on 1/σ², stands for.
    /// The ridge is in B as it is in C⁻¹: along what the data do not say there is nothing else, and
    /// C² would multiply the rounding of B.
    pub fn sandwich<T: Sync>(&self, fit: &Fit<T>, unknowns: &[Unknown], scale: &[f64]) -> Vec<f64> {
        let mut normal = Problem {
            sigma: scale,
            ..*self
        }
        .normal(&fit.point);
        let (n, m) = (fit.point.columns.len(), fit.active.len());
        for (i, _) in unknowns.iter().enumerate().filter(|(_, u)| u.degenerate) {
            normal.matrix[i * n + i] *= 1.0 + RIDGE;
        }
        let c = &fit.covariance;
        let mut left = vec![0.0; m * m];
        for (i, row) in left.chunks_mut(m).enumerate() {
            for (k, &a) in fit.active.iter().enumerate() {
                for (value, &b) in row.iter_mut().zip(&fit.active) {
                    *value += c[i * m + k] * normal.matrix[a * n + b];
                }
            }
        }
        let rows = left.chunks(m);
        rows.flat_map(|row| c.chunks(m).map(move |column| dot(row, column)))
            .collect()
    }

    fn chi2(&self, y: &[f64]) -> f64 {
        self.observed
            .iter()
            .zip(y)
            .zip(self.sigma)
            .map(|((o, c), s)| ((o - c) / s).powi(2))
            .sum()
    }

    fn bend<T>(&self, from: &Point<T>, to: &Point<T>, step: Vec<f64>) -> Bend {
        let weighted: Vec<f64> = (to.y.iter().zip(self.observed).zip(self.sigma))
            .map(|((y, o), s)| (y - o) / (s * s))
            .collect();
        let slope = |c: &Column| dot(&c.values, &weighted[c.start..][..c.values.len()]);
        let change = (from.columns.iter().zip(&to.columns))
            .map(|(from, to)| slope(to) - slope(from))
            .collect();
        Bend { step, change }
    }

    fn normal<T: Sync>(&self, point: &Point<T>) -> Normal {
        let weighted: Vec<Column> = point
            .columns
            .iter()
            .map(|column| Column {
                start: column.start,
                values: column
                    .values
                    .iter()
                    .zip(&self.sigma[column.start..])
                    .map(|(v, s)| v / s)
                    .collect(),
            })
            .collect();
        let residual: Vec<f64> = self
            .observed
            .iter()
            .zip(&point.y)
            .zip(self.sigma)
            .map(|((o, c), s)| (o - c) / s)
            .collect();
        let n = weighted.len();
        let blocks =
            crate::engine::pattern::execution().map_ordered(n.div_ceil(BLOCK), 1, |block| {
                let own = block * BLOCK..((block + 1) * BLOCK).min(n);
                let mut rows: Vec<Vec<f64>> =
                    own.clone().map(|i| Vec::with_capacity(i + 1)).collect();
                for others in (0..own.end).step_by(BLOCK) {
                    for (i, row) in own.clone().zip(&mut rows) {
                        let others = others..(others + BLOCK).min(i + 1);
                        row.extend(others.map(|j| overlap(&weighted[i], &weighted[j])));
                    }
                }
                rows
            });
        let mut matrix = vec![0.0; n * n];
        for (i, row) in blocks.into_iter().flatten().enumerate() {
            for (j, value) in row.into_iter().enumerate() {
                matrix[i * n + j] = value;
                matrix[j * n + i] = value;
            }
        }
        Normal {
            chi2: residual.iter().map(|r| r * r).sum(),
            gradient: weighted
                .iter()
                .map(|c| dot(&c.values, &residual[c.start..c.start + c.values.len()]))
                .collect(),
            matrix,
        }
    }

    /// Whether a change of the unknown by its own size, or by 1, moves what is calculated by no
    /// more than rounding. A slope that symmetry cancels is a sum of rounding errors, not 0.
    fn is_flat(&self, curvature: f64, value: f64, total: f64) -> bool {
        curvature.sqrt() * value.abs().max(1.0) <= ROUNDING * total.sqrt()
    }

    /// Next to a stationary value v of one unknown y(v + s) = y(v) + s² a, and a = y'(v + h) / 2h.
    /// The least squares solution for s² shows where to go; without a positive one v is the best.
    fn beside<T>(
        &self,
        flat: &[usize],
        unknowns: &[Unknown],
        values: &[f64],
        from: &Point<T>,
        [chi2, total, least]: [f64; 3],
        model: &mut impl Calculated<T>,
    ) -> Beside<T> {
        const SHORTER: i32 = 30;
        let mut lowest = chi2;
        let mut found = Beside::default();
        for &i in flat {
            let [low, high] = unknowns[i].limits;
            let moved = |value: f64| {
                let mut trial = values.to_vec();
                trial[i] = value;
                let within = low <= value && value <= high && value != values[i];
                within.then_some(trial)
            };
            for sign in [1.0, -1.0] {
                let near = sign * BESIDE * values[i].abs().max(1.0);
                let mut nearer = (0..3).map(|k| near * 0.1f64.powi(k));
                let Some((h, near)) =
                    nearer.find_map(|h| Some((h, model.point(&moved(values[i] + h)?).ok()?)))
                else {
                    continue;
                };
                let column = &near.columns[i];
                let (mut along, mut curvature) = (0.0, 0.0);
                for (k, slope) in (column.start..).zip(&column.values) {
                    let slope = slope / self.sigma[k];
                    along += slope * (self.observed[k] - from.y[k]) / self.sigma[k];
                    curvature += slope * slope;
                }
                if self.is_flat(curvature, values[i], total) {
                    continue;
                }
                if !found.sloped.contains(&i) {
                    found.sloped.push(i);
                }
                let gain = along * along / curvature;
                if along / h <= 0.0 || gain <= least {
                    continue;
                }
                let step = sign * (2.0 * h * along / curvature).sqrt();
                let mut steps = (0..SHORTER).map(|k| step * 0.5f64.powi(k));
                let lower = steps.find_map(|step| {
                    let trial = moved(values[i] + step)?;
                    let there = self.chi2(&model.y(&trial).ok()?);
                    (there < chi2 - least).then_some((there, trial))
                });
                if let Some((there, trial)) = lower
                    && there < lowest
                    && let Ok(point) = model.point(&trial)
                {
                    lowest = there;
                    found.lower = Some(Lower {
                        unknown: i,
                        value: trial[i],
                        point,
                    });
                }
            }
        }
        found
    }

    /// The first of `unknowns` that the fit cannot tell from a stationary value v next to it, put
    /// there. The slope 2a(x - v) of y promises a step of about 1/(x - v) and none lowers χ².
    fn onto<T>(
        &self,
        near: &[usize],
        unknowns: &[Unknown],
        values: &[f64],
        from: &Point<T>,
        [chi2, total, least]: [f64; 3],
        model: &mut impl Calculated<T>,
    ) -> Option<Lower<T>> {
        const ROUNDS: usize = 6;
        let slope = |point: &Point<T>, i: usize| -> Vec<f64> {
            let mut whole = vec![0.0; self.sigma.len()];
            let column = &point.columns[i];
            for (k, value) in (column.start..).zip(&column.values) {
                whole[k] = value / self.sigma[k];
            }
            whole
        };
        near.iter().find_map(|&i| {
            let mut at = |value: f64| {
                let mut trial = values.to_vec();
                trial[i] = value;
                let [low, high] = unknowns[i].limits;
                let within = low <= value && value <= high;
                within.then(|| model.point(&trial).ok()).flatten()
            };
            let here = slope(from, i);
            let h = BESIDE * values[i].abs().max(1.0);
            let far = [h, -h]
                .into_iter()
                .find_map(|h| Some((h, at(values[i] + h)?)));
            let (h, far) = far?;
            let by: Vec<f64> = (slope(&far, i).iter().zip(&here))
                .map(|(far, here)| (far - here) / h)
                .collect();
            let curvature = dot(&by, &by);
            if curvature <= 0.0 {
                return None;
            }
            let (mut value, mut along) = (values[i], here);
            for _ in 0..ROUNDS {
                value -= dot(&along, &by) / curvature;
                value = (value / ROUNDING).round() * ROUNDING;
                let point = at(value)?;
                if self.chi2(&point.y) > chi2 + least {
                    return None;
                }
                along = slope(&point, i);
                if self.is_flat(dot(&along, &along), value, total) {
                    let unknown = i;
                    return Some(Lower {
                        unknown,
                        value,
                        point,
                    });
                }
            }
            None
        })
    }

    fn quadratic(
        &self,
        normal: &Normal,
        unknowns: &[Unknown],
        constraints: &[Constraint],
        values: &[f64],
        order: &[usize],
        scale: &[f64],
    ) -> Quadratic {
        let (n, m) = (unknowns.len(), order.len());
        let mut matrix = vec![0.0; m * m];
        for (a, &i) in order.iter().enumerate() {
            for (b, &j) in order.iter().enumerate() {
                matrix[a * m + b] = normal.matrix[i * n + j] / (scale[a] * scale[b]);
            }
            matrix[a * m + a] = 1.0;
        }
        let each = |f: &dyn Fn(usize, f64) -> f64| -> Vec<f64> {
            order.iter().zip(scale).map(|(&i, &s)| f(i, s)).collect()
        };
        let places = numbered(order, n);
        let mut shared = vec![false; m];
        for &(i, c) in constraints.iter().flat_map(|k| &k.terms) {
            if let Some(a) = places[i].filter(|_| c != 0.0) {
                shared[a] = true;
            }
        }
        let mut rows: Vec<Row> = constraints
            .iter()
            .enumerate()
            .map(|(k, constraint)| {
                let terms = constraint.terms.iter().filter(|(_, c)| *c != 0.0);
                let own = terms.filter_map(|&(i, c)| places[i].map(|a| (a, c / scale[a])));
                Row {
                    coefficients: own.collect(),
                    slack: constraint.slack(values),
                    source: Source::Constraint(k),
                }
            })
            .collect();
        for a in (0..m).filter(|&a| shared[a]) {
            let ([low, high], value) = (unknowns[order[a]].limits, values[order[a]]);
            for (slack, sign, source) in [
                (value - low, 1.0, Source::Low(a)),
                (high - value, -1.0, Source::High(a)),
            ] {
                if slack.is_finite() {
                    rows.push(Row {
                        coefficients: vec![(a, sign / scale[a])],
                        slack,
                        source,
                    });
                }
            }
        }
        Quadratic {
            matrix: matrix.into(),
            gradient: each(&|i, s| normal.gradient[i] / s),
            ridge: each(&|i, _| if unknowns[i].degenerate { RIDGE } else { 0.0 }),
            room: (0..m)
                .map(|a| match shared[a] {
                    true => [f64::NEG_INFINITY, f64::INFINITY],
                    false => unknowns[order[a]]
                        .limits
                        .map(|limit| (limit - values[order[a]]) * scale[a]),
                })
                .collect(),
            rows,
        }
    }

    /// A point where χ² is lower by more than `worth`, one step away with the held unknowns free
    /// again, if there is one.
    fn with_held<T: Sync>(
        &self,
        (loose, order): (&[Loose], &[usize]),
        (unknowns, constraints): (&[Unknown], &[Constraint]),
        (values, normal): (&[f64], &Normal),
        (total, worth): (f64, f64),
        model: &mut impl Calculated<T>,
    ) -> Option<(Vec<f64>, Point<T>)> {
        let curvature = |i: usize| normal.matrix[i * unknowns.len() + i];
        let held = loose.iter().map(|own| own.unknown);
        let held = held.filter(|&i| !self.is_flat(curvature(i), values[i], total));
        let mut every: Vec<usize> = order.iter().copied().chain(held).collect();
        if every.len() == order.len() {
            return None;
        }
        every.sort_by_key(|&i| (!unknowns[i].degenerate, i));
        let scale: Vec<f64> = every.iter().map(|&i| curvature(i).sqrt()).collect();
        let whole = self.quadratic(normal, unknowns, constraints, values, &every, &scale);
        let mut damping = 0.0;
        while damping <= LARGEST_DAMPING {
            if let Ok(minimum) = whole.minimum(damping, whole.start()) {
                let step = whole.inside(&minimum.step);
                if whole.gain(&step) <= worth {
                    return None;
                }
                let there = whole.after(&minimum, &step, (values, unknowns), (&every, &scale));
                if let Ok(y) = model.y(&there)
                    && normal.chi2 - self.chi2(&y) > worth
                    && let Ok(at) = model.point(&there)
                {
                    return Some((there, at));
                }
            }
            damping = (EASING * damping).max(FIRST_DAMPING);
        }
        None
    }

    /// Levenberg-Marquardt with the damping controlled by the ratio of the actual to the predicted
    /// decrease of χ²: Nielsen, report IMM-REP-1999-05, Technical University of Denmark (1999).
    /// Every step is the minimum of the damped quadratic form within the limits and constraints.
    /// The start must be within the limits. `loose` are those that a fit before this one held, and
    /// `known` is what it measured of the same unknowns.
    pub fn minimize<T: Sync>(
        &self,
        unknowns: &[Unknown],
        mut loose: Vec<Loose>,
        known: Option<&Curvature>,
        mut model: impl Calculated<T>,
    ) -> Result<Fit<T>, EngineError> {
        let mut values: Vec<f64> = unknowns.iter().map(|u| u.value).collect();
        let mut point = model.point(&values)?;
        let mut curvature = known.map(Curvature::following).unwrap_or_default();
        let freedom = self.observed.len().saturating_sub(unknowns.len()).max(1) as f64;
        let total = self.chi2(&vec![0.0; self.observed.len()]);
        let mut iterations = 0;
        let mut stiff = Stiff::none(unknowns.len());
        let mut shorter = false;
        // What the earlier steps measured told less of the last one than JᵀJ.
        let mut outdated = false;
        let mut passed: VecDeque<Passed> = VecDeque::new();
        let mut began: Option<Passed> = None;
        // χ² where the stationary unknowns were last tried beside their values.
        let mut tried = f64::INFINITY;
        let mut normal = self.normal(&point);
        let slope = |i: usize| normal.matrix[i * unknowns.len() + i];
        loose.retain(|own| !self.is_flat(slope(own.unknown), values[own.unknown], total));
        let report = |iterations, chi2: f64, values: &[f64]| {
            let step = Step {
                iteration: self.control.total(iterations),
                chi2: chi2 / freedom,
            };
            self.control.report(step, || (self.model)(values));
        };
        report(iterations, normal.chi2, &values);
        loop {
            let constraints = point.constraints.clone();
            let n = unknowns.len();
            let diagonal = |i: usize| normal.matrix[i * n + i];
            if passed
                .back()
                .is_none_or(|last| last.iteration != iterations)
            {
                let here = Passed {
                    iteration: iterations,
                    chi2: normal.chi2,
                    values: values.clone(),
                    curvature: (0..n).map(diagonal).collect(),
                };
                began.get_or_insert_with(|| here.clone());
                passed.push_back(here);
                if passed.len() > CREEPING + 1 {
                    passed.pop_front();
                }
            }
            let (mut order, flat): (Vec<usize>, Vec<usize>) = (0..n)
                .filter(|&i| loose.iter().all(|own| own.unknown != i))
                .partition(|&i| {
                    diagonal(i) > 0.0
                        && (unknowns[i].degenerate || !self.is_flat(diagonal(i), values[i], total))
                });
            // Degenerate unknowns first, so that the pivots of the others are what the data
            // say about them once every intensity is free.
            order.sort_by_key(|&i| (!unknowns[i].degenerate, i));
            let scale: Vec<f64> = order.iter().map(|&i| diagonal(i).sqrt()).collect();
            let quadratic =
                self.quadratic(&normal, unknowns, &constraints, &values, &order, &scale);
            let unit = if self.relative {
                normal.chi2 / freedom
            } else {
                1.0
            };
            let finish = |end: End,
                          newton: Option<&Minimum>,
                          covariance,
                          values,
                          point,
                          beside: Beside<T>,
                          loose: Vec<Loose>,
                          curvature: &Curvature| {
                // A fit that stops on the way has not come to all that holds at its minimum.
                let there = |far: f64| end == End::Converged || far.abs() <= BLURRED * unit.sqrt();
                let mut held: Vec<(usize, Hold)> = Vec::new();
                if let Some(minimum) = newton {
                    for row in minimum.binding.iter().map(|&k| &quadratic.rows[k]) {
                        let squares = row.coefficients.iter().map(|(_, c)| c * c);
                        let length = squares.sum::<f64>().sqrt();
                        if !there(row.slack / length) {
                            continue;
                        }
                        match row.source {
                            Source::Constraint(k) => {
                                let own = constraints[k].held.iter();
                                held.extend(own.map(|&i| (i, Hold::Constraint(k))));
                            }
                            Source::Low(a) => held.push((order[a], Hold::Low)),
                            Source::High(a) => held.push((order[a], Hold::High)),
                        }
                    }
                    for (a, place) in minimum.places.iter().enumerate() {
                        let ([low, high], unknown) = (quadratic.room[a], order[a]);
                        match place {
                            Place::Low if there(low) => held.push((unknown, Hold::Low)),
                            Place::High if there(high) => held.push((unknown, Hold::High)),
                            _ => {}
                        }
                    }
                }
                held.sort_by_key(|(unknown, _)| *unknown);
                Fit {
                    values,
                    point,
                    iterations,
                    end,
                    covariance,
                    active: newton.map_or_else(
                        || order.clone(),
                        |m| {
                            quadratic
                                .active(m)
                                .iter()
                                .map(|&a| order[m.free[a]])
                                .collect()
                        },
                    ),
                    held,
                    still: beside.sloped,
                    loose,
                    curvature: curvature.clone(),
                    better: beside.lower.map(|lower| (lower.unknown, lower.value)),
                }
            };
            let flat: Vec<usize> = (flat.into_iter())
                .filter(|i| !unknowns[*i].degenerate && !point.idle.contains(i))
                .collect();
            let mut together: Option<Vec<usize>> = None;
            let start = quadratic.start();
            let newton = match quadratic.minimum(0.0, start.clone()) {
                Ok(newton) => newton.settled.then_some(newton),
                Err(rows) => {
                    together = Some(rows.into_iter().map(|row| order[row]).collect());
                    None
                }
            };
            let newton = newton.as_ref();
            let distance = newton.map_or(f64::INFINITY, |m| quadratic.gain(&m.step).max(0.0));
            // What a step measured is linear in the residuals. Those that JᵀJ expects at the minimum
            // count: without misfit there are none, and JᵀJ alone gets there faster.
            let expected = (normal.chi2 - newton.map_or(0.0, |_| distance)).max(0.0);
            let measured: Vec<Bend> = (curvature.refused.iter().chain(&curvature.bends))
                .map(|(chi2, bend)| {
                    let left = (expected / chi2.max(f64::MIN_POSITIVE)).sqrt();
                    let scaled = order.iter().zip(&scale);
                    Bend {
                        step: scaled.clone().map(|(&i, s)| bend.step[i] * s).collect(),
                        change: scaled.map(|(&i, s)| left * bend.change[i] / s).collect(),
                    }
                })
                .collect();
            let whole = quadratic.bent(&measured);
            // Steps taken came from elsewhere: they may put the minimum farther away, not closer.
            let here = quadratic.bent(&measured[..curvature.refused.len()]);
            let distance = [&here, &whole]
                .map(|model| {
                    let minimum = newton.and_then(|m| model.minimum(0.0, m.places.clone()).ok());
                    minimum.map_or(f64::INFINITY, |m| dot(&m.step, &quadratic.times(&m.step)))
                })
                .into_iter()
                .fold(0.0, f64::max);
            // The model that foretold the last step better makes the next: Dennis, Gay & Welsch, ACM
            // Trans. Math. Softw. 7 (1981) 348, section 5.
            let mut bent = if outdated { &here } else { &whole }.clone();
            bent.stay_before_conditions(ARRIVED * unit.sqrt());
            let held = order.iter().enumerate();
            for (a, &i) in held.filter(|(_, i)| stiff.beyond[**i] > 0.0) {
                // The steps remembered may tell of the same curvature.
                let missing = quadratic.matrix.left(a) + stiff.beyond[i] - bent.matrix.left(a);
                if missing > 0.0 {
                    bent.matrix[a * order.len() + a] += missing;
                }
            }
            let rounding = ROUNDING * (normal.chi2 * total).sqrt();
            let next = 'next: {
                // Twice the decrease of the quadratic form to its minimum is, without limits,
                // gᵀA⁻¹g: the squared distance to the minimum in units of σ, a bound on the shift/σ
                // of every single unknown. The second term is the rounding error of χ² itself.
                if newton.is_some()
                    && (distance <= 1.0e-14 * total
                        || distance <= DISTANCE * DISTANCE * unit && curvature.is_own())
                {
                    break 'next Err(End::Converged);
                }
                if self.control.is_cancelled() {
                    return Ok(finish(
                        End::Cancelled,
                        newton,
                        Vec::new(),
                        values,
                        point,
                        Beside::default(),
                        loose,
                        &curvature,
                    ));
                }
                if iterations == self.max_iterations {
                    break 'next Err(End::Iterations);
                }
                let places = newton.map_or_else(|| start.clone(), |m| m.places.clone());
                while curvature.damping.value <= LARGEST_DAMPING {
                    if let Ok(minimum) = bent.minimum(curvature.damping.value, places.clone()) {
                        let step = bent.inside(&minimum.step);
                        let predicted = bent.gain(&step);
                        // Those that go together have no distance to a minimum by which to end.
                        let least = match together {
                            Some(_) => rounding.max(DISTANCE * DISTANCE * unit),
                            None => rounding,
                        };
                        if (shorter || together.is_some()) && predicted <= least {
                            break;
                        }
                        break 'next Ok((minimum, step, predicted));
                    }
                    curvature.damping.raise();
                }
                Err(End::Stalled((distance / unit).sqrt()))
            };
            let first = passed.front().filter(|_| passed.len() > CREEPING);
            let worth = match self.relative {
                true => unit,
                false => (normal.chi2 / freedom).max(1.0),
            };
            if next.is_ok()
                && let Some(first) = first.filter(|first| first.chi2 - normal.chi2 < worth)
            {
                let mut lost: Vec<(f64, usize)> = (order.iter().enumerate())
                    .filter(|(_, i)| !unknowns[**i].degenerate)
                    .map(|(a, &i)| {
                        let moved = (values[i] - first.values[i]).abs();
                        (moved * (first.curvature[i] / worth).sqrt(), a)
                    })
                    .filter(|(moved, _)| *moved > LOST)
                    .collect();
                // One that slides along a valley with others stays within its esd, however small
                // its uncertainty by itself is.
                lost.retain(|&(moved, a)| {
                    let spread = 1.0 / quadratic.matrix.left(a).sqrt();
                    spread > ALL_BUT_ONE || moved > LOST * spread
                });
                lost.sort_by(|a, b| b.0.total_cmp(&a.0));
                let mut alone: Vec<(usize, Loose)> = Vec::new();
                for (_, a) in lost {
                    let row = &quadratic.matrix[a * order.len()..][..order.len()];
                    let mut held = alone.iter_mut();
                    match held.find(|(b, _)| row[*b].abs() > RELATED) {
                        Some((_, own)) => own.apart_from.push(order[a]),
                        None => {
                            let (unknown, apart_from) = (order[a], Vec::new());
                            let own = Loose {
                                unknown,
                                apart_from,
                            };
                            alone.push((a, own));
                        }
                    }
                }
                if !alone.is_empty() {
                    values.clone_from(&first.values);
                    point = model.point(&values)?;
                    loose.extend(alone.into_iter().map(|(_, own)| own));
                    curvature = Curvature::default();
                    shorter = false;
                    passed.clear();
                    iterations += 1;
                    normal = self.normal(&point);
                    report(iterations, normal.chi2, &values);
                    continue;
                }
            }
            let first = passed.front().filter(|_| passed.len() > CREEPING);
            let least = BLURRED * BLURRED * worth;
            let next = match next {
                Ok(_)
                    if distance <= least
                        && first.is_some_and(|first| first.chi2 - normal.chi2 <= least) =>
                {
                    Err(End::Converged)
                }
                next => next,
            };
            let settled = match &next {
                Err(End::Converged) => true,
                Err(End::Stalled(far)) => *far <= BLURRED,
                _ => false,
            };
            if settled
                && iterations < self.max_iterations
                && let Some(began) = &began
            {
                // Held by a limit or a condition, whatever the slope there.
                let rests = |i: usize| {
                    let (Some(a), Some(minimum)) = (order.iter().position(|&k| k == i), newton)
                    else {
                        return false;
                    };
                    let mut rows = minimum.binding.iter().map(|&k| &quadratic.rows[k]);
                    minimum.places[a] != Place::Free || rows.any(|row| row.has(a))
                };
                let far = |i: usize| {
                    let moved = (values[i] - began.values[i]).abs();
                    let esds = |curvature: f64| moved * (curvature / worth).sqrt();
                    // Only where χ² is flat by now is a calculation needed to know what it cost.
                    esds(began.curvature[i]) > LOST && esds(diagonal(i)) <= LOST
                };
                let mut costs_nothing = |unknown: usize, value: f64| {
                    let [low, high] = unknowns[unknown].limits;
                    let mut trial = values.clone();
                    trial[unknown] = value;
                    let allowed = (low..=high).contains(&value)
                        && constraints.iter().all(|k| k.slack(&trial) >= 0.0);
                    let there = allowed.then(|| model.y(&trial).ok()).flatten()?;
                    (self.chi2(&there) - normal.chi2 < worth).then_some(trial)
                };
                let mut undetermined = None;
                for unknown in order.iter().copied().filter(|&i| !unknowns[i].degenerate) {
                    let (here, before) = (values[unknown], began.values[unknown]);
                    let (rests, far) = (rests(unknown), far(unknown));
                    // Where a minimum, or a limit short of one, would cost LOST² or more.
                    let curvature = diagonal(unknown).min(began.curvature[unknown]);
                    let away = LOST * (worth / curvature).sqrt();
                    let ways = match (rests, far) {
                        (true, _) => &[-away, away][..],
                        (false, true) => &[away.copysign(here - before)],
                        (false, false) => continue,
                    };
                    let back = (far || here != before)
                        .then(|| costs_nothing(unknown, before))
                        .flatten();
                    let flat = |by: &f64| costs_nothing(unknown, here + by).is_some();
                    if far && back.is_some() || ways.iter().any(flat) {
                        undetermined = Some((unknown, back));
                        break;
                    }
                }
                if let Some((unknown, start)) = undetermined {
                    loose.push(Loose {
                        unknown,
                        apart_from: Vec::new(),
                    });
                    let Some(start) = start else {
                        continue;
                    };
                    point = model.point(&start)?;
                    values = start;
                    curvature = Curvature::default();
                    shorter = false;
                    passed.clear();
                    iterations += 1;
                    normal = self.normal(&point);
                    report(iterations, normal.chi2, &values);
                    continue;
                }
            }
            // The others have moved since an unknown was held: together with them it may have come
            // to lower χ² by what counts.
            if settled
                && iterations < self.max_iterations
                && let Some((there, at)) = self.with_held(
                    (&loose, &order),
                    (unknowns, &constraints),
                    (&values, &normal),
                    (total, worth),
                    &mut model,
                )
            {
                (values, point) = (there, at);
                loose.clear();
                curvature = Curvature::default();
                shorter = false;
                passed.clear();
                iterations += 1;
                normal = self.normal(&point);
                report(iterations, normal.chi2, &values);
                continue;
            }
            // The others may take every iteration there is, so do not wait for their minimum.
            let slow = |predicted: f64| {
                predicted < SLOW * normal.chi2 && normal.chi2 < (1.0 - SLOW) * tried
            };
            let stationary = match &next {
                _ if flat.is_empty() => None,
                Ok((_, _, predicted)) if !slow(*predicted) => None,
                _ => {
                    tried = normal.chi2;
                    let least = (DISTANCE * DISTANCE * unit).max(rounding);
                    let known = [normal.chi2, total, least];
                    Some(self.beside(&flat, unknowns, &values, &point, known, &mut model))
                }
            };
            let mut beside = stationary.unwrap_or_default();
            let lower = match (&next, newton) {
                _ if iterations == self.max_iterations => None,
                (Err(End::Stalled(_)), Some(minimum)) if beside.lower.is_none() => {
                    let mut near: Vec<(f64, usize)> = (minimum.step.iter().zip(&order))
                        .map(|(step, &i)| (step * step, i))
                        .filter(|&(far, i)| {
                            far > DISTANCE * DISTANCE * unit && !unknowns[i].degenerate
                        })
                        .collect();
                    near.sort_by(|a, b| b.0.total_cmp(&a.0));
                    let near: Vec<usize> = near.into_iter().map(|(_, i)| i).collect();
                    let least = (DISTANCE * DISTANCE * unit).max(rounding);
                    let known = [normal.chi2, total, least];
                    self.onto(&near, unknowns, &values, &point, known, &mut model)
                }
                _ => beside.lower.take(),
            };
            if let Some(lower) = lower {
                values[lower.unknown] = lower.value;
                point = lower.point;
                curvature = Curvature::default();
                shorter = false;
                passed.clear();
                iterations += 1;
                normal = self.normal(&point);
                report(iterations, normal.chi2, &values);
                continue;
            }
            let (minimum, step, predicted) = match next {
                Ok(next) => next,
                Err(end) => {
                    // χ² is not smooth enough to tell more: a line narrower than the points.
                    let end = match end {
                        End::Stalled(far) if far <= BLURRED => End::Converged,
                        end => end,
                    };
                    let covariance = match (&end, newton) {
                        (End::Converged, Some(minimum)) => quadratic.covariance(minimum, &scale),
                        _ => Vec::new(),
                    };
                    // By how much all of its value changes what is calculated.
                    let share = |i: &usize| diagonal(*i).sqrt() * values[*i].abs();
                    let least = (together.iter().flatten().copied())
                        .filter(|&i| !unknowns[i].degenerate)
                        .min_by(|a, b| share(a).total_cmp(&share(b)));
                    if let (End::Stalled(_), Some(unknown), Some(group)) = (&end, least, &together)
                    {
                        let others = group.iter().copied().filter(|&i| i != unknown);
                        loose.push(Loose {
                            unknown,
                            apart_from: others.collect(),
                        });
                        curvature = Curvature::default();
                        shorter = false;
                        passed.clear();
                        continue;
                    }
                    let without = flat.iter().filter(|i| !beside.sloped.contains(i));
                    loose.extend(without.map(|&unknown| Loose {
                        unknown,
                        apart_from: Vec::new(),
                    }));
                    let end = match together {
                        Some(group) => End::Undetermined(group),
                        None if order.is_empty() && !loose.is_empty() => {
                            End::Undetermined(loose.iter().map(|own| own.unknown).collect())
                        }
                        None => end,
                    };
                    return Ok(finish(
                        end, newton, covariance, values, point, beside, loose, &curvature,
                    ));
                }
            };
            let trial = quadratic.after(&minimum, &step, (&values, unknowns), (&order, &scale));
            // Parameters PhaseSmith cannot evaluate are a rejected step, not an error.
            let next = model.point(&trial).ok();
            let next = next.map(|next| (normal.chi2 - self.chi2(&next.y), next));
            let Some((decrease, next)) = next.filter(|(decrease, _)| decrease.is_finite()) else {
                curvature.damping.raise();
                shorter = true;
                continue;
            };
            // Near the minimum both are as small as the rounding error of χ²: Conn, Gould &
            // Toint, Trust-Region Methods (2000), section 17.4.2.
            let ratio = (decrease + rounding) / (predicted + rounding);
            shorter = ratio <= ACCEPTED;
            let moved = trial.iter().zip(&values).map(|(to, from)| to - from);
            let bend = self.bend(&point, &next, moved.collect());
            let scaled = order.iter().zip(&scale);
            let normalized = Bend {
                step: scaled.clone().map(|(&i, s)| bend.step[i] * s).collect(),
                change: scaled.map(|(&i, s)| bend.change[i] / s).collect(),
            };
            let bend = (normal.chi2 - decrease, bend);
            let missed = |model: &Quadratic| (decrease - model.gain(&step)).abs();
            outdated = missed(&here) < missed(&whole);
            let length = dot(&step, &quadratic.times(&step));
            let is_wall = dot(&bend.1.step, &bend.1.change) > WALL * length;
            if shorter {
                if length <= NEAR * NEAR * unit && !is_wall {
                    curvature.refuse(bend);
                } else if stiff.hold(&order, &normalized, &quadratic) {
                    continue;
                }
                curvature.damping.raise();
                continue;
            }
            curvature.refused.clear();
            stiff.follow(&order, &normalized, &quadratic);
            if !is_wall {
                curvature.took(bend);
            }
            curvature.damping.follow(ratio);
            (values, point) = (trial, next);
            iterations += 1;
            normal = self.normal(&point);
            report(iterations, normal.chi2, &values);
        }
    }
}

/// Curvature of single unknowns beyond JᵀJ, over it. It is raised and lowered together with what
/// JᵀJ has left of the unknown when the others follow, [`Form::left`]: against the curvature of
/// the unknown by itself, one that goes along with others would be held a thousand times too hard.
///
/// A width near 0 or one of a peak lost in the
/// background has far more than JᵀJ says; if the common damping had to hold it, every other unknown
/// would creep.
///
/// One step changes it by no more than `EASING`: a wall far away says little of the curvature here,
/// and a short step taken says nothing of the wall.
struct Stiff {
    beyond: Vec<f64>,
    blamed: Blamed,
}

/// Of the steps refused at one point.
enum Blamed {
    Nothing,
    One {
        unknown: usize,
        before: f64,
    },
    /// Unknowns that make up for each other, as U, V and W do: with one held the others go too
    /// far, so that only the common damping helps.
    Several,
}

impl Stiff {
    fn none(unknowns: usize) -> Self {
        Self {
            beyond: vec![0.0; unknowns],
            blamed: Blamed::Nothing,
        }
    }

    /// After a refused `step`, in normalized unknowns: whether one unknown alone made it too long,
    /// which is then held by itself. Its slope may also have changed the other way: past the top of a
    /// barrier χ² falls again.
    fn hold(&mut self, order: &[usize], step: &Bend, quadratic: &Quadratic) -> bool {
        let share = |a: usize| step.step[a] * step.change[a];
        let all: f64 = (0..order.len()).map(|a| share(a).abs()).sum();
        let one = (0..order.len()).find(|&a| share(a).abs() > ALONE * all);
        let Some(a) = one.filter(|&a| share(a).abs() > step.step[a] * step.step[a]) else {
            return false;
        };
        let i = order[a];
        match self.blamed {
            Blamed::Nothing => {
                self.blamed = Blamed::One {
                    unknown: i,
                    before: self.beyond[i],
                }
            }
            Blamed::One { unknown, .. } if unknown == i => {}
            Blamed::One { unknown, before } => {
                self.beyond[unknown] = before;
                self.blamed = Blamed::Several;
                return false;
            }
            Blamed::Several => return false,
        }
        let held = &mut self.beyond[i];
        let left = quadratic.matrix.left(a);
        let known = left + *held;
        *held = (step.change[a] / step.step[a])
            .abs()
            .clamp(STIFFER * known - left, EASING * known - left);
        true
    }

    /// After a step that was taken.
    fn follow(&mut self, order: &[usize], step: &Bend, quadratic: &Quadratic) {
        let blamed = std::mem::replace(&mut self.blamed, Blamed::Nothing);
        for (a, &i) in order.iter().enumerate() {
            if self.beyond[i] > 0.0 && step.step[a] != 0.0 {
                let easing = match blamed {
                    Blamed::One { unknown, .. } if unknown == i => LOOSENED,
                    _ => EASING,
                };
                let left = quadratic.matrix.left(a);
                let known = left + self.beyond[i];
                let least = (known / easing - left).max(0.0);
                self.beyond[i] =
                    (step.change[a] / step.step[a]).clamp(least, EASING * known - left);
            }
        }
    }
}

#[derive(Clone, Copy, Debug)]
struct Damping {
    value: f64,
    /// Factor of the next raise.
    growth: f64,
}

impl Default for Damping {
    fn default() -> Self {
        Self {
            value: FIRST_DAMPING,
            growth: 2.0,
        }
    }
}

impl Damping {
    /// After a step that was taken: a ratio below ½ raises the damping, so that a step the
    /// quadratic form judged too long is not repeated.
    fn follow(&mut self, ratio: f64) {
        let factor = (1.0 - (2.0 * ratio - 1.0).powi(3)).max(1.0 / EASING);
        self.value = (self.value * factor).max(LEAST_DAMPING);
        self.growth = 2.0;
    }

    /// After a step that was not.
    fn raise(&mut self) {
        self.value *= self.growth;
        self.growth *= 2.0;
    }
}

impl Quadratic {
    /// Unknowns at a limit that χ² pushes against stay there.
    fn start(&self) -> Vec<Place> {
        (self.gradient.iter().zip(&self.room))
            .map(|(gradient, room)| match room {
                [low, _] if *low >= 0.0 && *gradient <= 0.0 => Place::Low,
                [_, high] if *high <= 0.0 && *gradient >= 0.0 => Place::High,
                _ => Place::Free,
            })
            .collect()
    }

    /// `values` after a step to `minimum`.
    fn after(
        &self,
        minimum: &Minimum,
        step: &[f64],
        (values, unknowns): (&[f64], &[Unknown]),
        (order, scale): (&[usize], &[f64]),
    ) -> Vec<f64> {
        let mut after = values.to_vec();
        for (a, &i) in order.iter().enumerate() {
            let [low, high] = unknowns[i].limits;
            after[i] = match minimum.places[a] {
                Place::Free => (after[i] + step[a] / scale[a]).clamp(low, high),
                Place::Low => low,
                Place::High => high,
            };
        }
        for &k in &minimum.binding {
            match self.rows[k].source {
                Source::Constraint(_) => {}
                Source::Low(a) => after[order[a]] = unknowns[order[a]].limits[0],
                Source::High(a) => after[order[a]] = unknowns[order[a]].limits[1],
            }
        }
        after
    }

    fn stay_before_conditions(&mut self, arrived: f64) {
        for row in &mut self.rows {
            let squares = row.coefficients.iter().map(|(_, c)| c * c);
            let length = squares.sum::<f64>().sqrt();
            if matches!(row.source, Source::Constraint(_)) && row.slack > arrived * length {
                row.slack *= APPROACH;
            }
        }
    }

    /// A step within `room`, which one that is not settled may leave.
    fn inside(&self, step: &[f64]) -> Vec<f64> {
        (step.iter().zip(&self.room))
            .map(|(step, [low, high])| step.clamp(*low, *high))
            .collect()
    }

    /// Block principal pivoting: Portugal, Júdice & Vicente, Math. Comput. 63 (1994) 625. Every
    /// unknown on the wrong side changes place at once; when that stops helping, `descend` ends it.
    /// Fails with the unknowns that A cannot tell apart, the one with the largest share first.
    fn minimum(&self, damping: f64, mut places: Vec<Place>) -> Result<Minimum, Vec<usize>> {
        let mut fewest = usize::MAX / 2;
        let mut first = None;
        loop {
            let minimum = self.on_face(damping, places)?;
            let moves = self.misplaced(damping, &minimum);
            if moves.is_empty() {
                return Ok(minimum);
            }
            let first = first.get_or_insert_with(|| minimum.step.clone());
            if 2 * moves.len() > fewest {
                return self.descend(damping, [first, &minimum.step]);
            }
            fewest = moves.len();
            places = minimum.places;
            for (i, place) in moves {
                places[i] = place;
            }
        }
    }

    /// The primal active set method (Nocedal & Wright, Numerical Optimization, 2nd ed., algorithm
    /// 16.3), which never raises the form and so ends. Exchanging places does not end for
    /// reflections that almost coincide: half of them come out negative whichever are free.
    fn descend(&self, damping: f64, starts: [&[f64]; 2]) -> Result<Minimum, Vec<usize>> {
        /// Overlap below which two unknowns may be let go at once.
        const APART: f64 = 0.1;
        let n = self.gradient.len();
        let mut step = self.inside(&vec![0.0; n]);
        for other in starts.map(|start| self.inside(start)) {
            if self.value(damping, &other) < self.value(damping, &step) {
                step = other;
            }
        }
        let mut places: Vec<Place> = (step.iter().zip(&self.room))
            .map(|(step, [low, high])| match step {
                step if step <= low => Place::Low,
                step if step >= high => Place::High,
                _ => Place::Free,
            })
            .collect();
        let mut face = Face::default();
        for i in (0..n).filter(|&i| places[i] == Place::Free) {
            face.add(self, damping, i)?;
        }
        let mut left: Option<Vec<f64>> = None;
        for _ in 0..20 * n {
            let mut pulls = left.take().unwrap_or_else(|| {
                let free = face.free.iter();
                free.map(|&i| self.pull(damping, &step, i)).collect()
            });
            let numbers = numbered(&face.free, n);
            let rows: Vec<(Sparse, f64)> = (self.rows.iter())
                .map(|row| {
                    let slack = row.slack + along(&row.coefficients, &step);
                    (row.among(&numbers), slack)
                })
                .collect();
            let by = face.minimum(&pulls, &rows);
            let reach = |(&i, by): (&usize, &f64)| match (self.room[i], *by) {
                ([low, _], by) if by < 0.0 => (low - step[i]) / by,
                ([_, high], by) if by > 0.0 => (high - step[i]) / by,
                _ => f64::INFINITY,
            };
            let reaches: Vec<f64> = face.free.iter().zip(&by).map(reach).collect();
            let far = reaches.iter().copied().fold(1.0, f64::min);
            for (&i, by) in face.free.iter().zip(&by) {
                step[i] += far * by;
            }
            if far < 1.0 {
                // The step goes to where the free ones have no pull, and theirs falls evenly.
                pulls.iter_mut().for_each(|pull| *pull *= 1.0 - far);
                for a in (0..reaches.len()).rev().filter(|&a| reaches[a] <= far) {
                    let i = face.free[a];
                    let end = usize::from(by[a] > 0.0);
                    step[i] = self.room[i][end];
                    places[i] = [Place::Low, Place::High][end];
                    face.remove(a);
                    pulls.remove(a);
                }
                left = self.rows.is_empty().then_some(pulls);
                continue;
            }
            let mut wrong: Vec<(f64, usize)> = (0..n)
                .filter_map(|i| {
                    let pull = self.pull(damping, &step, i);
                    let inward = match places[i] {
                        Place::Free => return None,
                        Place::Low => pull,
                        Place::High => -pull,
                    };
                    (inward > SLACK).then_some((inward, i))
                })
                .collect();
            if wrong.is_empty() {
                break;
            }
            wrong.sort_by(|a, b| b.0.total_cmp(&a.0));
            let mut released: Vec<usize> = Vec::new();
            for (_, i) in wrong {
                if released
                    .iter()
                    .all(|&j| self.matrix[i * n + j].abs() < APART)
                {
                    released.push(i);
                    places[i] = Place::Free;
                    face.add(self, damping, i)?;
                }
            }
        }
        let mut last = self.on_face(damping, places)?;
        last.settled = self.misplaced(damping, &last).is_empty();
        Ok(last)
    }

    /// With every unknown but the free ones at its limit, and the free ones wherever A puts them.
    fn on_face(&self, damping: f64, places: Vec<Place>) -> Result<Minimum, Vec<usize>> {
        let n = places.len();
        let free: Vec<usize> = (0..n).filter(|&i| places[i] == Place::Free).collect();
        let m = free.len();
        let mut step: Vec<f64> = (places.iter().zip(&self.room))
            .map(|(place, [low, high])| match place {
                Place::Free => 0.0,
                Place::Low => *low,
                Place::High => *high,
            })
            .collect();
        let mut matrix = vec![0.0; m * m];
        for (a, &i) in free.iter().enumerate() {
            for (b, &j) in free.iter().enumerate() {
                matrix[a * m + b] = self.matrix[i * n + j];
            }
            matrix[a * m + a] += self.ridge[i] + damping;
        }
        let factor = cholesky(matrix, m).map_err(|together| {
            let together = together.into_iter().map(|row| free[row]);
            together.collect::<Vec<_>>()
        })?;
        let right: Vec<f64> = free
            .iter()
            .map(|&i| self.gradient[i] - dot(&self.matrix[i * n..(i + 1) * n], &step))
            .collect();
        let numbers = numbered(&free, n);
        let rows: Vec<(Sparse, f64)> = (self.rows.iter())
            .map(|row| (row.among(&numbers), row.slack))
            .collect();
        let (solved, binding) = constrained(&lines(&factor, m), &right, &rows);
        for (&i, value) in free.iter().zip(solved) {
            step[i] = value;
        }
        Ok(Minimum {
            step,
            places,
            free,
            factor,
            binding,
            settled: true,
        })
    }

    /// The unknowns on the wrong side of a limit, and where they should go.
    fn misplaced(&self, damping: f64, minimum: &Minimum) -> Vec<(usize, Place)> {
        let step = &minimum.step;
        let moved = |(i, place): (usize, &Place)| {
            let [low, high] = self.room[i];
            let to = match place {
                Place::Free if step[i] < low => Place::Low,
                Place::Free if step[i] > high => Place::High,
                Place::Low if self.pull(damping, step, i) > SLACK => Place::Free,
                Place::High if self.pull(damping, step, i) < -SLACK => Place::Free,
                _ => return None,
            };
            Some((i, to))
        };
        minimum
            .places
            .iter()
            .enumerate()
            .filter_map(moved)
            .collect()
    }

    /// Minus the slope of the damped form along unknown `i`.
    fn pull(&self, damping: f64, step: &[f64], i: usize) -> f64 {
        let n = step.len();
        let curved = dot(&self.matrix[i * n..(i + 1) * n], step);
        self.gradient[i] - curved - (self.ridge[i] + damping) * step[i]
    }

    fn value(&self, damping: f64, step: &[f64]) -> f64 {
        0.5 * (damping * dot(step, step) - self.gain(step))
    }

    fn times(&self, step: &[f64]) -> Vec<f64> {
        let n = step.len();
        (0..n)
            .map(|i| dot(&self.matrix[i * n..(i + 1) * n], step) + self.ridge[i] * step[i])
            .collect()
    }

    /// With the second derivative of χ² within the space of the last steps, latest first, as they
    /// measured it, and as it is in what is conjugate to them: a full secant update (Dennis, Gay &
    /// Welsch, ACM TOMS 7 (1981) 348) makes long steps along what JᵀJ hardly determines.
    fn bent(&self, bends: &[Bend]) -> Self {
        // Conjugate to each other, of length 1, and their slopes.
        let mut basis: Vec<(Bend, Vec<f64>)> = Vec::new();
        for bend in bends {
            let mut bend = bend.clone();
            let whole = dot(&bend.step, &self.times(&bend.step));
            for (other, slope) in &basis {
                bend.add(-dot(&bend.step, slope), other);
            }
            let slope = self.times(&bend.step);
            let own = dot(&bend.step, &slope);
            if own > LEAST_NEW * whole {
                let by = 1.0 / own.sqrt();
                let scaled = |v: &[f64]| v.iter().map(|v| v * by).collect::<Vec<f64>>();
                let unit = Bend {
                    step: scaled(&bend.step),
                    change: scaled(&bend.change),
                };
                basis.push((unit, scaled(&slope)));
            }
        }
        let beyond = |i: usize, j: usize| {
            let [(a, _), (b, _)] = [&basis[i], &basis[j]];
            let beyond = 0.5 * (dot(&a.step, &b.change) + dot(&b.step, &a.change));
            if i == j {
                beyond.max(LEAST_CURVATURE - 1.0)
            } else {
                beyond
            }
        };
        let positive = |m: usize| {
            let matrix = (0..m * m).map(|k| {
                let [i, j] = [k / m, k % m];
                beyond(i, j) + if i == j { 1.0 - LEAST_CURVATURE } else { 0.0 }
            });
            cholesky(matrix.collect(), m).is_ok()
        };
        // An older step may be out of date, but without the latest a maximum would pass for a minimum.
        let m = (2..=basis.len()).rev().find(|&m| positive(m));
        let m = m.unwrap_or(basis.len().min(1));
        let mut bent = self.clone();
        let n = self.gradient.len();
        for (i, (_, slope)) in basis[..m].iter().enumerate() {
            let mut sum = vec![0.0; n];
            for (j, (_, other)) in basis[..m].iter().enumerate() {
                let by = beyond(i, j);
                sum.iter_mut()
                    .zip(other)
                    .for_each(|(sum, s)| *sum += by * s);
            }
            for (row, by) in bent.matrix.chunks_mut(n).zip(slope) {
                row.iter_mut().zip(&sum).for_each(|(to, s)| *to += by * s);
            }
        }
        bent
    }

    /// Twice the decrease of the quadratic form by `step`.
    fn gain(&self, step: &[f64]) -> f64 {
        let n = step.len();
        (0..n)
            .map(|i| {
                let curved = dot(&self.matrix[i * n..(i + 1) * n], step) + self.ridge[i] * step[i];
                step[i] * (2.0 * self.gradient[i] - curved)
            })
            .sum()
    }

    /// Positions in `Minimum::free` of the unknowns that no binding row fixes on its own.
    fn active(&self, minimum: &Minimum) -> Vec<usize> {
        let fixed: Vec<usize> = (minimum.binding.iter())
            .filter_map(|&k| {
                let row = &self.rows[k];
                let mut taking_part = minimum.free.iter().filter(|&&i| row.has(i));
                taking_part.next().filter(|_| taking_part.next().is_none())
            })
            .copied()
            .collect();
        (0..minimum.free.len())
            .filter(|&a| !fixed.contains(&minimum.free[a]))
            .collect()
    }

    /// Inverse of A over the active unknowns, given the binding rows, in original units.
    fn covariance(&self, minimum: &Minimum, scale: &[f64]) -> Vec<f64> {
        let (m, free) = (minimum.free.len(), &minimum.free);
        let mut inverse = inverse(&minimum.factor, m);
        let numbers = numbered(free, self.gradient.len());
        for &k in &minimum.binding {
            let row = self.rows[k].among(&numbers);
            condition(&mut inverse, &whole(&row, m));
        }
        let active = self.active(minimum);
        active
            .iter()
            .flat_map(|&a| active.iter().map(move |&b| (a, b)))
            .map(|(a, b)| inverse[a * m + b] / (scale[free[a]] * scale[free[b]]))
            .collect()
    }
}

/// The factor of A over unknowns that come and go one by one.
#[derive(Default)]
struct Face {
    free: Vec<usize>,
    /// Row `a` has `a + 1` numbers.
    factor: Vec<Vec<f64>>,
}

impl Face {
    fn add(&mut self, of: &Quadratic, damping: f64, i: usize) -> Result<(), Vec<usize>> {
        let own = &of.matrix[i * of.gradient.len()..];
        let mut row: Vec<f64> = Vec::with_capacity(self.free.len() + 1);
        for (&j, other) in self.free.iter().zip(&self.factor) {
            let a = row.len();
            row.push((own[j] - dot(&row, &other[..a])) / other[a]);
        }
        let left = own[i] + of.ridge[i] + damping - dot(&row, &row);
        if left <= PIVOT {
            let mut together: Vec<(f64, usize)> = (row.iter().zip(&self.free))
                .map(|(share, &j)| (share.abs(), j))
                .collect();
            together.sort_by(|a, b| b.0.total_cmp(&a.0));
            return Err(std::iter::once(i)
                .chain(together.first().map(|t| t.1))
                .collect());
        }
        row.push(left.sqrt());
        self.free.push(i);
        self.factor.push(row);
        Ok(())
    }

    /// Golub & Van Loan, Matrix Computations, 4th ed., section 6.5.
    fn remove(&mut self, a: usize) {
        self.free.remove(a);
        self.factor.remove(a);
        let mut turns: Vec<[f64; 2]> = Vec::with_capacity(self.factor.len() - a);
        for (k, row) in self.factor.iter_mut().enumerate().skip(a) {
            let turn = |row: &mut [f64], at: usize, [cos, sin]: [f64; 2]| {
                let [x, y] = [row[at], row[at + 1]];
                row[at] = cos * x + sin * y;
                row[at + 1] = cos * y - sin * x;
            };
            for (at, &by) in (a..).zip(&turns) {
                turn(row, at, by);
            }
            let [x, y] = [row[k], row[k + 1]];
            let length = x.hypot(y);
            turns.push([x / length, y / length]);
            turn(row, k, [x / length, y / length]);
            row.truncate(k + 1);
        }
    }

    fn minimum(&self, right: &[f64], rows: &[(Sparse, f64)]) -> Vec<f64> {
        constrained(&self.factor, right, rows).0
    }
}

/// Rows or columns taken together, so that those they meet are read from memory once for all.
const BLOCK: usize = 16;

fn dot(a: &[f64], b: &[f64]) -> f64 {
    let (a4, a_rest) = a.as_chunks::<4>();
    let (b4, b_rest) = b.as_chunks::<4>();
    let mut sums = [0.0; 4];
    for (a, b) in a4.iter().zip(b4) {
        for i in 0..4 {
            sums[i] += a[i] * b[i];
        }
    }
    let rest: f64 = a_rest.iter().zip(b_rest).map(|(a, b)| a * b).sum();
    sums.iter().sum::<f64>() + rest
}

fn overlap(a: &Column, b: &Column) -> f64 {
    let start = a.start.max(b.start);
    let end = (a.start + a.values.len()).min(b.start + b.values.len());
    if start >= end {
        return 0.0;
    }
    dot(
        &a.values[start - a.start..end - a.start],
        &b.values[start - b.start..end - b.start],
    )
}

/// Lower factor of a matrix with unit diagonal, or the row whose pivot vanishes.
/// Fails with the rows that have a share in a direction without curvature, the largest first.
fn cholesky(mut matrix: Vec<f64>, n: usize) -> Result<Vec<f64>, Vec<usize>> {
    const SHARE: f64 = 0.01;
    #[cfg(test)]
    tests::FACTORED.set(tests::FACTORED.get() + 1);
    for i in 0..n {
        let first = i - i % BLOCK;
        if i == first {
            let (done, rest) = matrix.split_at_mut(i * n);
            for (j, other) in done.chunks(n).enumerate() {
                for row in rest.chunks_mut(n).take(BLOCK) {
                    row[j] = (row[j] - dot(&row[..j], &other[..j])) / other[j];
                }
            }
        }
        for j in first..=i {
            let sum = matrix[i * n + j] - dot(&matrix[i * n..i * n + j], &matrix[j * n..j * n + j]);
            if i > j {
                matrix[i * n + j] = sum / matrix[j * n + j];
            } else if sum > PIVOT {
                matrix[i * n + i] = sum.sqrt();
            } else {
                let mut direction = vec![0.0; i + 1];
                direction[i] = 1.0;
                for j in (0..i).rev() {
                    let above = (j + 1..=i).map(|k| matrix[k * n + j] * direction[k]);
                    direction[j] = -above.sum::<f64>() / matrix[j * n + j];
                }
                let share = |row: &usize| direction[*row].abs();
                let mut rows: Vec<usize> = (0..=i).collect();
                rows.sort_by(|a, b| share(b).total_cmp(&share(a)));
                let largest = share(&rows[0]);
                rows.retain(|row| share(row) > SHARE * largest);
                return Err(rows);
            }
        }
    }
    Ok(matrix)
}

fn solve(factor: &[impl AsRef<[f64]>], right: &[f64]) -> Vec<f64> {
    backward(factor, forward(factor, right.to_vec()))
}

/// L⁻¹x.
fn forward(factor: &[impl AsRef<[f64]>], mut x: Vec<f64>) -> Vec<f64> {
    for (i, row) in factor.iter().map(AsRef::as_ref).enumerate() {
        x[i] = (x[i] - dot(&row[..i], &x[..i])) / row[i];
    }
    x
}

/// L⁻ᵀx.
fn backward(factor: &[impl AsRef<[f64]>], mut x: Vec<f64>) -> Vec<f64> {
    for (i, row) in factor.iter().map(AsRef::as_ref).enumerate().rev() {
        x[i] /= row[i];
        let value = x[i];
        for (x, own) in x.iter_mut().zip(&row[..i]) {
            *x -= own * value;
        }
    }
    x
}

fn lines(matrix: &[f64], n: usize) -> Vec<&[f64]> {
    matrix.chunks(n.max(1)).collect()
}

/// Rows that bind, in the space where the quadratic form is a sphere.
#[derive(Clone, Default)]
struct Binding {
    rows: Vec<usize>,
    normals: Vec<Vec<f64>>,
    multipliers: Vec<f64>,
    /// Orthonormal; `normals[j] = Σ shares[j][i] basis[i]` over i ≤ j.
    basis: Vec<Vec<f64>>,
    shares: Vec<Vec<f64>>,
}

impl Binding {
    /// The shares of `normal` in the basis, and what is left of it.
    fn split(&self, normal: &[f64]) -> (Vec<f64>, Vec<f64>) {
        let mut left = normal.to_vec();
        let mut shares = vec![0.0; self.basis.len()];
        // Once more for what rounding leaves.
        for _ in 0..2 {
            for (own, share) in self.basis.iter().zip(&mut shares) {
                let along = dot(own, &left);
                *share += along;
                (left.iter_mut().zip(own)).for_each(|(l, o)| *l -= along * o);
            }
        }
        (shares, left)
    }

    fn push(&mut self, row: usize, normal: Vec<f64>, multiplier: f64) {
        let (mut shares, mut left) = self.split(&normal);
        let length = dot(&left, &left).sqrt();
        left.iter_mut().for_each(|l| *l /= length);
        shares.push(length);
        self.rows.push(row);
        self.normals.push(normal);
        self.multipliers.push(multiplier);
        self.basis.push(left);
        self.shares.push(shares);
    }

    fn remove(&mut self, j: usize) {
        self.basis.truncate(j);
        self.shares.truncate(j);
        let rows = self.rows.split_off(j);
        let normals = self.normals.split_off(j);
        let multipliers = self.multipliers.split_off(j);
        let after = rows.into_iter().zip(normals).zip(multipliers).skip(1);
        for ((row, normal), multiplier) in after {
            self.push(row, normal, multiplier);
        }
    }

    /// The normals that add up to what `shares` say.
    fn combination(&self, mut shares: Vec<f64>) -> Vec<f64> {
        for j in (0..shares.len()).rev() {
            shares[j] /= self.shares[j][j];
            let own = shares[j];
            for (s, r) in shares[..j].iter_mut().zip(&self.shares[j]) {
                *s -= own * r;
            }
        }
        shares
    }
}

/// The dual active set method: Goldfarb & Idnani, Math. Program. 27 (1983) 1, which ends. Returns
/// the step and the constraints with a positive multiplier; one that contradicts those before it
/// stays broken.
fn constrained(
    factor: &[impl AsRef<[f64]>],
    gradient: &[f64],
    rows: &[(Sparse, f64)],
) -> (Vec<f64>, Vec<usize>) {
    /// Of the length of a row: less than this is left of one that depends on those that bind.
    const DEPENDENT: f64 = 1.0e-9;
    /// How far beyond a constraint a step may end, in units of σ.
    const BEYOND: f64 = 1.0e-9;
    let n = gradient.len();
    let start = forward(factor, gradient.to_vec());
    let lengths: Vec<f64> = (rows.iter())
        .map(|(row, _)| row.iter().map(|(_, c)| c * c).sum::<f64>().sqrt())
        .collect();
    let mut place = start.clone();
    let mut step = backward(factor, start.clone());
    let mut binding = Binding::default();
    let mut left_out = vec![false; rows.len()];
    for _ in 0..10 * (n + rows.len()) {
        let reach = BEYOND + 1.0e-12 * dot(&step, &step).sqrt();
        let worst = (0..rows.len())
            .filter(|&k| lengths[k] > 0.0 && !left_out[k] && !binding.rows.contains(&k))
            .map(|k| (k, (rows[k].1 + along(&rows[k].0, &step)) / lengths[k]))
            .filter(|(_, slack)| *slack < -reach)
            .min_by(|a, b| a.1.total_cmp(&b.1));
        let Some((k, _)) = worst else { break };
        let before = (binding.clone(), place.clone());
        let normal = forward(factor, whole(&rows[k].0, n));
        let length = dot(&normal, &normal);
        let mut multiplier = 0.0;
        loop {
            let (shares, left) = binding.split(&normal);
            let against = binding.combination(shares);
            let square = dot(&left, &left);
            let slack = rows[k].1 + dot(&normal, &place);
            let full = match square > DEPENDENT * DEPENDENT * length {
                true => (-slack / square).max(0.0),
                false => f64::INFINITY,
            };
            let first = (against.iter().zip(&binding.multipliers).enumerate())
                .filter(|(_, (r, _))| **r > 0.0)
                .map(|(j, (r, u))| (j, u / r))
                .min_by(|a, b| a.1.total_cmp(&b.1));
            let by = first.map_or(full, |(_, by)| by.min(full));
            if by.is_infinite() {
                (binding, place) = before;
                left_out[k] = true;
                break;
            }
            multiplier += by;
            for (u, r) in binding.multipliers.iter_mut().zip(&against) {
                *u = (*u - by * r).max(0.0);
            }
            if full.is_finite() {
                (place.iter_mut().zip(&left)).for_each(|(p, l)| *p += by * l);
            }
            match first {
                Some((j, own)) if own < full => binding.remove(j),
                _ => {
                    binding.push(k, normal, multiplier);
                    break;
                }
            }
        }
        step = backward(factor, place.clone());
    }
    let own = binding.rows.iter().zip(&binding.multipliers);
    let mut holding: Vec<usize> = own.filter(|(_, u)| **u > 0.0).map(|(&k, _)| k).collect();
    holding.sort_unstable();
    (step, holding)
}

/// The nearest place to `values` that `constraints` leave, or near it when they leave none. Each
/// value counts by the largest coefficient it has.
pub(crate) fn nearest(values: &[f64], constraints: &[Constraint]) -> Vec<f64> {
    let n = values.len();
    let mut scale = vec![0.0f64; n];
    for &(i, c) in constraints.iter().flat_map(|k| &k.terms) {
        scale[i] = scale[i].max(c.abs());
    }
    let unit: Vec<f64> = (0..n * n)
        .map(|k| f64::from(u8::from(k / n == k % n)))
        .collect();
    let rows: Vec<(Sparse, f64)> = (constraints.iter())
        .map(|constraint| {
            let terms = constraint.terms.iter().filter(|(_, c)| *c != 0.0);
            let row = terms.map(|&(i, c)| (i, c / scale[i])).collect();
            (row, constraint.slack(values))
        })
        .collect();
    let (step, _) = constrained(&lines(&unit, n), &vec![0.0; n], &rows);
    let moved = values.iter().zip(step).zip(&scale);
    moved
        .map(|((value, step), scale)| match *scale > 0.0 {
            true => value + step / scale,
            false => *value,
        })
        .collect()
}

/// Covariance given that the combination `row` is exactly known.
fn condition(covariance: &mut [f64], row: &[f64]) {
    let n = row.len();
    let along: Vec<f64> = (0..n)
        .map(|i| dot(&covariance[i * n..(i + 1) * n], row))
        .collect();
    let variance = dot(row, &along);
    // Nothing is left to remove along a combination that is already known.
    if variance <= 1.0e-9 * dot(row, row) {
        return;
    }
    for i in 0..n {
        for j in 0..n {
            covariance[i * n + j] -= along[i] * along[j] / variance;
        }
    }
}

fn inverse(factor: &[f64], n: usize) -> Vec<f64> {
    let factor = lines(factor, n);
    let mut inverse = vec![0.0; n * n];
    for column in 0..n {
        let mut unit = vec![0.0; n];
        unit[column] = 1.0;
        for (row, value) in solve(&factor, &unit).into_iter().enumerate() {
            inverse[row * n + column] = value;
        }
    }
    inverse
}

#[cfg(test)]
mod tests {
    use super::*;

    thread_local! {
        pub static FACTORED: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
    }

    fn factored(work: impl FnOnce()) -> usize {
        let before = FACTORED.get();
        work();
        FACTORED.get() - before
    }

    fn uniforms(seed: u64) -> impl FnMut() -> f64 {
        let mut state = seed.wrapping_mul(0x9E37_79B9_7F4A_7C15);
        move || {
            state ^= state >> 12;
            state ^= state << 25;
            state ^= state >> 27;
            (state.wrapping_mul(0x2545_F491_4F6C_DD1D) >> 11) as f64 / (1u64 << 53) as f64
        }
    }

    /// Straight lines through random limits and constraints: no feasible point near or far may
    /// be better than the result.
    #[test]
    fn the_minimum_respects_limits_and_constraints_that_share_unknowns() {
        const N: usize = 4;
        const POINTS: usize = 40;
        let mut both = 0;
        for seed in 1..=300 {
            let mut uniform = uniforms(seed);
            let mut around = |width: f64| width * (2.0 * uniform() - 1.0);
            let design: Vec<Vec<f64>> = (0..N)
                .map(|_| (0..POINTS).map(|_| around(1.0)).collect())
                .collect();
            let model = |x: &[f64]| -> Vec<f64> {
                (0..POINTS)
                    .map(|i| (0..N).map(|j| design[j][i] * x[j]).sum())
                    .collect()
            };
            let truth: Vec<f64> = (0..N).map(|_| around(2.0)).collect();
            let observed = model(&truth);
            let unknowns: Vec<Unknown> = (0..N)
                .map(|_| Unknown {
                    value: around(1.0),
                    limits: [-1.0, 1.0].map(|side| match around(1.0) > 0.4 {
                        true => side * f64::INFINITY,
                        false => side,
                    }),
                    degenerate: false,
                })
                .collect();
            let start: Vec<f64> = unknowns.iter().map(|u| u.value).collect();
            let constraints: Vec<Constraint> = (0..2)
                .map(|_| {
                    let terms: Vec<(usize, f64)> = (0..3).map(|i| (i, around(1.0))).collect();
                    let total: f64 = terms.iter().map(|&(i, c)| c * start[i]).sum();
                    Constraint {
                        offset: 0.1 * (1.0 + around(1.0)) - total,
                        held: terms.iter().map(|t| t.0).collect(),
                        terms,
                        broken: String::new(),
                    }
                })
                .collect();
            let problem = Problem {
                observed: &observed,
                sigma: &[1.0; POINTS],
                relative: false,
                max_iterations: 100,
                control: &Control::default(),
                model: &|_| None,
            };
            let fit = problem
                .minimize(&unknowns, Vec::new(), None, |x: &[f64]| {
                    let columns = design
                        .iter()
                        .map(|values| Column {
                            start: 0,
                            values: values.clone(),
                        })
                        .collect();
                    Ok(Point {
                        y: model(x),
                        columns,
                        constraints: constraints.clone(),
                        idle: Vec::new(),
                        detail: (),
                    })
                })
                .unwrap();
            assert_eq!(fit.end, End::Converged, "seed {seed}");
            let feasible = |x: &[f64], slack: f64| {
                (unknowns.iter().zip(x)).all(|(u, x)| u.limits[0] <= *x && *x <= u.limits[1])
                    && constraints.iter().all(|c| c.slack(x) >= -slack)
            };
            assert!(feasible(&fit.values, 1e-5), "seed {seed}");
            let at_limit = |i: usize| unknowns[i].limits.contains(&fit.values[i]);
            assert!(fit.active.iter().all(|&i| !at_limit(i)), "seed {seed}");
            let tight = |c: &Constraint| c.slack(&fit.values) < 1e-5;
            both += usize::from((0..3).any(at_limit) && constraints.iter().any(tight));
            let best = problem.chi2(&fit.point.y);
            for k in 0..400 {
                let width = 10f64.powi(-(k % 4));
                let other: Vec<f64> = fit.values.iter().map(|x| x + around(width)).collect();
                if feasible(&other, 0.0) {
                    let chi2 = problem.chi2(&model(&other));
                    assert!(chi2 >= best - 1e-4, "seed {seed}: {chi2} < {best}");
                }
            }
        }
        assert!(both > 30, "only {both} cases hold a limit and a constraint");
    }

    /// With y = (p, p²) and observed (0, -m), half the second derivative of χ² at the minimum p = 0
    /// is 1 + 2m, but JᵀJ is 1: an undamped step takes p to -2m p.
    const M: f64 = 0.4875;

    fn overshooting(third: Option<[f64; 2]>, limit: f64, constraints: &[Constraint]) -> Fit<()> {
        bent(M, 0.1, third, limit, constraints)
    }

    fn bent(
        m: f64,
        start: f64,
        third: Option<[f64; 2]>,
        limit: f64,
        constraints: &[Constraint],
    ) -> Fit<()> {
        let observed = [0.0, -m, 1.2];
        let n = 1 + usize::from(third.is_some_and(|[_, by_q]| by_q != 0.0));
        let points = 2 + usize::from(third.is_some());
        let problem = Problem {
            observed: &observed[..points],
            sigma: &[1.0; 3][..points],
            relative: false,
            max_iterations: 100,
            control: &Control::default(),
            model: &|_| None,
        };
        let unknown = |value, high| Unknown {
            value,
            limits: [f64::NEG_INFINITY, high],
            degenerate: false,
        };
        let unknowns = [unknown(start, f64::INFINITY), unknown(0.5, limit)];
        problem
            .minimize(&unknowns[..n], Vec::new(), None, |x: &[f64]| {
                let mut y = vec![x[0], x[0] * x[0]];
                let mut columns = vec![vec![1.0, 2.0 * x[0]]];
                if let Some([by_p, by_q]) = third {
                    y.push(by_p * x[0] + by_q * x[n - 1]);
                    columns[0].push(by_p);
                    if n == 2 {
                        columns.push(vec![0.0, 0.0, by_q]);
                    }
                }
                Ok(Point {
                    y,
                    columns: (columns.into_iter())
                        .map(|values| Column { start: 0, values })
                        .collect(),
                    constraints: constraints.to_vec(),
                    idle: Vec::new(),
                    detail: (),
                })
            })
            .unwrap()
    }

    /// Peaks that almost coincide: exchanging places alone does not end.
    #[test]
    fn a_minimum_is_found_where_many_unknowns_almost_coincide() {
        const N: usize = 400;
        const POINTS: usize = 360;
        let mut uniform = uniforms(5);
        let design: Vec<Vec<f64>> = (0..N)
            .map(|_| {
                let centre = POINTS as f64 * uniform();
                let peak = |i: usize| (-0.5 * ((i as f64 - centre) / 6.0).powi(2)).exp();
                (0..POINTS).map(peak).collect()
            })
            .collect();
        let observed: Vec<f64> = (0..POINTS)
            .map(|i| design.iter().map(|peak| peak[i]).sum::<f64>() + 4.0 * uniform())
            .collect();
        let length = |peak: &[f64]| dot(peak, peak).sqrt();
        let entry = |i: usize, j: usize| {
            let [a, b] = [&design[i], &design[j]];
            dot(a, b) / (length(a) * length(b))
        };
        let gradient: Vec<f64> = (design.iter())
            .map(|peak| dot(peak, &observed) / length(peak))
            .collect();
        let quadratic = Quadratic {
            matrix: (0..N * N)
                .map(|k| entry(k / N, k % N))
                .collect::<Vec<_>>()
                .into(),
            ridge: vec![RIDGE; N],
            room: vec![[0.0, f64::INFINITY]; N],
            rows: Vec::new(),
            gradient,
        };
        let minimum = quadratic.minimum(0.0, vec![Place::Free; N]).unwrap();
        assert!(minimum.settled);
        for (i, step) in minimum.step.iter().enumerate() {
            let pull = quadratic.pull(0.0, &minimum.step, i);
            assert!(*step >= 0.0 && pull <= 1e-6, "{i}: {step}, {pull}");
            assert!(*step == 0.0 || pull.abs() <= 1e-6, "{i}: {step}, {pull}");
        }
    }

    /// y = (p², q) with -1 observed for the first: p goes to 0, where it has no slope.
    #[test]
    fn an_unknown_that_ends_beside_a_stationary_value_is_put_there() {
        for start in [0.7, -3.0e-5] {
            let problem = Problem {
                observed: &[-1.0, 2.0, 2.2],
                sigma: &[1.0; 3],
                relative: false,
                max_iterations: 100,
                control: &Control::default(),
                model: &|_| None,
            };
            let unknown = |value| Unknown {
                value,
                limits: [f64::NEG_INFINITY, f64::INFINITY],
                degenerate: false,
            };
            let fit = problem
                .minimize(
                    &[unknown(start), unknown(0.0)],
                    Vec::new(),
                    None,
                    |x: &[f64]| {
                        let column = |values: [f64; 3]| Column {
                            start: 0,
                            values: values.to_vec(),
                        };
                        Ok(Point {
                            y: vec![x[0] * x[0], x[1], x[1]],
                            columns: vec![column([2.0 * x[0], 0.0, 0.0]), column([0.0, 1.0, 1.0])],
                            constraints: Vec::new(),
                            idle: Vec::new(),
                            detail: (),
                        })
                    },
                )
                .unwrap();
            assert_eq!(fit.end, End::Converged, "{start}: {:?}", fit.values);
            assert!(fit.values[0].abs() < 1.0e-11 && (fit.values[1] - 2.1).abs() < 1.0e-3);
            assert_eq!((fit.still, fit.active), (vec![0], vec![1]));
        }
    }

    /// p has 1 + 2 M times the curvature that JᵀJ gives it at 0, and the others go along a bent
    /// valley, which small steps take long to follow.
    #[test]
    fn an_unknown_far_stiffer_than_expected_does_not_hold_up_the_others() {
        const M: f64 = 60.0;
        let observed = [0.0, -M, 0.0, 1.0];
        let problem = Problem {
            observed: &observed,
            sigma: &[1.0; 4],
            relative: false,
            max_iterations: 200,
            control: &Control::default(),
            model: &|_| None,
        };
        let unknowns = [3.0, -1.2, 1.0].map(|value| Unknown {
            value,
            limits: [f64::NEG_INFINITY, f64::INFINITY],
            degenerate: false,
        });
        let fit = problem.minimize(&unknowns, Vec::new(), None, |x: &[f64]| {
            let [p, q, r] = [x[0], x[1], x[2]];
            let column = |values: Vec<f64>| Column { start: 0, values };
            Ok(Point {
                y: vec![p + 0.1 * q, p * p, 10.0 * (r - q * q), q],
                columns: vec![
                    column(vec![1.0, 2.0 * p, 0.0, 0.0]),
                    column(vec![0.1, 0.0, -20.0 * q, 1.0]),
                    column(vec![0.0, 0.0, 10.0, 0.0]),
                ],
                detail: (),
                constraints: Vec::new(),
                idle: Vec::new(),
            })
        });
        let fit = fit.unwrap();
        assert_eq!(fit.end, End::Converged);
        assert!(fit.iterations <= 20, "{}", fit.iterations);
    }

    #[test]
    fn a_wall_far_away_does_not_make_the_steps_before_it_creep() {
        const WALL_AT: f64 = -30.0;
        let problem = Problem {
            observed: &[-485.0, 0.0, 1.0],
            sigma: &[1.0; 3],
            relative: false,
            max_iterations: 200,
            control: &Control::default(),
            model: &|_| None,
        };
        let unknowns = [0.0, 0.0].map(|value| Unknown {
            value,
            limits: [f64::NEG_INFINITY, f64::INFINITY],
            degenerate: false,
        });
        let fit = problem.minimize(&unknowns, Vec::new(), None, |x: &[f64]| {
            let inside = (WALL_AT - x[0]).max(0.0);
            let column = |values: Vec<f64>| Column { start: 0, values };
            Ok(Point {
                y: vec![x[0], 1000.0 * inside * inside, x[1]],
                columns: vec![
                    column(vec![1.0, -2000.0 * inside, 0.0]),
                    column(vec![0.0, 0.0, 1.0]),
                ],
                detail: (),
                constraints: Vec::new(),
                idle: Vec::new(),
            })
        });
        let fit = fit.unwrap();
        assert_eq!(fit.end, End::Converged);
        assert!((fit.values[0] - WALL_AT).abs() < 0.1, "{:?}", fit.values);
        assert!(fit.iterations <= 30, "{}", fit.iterations);
    }

    /// The data give q - r, and next to nothing about q + r. `reach` is how far a step may go.
    /// Beside them are `intensities` that nothing tells apart.
    fn sum_and_difference(
        sum: f64,
        reach: f64,
        max_iterations: usize,
        intensities: usize,
    ) -> Fit<()> {
        let problem = Problem {
            observed: &[0.0, 1.0, 0.0],
            sigma: &[1.0; 3],
            relative: false,
            max_iterations,
            control: &Control::default(),
            model: &|_| None,
        };
        let unknown = |value, degenerate| Unknown {
            value,
            limits: [f64::NEG_INFINITY, f64::INFINITY],
            degenerate,
        };
        let mut unknowns = vec![unknown(3.0, false), unknown(3.5, false)];
        unknowns.resize(2 + intensities, unknown(0.0, true));
        let mut nearest = 1.0 - 6.5 * sum;
        let fit = problem.minimize(&unknowns, Vec::new(), None, |x: &[f64]| {
            let y = vec![
                10.0 * (x[0] - x[1]),
                sum * (x[0] + x[1]),
                x[2..].iter().sum(),
            ];
            let misfit = (1.0 - y[1]).abs();
            if nearest - misfit > sum * reach {
                return Err(EngineError::Unsupported("too far".into()));
            }
            nearest = nearest.min(misfit);
            let column = |values: Vec<f64>| Column { start: 0, values };
            let mut columns = vec![column(vec![10.0, sum, 0.0]), column(vec![-10.0, sum, 0.0])];
            columns.resize(x.len(), column(vec![0.0, 0.0, 1.0]));
            Ok(Point {
                y,
                columns,
                detail: (),
                constraints: Vec::new(),
                idle: Vec::new(),
            })
        });
        fit.unwrap()
    }

    /// `p` is told from `q` only by a small part of its column, and χ² has a wall towards low `p`.
    #[test]
    fn an_unknown_held_before_a_wall_goes_on_with_the_one_it_moves_with() {
        let observed = [0.0, 1.0, 0.0];
        let problem = Problem {
            observed: &observed,
            sigma: &[1.0; 3],
            relative: false,
            max_iterations: 200,
            control: &Control::default(),
            model: &|_| None,
        };
        let unknowns = [30.0, -30.0].map(|value| Unknown {
            value,
            limits: [f64::NEG_INFINITY, f64::INFINITY],
            degenerate: false,
        });
        let calculated = std::cell::Cell::new(0);
        let fit = problem.minimize(&unknowns, Vec::new(), None, |x: &[f64]| {
            calculated.set(calculated.get() + 1);
            let [p, q] = [x[0], x[1]];
            let wall = 2000.0 * (-p).exp();
            let column = |values: Vec<f64>| Column { start: 0, values };
            Ok(Point {
                y: vec![100.0 * (p + q), p - q, wall],
                columns: vec![
                    column(vec![100.0, 1.0, -wall]),
                    column(vec![100.0, -1.0, 0.0]),
                ],
                detail: (),
                constraints: Vec::new(),
                idle: Vec::new(),
            })
        });
        let fit = fit.unwrap();
        assert_eq!(fit.end, End::Converged);
        assert!(calculated.get() <= 12, "{}", calculated.get());
    }

    /// The same beside two intensities that nothing tells apart.
    #[test]
    fn inseparable_unknowns_do_not_tighten_the_hold_on_another() {
        let observed = [0.0, 1.0, 0.0, 5.0];
        let problem = Problem {
            observed: &observed,
            sigma: &[1.0; 4],
            relative: false,
            max_iterations: 200,
            control: &Control::default(),
            model: &|_| None,
        };
        let unknown = |value, degenerate| Unknown {
            value,
            limits: [f64::NEG_INFINITY, f64::INFINITY],
            degenerate,
        };
        let unknowns = [
            unknown(30.0, false),
            unknown(-30.0, false),
            unknown(1.0, true),
            unknown(1.0, true),
        ];
        let calculated = std::cell::Cell::new(0);
        let fit = problem.minimize(&unknowns, Vec::new(), None, |x: &[f64]| {
            calculated.set(calculated.get() + 1);
            let [p, q] = [x[0], x[1]];
            let wall = 2000.0 * (-p).exp();
            let column = |values: Vec<f64>| Column { start: 0, values };
            Ok(Point {
                y: vec![100.0 * (p + q), p - q, wall, x[2] + x[3]],
                columns: vec![
                    column(vec![100.0, 1.0, -wall]),
                    column(vec![100.0, -1.0, 0.0]),
                    column(vec![0.0, 0.0, 0.0, 1.0]),
                    column(vec![0.0, 0.0, 0.0, 1.0]),
                ],
                detail: (),
                constraints: Vec::new(),
                idle: Vec::new(),
            })
        });
        let fit = fit.unwrap();
        assert_eq!(fit.end, End::Converged);
        assert!(calculated.get() <= 12, "{}", calculated.get());
    }

    #[test]
    fn a_step_does_not_end_on_a_condition_where_the_slope_is_infinite() {
        let observed = [1.0];
        let problem = Problem {
            observed: &observed,
            sigma: &[1.0],
            relative: false,
            max_iterations: 200,
            control: &Control::default(),
            model: &|_| None,
        };
        let variance = Unknown {
            value: 1.0,
            limits: [f64::NEG_INFINITY, f64::INFINITY],
            degenerate: false,
        };
        let calculated = std::cell::Cell::new(0);
        let fit = problem.minimize(&[variance], Vec::new(), None, |x: &[f64]| {
            calculated.set(calculated.get() + 1);
            let width = x[0].max(1.0e-12).sqrt();
            Ok(Point {
                y: vec![10.0 * width],
                columns: vec![Column {
                    start: 0,
                    values: vec![5.0 / width],
                }],
                detail: (),
                constraints: vec![Constraint {
                    offset: 0.0,
                    terms: vec![(0, 1.0)],
                    held: vec![0],
                    broken: String::new(),
                }],
                idle: Vec::new(),
            })
        });
        let fit = fit.unwrap();
        assert_eq!(fit.end, End::Converged);
        // Its esd is 0.02.
        let far = (fit.values[0] - 0.01).abs();
        assert!(far < 0.02 * DISTANCE, "{:?}", fit.values);
        assert!(calculated.get() <= 6, "{}", calculated.get());
    }

    #[test]
    fn a_step_that_was_taken_raises_a_hold_to_the_curvature_it_met() {
        let quadratic = Quadratic {
            matrix: vec![1.0].into(),
            gradient: vec![1.0],
            ridge: vec![0.0],
            room: vec![[f64::NEG_INFINITY, f64::INFINITY]],
            rows: Vec::new(),
        };
        let along = |curvature: f64| Bend {
            step: vec![0.1],
            change: vec![0.1 * curvature],
        };
        let mut stiff = Stiff::none(1);
        assert!(stiff.hold(&[0], &along(8.0), &quadratic));
        stiff.follow(&[0], &along(60.0), &quadratic);
        assert!(
            (stiff.beyond[0] - 60.0).abs() < 1.0e-9,
            "{:?}",
            stiff.beyond
        );
    }

    /// Unknowns in a chain, each with 0.4 of the next.
    fn chain(n: usize) -> Quadratic {
        let entry = |k: usize| match (k / n).abs_diff(k % n) {
            0 => 1.0,
            1 => 0.4,
            _ => 0.0,
        };
        Quadratic {
            matrix: (0..n * n).map(entry).collect::<Vec<_>>().into(),
            gradient: vec![0.0; n],
            ridge: vec![0.0; n],
            room: vec![[f64::NEG_INFINITY, f64::INFINITY]; n],
            rows: Vec::new(),
        }
    }

    #[test]
    fn a_form_is_factored_once_however_many_unknowns_ask() {
        let work = |n: usize| {
            let quadratic = chain(n);
            let order: Vec<usize> = (0..n).collect();
            let mut stiff = Stiff::none(n);
            stiff.beyond = vec![1.0; n];
            let step = Bend {
                step: vec![0.1; n],
                change: vec![0.5; n],
            };
            factored(|| stiff.follow(&order, &step, &quadratic))
        };
        assert_eq!([2, 40].map(work), [1, 1]);
    }

    #[test]
    fn a_changed_form_has_another_factor() {
        let mut form = chain(3).matrix;
        let before = form.left(0);
        form[4] += 1.0;
        let fresh = Form::from(form.to_vec());
        assert!(form.left(0) > before);
        assert_eq!(form.left(0), fresh.left(0));
    }

    #[test]
    fn an_unknown_that_would_pass_a_barrier_does_not_hold_up_the_others() {
        let observed = [0.0, 0.0, 0.0, 1.0];
        let problem = Problem {
            observed: &observed,
            sigma: &[1.0; 4],
            relative: false,
            max_iterations: 200,
            control: &Control::default(),
            model: &|_| None,
        };
        let unknowns = [5.0, -1.2, 1.0].map(|value| Unknown {
            value,
            limits: [f64::NEG_INFINITY, f64::INFINITY],
            degenerate: false,
        });
        let calculated = std::cell::Cell::new(0);
        let fit = problem.minimize(&unknowns, Vec::new(), None, |x: &[f64]| {
            calculated.set(calculated.get() + 1);
            let [p, q, r] = [x[0], x[1], x[2]];
            let from = (p - 0.5) / 0.4;
            let barrier = 60.0 * (-from * from).exp();
            let column = |values: Vec<f64>| Column { start: 0, values };
            Ok(Point {
                y: vec![p + 0.1 * q, barrier, 10.0 * (r - q * q), q],
                columns: vec![
                    column(vec![1.0, -2.0 * from / 0.4 * barrier, 0.0, 0.0]),
                    column(vec![0.1, 0.0, -20.0 * q, 1.0]),
                    column(vec![0.0, 0.0, 10.0, 0.0]),
                ],
                detail: (),
                constraints: Vec::new(),
                idle: Vec::new(),
            })
        });
        let fit = fit.unwrap();
        assert_eq!(fit.end, End::Converged);
        assert!(calculated.get() <= 45, "{}", calculated.get());
    }

    #[test]
    fn one_of_two_that_cannot_be_told_apart_is_held() {
        let fit = sum_and_difference(0.0, 1.0, 100, 0);
        assert_eq!(fit.end, End::Converged);
        let [own] = &fit.loose[..] else {
            panic!("{:?}", fit.loose)
        };
        assert_eq!(own.apart_from, [1 - own.unknown]);
        assert_eq!(fit.active, [1 - own.unknown]);
        assert!((fit.values[0] - fit.values[1]).abs() < 1.0e-9);
        // Without an iteration left there is nothing to go on with.
        let fit = sum_and_difference(0.0, 1.0, 0, 0);
        assert_eq!(fit.end, End::Undetermined(vec![0, 1]));
    }

    #[test]
    fn unknowns_that_run_away_for_nothing_go_back_and_one_is_held() {
        let fit = sum_and_difference(1.0e-4, 1.0, 100, 0);
        assert_eq!(fit.end, End::Converged);
        let [own] = &fit.loose[..] else {
            panic!("{:?}", fit.loose)
        };
        assert_eq!(own.apart_from, [1 - own.unknown]);
        assert!((3.0..=3.5).contains(&fit.values[own.unknown]));
        assert!(fit.iterations < 30, "{}", fit.iterations);
        // Where a step may go as far as it wants, the data have the last word.
        let fit = sum_and_difference(1.0e-4, f64::INFINITY, 100, 0);
        assert_eq!((fit.end, fit.loose), (End::Converged, Vec::new()));
        assert!((fit.values[0] - 5000.0).abs() < 1.0);
    }

    fn along_a_bent_valley(
        start: [f64; 2],
        known: Option<&Curvature>,
        mut told: impl FnMut(),
    ) -> Fit<()> {
        let problem = Problem {
            observed: &[0.0, 1.0, -2.0],
            sigma: &[1.0; 3],
            relative: false,
            max_iterations: 200,
            control: &Control::default(),
            model: &|_| None,
        };
        let unknowns = start.map(|value| Unknown {
            value,
            limits: [f64::NEG_INFINITY, f64::INFINITY],
            degenerate: false,
        });
        let fit = problem.minimize(&unknowns, Vec::new(), known, |x: &[f64]| {
            told();
            let [q, r] = [x[0], x[1]];
            let column = |values: [f64; 3]| Column {
                start: 0,
                values: values.to_vec(),
            };
            Ok(Point {
                y: vec![10.0 * (r - q * q), q, 0.6 * q * q],
                columns: vec![column([-20.0 * q, 1.0, 1.2 * q]), column([10.0, 0.0, 0.0])],
                detail: (),
                constraints: Vec::new(),
                idle: Vec::new(),
            })
        });
        fit.unwrap()
    }

    #[test]
    fn a_fit_from_where_one_ended_starts_with_what_that_measured() {
        let first = along_a_bent_valley([-1.2, 1.0], None, || ());
        assert_eq!(first.end, End::Converged);
        let beside = [first.values[0] + 0.02, first.values[1]];
        let trials = |known: Option<&Curvature>| {
            let mut count = 0;
            let fit = along_a_bent_valley(beside, known, || count += 1);
            assert_eq!(fit.end, End::Converged);
            assert!((fit.values[0] - first.values[0]).abs() < 1.0e-3);
            count
        };
        let [without, with] = [None, Some(&first.curvature)].map(trials);
        assert!(with < without, "{with} {without}");
        assert!(with > 2, "it must measure for itself: {with}");
    }

    /// Steps that may go no farther than a small part of what is left.
    #[test]
    fn a_fit_that_creeps_within_a_twentieth_of_an_esd_has_converged() {
        // Of the sum of both, in esds.
        let end = |start: f64| {
            let sum = (1.0 - start) / 6.5;
            let fit = sum_and_difference(sum, 1.0e-3 / sum, 100, 0);
            let left = 1.0 - sum * (fit.values[0] + fit.values[1]);
            (fit.end, fit.iterations, left)
        };
        let (found, iterations, left) = end(0.045);
        assert_eq!(found, End::Converged);
        assert!(iterations <= CREEPING + 5, "{iterations}");
        assert!(left < 0.045, "{left}");
        let (found, _, left) = end(0.08);
        assert_eq!(found, End::Converged);
        assert!(left < BLURRED, "{left}");
        let (found, _, left) = end(0.3);
        assert_eq!(found, End::Iterations);
        assert!(left > BLURRED, "{left}");
    }

    /// Pairs that slide along valleys like that of `sum_and_difference`.
    #[test]
    fn a_fit_factors_no_more_often_for_more_unknowns_that_creep() {
        let work = |pairs: usize| {
            let observed = [0.0, 1.0].repeat(pairs);
            let problem = Problem {
                observed: &observed,
                sigma: &vec![1.0; 2 * pairs],
                relative: false,
                max_iterations: 200,
                control: &Control::default(),
                model: &|_| None,
            };
            let unknown = |value| Unknown {
                value,
                limits: [f64::NEG_INFINITY, f64::INFINITY],
                degenerate: false,
            };
            let unknowns = [3.0, 3.5].map(unknown).repeat(pairs);
            let mut nearest = 1.0 - 6.5e-2;
            let mut iterations = 0;
            let count = factored(|| {
                let fit = problem.minimize(&unknowns, Vec::new(), None, |x: &[f64]| {
                    let row = |p: &[f64]| [10.0 * (p[0] - p[1]), 1.0e-2 * (p[0] + p[1])];
                    let y: Vec<f64> = x.chunks(2).flat_map(row).collect();
                    let misfit = (1.0 - y[1]).abs();
                    if nearest - misfit > 1.0e-2 {
                        return Err(EngineError::Unsupported("too far".into()));
                    }
                    nearest = nearest.min(misfit);
                    let column = |i: usize| Column {
                        start: i - i % 2,
                        values: vec![[10.0, -10.0][i % 2], 1.0e-2],
                    };
                    Ok(Point {
                        y,
                        columns: (0..x.len()).map(column).collect(),
                        detail: (),
                        constraints: Vec::new(),
                        idle: Vec::new(),
                    })
                });
                iterations = fit.unwrap().iterations;
            });
            (iterations, count)
        };
        assert_eq!(work(1), work(20));
    }

    #[test]
    fn unknowns_that_slide_along_a_valley_within_their_esd_are_not_held() {
        // An esd of 50, and of 0.1 for each by itself.
        for intensities in [0, 2] {
            let fit = sum_and_difference(1.0e-2, 1.0, 200, intensities);
            assert_eq!((fit.end, fit.loose), (End::Converged, Vec::new()));
            assert!((fit.values[0] - 50.0).abs() < 1.0);
        }
    }

    /// A line that fades as its width grows without end: with `height` below one uncertainty the
    /// data do not say that it is there or not.
    #[test]
    fn an_unknown_that_went_far_for_nothing_goes_back_to_its_start() {
        let fit = |height: f64| {
            let problem = Problem {
                observed: &[0.0, 1.0],
                sigma: &[1.0; 2],
                relative: false,
                max_iterations: 50,
                control: &Control::default(),
                model: &|_| None,
            };
            let unknowns = [2.0, 0.0].map(|value| Unknown {
                value,
                limits: [f64::NEG_INFINITY, f64::INFINITY],
                degenerate: false,
            });
            let fit = problem.minimize(&unknowns, Vec::new(), None, |x: &[f64]| {
                let line = height * (2.0 - x[0]).exp();
                Ok(Point {
                    y: vec![line, x[1]],
                    columns: vec![
                        Column {
                            start: 0,
                            values: vec![-line, 0.0],
                        },
                        Column {
                            start: 0,
                            values: vec![0.0, 1.0],
                        },
                    ],
                    detail: (),
                    constraints: Vec::new(),
                    idle: Vec::new(),
                })
            });
            fit.unwrap()
        };
        let held = fit(0.9);
        assert_eq!(held.end, End::Converged);
        assert_eq!(held.loose.len(), 1);
        assert_eq!((held.loose[0].unknown, held.values[0]), (0, 2.0));
        assert!((held.values[1] - 1.0).abs() < 1.0e-3);
        // That it is wide the data say, but not how wide.
        let wide = fit(3.0);
        assert_eq!((wide.end, wide.loose.len()), (End::Converged, 1));
        assert!(wide.values[0] > 8.0);
    }

    /// The first unknown lowers χ² by `gain` in all, in part close to its lower end, where the
    /// slope is steep: a limit of its own or a condition.
    #[test]
    fn an_unknown_that_rests_where_it_gained_nothing_goes_back_to_its_start() {
        let fit = |start: f64, gain: f64, own: bool| {
            let problem = Problem {
                observed: &[0.0, 1.0, 0.0],
                sigma: &[1.0; 3],
                relative: false,
                max_iterations: 50,
                control: &Control::default(),
                model: &|_| None,
            };
            let unknowns = [(start, if own { 0.0 } else { -9.0 }), (0.0, -9.0)];
            let unknowns = unknowns.map(|(value, low)| Unknown {
                value,
                limits: [low, f64::INFINITY],
                degenerate: false,
            });
            let fit = problem.minimize(&unknowns, Vec::new(), None, |x: &[f64]| {
                // Half of the gain close to the lower end, the other half on the way.
                let drop = (-1.0e3 * x[0]).exp();
                let first = 1.0 + gain / 4.0 * (x[0] - drop);
                let slope = gain / 4.0 * (1.0 + 1.0e3 * drop);
                // Steep at the start only.
                let off = (x[0] - 1.0) / 0.02;
                let bump = 4.0 * (-off * off).exp();
                let column = |values| Column { start: 0, values };
                Ok(Point {
                    y: vec![first, x[1], bump * (x[0] - 1.0)],
                    columns: vec![
                        column(vec![slope, 0.0, bump * (1.0 - 2.0 * off * off)]),
                        column(vec![0.0, 1.0, 0.0]),
                    ],
                    detail: (),
                    constraints: match own {
                        true => Vec::new(),
                        false => vec![Constraint {
                            offset: 0.0,
                            terms: vec![(0, 1.0)],
                            held: vec![0],
                            broken: String::new(),
                        }],
                    },
                    idle: Vec::new(),
                })
            });
            fit.unwrap()
        };
        for own in [true, false] {
            let held = fit(1.0, 0.8, own);
            assert_eq!((held.end, held.loose.len()), (End::Converged, 1), "{own}");
            assert_eq!(held.values[0], 1.0);
            let there = fit(0.0, 0.8, own);
            assert_eq!((there.end, there.loose.len()), (End::Converged, 1), "{own}");
            assert_eq!(there.values[0], 0.0);
            let told = fit(1.0, 3.0, own);
            assert_eq!((told.end, told.loose), (End::Converged, Vec::new()));
            assert!(told.values[0] < 1.0e-12 && told.held.len() == 1);
        }
    }

    /// The first unknown takes a line of `height` away, and there is none beyond. Past the value
    /// at which the line is first below `least` χ² is higher at once, so that the fit stalls there.
    #[test]
    fn what_ran_off_for_nothing_is_held_also_where_the_fit_stalls() {
        let free = |value: f64| Unknown {
            value,
            limits: [f64::NEG_INFINITY, f64::INFINITY],
            degenerate: false,
        };
        for (height, least) in [(9.0, 0.0), (0.9, 0.0), (0.9, 0.04)] {
            let problem = Problem {
                observed: &[0.0, 1.0, 0.0],
                sigma: &[1.0; 3],
                relative: false,
                max_iterations: 200,
                control: &Control::default(),
                model: &|_| None,
            };
            let mut last = f64::INFINITY;
            let mut fit = |start: [f64; 2], loose| {
                let fit = problem.minimize(&start.map(free), loose, None, |x: &[f64]| {
                    let line = height * (2.0 - x[0]).exp();
                    if line < least {
                        last = last.min(x[0]);
                    }
                    let beyond = if x[0] > last { 2.0 } else { 0.0 };
                    let column = |values| Column { start: 0, values };
                    Ok(Point {
                        y: vec![line, x[1], beyond],
                        columns: vec![column(vec![-line, 0.0, 0.0]), column(vec![0.0, 1.0, 0.0])],
                        detail: (),
                        constraints: Vec::new(),
                        idle: Vec::new(),
                    })
                });
                fit.unwrap()
            };
            let first = fit([2.0, 0.0], Vec::new());
            assert_eq!(first.end, End::Converged, "{height} {least}");
            assert_eq!(first.loose.len(), 1, "{height} {least}");
            assert_eq!(first.values[0] == 2.0, height < 1.0, "{height} {least}");
            // One that starts where this one ended cannot tell how far it went.
            let next = fit([first.values[0], first.values[1]], first.loose.clone());
            assert_eq!(next.loose, first.loose, "{height} {least}");
            assert_eq!(next.values[0], first.values[0], "{height} {least}");
        }
    }

    /// The model of the test above, that counts what it is asked for.
    struct Line {
        points: usize,
        alone: usize,
    }

    struct Counted<'a>(&'a mut Line);

    impl Calculated<()> for Counted<'_> {
        fn point(&mut self, x: &[f64]) -> Result<Point<()>, EngineError> {
            self.0.points += 1;
            let line = 9.0 * (2.0 - x[0]).exp();
            let column = |values| Column { start: 0, values };
            Ok(Point {
                y: vec![line, x[1]],
                columns: vec![column(vec![-line, 0.0]), column(vec![0.0, 1.0])],
                detail: (),
                constraints: Vec::new(),
                idle: Vec::new(),
            })
        }

        fn y(&mut self, x: &[f64]) -> Result<Vec<f64>, EngineError> {
            self.0.alone += 1;
            Ok(vec![9.0 * (2.0 - x[0]).exp(), x[1]])
        }
    }

    #[test]
    fn what_a_value_costs_is_asked_for_without_slopes() {
        let problem = Problem {
            observed: &[0.0, 1.0],
            sigma: &[1.0; 2],
            relative: false,
            max_iterations: 200,
            control: &Control::default(),
            model: &|_| None,
        };
        let unknowns = [2.0, 0.0].map(|value| Unknown {
            value,
            limits: [f64::NEG_INFINITY, f64::INFINITY],
            degenerate: false,
        });
        let mut all = 0;
        let whole = problem.minimize(&unknowns, Vec::new(), None, |x: &[f64]| {
            all += 1;
            Counted(&mut Line {
                points: 0,
                alone: 0,
            })
            .point(x)
        });
        let mut line = Line {
            points: 0,
            alone: 0,
        };
        let light = problem.minimize(&unknowns, Vec::new(), None, Counted(&mut line));
        let light = light.unwrap();
        assert_eq!(whole.unwrap().values, light.values);
        assert_eq!((light.end, light.loose.len()), (End::Converged, 1));
        assert!(
            line.alone > 0 && line.points < all,
            "{} {}",
            line.points,
            line.alone
        );
    }

    /// The first unknown runs off past a line that is not there yet, and is put back when the
    /// second has brought it.
    #[test]
    fn a_held_unknown_that_comes_to_matter_is_free_again() {
        let observed = [0.0; 20];
        let problem = Problem {
            observed: &observed,
            sigma: &[1.0; 20],
            relative: false,
            max_iterations: 200,
            control: &Control::default(),
            model: &|_| None,
        };
        let unknowns = [0.0, 1.0].map(|value| Unknown {
            value,
            limits: [0.0, f64::INFINITY],
            degenerate: false,
        });
        let fit = problem.minimize(&unknowns, Vec::new(), None, |x: &[f64]| {
            let fading = 0.5 / (1.0 + x[0]);
            let rise = (60.0 * (x[1] - 0.5)).exp();
            let there = 1.0 / (1.0 + rise);
            let off = (x[0] - 2.0) / 1.5;
            let line = 3.0 * (-0.5 * off * off).exp();
            let mut y = vec![0.0; 20];
            y[..3].copy_from_slice(&[fading, 3.0 * x[1].powi(8), 3.0 - there * line]);
            let columns = vec![
                Column {
                    start: 0,
                    values: vec![-fading / (1.0 + x[0]), 0.0, there * line * off / 1.5],
                },
                Column {
                    start: 1,
                    values: vec![24.0 * x[1].powi(7), 60.0 * there * there * rise * line],
                },
            ];
            Ok(Point {
                y,
                columns,
                detail: (),
                constraints: Vec::new(),
                idle: Vec::new(),
            })
        });
        let fit = fit.unwrap();
        assert_eq!((fit.end, fit.loose), (End::Converged, Vec::new()));
        assert!((fit.values[0] - 2.0).abs() < 0.3, "{:?}", fit.values);
    }

    #[test]
    fn a_step_that_overshoots_is_not_repeated() {
        let fit = overshooting(None, 0.0, &[]);
        assert_eq!(fit.end, End::Converged);
        assert!(fit.iterations < 30, "{}", fit.iterations);
        assert!(fit.values[0].abs() < 2.0 * DISTANCE, "{:?}", fit.values);
    }

    /// χ² is p² + (p² + m)² + (0.2 - 0.1 p)² both with q at its limit 1 and on the row
    /// q = 1 + 0.1 p.
    #[test]
    fn an_overshoot_ends_with_a_limit_or_a_constraint_active() {
        let row = Constraint {
            offset: 1.0,
            terms: vec![(0, 0.1), (1, -1.0)],
            held: vec![0, 1],
            broken: String::new(),
        };
        let at_limit = overshooting(Some([0.1, 1.0]), 1.0, &[]);
        let on_row = overshooting(Some([0.0, 1.0]), f64::INFINITY, &[row]);
        assert_eq!(at_limit.values[1], 1.0);
        assert_eq!(at_limit.held, [(1, Hold::High)]);
        assert!((on_row.values[1] - 1.0 - 0.1 * on_row.values[0]).abs() < 1.0e-6);
        assert_eq!(on_row.held, [0, 1].map(|i| (i, Hold::Constraint(0))));
        for fit in [at_limit, on_row] {
            assert_eq!(fit.end, End::Converged);
            assert!(fit.iterations < 30, "{}", fit.iterations);
            let p = fit.values[0];
            let slope = p * (1.0 + 2.0 * (p * p + M)) - 0.1 * (0.2 - 0.1 * p);
            assert!(slope.abs() < 4.0 * DISTANCE, "{p}: {slope}");
        }
    }

    /// At p = 0 the curvature of χ² is a tenth of JᵀJ, which then gives a tenth of the distance, or
    /// eleven times JᵀJ, whose steps are then refused.
    #[test]
    fn converged_is_said_within_the_tolerance_of_the_minimum_whatever_the_misfit() {
        let row = Constraint {
            offset: 1.0,
            terms: vec![(0, 0.1), (1, -1.0)],
            held: vec![0, 1],
            broken: String::new(),
        };
        let free = f64::INFINITY;
        for (m, start) in [-0.45, 5.0]
            .into_iter()
            .flat_map(|m| [0.5, 0.05, 0.005].map(|start| (m, start)))
        {
            // `pull` [a, b]: χ² is p² + (p² + m)² + (b - a p)².
            // Of `restraint`, which is on p alone, 1.2 takes the place of 0.2.
            for (name, fit, pull) in [
                ("alone", bent(m, start, None, free, &[]), [0.0, 0.0]),
                (
                    "limit",
                    bent(m, start, Some([0.1, 1.0]), 1.0, &[]),
                    [0.1, 0.2],
                ),
                (
                    "row",
                    bent(m, start, Some([0.0, 1.0]), free, std::slice::from_ref(&row)),
                    [0.1, 0.2],
                ),
                (
                    "restraint",
                    bent(m, start, Some([0.1, 0.0]), free, &[]),
                    [0.1, 1.2],
                ),
            ] {
                let slope =
                    |p: f64| p * (1.0 + 2.0 * (p * p + m)) - pull[0] * (pull[1] - pull[0] * p);
                let (mut low, mut high) = (-0.5, 1.5);
                for _ in 0..60 {
                    let middle = 0.5 * (low + high);
                    match slope(middle) < 0.0 {
                        true => low = middle,
                        false => high = middle,
                    }
                }
                let own = 1.0 + 4.0 * low * low + pull[0] * pull[0];
                let far = (fit.values[0] - low).abs() * own.sqrt();
                assert_eq!(fit.end, End::Converged, "{name}, m {m} from {start}");
                assert!(far <= DISTANCE, "{name}, m {m} from {start}: {far}");
                assert!(
                    fit.iterations <= 8,
                    "{name}, m {m} from {start}: {}",
                    fit.iterations
                );
            }
        }
    }

    /// χ² has a maximum at p = 0, where JᵀJ sees a minimum, and minima at p² = 0.1.
    #[test]
    fn a_maximum_is_not_said_to_have_converged() {
        for start in [4.0e-4, -4.0e-4] {
            let fit = bent(-0.6, start, None, f64::INFINITY, &[]);
            assert_eq!(fit.end, End::Converged);
            let far = (fit.values[0] - 0.1f64.sqrt().copysign(start)).abs() * 1.4f64.sqrt();
            assert!(far <= DISTANCE, "from {start}: {far}");
        }
    }

    /// Two steps in three unknowns, where ½χ² has the second derivative `whole`. Steps that measure
    /// a curvature below zero count with the least one, or not at all if older.
    #[test]
    fn the_steps_taken_tell_the_curvature_within_their_space() {
        let quadratic = Quadratic {
            matrix: vec![1.0, 0.9, 0.0, 0.9, 1.0, 0.2, 0.0, 0.2, 1.0].into(),
            gradient: vec![0.0; 3],
            ridge: vec![0.0; 3],
            room: vec![[f64::NEG_INFINITY, f64::INFINITY]; 3],
            rows: Vec::new(),
        };
        let beyond = |by: f64, s: &[f64]| -> Bend {
            let rows = [[-0.5, -0.4, 0.1], [-0.4, 0.3, 0.0], [0.1, 0.0, 2.0]];
            let change = rows.iter().map(|row| by * dot(row, s)).collect();
            Bend {
                step: s.to_vec(),
                change,
            }
        };
        let [s, t] = [[1.0, -0.2, 0.4], [0.3, 0.5, -1.0]];
        let bent = quadratic.bent(&[beyond(1.0, &s), beyond(1.0, &t)]);
        for [a, b] in [[s, s], [s, t], [t, s], [t, t]] {
            let expected = dot(&a, &quadratic.times(&b)) + dot(&a, &beyond(1.0, &b).change);
            assert!((dot(&a, &bent.times(&b)) - expected).abs() < 1.0e-12);
        }
        let own = dot(&s, &quadratic.times(&s));
        let bent = quadratic.bent(&[beyond(-100.0, &s), beyond(-100.0, &t)]);
        assert!((dot(&s, &bent.times(&s)) - LEAST_CURVATURE * own).abs() < 1.0e-12);
        let slope = quadratic.times(&s);
        let along = dot(&slope, &t) / own;
        let conjugate: Vec<f64> = (t.iter().zip(&s)).map(|(t, s)| t - along * s).collect();
        for (new, old) in bent
            .times(&conjugate)
            .iter()
            .zip(quadratic.times(&conjugate))
        {
            assert!((new - old).abs() < 1.0e-12);
        }
    }

    /// From 0.5 and beyond as many as Gauss-Newton with this damping takes. At 4e-4 the one step
    /// tells the curvature: it is taken, or refused where χ² is 2.2 times as stiff as JᵀJ.
    #[test]
    fn a_fit_without_misfit_takes_no_more_steps_but_the_one_that_measures() {
        for (m, start, expected) in [
            (0.0, 4.0e-4, 1),
            (0.0, 0.5, 3),
            (0.0, 3.0, 5),
            (0.0, 10.0, 7),
            (0.0, -20.0, 8),
            (0.6, 4.0e-4, 0),
        ] {
            let fit = bent(m, start, None, f64::INFINITY, &[]);
            assert_eq!(fit.end, End::Converged);
            assert_eq!(fit.iterations, expected, "m {m} from {start}");
        }
    }

    /// The second evaluation returns the χ² that makes the ratio what is asked for.
    #[test]
    fn a_step_is_taken_by_its_share_of_the_predicted_decrease() {
        for (ratio, taken) in [
            (f64::NAN, false),
            (-1.0, false),
            (0.0, false),
            (0.99 * ACCEPTED, false),
            (1.01 * ACCEPTED, true),
            (0.5, true),
        ] {
            let problem = Problem {
                observed: &[0.0],
                sigma: &[1.0],
                relative: false,
                max_iterations: 1,
                control: &Control::default(),
                model: &|_| None,
            };
            let start = Unknown {
                value: 1.0,
                limits: [f64::NEG_INFINITY, f64::INFINITY],
                degenerate: false,
            };
            let mut asked = Vec::new();
            let _ = problem.minimize(&[start], Vec::new(), None, |x: &[f64]| {
                asked.push(x[0]);
                let step = 1.0 - x[0];
                let predicted = step * (2.0 - step);
                let y = match asked.len() {
                    2 => (1.0 - ratio * predicted).sqrt(),
                    _ => x[0],
                };
                Ok(Point {
                    y: vec![y],
                    columns: vec![Column {
                        start: 0,
                        values: vec![1.0],
                    }],
                    constraints: Vec::new(),
                    idle: Vec::new(),
                    detail: (),
                })
            });
            // One iteration is allowed, so that a step that was taken is the last.
            assert_eq!(asked.len() == 2, taken, "ratio {ratio}: {asked:?}");
            let shorter = asked.get(2).is_none_or(|x| *x > asked[1]);
            assert!(shorter, "ratio {ratio}: {asked:?}");
        }
    }

    #[test]
    fn the_damping_follows_the_ratio() {
        for (ratio, expected) in [
            (ACCEPTED, 2.0),
            (0.25, 1.125),
            (0.5, 1.0),
            (0.75, 0.875),
            (1.0, 0.1),
            (3.0, 0.1),
        ] {
            let mut damping = Damping {
                value: 1.0,
                growth: 16.0,
            };
            damping.follow(ratio);
            assert!((damping.value - expected).abs() < 1.0e-3, "{ratio}");
            damping.raise();
            damping.raise();
            assert!((damping.value - 8.0 * expected).abs() < 1.0e-2, "{ratio}");
        }
    }

    #[test]
    fn a_step_ends_where_its_constraints_meet() {
        // A = [[4, 2], [2, 5]].
        let factor = [vec![2.0, 0.0], vec![1.0, 2.0]];
        let near = |(step, binding): (Vec<f64>, Vec<usize>), x: [f64; 2], rows: &[usize]| {
            let far = step.iter().zip(x).map(|(a, b)| (a - b).abs());
            assert!(far.fold(0.0, f64::max) < 1.0e-9, "{step:?} for {x:?}");
            assert_eq!(binding, rows);
        };
        let gradient = [10.0, 13.0];
        near(constrained(&factor, &gradient, &[]), [1.5, 2.0], &[]);
        // y ≤ 1.
        let low = (vec![(1, -1.0)], 1.0);
        near(
            constrained(&factor, &gradient, std::slice::from_ref(&low)),
            [2.0, 1.0],
            &[0],
        );
        // y ≤ x − 0.95 is the more broken at first, and let go once y ≤ 1 holds.
        let below = (vec![(0, 1.0), (1, -1.0)], -0.95);
        let rows = [low.clone(), below];
        near(constrained(&factor, &gradient, &rows), [2.0, 1.0], &[0]);
        let first = (vec![(0, 1.0), (1, -1.0)], -1.5);
        let both = [low.clone(), first];
        near(constrained(&factor, &gradient, &both), [2.5, 1.0], &[0, 1]);
        // Twice the same, and with its opposite: an equality.
        let opposite = (vec![(1, 1.0)], -1.0);
        let same = [low.clone(), low.clone(), opposite];
        assert_eq!(constrained(&factor, &gradient, &same).1.len(), 1);
        // y ≥ 3 contradicts y ≤ 1: one of them holds.
        let against = [low, (vec![(1, 1.0)], -3.0)];
        let (step, _) = constrained(&factor, &gradient, &against);
        assert!(step[1] < 1.0 + 1.0e-9 || step[1] > 3.0 - 1.0e-9, "{step:?}");
    }
}
