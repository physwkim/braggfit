//! Weighted least squares with analytic derivatives and box limits.

use crate::EngineError;
use crate::model::Cancel;
use crate::pattern::Column;

/// Largest distance to the minimum, in standard uncertainties, accepted as converged.
const DISTANCE: f64 = 1.0e-3;
/// Pivot of the normalized normal matrix below which a parameter is not determined; the
/// pivot is 1 - R², R being its multiple correlation with the parameters before it.
const PIVOT: f64 = 1.0e-10;
/// Added to the normalized diagonal of degenerate unknowns: an exactly shared contribution
/// is then divided evenly and the others are unaffected.
const RIDGE: f64 = 1.0e-9;
const FIRST_DAMPING: f64 = 1.0e-3;
const LARGEST_DAMPING: f64 = 1.0e12;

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
}

impl Constraint {
    fn slack(&self, values: &[f64]) -> f64 {
        self.offset + self.terms.iter().map(|&(i, c)| c * values[i]).sum::<f64>()
    }
}

pub(crate) struct Point<T> {
    pub y: Vec<f64>,
    pub columns: Vec<Column>,
    pub detail: T,
}

#[derive(Clone, Debug, PartialEq)]
pub(crate) enum End {
    Converged,
    Iterations,
    /// No step lowers χ² although the predicted minimum is this many uncertainties away.
    Stalled(f64),
    Undetermined(Vec<usize>),
    Cancelled,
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
    /// Unknowns held by a constraint.
    pub held: Vec<usize>,
}

/// Minimum of ½ sᵀAs - gᵀs under the constraints, in normalized unknowns.
struct Step {
    step: Vec<f64>,
    /// Twice the decrease of the quadratic form: gᵀA⁻¹g without constraints.
    gain: f64,
    /// Constraints with a positive multiplier.
    binding: Vec<usize>,
}

pub(crate) struct Problem<'a> {
    pub observed: &'a [f64],
    pub sigma: &'a [f64],
    /// The σ are relative: uncertainties scale with the reduced χ².
    pub relative: bool,
    pub max_iterations: usize,
    pub cancel: &'a Cancel,
}

struct Normal {
    chi2: f64,
    matrix: Vec<f64>,
    gradient: Vec<f64>,
}

impl Problem<'_> {
    fn chi2(&self, y: &[f64]) -> f64 {
        self.observed
            .iter()
            .zip(y)
            .zip(self.sigma)
            .map(|((o, c), s)| ((o - c) / s).powi(2))
            .sum()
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
        let rows = crate::pattern::execution().map_ordered(n, 8, |i| {
            (0..=i)
                .map(|j| overlap(&weighted[i], &weighted[j]))
                .collect::<Vec<f64>>()
        });
        let mut matrix = vec![0.0; n * n];
        for (i, row) in rows.into_iter().enumerate() {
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

    /// Levenberg-Marquardt: Marquardt, J. SIAM 11 (1963) 431. Limits are kept by dropping
    /// an unknown from the step while its gradient points out of the box.
    /// The constraints must not share an unknown with a finite limit.
    pub fn minimize<T: Sync>(
        &self,
        unknowns: &[Unknown],
        constraints: &[Constraint],
        mut evaluate: impl FnMut(&[f64]) -> Result<Point<T>, EngineError>,
    ) -> Result<Fit<T>, EngineError> {
        let mut values: Vec<f64> = unknowns.iter().map(|u| u.value).collect();
        let mut point = evaluate(&values)?;
        let mut damping = FIRST_DAMPING;
        let freedom = self.observed.len().saturating_sub(unknowns.len()).max(1) as f64;
        let total = self.chi2(&vec![0.0; self.observed.len()]);
        let mut iterations = 0;
        loop {
            let normal = self.normal(&point);
            let n = unknowns.len();
            let mut active: Vec<usize> = (0..n)
                .filter(|&i| {
                    let [low, high] = unknowns[i].limits;
                    let gradient = normal.gradient[i];
                    !(values[i] <= low && gradient <= 0.0 || values[i] >= high && gradient >= 0.0)
                })
                .collect();
            let diagonal = |i: usize| normal.matrix[i * n + i];
            let flat: Vec<usize> = active
                .iter()
                .copied()
                .filter(|&i| diagonal(i) <= 0.0)
                .collect();
            active.retain(|&i| diagonal(i) > 0.0);
            // Degenerate unknowns first, so that the pivots of the others are what the data
            // say about them once every intensity is free.
            active.sort_by_key(|&i| (!unknowns[i].degenerate, i));
            let scale: Vec<f64> = active.iter().map(|&i| diagonal(i).sqrt()).collect();
            let gradient: Vec<f64> = active
                .iter()
                .zip(&scale)
                .map(|(&i, s)| normal.gradient[i] / s)
                .collect();
            let matrix = |damping: f64| {
                let m = active.len();
                let mut matrix = vec![0.0; m * m];
                for (a, &i) in active.iter().enumerate() {
                    for (b, &j) in active.iter().enumerate() {
                        matrix[a * m + b] = normal.matrix[i * n + j] / (scale[a] * scale[b]);
                    }
                    let ridge = if unknowns[i].degenerate { RIDGE } else { 0.0 };
                    matrix[a * m + a] = 1.0 + ridge + damping;
                }
                matrix
            };
            // Rows of the constraints in the normalized active unknowns, and their slack.
            let rows: Vec<(Vec<f64>, f64)> = constraints
                .iter()
                .map(|constraint| {
                    let mut row = vec![0.0; active.len()];
                    for &(i, c) in &constraint.terms {
                        if let Some(a) = active.iter().position(|&k| k == i) {
                            row[a] += c / scale[a];
                        }
                    }
                    (row, constraint.slack(&values))
                })
                .collect();
            let finish = |end: End, covariance: Vec<f64>, binding: &[usize], values, point| {
                let mut held: Vec<usize> = binding
                    .iter()
                    .flat_map(|&k| constraints[k].terms.iter().map(|t| t.0))
                    .collect();
                held.sort_unstable();
                held.dedup();
                Fit {
                    values,
                    point,
                    iterations,
                    end,
                    covariance,
                    active: active.clone(),
                    held,
                }
            };
            let factor = cholesky(matrix(0.0), active.len());
            let mut undetermined: Vec<usize> = flat
                .into_iter()
                .filter(|&i| !unknowns[i].degenerate)
                .collect();
            if let Err(row) = factor {
                undetermined.push(active[row]);
            }
            let newton = factor
                .as_ref()
                .ok()
                .map(|factor| constrained(factor, &gradient, &rows));
            let distance = newton.as_ref().map_or(f64::INFINITY, |n| n.gain.max(0.0));
            let binding = newton.map_or_else(Vec::new, |n| n.binding);
            let unit = if self.relative {
                normal.chi2 / freedom
            } else {
                1.0
            };
            // gᵀ A⁻¹ g is the squared distance to the minimum of the local quadratic form in
            // units of σ, and bounds the shift/σ of every single unknown. The second term is
            // the rounding error of χ² itself.
            if distance <= DISTANCE * DISTANCE * unit + 1.0e-14 * total {
                let covariance = factor.map_or_else(
                    |_| Vec::new(),
                    |factor| {
                        let m = active.len();
                        let mut inverse = inverse(&factor, m);
                        for &k in &binding {
                            condition(&mut inverse, &rows[k].0);
                        }
                        for a in 0..m {
                            for b in 0..m {
                                inverse[a * m + b] /= scale[a] * scale[b];
                            }
                        }
                        inverse
                    },
                );
                let end = match undetermined.is_empty() {
                    true => End::Converged,
                    false => End::Undetermined(undetermined),
                };
                return Ok(finish(end, covariance, &binding, values, point));
            }
            if self.cancel.0.is_requested() {
                return Ok(finish(End::Cancelled, Vec::new(), &[], values, point));
            }
            if iterations == self.max_iterations {
                let end = match undetermined.is_empty() {
                    true => End::Iterations,
                    false => End::Undetermined(undetermined),
                };
                return Ok(finish(end, Vec::new(), &[], values, point));
            }
            let accepted = loop {
                if damping > LARGEST_DAMPING {
                    break None;
                }
                let step = cholesky(matrix(damping), active.len())
                    .map(|factor| constrained(&factor, &gradient, &rows).step)
                    .ok();
                let trial = step.map(|step| {
                    let mut trial = values.clone();
                    for ((&i, s), scale) in active.iter().zip(step).zip(&scale) {
                        let [low, high] = unknowns[i].limits;
                        trial[i] = (trial[i] + s / scale).clamp(low, high);
                    }
                    trial
                });
                // Parameters PhaseSmith cannot evaluate are a rejected step, not an error.
                if let Some(trial) = trial
                    && let Ok(next) = evaluate(&trial)
                    && self.chi2(&next.y) < normal.chi2
                {
                    break Some((trial, next));
                }
                damping *= 10.0;
            };
            let Some((next_values, next)) = accepted else {
                let end = match undetermined.is_empty() {
                    true => End::Stalled((distance / unit).sqrt()),
                    false => End::Undetermined(undetermined),
                };
                return Ok(finish(end, Vec::new(), &[], values, point));
            };
            (values, point) = (next_values, next);
            damping = (damping * 0.1).max(1.0e-12);
            iterations += 1;
        }
    }
}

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
fn cholesky(mut matrix: Vec<f64>, n: usize) -> Result<Vec<f64>, usize> {
    for i in 0..n {
        for j in 0..=i {
            let sum = matrix[i * n + j] - dot(&matrix[i * n..i * n + j], &matrix[j * n..j * n + j]);
            if i > j {
                matrix[i * n + j] = sum / matrix[j * n + j];
            } else if sum > PIVOT {
                matrix[i * n + i] = sum.sqrt();
            } else {
                return Err(i);
            }
        }
    }
    Ok(matrix)
}

fn solve(factor: &[f64], right: &[f64]) -> Vec<f64> {
    let n = right.len();
    let mut x = right.to_vec();
    for i in 0..n {
        x[i] = (x[i] - dot(&factor[i * n..i * n + i], &x[..i])) / factor[i * n + i];
    }
    for i in (0..n).rev() {
        x[i] /= factor[i * n + i];
        let value = x[i];
        for j in 0..i {
            x[j] -= factor[i * n + j] * value;
        }
    }
    x
}

/// Hildreth's dual coordinate ascent, Naval Res. Logist. Q. 4 (1957) 79: multipliers ≥ 0
/// raised one at a time until every constraint holds.
fn constrained(factor: &[f64], gradient: &[f64], rows: &[(Vec<f64>, f64)]) -> Step {
    const SWEEPS: usize = 20_000;
    let mut step = solve(factor, gradient);
    let mut multipliers = vec![0.0; rows.len()];
    let violated = |step: &[f64]| rows.iter().any(|(row, slack)| slack + dot(row, step) < 0.0);
    if violated(&step) {
        let responses: Vec<Vec<f64>> = rows.iter().map(|(row, _)| solve(factor, row)).collect();
        let count = rows.len();
        let dual: Vec<f64> = (0..count * count)
            .map(|k| dot(&rows[k / count].0, &responses[k % count]))
            .collect();
        let free: Vec<f64> = rows.iter().map(|(row, s)| s + dot(row, &step)).collect();
        for _ in 0..SWEEPS {
            let mut change = 0.0f64;
            for k in 0..count {
                let pivot = dual[k * count + k];
                if pivot <= 0.0 {
                    continue;
                }
                let slack = free[k] + dot(&dual[k * count..(k + 1) * count], &multipliers);
                let next = f64::max(0.0, multipliers[k] - slack / pivot);
                // In units of σ of the constrained combination.
                change = change.max((next - multipliers[k]).abs() * pivot.sqrt());
                multipliers[k] = next;
            }
            if change < 1.0e-6 {
                break;
            }
        }
        for (response, multiplier) in responses.iter().zip(&multipliers) {
            for (s, r) in step.iter_mut().zip(response) {
                *s += multiplier * r;
            }
        }
    }
    // With A s = g + Cᵀλ, 2 gᵀs - sᵀAs = gᵀs - λᵀCs.
    let pushed: f64 = rows
        .iter()
        .zip(&multipliers)
        .map(|((row, _), m)| m * dot(row, &step))
        .sum();
    Step {
        gain: dot(gradient, &step) - pushed,
        binding: (0..rows.len()).filter(|&k| multipliers[k] > 0.0).collect(),
        step,
    }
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
    let mut inverse = vec![0.0; n * n];
    for column in 0..n {
        let mut unit = vec![0.0; n];
        unit[column] = 1.0;
        for (row, value) in solve(factor, &unit).into_iter().enumerate() {
            inverse[row * n + column] = value;
        }
    }
    inverse
}
