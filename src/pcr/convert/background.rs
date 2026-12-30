//! Any background as the Chebyshev series of the engine.

use std::f64::consts::PI;

use crate::pcr::model::{Background, Param};

pub struct Series {
    pub coefficients: Vec<f64>,
    /// Largest difference from the background over the range, zero when the series is the same
    /// function.
    pub deviation: f64,
    /// Change of the coefficients with each of the moves.
    pub moves: Vec<Vec<f64>>,
}

/// One term by others: Σ factor × term + `constant`.
pub struct Tie {
    pub terms: Vec<(f64, usize)>,
    pub constant: f64,
}

pub enum Term {
    Fixed,
    Free,
    Tied(Tie),
}

impl Series {
    /// As many free terms as there are moves, and the others by them.
    pub fn terms(&self) -> Vec<Term> {
        // Each row is a combination of the moves that changes its own term by one and no other
        // free term.
        let mut rows: Vec<(usize, Vec<f64>)> = Vec::new();
        let subtract = |from: &mut [f64], by: f64, row: &[f64]| {
            from.iter_mut().zip(row).for_each(|(v, r)| *v -= by * r);
        };
        let largest = |row: &[f64]| {
            let sizes = row.iter().map(|v| v.abs()).enumerate();
            sizes.max_by(|a, b| a.1.total_cmp(&b.1))
        };
        for mut row in self.moves.clone() {
            let Some((_, size)) = largest(&row) else {
                continue;
            };
            for (term, other) in &rows {
                let by = row[*term];
                subtract(&mut row, by, other);
            }
            let Some((term, _)) = largest(&row).filter(|(_, left)| *left > SAME * size) else {
                continue;
            };
            let pivot = row[term];
            row.iter_mut().for_each(|v| *v /= pivot);
            for (_, other) in &mut rows {
                let by = other[term];
                subtract(other, by, &row);
            }
            rows.push((term, row));
        }
        let of = |term: usize| {
            if rows.iter().any(|(free, _)| *free == term) {
                return Term::Free;
            }
            let terms: Vec<(f64, usize)> = (rows.iter())
                .filter(|(_, row)| row[term].abs() > SAME)
                .map(|(free, row)| (row[term], *free))
                .collect();
            if terms.is_empty() {
                return Term::Fixed;
            }
            let sum: f64 = terms.iter().map(|(f, i)| f * self.coefficients[*i]).sum();
            Term::Tied(Tie {
                terms,
                constant: self.coefficients[term] - sum,
            })
        };
        (0..self.coefficients.len()).map(of).collect()
    }
}

/// More terms than this follow the noise of a background given by points.
const MOST_TERMS: usize = 24;
/// Accepted deviation, in parts of the largest background.
const CLOSE: f64 = 2.0e-3;
/// With `Nba` = −3 the last three of 12 coefficients belong to 1/T, 1/T² and 1/T³, T in degrees,
/// as measured with the program; the manual says powers.
const POWERS: usize = 9;
const NODES: usize = 2000;
/// Below this the change of a term comes from rounding.
const SAME: f64 = 1.0e-10;

fn chebyshev(coefficients: &[f64], t: f64) -> f64 {
    let (mut now, mut next) = (1.0, t);
    let mut sum = 0.0;
    for c in coefficients {
        sum += c * now;
        (now, next) = (next, 2.0 * t * next - now);
    }
    sum
}

fn values(parameters: &[Param]) -> Vec<f64> {
    (parameters.iter().map(|p| p.item.value.get())).collect()
}

fn power(coefficients: &[f64], t: f64) -> f64 {
    coefficients.iter().rev().fold(0.0, |sum, c| sum * t + c)
}

/// Number of coefficients up to the last that is not both zero and fixed.
fn used(parameters: &[Param]) -> usize {
    let used = |p: &Param| p.item.value.get() != 0.0 || p.item.is_refined();
    parameters.iter().rposition(used).map_or(0, |i| i + 1)
}

type Function = Box<dyn Fn(f64) -> f64>;

impl Background {
    /// The coefficients of the part that becomes a series.
    pub fn smooth(&self) -> &[Param] {
        match self {
            Self::Polynomial(v) => &v[..v.len().min(POWERS)],
            Self::Cosine(v) | Self::Chebyshev(v) => v,
            Self::Debye { polynomial, .. } => polynomial,
            Self::File(_) | Self::Filter(_) | Self::Linear(_) | Self::Spline(_) => &[],
        }
    }

    /// The coefficients of 1/T, 1/T² and 1/T³.
    pub fn inverse(&self) -> &[Param] {
        match self {
            Self::Polynomial(v) => &v[v.len().min(POWERS)..],
            _ => &[],
        }
    }

    /// The amplitudes and distances of the waves in Q.
    pub fn waves(&self) -> Vec<Param> {
        match self {
            Self::Debye {
                amplitudes,
                distances,
                ..
            } => [&amplitudes[..], distances].concat(),
            _ => Vec::new(),
        }
    }

    /// The function of 2θ and, where it is a polynomial, its number of terms. `scan` is the range
    /// of the data the program reads, `half` where the first cosine is −1.
    fn function(
        &self,
        c: Vec<f64>,
        origin: f64,
        half: f64,
        scan: [f64; 2],
    ) -> (Function, Option<usize>) {
        let terms = used(self.smooth());
        match self {
            Self::Cosine(_) => {
                let function = move |x: f64| {
                    let terms = c.iter().enumerate();
                    terms
                        .map(|(k, c)| c * (k as f64 * PI * x / half).cos())
                        .sum()
                };
                (Box::new(function), None)
            }
            Self::Chebyshev(_) => {
                let [low, high] = scan;
                let function = move |x| chebyshev(&c, (2.0 * x - low - high) / (high - low));
                (Box::new(function), Some(terms))
            }
            _ => {
                let function = move |x| power(&c, x / origin - 1.0);
                (Box::new(function), Some(terms))
            }
        }
    }

    /// The lowest value at these places, None for a background by points or a file; `momentum` is
    /// 4π sin θ/λ of a place.
    pub fn lowest(
        &self,
        places: &[f64],
        origin: f64,
        half: f64,
        scan: [f64; 2],
        momentum: impl Fn(f64) -> f64,
    ) -> Option<f64> {
        if self.smooth().is_empty() {
            return None;
        }
        let (smooth, _) = self.function(values(self.smooth()), origin, half, scan);
        let inverse = values(self.inverse());
        let waves = values(&self.waves());
        let (amplitudes, distances) = waves.split_at(waves.len() / 2);
        let waves = (amplitudes.iter().zip(distances)).filter(|(a, r)| **a != 0.0 && **r != 0.0);
        let at = |x: &f64| {
            let inverse: f64 = (1..).zip(&inverse).map(|(n, c)| c / x.powi(n)).sum();
            let wave = |(amplitude, distance): (&f64, &f64)| {
                let phase = momentum(*x) * distance;
                amplitude * phase.sin() / phase
            };
            smooth(*x) + inverse + waves.clone().map(wave).sum::<f64>()
        };
        places.iter().map(at).min_by(f64::total_cmp)
    }

    /// Series over `range` of what is not a term of the engine by itself; each of the `moves` is
    /// a change of the coefficients of the control file.
    pub fn series(
        &self,
        moves: &[Vec<f64>],
        origin: f64,
        half: f64,
        scan: [f64; 2],
        range: [f64; 2],
    ) -> Series {
        let [low, high] = range;
        let angles: Vec<f64> = (0..NODES)
            .map(|i| PI * (i as f64 + 0.5) / NODES as f64)
            .collect();
        let sampled = |c: Vec<f64>| {
            let (function, terms) = self.function(c, origin, half, scan);
            let at = |a: &f64| function(0.5 * (low + high + (high - low) * a.cos()));
            (angles.iter().map(at).collect::<Vec<f64>>(), terms)
        };
        let project = |y: &[f64], k: usize| {
            let terms = angles.iter().zip(y);
            let sum: f64 = terms.map(|(a, y)| y * (k as f64 * a).cos()).sum();
            sum * if k == 0 { 1.0 } else { 2.0 } / NODES as f64
        };
        let expand = |y: &[f64], terms: usize| (0..terms).map(|k| project(y, k)).collect();
        let deviation = |y: &[f64], c: &[f64]| {
            (angles.iter().zip(y))
                .map(|(a, y)| (chebyshev(c, a.cos()) - y).abs())
                .fold(0.0, f64::max)
        };
        let largest = |y: &[f64]| y.iter().fold(0.0, |m: f64, y| m.max(y.abs()));
        let (whole, terms) = sampled(values(self.smooth()));
        let moves: Vec<Vec<f64>> = moves.iter().map(|c| sampled(c.clone()).0).collect();
        let series = |terms: usize| -> Series {
            let coefficients: Vec<f64> = expand(&whole, terms);
            Series {
                deviation: deviation(&whole, &coefficients),
                coefficients,
                moves: moves.iter().map(|y| expand(y, terms)).collect(),
            }
        };
        if let Some(terms) = terms {
            return Series {
                deviation: 0.0,
                ..series(terms.max(1))
            };
        }
        let close = |series: &Series| {
            series.deviation <= CLOSE * largest(&whole)
                && (moves.iter().zip(&series.moves))
                    .all(|(y, c)| deviation(y, c) <= CLOSE * largest(y))
        };
        (1..=MOST_TERMS)
            .map(series)
            .find(close)
            .unwrap_or_else(|| series(MOST_TERMS))
    }
}
