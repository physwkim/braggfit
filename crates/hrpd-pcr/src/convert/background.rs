//! Any background as the Chebyshev series of the engine.

use std::f64::consts::PI;

use crate::model::{Background, Param};

pub struct Series {
    pub coefficients: Vec<f64>,
    /// Largest difference from the background over the range, zero when the series is the same
    /// function.
    pub deviation: f64,
}

/// More terms than this follow the noise of a background given by points.
const MOST_TERMS: usize = 24;
/// Accepted deviation, in parts of the largest background.
const CLOSE: f64 = 2.0e-3;
/// With `Nba` = −3 the last three of 12 coefficients belong to 1/T, 1/T² and 1/T³, T in degrees,
/// as measured with the program; the manual says powers.
const POWERS: usize = 9;
const NODES: usize = 2000;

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
    /// Whether any coefficient of the part that becomes a series is refined.
    pub fn is_series_refined(&self) -> bool {
        self.smooth().iter().any(|v| v.item.is_refined())
    }

    fn smooth(&self) -> &[Param] {
        match self {
            Self::Polynomial(v) | Self::Cosine(v) | Self::Chebyshev(v) => v,
            Self::Debye { polynomial, .. } => polynomial,
            Self::File(_) | Self::Filter(_) | Self::Linear(_) | Self::Spline(_) => &[],
        }
    }

    /// The function of 2θ and, where it is a polynomial, its number of terms. `scan` is the range
    /// of the data the program reads.
    fn function(&self, origin: f64, scan: [f64; 2]) -> (Function, Option<usize>) {
        let parameters = self.smooth();
        let c = values(parameters);
        let terms = used(parameters);
        match self {
            Self::Cosine(_) => {
                let function = move |x: f64| {
                    let terms = c.iter().enumerate();
                    terms
                        .map(|(k, c)| c * (k as f64 * x.to_radians()).cos())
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
                let function = move |x| {
                    let (powers, inverse) = c.split_at(c.len().min(POWERS));
                    power(powers, x / origin - 1.0) + power(inverse, 1.0 / x) / x
                };
                (Box::new(function), (terms <= POWERS).then_some(terms))
            }
        }
    }

    /// Series over `range` of what is not a term of the engine by itself.
    pub fn series(&self, origin: f64, scan: [f64; 2], range: [f64; 2]) -> Series {
        let (function, terms) = self.function(origin, scan);
        let [low, high] = range;
        let nodes: Vec<(f64, f64)> = (0..NODES)
            .map(|i| {
                let angle = PI * (i as f64 + 0.5) / NODES as f64;
                let x = 0.5 * (low + high + (high - low) * angle.cos());
                (angle, function(x))
            })
            .collect();
        let project = |k: usize| {
            let sum: f64 = nodes.iter().map(|(a, y)| y * (k as f64 * a).cos()).sum();
            sum * if k == 0 { 1.0 } else { 2.0 } / NODES as f64
        };
        let deviation = |c: &[f64]| {
            (nodes.iter())
                .map(|(a, y)| (chebyshev(c, a.cos()) - y).abs())
                .fold(0.0, f64::max)
        };
        if let Some(terms) = terms {
            return Series {
                coefficients: (0..terms.max(1)).map(project).collect(),
                deviation: 0.0,
            };
        }
        let largest = nodes.iter().fold(0.0, |m: f64, (_, y)| m.max(y.abs()));
        let mut coefficients = Vec::new();
        loop {
            coefficients.push(project(coefficients.len()));
            let deviation = deviation(&coefficients);
            if deviation <= CLOSE * largest || coefficients.len() == MOST_TERMS {
                return Series {
                    coefficients,
                    deviation,
                };
            }
        }
    }
}
