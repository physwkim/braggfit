//! Any background as the Chebyshev series of the engine.

use std::f64::consts::PI;

use crate::model::{Background, Param, Point};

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

fn segment(x: &[f64], at: f64) -> usize {
    x.partition_point(|&v| v <= at).clamp(1, x.len() - 1) - 1
}

/// Second derivatives of the natural cubic spline.
fn curvatures(x: &[f64], y: &[f64]) -> Vec<f64> {
    let n = x.len();
    let (mut upper, mut right) = (vec![0.0; n], vec![0.0; n]);
    for i in 1..n.saturating_sub(1) {
        let (before, after) = (x[i] - x[i - 1], x[i + 1] - x[i]);
        let slope = (y[i + 1] - y[i]) / after - (y[i] - y[i - 1]) / before;
        let pivot = 2.0 * (before + after) - before * upper[i - 1];
        upper[i] = after / pivot;
        right[i] = (6.0 * slope - before * right[i - 1]) / pivot;
    }
    for i in (1..n.saturating_sub(1)).rev() {
        right[i] -= upper[i] * right[i + 1];
    }
    right
}

type Function = Box<dyn Fn(f64) -> f64>;

fn through(points: &[Point], cubic: bool) -> Function {
    let x: Vec<f64> = points.iter().map(|p| p.two_theta.get()).collect();
    let y: Vec<f64> = points.iter().map(|p| p.value.item.value.get()).collect();
    let bend = match cubic {
        true => curvatures(&x, &y),
        false => vec![0.0; x.len()],
    };
    Box::new(move |at| {
        let i = segment(&x, at);
        let width = x[i + 1] - x[i];
        let b = ((at - x[i]) / width).clamp(0.0, 1.0);
        let a = 1.0 - b;
        let cubic = (a * a * a - a) * bend[i] + (b * b * b - b) * bend[i + 1];
        a * y[i] + b * y[i + 1] + cubic * width * width / 6.0
    })
}

impl Background {
    /// Whether any coefficient or height is refined.
    pub fn is_refined(&self) -> bool {
        let any = |values: &[Param]| values.iter().any(|v| v.item.is_refined());
        match self {
            Self::Polynomial(v) | Self::Cosine(v) | Self::Chebyshev(v) | Self::File(v) => any(v),
            Self::Debye {
                polynomial,
                amplitudes,
                distances,
            } => any(polynomial) || any(amplitudes) || any(distances),
            Self::Filter(_) => false,
            Self::Linear(points) | Self::Spline(points) => {
                points.iter().any(|p| p.value.item.is_refined())
            }
        }
    }

    /// The function of 2θ and, where it is a polynomial, its number of terms. `scan` is the range
    /// of the data the program reads.
    fn function(
        &self,
        origin: f64,
        scan: [f64; 2],
        wavelength: f64,
    ) -> Option<(Function, Option<usize>)> {
        let polynomial = |parameters: &[Param]| -> (Function, usize) {
            let c = values(parameters);
            (
                Box::new(move |x| power(&c, x / origin - 1.0)),
                used(parameters),
            )
        };
        Some(match self {
            Self::Polynomial(parameters) => {
                let (function, terms) = polynomial(parameters);
                (function, Some(terms))
            }
            Self::Cosine(parameters) => {
                let c = values(parameters);
                let function = move |x: f64| {
                    let terms = c.iter().enumerate();
                    terms
                        .map(|(k, c)| c * (k as f64 * x.to_radians()).cos())
                        .sum()
                };
                (Box::new(function), None)
            }
            Self::Chebyshev(parameters) => {
                let c = values(parameters);
                let [low, high] = scan;
                let function = move |x| chebyshev(&c, (2.0 * x - low - high) / (high - low));
                (Box::new(function), Some(used(parameters)))
            }
            Self::Debye {
                polynomial: first,
                amplitudes,
                distances,
            } => {
                let (smooth, terms) = polynomial(first);
                let waves: Vec<(f64, f64)> = values(amplitudes)
                    .into_iter()
                    .zip(values(distances))
                    .collect();
                if waves.iter().all(|(amplitude, _)| *amplitude == 0.0) {
                    return Some((smooth, Some(terms)));
                }
                let function = move |x: f64| {
                    let q = 4.0 * PI * (0.5 * x).to_radians().sin() / wavelength;
                    let wave = |&(amplitude, r): &(f64, f64)| match q * r {
                        0.0 => amplitude,
                        u => amplitude * u.sin() / u,
                    };
                    smooth(x) + waves.iter().map(wave).sum::<f64>()
                };
                (Box::new(function), None)
            }
            Self::Linear(points) | Self::Spline(points) => {
                let ordered = |w: &[Point]| w[0].two_theta.get() < w[1].two_theta.get();
                if points.len() < 2 || !points.windows(2).all(ordered) {
                    return None;
                }
                (through(points, matches!(self, Self::Spline(_))), None)
            }
            Self::File(_) | Self::Filter(_) => return None,
        })
    }

    /// Series over `range`, or `None` for a background that is not in the control file.
    pub fn series(
        &self,
        origin: f64,
        scan: [f64; 2],
        range: [f64; 2],
        wavelength: f64,
    ) -> Option<Series> {
        let (function, terms) = self.function(origin, scan, wavelength)?;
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
            return Some(Series {
                coefficients: (0..terms.max(1)).map(project).collect(),
                deviation: 0.0,
            });
        }
        let largest = nodes.iter().fold(0.0, |m: f64, (_, y)| m.max(y.abs()));
        let mut coefficients = Vec::new();
        loop {
            coefficients.push(project(coefficients.len()));
            let deviation = deviation(&coefficients);
            if deviation <= CLOSE * largest || coefficients.len() == MOST_TERMS {
                return Some(Series {
                    coefficients,
                    deviation,
                });
            }
        }
    }
}
