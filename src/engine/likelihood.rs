//! Weights from the calculated pattern, which make least squares the maximum of the likelihood
//! of counts.

use crate::engine::EngineError;

/// Fits, the first with the σ of the data among them.
const CYCLES: usize = 20;
/// The fits have settled when the pattern moves by less than this many σ in all.
const SETTLED: f64 = 1.0e-3;

/// Points that are counts, up to a known factor for each.
#[derive(Clone, Debug)]
pub struct Counts {
    observed: Vec<f64>,
    /// What one count adds to the point.
    unit: Vec<f64>,
}

/// The last of the fits that [`Counts::maximize`] makes.
#[derive(Clone, Debug)]
pub struct Maximum<T> {
    pub fit: T,
    /// For every point, from the calculated pattern.
    pub sigma: Vec<f64>,
    /// 2 Σ (y ln(y/c) - (y - c)) in counts: minus twice the logarithm of the likelihood, over
    /// that of a model that meets every point.
    pub deviance: f64,
    pub settled: bool,
}

impl Counts {
    /// Without σ the points are the counts themselves. With them, σ² / y is what a count adds; a
    /// point with no counts does not tell, and takes it from the nearest that has some.
    pub fn new(observed: &[f64], sigma: Option<&[f64]>) -> Result<Self, EngineError> {
        if let Some(i) = observed.iter().position(|y| *y < 0.0 || !y.is_finite()) {
            return Err(EngineError::Unsupported(format!(
                "point {} is {}, which cannot be a number of counts",
                i + 1,
                observed[i]
            )));
        }
        let Some(sigma) = sigma else {
            return Ok(Self {
                observed: observed.to_vec(),
                unit: vec![1.0; observed.len()],
            });
        };
        let known: Vec<(usize, f64)> = (observed.iter().zip(sigma).enumerate())
            .filter(|(_, (y, sigma))| **y > 0.0 && **sigma > 0.0)
            .map(|(i, (y, sigma))| (i, sigma * sigma / y))
            .collect();
        if known.is_empty() {
            return Err(EngineError::Unsupported("the data have no counts".into()));
        }
        let unit = (0..observed.len()).map(|i| {
            let after = known.partition_point(|(k, _)| *k < i);
            let near = &known[after.saturating_sub(1)..(after + 1).min(known.len())];
            let nearest = near.iter().min_by_key(|(k, _)| k.abs_diff(i));
            nearest.expect("one or two").1
        });
        Ok(Self {
            observed: observed.to_vec(),
            unit: unit.collect(),
        })
    }

    /// The σ of every point if `calculated` is the truth.
    pub fn sigma(&self, calculated: &[f64]) -> Result<Vec<f64>, EngineError> {
        if let Some(i) = calculated.iter().position(|c| c.is_nan() || *c <= 0.0) {
            return Err(EngineError::Unsupported(format!(
                "the calculated pattern is {} at point {}; counts need one above zero",
                calculated[i],
                i + 1
            )));
        }
        let pairs = calculated.iter().zip(&self.unit);
        Ok(pairs.map(|(c, unit)| (c * unit).sqrt()).collect())
    }

    #[must_use]
    pub fn deviance(&self, calculated: &[f64]) -> f64 {
        let points = self.observed.iter().zip(calculated).zip(&self.unit);
        let parts = points.map(|((&y, &c), unit)| {
            let logarithm = if y > 0.0 { y * (y / c).ln() } else { 0.0 };
            (logarithm - (y - c)) / unit
        });
        2.0 * parts.sum::<f64>()
    }

    /// Repeats `fit` as [`following`] does. Where it stops moving, Σ (y - c) ∂c / c = 0 for every
    /// parameter, which is the condition for the maximum of the likelihood. Minimising
    /// Σ (y - c)² / c itself, with σ that follow the pattern within a fit, ends elsewhere.
    pub fn maximize<T>(
        &self,
        start: &[f64],
        fit: impl FnMut(&[f64]) -> Result<(T, Vec<f64>), EngineError>,
    ) -> Result<Maximum<T>, EngineError> {
        let found = following(start, |calculated| self.sigma(calculated), fit)?;
        Ok(Maximum {
            fit: found.fit,
            sigma: found.sigma,
            deviance: self.deviance(&found.calculated),
            settled: found.settled,
        })
    }
}

/// The last of the fits that [`following`] makes.
pub(crate) struct Followed<T> {
    pub fit: T,
    pub calculated: Vec<f64>,
    pub sigma: Vec<f64>,
    pub settled: bool,
}

/// Repeats `fit`, a least-squares fit with the given σ that returns its calculated pattern as
/// well, with the σ that `weigh` gives for the pattern before, until the pattern stops moving.
pub(crate) fn following<T>(
    start: &[f64],
    weigh: impl Fn(&[f64]) -> Result<Vec<f64>, EngineError>,
    mut fit: impl FnMut(&[f64]) -> Result<(T, Vec<f64>), EngineError>,
) -> Result<Followed<T>, EngineError> {
    let (mut last, mut calculated) = fit(start)?;
    let mut sigma = weigh(&calculated)?;
    let mut settled = false;
    for _ in 1..CYCLES {
        let (next, moved) = fit(&sigma)?;
        let steps = moved.iter().zip(&calculated).zip(&sigma);
        let distance: f64 = steps.map(|((a, b), s)| ((a - b) / s).powi(2)).sum();
        (last, calculated) = (next, moved);
        sigma = weigh(&calculated)?;
        if distance.sqrt() < SETTLED {
            settled = true;
            break;
        }
    }
    Ok(Followed {
        fit: last,
        calculated,
        sigma,
        settled,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A peak on a flat background, and the counts one measurement gave.
    fn peak(i: usize) -> f64 {
        (-0.5 * ((i as f64 - 20.0) / 3.0).powi(2)).exp()
    }

    const COUNTS: [f64; 40] = [
        2.0, 1.0, 0.0, 3.0, 1.0, 2.0, 0.0, 1.0, 4.0, 2.0, 1.0, 1.0, 3.0, 2.0, 4.0, 5.0, 9.0, 11.0,
        17.0, 15.0, 19.0, 16.0, 14.0, 12.0, 7.0, 6.0, 2.0, 3.0, 2.0, 0.0, 1.0, 2.0, 2.0, 1.0, 0.0,
        3.0, 1.0, 1.0, 2.0, 1.0,
    ];

    /// Weighted least squares for a height and a background.
    fn line(y: &[f64], sigma: &[f64]) -> Result<([f64; 2], Vec<f64>), EngineError> {
        let mut n = [[0.0; 2]; 2];
        let mut v = [0.0; 2];
        for (i, (y, sigma)) in y.iter().zip(sigma).enumerate() {
            let row = [peak(i), 1.0];
            for a in 0..2 {
                v[a] += row[a] * y / (sigma * sigma);
                for b in 0..2 {
                    n[a][b] += row[a] * row[b] / (sigma * sigma);
                }
            }
        }
        let det = n[0][0] * n[1][1] - n[0][1] * n[1][0];
        let height = (v[0] * n[1][1] - v[1] * n[0][1]) / det;
        let level = (v[1] * n[0][0] - v[0] * n[1][0]) / det;
        let calculated = (0..y.len()).map(|i| height * peak(i) + level).collect();
        Ok(([height, level], calculated))
    }

    #[test]
    fn the_fits_end_at_the_maximum_of_the_likelihood() {
        let counts = Counts::new(&COUNTS, None).unwrap();
        let start: Vec<f64> = COUNTS.iter().map(|y| y.max(1.0).sqrt()).collect();
        let found = counts
            .maximize(&start, |sigma| line(&COUNTS, sigma))
            .unwrap();
        assert!(found.settled);
        let at = |[height, level]: [f64; 2]| {
            let pattern: Vec<f64> = (0..40).map(|i| height * peak(i) + level).collect();
            counts.deviance(&pattern)
        };
        assert!((at(found.fit) - found.deviance).abs() < 1.0e-12);
        // Newton's method on the likelihood itself.
        let mut exact = [15.0, 2.0];
        for _ in 0..30 {
            let (mut g, mut h) = ([0.0; 2], [[0.0; 2]; 2]);
            for (i, y) in COUNTS.iter().enumerate() {
                let row = [peak(i), 1.0];
                let c = exact[0] * row[0] + exact[1];
                for a in 0..2 {
                    g[a] += row[a] * (y / c - 1.0);
                    for b in 0..2 {
                        h[a][b] += row[a] * row[b] * y / (c * c);
                    }
                }
            }
            let det = h[0][0] * h[1][1] - h[0][1] * h[1][0];
            exact[0] += (g[0] * h[1][1] - g[1] * h[0][1]) / det;
            exact[1] += (g[1] * h[0][0] - g[0] * h[1][0]) / det;
        }
        for (own, exact) in found.fit.iter().zip(exact) {
            assert!((own - exact).abs() < 1.0e-3, "{own} {exact}");
        }
        for step in [[0.1, 0.0], [-0.1, 0.0], [0.0, 0.03], [0.0, -0.03]] {
            assert!(at([exact[0] + step[0], exact[1] + step[1]]) > found.deviance);
        }
        // The total is kept, which σ from the observed counts do not do.
        let total: f64 = COUNTS.iter().sum();
        let sum =
            |[height, level]: [f64; 2]| (0..40).map(|i| height * peak(i) + level).sum::<f64>();
        assert!((sum(found.fit) / total - 1.0).abs() < 1.0e-6);
        assert!((sum(line(&COUNTS, &start).unwrap().0) / total - 1.0).abs() > 0.02);
    }

    #[test]
    fn a_scale_alone_is_the_ratio_of_the_sums() {
        let counts = Counts::new(&COUNTS, None).unwrap();
        let shape: Vec<f64> = (0..40).map(|i| peak(i) + 0.1).collect();
        let fit = |sigma: &[f64]| {
            let (mut a, mut b) = (0.0, 0.0);
            for ((y, p), sigma) in COUNTS.iter().zip(&shape).zip(sigma) {
                a += y * p / (sigma * sigma);
                b += p * p / (sigma * sigma);
            }
            Ok((a / b, shape.iter().map(|p| a / b * p).collect()))
        };
        let found = counts.maximize(&[1.0; 40], fit).unwrap();
        let expected = COUNTS.iter().sum::<f64>() / shape.iter().sum::<f64>();
        assert!((found.fit / expected - 1.0).abs() < 1.0e-12);
    }

    #[test]
    fn normalised_counts_give_the_same_maximum() {
        // Every point counted for its own time.
        let time = |i: usize| 1.0 + 0.5 * (i % 3) as f64;
        let y: Vec<f64> = COUNTS
            .iter()
            .enumerate()
            .map(|(i, y)| y / time(i))
            .collect();
        let sigma: Vec<f64> = (COUNTS.iter().enumerate())
            .map(|(i, y)| y.max(1.0).sqrt() / time(i))
            .collect();
        let counts = Counts::new(&y, Some(&sigma)).unwrap();
        for (i, count) in COUNTS.iter().enumerate() {
            if *count > 0.0 {
                assert!((counts.unit[i] * time(i) - 1.0).abs() < 1.0e-12);
            }
        }
        // Points 2 and 6 have no counts and take the unit of the ones before them.
        assert_eq!(counts.unit[2], counts.unit[1]);
        assert_eq!(counts.unit[6], counts.unit[5]);
        let calculated: Vec<f64> = (0..40).map(|i| (12.0 * peak(i) + 2.0) / time(i)).collect();
        let own = counts.sigma(&calculated).unwrap();
        for i in (0..40).filter(|i| COUNTS[*i] > 0.0) {
            let expected = (12.0 * peak(i) + 2.0).sqrt() / time(i);
            assert!((own[i] / expected - 1.0).abs() < 1.0e-12);
        }
    }

    #[test]
    fn patterns_that_are_not_counts_are_refused() {
        assert!(Counts::new(&[1.0, -0.5], None).is_err());
        assert!(Counts::new(&[0.0, 0.0], Some(&[1.0, 1.0])).is_err());
        let counts = Counts::new(&[1.0, 0.0], None).unwrap();
        assert!(counts.sigma(&[1.0, 0.0]).is_err());
        assert!(counts.sigma(&[1.0, 0.3]).is_ok());
        // An empty point counts with its calculated value.
        assert_eq!(counts.deviance(&[1.0, 0.3]), 0.6);
    }

    #[test]
    fn fits_that_do_not_settle_say_so() {
        let counts = Counts::new(&[1.0], None).unwrap();
        let mut turn = 1.0;
        let found = counts.maximize(&[1.0], |_| {
            turn = 3.0 - turn;
            Ok(((), vec![turn]))
        });
        assert!(!found.unwrap().settled);
    }
}
