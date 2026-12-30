//! Data as a counter would give them, from the calculated pattern.

use std::sync::Arc;

use crate::engine::{IntensityList, PairDistribution};
use crate::io::Pattern;
use crate::search::Random;
use serde::{Deserialize, Serialize};

use crate::project::{ProjectError, Snapshot};

const MOST_POINTS: f64 = 1.0e6;
/// Above it lnΓ no longer tells one count from the next.
pub(crate) const MOST_COUNTS: f64 = 1.0e12;

/// Points at equal distances, in the unit of the axis.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Steps {
    pub from: f64,
    pub to: f64,
    pub step: f64,
}

#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Simulation {
    /// The same seed gives the same data.
    pub seed: u64,
    /// Expected at the highest point of the pattern; `None` takes the calculated intensities for
    /// counts. The data have the scale of the model either way.
    pub counts: Option<f64>,
    /// `None` for the points of the data.
    pub steps: Option<Steps>,
}

fn refused<T>(reason: impl Into<String>) -> Result<T, ProjectError> {
    Err(ProjectError::Refused(reason.into()))
}

impl Steps {
    fn points(&self) -> Result<Vec<f64>, ProjectError> {
        let Self { from, to, step } = *self;
        let steps = ((to - from) / step + 1.0e-6).floor();
        if !(step > 0.0 && from > 0.0 && to.is_finite() && steps >= 1.0) {
            return refused(format!(
                "from {from} to {to} in steps of {step} is no pattern: it takes 0 < from < to and \
                 a step above 0"
            ));
        }
        if steps >= MOST_POINTS {
            return refused(format!("{steps} steps are more than {MOST_POINTS}"));
        }
        Ok((0..=steps as usize)
            .map(|i| from + step * i as f64)
            .collect())
    }
}

pub(crate) fn simulated(
    snapshot: &Snapshot,
    pattern: &str,
    asked: &Simulation,
) -> Result<Pattern, ProjectError> {
    let mut experiment = (*snapshot.as_fitted()).clone();
    let members = &experiment.patterns;
    let Some(index) = members.iter().position(|own| own.name == pattern) else {
        return refused(format!("there is no pattern {pattern}"));
    };
    let setup = &mut experiment.patterns[index].setup;
    if IntensityList::of(setup).is_some() {
        return refused(format!(
            "{pattern} is a list of intensities, which nothing counts"
        ));
    }
    if PairDistribution::of(setup).is_some() {
        return refused(format!("{pattern} is G(r), which nothing counts"));
    }
    match &asked.steps {
        None => snapshot.need_data("a simulated pattern without steps")?,
        Some(steps) => {
            let points = steps.points()?;
            if setup.background_filter.is_some() {
                return refused("the filtered background follows the data: leave the steps out");
            }
            let ends = |x: &[f64]| [x[0], x[x.len() - 1]];
            let (old, new) = (ends(&setup.data.two_theta), ends(&points));
            let is_moved = (old.iter().zip(new)).any(|(old, new)| (old - new).abs() > steps.step);
            if snapshot.need_data("").is_ok() && setup.background_terms > 1 && is_moved {
                return refused(format!(
                    "the polynomial of the background is one from {} to {}, the range of the \
                     data: simulate that range",
                    old[0], old[1]
                ));
            }
            setup.data = Arc::new(Pattern {
                intensity: vec![0.0; points.len()],
                two_theta: points,
                sigma: None,
            });
        }
    }
    let two_theta = setup.data.two_theta.clone();
    let mut calculated =
        crate::engine::calculate_extracted(&experiment, &snapshot.params, snapshot.extracted())?;
    let calculated = calculated.swap_remove(index).calculated;
    let highest = calculated.iter().copied().fold(0.0, f64::max);
    if let Some((x, _)) = two_theta
        .iter()
        .zip(&calculated)
        .find(|(_, y)| y.is_nan() || **y < 0.0)
    {
        return refused(format!(
            "the calculated pattern is below zero at {x}, and there are no counts below zero"
        ));
    }
    let counts = asked.counts.unwrap_or(highest);
    let scale = counts / highest;
    if !(counts > 0.0 && counts <= MOST_COUNTS && scale > 0.0 && scale.is_finite()) {
        return refused(format!(
            "{counts} counts at the highest point, and {highest} calculated there: it takes some, \
             up to {MOST_COUNTS:e} counts"
        ));
    }
    let mut random = Random::new(asked.seed, index as u64);
    let expected = calculated.iter().map(|y| y * scale);
    Ok(Pattern {
        two_theta,
        intensity: (expected
            .clone()
            .map(|mean| poisson(mean, &mut random) / scale))
        .collect(),
        sigma: Some(expected.map(|mean| mean.max(1.0).sqrt() / scale).collect()),
    })
}

/// By products of uniform deviates (Knuth), or from a mean of 10 by transformed rejection: PTRS
/// of Hörmann, Insurance: Math. Econ. 12 (1993) 39.
pub(crate) fn poisson(mean: f64, random: &mut Random) -> f64 {
    if mean.is_nan() {
        return mean;
    }
    if mean < 10.0 {
        let limit = (-mean).exp();
        let mut product = random.unit();
        let mut count = 0.0;
        while product > limit {
            product *= random.unit();
            count += 1.0;
        }
        return count;
    }
    let b = 0.931 + 2.53 * mean.sqrt();
    let a = -0.059 + 0.02483 * b;
    let inverse_alpha = 1.1239 + 1.1328 / (b - 3.4);
    let accepted = 0.9277 - 3.6224 / (b - 2.0);
    loop {
        let u = random.unit() - 0.5;
        let v = random.unit();
        let edge = 0.5 - u.abs();
        let count = ((2.0 * a / edge + b) * u + mean + 0.43).floor();
        if edge >= 0.07 && v <= accepted {
            return count;
        }
        if count < 0.0 || (edge < 0.013 && v > edge) {
            continue;
        }
        let height = (v * inverse_alpha / (a / (edge * edge) + b)).ln();
        if height <= count * mean.ln() - mean - libm::lgamma(count + 1.0) {
            return count;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// χ² of the frequencies against exp(-m) mⁿ/n!, the tails taken together.
    #[test]
    fn counts_have_the_poisson_distribution() {
        const DRAWS: usize = 200_000;
        for mean in [0.3, 4.0, 9.9, 10.0, 31.0, 1000.0] {
            let mut random = Random::new(7, 0);
            let mut found = std::collections::BTreeMap::<u64, f64>::new();
            for _ in 0..DRAWS {
                *found.entry(poisson(mean, &mut random) as u64).or_default() += 1.0;
            }
            let (mut chi2, mut bins) = (0.0, 0.0);
            let (mut expected, mut seen) = (0.0, 0.0);
            let last = (mean + 12.0 * mean.sqrt() + 20.0) as u64;
            for n in 0..=last {
                let ln = n as f64 * mean.ln() - mean - libm::lgamma(n as f64 + 1.0);
                expected += DRAWS as f64 * ln.exp();
                seen += found.get(&n).copied().unwrap_or(0.0);
                if expected >= 25.0 {
                    chi2 += (seen - expected).powi(2) / expected;
                    bins += 1.0;
                    (expected, seen) = (0.0, 0.0);
                }
            }
            assert!(found.keys().all(|n| *n <= last), "{mean}");
            let freedom: f64 = bins - 1.0;
            let off = (chi2 - freedom) / (2.0 * freedom).sqrt();
            assert!(off.abs() < 4.0, "mean {mean}: χ² {chi2} for {freedom}");
        }
    }

    #[test]
    fn a_large_mean_keeps_its_spread() {
        let mean = 1.0e10;
        let mut random = Random::new(3, 1);
        let off: Vec<f64> = (0..20_000)
            .map(|_| (poisson(mean, &mut random) - mean) / mean.sqrt())
            .collect();
        let count = off.len() as f64;
        let average = off.iter().sum::<f64>() / count;
        let square = off.iter().map(|z| z * z).sum::<f64>() / count;
        assert!(average.abs() < 4.0 / count.sqrt(), "{average}");
        assert!(
            (square - 1.0).abs() < 4.0 * (2.0 / count).sqrt(),
            "{square}"
        );
    }

    #[test]
    fn steps_have_both_ends() {
        let steps = |from, to, step| Steps { from, to, step }.points();
        let points = steps(10.0, 11.0, 0.1).unwrap();
        assert_eq!(points.len(), 11);
        assert!((points[10] - 11.0).abs() < 1.0e-9);
        assert_eq!(steps(10.0, 10.25, 0.1).unwrap().len(), 3);
        for (from, to, step) in [
            (0.0, 1.0, 0.1),
            (2.0, 1.0, 0.1),
            (1.0, 2.0, 0.0),
            (1.0, 2.0, 5.0),
            (1.0, 2.0, 1.0e-9),
            (1.0, f64::NAN, 0.1),
        ] {
            assert!(steps(from, to, step).is_err(), "{from} {to} {step}");
        }
    }
}
