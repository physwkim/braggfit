use serde::{Deserialize, Serialize};

use crate::likelihood::Counts;

/// Toby, Powder Diffraction 21 (2006) 67, eqs. for Rp, Rwp, Rexp and χ² with w = 1/σ².
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct RFactors {
    pub rp: f64,
    pub rwp: f64,
    pub rexp: f64,
    pub chi2: f64,
    pub points: usize,
    pub free: usize,
    /// Share of the misfit of the background alone that the peaks leave, noise taken off both:
    /// 0 for a right model, near 1 when the calculated peaks miss the observed ones.
    pub unexplained: f64,
}

impl RFactors {
    pub(crate) fn new(
        observed: &[f64],
        calculated: &[f64],
        background: &[f64],
        sigma: &[f64],
        relative: bool,
        free: usize,
    ) -> Self {
        let (mut residual, mut weighted, mut total, mut weighted_total) = (0.0, 0.0, 0.0, 0.0);
        for ((&o, &c), &s) in observed.iter().zip(calculated).zip(sigma) {
            let w = 1.0 / (s * s);
            residual += (o - c).abs();
            weighted += w * (o - c) * (o - c);
            total += o.abs();
            weighted_total += w * o * o;
        }
        let flat: f64 = (observed.iter().zip(background).zip(sigma))
            .map(|((o, b), s)| ((o - b) / s).powi(2))
            .sum();
        let freedom = observed.len().saturating_sub(free) as f64;
        // Relative weights know no noise level.
        let noise = if relative { 0.0 } else { freedom };
        let unexplained = if flat > noise {
            (weighted - noise).max(0.0) / (flat - noise)
        } else {
            0.0
        };
        Self {
            rp: residual / total,
            rwp: (weighted / weighted_total).sqrt(),
            rexp: (freedom / weighted_total).sqrt(),
            chi2: weighted / freedom,
            points: observed.len(),
            free,
            unexplained,
        }
    }
}

/// R values of a pattern, or of a part of it, as fractions.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ProfileR {
    pub rp: f64,
    pub rwp: f64,
    pub rexp: f64,
    pub points: usize,
}

/// What d says about neighbouring residuals, at the 99.9 % level.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum SerialCorrelation {
    /// They have the same sign too often: the model or the peak shape lacks something.
    Positive,
    None,
    Negative,
}

/// What [`RFactors`] leave out about a fit of one pattern.
#[derive(Clone, Debug, PartialEq)]
pub struct Statistics {
    /// With the background taken off the data in the denominators.
    pub without_background: Option<ProfileR>,
    /// Of the points that a reflection reaches.
    pub at_reflections: Option<ProfileR>,
    pub at_reflections_without_background: Option<ProfileR>,
    /// The Rp that counting noise alone would leave: √(2/π) Σσ / Σy, the mean of what a random
    /// pattern gives.
    pub expected_rp: Option<f64>,
    /// Durbin-Watson d of the weighted residuals and its limit Q: Hill & Flack, J. Appl. Cryst.
    /// 20 (1987) 356.
    pub durbin_watson: Option<(f64, f64)>,
    /// 2 Σ (y ln(y/c) - (y - c)) in counts: Antoniadis, Berruyer & Filhol, Acta Cryst. A46 (1990)
    /// 692. `None` where the data are not counts.
    pub deviance: Option<f64>,
    /// The deviance plus 2p: Akaike, IEEE Trans. Autom. Control 19 (1974) 716.
    pub akaike: Option<f64>,
    /// The deviance plus p ln n: Schwarz, Ann. Statist. 6 (1978) 461.
    pub schwarz: Option<f64>,
}

impl Statistics {
    /// `sigma` are those the fit was weighted by, and `counted` those of the data where these are
    /// numbers of counts.
    #[must_use]
    pub fn new(
        [observed, calculated, background]: [&[f64]; 3],
        sigma: &[f64],
        counted: Option<&[f64]>,
        free: usize,
    ) -> Self {
        let points = observed.len();
        let reached = |i: usize| {
            let above = calculated[i] - background[i];
            above.abs() > 1.0e-9 * calculated[i].abs()
        };
        let profile = |of: &dyn Fn(usize) -> bool, net: bool| {
            let [mut residual, mut weighted, mut total, mut square] = [0.0; 4];
            let mut points = 0_usize;
            for i in (0..observed.len()).filter(|&i| of(i)) {
                let off = observed[i] - calculated[i];
                let height = observed[i] - if net { background[i] } else { 0.0 };
                residual += off.abs();
                weighted += (off / sigma[i]).powi(2);
                total += height.abs();
                square += (height / sigma[i]).powi(2);
                points += 1;
            }
            (square > 0.0 && points > free).then(|| ProfileR {
                rp: residual / total,
                rwp: (weighted / square).sqrt(),
                rexp: ((points - free) as f64 / square).sqrt(),
                points,
            })
        };
        let residuals: Vec<f64> = (observed.iter().zip(calculated).zip(sigma))
            .map(|((o, c), sigma)| (o - c) / sigma)
            .collect();
        let squares: f64 = residuals.iter().map(|r| r * r).sum();
        let steps: f64 = (residuals.windows(2))
            .map(|pair| (pair[1] - pair[0]).powi(2))
            .sum();
        let durbin_watson = (squares > 0.0 && points > free).then(|| {
            let (n, freedom) = (points as f64, (points - free) as f64);
            let limit = 2.0 * ((n - 1.0) / freedom - 3.0901 / (n + 2.0).sqrt());
            (steps / squares, limit)
        });
        let possible = calculated.iter().all(|c| *c > 0.0);
        let counts = counted.filter(|_| possible);
        let deviance = counts.and_then(|sigma| Counts::new(observed, Some(sigma)).ok());
        let deviance = deviance.map(|counts| counts.deviance(calculated));
        let total: f64 = observed.iter().map(|y| y.abs()).sum();
        let noise: Option<f64> = counted.map(|sigma| sigma.iter().sum());
        Self {
            without_background: profile(&|_| true, true),
            at_reflections: profile(&reached, false),
            at_reflections_without_background: profile(&reached, true),
            expected_rp: (noise.filter(|_| total > 0.0))
                .map(|noise| std::f64::consts::FRAC_2_PI.sqrt() * noise / total),
            durbin_watson,
            deviance,
            akaike: deviance.map(|d| d + 2.0 * free as f64),
            schwarz: deviance.map(|d| d + free as f64 * (points as f64).ln()),
        }
    }

    #[must_use]
    pub fn serial_correlation(&self) -> Option<SerialCorrelation> {
        self.durbin_watson.map(|(d, limit)| match d {
            _ if d < limit => SerialCorrelation::Positive,
            _ if d > 4.0 - limit => SerialCorrelation::Negative,
            _ => SerialCorrelation::None,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn peaks_in_the_wrong_place_stay_unexplained() {
        let peak = |center: f64| -> Vec<f64> {
            (0..200)
                .map(|i| 100.0 + 900.0 * (-(f64::from(i) - center).powi(2) / 8.0).exp())
                .collect()
        };
        let (observed, flat, sigma) = (peak(80.0), vec![100.0; 200], vec![10.0; 200]);
        let share = |calculated: &[f64]| {
            RFactors::new(&observed, calculated, &flat, &sigma, true, 3).unexplained
        };
        assert!(share(&peak(80.0)) < 1e-12);
        assert!((share(&flat) - 1.0).abs() < 1e-12);
        assert!(share(&peak(120.0)) > 1.0);
    }

    fn near(a: f64, b: f64) {
        assert!((a - b).abs() < 1.0e-12 * b.abs().max(1.0), "{a} {b}");
    }

    #[test]
    fn statistics_are_those_by_hand() {
        let observed = [10.0, 12.0, 30.0, 8.0];
        let calculated = [10.0, 10.0, 26.0, 10.0];
        let background = [10.0; 4];
        let sigma = [1.0, 2.0, 4.0, 1.0];
        let all = Statistics::new(
            [&observed, &calculated, &background],
            &sigma,
            Some(&sigma),
            1,
        );
        let net = all.without_background.unwrap();
        // |o - c| 0 2 4 2; o - b 0 2 20 -2; weighted off 0 1 1 -2, height 0 1 5 -2.
        near(net.rp, 8.0 / 24.0);
        near(net.rwp, (6.0_f64 / 30.0).sqrt());
        near(net.rexp, (3.0_f64 / 30.0).sqrt());
        assert!(all.at_reflections.is_none(), "one point, one parameter");
        let (d, limit) = all.durbin_watson.unwrap();
        near(d, (1.0 + 0.0 + 9.0) / 6.0);
        near(limit, 2.0 * (1.0 - 3.0901 / 6.0_f64.sqrt()));
        near(
            all.expected_rp.unwrap(),
            (2.0 / std::f64::consts::PI).sqrt() * 8.0 / 60.0,
        );
        // A count adds σ²/y to its point.
        let parts = [
            0.0,
            (12.0 * 1.2_f64.ln() - 2.0) * 3.0,
            (30.0 * (30.0_f64 / 26.0).ln() - 4.0) * 30.0 / 16.0,
            (8.0 * 0.8_f64.ln() + 2.0) * 8.0,
        ];
        let deviance = 2.0 * parts.iter().sum::<f64>();
        near(all.deviance.unwrap(), deviance);
        near(all.akaike.unwrap(), deviance + 2.0);
        near(all.schwarz.unwrap(), deviance + 4.0_f64.ln());
        let relative = Statistics::new([&observed, &calculated, &background], &sigma, None, 0);
        assert_eq!((relative.deviance, relative.expected_rp), (None, None));
        let peak = relative.at_reflections.unwrap();
        assert_eq!(peak.points, 1);
        near(peak.rp, 4.0 / 30.0);
        near(relative.at_reflections_without_background.unwrap().rwp, 0.2);
    }

    #[test]
    fn residuals_that_follow_each_other_are_told_from_noise() {
        let flat = vec![100.0; 1000];
        let of = |residual: &dyn Fn(usize) -> f64| {
            let observed: Vec<f64> = (0..1000).map(|i| 100.0 + residual(i)).collect();
            Statistics::new([&observed, &flat, &flat], &vec![10.0; 1000], None, 0)
                .serial_correlation()
        };
        assert_eq!(
            of(&|i| (i as f64 / 50.0).sin()),
            Some(SerialCorrelation::Positive)
        );
        // +1 +1 -1 -1: every other step is one of 2, so d is 2.
        let pairs = |i: usize| if i % 4 < 2 { 1.0 } else { -1.0 };
        assert_eq!(of(&pairs), Some(SerialCorrelation::None));
        let turns = |i: usize| if i.is_multiple_of(2) { 1.0 } else { -1.0 };
        assert_eq!(of(&turns), Some(SerialCorrelation::Negative));
    }
}
