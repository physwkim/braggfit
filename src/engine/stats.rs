use serde::{Deserialize, Serialize};

use crate::engine::likelihood::Counts;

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
    /// Durbin-Watson d of the weighted residuals and the least that noise gives, the first of
    /// [`Self::durbin_watson_range`].
    pub durbin_watson: Option<(f64, f64)>,
    /// The d that noise alone gives at the 99.9 % level, to either side. The free parameters take
    /// a part of the noise out and lift the mean of d from 2 to at most 2(n - 1)/(n - p), of Hill &
    /// Flack, J. Appl. Cryst. 20 (1987) 356: to there where they are smooth along the pattern, and
    /// hardly where each acts on a point or two or stands for what another one does.
    pub durbin_watson_range: Option<[f64; 2]>,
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
        let watched = squares > 0.0 && points > free;
        let durbin_watson_range = watched.then(|| {
            let freedom = (points - free) as f64;
            let noise = 2.0 * 3.0901 / (freedom + 2.0).sqrt();
            let highest = 2.0 * (points as f64 - 1.0) / freedom;
            [2.0 - noise, highest.max(2.0) + noise]
        });
        let durbin_watson = durbin_watson_range.map(|[low, _]| (steps / squares, low));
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
            durbin_watson_range,
            deviance,
            akaike: deviance.map(|d| d + 2.0 * free as f64),
            schwarz: deviance.map(|d| d + free as f64 * (points as f64).ln()),
        }
    }

    /// `None` too where d is inside [`Self::durbin_watson_range`] and tells nothing: the free
    /// parameters widen the range by more than the noise does, or the points are too few.
    #[must_use]
    pub fn serial_correlation(&self) -> Option<SerialCorrelation> {
        let ((d, _), [low, high]) = self.durbin_watson.zip(self.durbin_watson_range)?;
        let noise = 2.0 - low;
        match d {
            _ if d < low => Some(SerialCorrelation::Positive),
            _ if d > high => Some(SerialCorrelation::Negative),
            _ if high - noise - 2.0 <= noise && low > 0.0 => Some(SerialCorrelation::None),
            _ => None,
        }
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
        near(limit, 2.0 * (1.0 - 3.0901 / 5.0_f64.sqrt()));
        assert_eq!(all.serial_correlation(), None, "four points tell nothing");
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
    /// The heights of peaks that do not overlap, each `width` points long and the mean of its
    /// data, take a part of the noise away.
    #[test]
    fn many_free_heights_do_not_make_noise_look_like_a_misfit() {
        let mut state = 1_u64;
        let mut uniform = || {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1);
            (state >> 11) as f64 / 2.0_f64.powi(53)
        };
        let noise: Vec<f64> = (0..6000)
            .map(|_| (0..12).map(|_| uniform()).sum::<f64>() - 6.0)
            .collect();
        let of = |width: usize, push: &dyn Fn(usize) -> f64| {
            let y: Vec<f64> = (noise.iter().enumerate())
                .map(|(i, e)| 100.0 + e + push(i))
                .collect();
            let mean = |own: &[f64]| own.iter().sum::<f64>() / own.len() as f64;
            let fitted = (y.chunks(width)).flat_map(|own| vec![mean(own); own.len()]);
            let fitted: Vec<f64> = fitted.collect();
            let free = y.len().div_ceil(width);
            Statistics::new([&y, &fitted, &fitted], &vec![1.0; y.len()], None, free)
        };
        for (width, told) in [(1000, Some(SerialCorrelation::None)), (10, None), (3, None)] {
            let own = of(width, &|_| 0.0);
            let [low, high] = own.durbin_watson_range.unwrap();
            let (d, _) = own.durbin_watson.unwrap();
            assert!(
                low < 2.0 && 2.0 < high && low < d && d < high,
                "{low} {d} {high}"
            );
            assert_eq!(own.serial_correlation(), told, "{width}: {d}");
        }
        let bent = of(10, &|i| 4.0 * (i as f64 / 1.6).sin());
        assert_eq!(bent.serial_correlation(), Some(SerialCorrelation::Positive));
    }
}
