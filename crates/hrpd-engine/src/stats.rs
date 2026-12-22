use serde::{Deserialize, Serialize};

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
}
