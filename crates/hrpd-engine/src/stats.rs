/// Toby, Powder Diffraction 21 (2006) 67, eqs. for Rp, Rwp, Rexp and χ² with w = 1/σ².
#[derive(Clone, Copy, Debug)]
pub struct RFactors {
    pub rp: f64,
    pub rwp: f64,
    pub rexp: f64,
    pub chi2: f64,
    pub points: usize,
    pub free: usize,
}

impl RFactors {
    pub(crate) fn new(observed: &[f64], calculated: &[f64], sigma: &[f64], free: usize) -> Self {
        let (mut residual, mut weighted, mut total, mut weighted_total) = (0.0, 0.0, 0.0, 0.0);
        for ((&o, &c), &s) in observed.iter().zip(calculated).zip(sigma) {
            let w = 1.0 / (s * s);
            residual += (o - c).abs();
            weighted += w * (o - c) * (o - c);
            total += o.abs();
            weighted_total += w * o * o;
        }
        let freedom = observed.len().saturating_sub(free) as f64;
        Self {
            rp: residual / total,
            rwp: (weighted / weighted_total).sqrt(),
            rexp: (freedom / weighted_total).sqrt(),
            chi2: weighted / freedom,
            points: observed.len(),
            free,
        }
    }
}
