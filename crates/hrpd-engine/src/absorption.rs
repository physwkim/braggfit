//! Absorption in the specimen and what it does to the peaks.

use std::f64::consts::{FRAC_PI_2, PI};
use std::sync::{Arc, Mutex, PoisonError};

use crate::sampling::gauss_legendre;
use crate::terms::{Effect, Parameter, Ray, Term, TermSpec};

/// Transmission of a cylinder bathed in a parallel beam at right angles to its axis:
/// A = 1/(πR²) ∫ exp(-μ (l_in + l_out)) dS, International Tables C, sec. 6.3.3. A(μR = 0) = 1.
/// `pattern/muR` holds for every emission line.
#[derive(Debug)]
pub struct Capillary {
    mu_r: f64,
    /// For the last μR asked for.
    table: Mutex<Option<Arc<Cylinder>>>,
}

impl Capillary {
    #[must_use]
    pub fn new(mu_r: f64) -> Self {
        Self {
            mu_r,
            table: Mutex::new(None),
        }
    }

    fn table(&self, mu_r: f64) -> Arc<Cylinder> {
        // Replaced as a whole, so a panic of another thread leaves it valid.
        let mut table = self.table.lock().unwrap_or_else(PoisonError::into_inner);
        match &*table {
            Some(known) if known.mu_r.to_bits() == mu_r.to_bits() => known.clone(),
            _ => table.insert(Arc::new(Cylinder::new(mu_r))).clone(),
        }
    }
}

impl Term for Capillary {
    fn spec(&self) -> Option<TermSpec> {
        Some(TermSpec::Capillary { mu_r: self.mu_r })
    }

    fn parameters(&self) -> Vec<Parameter> {
        vec![Parameter {
            limits: [0.0, 20.0],
            intensity_only: true,
            caution: Some(
                "pattern/muR is refined: over a limited range of angles it is hardly separable \
                 from the scale and the displacement parameters; better fix it at a measured value"
                    .into(),
            ),
            ..Parameter::new("pattern/muR", self.mu_r)
        }]
    }

    fn intensity(&self, ray: &Ray, values: &[f64]) -> Option<Effect> {
        Some(self.table(values[0]).at(ray.two_theta))
    }
}

/// ln A and ∂ln A/∂μR as cosine series in 2θ, about which A is even at 0 and 180°.
#[derive(Debug)]
struct Cylinder {
    mu_r: f64,
    series: Vec<[f64; 2]>,
}

impl Cylinder {
    const ORDER: usize = 96;

    fn new(mu_r: f64) -> Self {
        let n = Self::ORDER;
        let angle = |k: usize| PI * k as f64 / n as f64;
        let nodes: Vec<[f64; 2]> = (0..=n)
            .map(|k| {
                let [a, slope] = transmission(mu_r, angle(k), 24, 32);
                [a.ln(), slope / a]
            })
            .collect();
        let half = |k: usize| if k == 0 || k == n { 0.5 } else { 1.0 };
        let coefficient = |j: usize| {
            let mut total = [0.0; 2];
            for (k, node) in nodes.iter().enumerate() {
                let weight = half(j) * half(k) * 2.0 / n as f64 * angle(j * k % (2 * n)).cos();
                total = [total[0] + weight * node[0], total[1] + weight * node[1]];
            }
            total
        };
        Self {
            mu_r,
            series: (0..=n).map(coefficient).collect(),
        }
    }

    fn at(&self, two_theta: f64) -> Effect {
        let angle = two_theta.to_radians();
        let (mut log, mut by_angle, mut by_mu_r) = (0.0, 0.0, 0.0);
        for (j, [a, b]) in self.series.iter().enumerate() {
            let (sin, cos) = (j as f64 * angle).sin_cos();
            log += a * cos;
            by_mu_r += b * cos;
            by_angle -= a * j as f64 * sin;
        }
        let value = log.exp();
        Effect {
            value,
            by_two_theta: value * by_angle.to_radians(),
            by_wavelength: 0.0,
            by_cell: [0.0; 6],
            by_parameters: vec![value * by_mu_r],
        }
    }
}

/// A and ∂A/∂μR in polar coordinates, split at the angles where a beam grazes the surface; the
/// nodes crowd there and at the surface. The beam enters along +x and leaves along `two_theta`.
pub(crate) fn transmission(mu_r: f64, two_theta: f64, angles: usize, radii: usize) -> [f64; 2] {
    let (u, w) = gauss_legendre(angles);
    let (v, q) = gauss_legendre(radii);
    let rings: Vec<(f64, f64)> = (v.iter().zip(&q))
        .map(|(v, q)| {
            let s = 0.5 * (1.0 + v);
            let r = 1.0 - s * s;
            (r, 2.0 * s * r * q)
        })
        .collect();
    let near = two_theta - FRAC_PI_2;
    // Swapping the two beams maps the fourth sector onto the second.
    let sectors = [
        (-FRAC_PI_2, near, 1.0),
        (near, FRAC_PI_2, 2.0),
        (FRAC_PI_2, two_theta + FRAC_PI_2, 1.0),
    ];
    let (mut total, mut slope) = (0.0, 0.0);
    for (low, high, times) in sectors {
        for (u, w) in u.iter().zip(&w) {
            let t = 0.5 * (1.0 + u);
            let phi = low + (high - low) * t * t * (3.0 - 2.0 * t);
            let weight = times * (high - low) * 6.0 * t * (1.0 - t) * w / PI;
            let (sin_in, cos_in) = phi.sin_cos();
            let (sin_out, cos_out) = (phi - two_theta).sin_cos();
            for (r, q) in &rings {
                let chord = |sin: f64| (1.0 - (r * sin).powi(2)).sqrt();
                let path = r * (cos_in - cos_out) + chord(sin_in) + chord(sin_out);
                let part = weight * q * (-mu_r * path).exp();
                total += part;
                slope -= path * part;
            }
        }
    }
    [total, slope]
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::terms::tests::{RAY, check};

    /// By lines along the incident beam, instead of polar coordinates.
    fn converged(mu_r: f64, two_theta: f64) -> f64 {
        let (u, w) = gauss_legendre(120);
        let nodes: Vec<[f64; 3]> = (u.iter().zip(&w))
            .map(|(u, w)| {
                let (sin, cos) = (FRAC_PI_2 * u).sin_cos();
                [sin, cos, w * FRAC_PI_2 * cos]
            })
            .collect();
        let (sin, cos) = two_theta.sin_cos();
        let mut total = 0.0;
        for [y, half, w] in &nodes {
            for [v, _, q] in &nodes {
                let (x, enter) = (half * v, half * (1.0 + v));
                let (along, across) = (x * cos + y * sin, y * cos - x * sin);
                let leave = (1.0 - across * across).max(0.0).sqrt() - along;
                total += 4.0 / PI * w * q * half * (-mu_r * (enter + leave)).exp();
            }
        }
        total
    }

    #[test]
    fn a_capillary_transmits_what_the_integral_says() {
        for mu_r in [0.0, 0.1, 0.5, 1.0, 2.0, 5.0, 10.0, 20.0] {
            let table = Cylinder::new(mu_r);
            let mut worst = 0.0f64;
            for i in 0..=72 {
                let two_theta = 2.5 * f64::from(i);
                let expected = converged(mu_r, two_theta.to_radians());
                worst = worst.max((table.at(two_theta).value / expected - 1.0).abs());
            }
            println!("{mu_r} {worst:.1e}");
            assert!(worst < 1.0e-3);
        }
    }

    #[test]
    fn a_capillary_matches_finite_differences() {
        let capillary = Capillary::new(0.0);
        for mu_r in [0.2, 2.0, 12.0] {
            check("capillary", &[mu_r], &|two_theta, values| {
                let ray = Ray { two_theta, ..RAY };
                capillary.intensity(&ray, values).unwrap()
            });
        }
    }
}
