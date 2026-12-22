//! A flat plate in symmetric reflection.

use crate::EngineError;
use crate::terms::{Depth, Effect, PER_DEGREE, Parameter, Ray, Term, TermSpec};

/// Attenuation lengths beyond which nothing is left.
const OPAQUE: f64 = 700.0;

/// A plate that holds the whole beam at every angle. `pattern/mu` is the absorption coefficient of
/// the packed powder (cm⁻¹), `pattern/thickness` its thickness (mm) if it is not opaque.
///
/// A layer at depth z has the weight exp(-2μz / sin θ) of the paths in and out, and diffracts where
/// a specimen displaced by z does, at -2 z cos θ / R: Cline et al., J. Res. NIST 120 (2015) 173,
/// Table 1. The integrated intensity is then 1 - exp(-2μt / sin θ), relative to an opaque plate.
#[derive(Debug)]
pub struct Plate {
    mu_per_cm: f64,
    thickness_mm: Option<f64>,
    radius_mm: Option<f64>,
}

impl Plate {
    /// Without a goniometer radius, as with an analyser crystal, the depth moves no line.
    pub fn new(
        mu_per_cm: f64,
        thickness_mm: Option<f64>,
        radius_mm: Option<f64>,
    ) -> Result<Self, EngineError> {
        if thickness_mm.is_none() && radius_mm.is_none() {
            return Err(EngineError::Unsupported(
                "the absorption coefficient of a plate changes nothing without its thickness or \
                 the goniometer radius"
                    .to_owned(),
            ));
        }
        Ok(Self {
            mu_per_cm,
            thickness_mm,
            radius_mm,
        })
    }

    /// 2μt / sin θ
    fn lengths(&self, ray: &Ray, values: &[f64]) -> Effect {
        let (sin, cos) = (0.5 * ray.two_theta).to_radians().sin_cos();
        let Some(thickness) = values.get(1) else {
            return Effect {
                value: OPAQUE,
                by_two_theta: 0.0,
                by_wavelength: 0.0,
                by_cell: [0.0; 6],
                by_parameters: vec![0.0],
            };
        };
        let value = 0.2 * values[0] * thickness / sin;
        if value > OPAQUE {
            return Effect {
                value: OPAQUE,
                by_two_theta: 0.0,
                by_wavelength: 0.0,
                by_cell: [0.0; 6],
                by_parameters: vec![0.0; 2],
            };
        }
        Effect {
            value,
            by_two_theta: -value * cos / sin * PER_DEGREE,
            by_wavelength: 0.0,
            by_cell: [0.0; 6],
            by_parameters: vec![value / values[0], value / thickness],
        }
    }
}

impl Term for Plate {
    fn spec(&self) -> Option<TermSpec> {
        Some(TermSpec::Plate {
            mu_per_cm: self.mu_per_cm,
            thickness_mm: self.thickness_mm,
            radius_mm: self.radius_mm,
        })
    }

    fn parameters(&self) -> Vec<Parameter> {
        let caution = |name: &str, others: &str| {
            Some(format!(
                "{name} is refined: {others} imitate it; better fix it at a measured value"
            ))
        };
        let mu = Parameter {
            limits: [1.0e-3, f64::INFINITY],
            intensity_only: self.radius_mm.is_none(),
            caution: caution(
                "pattern/mu",
                match self.radius_mm {
                    Some(_) => "the zero, the displacement and the axial divergence",
                    None => "the thickness, the scale and the displacement parameters",
                },
            ),
            ..Parameter::new("pattern/mu", self.mu_per_cm)
        };
        let thickness = self.thickness_mm.map(|thickness| Parameter {
            limits: [1.0e-4, f64::INFINITY],
            intensity_only: self.radius_mm.is_none(),
            caution: caution(
                "pattern/thickness",
                "the absorption coefficient, the scale and the displacement parameters",
            ),
            ..Parameter::new("pattern/thickness", thickness)
        });
        std::iter::once(mu).chain(thickness).collect()
    }

    fn intensity(&self, ray: &Ray, values: &[f64]) -> Option<Effect> {
        self.thickness_mm?;
        let mut effect = self.lengths(ray, values);
        let slope = (-effect.value).exp();
        effect.value = -(-effect.value).exp_m1();
        effect.by_two_theta *= slope;
        effect.by_parameters.iter_mut().for_each(|v| *v *= slope);
        Some(effect)
    }

    fn depth(&self, ray: &Ray, values: &[f64]) -> Option<Depth> {
        let unit = (-10.0 / self.radius_mm?).to_degrees() / values[0];
        let two_theta = ray.two_theta.to_radians();
        let value = 0.5 * unit * two_theta.sin();
        let mut by_parameters = vec![0.0; values.len()];
        by_parameters[0] = -value / values[0];
        Some(Depth {
            shift: Effect {
                value,
                by_two_theta: 0.5 * unit * two_theta.cos().to_radians(),
                by_wavelength: 0.0,
                by_cell: [0.0; 6],
                by_parameters,
            },
            lengths: self.lengths(ray, values),
        })
    }
}

fn loss(name: &str, default: f64, limits: [f64; 2]) -> Parameter {
    Parameter {
        limits,
        intensity_only: true,
        caution: Some(format!(
            "{name} is refined: the scale and the displacement parameters imitate it"
        )),
        ..Parameter::new(name, default)
    }
}

/// Loss of intensity at low angles from a rough surface, (p + (1 - p) exp(-q / sin θ)) / (p +
/// (1 - p) exp(-q)): Suortti, J. Appl. Cryst. 5 (1972) 325, normalized to 1 at 2θ = 180°.
/// `pattern/roughness_p` = 1 or `pattern/roughness_q` = 0 is a smooth surface.
#[derive(Debug)]
pub struct Roughness {
    pub p: f64,
    pub q: f64,
}

impl Term for Roughness {
    fn spec(&self) -> Option<TermSpec> {
        Some(TermSpec::Roughness {
            p: self.p,
            q: self.q,
        })
    }

    fn parameters(&self) -> Vec<Parameter> {
        vec![
            loss("pattern/roughness_p", self.p, [0.0, 1.0]),
            loss("pattern/roughness_q", self.q, [0.0, 10.0]),
        ]
    }

    fn intensity(&self, ray: &Ray, values: &[f64]) -> Option<Effect> {
        let (p, q) = (values[0], values[1]);
        let (sin, cos) = (0.5 * ray.two_theta).to_radians().sin_cos();
        let (here, top) = ((-q / sin).exp(), (-q).exp());
        let above = p + (1.0 - p) * here;
        let below = p + (1.0 - p) * top;
        let value = above / below;
        Some(Effect {
            value,
            by_two_theta: (1.0 - p) * here * q * cos / (sin * sin) / below * PER_DEGREE,
            by_wavelength: 0.0,
            by_cell: [0.0; 6],
            by_parameters: vec![
                (1.0 - here - value * (1.0 - top)) / below,
                (1.0 - p) * (value * top - here / sin) / below,
            ],
        })
    }
}

/// Loss of intensity at low angles from a rough surface, 1 - c τ/sin θ (1 - τ/sin θ): Pitschke,
/// Hermann & Mattern, Powder Diffr. 8 (1993) 74, for sin θ > 2τ. Their constant part P₀ is no
/// parameter: with the scale times 1 - P₀ and c = C/(1 - P₀) the product is the same.
#[derive(Debug)]
pub struct Pitschke {
    pub c: f64,
    pub tau: f64,
}

impl Term for Pitschke {
    fn spec(&self) -> Option<TermSpec> {
        Some(TermSpec::Pitschke {
            c: self.c,
            tau: self.tau,
        })
    }

    fn parameters(&self) -> Vec<Parameter> {
        // The factor is at least 1 - c/4.
        vec![
            loss("pattern/roughness_c", self.c, [0.0, 3.9]),
            loss("pattern/roughness_tau", self.tau, [0.0, 1.0]),
        ]
    }

    fn intensity(&self, ray: &Ray, values: &[f64]) -> Option<Effect> {
        let (c, tau) = (values[0], values[1]);
        let (sin, cos) = (0.5 * ray.two_theta).to_radians().sin_cos();
        let u = tau / sin;
        let by_u = -c * (1.0 - 2.0 * u);
        Some(Effect {
            value: 1.0 - c * u * (1.0 - u),
            by_two_theta: -by_u * u * cos / sin * PER_DEGREE,
            by_wavelength: 0.0,
            by_cell: [0.0; 6],
            by_parameters: vec![-u * (1.0 - u), by_u / sin],
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::sampling::gauss_legendre;
    use crate::terms::Layer;
    use crate::terms::tests::{RAY, check};

    fn layers(plate: &Plate, two_theta: f64, values: &[f64]) -> Vec<Layer> {
        let depth = plate.depth(&Ray { two_theta, ..RAY }, values).unwrap();
        let (x, w) = gauss_legendre(24);
        let nodes = x.iter().zip(&w);
        nodes
            .map(|(x, w)| depth.layer(0.5 * (1.0 + x), *w))
            .collect()
    }

    #[test]
    fn a_plate_matches_finite_differences() {
        let plate = Plate::new(1.0, Some(1.0), Some(200.0)).unwrap();
        for values in [[2.0, 1.0], [2.0, 0.1]] {
            check("intensity", &values, &|two_theta, values| {
                let ray = Ray { two_theta, ..RAY };
                plate.intensity(&ray, values).unwrap()
            });
            for i in [0, 11, 20] {
                check("share", &values, &|two_theta, values| {
                    layers(&plate, two_theta, values)[i].share.clone()
                });
                check("shift", &values, &|two_theta, values| {
                    layers(&plate, two_theta, values)[i].shift.clone()
                });
            }
        }
    }

    /// Mean and variance of z exp(-2μz / sin θ) over the plate, in closed form.
    #[test]
    fn the_layers_have_the_moments_of_the_depth() {
        let radius = 173.0;
        for thickness in [None, Some(0.02), Some(0.4)] {
            let mu = 60.0;
            let plate = Plate::new(mu, thickness, Some(radius)).unwrap();
            let values: Vec<f64> = std::iter::once(mu).chain(thickness).collect();
            for two_theta in [5.0f64, 40.0, 120.0, 175.0] {
                let (sin, cos) = (0.5 * two_theta).to_radians().sin_cos();
                let length = 10.0 * sin / (2.0 * mu);
                let (mean, variance) = match thickness {
                    None => (length, length * length),
                    Some(t) => {
                        let rest = t / (t / length).exp_m1();
                        let mean = length - rest;
                        (mean, length * length - rest * (t + rest))
                    }
                };
                let unit = (-2.0 * cos / radius).to_degrees();
                let layers = layers(&plate, two_theta, &values);
                let sum = |f: &dyn Fn(f64) -> f64| -> f64 {
                    let parts = layers.iter();
                    parts.map(|l| l.share.value * f(l.shift.value)).sum()
                };
                assert!((sum(&|_| 1.0) - 1.0).abs() < 1e-9);
                let found = sum(&|s| s);
                assert!((found / (mean * unit) - 1.0).abs() < 1e-6, "{found}");
                let spread = sum(&|s| (s - found).powi(2));
                let expected = variance * unit * unit;
                assert!((spread / expected - 1.0).abs() < 1e-5, "{spread}");
            }
        }
    }

    #[test]
    fn roughness_matches_finite_differences() {
        for values in [[0.4, 0.5], [0.9, 2.0]] {
            check("roughness", &values, &|two_theta, values| {
                let ray = Ray { two_theta, ..RAY };
                let rough = Roughness { p: 0.0, q: 0.0 };
                rough.intensity(&ray, values).unwrap()
            });
        }
    }

    #[test]
    fn pitschke_roughness_matches_finite_differences() {
        for values in [[0.8, 0.02], [3.0, 0.08]] {
            check("pitschke", &values, &|two_theta, values| {
                let ray = Ray { two_theta, ..RAY };
                let rough = Pitschke { c: 0.0, tau: 0.0 };
                rough.intensity(&ray, values).unwrap()
            });
        }
    }

    #[test]
    fn mu_without_an_effect_is_refused() {
        assert!(Plate::new(50.0, None, None).is_err());
    }
}
