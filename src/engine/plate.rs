//! A flat plate in symmetric reflection.

use std::sync::Arc;

use serde::{Deserialize, Serialize};

use crate::engine::EngineError;
use crate::engine::terms::{Depth, Effect, PER_DEGREE, Parameter, Ray, Term, TermSpec};

/// Attenuation lengths beyond which nothing is left.
const OPAQUE: f64 = 700.0;

/// The absorption coefficient of a [`Plate`] for an emission line of its own.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PlateLine {
    /// Position in [`crate::engine::Setup::lines`], from 1: the first has that of the plate.
    pub line: usize,
    pub mu_per_cm: f64,
}

/// A plate that holds the whole beam at every angle. `pattern/mu` is the absorption coefficient of
/// the packed powder (cm⁻¹), `pattern/thickness` its thickness (mm) if it is not opaque.
///
/// A layer at depth z has the weight exp(-2μz / sin θ) of the paths in and out, and diffracts where
/// a specimen displaced by z does, at -2 z cos θ / R: Cline et al., J. Res. NIST 120 (2015) 173,
/// Table 1. The integrated intensity is then 1 - exp(-2μt / sin θ), relative to an opaque plate.
///
/// An opaque plate diffracts as 1/μ. A line of μ₂ of its own, `pattern/mu2` and so on, has
/// μ/μ₂ (1 - exp(-2μ₂t / sin θ)), so that its weight stays that in the beam.
#[derive(Debug)]
pub struct Plate {
    mu_per_cm: f64,
    thickness_mm: Option<f64>,
    radius_mm: Option<f64>,
    lines: Vec<PlateLine>,
}

impl Plate {
    /// Without a goniometer radius, as with an analyser crystal, the depth moves no line.
    pub fn new(
        mu_per_cm: f64,
        thickness_mm: Option<f64>,
        radius_mm: Option<f64>,
    ) -> Result<Self, EngineError> {
        Self::by_line(mu_per_cm, thickness_mm, radius_mm, Vec::new())
    }

    /// [`Self::new`] where each of `lines` has an absorption coefficient of its own.
    pub fn by_line(
        mu_per_cm: f64,
        thickness_mm: Option<f64>,
        radius_mm: Option<f64>,
        lines: Vec<PlateLine>,
    ) -> Result<Self, EngineError> {
        if thickness_mm.is_none() && radius_mm.is_none() && lines.is_empty() {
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
            lines,
        })
    }

    /// The lines that have a coefficient of their own.
    pub(crate) fn lines_of(terms: &[Arc<dyn Term>]) -> Vec<usize> {
        let specs = terms.iter().filter_map(|term| term.spec());
        specs
            .filter_map(|spec| match spec {
                TermSpec::Plate { lines, .. } => Some(lines),
                _ => None,
            })
            .flatten()
            .map(|own| own.line)
            .collect()
    }

    /// Position of the coefficient of the line of `ray` among the values.
    fn coefficient(&self, ray: &Ray) -> usize {
        let own = self.lines.iter().position(|own| own.line == ray.source);
        own.map_or(0, |i| 1 + usize::from(self.thickness_mm.is_some()) + i)
    }

    /// 2μt / sin θ
    fn lengths(&self, ray: &Ray, values: &[f64]) -> Effect {
        let (sin, cos) = (0.5 * ray.two_theta).to_radians().sin_cos();
        let opaque = Effect::constant(OPAQUE, values.len());
        if self.thickness_mm.is_none() {
            return opaque;
        }
        let mu = self.coefficient(ray);
        let value = 0.2 * values[mu] * values[1] / sin;
        if value > OPAQUE {
            return opaque;
        }
        let mut by_parameters = vec![0.0; values.len()];
        by_parameters[mu] = value / values[mu];
        by_parameters[1] = value / values[1];
        Effect {
            value,
            by_two_theta: -value * cos / sin * PER_DEGREE,
            by_wavelength: 0.0,
            by_cell: [0.0; 6],
            by_parameters,
        }
    }
}

impl Term for Plate {
    fn spec(&self) -> Option<TermSpec> {
        Some(TermSpec::Plate {
            mu_per_cm: self.mu_per_cm,
            thickness_mm: self.thickness_mm,
            radius_mm: self.radius_mm,
            lines: self.lines.clone(),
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
        let of_line = self.lines.iter().map(|own| {
            let name = format!("pattern/mu{}", own.line + 1);
            Parameter {
                limits: [1.0e-3, f64::INFINITY],
                intensity_only: self.radius_mm.is_none(),
                caution: caution(
                    &name,
                    "pattern/mu and the ratio of the line to the first one",
                ),
                ..Parameter::new(&name, own.mu_per_cm)
            }
        });
        std::iter::once(mu)
            .chain(thickness)
            .chain(of_line)
            .collect()
    }

    fn intensity(&self, ray: &Ray, values: &[f64]) -> Option<Effect> {
        let mu = self.coefficient(ray);
        if self.thickness_mm.is_none() && mu == 0 {
            return None;
        }
        let mut effect = self.lengths(ray, values);
        let slope = (-effect.value).exp();
        effect.value = -(-effect.value).exp_m1();
        effect.by_two_theta *= slope;
        effect.by_parameters.iter_mut().for_each(|v| *v *= slope);
        if mu > 0 {
            let weaker = values[0] / values[mu];
            effect.value *= weaker;
            effect.by_two_theta *= weaker;
            effect.by_parameters.iter_mut().for_each(|v| *v *= weaker);
            effect.by_parameters[0] += effect.value / values[0];
            effect.by_parameters[mu] -= effect.value / values[mu];
        }
        Some(effect)
    }

    fn depth(&self, ray: &Ray, values: &[f64]) -> Option<Depth> {
        let mu = self.coefficient(ray);
        let unit = (-10.0 / self.radius_mm?).to_degrees() / values[mu];
        let two_theta = ray.two_theta.to_radians();
        let value = 0.5 * unit * two_theta.sin();
        let mut by_parameters = vec![0.0; values.len()];
        by_parameters[mu] = -value / values[mu];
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
/// `pattern/roughness_p` = 1 or `pattern/roughness_q` = 0 is a smooth surface. Beside a
/// [`crate::engine::FixedIncidence`] the ways in and out of the rough layer differ, and 1 / sin θ is the
/// mean of 1 / sin α and 1 / sin(2θ - α).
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
        let (sin, cos) = (0.5 * ray.two_theta).to_radians().sin_cos();
        Some(suortti(
            values,
            sin.recip(),
            -cos / (sin * sin) * PER_DEGREE,
        ))
    }
}

/// `path` is the mean way in and out of a layer over its thickness, `slope` that by 2θ (degrees).
fn suortti(values: &[f64], path: f64, slope: f64) -> Effect {
    let (p, q) = (values[0], values[1]);
    let (here, top) = ((-q * path).exp(), (-q).exp());
    let above = p + (1.0 - p) * here;
    let below = p + (1.0 - p) * top;
    let value = above / below;
    Effect {
        value,
        by_two_theta: -(1.0 - p) * here * q * slope / below,
        by_wavelength: 0.0,
        by_cell: [0.0; 6],
        by_parameters: vec![
            (1.0 - here - value * (1.0 - top)) / below,
            (1.0 - p) * (value * top - here * path) / below,
        ],
    }
}

/// A [`Roughness`] under a beam fixed at `incidence` (degrees) to the surface.
#[derive(Debug)]
pub(crate) struct RoughnessAtIncidence {
    pub own: Roughness,
    pub incidence: f64,
}

impl Term for RoughnessAtIncidence {
    fn spec(&self) -> Option<TermSpec> {
        self.own.spec()
    }

    fn parameters(&self) -> Vec<Parameter> {
        self.own.parameters()
    }

    fn intensity(&self, ray: &Ray, values: &[f64]) -> Option<Effect> {
        let within = self.incidence.to_radians().sin();
        let (sin, cos) = (ray.two_theta - self.incidence).to_radians().sin_cos();
        // The plate itself hides what would leave below its surface.
        (sin > 0.0).then(|| {
            let slope = -0.5 * cos.to_radians() / (sin * sin);
            suortti(values, 0.5 * (within.recip() + sin.recip()), slope)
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
    use crate::engine::sampling::gauss_legendre;
    use crate::engine::terms::Layer;
    use crate::engine::terms::tests::{RAY, check};

    fn layers(plate: &Plate, two_theta: f64, values: &[f64]) -> Vec<Layer> {
        let depth = plate.depth(&Ray { two_theta, ..RAY }, values).unwrap();
        let (x, w) = gauss_legendre(24);
        let nodes = x.iter().zip(w);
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

    #[test]
    fn a_line_of_its_own_matches_finite_differences() {
        let line = PlateLine {
            line: 1,
            mu_per_cm: 5.0,
        };
        let second = |two_theta| Ray {
            two_theta,
            source: 1,
            ..RAY
        };
        for (thickness, values) in [
            (Some(0.1), vec![2.0, 0.1, 5.0]),
            (Some(1.0), vec![2.0, 1.0, 0.7]),
            (None, vec![2.0, 5.0]),
        ] {
            let plate = Plate::by_line(2.0, thickness, Some(200.0), vec![line]).unwrap();
            check("intensity", &values, &|two_theta, values| {
                plate.intensity(&second(two_theta), values).unwrap()
            });
            check("shift", &values, &|two_theta, values| {
                plate.depth(&second(two_theta), values).unwrap().shift
            });
            check("lengths", &values, &|two_theta, values| {
                plate.depth(&second(two_theta), values).unwrap().lengths
            });
        }
    }

    /// ∫ exp(-2μz / sin θ) dz over the plate, by the midpoint rule, line over line.
    #[test]
    fn lines_diffract_as_the_depth_they_reach() {
        let line = PlateLine {
            line: 1,
            mu_per_cm: 90.0,
        };
        let plate = Plate::by_line(30.0, Some(0.2), None, vec![line]).unwrap();
        let values = [30.0, 0.2, 90.0];
        for two_theta in [20.0_f64, 100.0] {
            let sin = (0.5 * two_theta).to_radians().sin();
            let reached = |mu: f64| -> f64 {
                let depths = (0..20000).map(|i| 0.02 * (f64::from(i) + 0.5) / 20000.0);
                depths.map(|z| (-2.0 * mu * z / sin).exp()).sum()
            };
            let of = |source| {
                let ray = Ray {
                    two_theta,
                    source,
                    ..RAY
                };
                plate.intensity(&ray, &values).unwrap().value
            };
            let (own, expected) = (of(1) / of(0), reached(90.0) / reached(30.0));
            assert!((own / expected - 1.0).abs() < 1.0e-6, "{own} {expected}");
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
    fn roughness_under_a_fixed_beam_matches_finite_differences() {
        for values in [[0.4, 0.05], [0.9, 0.3]] {
            check("roughness", &values, &|two_theta, values| {
                let rough = RoughnessAtIncidence {
                    own: Roughness { p: 0.0, q: 0.0 },
                    incidence: 8.0,
                };
                rough.intensity(&Ray { two_theta, ..RAY }, values).unwrap()
            });
        }
    }

    /// The way of the beam through a layer of thickness t, summed in and out, is what weakens it.
    #[test]
    fn a_rough_layer_weakens_by_the_ways_in_and_out() {
        let (mu, t, incidence, two_theta) = (30.0, 0.004, 12.0_f64, 70.0_f64);
        let share = 0.35;
        let way = |angle: f64| t / angle.to_radians().sin();
        let through = |way: f64| share + (1.0 - share) * (-mu * way).exp();
        let whole = through(way(incidence) + way(two_theta - incidence));
        let rough = RoughnessAtIncidence {
            own: Roughness { p: 0.0, q: 0.0 },
            incidence,
        };
        let ray = |two_theta| Ray { two_theta, ..RAY };
        let values = [share, 2.0 * mu * t];
        let found = rough.intensity(&ray(two_theta), &values).unwrap().value;
        assert!((found - whole / through(2.0 * t)).abs() < 1e-12);
        // Equal angles: a symmetric plate.
        let own = rough.intensity(&ray(2.0 * incidence), &values).unwrap();
        let symmetric = rough.own.intensity(&ray(2.0 * incidence), &values);
        assert!((own.value - symmetric.unwrap().value).abs() < 1e-12);
        assert!(rough.intensity(&ray(10.0), &values).is_none());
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
