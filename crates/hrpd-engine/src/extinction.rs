//! Primary extinction in the crystallites of a powder.

use serde::{Deserialize, Serialize};

use crate::model::Phase;
use crate::terms::{Effect, Parameter, Ray, Term, TermSpec};

/// Å per electron: the classical electron radius of CODATA 2022.
pub const ELECTRON: f64 = 2.817_940_320_5e-5;
/// Å per femtometre, for structure factors of neutrons.
pub const FEMTOMETRE: f64 = 1.0e-5;
const MICROMETRE: f64 = 1.0e4;
/// Above it the asymptotic series of the Bessel functions reaches the last digit.
const LARGE: f64 = 25.0;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ExtinctionModel {
    /// Sabine, Acta Cryst. A44 (1988) 368: E = E_L cos²θ + E_B sin²θ with E_B = (1 + x)^-½,
    /// E_L = e^-x (I₀(x) + I₁(x)) and x = (λ |F| ℓ / V)², F as a length. The parameter is the
    /// square of the mean path ℓ through a crystallite, in µm². For neutrons, or X-rays
    /// polarised perpendicular to the plane of diffraction.
    /// Not compared with values of the paper.
    Sabine,
    /// (1 + 0.001 X |F|² λ³ / sin 2θ)^-½ on the intensity: the correction of SHELXL.
    Empirical,
}

/// Its parameter is `<phase>/extinction`.
#[derive(Clone, Debug, PartialEq)]
pub struct Extinction {
    phase: usize,
    name: String,
    model: ExtinctionModel,
    start: f64,
}

/// A factor that depends on the reflection it is applied to.
#[derive(Clone, Debug)]
pub struct Extinguished {
    pub factor: Effect,
    /// By |F|², at constant cell.
    pub by_square: f64,
}

impl Extinction {
    /// `index` is the position of `phase` in [`crate::Setup::phases`].
    #[must_use]
    pub fn new(index: usize, phase: &Phase, model: ExtinctionModel, start: f64) -> Self {
        Self {
            phase: index,
            name: format!("{}/extinction", phase.name),
            model,
            start,
        }
    }
}

impl Term for Extinction {
    fn parameters(&self) -> Vec<Parameter> {
        vec![Parameter {
            limits: [0.0, f64::INFINITY],
            intensity_only: true,
            ..Parameter::new(&self.name, self.start)
        }]
    }

    fn spec(&self) -> Option<TermSpec> {
        Some(TermSpec::Extinction {
            phase: self.phase,
            model: self.model,
            start: self.start,
        })
    }

    fn warnings(&self, _: [f64; 2]) -> Vec<String> {
        match self.model {
            ExtinctionModel::Sabine => vec![format!(
                "{}: UNVERIFIED: the extinction formula of Sabine has not been compared with \
                 published values; it is for neutrons, or X-rays polarised perpendicular to the \
                 plane of diffraction",
                self.name
            )],
            ExtinctionModel::Empirical => Vec::new(),
        }
    }

    fn extinction(
        &self,
        ray: &Ray,
        square: f64,
        unit: f64,
        values: &[f64],
    ) -> Option<Extinguished> {
        if ray.phase != self.phase {
            return None;
        }
        let wavelength = ray.line.wavelength;
        let (sin, cos) = ray.two_theta.to_radians().sin_cos();
        let degree = 1f64.to_radians();
        Some(match self.model {
            ExtinctionModel::Empirical => {
                let rate = 1.0e-3 * wavelength.powi(3) / sin;
                let base = 1.0 + rate * values[0] * square;
                let value = base.sqrt().recip();
                // By `base`.
                let slope = -0.5 * value / base;
                Extinguished {
                    factor: Effect {
                        value,
                        by_two_theta: -slope * (base - 1.0) * cos / sin * degree,
                        by_wavelength: 3.0 * slope * (base - 1.0),
                        by_cell: [0.0; 6],
                        by_parameters: vec![slope * rate * square],
                    },
                    by_square: slope * rate * values[0],
                }
            }
            ExtinctionModel::Sabine => {
                let (volume, by_cell) = volume(ray.cell);
                let rate = (wavelength * unit * MICROMETRE / volume).powi(2);
                let x = rate * square * values[0];
                let (laue, d_laue) = laue(x);
                let bragg = (1.0 + x).sqrt().recip();
                let d_bragg = -0.5 * bragg / (1.0 + x);
                let (along, across) = (0.5 * (1.0 + cos), 0.5 * (1.0 - cos));
                let slope = along * d_laue + across * d_bragg;
                Extinguished {
                    factor: Effect {
                        value: along * laue + across * bragg,
                        by_two_theta: 0.5 * sin * (bragg - laue) * degree,
                        by_wavelength: 2.0 * slope * x,
                        by_cell: by_cell.map(|by| -2.0 * slope * x * by / volume),
                        by_parameters: vec![slope * rate * square],
                    },
                    by_square: slope * rate * values[0],
                }
            }
        })
    }
}

/// Å³, and its derivatives by a, b, c, α, β, γ (degrees).
fn volume([a, b, c, alpha, beta, gamma]: [f64; 6]) -> (f64, [f64; 6]) {
    let [(sa, ca), (sb, cb), (sg, cg)] =
        [alpha, beta, gamma].map(|angle| angle.to_radians().sin_cos());
    let square = 1.0 - ca * ca - cb * cb - cg * cg + 2.0 * ca * cb * cg;
    let volume = a * b * c * square.sqrt();
    let by = volume / square * 1f64.to_radians();
    let by_angles = [
        by * sa * (ca - cb * cg),
        by * sb * (cb - ca * cg),
        by * sg * (cg - ca * cb),
    ];
    let [d, e, f] = by_angles;
    (volume, [volume / a, volume / b, volume / c, d, e, f])
}

/// e^-x (I₀(x) + I₁(x)) for x ≥ 0 and its derivative, -e^-x I₁(x) / x. Programs use the first
/// terms of its series at 0 and at infinity, up to x = 1 and above, which are off by 1 % there.
fn laue(x: f64) -> (f64, f64) {
    if x > LARGE {
        let scaled = |order: f64| {
            let (mut sum, mut term) = (1.0, 1.0);
            for k in 1..30 {
                let odd = f64::from(2 * k - 1);
                term *= (odd * odd - 4.0 * order * order) / (8.0 * f64::from(k) * x);
                sum += term;
            }
            sum / (std::f64::consts::TAU * x).sqrt()
        };
        let (zero, one) = (scaled(0.0), scaled(1.0));
        return (zero + one, -one / x);
    }
    let quarter = 0.25 * x * x;
    // I₀, and I₁ / x.
    let (mut zero, mut one) = (1.0, 0.5);
    let (mut a, mut b) = (1.0, 0.5);
    for k in 1..80 {
        let k = f64::from(k);
        a *= quarter / (k * k);
        b *= quarter / (k * (k + 1.0));
        zero += a;
        one += b;
    }
    let scale = (-x).exp();
    (scale * (zero + x * one), -scale * one)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::model::Line;

    fn phase() -> Phase {
        let path = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/data/oblique.cif");
        Phase::from_cif("p", path.as_ref()).unwrap()
    }

    fn ray(two_theta: f64) -> Ray {
        Ray {
            phase: 1,
            hkl: [1.0, 0.0, 2.0],
            kind: crate::RayKind::default(),
            cell: [5.0, 6.0, 7.0, 82.0, 97.0, 108.0],
            line: Line {
                wavelength: 1.3,
                weight: 1.0,
                width: 0.0,
            },
            source: 0,
            two_theta,
        }
    }

    fn extinction(model: ExtinctionModel) -> Extinction {
        Extinction::new(1, &phase(), model, 0.0)
    }

    /// The integral of the generating function, by a rule that converges exponentially.
    #[test]
    fn the_laue_part_is_its_integral() {
        for x in [0.0, 1.0e-9, 0.1, 1.0, 5.0, 24.9, 25.1, 80.0, 1.0e3] {
            let steps = 4000;
            let (mut value, mut one) = (0.0, 0.0);
            for i in 0..steps {
                let cos = (std::f64::consts::TAU * f64::from(i) / f64::from(steps)).cos();
                let weight = (x * (cos - 1.0)).exp() / f64::from(steps);
                value += weight * (1.0 + cos);
                one += weight * cos;
            }
            let (own, slope) = laue(x);
            assert!((own / value - 1.0).abs() < 1.0e-13, "{x}: {own} {value}");
            if x > 1.0e-3 {
                assert!((-slope * x / one - 1.0).abs() < 1.0e-11, "{x}");
            }
        }
        assert_eq!(laue(0.0), (1.0, -0.5));
    }

    #[test]
    fn weak_and_strong_extinction_have_their_limits() {
        let sabine = extinction(ExtinctionModel::Sabine);
        let (volume, _) = volume(ray(20.0).cell);
        // A path that makes x = 1 for this reflection.
        let square = 2500.0;
        let path = volume / (1.3 * ELECTRON * MICROMETRE * 50.0);
        let at = |two_theta, times: f64| {
            let found =
                sabine.extinction(&ray(two_theta), square, ELECTRON, &[times * path * path]);
            found.unwrap().factor.value
        };
        assert_eq!(at(40.0, 0.0), 1.0);
        assert!((at(180.0, 1.0) - 0.5f64.sqrt()).abs() < 1.0e-12);
        assert!((at(0.0, 1.0) - laue(1.0).0).abs() < 1.0e-12);
        // Both cases start with 1 - x/2.
        for two_theta in [10.0, 90.0, 170.0] {
            assert!((at(two_theta, 1.0e-4) - (1.0 - 0.5e-4)).abs() < 1.0e-8);
        }
        // √(2 / πx) and 1 / √x
        let root = 1.0e-4;
        let laue = (2.0 / std::f64::consts::PI).sqrt() * root;
        assert!((at(90.0, 1.0e8) / (0.5 * (laue + root)) - 1.0).abs() < 1.0e-7);

        let empirical = extinction(ExtinctionModel::Empirical);
        let own = empirical
            .extinction(&ray(30.0), square, ELECTRON, &[0.7])
            .unwrap();
        let expected = (1.0 + 0.001 * 0.7 * square * 1.3f64.powi(3) / 0.5).powf(-0.5);
        assert!((own.factor.value - expected).abs() < 1.0e-14);
    }

    #[test]
    fn derivatives_are_those_of_differences() {
        for (model, unit, value) in [
            (ExtinctionModel::Sabine, ELECTRON, 0.3),
            (ExtinctionModel::Sabine, ELECTRON, 900.0),
            (ExtinctionModel::Sabine, FEMTOMETRE, 40.0),
            (ExtinctionModel::Empirical, ELECTRON, 0.4),
        ] {
            let own = extinction(model);
            for two_theta in [12.0, 75.0, 140.0] {
                // 2θ, |F|², the parameter, the cell
                let start = ray(two_theta);
                let mut all = vec![two_theta, 1800.0, value];
                all.extend(start.cell);
                let at = |all: &[f64]| {
                    let ray = Ray {
                        two_theta: all[0],
                        cell: std::array::from_fn(|i| all[3 + i]),
                        ..start.clone()
                    };
                    own.extinction(&ray, all[1], unit, &all[2..3]).unwrap()
                };
                let found = at(&all);
                let effect = &found.factor;
                let mut slopes = vec![
                    effect.by_two_theta,
                    found.by_square,
                    effect.by_parameters[0],
                ];
                slopes.extend(found.factor.by_cell);
                for (i, slope) in slopes.into_iter().enumerate() {
                    let h = 1.0e-3 * all[i];
                    let side = |by: f64| {
                        let mut moved = all.clone();
                        moved[i] += by * h;
                        at(&moved).factor.value
                    };
                    let expected =
                        (side(-2.0) - 8.0 * side(-1.0) + 8.0 * side(1.0) - side(2.0)) / (12.0 * h);
                    // What rounding leaves of the difference.
                    let noise = 1.0e-14 / h;
                    assert!(
                        (slope - expected).abs() <= 1.0e-6 * expected.abs() + noise,
                        "{model:?} {two_theta} {i}: {slope} {expected}"
                    );
                }
            }
        }
    }

    #[test]
    fn other_phases_are_left_alone() {
        let own = extinction(ExtinctionModel::Sabine);
        let other = Ray {
            phase: 0,
            ..ray(30.0)
        };
        assert!(own.extinction(&other, 100.0, ELECTRON, &[1.0]).is_none());
        let [parameter] = &own.parameters()[..] else {
            panic!("one parameter");
        };
        assert_eq!(parameter.name, "p/extinction");
        assert_eq!(parameter.limits[0], 0.0);
    }
}
