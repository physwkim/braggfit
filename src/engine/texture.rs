//! Preferred orientation of the crystallites.

use std::f64::consts::{FRAC_2_PI, FRAC_PI_2, FRAC_PI_8, PI};

use serde::{Deserialize, Serialize};

use crate::engine::harmonics::Metric;
use crate::engine::model::Phase;
use crate::engine::sampling::gauss_legendre;
use crate::engine::terms::{Condition, Effect, PER_DEGREE, Parameter, Ray, Term, TermSpec};
use crate::engine::{EngineError, upstream};

/// What the poles of the preferred planes are distributed about.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum TextureAxis {
    /// The scattering vector, as the normal of a flat plate in symmetric reflection is.
    ScatteringVector,
    /// An axis at right angles to the scattering vector, as a spinning capillary's is.
    Spindle,
    /// The incident beam, as the force of an anvil cell that the beam goes through is: Wright et
    /// al., J. Synchrotron Rad. 3 (1996) 112, eqs. (4) to (6).
    Beam,
}

impl TextureAxis {
    /// March-Dollase density of poles at a squared cosine from the scattering vector, and its
    /// slopes by that and by r. The beam has none that depends on the squared cosine alone.
    pub(crate) fn march(self, square: f64, r: f64) -> Option<[f64; 3]> {
        let own = match self {
            Self::ScatteringVector => along(square, r),
            Self::Spindle => around(square, r),
            Self::Beam => return None,
        };
        Some([own.value, own.by_square, own.by_coefficient])
    }

    /// Cosine and sine of the angle from the scattering vector to the axis, and their slopes by
    /// 2θ in degrees.
    pub(crate) fn tilt(self, two_theta: f64) -> [[f64; 2]; 2] {
        match self {
            Self::ScatteringVector => [[1.0, 0.0], [0.0; 2]],
            Self::Spindle => [[0.0, 1.0], [0.0; 2]],
            Self::Beam => {
                let (sin, cos) = (0.5 * two_theta).to_radians().sin_cos();
                [[sin, cos], [cos * PER_DEGREE, -sin * PER_DEGREE]]
            }
        }
    }
}

/// How the density of the poles falls off with their angle α from the texture axis; its mean over
/// all directions is 1.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum PoleDensity {
    /// (r² cos² α + sin² α / r)^(-3/2) with r as the coefficient, as [`March`].
    March,
    /// exp(G α²) over its mean, α in radians from 0 to π/2: Rietveld, J. Appl. Cryst. 2 (1969) 65.
    /// G < 0 gathers the poles at the axis.
    Exponential,
}

impl PoleDensity {
    fn limits(self) -> [f64; 2] {
        match self {
            Self::March => [0.1, 10.0],
            Self::Exponential => [-50.0, 50.0],
        }
    }

    /// The mean of exp(G α²), by which FullProf's function has to be divided, and its slope by G.
    pub fn exponential_mean(coefficient: f64) -> [f64; 2] {
        let (nodes, weights) = gauss_legendre(64);
        let mut mean = [0.0; 2];
        for (node, weight) in nodes.iter().zip(weights) {
            let angle = 0.5 * FRAC_PI_2 * (node + 1.0);
            let square = angle * angle;
            let part = FRAC_PI_2 * weight * (coefficient * square).exp() * angle.sin();
            mean[0] += part;
            mean[1] += part * square;
        }
        mean
    }
}

/// Pole density (r² cos² α + sin² α / r)^(-3/2) of the planes `direction`, α from the texture
/// axis, averaged over the symmetry equivalents: Dollase, J. Appl. Cryst. 19 (1986) 267, eq. (3).
/// r < 1 gathers the plane normals at the axis: flat platelets have r < 1 on a plate, but r > 1 in
/// a capillary, whose axis lies in them. `<phase>/march` is r.
#[derive(Debug)]
pub struct March {
    phase: usize,
    name: String,
    direction: [i32; 3],
    /// One of each pair of opposite ones.
    equivalents: Vec<[i32; 3]>,
    axis: TextureAxis,
    r: f64,
}

impl March {
    /// `index` is the position of `phase` in [`crate::engine::Setup::phases`].
    pub fn new(
        index: usize,
        phase: &Phase,
        direction: [i32; 3],
        axis: TextureAxis,
        r: f64,
    ) -> Result<Self, EngineError> {
        Ok(Self {
            phase: index,
            name: format!("{}/march", phase.name),
            direction,
            equivalents: orbit(phase, direction)?,
            axis,
            r,
        })
    }
}

impl Term for March {
    fn spec(&self) -> Option<TermSpec> {
        Some(TermSpec::March {
            phase: self.phase,
            direction: self.direction,
            axis: self.axis,
            r: self.r,
        })
    }

    fn parameters(&self) -> Vec<Parameter> {
        vec![Parameter {
            limits: [0.1, 10.0],
            intensity_only: true,
            ..Parameter::new(&self.name, self.r)
        }]
    }

    fn intensity(&self, ray: &Ray, values: &[f64]) -> Option<Effect> {
        if ray.phase != self.phase {
            return None;
        }
        let tilt = self.axis.tilt(ray.two_theta);
        Some(over_poles(&self.equivalents, ray, |square| {
            match self.axis {
                TextureAxis::ScatteringVector => along(square, values[0]),
                TextureAxis::Spindle => around(square, values[0]),
                TextureAxis::Beam => {
                    let law = Law::new(PoleDensity::March, values[0]);
                    law.turned(square, tilt)
                }
            }
        }))
    }
}

/// The mean of a density over the symmetry equivalents of a pole, by its one parameter.
fn over_poles(poles: &[[i32; 3]], ray: &Ray, density: impl Fn(f64) -> Density) -> Effect {
    let metric = Metric::new(ray.cell);
    let (own, d_own) = metric.q_squared(ray.hkl);
    let mut value = 0.0;
    let mut by_two_theta = 0.0;
    let mut by_coefficient = 0.0;
    let mut by_cell = [0.0; 6];
    for pole in poles {
        let pole = pole.map(f64::from);
        let (other, d_other) = metric.q_squared(pole);
        let sum = std::array::from_fn(|i| ray.hkl[i] + pole[i]);
        let (both, d_both) = metric.q_squared(sum);
        let product = 0.5 * (both - own - other);
        let square = (product * product / (own * other)).min(1.0);
        let density = density(square);
        value += density.value;
        by_two_theta += density.by_two_theta;
        by_coefficient += density.by_coefficient;
        for (i, total) in by_cell.iter_mut().enumerate() {
            let d_product = 0.5 * (d_both[i] - d_own[i] - d_other[i]);
            let d_square = 2.0 * product * d_product / (own * other)
                - square * (d_own[i] / own + d_other[i] / other);
            *total += density.by_square * d_square;
        }
    }
    Effect {
        value,
        by_two_theta,
        by_wavelength: 0.0,
        by_cell,
        by_parameters: vec![by_coefficient],
    }
    .scaled(1.0 / poles.len() as f64)
}

/// Those of one kind of planes that lie about the axis, of a phase whose crystallites are of
/// several.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct Poles {
    /// Miller indices of the planes.
    pub direction: [i32; 3],
    /// Of [`PoleDensity`].
    pub coefficient: f64,
}

#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct PoleShare {
    #[serde(flatten)]
    pub poles: Poles,
    /// Of all crystallites of the phase.
    pub share: f64,
}

/// How far rounded shares may add up to more than 1.
const ABOVE_ONE: f64 = 1.0e-6;

/// Several preferred orientations side by side. `<phase>/pole1` is the coefficient of the first
/// part and `<phase>/pole_share1` its share. The crystallites that the shares leave belong to
/// `rest`, whose coefficient has the number after the last part, and without it lie at random.
#[derive(Debug)]
pub struct TextureMixture {
    spec: TermSpec,
    phase: usize,
    axis: TextureAxis,
    density: PoleDensity,
    parts: Vec<Vec<[i32; 3]>>,
    rest: Option<Vec<[i32; 3]>>,
    parameters: Vec<Parameter>,
}

impl TextureMixture {
    /// `index` is the position of `phase` in [`crate::engine::Setup::phases`].
    pub fn new(
        index: usize,
        phase: &Phase,
        axis: TextureAxis,
        density: PoleDensity,
        parts: &[PoleShare],
        rest: Option<Poles>,
    ) -> Result<Self, EngineError> {
        let refuse = |what: &str| {
            let text = format!("{}: the parts of a texture {what}", phase.name);
            Err(EngineError::Unsupported(text))
        };
        if parts.is_empty() {
            return refuse("are missing");
        }
        let shares: f64 = parts.iter().map(|part| part.share).sum();
        if !(parts.iter().all(|part| part.share >= 0.0) && shares <= 1.0 + ABOVE_ONE) {
            return refuse("need shares from 0 that add up to 1 at most");
        }
        let all = parts.iter().map(|part| part.poles).chain(rest);
        let limits = density.limits();
        if (all.clone()).any(|p| !(limits[0]..=limits[1]).contains(&p.coefficient)) {
            return refuse(&format!(
                "need coefficients from {} to {}",
                limits[0], limits[1]
            ));
        }
        let mut parameters: Vec<Parameter> = (all.enumerate())
            .map(|(i, poles)| Parameter {
                limits,
                intensity_only: true,
                ..Parameter::new(&format!("{}/pole{}", phase.name, i + 1), poles.coefficient)
            })
            .collect();
        parameters.extend(parts.iter().enumerate().map(|(i, part)| Parameter {
            limits: [0.0, 1.0],
            intensity_only: true,
            ..Parameter::new(&format!("{}/pole_share{}", phase.name, i + 1), part.share)
        }));
        Ok(Self {
            spec: TermSpec::TextureMixture {
                phase: index,
                axis,
                density,
                parts: parts.to_vec(),
                rest,
            },
            phase: index,
            axis,
            density,
            parts: (parts.iter())
                .map(|part| orbit(phase, part.poles.direction))
                .collect::<Result<_, _>>()?,
            rest: rest.map(|rest| orbit(phase, rest.direction)).transpose()?,
            parameters,
        })
    }
}

impl Term for TextureMixture {
    fn spec(&self) -> Option<TermSpec> {
        Some(self.spec.clone())
    }

    fn parameters(&self) -> Vec<Parameter> {
        self.parameters.clone()
    }

    fn conditions(&self, _: &[f64]) -> Vec<Condition> {
        let shares = &self.parameters[self.parameters.len() - self.parts.len()..];
        let names: Vec<String> = shares.iter().map(|own| own.name.clone()).collect();
        vec![Condition {
            slack: ABOVE_ONE,
            ..Condition::of_shares(&names)
        }]
    }

    fn intensity(&self, ray: &Ray, values: &[f64]) -> Option<Effect> {
        if ray.phase != self.phase {
            return None;
        }
        let tilt = self.axis.tilt(ray.two_theta);
        let of = |poles: &[[i32; 3]], coefficient: f64| {
            let law = Law::new(self.density, coefficient);
            over_poles(poles, ray, |square| law.about(square, self.axis, tilt))
        };
        let (coefficients, shares) = values.split_at(values.len() - self.parts.len());
        let left = 1.0 - shares.iter().sum::<f64>();
        let own = self.parts.len();
        let last = match &self.rest {
            Some(rest) => of(rest, coefficients[own]),
            None => Effect::constant(1.0, 1),
        };
        let mut total = Effect::constant(0.0, values.len());
        let of_last = last.value;
        total.add(&last.scaled(left), &(own..own + 1));
        for (i, (poles, share)) in self.parts.iter().zip(shares).enumerate() {
            let effect = of(poles, coefficients[i]);
            total.by_parameters[coefficients.len() + i] += effect.value - of_last;
            total.add(&effect.scaled(*share), &(i..i + 1));
        }
        Some(total)
    }
}

/// Leaves of a phase only the reflections of the planes parallel to one kind of planes, as a film
/// with a single orientation shows them.
#[derive(Debug)]
pub struct Oriented {
    phase: usize,
    direction: [i32; 3],
    equivalents: Vec<[i32; 3]>,
}

impl Oriented {
    /// `index` is the position of `phase` in [`crate::engine::Setup::phases`].
    pub fn new(index: usize, phase: &Phase, direction: [i32; 3]) -> Result<Self, EngineError> {
        Ok(Self {
            phase: index,
            direction,
            equivalents: orbit(phase, direction)?,
        })
    }
}

impl Term for Oriented {
    fn spec(&self) -> Option<TermSpec> {
        Some(TermSpec::Oriented {
            phase: self.phase,
            direction: self.direction,
        })
    }

    fn parameters(&self) -> Vec<Parameter> {
        Vec::new()
    }

    fn intensity(&self, ray: &Ray, _values: &[f64]) -> Option<Effect> {
        if ray.phase != self.phase {
            return None;
        }
        let parallel = |pole: &[i32; 3]| {
            let [h, k, l] = ray.hkl;
            let [p, q, r] = pole.map(f64::from);
            let cross = [k * r - l * q, l * p - h * r, h * q - k * p];
            cross.iter().all(|part| part.abs() < 1.0e-6)
        };
        let seen = self.equivalents.iter().any(parallel);
        // Not 0, which other terms divide by.
        Some(Effect::constant(if seen { 1.0 } else { 1.0e-200 }, 0))
    }
}

/// One of each pair of opposite equivalents of the planes.
pub(crate) fn orbit(phase: &Phase, direction: [i32; 3]) -> Result<Vec<[i32; 3]>, EngineError> {
    if direction == [0; 3] {
        return Err(EngineError::Unsupported(format!(
            "{}: the preferred orientation needs a direction other than 0 0 0",
            phase.name
        )));
    }
    let group = &phase.structure.space_group;
    group.reflection_orbit(direction, true).map_err(upstream)
}

/// A density with its coefficient.
struct Law {
    density: PoleDensity,
    coefficient: f64,
    /// Of the exponential one, and its slope.
    mean: [f64; 2],
}

impl Law {
    fn new(density: PoleDensity, coefficient: f64) -> Self {
        let mean = match density {
            PoleDensity::March => [1.0, 0.0],
            PoleDensity::Exponential => PoleDensity::exponential_mean(coefficient),
        };
        Self {
            density,
            coefficient,
            mean,
        }
    }

    /// Value and slopes by |cos α| and by the coefficient.
    fn at(&self, cos: f64) -> [f64; 3] {
        let cos = cos.min(1.0);
        match self.density {
            PoleDensity::March => {
                let density = along(cos * cos, self.coefficient);
                let by_cos = 2.0 * cos * density.by_square;
                [density.value, by_cos, density.by_coefficient]
            }
            PoleDensity::Exponential => {
                let angle = cos.acos();
                let sin = (1.0 - cos * cos).sqrt();
                let ratio = if sin > 0.0 { angle / sin } else { 1.0 };
                let square = angle * angle;
                let value = (self.coefficient * square).exp() / self.mean[0];
                let by_cos = -2.0 * self.coefficient * value * ratio;
                let by_coefficient = value * (square - self.mean[1] / self.mean[0]);
                [value, by_cos, by_coefficient]
            }
        }
    }

    fn about(&self, square: f64, axis: TextureAxis, tilt: [[f64; 2]; 2]) -> Density {
        match (axis, self.density) {
            (TextureAxis::ScatteringVector, _) => {
                let cos = square.sqrt();
                let [value, by_cos, by_coefficient] = self.at(cos);
                Density {
                    value,
                    by_square: by_cos * half_inverse(cos),
                    by_two_theta: 0.0,
                    by_coefficient,
                }
            }
            (TextureAxis::Spindle, PoleDensity::March) => around(square, self.coefficient),
            _ => self.turned(square, tilt),
        }
    }

    /// Mean over the turns φ of the pole about the scattering vector: with the angles α to the
    /// pole and δ to the axis, cos χ = cos α cos δ + sin α sin δ cos φ.
    fn turned(&self, square: f64, [[cos_tilt, sin_tilt], slope]: [[f64; 2]; 2]) -> Density {
        let (cos, sin) = (square.sqrt(), (1.0 - square).sqrt());
        let (level, reach) = (cos * cos_tilt, sin * sin_tilt);
        // Where χ = 90° the acute angle turns back, and a sharp density has its edge.
        let turn = (-level / reach.max(1.0e-300)).clamp(-1.0, 1.0).acos();
        let (nodes, weights) = gauss_legendre(64);
        let mut mean = Density {
            value: 0.0,
            by_square: 0.0,
            by_two_theta: 0.0,
            by_coefficient: 0.0,
        };
        for [from, to] in [[0.0, turn], [turn, PI]] {
            for (node, weight) in nodes.iter().zip(weights) {
                let cos_turn = (from + 0.5 * (to - from) * (node + 1.0)).cos();
                let weight = weight * (to - from) / PI;
                let found = level + reach * cos_turn;
                let [value, by_cos, by_coefficient] = self.at(found.abs());
                let by_found = weight * by_cos * found.signum();
                mean.value += weight * value;
                mean.by_coefficient += weight * by_coefficient;
                mean.by_two_theta += by_found * (cos * slope[0] + sin * slope[1] * cos_turn);
                mean.by_square += by_found
                    * (cos_tilt * half_inverse(cos) - sin_tilt * cos_turn * half_inverse(sin));
            }
        }
        mean
    }
}

/// Slope of √x by x. At 0 the slope of a mean by x is finite and meets a zero change of x.
fn half_inverse(root: f64) -> f64 {
    if root > 1.0e-8 { 0.5 / root } else { 0.0 }
}

struct Density {
    value: f64,
    /// By the squared cosine between scattering vector and pole.
    by_square: f64,
    by_two_theta: f64,
    /// By r or G.
    by_coefficient: f64,
}

fn along(square: f64, r: f64) -> Density {
    let base = r * r * square + (1.0 - square) / r;
    let slope = -1.5 * base.powf(-2.5);
    Density {
        value: base.powf(-1.5),
        by_square: slope * (r * r - 1.0 / r),
        by_two_theta: 0.0,
        by_coefficient: slope * (2.0 * r * square - (1.0 - square) / (r * r)),
    }
}

/// Mean over the turns ψ about the scattering vector, cos χ = sin α cos ψ:
/// (2/π) ∫ (a cos² ψ + b sin² ψ)^(-3/2) dψ over a quarter turn = (2/π) E(1 - b/a) / (b √a).
fn around(square: f64, r: f64) -> Density {
    let a = r * r * (1.0 - square) + square / r;
    let b = 1.0 / r;
    let (e, slope) = elliptic(b / a);
    let value = FRAC_2_PI * e / (b * a.sqrt());
    let by_a = value * (slope * b / (a * a * e) - 0.5 / a);
    let by_b = -value * (slope / (a * e) + 1.0 / b);
    Density {
        value,
        by_square: by_a * (1.0 / r - r * r),
        by_two_theta: 0.0,
        by_coefficient: by_a * (2.0 * r * (1.0 - square) - square / (r * r)) - by_b / (r * r),
    }
}

/// Complete elliptic integral of the second kind E(m) and dE/dm at m = 1 - `complement`, by the
/// arithmetic-geometric mean: Abramowitz & Stegun, 17.6 and 17.3.
fn elliptic(complement: f64) -> (f64, f64) {
    let m = 1.0 - complement;
    let (mut a, mut g) = (1.0, complement.sqrt());
    let (mut sum, mut power) = (0.5 * m, 0.5);
    while (a - g).abs() > 1.0e-9 * a {
        let c = 0.5 * (a - g);
        (a, g) = (0.5 * (a + g), (a * g).sqrt());
        power *= 2.0;
        sum += power * c * c;
    }
    let first = FRAC_PI_2 / (0.5 * (a + g));
    let second = first * (1.0 - sum);
    // Below, the difference is lost in rounding.
    let slope = match m.abs() < 1.0e-4 {
        true => -FRAC_PI_8 * (1.0 + 0.375 * m),
        false => -0.5 * first * sum / m,
    };
    (second, slope)
}

#[cfg(test)]
mod tests {
    use std::f64::consts::PI;
    use std::path::Path;

    use super::*;
    use crate::engine::terms::tests::{RAY, check_at};

    const AXES: [TextureAxis; 3] = [
        TextureAxis::ScatteringVector,
        TextureAxis::Spindle,
        TextureAxis::Beam,
    ];
    const LAWS: [(PoleDensity, [f64; 3]); 2] = [
        (PoleDensity::March, [0.3, 1.0, 3.0]),
        (PoleDensity::Exponential, [-4.0, 0.0, 1.5]),
    ];

    fn phase() -> Phase {
        let cif = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/engine/data/general.cif");
        Phase::from_cif("g", &cif).unwrap()
    }

    #[test]
    fn the_mean_about_a_spindle_is_the_integral() {
        const TURNS: usize = 4000;
        let tilt = TextureAxis::Spindle.tilt(0.0);
        for r in [0.1, 0.4, 1.0, 1.00001, 2.5, 10.0] {
            for square in [0.0, 0.2, 0.7, 1.0] {
                let turns = (0..TURNS).map(|i| {
                    let cos = (PI * i as f64 / TURNS as f64).cos();
                    along((1.0 - square) * cos * cos, r).value
                });
                let expected = turns.sum::<f64>() / TURNS as f64;
                let found = around(square, r).value;
                assert!((found / expected - 1.0).abs() < 1e-10, "{r} {square}");
                let turned = Law::new(PoleDensity::March, r).turned(square, tilt).value;
                assert!((turned / expected - 1.0).abs() < 1e-6, "{r} {square}");
            }
        }
    }

    /// Texture moves intensity between directions and makes none.
    #[test]
    fn the_mean_over_all_directions_is_one() {
        let (u, w) = crate::engine::sampling::gauss_legendre(200);
        for (density, coefficients) in LAWS {
            for coefficient in coefficients {
                let law = Law::new(density, coefficient);
                for axis in AXES {
                    for two_theta in [5.0, 60.0, 175.0] {
                        let tilt = axis.tilt(two_theta);
                        let sum: f64 = (u.iter().zip(w))
                            .map(|(u, w)| (0.5 * (u + 1.0), w))
                            .map(|(u, w)| w * law.about(u * u, axis, tilt).value)
                            .sum();
                        let what = format!("{density:?} {coefficient} {axis:?} {two_theta} {sum}");
                        assert!((sum - 1.0).abs() < 1e-4, "{what}");
                    }
                }
            }
        }
    }

    /// ∫ exp(G α²) sin α dα over a quarter turn is 1 for G = 0 and its slope there
    /// ∫ α² sin α dα = π - 2.
    #[test]
    fn the_exponential_mean_is_the_integral() {
        let [mean, slope] = PoleDensity::exponential_mean(0.0);
        assert!((mean - 1.0).abs() < 1e-12 && (slope - (PI - 2.0)).abs() < 1e-12);
        let sharp = PoleDensity::exponential_mean(-50.0)[0];
        // ∫ exp(-g α²) (α - α³/6 + α⁵/120 - …) dα = 1/2g - 1/12g² + 1/120g³ - …
        let expected = 1.0 / 100.0 - 1.0 / 30000.0 + 1.0 / 1.5e7;
        assert!((sharp / expected - 1.0).abs() < 1e-5, "{sharp}");
    }

    #[test]
    fn march_matches_finite_differences() {
        for axis in AXES {
            for r in [0.4, 1.0, 2.5] {
                let march = March::new(0, &phase(), [1, 0, 2], axis, r).unwrap();
                check_at(&format!("{axis:?} {r}"), &RAY, &[r], &|ray, v| {
                    march.intensity(ray, v).unwrap()
                });
            }
        }
    }

    fn part(direction: [i32; 3], coefficient: f64, share: f64) -> PoleShare {
        let poles = Poles {
            direction,
            coefficient,
        };
        PoleShare { poles, share }
    }

    #[test]
    fn a_mixture_matches_finite_differences() {
        for (density, [low, _, high]) in LAWS {
            let parts = [part([1, 0, 2], low, 0.3), part([0, 1, 0], high, 0.2)];
            for rest in [None, Some(part([0, 0, 1], 0.8 * high, 0.0).poles)] {
                for axis in AXES {
                    let mixture =
                        TextureMixture::new(0, &phase(), axis, density, &parts, rest).unwrap();
                    let values: Vec<f64> =
                        (mixture.parameters().iter()).map(|p| p.default).collect();
                    let name = format!("{density:?} {axis:?} {}", rest.is_some());
                    check_at(&name, &RAY, &values, &|ray, v| {
                        mixture.intensity(ray, v).unwrap()
                    });
                }
            }
        }
    }

    #[test]
    fn a_mixture_of_one_is_march() {
        let march = March::new(0, &phase(), [1, 0, 2], TextureAxis::Spindle, 0.6).unwrap();
        let of = |parts: &[PoleShare], rest| {
            let (axis, density) = (TextureAxis::Spindle, PoleDensity::March);
            let mixture = TextureMixture::new(0, &phase(), axis, density, parts, rest).unwrap();
            let values: Vec<f64> = mixture.parameters().iter().map(|p| p.default).collect();
            mixture.intensity(&RAY, &values).unwrap().value
        };
        let expected = march.intensity(&RAY, &[0.6]).unwrap().value;
        assert!((of(&[part([1, 0, 2], 0.6, 1.0)], None) - expected).abs() < 1e-12);
        let half = 0.5 * (1.0 + expected);
        assert!((of(&[part([1, 0, 2], 0.6, 0.5)], None) - half).abs() < 1e-12);
        let rest = Some(part([1, 0, 2], 0.6, 0.0).poles);
        assert!((of(&[part([1, 0, 0], 0.3, 0.0)], rest) - expected).abs() < 1e-12);
    }

    #[test]
    fn shares_above_one_and_wild_coefficients_are_refused() {
        for parts in [
            vec![],
            vec![part([1, 0, 0], 0.5, 0.7), part([0, 1, 0], 0.5, 0.4)],
            vec![part([1, 0, 0], 0.5, -0.1)],
            vec![part([1, 0, 0], 0.0, 0.5)],
            vec![part([0, 0, 0], 0.5, 0.5)],
        ] {
            let (axis, density) = (TextureAxis::Beam, PoleDensity::March);
            let found = TextureMixture::new(0, &phase(), axis, density, &parts, None);
            assert!(found.is_err(), "{parts:?}");
        }
    }

    #[test]
    fn a_single_orientation_leaves_the_orders_of_its_planes() {
        let only = Oriented::new(0, &phase(), [1, 0, 2]).unwrap();
        let of = |hkl| {
            let ray = Ray { hkl, ..RAY };
            only.intensity(&ray, &[]).unwrap().value
        };
        assert_eq!(of([-2.0, 0.0, -4.0]), 1.0);
        assert!(of([1.0, 0.0, 1.0]) < 1.0e-100 && of([1.0, 0.0, 3.0]) < 1.0e-100);
    }
}
