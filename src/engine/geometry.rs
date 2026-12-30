//! What the geometry of an instrument with a flat specimen does to the intensities, corrections
//! given as a curve, and shifts of one phase alone.

use std::sync::Arc;

use serde::{Deserialize, Serialize};

use crate::engine::absorption::LineAbsorption;
use crate::engine::model::Phase;
use crate::engine::terms::{Effect, PER_DEGREE, Parameter, Ray, Term, TermSpec};
use crate::engine::{EngineError, unsupported};

/// What takes the place of the Lorentz factor 1 / (sin² θ cos θ) of a powder.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum LorentzLaw {
    /// Neither it nor the polarization factor: the data have been corrected for both.
    Corrected,
    /// 1 / sin 2θ, with the polarization factor: FullProf manual (2001), eq. (3.27), for a plate
    /// in transmission with the scattering vector in its plane.
    InPlane,
}

impl LorentzLaw {
    pub(crate) fn of(terms: &[Arc<dyn Term>]) -> Option<Self> {
        terms.iter().find_map(|term| match term.spec() {
            Some(TermSpec::Lorentz { factor }) => Some(factor),
            _ => None,
        })
    }
}

/// What the specimen is; a pattern has one of them.
fn specimen(spec: &TermSpec) -> Option<&'static str> {
    Some(match spec {
        TermSpec::Capillary { .. } => "capillary",
        TermSpec::Plate { .. } => "plate",
        TermSpec::FixedIncidence { .. } => "fixed_incidence",
        TermSpec::Transmission { .. } => "transmission",
        TermSpec::Film { .. } => "film",
        _ => return None,
    })
}

/// Refuses what contradicts itself. A capillary beside a plate is older than this and stays.
pub(crate) fn check(terms: &[Arc<dyn Term>]) -> Result<(), EngineError> {
    let specs: Vec<TermSpec> = terms.iter().filter_map(|term| term.spec()).collect();
    let known: Vec<&str> = specs.iter().filter_map(specimen).collect();
    let is_new = |name: &&str| !matches!(*name, "capillary" | "plate");
    if known.len() > 1 && known.iter().any(is_new) {
        return Err(unsupported(format!(
            "the specimen is one of {}: each is the whole absorption of the pattern",
            known.join(" and ")
        )));
    }
    let laws = specs
        .iter()
        .filter(|s| matches!(s, TermSpec::Lorentz { .. }));
    if laws.count() > 1 {
        return Err(unsupported("two Lorentz factors".into()));
    }
    let (mut suortti, mut pitschke) = (false, false);
    for spec in &specs {
        suortti |= matches!(spec, TermSpec::Roughness { .. });
        pitschke |= matches!(spec, TermSpec::Pitschke { .. });
    }
    if (suortti || pitschke) && known.contains(&"transmission") {
        return Err(unsupported(
            "a rough surface of a plate that the beam passes: what it takes is part of mu_t".into(),
        ));
    }
    if pitschke && known.contains(&"fixed_incidence") {
        return Err(unsupported(
            "the rough surface of Pitschke under a fixed beam: it is derived for equal angles in \
             and out; that of Suortti takes both"
                .into(),
        ));
    }
    let is = |wanted: TermSpec| specs.contains(&wanted);
    let overflows = specs.iter().any(|s| matches!(s, TermSpec::Overflow { .. }));
    if is(TermSpec::VariableSlit) && overflows {
        return Err(unsupported(
            "a slit that keeps the illuminated length beside a beam longer than the specimen"
                .into(),
        ));
    }
    for (lines, specimen, what) in [
        (LineAbsorption::of(terms), "capillary", "an absorption"),
        (LineThickness::of(terms), "transmission", "a thickness"),
    ] {
        if !lines.is_empty() && !known.contains(&specimen) {
            return Err(unsupported(format!(
                "{what} of a further emission line needs that of the {specimen}"
            )));
        }
    }
    Ok(())
}

/// Tells the engine's own factor which law to follow; changes nothing itself.
#[derive(Debug)]
pub struct Lorentz {
    pub factor: LorentzLaw,
}

impl Term for Lorentz {
    fn spec(&self) -> Option<TermSpec> {
        Some(TermSpec::Lorentz {
            factor: self.factor,
        })
    }

    fn parameters(&self) -> Vec<Parameter> {
        Vec::new()
    }
}

/// Above 0, so that the lines of a reflection keep a ratio where the specimen hides them.
fn seen(effect: Effect) -> Effect {
    const LEAST: f64 = 1.0e-200;
    match effect.value >= LEAST {
        true => effect,
        false => Effect::constant(LEAST, effect.by_parameters.len()),
    }
}

fn of_angle(value: f64, by_two_theta: f64) -> Effect {
    Effect {
        value,
        by_two_theta,
        ..Effect::constant(0.0, 0)
    }
}

/// A divergence slit that keeps the illuminated length: the beam taken grows as sin θ.
#[derive(Debug)]
pub struct VariableSlit;

impl Term for VariableSlit {
    fn spec(&self) -> Option<TermSpec> {
        Some(TermSpec::VariableSlit)
    }

    fn parameters(&self) -> Vec<Parameter> {
        Vec::new()
    }

    fn intensity(&self, ray: &Ray, _: &[f64]) -> Option<Effect> {
        let (sin, cos) = (0.5 * ray.two_theta).to_radians().sin_cos();
        Some(of_angle(sin, cos * PER_DEGREE))
    }
}

/// Below `two_theta` a plate in symmetric reflection is shorter than the beam and takes
/// sin θ / sin θ₀ of it: FullProf manual (2001), Sent0.
#[derive(Debug)]
pub struct Overflow {
    two_theta: f64,
}

impl Overflow {
    pub fn new(two_theta: f64) -> Result<Self, EngineError> {
        if !(two_theta > 0.0 && two_theta <= 180.0) {
            return Err(unsupported(format!(
                "a specimen that holds the whole beam from {two_theta}° on"
            )));
        }
        Ok(Self { two_theta })
    }
}

impl Term for Overflow {
    fn spec(&self) -> Option<TermSpec> {
        Some(TermSpec::Overflow {
            two_theta: self.two_theta,
        })
    }

    fn parameters(&self) -> Vec<Parameter> {
        Vec::new()
    }

    fn intensity(&self, ray: &Ray, _: &[f64]) -> Option<Effect> {
        if ray.two_theta >= self.two_theta {
            return None;
        }
        let whole = (0.5 * self.two_theta).to_radians().sin();
        let (sin, cos) = (0.5 * ray.two_theta).to_radians().sin_cos();
        Some(of_angle(sin / whole, cos * PER_DEGREE / whole))
    }
}

/// An opaque plate in reflection under a beam fixed at `incidence` (degrees) to its surface:
/// 2 / (1 + sin α / sin(2θ - α)), International Tables C, sec. 6.3.3, relative to the symmetric
/// one. Nothing leaves it at 2θ ≤ α.
#[derive(Debug)]
pub struct FixedIncidence {
    incidence: f64,
}

fn incidence(degrees: f64) -> Result<f64, EngineError> {
    if degrees > 0.0 && degrees <= 90.0 {
        return Ok(degrees);
    }
    Err(unsupported(format!(
        "a beam that meets the plate at {degrees}°: it takes an angle above 0° and up to 90°"
    )))
}

impl FixedIncidence {
    pub fn new(degrees: f64) -> Result<Self, EngineError> {
        Ok(Self {
            incidence: incidence(degrees)?,
        })
    }
}

impl Term for FixedIncidence {
    fn spec(&self) -> Option<TermSpec> {
        Some(TermSpec::FixedIncidence {
            incidence: self.incidence,
        })
    }

    fn parameters(&self) -> Vec<Parameter> {
        Vec::new()
    }

    fn warnings(&self, [from, _]: [f64; 2]) -> Vec<String> {
        let hidden = from <= self.incidence;
        let say = |_| {
            format!(
                "the data begin at {from}°, where the plate at {}° hides the diffracted beam: \
                 reflections there are calculated as 0",
                self.incidence
            )
        };
        hidden.then_some(()).map(say).into_iter().collect()
    }

    fn intensity(&self, ray: &Ray, _: &[f64]) -> Option<Effect> {
        let within = self.incidence.to_radians().sin();
        let (sin, cos) = (ray.two_theta - self.incidence).to_radians().sin_cos();
        if sin <= 0.0 {
            return Some(seen(of_angle(0.0, 0.0)));
        }
        let sum = sin + within;
        let slope = 2.0 * within * cos.to_radians() / (sum * sum);
        Some(seen(of_angle(2.0 * sin / sum, slope)))
    }
}

/// A plate that the beam passes, `pattern/mu_t` attenuation lengths thick. With `incidence` the
/// beam is fixed at that angle (degrees) to the surface and leaves at 2θ + α to it; without, the
/// scattering vector stays in the plate. The mean of exp(-μ (in + out)) over the depth, times the
/// length 1 / sin α of the path in: FullProf's log of changes, 18 January 2002, relative to a plate
/// at right angles that does not absorb.
#[derive(Debug)]
pub struct Transmission {
    mu_t: f64,
    incidence: Option<f64>,
    /// The lines that have a [`LineThickness`].
    except: Vec<usize>,
}

impl Transmission {
    pub fn new(mu_t: f64, degrees: Option<f64>) -> Result<Self, EngineError> {
        Ok(Self {
            mu_t,
            incidence: degrees.map(incidence).transpose()?,
            except: Vec::new(),
        })
    }

    pub(crate) fn except(self, lines: Vec<usize>) -> Self {
        Self {
            except: lines,
            ..self
        }
    }

    fn at(&self, two_theta: f64, mu_t: f64) -> Effect {
        let Some(incidence) = self.incidence else {
            let (sin, cos) = (0.5 * two_theta).to_radians().sin_cos();
            let value = (-mu_t / cos).exp() / cos;
            return seen(Effect {
                by_parameters: vec![-value / cos],
                ..of_angle(value, value * (1.0 - mu_t / cos) * sin / cos * PER_DEGREE)
            });
        };
        let (sin, cos) = (two_theta + incidence).to_radians().sin_cos();
        if sin <= 0.0 {
            return seen(Effect::constant(0.0, 1));
        }
        let (path_in, path_out) = (1.0 / incidence.to_radians().sin(), 1.0 / sin);
        let by_angle = (-path_out * cos / sin).to_radians();
        // From the shorter path on, so that the exponent of the mean is not negative.
        let (short, long) = (path_in.min(path_out), path_in.max(path_out));
        let [mean, slope] = mean_of_decay(mu_t * (long - short));
        let decay = path_in * (-mu_t * short).exp();
        let (by_short, by_long) = (-mu_t * (mean + slope), mu_t * slope);
        let by_out = if path_out < path_in {
            by_short
        } else {
            by_long
        };
        seen(Effect {
            by_parameters: vec![decay * ((long - short) * slope - short * mean)],
            ..of_angle(decay * mean, decay * by_out * by_angle)
        })
    }
}

/// (1 - e^-x) / x and its slope.
fn mean_of_decay(x: f64) -> [f64; 2] {
    if x.abs() < 1.0e-3 {
        let value = 1.0 - x / 2.0 * (1.0 - x / 3.0 * (1.0 - x / 4.0));
        return [value, -0.5 + x / 3.0 - x * x / 8.0];
    }
    let value = -(-x).exp_m1() / x;
    [value, ((-x).exp() - value) / x]
}

impl Term for Transmission {
    fn spec(&self) -> Option<TermSpec> {
        Some(TermSpec::Transmission {
            mu_t: self.mu_t,
            incidence: self.incidence,
        })
    }

    fn parameters(&self) -> Vec<Parameter> {
        vec![thickness("pattern/mu_t".into(), self.mu_t)]
    }

    fn intensity(&self, ray: &Ray, values: &[f64]) -> Option<Effect> {
        let own = !self.except.contains(&ray.source);
        own.then(|| self.at(ray.two_theta, values[0]))
    }
}

/// `pattern/mu_t2`, the μt of a [`Transmission`] for the second of [`crate::engine::Setup::lines`],
/// `line` = 1, and so on.
#[derive(Debug)]
pub struct LineThickness {
    line: usize,
    own: Transmission,
}

impl LineThickness {
    #[must_use]
    pub fn new(line: usize, mu_t: f64) -> Self {
        let own = Transmission {
            mu_t,
            incidence: None,
            except: Vec::new(),
        };
        Self { line, own }
    }

    /// In the plate of the pattern, which stands at this angle.
    pub(crate) fn at_incidence(line: usize, mu_t: f64, incidence: Option<f64>) -> Self {
        let mut of_line = Self::new(line, mu_t);
        of_line.own.incidence = incidence;
        of_line
    }

    /// The lines that have one.
    pub(crate) fn of(terms: &[Arc<dyn Term>]) -> Vec<usize> {
        let specs = terms.iter().filter_map(|term| term.spec());
        specs
            .filter_map(|spec| match spec {
                TermSpec::LineThickness { line, .. } => Some(line),
                _ => None,
            })
            .collect()
    }
}

impl Term for LineThickness {
    fn spec(&self) -> Option<TermSpec> {
        Some(TermSpec::LineThickness {
            line: self.line,
            mu_t: self.own.mu_t,
        })
    }

    fn parameters(&self) -> Vec<Parameter> {
        let name = format!("pattern/mu_t{}", self.line + 1);
        vec![thickness(name, self.own.mu_t)]
    }

    fn intensity(&self, ray: &Ray, values: &[f64]) -> Option<Effect> {
        (ray.source == self.line).then(|| self.own.at(ray.two_theta, values[0]))
    }
}

fn thickness(name: String, default: f64) -> Parameter {
    Parameter {
        limits: [0.0, 100.0],
        intensity_only: true,
        caution: Some(format!(
            "{name} is refined: the scale and the displacement parameters imitate it"
        )),
        ..Parameter::new(&name, default)
    }
}

/// One phase of a [`Film`].
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct FilmLayer {
    /// Position in [`crate::engine::Setup::phases`].
    pub phase: usize,
    pub mu_t: f64,
}

/// Layers of single phases, from the surface down, in symmetric reflection. A phase loses
/// exp(-2 μt / sin θ) in each layer above its own, `<phase>/mu_t`, and has (1 - exp(-2 μt / sin θ))
/// / (2 μt) in its own: FullProf's log of changes, 7 April 2004.
#[derive(Debug)]
pub struct Film {
    layers: Vec<FilmLayer>,
    names: Vec<String>,
}

impl Film {
    pub fn new(layers: &[FilmLayer], phases: &[Phase]) -> Result<Self, EngineError> {
        let mut names = Vec::new();
        for layer in layers {
            let phase = phases.get(layer.phase);
            let phase =
                phase.ok_or_else(|| unsupported(format!("a layer of phase {}", layer.phase)))?;
            let name = format!("{}/mu_t", phase.name);
            if names.contains(&name) {
                return Err(unsupported(format!("two layers of phase {}", phase.name)));
            }
            names.push(name);
        }
        if layers.is_empty() {
            return Err(unsupported("a film without layers".into()));
        }
        Ok(Self {
            layers: layers.to_vec(),
            names,
        })
    }
}

impl Term for Film {
    fn spec(&self) -> Option<TermSpec> {
        Some(TermSpec::Film {
            layers: self.layers.clone(),
        })
    }

    fn parameters(&self) -> Vec<Parameter> {
        let each = self.names.iter().zip(&self.layers);
        each.map(|(name, layer)| thickness(name.clone(), layer.mu_t))
            .collect()
    }

    fn intensity(&self, ray: &Ray, values: &[f64]) -> Option<Effect> {
        let place = self.layers.iter().position(|own| own.phase == ray.phase)?;
        let (sin, cos) = (0.5 * ray.two_theta).to_radians().sin_cos();
        let path = 2.0 / sin;
        let above: f64 = values[..place].iter().sum();
        let [mean, slope] = mean_of_decay(path * values[place]);
        let decay = (-path * above).exp();
        let value = decay * mean / sin;
        let by_path = decay * (values[place] * slope - above * mean) / sin;
        let mut by_parameters = vec![0.0; values.len()];
        by_parameters[..place].fill(-path * value);
        by_parameters[place] = decay * path * slope / sin;
        let by_theta = -(value + by_path * path) * cos / sin;
        Some(seen(Effect {
            by_parameters,
            ..of_angle(value, by_theta * PER_DEGREE)
        }))
    }
}

/// A factor of the integrated intensities over the axis of the pattern: 2θ (degrees), time (µs) or
/// energy (keV). FullProf manual (2001), `CODFIL.cor`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum AngleCurve {
    /// Position and factor, with straight lines between them; the ends hold beyond.
    Points(Vec<[f64; 2]>),
    /// Coefficients of 1, x, x² …
    Polynomial(Vec<f64>),
    /// c₁ + c₂ exp(-c₃ / x²) / x⁵ + c₄ exp(-c₅ x²) + c₆ exp(-c₇ x²) …
    Maxwellian(Vec<f64>),
}

impl AngleCurve {
    /// Value and slope at `x`.
    #[must_use]
    pub fn at(&self, x: f64) -> [f64; 2] {
        match self {
            Self::Points(points) => {
                let after = points.partition_point(|p| p[0] <= x);
                if after == 0 || after == points.len() {
                    return [points[after.saturating_sub(1)][1], 0.0];
                }
                let [from, to] = [points[after - 1], points[after]];
                let slope = (to[1] - from[1]) / (to[0] - from[0]);
                [from[1] + slope * (x - from[0]), slope]
            }
            Self::Polynomial(c) => c.iter().rev().fold([0.0; 2], |[value, slope], c| {
                [value * x + c, slope * x + value]
            }),
            Self::Maxwellian(c) => {
                let mut total = [c[0], 0.0];
                let front = c[1] * (-c[2] / (x * x)).exp() / x.powi(5);
                total[0] += front;
                total[1] += front * (2.0 * c[2] / x.powi(3) - 5.0 / x);
                for pair in c[3..].as_chunks::<2>().0 {
                    let part = pair[0] * (-pair[1] * x * x).exp();
                    total[0] += part;
                    total[1] -= 2.0 * pair[1] * x * part;
                }
                total
            }
        }
    }

    fn check(&self) -> Result<(), EngineError> {
        let (is_right, needs) = match self {
            Self::Points(points) => (
                !points.is_empty()
                    && points.windows(2).all(|pair| pair[0][0] < pair[1][0])
                    && points.iter().all(|p| p[0].is_finite() && p[1] > 0.0),
                "growing positions with factors above 0",
            ),
            Self::Polynomial(c) => (!c.is_empty(), "a coefficient"),
            Self::Maxwellian(c) => (c.len() >= 3 && c.len() % 2 == 1, "3, 5, 7 … coefficients"),
        };
        let numbers = match self {
            Self::Points(points) => points.iter().flatten().all(|v| v.is_finite()),
            Self::Polynomial(c) | Self::Maxwellian(c) => c.iter().all(|v| v.is_finite()),
        };
        match is_right && numbers {
            true => Ok(()),
            false => Err(unsupported(format!(
                "a correction of the intensities that has not {needs}"
            ))),
        }
    }
}

/// Multiplies the integrated intensities by a [`AngleCurve`] at the places of the lines.
#[derive(Debug)]
pub struct IntensityCurve {
    curve: AngleCurve,
}

impl IntensityCurve {
    pub fn new(curve: AngleCurve) -> Result<Self, EngineError> {
        curve.check()?;
        Ok(Self { curve })
    }

    #[must_use]
    pub fn curve(&self) -> &AngleCurve {
        &self.curve
    }
}

impl Term for IntensityCurve {
    fn spec(&self) -> Option<TermSpec> {
        Some(TermSpec::IntensityCurve {
            curve: self.curve.clone(),
        })
    }

    fn parameters(&self) -> Vec<Parameter> {
        Vec::new()
    }

    fn warnings(&self, [from, to]: [f64; 2]) -> Vec<String> {
        let mut warnings = Vec::new();
        if let AngleCurve::Points(points) = &self.curve {
            let ends = [points[0][0], points[points.len() - 1][0]];
            if ends[0] > from || ends[1] < to {
                warnings.push(format!(
                    "the correction of the intensities goes from {} to {}, the data from {from} to \
                     {to}: beyond its ends their factors hold",
                    ends[0], ends[1]
                ));
            }
        }
        let step = (to - from) / 1000.0;
        let falls = |i: u32| self.curve.at(from + step * f64::from(i))[0] <= 0.0;
        if (0..=1000).any(falls) {
            warnings.push(
                "the correction of the intensities is 0 or below at places of the data".into(),
            );
        }
        warnings
    }

    fn along(&self, position: f64) -> Option<[f64; 2]> {
        Some(self.curve.at(position))
    }
}

/// Shifts of the lines of one phase alone, as when it lies elsewhere in the instrument:
/// `<phase>/zero` + `<phase>/shift_cos_theta` cos θ + `<phase>/shift_sin_2theta` sin 2θ, in degrees
/// 2θ, and with [`PhaseShift::with_cos_2theta`] + `<phase>/shift_cos_2theta` cos 2θ: FullProf's log
/// of changes, 7 April 2004, and manual (2001), eqs. (3.37) to (3.43).
#[derive(Debug)]
pub struct PhaseShift {
    phase: usize,
    name: String,
    cos_2theta: bool,
}

impl PhaseShift {
    /// `index` is the position of `phase` in [`crate::engine::Setup::phases`].
    #[must_use]
    pub fn new(index: usize, phase: &Phase) -> Self {
        Self {
            phase: index,
            name: phase.name.clone(),
            cos_2theta: false,
        }
    }

    /// For a phase off the axis at right angles to the beam, as [`crate::engine::Offset`] has it.
    #[must_use]
    pub fn with_cos_2theta(self) -> Self {
        Self {
            cos_2theta: true,
            ..self
        }
    }
}

impl Term for PhaseShift {
    fn spec(&self) -> Option<TermSpec> {
        Some(TermSpec::PhaseShift {
            phase: self.phase,
            cos_2theta: self.cos_2theta,
        })
    }

    fn parameters(&self) -> Vec<Parameter> {
        ["zero", "shift_cos_theta", "shift_sin_2theta"]
            .into_iter()
            .chain(self.cos_2theta.then_some("shift_cos_2theta"))
            .map(|own| Parameter::new(&format!("{}/{own}", self.name), 0.0))
            .collect()
    }

    fn shift(&self, ray: &Ray, values: &[f64]) -> Option<Effect> {
        if ray.phase != self.phase {
            return None;
        }
        let (sin, cos) = (0.5 * ray.two_theta).to_radians().sin_cos();
        let (sin_2, cos_2) = ray.two_theta.to_radians().sin_cos();
        let across = values.get(3).copied().unwrap_or(0.0);
        let mut by_parameters = vec![1.0, cos, sin_2];
        by_parameters.extend(self.cos_2theta.then_some(cos_2));
        Some(Effect {
            by_parameters,
            ..of_angle(
                values[0] + values[1] * cos + values[2] * sin_2 + across * cos_2,
                (2.0 * (values[2] * cos_2 - across * sin_2) - values[1] * sin) * PER_DEGREE,
            )
        })
    }
}

/// A shift of the lines of one phase alone over times of flight (µs) or energies (keV),
/// `<phase>/zero`. One that grows with the spacing, or with the energy, would be a change of its
/// cell.
#[derive(Debug)]
pub struct PhaseZero {
    phase: usize,
    name: String,
}

impl PhaseZero {
    /// `index` is the position of `phase` in [`crate::engine::Setup::phases`].
    #[must_use]
    pub fn new(index: usize, phase: &Phase) -> Self {
        Self {
            phase: index,
            name: format!("{}/zero", phase.name),
        }
    }
}

impl Term for PhaseZero {
    fn spec(&self) -> Option<TermSpec> {
        Some(TermSpec::PhaseZero { phase: self.phase })
    }

    fn parameters(&self) -> Vec<Parameter> {
        vec![Parameter::new(&self.name, 0.0)]
    }

    fn is_of_axis(&self) -> bool {
        true
    }

    fn shift(&self, ray: &Ray, values: &[f64]) -> Option<Effect> {
        (ray.phase == self.phase).then(|| Effect {
            by_parameters: vec![1.0],
            ..Effect::constant(values[0], 1)
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::engine::sampling::gauss_legendre;
    use crate::engine::terms::tests::{RAY, check};

    fn at(term: &dyn Term, two_theta: f64, values: &[f64]) -> f64 {
        term.intensity(&Ray { two_theta, ..RAY }, values)
            .unwrap()
            .value
    }

    fn film() -> Film {
        let layer = |phase, mu_t| FilmLayer { phase, mu_t };
        Film {
            layers: vec![layer(3, 0.2), layer(RAY.phase, 0.4), layer(4, 0.1)],
            names: ["a", "b", "c"].map(String::from).into(),
        }
    }

    #[test]
    fn the_factors_match_finite_differences() {
        let terms: [(&str, Box<dyn Term>, &[f64]); 11] = [
            ("slit", Box::new(VariableSlit), &[]),
            ("overflow", Box::new(Overflow::new(179.0).unwrap()), &[]),
            (
                "incidence",
                Box::new(FixedIncidence::new(5.0).unwrap()),
                &[],
            ),
            (
                "in the plane",
                Box::new(Transmission::new(0.0, None).unwrap()),
                &[0.7],
            ),
            (
                "through",
                Box::new(Transmission::new(0.0, Some(20.0)).unwrap()),
                &[0.7],
            ),
            (
                "through at right angles",
                Box::new(Transmission::new(0.0, Some(80.0)).unwrap()),
                &[1.4],
            ),
            ("film", Box::new(film()), &[0.2, 0.4, 0.1]),
            ("thin film", Box::new(film()), &[1e-5, 2e-5, 1e-5]),
            (
                "points",
                Box::new(
                    IntensityCurve::new(AngleCurve::Points(vec![[1.0, 1.0], [179.0, 0.4]]))
                        .unwrap(),
                ),
                &[],
            ),
            (
                "polynomial",
                Box::new(
                    IntensityCurve::new(AngleCurve::Polynomial(vec![1.0, 0.01, -2e-5])).unwrap(),
                ),
                &[],
            ),
            (
                "Maxwellian",
                Box::new(
                    IntensityCurve::new(AngleCurve::Maxwellian(vec![1.0, 1e8, 900.0, 0.5, 1e-4]))
                        .unwrap(),
                ),
                &[],
            ),
        ];
        for (name, term, values) in terms {
            check(name, values, &|two_theta, values| {
                let effect = term.intensity(&Ray { two_theta, ..RAY }, values);
                let along = term.along(two_theta);
                let along = along.map(|[value, slope]| of_angle(value, slope));
                let one = || Effect::constant(1.0, values.len());
                effect.or(along).unwrap_or_else(one)
            });
        }
        let values = [0.02, -0.03, 0.01, 0.04];
        for (cos_2theta, values) in [(false, &values[..3]), (true, &values)] {
            let shift = PhaseShift {
                phase: RAY.phase,
                name: "a".into(),
                cos_2theta,
            };
            check("shift", values, &|two_theta, values| {
                shift.shift(&Ray { two_theta, ..RAY }, values).unwrap()
            });
        }
    }

    /// The paths in and out added up over the depth.
    #[test]
    fn a_plate_is_the_mean_over_its_depth() {
        let (x, w) = gauss_legendre(40);
        let over = |f: &dyn Fn(f64) -> f64| -> f64 {
            let each = x.iter().zip(w.iter());
            each.map(|(x, w)| w * f(0.5 * (1.0 + x))).sum()
        };
        let near = |found: f64, expected: f64| {
            assert!((found / expected - 1.0).abs() < 1e-9, "{found} {expected}");
        };
        let mu_t = 0.8;
        for two_theta in [10.0f64, 45.0, 90.0] {
            for incidence in [15.0f64, 60.0] {
                let plate = Transmission::new(mu_t, Some(incidence)).unwrap();
                let s_in = 1.0 / incidence.to_radians().sin();
                let s_out = 1.0 / (two_theta + incidence).to_radians().sin();
                let expected = over(&|z| (-mu_t * (z * s_in + (1.0 - z) * s_out)).exp() * s_in);
                near(at(&plate, two_theta, &[mu_t]), expected);
            }
            let symmetric = Transmission::new(mu_t, Some(90.0 - 0.5 * two_theta)).unwrap();
            let in_plane = Transmission::new(mu_t, None).unwrap();
            near(
                at(&in_plane, two_theta, &[mu_t]),
                at(&symmetric, two_theta, &[mu_t]),
            );

            let thick = FixedIncidence::new(8.0).unwrap();
            let s_in = 1.0 / 8.0_f64.to_radians().sin();
            let s_out = 1.0 / (two_theta - 8.0).to_radians().sin();
            // ∫ exp(-μz (in + out)) dz in, over the 1/2μ of the symmetric plate.
            near(at(&thick, two_theta, &[]), 2.0 * s_in / (s_in + s_out));

            let values = [0.2, 0.4, 0.1];
            let path = 2.0 / (0.5 * two_theta).to_radians().sin();
            let own = over(&|z| (-path * (values[0] + z * values[1])).exp() * path / 2.0);
            near(at(&film(), two_theta, &values), own);
        }
    }

    #[test]
    fn a_curve_goes_straight_between_its_points() {
        let curve = AngleCurve::Points(vec![[10.0, 1.3], [20.0, 1.1], [40.0, 0.9]]);
        let near = |x: f64, value: f64| assert!((curve.at(x)[0] - value).abs() < 1e-12, "{x}");
        for (x, y) in [
            (5.0, 1.3),
            (15.0, 1.2),
            (20.0, 1.1),
            (30.0, 1.0),
            (90.0, 0.9),
        ] {
            near(x, y);
        }
        let wrong = [
            AngleCurve::Points(vec![]),
            AngleCurve::Points(vec![[2.0, 1.0], [1.0, 1.0]]),
            AngleCurve::Points(vec![[1.0, 0.0]]),
            AngleCurve::Polynomial(vec![]),
            AngleCurve::Maxwellian(vec![1.0, 1.0, 1.0, 1.0]),
            AngleCurve::Polynomial(vec![f64::NAN]),
        ];
        for curve in wrong {
            assert!(IntensityCurve::new(curve.clone()).is_err(), "{curve:?}");
        }
    }
}
