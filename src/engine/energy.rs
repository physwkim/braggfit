//! A detector that measures the energy of X-rays at a scattering angle that stays: every reflection
//! has its own wavelength λ = 2 d sin θ.

use std::f64::consts::PI;
use std::ops::Range;

use phasesmith_core::GridView;
use serde::{Deserialize, Serialize};

use crate::engine::anomalous::HC;
use crate::engine::axial::Axial;
use crate::engine::background::Momenta;
use crate::engine::model::{Phase, Setup};
use crate::engine::sampling::Nodes;
use crate::engine::shapes::{Drawn, Samples, Voigt, accumulate, thompson_cox_hastings};
use crate::engine::terms::{
    Condition, Effect, FixedAngle, Parameter, Peaks, Profile, PseudoVoigt, Ray, Shape, Term,
    TermSpec, Widths,
};
use crate::engine::tof::{Cylinder, IncidentSpectrum, Spectrum, for_angles, through_plate};
use crate::engine::{EngineError, upstream};

/// Of the gain in the parameters of an [`EnergyDetector`].
pub(crate) const GAIN: &str = "pattern/gain";

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum SpecimenShape {
    /// In the plane of scattering; `size_mm` is its radius, `pattern/radius`.
    Cylinder,
    /// Perpendicular to the beam; `size_mm` is its thickness, `pattern/thickness`.
    Plate,
}

/// Absorption in the specimen by the energy.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct EnergyAbsorption {
    pub shape: SpecimenShape,
    pub size_mm: f64,
    /// Energy (keV) and linear attenuation coefficient (1/mm), of straight lines between their
    /// logarithms. An edge is the same energy twice.
    pub coefficients: Vec<[f64; 2]>,
}

/// exp(Σ cᵢ Tᵢ(x)), i = 1 to `terms`, where x goes from -1 to 1 over `range` and Tᵢ are Chebyshev
/// polynomials; its ends stay beyond the range. The cᵢ are `pattern/spectrum/i`, at first 0, and the
/// constant is part of the scale.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SpectrumCurve {
    /// keV, or µs in a pattern of times.
    pub range: [f64; 2],
    pub terms: usize,
}

impl SpectrumCurve {
    /// What it needs and has not.
    pub(crate) fn lacks(&self) -> Option<String> {
        let [low, high] = self.range;
        if !(low > 0.0 && low < high && high.is_finite()) {
            return Some("a growing range for the curve of its spectrum".into());
        }
        (!(1..=MOST_TERMS).contains(&self.terms))
            .then(|| format!("1 to {MOST_TERMS} terms in the curve of its spectrum"))
    }

    pub(crate) fn parameters(&self) -> impl Iterator<Item = Parameter> {
        (1..=self.terms).map(|i| Parameter {
            intensity_only: true,
            ..Parameter::new(&format!("{SPECTRUM}{i}"), 0.0)
        })
    }

    /// The factor at a place of the axis with its slopes by the coefficients, which begin at
    /// `first` of `values`, and its slope by the place.
    pub(crate) fn factor(&self, at: f64, first: usize, values: &[f64]) -> (Effect, f64) {
        let [low, high] = self.range;
        let inside = at.clamp(low, high);
        let x = (2.0 * inside - low - high) / (high - low);
        let mut effect = Effect::constant(0.0, values.len());
        // T and T′ of the last two degrees.
        let ([mut before, mut now], [mut slope_before, mut slope_now]) = ([1.0, x], [0.0, 1.0]);
        let (mut log, mut slope) = (0.0, 0.0);
        for (i, value) in values.iter().enumerate().skip(first).take(self.terms) {
            log += value * now;
            slope += value * slope_now;
            effect.by_parameters[i] = now;
            let next = 2.0 * x * now - before;
            let slope_next = 2.0 * (now + x * slope_now) - slope_before;
            (before, now) = (now, next);
            (slope_before, slope_now) = (slope_now, slope_next);
        }
        effect.value = log.exp();
        for by in &mut effect.by_parameters[first..first + self.terms] {
            *by *= effect.value;
        }
        let by_place = match inside == at {
            true => effect.value * slope * 2.0 / (high - low),
            false => 0.0,
        };
        (effect, by_place)
    }
}

/// [`TermSpec::EnergyDispersive`], which makes a pattern one of energies: `two_theta` of its data
/// are then keV, and the only one of [`Setup::lines`] is not used.
///
/// Position zero + gain E + gain2 E² with E = hc/(2 d sin θ); Gaussian variance sigma0 +
/// sigma1 E + sigma2 E² (keV²), for the noise of the detector, its counting of charges (Fano, Phys.
/// Rev. 72 (1947) 26) and the divergence; Lorentzian FWHM gamma0 + gamma1 E (keV); all these under
/// `pattern/`. A phase with [`Phase::own_widths`] has five of these of its own that add to them.
/// Polarization is constant along the pattern and part of the scale.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct EnergyDispersive {
    /// Scattering angle of the detector (degrees).
    pub two_theta: f64,
    /// Energy (keV) and photons per keV that the detector would count of the beam, for data that
    /// are not divided by them; between them a cubic spline of the logarithm.
    #[serde(default)]
    pub spectrum: Option<Vec<[f64; 2]>>,
    /// A refinable factor of the spectrum, or all of it without a table.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub curve: Option<SpectrumCurve>,
    #[serde(default)]
    pub absorption: Option<EnergyAbsorption>,
}

impl EnergyDispersive {
    #[must_use]
    pub fn new(two_theta: f64) -> Self {
        Self {
            two_theta,
            spectrum: None,
            curve: None,
            absorption: None,
        }
    }

    /// That of a pattern, if it is one.
    #[must_use]
    pub fn of(setup: &Setup) -> Option<Self> {
        setup.terms.iter().find_map(|term| match term.spec() {
            Some(TermSpec::EnergyDispersive(detector)) => Some(detector),
            _ => None,
        })
    }

    pub(crate) fn check(setup: &Setup) -> Result<(), EngineError> {
        let other = !setup.radiation.is_x_ray();
        let sized = setup.phases.iter().any(|phase| phase.particle_um.is_some());
        let refused = [
            (other, "neutrons or electrons"),
            (sized, "a correction for microabsorption"),
        ];
        let first = refused.iter().find(|(is, _)| *is).map(|(_, what)| *what);
        match first.or_else(|| for_angles(setup)) {
            Some(what) => Err(EngineError::Unsupported(format!(
                "an energy-dispersive pattern cannot have {what}"
            ))),
            None => Ok(()),
        }
    }
}

/// ln μ by ln E.
#[derive(Debug)]
struct Attenuation(Vec<[f64; 2]>);

impl Attenuation {
    fn new(points: &[[f64; 2]]) -> Result<Self, EngineError> {
        let positive = points.iter().flatten().all(|v| *v > 0.0 && v.is_finite());
        let rising = points.windows(2).all(|pair| pair[0][0] <= pair[1][0]);
        let several = (points.first().zip(points.last())).is_some_and(|(a, b)| a[0] < b[0]);
        if !(positive && rising && several) {
            return Err(EngineError::Unsupported(
                "attenuation coefficients need two energies or more in growing order, an edge \
                 as the same one twice, and positive values"
                    .into(),
            ));
        }
        Ok(Self(points.iter().map(|p| p.map(f64::ln)).collect()))
    }

    fn range(&self) -> [f64; 2] {
        [self.0[0][0].exp(), self.0[self.0.len() - 1][0].exp()]
    }

    /// μ and d ln μ/d ln E; μ of the ends stays beyond them.
    fn at(&self, energy: f64) -> [f64; 2] {
        let x = energy.ln();
        let points = &self.0;
        let i = points.partition_point(|p| p[0] < x);
        if i == 0 || i == points.len() {
            return [points[i.min(points.len() - 1)][1].exp(), 0.0];
        }
        let ([x0, y0], [x1, y1]) = (points[i - 1], points[i]);
        let slope = (y1 - y0) / (x1 - x0);
        [(y0 + slope * (x - x0)).exp(), slope]
    }
}

/// The term of [`TermSpec::EnergyDispersive`].
#[derive(Debug)]
pub struct EnergyDetector {
    spec: EnergyDispersive,
    spectrum: Option<Spectrum>,
    absorption: Option<(Attenuation, SpecimenShape, Cylinder)>,
    /// Least and greatest energy of the data, where the conditions hold.
    range: Option<[f64; 2]>,
    /// Those with [`Phase::own_widths`]: position, name and where their parameters begin.
    phases: Vec<(usize, String, usize)>,
    /// Whether a phase has none of its own.
    alone: bool,
}

/// Positions among the parameters.
const SIGMA: usize = 3;
const GAMMA: usize = 6;
const SIZE: usize = 8;

/// Of the coefficients of a [`SpectrumCurve`] in the parameters of an [`EnergyDetector`].
pub(crate) const SPECTRUM: &str = "pattern/spectrum/";
const MOST_TERMS: usize = 8;

impl EnergyDetector {
    /// # Errors
    ///
    /// When a number has no meaning.
    pub fn new(spec: &EnergyDispersive) -> Result<Self, EngineError> {
        let refuse = |what: &str| {
            Err(EngineError::Unsupported(format!(
                "an energy-dispersive detector needs {what}"
            )))
        };
        if !(spec.two_theta > 0.0 && spec.two_theta < 180.0) {
            return refuse("a scattering angle between 0 and 180°");
        }
        if let Some(absorption) = &spec.absorption {
            if !(absorption.size_mm > 0.0 && absorption.size_mm.is_finite()) {
                return refuse("a positive size of the specimen");
            }
            if absorption.shape == SpecimenShape::Plate && (spec.two_theta - 90.0).abs() < 1.0 {
                return refuse("an angle away from 90° when the specimen is a plate");
            }
        }
        if let Some(what) = spec.curve.and_then(|curve| curve.lacks()) {
            return refuse(&what);
        }
        let spectrum = spec.spectrum.clone().map(IncidentSpectrum::Table);
        let absorption = spec.absorption.as_ref().map(|absorption| {
            let attenuation = Attenuation::new(&absorption.coefficients)?;
            let cylinder = Cylinder::new(spec.two_theta);
            Ok::<_, EngineError>((attenuation, absorption.shape, cylinder))
        });
        Ok(Self {
            spectrum: spectrum.as_ref().map(Spectrum::new).transpose()?,
            absorption: absorption.transpose()?,
            spec: spec.clone(),
            range: None,
            phases: Vec::new(),
            alone: true,
        })
    }

    /// Gives those of `phases` that have widths of their own the parameters of them.
    pub(crate) fn with_phases(mut self, phases: &[Phase]) -> Self {
        let first = self.of_pattern().len();
        let own = phases.iter().enumerate().filter(|(_, p)| p.own_widths);
        self.phases = (own.enumerate())
            .map(|(i, (p, phase))| (p, phase.name.clone(), first + i * (SIZE - SIGMA)))
            .collect();
        self.alone = phases.len() > self.phases.len() || phases.is_empty();
        self
    }

    /// For data from `first` to `last` keV.
    pub(crate) fn over(mut self, [first, last]: [f64; 2]) -> Result<Self, EngineError> {
        if first <= 0.0 {
            return Err(EngineError::Unsupported(format!(
                "an energy of {first} keV"
            )));
        }
        let tables = [
            (
                "incident spectrum",
                self.spectrum.as_ref().map(Spectrum::range),
            ),
            (
                "curve of the incident spectrum",
                self.spec.curve.map(|curve| curve.range),
            ),
            (
                "table of attenuation coefficients",
                self.absorption.as_ref().map(|(table, ..)| table.range()),
            ),
        ];
        for (what, range) in tables {
            if let Some([low, high]) = range
                && !(low <= first * (1.0 + 1.0e-9) && last <= high * (1.0 + 1.0e-9))
            {
                return Err(EngineError::Unsupported(format!(
                    "the {what} goes from {low:.3} to {high:.3} keV and the data from {first} to \
                     {last} keV"
                )));
            }
        }
        self.range = Some([first, last]);
        Ok(self)
    }

    /// keV
    fn energy(&self, ray: &Ray) -> f64 {
        1.0e-3 * HC / ray.line.wavelength
    }

    /// The energy of a line at this place of the axis.
    fn arriving(channel: f64, values: &[f64]) -> Result<f64, EngineError> {
        let [zero, gain, bend] = [values[0], values[1], values[2]];
        let (height, root) = (channel - zero, gain * gain + 4.0 * bend * (channel - zero));
        let energy = 2.0 * height / (gain + root.max(0.0).sqrt());
        if !(gain > 0.0 && root > 0.0 && energy > 0.0) {
            return Err(EngineError::Unsupported(format!(
                "the calibration (zero, gain, gain2) has no energy for {channel} keV"
            )));
        }
        Ok(energy)
    }

    fn position(energy: f64, values: &[f64]) -> Effect {
        let mut position = Effect::constant(0.0, values.len());
        let square = energy * energy;
        position.value = values[0] + values[1] * energy + values[2] * square;
        position.by_wavelength = -values[1] * energy - 2.0 * values[2] * square;
        position.by_parameters[..SIGMA].copy_from_slice(&[1.0, energy, square]);
        position
    }

    fn curve(&self, energy: f64, values: &[f64]) -> Option<Effect> {
        let first = SIZE + usize::from(self.absorption.is_some());
        let (mut effect, by_energy) = self.spec.curve?.factor(energy, first, values);
        effect.by_wavelength = -by_energy * energy;
        Some(effect)
    }

    fn absorbed(&self, energy: f64, values: &[f64]) -> Option<Effect> {
        let (attenuation, shape, cylinder) = self.absorption.as_ref()?;
        let [mu, by_energy] = attenuation.at(energy);
        let size = values[SIZE];
        let [value, slope] = match shape {
            SpecimenShape::Cylinder => {
                let [value, slope, _] = cylinder.transmission(mu * size, 0.0);
                [value, slope]
            }
            SpecimenShape::Plate => through_plate(mu * size, self.spec.two_theta),
        };
        let mut effect = Effect::constant(value, values.len());
        effect.by_wavelength = -slope * mu * size * by_energy;
        effect.by_parameters[SIZE] = slope * mu;
        Some(effect)
    }

    fn of_pattern(&self) -> Vec<Parameter> {
        let mut all = vec![
            Parameter::new("pattern/zero", 0.0),
            Parameter::new(GAIN, 1.0),
            Parameter::new("pattern/gain2", 0.0),
            // Germanium: FWHM 0.15 keV without photons, and 0.13 of 2.96 eV per pair.
            Parameter::new("pattern/sigma0", 4.0e-3),
            Parameter::new("pattern/sigma1", 3.8e-4),
            Parameter::new("pattern/sigma2", 0.0),
            Parameter::new("pattern/gamma0", 0.0),
            Parameter::new("pattern/gamma1", 0.0),
        ];
        if let Some(absorption) = &self.spec.absorption {
            let name = match absorption.shape {
                SpecimenShape::Cylinder => "pattern/radius",
                SpecimenShape::Plate => "pattern/thickness",
            };
            all.push(Parameter {
                limits: [0.0, f64::INFINITY],
                intensity_only: true,
                caution: Some(format!(
                    "{name} is refined: it is hardly separable from the displacement parameters; \
                     better fix it at a measured value"
                )),
                ..Parameter::new(name, absorption.size_mm)
            });
        }
        all.extend(self.spec.curve.iter().flat_map(SpectrumCurve::parameters));
        all
    }
}

impl FixedAngle for EnergyDetector {
    fn two_theta(&self) -> f64 {
        self.spec.two_theta
    }

    fn grows_with_spacing(&self) -> bool {
        false
    }

    fn shortest(
        &self,
        [_, last]: [f64; 2],
        margin: f64,
        values: &[f64],
    ) -> Result<f64, EngineError> {
        let energy = Self::arriving(last + margin, values)?;
        Ok(1.0e-3 * HC / energy / self.wavelength(1.0))
    }

    fn place(&self, ray: &Ray) -> [f64; 2] {
        let energy = self.energy(ray);
        let spacing = ray.line.wavelength / self.wavelength(1.0);
        [energy, -energy / spacing]
    }

    fn places(&self, [first, last]: [f64; 2], values: &[f64]) -> Result<[f64; 2], EngineError> {
        // A detector may begin below the zero of its calibration.
        let low = Self::arriving(first, values).unwrap_or(0.0);
        Ok([low, Self::arriving(last, values)?])
    }

    fn momenta(&self, x: &[f64], values: &[f64]) -> Result<Momenta, EngineError> {
        Momenta::new(x, |channel| {
            // A detector may begin below the zero of its calibration.
            let Ok(energy) = Self::arriving(channel, values) else {
                return Ok((0.0, Vec::new()));
            };
            let q = 2.0 * PI * self.wavelength(1.0) * energy / (1.0e-3 * HC);
            let at = Self::position(energy, values);
            let by = at.by_parameters.iter().map(|by| q * by / at.by_wavelength);
            Ok((q, by.collect()))
        })
    }

    /// ΔE per degree of Δ2θ that a term about the specimen gives at the angle of the detector, for
    /// a change of d: Δ2θ = -2 tan θ Δd/d and ΔE = -E Δd/d.
    fn per_degree(&self, ray: &Ray, values: &[f64]) -> Effect {
        let mut effect = Effect::constant(0.0, values.len());
        let tan = (0.5 * self.spec.two_theta).to_radians().tan();
        let factor = self.energy(ray) / (2.0 * tan).to_degrees();
        effect.value = factor * values[1];
        effect.by_wavelength = -effect.value;
        effect.by_parameters[1] = factor;
        effect
    }
}

impl Term for EnergyDetector {
    fn spec(&self) -> Option<TermSpec> {
        Some(TermSpec::EnergyDispersive(self.spec.clone()))
    }

    fn parameters(&self) -> Vec<Parameter> {
        let mut all = self.of_pattern();
        for (_, phase, _) in &self.phases {
            for at in SIGMA..SIZE {
                let name = all[at].name.replacen("pattern", phase, 1);
                all.push(Parameter::new(&name, 0.0));
            }
        }
        all
    }

    /// Positive widths over the data.
    fn conditions(&self, _values: &[f64]) -> Vec<Condition> {
        const INTERVALS: i32 = 8;
        let Some([low, high]) = self.range else {
            return Vec::new();
        };
        let names = self.parameters();
        let own = self.phases.iter().map(|(_, phase, start)| {
            let who = format!(" of the pattern and {phase} together");
            (Some(*start), who)
        });
        let whose: Vec<_> = (self.alone.then(|| (None, String::new())).into_iter())
            .chain(own)
            .collect();
        let mut all = Vec::new();
        for i in 0..=INTERVALS {
            let energy = low * (high / low).powf(f64::from(i) / f64::from(INTERVALS));
            for (what, first, factors) in [
                (
                    "Gaussian variance (sigma0, sigma1, sigma2)",
                    SIGMA,
                    &[1.0, energy, energy * energy][..],
                ),
                ("Lorentzian width (gamma0, gamma1)", GAMMA, &[1.0, energy]),
            ] {
                for (own, who) in &whose {
                    let firsts =
                        (std::iter::once(first)).chain(own.map(|start| start + first - SIGMA));
                    let named = firsts.flat_map(|first| names[first..].iter().zip(factors));
                    all.push(Condition {
                        offset: 0.0,
                        terms: named.map(|(p, c)| (p.name.clone(), *c)).collect(),
                        beside: Vec::new(),
                        slack: 1.0e-9,
                        broken: format!("the {what}{who} is not positive at {energy:.3} keV"),
                    });
                }
            }
        }
        all
    }

    /// d² times the spectrum and the absorption: the λ⁴ of the Laue method at a constant angle, as
    /// in [`crate::engine::Bank`], and dλ = λ² dE/hc.
    fn intensity(&self, ray: &Ray, values: &[f64]) -> Option<Effect> {
        let energy = self.energy(ray);
        let all = 0..values.len();
        let d = ray.line.wavelength / self.wavelength(1.0);
        let mut total = Effect::constant(d * d, values.len());
        total.by_wavelength = 2.0 * total.value;
        if let Some(spectrum) = &self.spectrum {
            let [value, slope] = spectrum.at(energy);
            let mut incident = Effect::constant(value, values.len());
            incident.by_wavelength = -slope * energy;
            total = total.times(&incident, &all);
        }
        if let Some(curve) = self.curve(energy, values) {
            total = total.times(&curve, &all);
        }
        if let Some(absorbed) = self.absorbed(energy, values) {
            total = total.times(&absorbed, &all);
        }
        Some(total)
    }

    fn shift(&self, ray: &Ray, values: &[f64]) -> Option<Effect> {
        Some(Self::position(self.energy(ray), values))
    }

    fn widths(&self, ray: &Ray, values: &[f64]) -> Option<Widths> {
        let energy = self.energy(ray);
        let own = self.phases.iter().find(|(p, ..)| *p == ray.phase);
        let sum = |first: usize, factors: &[f64]| {
            let mut effect = Effect::constant(0.0, values.len());
            let own = own.map(|(.., start)| start + first - SIGMA);
            for first in std::iter::once(first).chain(own) {
                for ((i, factor), power) in factors.iter().enumerate().zip([0.0, 1.0, 2.0]) {
                    let part = values[first + i] * factor;
                    effect.value += part;
                    effect.by_wavelength -= power * part;
                    effect.by_parameters[first + i] = *factor;
                }
            }
            effect.not_negative(1.0e-9)
        };
        Some(Widths {
            variance: sum(SIGMA, &[1.0, energy, energy * energy]),
            lorentzian: sum(GAMMA, &[1.0, energy]),
            form: None,
        })
    }
}

/// The pseudo-Voigt of Thompson, Cox & Hastings on an axis without an end.
pub(crate) struct Plain {
    /// Variance (keV²) every peak has besides its own.
    pub floor: f64,
}

impl Shape for Plain {
    fn parameters(&self) -> Vec<Parameter> {
        Vec::new()
    }

    fn end(&self, position: f64, _: &[f64]) -> Option<f64> {
        Some(position)
    }

    fn fwhm(
        &self,
        position: f64,
        widths: &Widths,
        values: &[f64],
    ) -> Result<[f64; 2], EngineError> {
        let plain = PseudoVoigt::plain(self.floor);
        plain.fwhm(position, widths, values)
    }

    fn voigt(
        &self,
        position: f64,
        widths: &Widths,
        values: &[f64],
    ) -> Result<Option<Voigt>, EngineError> {
        PseudoVoigt::plain(self.floor).voigt(position, widths, values)
    }

    fn warning(&self, _: f64, _: f64) -> Option<String> {
        None
    }

    fn profile(&self, nodes: &Nodes, peaks: &Peaks, _: &[f64]) -> Result<Profile, EngineError> {
        let x = nodes.x.as_slice();
        GridView::new(x).map_err(upstream)?;
        let rows = peaks.broadening.len();
        let prepare = |peak: usize| {
            let (position, widths) = (peaks.position[peak], peaks.widths[peak]);
            let [fwhm, eta] =
                thompson_cox_hastings(widths.variance.value + self.floor, widths.lorentzian.value)?;
            let chains = peaks.broadening.iter().enumerate().map(|(row, slopes)| {
                let [by_variance, by_lorentzian, ..] = slopes[peak];
                let [by_fwhm, by_eta] =
                    [fwhm, eta].map(|q| q[1] * by_variance + q[2] * by_lorentzian);
                (row, [0.0, by_fwhm, by_eta])
            });
            Ok(Drawn {
                support: 0..x.len(),
                by_position: [1.0, 0.0, 0.0],
                by_angle: [0.0; 3],
                chains: chains.collect(),
                with: Axial::new(position, [position; 2], [0.0; 2], fwhm[0], eta[0]),
            })
        };
        let draw = |drawn: &Drawn<3, Axial>, on: Range<usize>, samples: &mut Samples<3>| {
            let points = drawn.with.at(&x[on]);
            let points: Vec<_> = points.iter().map(|p| [p[0], p[1], p[5], p[6]]).collect();
            samples.extend(&points);
        };
        let accumulation = accumulate(nodes, peaks, rows, prepare, draw)?;
        Ok(Profile {
            accumulation,
            broadening: 0,
            own: rows,
        })
    }
}

#[cfg(test)]
mod tests;
