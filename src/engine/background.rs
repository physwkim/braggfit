//! Descriptions of the background besides a polynomial.

use std::f64::consts::PI;
use std::fmt::Debug;
use std::sync::Arc;

use crate::io::Pattern;
use serde::{Deserialize, Serialize};

use crate::engine::anomalous::HC;
use crate::engine::energy::{EnergyDetector, EnergyDispersive};
use crate::engine::shapes::split;
use crate::engine::terms::{FixedAngle, Parameter, TermSpec, UNLIMITED};
use crate::engine::tof::Bank;
use crate::engine::{EngineError, Setup, TimeOfFlight};

/// A background and its derivatives.
#[derive(Clone, Debug, PartialEq)]
pub struct Curve {
    pub value: Vec<f64>,
    /// In the order of [`Background::parameters`], each as long as `value`.
    pub by_parameters: Vec<Vec<f64>>,
}

/// How to make a [`Background`].
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case", deny_unknown_fields)]
pub enum BackgroundSpec {
    /// [`Points::new`]
    Points {
        points: Vec<[f64; 2]>,
        interpolation: Interpolation,
    },
    /// [`Debye::new`]
    Debye {
        wavelength: f64,
        distances: Vec<f64>,
    },
    /// [`Debye::over_times`]
    DebyeOverTime { dif_c: f64, distances: Vec<f64> },
    /// [`Debye::over_energies`]
    DebyeOverEnergy { two_theta: f64, distances: Vec<f64> },
    /// [`Measured::new`]
    Measured {
        two_theta: Vec<f64>,
        intensity: Vec<f64>,
    },
    /// [`Humps::new`]
    Peaks(Vec<Hump>),
    /// [`Inverse::new`]
    Inverse { at: f64, terms: usize },
}

impl BackgroundSpec {
    pub fn build(&self) -> Result<Arc<dyn Background>, EngineError> {
        Ok(match self {
            Self::Points {
                points,
                interpolation,
            } => Arc::new(Points::new(points, *interpolation)?),
            Self::Debye {
                wavelength,
                distances,
            } => Arc::new(Debye::new(*wavelength, distances)?),
            Self::DebyeOverTime { dif_c, distances } => {
                Arc::new(Debye::over_times(*dif_c, distances)?)
            }
            Self::DebyeOverEnergy {
                two_theta,
                distances,
            } => Arc::new(Debye::over_energies(*two_theta, distances)?),
            Self::Measured {
                two_theta,
                intensity,
            } => Arc::new(Measured::new(Pattern {
                two_theta: two_theta.clone(),
                intensity: intensity.clone(),
                sigma: None,
            })?),
            Self::Peaks(humps) => Arc::new(Humps::new(humps)?),
            Self::Inverse { at, terms } => Arc::new(Inverse::new(*at, *terms)?),
        })
    }
}

/// One part of the background. `values` are in the order of `parameters`.
pub trait Background: Debug + Send + Sync {
    fn parameters(&self) -> Vec<Parameter>;

    /// What a project file keeps of it; a project with a part that has none cannot be saved.
    fn spec(&self) -> Option<BackgroundSpec> {
        None
    }

    /// At these 2θ (degrees).
    fn evaluate(&self, two_theta: &[f64], values: &[f64]) -> Curve;

    /// For a part that goes by Q: on an axis of times or energies the calibration gives it.
    fn debye(&self) -> Option<&Debye> {
        None
    }

    /// The 2θ it was given for; what it says beyond them is a guess.
    fn range(&self) -> Option<[f64; 2]> {
        None
    }
}

fn refuse(reason: &str) -> EngineError {
    EngineError::Unsupported(format!("the background {reason}"))
}

pub(crate) fn increasing(x: &[f64]) -> bool {
    x.iter().all(|x| x.is_finite()) && x.windows(2).all(|pair| pair[0] < pair[1])
}

/// Position of the interval that holds `x`, or of the nearest one.
pub(crate) fn interval(knots: &[f64], x: f64) -> usize {
    let after = knots.partition_point(|&knot| knot <= x);
    after.clamp(1, knots.len() - 1) - 1
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Interpolation {
    Linear,
    /// Cubic spline without curvature at its two ends.
    Spline,
}

/// Heights at given 2θ, `pattern/background/point1`, …, with a curve through them. Beyond the
/// first and the last point it goes on as a straight line.
#[derive(Clone, Debug)]
pub struct Points {
    two_theta: Vec<f64>,
    heights: Vec<f64>,
    interpolation: Interpolation,
    /// Second derivative at every point, by the height of each: `curvatures[height][point]`.
    curvatures: Option<Vec<Vec<f64>>>,
}

impl Points {
    /// From at least two points (2θ, height) in the order of 2θ.
    pub fn new(points: &[[f64; 2]], interpolation: Interpolation) -> Result<Self, EngineError> {
        let two_theta: Vec<f64> = points.iter().map(|p| p[0]).collect();
        let heights: Vec<f64> = points.iter().map(|p| p[1]).collect();
        if points.len() < 2 || !increasing(&two_theta) || heights.iter().any(|y| !y.is_finite()) {
            return Err(refuse("needs two or more points with increasing 2θ"));
        }
        let curvatures = (interpolation == Interpolation::Spline).then(|| {
            let unit = |i| (0..points.len()).map(move |j| f64::from(u8::from(i == j)));
            (0..points.len())
                .map(|i| curvature(&two_theta, &unit(i).collect::<Vec<_>>()))
                .collect()
        });
        Ok(Self {
            two_theta,
            heights,
            interpolation,
            curvatures,
        })
    }
}

/// Second derivatives of the natural spline through the points: the tridiagonal equations for
/// continuous slopes, solved by elimination.
pub(crate) fn curvature(x: &[f64], y: &[f64]) -> Vec<f64> {
    let last = x.len() - 1;
    let mut upper = vec![0.0; x.len()];
    let mut m = vec![0.0; x.len()];
    for i in 1..last {
        let (before, after) = (x[i] - x[i - 1], x[i + 1] - x[i]);
        let bend = (y[i + 1] - y[i]) / after - (y[i] - y[i - 1]) / before;
        let pivot = 2.0 * (before + after) - before * upper[i - 1];
        upper[i] = after / pivot;
        m[i] = (6.0 * bend - before * m[i - 1]) / pivot;
    }
    for i in (1..last).rev() {
        m[i] -= upper[i] * m[i + 1];
    }
    m
}

/// Value and slope of the natural spline through the points, or nothing beyond the ends. `bend` is
/// its [`curvature`].
pub(crate) fn spline(x: &[f64], y: &[f64], bend: &[f64], at: f64) -> Option<[f64; 2]> {
    if !(x[0]..=x[x.len() - 1]).contains(&at) {
        return None;
    }
    let i = interval(x, at);
    let step = x[i + 1] - x[i];
    let b = (at - x[i]) / step;
    let a = 1.0 - b;
    let sixth = step * step / 6.0;
    Some([
        a * y[i]
            + b * y[i + 1]
            + ((a * a * a - a) * bend[i] + (b * b * b - b) * bend[i + 1]) * sixth,
        (y[i + 1] - y[i]) / step
            + ((3.0 * b * b - 1.0) * bend[i + 1] - (3.0 * a * a - 1.0) * bend[i]) * step / 6.0,
    ])
}

impl Background for Points {
    fn spec(&self) -> Option<BackgroundSpec> {
        let points = self.two_theta.iter().zip(&self.heights);
        Some(BackgroundSpec::Points {
            points: points.map(|(&x, &y)| [x, y]).collect(),
            interpolation: self.interpolation,
        })
    }

    fn parameters(&self) -> Vec<Parameter> {
        let heights = self.heights.iter().enumerate();
        heights
            .map(|(i, &y)| Parameter::new(&format!("pattern/background/point{}", i + 1), y))
            .collect()
    }

    fn evaluate(&self, two_theta: &[f64], values: &[f64]) -> Curve {
        let knots = &self.two_theta;
        let mut by_parameters = vec![vec![0.0; two_theta.len()]; knots.len()];
        for (at, &x) in two_theta.iter().enumerate() {
            let i = interval(knots, x);
            let step = knots[i + 1] - knots[i];
            let b = (x - knots[i]) / step;
            let a = 1.0 - b;
            by_parameters[i][at] += a;
            by_parameters[i + 1][at] += b;
            let Some(curvatures) = &self.curvatures else {
                continue;
            };
            let sixth = step * step / 6.0;
            let (left, right) = if b < 0.0 {
                // The slope at the first point, continued.
                (-2.0 * b * sixth, -b * sixth)
            } else if a < 0.0 {
                (-a * sixth, -2.0 * a * sixth)
            } else {
                ((a * a * a - a) * sixth, (b * b * b - b) * sixth)
            };
            for (total, m) in by_parameters.iter_mut().zip(curvatures) {
                total[at] += left * m[i] + right * m[i + 1];
            }
        }
        let mut value = vec![0.0; two_theta.len()];
        for (row, height) in by_parameters.iter().zip(values) {
            for (total, share) in value.iter_mut().zip(row) {
                *total += height * share;
            }
        }
        Curve {
            value,
            by_parameters,
        }
    }

    fn range(&self) -> Option<[f64; 2]> {
        Some([self.two_theta[0], *self.two_theta.last()?])
    }
}

/// Scattering of an amorphous part with a few well-defined distances r between atoms,
/// Σ A sin(Qr) / (Qr) with Q = 4π sin θ / λ = 2π/d: Debye, Ann. Physik 351 (1915) 809.
/// `pattern/background/debye1` and `…/distance1` (Å), … are A and r.
#[derive(Clone, Debug)]
pub struct Debye {
    axis: Momentum,
    distances: Vec<f64>,
}

/// What makes Q of a place on the axis.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Momentum {
    /// The wavelength (Å).
    Angle(f64),
    /// difC (µs/Å).
    Time(f64),
    /// The angle 2θ of the detector.
    Energy(f64),
}

impl Momentum {
    fn of(setup: &Setup) -> Self {
        match (TimeOfFlight::of(setup), EnergyDispersive::of(setup)) {
            (Some(bank), _) => Self::Time(bank.dif_c),
            (None, Some(detector)) => Self::Energy(detector.two_theta),
            (None, None) => Self::Angle(setup.wavelength()),
        }
    }

    /// With the distances of a Debye part.
    fn in_part(part: &BackgroundSpec) -> Option<(Self, &[f64])> {
        match part {
            BackgroundSpec::Debye {
                wavelength,
                distances,
            } => Some((Self::Angle(*wavelength), distances)),
            BackgroundSpec::DebyeOverTime { dif_c, distances } => {
                Some((Self::Time(*dif_c), distances))
            }
            BackgroundSpec::DebyeOverEnergy {
                two_theta,
                distances,
            } => Some((Self::Energy(*two_theta), distances)),
            _ => None,
        }
    }

    fn at(self, x: f64) -> f64 {
        match self {
            Self::Angle(wavelength) => 4.0 * PI * (0.5 * x).to_radians().sin() / wavelength,
            Self::Time(dif_c) => 2.0 * PI * dif_c / x,
            Self::Energy(two_theta) => {
                4.0 * PI * (0.5 * two_theta).to_radians().sin() * x / (1.0e-3 * HC)
            }
        }
    }
}

/// Q = 2π/d (Å⁻¹) of places on the axis of a pattern, and its slopes by the parameters that place
/// the lines there: of the bank, or those of [`Debye::PLACES`].
pub(crate) struct Momenta {
    pub q: Vec<f64>,
    pub slopes: Vec<(usize, Vec<f64>)>,
}

impl Momenta {
    /// From `one` place after the other: Q and its slopes by all parameters.
    pub fn new(
        x: &[f64],
        mut one: impl FnMut(f64) -> Result<(f64, Vec<f64>), EngineError>,
    ) -> Result<Self, EngineError> {
        let mut q = Vec::with_capacity(x.len());
        let mut slopes: Vec<(usize, Vec<f64>)> = Vec::new();
        for (point, &place) in x.iter().enumerate() {
            let (own, by) = one(place)?;
            q.push(own);
            for (i, by) in by.into_iter().enumerate().filter(|(_, by)| *by != 0.0) {
                let known = slopes.iter().position(|(other, _)| *other == i);
                let known = known.unwrap_or_else(|| {
                    slopes.push((i, vec![0.0; x.len()]));
                    slopes.len() - 1
                });
                slopes[known].1[point] = by;
            }
        }
        Ok(Self { q, slopes })
    }
}

/// What part `k` of the background of `setup` gives at a place of the axis, with `value` of the
/// parameters by name.
pub fn background_part_at(
    setup: &Setup,
    k: usize,
    at: f64,
    value: impl Fn(&str) -> Result<f64, EngineError>,
) -> Result<f64, EngineError> {
    let of = |all: Vec<Parameter>| -> Result<Vec<f64>, EngineError> {
        all.iter().map(|own| value(&own.name)).collect()
    };
    let part = &setup.background_parts[k];
    let values = of(part.parameters())?;
    let Some(debye) = part.debye() else {
        return Ok(part.evaluate(&[at], &values).value[0]);
    };
    let bank: Option<Arc<dyn FixedAngle>> = match (Bank::of(setup)?, EnergyDispersive::of(setup)) {
        (Some(bank), _) => Some(Arc::new(bank)),
        (None, Some(detector)) => Some(Arc::new(EnergyDetector::new(&detector)?)),
        (None, None) => None,
    };
    Ok(match bank {
        Some(bank) => {
            let momenta = bank.momenta(&[at], &of(bank.parameters())?)?;
            debye.at(&momenta.q, &values).0.value[0]
        }
        None => {
            let is_refined = |term: &TermSpec| *term == TermSpec::Wavelength;
            let [zero, wavelength] = Debye::PLACES;
            let wavelength = (setup.terms.iter().filter_map(|term| term.spec()))
                .any(|spec| is_refined(&spec))
                .then(|| value(wavelength))
                .transpose()?;
            let momenta = debye.momenta(&[at], value(zero)?, wavelength)?;
            debye.at(&momenta.q, &values).0.value[0]
        }
    })
}

impl Debye {
    /// What moves the lines of all phases alike over angles.
    pub(crate) const PLACES: [&str; 2] = ["pattern/zero", "pattern/wavelength"];

    /// At these 2θ, with the zero shift and, where it is refined, the wavelength.
    pub(crate) fn momenta(
        &self,
        x: &[f64],
        zero: f64,
        wavelength: Option<f64>,
    ) -> Result<Momenta, EngineError> {
        let refined = wavelength.map(Momentum::Angle);
        let axis = refined.unwrap_or(self.axis);
        Momenta::new(x, |x| {
            let at = axis.at(x - zero);
            let Momentum::Angle(wavelength) = axis else {
                return Ok((at, Vec::new()));
            };
            let half = 0.5 * (x - zero).to_radians();
            let by_zero = -2.0 * PI * half.cos() / wavelength * 1.0f64.to_radians();
            let by_wavelength = refined.map_or(0.0, |_| -at / wavelength);
            Ok((at, vec![by_zero, by_wavelength]))
        })
    }

    /// Starts from these distances with no amplitude. `wavelength` is that of the reference line.
    pub fn new(wavelength: f64, distances: &[f64]) -> Result<Self, EngineError> {
        Self::over(Momentum::Angle(wavelength), distances)
    }

    /// Alone Q of a time of flight t is 2π difC/t; in a pattern the parameters of its bank give it.
    pub fn over_times(dif_c: f64, distances: &[f64]) -> Result<Self, EngineError> {
        Self::over(Momentum::Time(dif_c), distances)
    }

    /// For a detector at the angle `two_theta`.
    pub fn over_energies(two_theta: f64, distances: &[f64]) -> Result<Self, EngineError> {
        Self::over(Momentum::Energy(two_theta), distances)
    }

    /// For the axis that the data of `setup` have.
    pub fn of(setup: &Setup, distances: &[f64]) -> Result<Self, EngineError> {
        Self::over(Momentum::of(setup), distances)
    }

    fn over(axis: Momentum, distances: &[f64]) -> Result<Self, EngineError> {
        let positive = |x: &f64| *x > 0.0 && x.is_finite();
        let (scale, what) = match axis {
            Momentum::Angle(wavelength) => (wavelength, "a wavelength"),
            Momentum::Time(dif_c) => (dif_c, "a difC"),
            Momentum::Energy(two_theta) if two_theta > 180.0 => (f64::NAN, "an angle up to 180°"),
            Momentum::Energy(two_theta) => (two_theta, "an angle"),
        };
        if !positive(&scale) || !distances.iter().all(positive) {
            return Err(refuse(&format!("needs {what} and distances above 0")));
        }
        Ok(Self {
            axis,
            distances: distances.to_vec(),
        })
    }

    /// At these Q (Å⁻¹), with the slopes by them.
    pub(crate) fn at(&self, q: &[f64], values: &[f64]) -> (Curve, Vec<f64>) {
        let mut value = vec![0.0; q.len()];
        let mut by_momentum = vec![0.0; q.len()];
        let mut by_parameters = Vec::with_capacity(values.len());
        for &[amplitude, r] in values.as_chunks::<2>().0 {
            let mut by_amplitude = Vec::with_capacity(q.len());
            let mut by_distance = Vec::with_capacity(q.len());
            for ((total, by_momentum), &q) in value.iter_mut().zip(&mut by_momentum).zip(q) {
                let (wave, slope) = sinc(q * r);
                *total += amplitude * wave;
                *by_momentum += amplitude * slope * r;
                by_amplitude.push(wave);
                by_distance.push(amplitude * slope * q);
            }
            by_parameters.push(by_amplitude);
            by_parameters.push(by_distance);
        }
        let curve = Curve {
            value,
            by_parameters,
        };
        (curve, by_momentum)
    }

    /// The parts of the background with what the axis of `setup` says now.
    pub fn renew(setup: &mut Setup) -> Result<(), EngineError> {
        let mut parts = setup.background_parts.clone();
        for part in &mut parts {
            if let Some((_, distances)) = part.spec().as_ref().and_then(Momentum::in_part) {
                *part = Arc::new(Self::of(setup, distances)?);
            }
        }
        setup.background_parts = parts;
        Ok(())
    }

    /// Whether a part of the background is over another axis than the data.
    pub(crate) fn check(setup: &Setup) -> Result<(), EngineError> {
        let own = Momentum::of(setup);
        for spec in setup.background_parts.iter().filter_map(|part| part.spec()) {
            let Some((axis, _)) = Momentum::in_part(&spec) else {
                continue;
            };
            if std::mem::discriminant(&axis) != std::mem::discriminant(&own) {
                let [has, needs] = [axis, own].map(|axis| match axis {
                    Momentum::Angle(_) => "angles",
                    Momentum::Time(_) => "times of flight",
                    Momentum::Energy(_) => "energies",
                });
                return Err(EngineError::Unsupported(format!(
                    "a Debye background over {has} in a pattern over {needs}"
                )));
            }
        }
        Ok(())
    }
}

/// sin x / x and its derivative.
fn sinc(x: f64) -> (f64, f64) {
    if x.abs() < 1.0e-2 {
        let square = x * x;
        return (
            1.0 - square / 6.0 * (1.0 - square / 20.0),
            -x / 3.0 * (1.0 - square / 10.0 * (1.0 - square / 28.0)),
        );
    }
    let (sin, cos) = x.sin_cos();
    (sin / x, (cos - sin / x) / x)
}

impl Background for Debye {
    fn spec(&self) -> Option<BackgroundSpec> {
        let distances = self.distances.clone();
        Some(match self.axis {
            Momentum::Angle(wavelength) => BackgroundSpec::Debye {
                wavelength,
                distances,
            },
            Momentum::Time(dif_c) => BackgroundSpec::DebyeOverTime { dif_c, distances },
            Momentum::Energy(two_theta) => BackgroundSpec::DebyeOverEnergy {
                two_theta,
                distances,
            },
        })
    }

    fn parameters(&self) -> Vec<Parameter> {
        let pair = |(i, &r): (usize, &f64)| {
            let name = |what| format!("pattern/background/{what}{}", i + 1);
            [
                Parameter::new(&name("debye"), 0.0),
                Parameter {
                    limits: [0.1, 100.0],
                    ..Parameter::new(&name("distance"), r)
                },
            ]
        };
        self.distances.iter().enumerate().flat_map(pair).collect()
    }

    fn evaluate(&self, two_theta: &[f64], values: &[f64]) -> Curve {
        let q: Vec<f64> = two_theta.iter().map(|x| self.axis.at(*x)).collect();
        self.at(&q, values).0
    }

    fn debye(&self) -> Option<&Debye> {
        Some(self)
    }
}

/// A measured background B, as of an empty holder: s B((1 + t) 2θ + z) + c. s, c, t and z are
/// `pattern/background/file_scale`, `…/file_offset`, `…/file_stretch` and `…/file_shift` (degrees).
/// B is interpolated linearly and keeps its end values beyond its ends.
#[derive(Clone, Debug)]
pub struct Measured {
    data: Pattern,
}

impl Measured {
    pub fn new(data: Pattern) -> Result<Self, EngineError> {
        let Pattern {
            two_theta,
            intensity,
            ..
        } = &data;
        if two_theta.len() < 2 || two_theta.len() != intensity.len() || !increasing(two_theta) {
            return Err(refuse("file needs two or more points with increasing 2θ"));
        }
        Ok(Self { data })
    }

    /// Value and slope.
    fn at(&self, x: f64) -> (f64, f64) {
        let (knots, y) = (&self.data.two_theta, &self.data.intensity);
        let i = interval(knots, x);
        let slope = (y[i + 1] - y[i]) / (knots[i + 1] - knots[i]);
        if x < knots[i] {
            (y[i], 0.0)
        } else if x > knots[i + 1] {
            (y[i + 1], 0.0)
        } else {
            (y[i] + slope * (x - knots[i]), slope)
        }
    }
}

/// One number for a whole peak, or one for the side of low x and one for the other.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(untagged)]
pub enum Sides {
    Both(f64),
    Each([f64; 2]),
}

impl Sides {
    fn numbers(&self) -> &[f64] {
        match self {
            Self::Both(one) => std::slice::from_ref(one),
            Self::Each(two) => two,
        }
    }

    pub fn numbers_mut(&mut self) -> &mut [f64] {
        match self {
            Self::Both(one) => std::slice::from_mut(one),
            Self::Each(two) => two,
        }
    }

    pub fn names(&self) -> &'static [&'static str] {
        match self {
            Self::Both(_) => &[""],
            Self::Each(_) => &["_left", "_right"],
        }
    }
}

/// A broad pseudo-Voigt peak that no phase accounts for.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Hump {
    /// On the axis of the pattern, as is the FWHM.
    pub position: f64,
    pub area: f64,
    /// Of a whole peak with that side on both.
    pub fwhm: Sides,
    /// Share of the Lorentzian.
    pub eta: Sides,
}

/// Broad peaks: `pattern/background/position1`, `…/area1`, `…/fwhm1` and `…/eta1`, …, or
/// `…/fwhm_left1` and `…/fwhm_right1` (and η) where the sides differ.
#[derive(Clone, Debug)]
pub struct Humps {
    humps: Vec<Hump>,
}

impl Humps {
    pub fn new(humps: &[Hump]) -> Result<Self, EngineError> {
        for hump in humps {
            if !hump.position.is_finite() || !hump.area.is_finite() {
                return Err(refuse("needs a position and an area for each peak"));
            }
            if !(hump.fwhm.numbers().iter()).all(|fwhm| *fwhm > 0.0 && fwhm.is_finite()) {
                return Err(refuse("needs peaks with a FWHM above 0"));
            }
            if !(hump.eta.numbers().iter()).all(|eta| (0.0..=1.0).contains(eta)) {
                return Err(refuse("needs peaks with an eta from 0 to 1"));
            }
        }
        Ok(Self {
            humps: humps.to_vec(),
        })
    }
}

impl Background for Humps {
    fn spec(&self) -> Option<BackgroundSpec> {
        Some(BackgroundSpec::Peaks(self.humps.clone()))
    }

    fn parameters(&self) -> Vec<Parameter> {
        let mut all = Vec::new();
        for (i, hump) in self.humps.iter().enumerate() {
            let mut add = |what: &str, default, limits| {
                all.push(Parameter {
                    limits,
                    ..Parameter::new(&format!("pattern/background/{what}{}", i + 1), default)
                });
            };
            add("position", hump.position, UNLIMITED);
            add("area", hump.area, UNLIMITED);
            // A narrower one would fall between the points and be lost to the fit.
            let least = |fwhm: f64| [0.01 * fwhm, f64::INFINITY];
            for (side, &fwhm) in hump.fwhm.names().iter().zip(hump.fwhm.numbers()) {
                add(&format!("fwhm{side}"), fwhm, least(fwhm));
            }
            for (side, &eta) in hump.eta.names().iter().zip(hump.eta.numbers()) {
                add(&format!("eta{side}"), eta, [0.0, 1.0]);
            }
        }
        all
    }

    fn evaluate(&self, two_theta: &[f64], mut values: &[f64]) -> Curve {
        let mut value = vec![0.0; two_theta.len()];
        let mut by_parameters = Vec::new();
        for hump in &self.humps {
            let (&[position, area], rest) = values.split_first_chunk().expect("a peak has both");
            let (fwhm, rest) = rest.split_at(hump.fwhm.numbers().len());
            let (eta, rest) = rest.split_at(hump.eta.numbers().len());
            values = rest;
            let last = |sides: &[f64]| sides[sides.len() - 1];
            let quantities = [fwhm[0], eta[0], last(fwhm), last(eta), 0.0, 0.0, 0.0];
            let mut rows = vec![Vec::with_capacity(two_theta.len()); 2 + fwhm.len() + eta.len()];
            for (total, x) in value.iter_mut().zip(two_theta) {
                let point = split(x - position, &quantities);
                *total += area * point.value;
                rows[0].push(-area * point.by_x);
                rows[1].push(point.value);
                let of_sides = [(2, fwhm.len(), 0), (2 + fwhm.len(), eta.len(), 1)];
                for (row, sides, left) in of_sides {
                    let [left, right] = [left, left + 2].map(|i| area * point.by[i]);
                    if sides == 1 {
                        rows[row].push(left + right);
                    } else {
                        rows[row].push(left);
                        rows[row + 1].push(right);
                    }
                }
            }
            by_parameters.append(&mut rows);
        }
        Curve {
            value,
            by_parameters,
        }
    }
}

/// Σ bₙ (at/x)ⁿ, `pattern/background/inverse1`, …, for a background that rises steeply towards
/// the beam: each is the height of its term at the position `at`. With `at` 1 they are B₁ to B₃
/// of FullProf's background function −3 (manual, `Nba`).
#[derive(Clone, Debug)]
pub struct Inverse {
    at: f64,
    terms: usize,
}

impl Inverse {
    pub fn new(at: f64, terms: usize) -> Result<Self, EngineError> {
        if !(at > 0.0 && at.is_finite() && (1..=6).contains(&terms)) {
            return Err(refuse(
                "in inverse powers needs a position above 0 and 1 to 6 terms",
            ));
        }
        Ok(Self { at, terms })
    }
}

impl Background for Inverse {
    fn spec(&self) -> Option<BackgroundSpec> {
        Some(BackgroundSpec::Inverse {
            at: self.at,
            terms: self.terms,
        })
    }

    fn parameters(&self) -> Vec<Parameter> {
        (1..=self.terms)
            .map(|n| Parameter::new(&format!("pattern/background/inverse{n}"), 0.0))
            .collect()
    }

    fn evaluate(&self, two_theta: &[f64], values: &[f64]) -> Curve {
        let mut value = vec![0.0; two_theta.len()];
        let mut by_parameters = Vec::with_capacity(self.terms);
        for (n, height) in (1..).zip(values) {
            let row: Vec<f64> = two_theta.iter().map(|x| (self.at / x).powi(n)).collect();
            for (sum, power) in value.iter_mut().zip(&row) {
                *sum += height * power;
            }
            by_parameters.push(row);
        }
        Curve {
            value,
            by_parameters,
        }
    }
}

impl Background for Measured {
    fn spec(&self) -> Option<BackgroundSpec> {
        Some(BackgroundSpec::Measured {
            two_theta: self.data.two_theta.clone(),
            intensity: self.data.intensity.clone(),
        })
    }

    fn parameters(&self) -> Vec<Parameter> {
        let parameter = |name: &str, default, limit: f64| Parameter {
            limits: [-limit, limit],
            ..Parameter::new(&format!("pattern/background/file_{name}"), default)
        };
        vec![
            parameter("scale", 1.0, f64::INFINITY),
            parameter("offset", 0.0, f64::INFINITY),
            parameter("stretch", 0.0, 0.1),
            parameter("shift", 0.0, 3.0),
        ]
    }

    fn evaluate(&self, two_theta: &[f64], values: &[f64]) -> Curve {
        let &[scale, offset, stretch, shift] = values else {
            unreachable!("as many values as parameters");
        };
        let mut value = Vec::with_capacity(two_theta.len());
        let mut rows = [const { Vec::new() }; 4];
        for &x in two_theta {
            let (y, slope) = self.at((1.0 + stretch) * x + shift);
            value.push(scale * y + offset);
            let slopes = [y, 1.0, scale * slope * x, scale * slope];
            for (row, slope) in rows.iter_mut().zip(slopes) {
                row.push(slope);
            }
        }
        Curve {
            value,
            by_parameters: rows.into(),
        }
    }

    fn range(&self) -> Option<[f64; 2]> {
        let x = &self.data.two_theta;
        Some([x[0], *x.last()?])
    }
}

/// `data` at evenly spaced points without its waves shorter than `window` points: a wave of p
/// points is multiplied by 1 - (window / p)². A straight line stays as it is. The window
/// of [`crate::engine::Setup::background_filter`] has to be much longer than a peak is wide, or the
/// background rises into the peaks.
#[must_use]
pub fn fourier_filter(data: &[f64], window: usize) -> Vec<f64> {
    let count = data.len();
    if count < 2 {
        return data.to_vec();
    }
    // Without the line the waves, which are flat at both ends, would bend a slope there.
    let middle = 0.5 * (count - 1) as f64;
    let mean = data.iter().sum::<f64>() / count as f64;
    let (mut above, mut below) = (0.0, 0.0);
    for (i, y) in data.iter().enumerate() {
        let x = i as f64 - middle;
        above += x * (y - mean);
        below += x * x;
    }
    let line = |i: usize| mean + above / below * (i as f64 - middle);
    let rest: Vec<f64> = data.iter().enumerate().map(|(i, y)| y - line(i)).collect();
    // cos(π k (2i + 1) / 2n) has 2n / k points to a wave.
    let period = 4 * count;
    let cosines: Vec<f64> = (0..period)
        .map(|i| (PI * i as f64 / (2 * count) as f64).cos())
        .collect();
    let mut smooth: Vec<f64> = (0..count).map(line).collect();
    for k in 1..count {
        let shorter = (window * k) as f64 / (2 * count) as f64;
        if shorter >= 1.0 {
            break;
        }
        let wave = || (0..count).map(|i| cosines[k * (2 * i + 1) % period]);
        let amplitude: f64 = rest.iter().zip(wave()).map(|(y, c)| y * c).sum();
        let kept = 2.0 / count as f64 * amplitude * (1.0 - shorter * shorter);
        for (total, c) in smooth.iter_mut().zip(wave()) {
            *total += kept * c;
        }
    }
    smooth
}

#[cfg(test)]
mod tests {
    use super::*;

    const KNOTS: [[f64; 2]; 5] = [
        [10.0, 50.0],
        [14.0, 30.0],
        [25.0, 22.0],
        [40.0, 25.0],
        [60.0, 10.0],
    ];

    fn defaults(background: &dyn Background) -> Vec<f64> {
        let parameters = background.parameters();
        parameters.iter().map(|p| p.default).collect()
    }

    fn compare(background: &dyn Background, values: &[f64]) {
        const STEP: f64 = 1.0e-4;
        let x: Vec<f64> = (0..37).map(|i| 7.03 + 1.53 * f64::from(i)).collect();
        let here = background.evaluate(&x, values);
        assert_eq!(here.by_parameters.len(), values.len());
        assert_eq!(background.parameters().len(), values.len());
        for (i, row) in here.by_parameters.iter().enumerate() {
            let moved = |by: f64| {
                let mut values = values.to_vec();
                values[i] += by;
                background.evaluate(&x, &values).value
            };
            let (up, down) = (moved(STEP), moved(-STEP));
            let largest = row.iter().fold(0.0_f64, |a, b| a.max(b.abs()));
            for (j, slope) in row.iter().enumerate() {
                let numeric = (up[j] - down[j]) / (2.0 * STEP);
                assert!(
                    (slope - numeric).abs() < 1e-6 * largest.max(1e-3),
                    "{i} at {}: {slope} {numeric}",
                    x[j]
                );
            }
        }
    }

    /// One spacing d, met at an angle, a time and an energy.
    #[test]
    fn a_debye_background_is_the_same_over_every_axis() {
        let (d, two_theta) = (1.3, 24.0_f64);
        let sin = (0.5 * two_theta).to_radians().sin();
        let wavelength = 2.0 * d * sin;
        let ways = [
            (Debye::new(wavelength, &[1.6]), two_theta),
            (Debye::over_times(7000.0, &[1.6]), 7000.0 * d),
            (
                Debye::over_energies(two_theta, &[1.6]),
                12.398_419_843 / wavelength,
            ),
        ];
        let x = 2.0 * PI * 1.6 / d;
        for (debye, at) in ways {
            let height = debye.unwrap().evaluate(&[at], &[50.0, 1.6]).value[0];
            assert!((height - 50.0 * x.sin() / x).abs() < 1.0e-6, "{height}");
        }
    }

    #[test]
    fn backgrounds_match_finite_differences() {
        for interpolation in [Interpolation::Linear, Interpolation::Spline] {
            let points = Points::new(&KNOTS, interpolation).unwrap();
            compare(&points, &defaults(&points));
        }
        let debye = Debye::new(1.54, &[1.6, 4.2]).unwrap();
        compare(&debye, &[30.0, 1.6, -12.0, 4.2]);
        let debye = Debye::over_times(20.0, &[1.6, 4.2]).unwrap();
        compare(&debye, &[30.0, 1.6, -12.0, 4.2]);
        let debye = Debye::over_energies(10.0, &[1.6, 4.2]).unwrap();
        compare(&debye, &[30.0, 1.6, -12.0, 4.2]);
        compare(&Inverse::new(8.0, 3).unwrap(), &[3.0, -2.0, 5.0]);
        // Smooth enough between its points for a step of 10⁻⁴ in the stretch.
        let two_theta: Vec<f64> = KNOTS.iter().map(|p| p[0]).collect();
        let measured = Measured::new(Pattern {
            two_theta,
            intensity: KNOTS.iter().map(|p| p[1]).collect(),
            sigma: None,
        })
        .unwrap();
        compare(&measured, &[1.3, 2.0, 0.01, 0.27]);
        for (fwhm, eta) in [
            (Sides::Both(12.0), Sides::Both(0.3)),
            (Sides::Each([12.0, 20.0]), Sides::Each([0.3, 0.8])),
            (Sides::Both(12.0), Sides::Each([0.3, 0.8])),
        ] {
            let [position, area] = [31.3, 400.0];
            let hump = Hump {
                position,
                area,
                fwhm,
                eta,
            };
            let humps = Humps::new(&[hump, hump]).unwrap();
            compare(&humps, &defaults(&humps));
        }
    }

    #[test]
    fn a_hump_has_its_area_and_half_its_height_at_half_its_width() {
        let hump = Hump {
            position: 50.0,
            area: 7.0,
            fwhm: Sides::Each([4.0, 8.0]),
            eta: Sides::Each([0.0, 0.0]),
        };
        let humps = Humps::new(&[hump]).unwrap();
        let at = |x: &[f64]| humps.evaluate(x, &defaults(&humps)).value;
        let x: Vec<f64> = (0..10_000).map(|i| f64::from(i) * 0.01).collect();
        let area = 0.01 * at(&x).iter().sum::<f64>();
        assert!((area - 7.0).abs() < 1.0e-6, "{area}");
        let [low, top, high] = at(&[48.0, 50.0, 54.0])[..] else {
            unreachable!()
        };
        for half in [low, high] {
            assert!((half / top - 0.5).abs() < 1.0e-12, "{half} of {top}");
        }
    }

    #[test]
    fn points_are_met_and_straight_lines_kept() {
        let knots = KNOTS.map(|p| p[0]);
        for interpolation in [Interpolation::Linear, Interpolation::Spline] {
            let points = Points::new(&KNOTS, interpolation).unwrap();
            let heights = defaults(&points);
            let met = points.evaluate(&knots, &heights).value;
            for (a, b) in met.iter().zip(&heights) {
                assert!((a - b).abs() < 1e-12 * b);
            }
            let x = [2.0, 10.0, 13.0, 33.3, 60.0, 71.0];
            let line = |x: f64| 3.0 - 0.2 * x;
            let found = points.evaluate(&x, &knots.map(line)).value;
            for (y, x) in found.iter().zip(x) {
                assert!((y - line(x)).abs() < 1e-12, "{interpolation:?} {x} {y}");
            }
            assert_eq!(points.range(), Some([10.0, 60.0]));
        }
    }

    /// The natural spline through (0, 0), (1, 1), (2, 0) is (3x - x³) / 2 up to 1.
    #[test]
    fn the_spline_is_the_natural_one() {
        let spline = |points: &[[f64; 2]], x: &[f64]| {
            let points = Points::new(points, Interpolation::Spline).unwrap();
            points.evaluate(x, &defaults(&points)).value
        };
        let three = [[0.0, 0.0], [1.0, 1.0], [2.0, 0.0]];
        let found = spline(&three, &[0.25, 0.5, 1.5, -1.0, 3.0]);
        for (y, expected) in found.iter().zip([0.3671875, 0.6875, 0.6875, -1.5, -1.5]) {
            assert!((y - expected).abs() < 1e-14, "{y} {expected}");
        }
        // Smooth: value, slope and curvature agree on both sides of every point.
        const H: f64 = 1.0e-3;
        for [x, _] in KNOTS {
            let near = [-2.0, -1.0, 0.0, 1.0, 2.0].map(|i| x + i * H);
            let y = spline(&KNOTS, &near);
            let left = (3.0 * y[2] - 4.0 * y[1] + y[0]) / (2.0 * H);
            let right = (-3.0 * y[2] + 4.0 * y[3] - y[4]) / (2.0 * H);
            assert!((left - right).abs() < 1e-5, "{x} {left} {right}");
        }
    }

    #[test]
    fn debye_waves_start_at_their_amplitude() {
        let debye = Debye::new(1.0, &[2.0]).unwrap();
        // Qr = π at sin θ = 1/8.
        let zero = 2.0 * 0.125_f64.asin().to_degrees();
        let curve = debye.evaluate(&[0.0, zero], &[5.0, 2.0]);
        assert_eq!(curve.value[0], 5.0);
        assert!(curve.value[1].abs() < 1e-14);
        // Both forms of sin x / x where they meet.
        let (below, above) = (sinc(1.0e-2 - 1e-12), sinc(1.0e-2 + 1e-12));
        assert!((below.0 - above.0).abs() < 1e-13);
        assert!((below.1 - above.1).abs() < 1e-11);
    }

    #[test]
    fn a_measured_background_is_itself_at_the_start() {
        let data = Pattern {
            two_theta: vec![10.0, 20.0, 40.0],
            intensity: vec![5.0, 7.0, 3.0],
            sigma: None,
        };
        let measured = Measured::new(data).unwrap();
        let start = defaults(&measured);
        let found = measured.evaluate(&[5.0, 10.0, 15.0, 30.0, 40.0, 50.0], &start);
        assert_eq!(found.value, [5.0, 5.0, 6.0, 5.0, 3.0, 3.0]);
        let moved = measured.evaluate(&[10.0], &[2.0, 1.0, 0.1, 4.0]);
        assert!((moved.value[0] - (2.0 * 6.0 + 1.0)).abs() < 1e-12);
    }

    #[test]
    fn what_cannot_be_is_refused() {
        for points in [
            &KNOTS[..1],
            &[[1.0, 1.0], [1.0, 2.0]],
            &[[1.0, 1.0], [f64::NAN, 2.0]],
            &[[1.0, 1.0], [2.0, f64::INFINITY]],
        ] {
            assert!(Points::new(points, Interpolation::Linear).is_err());
        }
        assert!(Debye::new(0.0, &[1.0]).is_err());
        assert!(Debye::new(1.0, &[-1.0]).is_err());
        for (fwhm, eta) in [(0.0, 0.5), (1.0, 1.1), (f64::NAN, 0.5)] {
            let hump = Hump {
                position: 1.0,
                area: 1.0,
                fwhm: Sides::Both(fwhm),
                eta: Sides::Both(eta),
            };
            assert!(Humps::new(&[hump]).is_err());
        }
        let one = Pattern {
            two_theta: vec![1.0],
            intensity: vec![1.0],
            sigma: None,
        };
        assert!(Measured::new(one).is_err());
    }

    #[test]
    fn the_filter_keeps_lines_and_long_waves_only() {
        let line: Vec<f64> = (0..501).map(|i| 3.0 - 0.01 * f64::from(i)).collect();
        for window in [0, 20, 100_000] {
            for (a, b) in fourier_filter(&line, window).iter().zip(&line) {
                assert!((a - b).abs() < 1e-12, "{window}");
            }
        }
        // Whole waves of 100 and 10 points from crest to crest have no slope.
        let wave = |points: f64| move |i: i32| (2.0 * PI * (f64::from(i) + 0.5) / points).cos();
        let (long, short) = (wave(100.0), wave(10.0));
        let both: Vec<f64> = (0..500).map(|i| long(i) + short(i)).collect();
        let kept = fourier_filter(&both, 50);
        for (i, y) in kept.iter().enumerate() {
            assert!((y - 0.75 * long(i as i32)).abs() < 1e-12, "{i} {y}");
        }
        for (a, b) in fourier_filter(&both, 0).iter().zip(&both) {
            assert!((a - b).abs() < 1e-11);
        }
        assert!(fourier_filter(&[], 5).is_empty());
        assert_eq!(fourier_filter(&[2.0], 5), [2.0]);
    }

    /// observed - calculated with sharp peaks left over, as the background is corrected with it.
    #[test]
    fn the_filter_finds_a_broad_hump_under_narrow_misfits() {
        let hump = |i: i32| 10.0 * (-(f64::from(i - 1000) / 400.0).powi(2)).exp();
        let misfit = |i: i32| match i % 200 {
            100 => 4.0,
            104 => -4.0,
            _ => 0.0,
        };
        let data: Vec<f64> = (0..2000).map(|i| hump(i) + misfit(i)).collect();
        let mut found = vec![0.0; data.len()];
        for _ in 0..5 {
            let rest: Vec<f64> = data.iter().zip(&found).map(|(a, b)| a - b).collect();
            for (total, y) in found.iter_mut().zip(fourier_filter(&rest, 150)) {
                *total += y;
            }
        }
        for (i, y) in found.iter().enumerate() {
            assert!((y - hump(i as i32)).abs() < 0.1, "{i} {y}");
        }
    }
}
