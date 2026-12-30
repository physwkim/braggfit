//! One detector bank of a time-of-flight neutron diffractometer. Its scattering angle stays, and
//! every reflection has its own wavelength λ = 2 d sin θ.

use std::collections::HashMap;
use std::f64::consts::{LN_2, PI};
use std::ops::Range;
use std::sync::{Arc, Mutex, PoisonError};

use crate::io::{Form, Resolution};
use phasesmith_core::{GridView, TofIncidentSpectrum};
use serde::{Deserialize, Serialize};

use crate::engine::absorption::{hollow_transmission, transmission};
use crate::engine::background::{Momenta, curvature, spline};
use crate::engine::energy::SpectrumCurve;
use crate::engine::instrument::ResolutionFile;
use crate::engine::model::{Line, Params, Phase, Radiation, Sampling, Setup, State};
use crate::engine::sampling::Nodes;
use crate::engine::shapes::{Along, Drawn, Samples, Voigt, accumulate, thompson_cox_hastings};
use crate::engine::tails::{BLOCK, Bare, Columns, Far, Pulse, Width, erfc, pulse};
use crate::engine::terms::{
    Condition, Effect, FixedAngle, Parameter, Peaks, Profile, PseudoVoigt, Ray, RayKind, Shape,
    Tails, Term, TermSpec, Widths,
};
use crate::engine::{EngineError, upstream};

/// Of difC in the parameters of a [`Bank`].
pub(crate) const DIF_C: &str = "pattern/difC";
/// Exponentials end where they have fallen by e⁻¹², 6e-6.
pub(crate) const FALL: f64 = 12.0;

/// How the pulse of the source looks at the detector. All rates are per µs.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum PulseShape {
    /// Back-to-back exponentials, Von Dreele, Jorgensen & Windsor, J. Appl. Cryst. 15 (1982) 581:
    /// rise α = alpha0 + alpha1/d + alphaQ/√d, fall β = beta0 + beta1/d⁴ + betaQ/d². The terms
    /// with Q as in FullProf.
    BackToBack,
    /// Ikeda & Carpenter, Nucl. Instrum. Methods A 239 (1985) 536: 1/α = alpha0 + alpha1 λ,
    /// 1/β = beta0 (µs), slow share R = exp(-81.799/(kappa λ²)).
    IkedaCarpenter,
    /// Epithermal and thermal neutrons with their own times, as in the Mantid documentation of
    /// ThermalNeutronDtoTOFFunction and ThermalNeutronBk2BkExpConvPVoigt:
    /// t = n (zero_e + difC_e d) + (1 - n) (zero + difC d + difA d² + difB/d),
    /// n = ½ erfc(crossover_width (crossover - 1/d)), and back-to-back exponentials with
    /// 1/α = n (alpha0_e + alpha1_e d) + (1 - n) (alpha0_t - alpha1_t/d) µs; the same for β.
    Crossover,
    /// No rise and no decay: the pseudo-Voigt of Thompson, Cox & Hastings alone, as for long
    /// pulses that choppers cut.
    Symmetric,
}

/// Neutrons per µs by time of flight, for data that are not divided by them.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum IncidentSpectrum {
    /// Time (µs) and intensity; between them a cubic spline of the logarithm.
    Table(Vec<[f64; 2]>),
    /// P1 + P2 t⁻⁵ exp(-P3/t²) + Σ Pj T_(j-3)(2/t - 1), t in ms, over a range in µs.
    Coefficients {
        range: [f64; 2],
        coefficients: [f64; 12],
    },
}

/// Absorption that grows with the wavelength.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum BeamAbsorption {
    /// Cylinder in the plane of scattering with μR = muR + muR_per_A λ.
    Cylinder {
        mu_r: f64,
        per_angstrom: f64,
        /// The transmission where it would be less.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        smallest: Option<f64>,
    },
    /// Plate perpendicular to the beam with μt = muT + muT_per_A λ.
    Plate { mu_t: f64, per_angstrom: f64 },
    /// As the plate with the way out back along the beam, whatever the angle of the bank:
    /// (1 - exp(-2μt)) / 2μt.
    PlateBackwards { mu_t: f64, per_angstrom: f64 },
    /// exp(-absorption λ²)
    Exponential { coefficient: f64 },
    /// exp(-absorption λ)
    ExponentialLinear { coefficient: f64 },
    /// As the cylinder, R the outer radius, with nothing that absorbs within `inner` R but the
    /// holder.
    Annulus {
        mu_r: f64,
        per_angstrom: f64,
        inner: f64,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        wall: Option<HolderWall>,
    },
}

/// Of both cylinders between which the specimen is, or of the only one if it has no hollow. What
/// it scatters is not in the pattern.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct HolderWall {
    /// By the outer radius R of the specimen.
    pub thickness: f64,
    /// μ of the wall times R is `mu_r` + `per_angstrom` λ.
    pub mu_r: f64,
    #[serde(default)]
    pub per_angstrom: f64,
}

/// [`TermSpec::TimeOfFlight`], which makes a pattern one of a bank: `two_theta` of its data are
/// then times (µs), and the only one of [`Setup::lines`] is not used.
///
/// Position t = zero + difC d + difA d² + difB/d; Gaussian variance sigma0 + sigma1 d² +
/// sigma2 d⁴ + sigma_over_d2/d² + sigma_times_d d (µs²; the fourth of Huq et al., J. Appl. Cryst.
/// 52 (2019) 1189, eq. (7), the fifth the Sigma-Q of FullProf) and Lorentzian FWHM gamma0 +
/// gamma1 d + gamma2 d² (µs), to which size and strain add Δt = difC Δd; all these under
/// `pattern/`. A phase with [`Phase::own_widths`] has parameters of its own that add to those of
/// the widths, the pulse and the absorption, as `<phase>/sigma1`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct TimeOfFlight {
    /// Scattering angle of the bank (degrees).
    pub two_theta: f64,
    /// Starting value of `pattern/difC` (µs/Å).
    pub dif_c: f64,
    pub pulse: PulseShape,
    /// Δt/t of bins that grow with the time; the data are then means over them.
    #[serde(default)]
    pub relative_bins: Option<f64>,
    #[serde(default)]
    pub spectrum: Option<IncidentSpectrum>,
    /// A refinable factor of the spectrum, or all of it without one.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub curve: Option<SpectrumCurve>,
    #[serde(default)]
    pub absorption: Option<BeamAbsorption>,
}

impl TimeOfFlight {
    #[must_use]
    pub fn new(two_theta: f64, dif_c: f64, pulse: PulseShape) -> Self {
        Self {
            two_theta,
            dif_c,
            pulse,
            relative_bins: None,
            spectrum: None,
            curve: None,
            absorption: None,
        }
    }

    /// That of a pattern, if it is one.
    #[must_use]
    pub fn of(setup: &Setup) -> Option<Self> {
        setup.terms.iter().find_map(|term| match term.spec() {
            Some(TermSpec::TimeOfFlight(bank)) => Some(bank),
            _ => None,
        })
    }

    pub(crate) fn check(&self, setup: &Setup) -> Result<(), EngineError> {
        let refused = [
            (setup.radiation != Radiation::Neutron, "X-rays or electrons"),
            (
                self.relative_bins.is_some() && setup.sampling != Sampling::Point,
                "both a relative and a constant bin width",
            ),
        ];
        let first = refused.iter().find(|(is, _)| *is).map(|(_, what)| *what);
        match first.or_else(|| for_angles(setup)) {
            Some(what) => Err(EngineError::Unsupported(format!(
                "a time-of-flight pattern cannot have {what}"
            ))),
            None => Ok(()),
        }
    }
}

/// What a pattern at one scattering angle cannot have, since it is about an axis of angles.
pub(crate) fn for_angles(setup: &Setup) -> Option<&'static str> {
    let specs: Vec<TermSpec> = setup.terms.iter().filter_map(|term| term.spec()).collect();
    let banks = specs.iter().filter(|spec| {
        matches!(
            spec,
            TermSpec::TimeOfFlight(_) | TermSpec::EnergyDispersive(_)
        )
    });
    let unfit = |spec: &TermSpec| match spec {
        TermSpec::Capillary { .. } => Some("a capillary: use the absorption of the bank"),
        TermSpec::Plate { .. }
        | TermSpec::FixedIncidence { .. }
        | TermSpec::Transmission { .. }
        | TermSpec::Film { .. }
        | TermSpec::Overflow { .. } => Some("a flat plate: use the absorption of the bank"),
        TermSpec::LineThickness { .. } => Some("a thickness of an emission line"),
        TermSpec::LineAbsorption { .. } => Some("an absorption of an emission line"),
        TermSpec::VariableSlit => Some("a slit that follows the angle"),
        TermSpec::Lorentz { .. } => Some("a Lorentz factor of an axis of angles"),
        TermSpec::PhaseShift { .. } => {
            Some("shifts of a phase in degrees (PhaseZero is in the unit of the axis)")
        }
        TermSpec::Roughness { .. } | TermSpec::Pitschke { .. } => Some("surface roughness"),
        TermSpec::Wavelength => Some("a refined wavelength: refine the calibration of the bank"),
        TermSpec::LineWavelength { .. } => Some("a wavelength of an emission line"),
        TermSpec::LineRatio { .. } => Some("the ratio of two emission lines"),
        TermSpec::ResolutionFile { res, .. } if !is_of_times(*res) => {
            Some("a resolution file in degrees")
        }
        TermSpec::LineWidths { .. } | TermSpec::PhaseLineWidths { .. } => {
            Some("widths of an emission line")
        }
        TermSpec::Offset { .. } => Some("an offset capillary"),
        _ => None,
    };
    let own = setup.phases.iter().filter_map(|phase| phase.shape.as_ref());
    let mut shapes = setup.shape.iter().chain(own);
    let is_drawn_out = TimeOfFlight::of(setup).is_some_and(|b| b.pulse.exponentials().is_some());
    let shape = match (TimeOfFlight::of(setup), shapes.clone().next()) {
        (_, None) => None,
        (Some(_), Some(_)) if is_drawn_out => {
            Some("a peak shape beside the rise and decay of its pulse: give it the pulse symmetric")
        }
        (Some(_), _) => shapes.find_map(|shape| Along::Spacing.refuses(shape)),
        (None, _) => shapes.find_map(|shape| Along::Energy.refuses(shape)),
    };
    let refused = [
        (setup.lines.len() != 1, "several emission lines"),
        (setup.axial.is_some(), "axial divergence"),
        (shape.is_some(), shape.unwrap_or_default()),
        (setup.radius_mm.is_some(), "a specimen displacement"),
        (banks.count() > 1, "a second bank"),
    ];
    let first = refused.iter().find(|(is, _)| *is).map(|(_, what)| *what);
    first.or_else(|| specs.iter().find_map(unfit))
}

/// Whether a resolution file with this Res is one over times of flight.
#[must_use]
pub fn is_of_times(res: i32) -> bool {
    Form::from_res(res) == Some(Form::TimeOfFlight)
}

/// By time (µs) or energy (keV).
#[derive(Debug)]
pub(crate) enum Spectrum {
    Table {
        time: Vec<f64>,
        log: Vec<f64>,
        bend: Vec<f64>,
    },
    Function(TofIncidentSpectrum),
}

impl Spectrum {
    pub(crate) fn new(of: &IncidentSpectrum) -> Result<Self, EngineError> {
        match of {
            IncidentSpectrum::Table(points) => {
                let time: Vec<f64> = points.iter().map(|p| p[0]).collect();
                let rising = time.windows(2).all(|pair| pair[0] < pair[1]);
                let positive = points.iter().flatten().all(|v| *v > 0.0 && v.is_finite());
                if points.len() < 2 || !rising || !positive {
                    return Err(EngineError::Unsupported(
                        "an incident spectrum needs two points or more, with growing times or \
                         energies and positive intensities"
                            .into(),
                    ));
                }
                let log: Vec<f64> = points.iter().map(|p| p[1].ln()).collect();
                Ok(Self::Table {
                    bend: curvature(&time, &log),
                    time,
                    log,
                })
            }
            IncidentSpectrum::Coefficients {
                range: [low, high],
                coefficients,
            } => {
                let function = TofIncidentSpectrum::new(*low, *high, *coefficients);
                let function = function.map_err(upstream)?;
                let at = |i: u32| low + (high - low) * f64::from(i) / 1000.0;
                for i in 0..=1000 {
                    function.evaluate(at(i).min(*high)).map_err(upstream)?;
                }
                Ok(Self::Function(function))
            }
        }
    }

    pub(crate) fn range(&self) -> [f64; 2] {
        match self {
            Self::Table { time, .. } => [time[0], time[time.len() - 1]],
            Self::Function(function) => [function.min_tof_us, function.max_tof_us],
        }
    }

    /// Value and slope; those of the ends stay beyond them.
    pub(crate) fn at(&self, time: f64) -> [f64; 2] {
        let [low, high] = self.range();
        let inside = time.clamp(low, high);
        let [value, slope] = match self {
            Self::Table { time, log, bend } => {
                let [log, slope] = spline(time, log, bend, inside).expect("inside the table");
                [log.exp(), log.exp() * slope]
            }
            Self::Function(function) => (function.evaluate(inside))
                .map_or([f64::NAN; 2], |point| [point.value, point.d_value_d_tof_us]),
        };
        [value, if inside == time { slope } else { 0.0 }]
    }
}

/// (1 - e⁻ˣ)/x and its slope.
fn mean_fall(x: f64) -> [f64; 2] {
    if x.abs() < 1.0e-2 {
        return [
            1.0 - x / 2.0 * (1.0 - x / 3.0 * (1.0 - x / 4.0 * (1.0 - x / 5.0))),
            -0.5 + x / 3.0 * (1.0 - 3.0 * x / 8.0 * (1.0 - 4.0 * x / 15.0)),
        ];
    }
    let value = -(-x).exp_m1() / x;
    [value, ((-x).exp() - value) / x]
}

/// Transmission of a plate perpendicular to the beam and its slope by μt.
pub(crate) fn through_plate(mu_t: f64, two_theta: f64) -> [f64; 2] {
    let secant = 1.0 / two_theta.to_radians().cos();
    if secant > 0.0 {
        let out = (-mu_t * secant).exp();
        let [mean, slope] = mean_fall(mu_t * (1.0 - secant));
        [out * mean, out * ((1.0 - secant) * slope - secant * mean)]
    } else {
        let [mean, slope] = mean_fall(mu_t * (1.0 - secant));
        [mean, (1.0 - secant) * slope]
    }
}

/// Transmission of a cylinder at one scattering angle.
#[derive(Debug)]
pub(crate) struct Cylinder {
    two_theta: f64,
    /// For the last radius of the hollow asked for.
    table: Mutex<Option<Arc<Hollow>>>,
    lined: Mutex<Lined>,
}

/// Transmission in a holder at even steps of the wavelength, for the last numbers asked for.
#[derive(Debug, Default)]
struct Lined {
    of: [u64; 6],
    /// ln A and its slopes by μR, by the inner radius and by the μR of the walls.
    knots: HashMap<i64, [f64; 4]>,
}

#[derive(Debug)]
struct Hollow {
    /// Its radius, that of the cylinder being 1.
    inner: f64,
    /// ln A and its slope by `inner`, each with its slope by μR at even steps of that.
    knots: Vec<[[f64; 2]; 2]>,
}

impl Cylinder {
    const STEPS: u32 = 200;
    const STEP: f64 = 0.1;

    pub fn new(two_theta: f64) -> Self {
        Self {
            two_theta: two_theta.to_radians(),
            table: Mutex::new(None),
            lined: Mutex::default(),
        }
    }

    /// Of a specimen with μR = `own[0]` + `own[1]` λ in a holder: A and its slopes by μR, by the
    /// inner radius and by the μR of the walls.
    fn lined(&self, own: [f64; 2], inner: f64, wall: HolderWall, wavelength: f64) -> [f64; 4] {
        let rate = own[1].max(wall.per_angstrom).max(1.0);
        let place = wavelength * rate / Self::STEP;
        let (k, t) = (place.floor() as i64, place - place.floor());
        let HolderWall {
            thickness,
            mu_r,
            per_angstrom,
        } = wall;
        let of = [own[0], own[1], inner, thickness, mu_r, per_angstrom].map(f64::to_bits);
        // Only whole knots of the numbers in `of` are ever in it, whatever another thread did.
        let mut lined = self.lined.lock().unwrap_or_else(PoisonError::into_inner);
        if lined.of != of {
            *lined = Lined {
                of,
                knots: HashMap::new(),
            };
        }
        let weights = [
            -t * (t - 1.0) * (t - 2.0) / 6.0,
            (t + 1.0) * (t - 1.0) * (t - 2.0) / 2.0,
            -(t + 1.0) * t * (t - 2.0) / 2.0,
            (t + 1.0) * t * (t - 1.0) / 6.0,
        ];
        let mut sum = [0.0; 4];
        for (k, weight) in (k - 1..).zip(weights) {
            let knot = lined.knots.entry(k).or_insert_with(|| {
                let at = k as f64 * Self::STEP / rate;
                let mu_wall = mu_r + per_angstrom * at;
                let mu_r = own[0] + own[1] * at;
                let walls = [thickness, mu_wall];
                let [a, by_mu, by_inner, _, by_wall] =
                    hollow_transmission(mu_r, self.two_theta, inner, walls, 24, 32);
                [a.ln(), by_mu / a, by_inner / a, by_wall / a]
            });
            for (total, own) in sum.iter_mut().zip(*knot) {
                *total += weight * own;
            }
        }
        let value = sum[0].exp();
        [value, value * sum[1], value * sum[2], value * sum[3]]
    }

    fn exact(&self, mu_r: f64, inner: f64) -> [f64; 4] {
        if inner > 0.0 {
            let [a, by_mu, by_inner, mixed, _] =
                hollow_transmission(mu_r, self.two_theta, inner, [0.0; 2], 24, 32);
            return [a, by_mu, by_inner, mixed];
        }
        let [a, slope] = transmission(mu_r, self.two_theta, 24, 32);
        [a, slope, 0.0, 0.0]
    }

    fn table(&self, inner: f64) -> Arc<Hollow> {
        // Replaced as a whole, so a panic of another thread leaves it valid.
        let mut table = self.table.lock().unwrap_or_else(PoisonError::into_inner);
        if let Some(known) = &*table
            && known.inner.to_bits() == inner.to_bits()
        {
            return known.clone();
        }
        let knots = (0..=Self::STEPS).map(|i| {
            let [a, by_mu, by_inner, mixed] = self.exact(Self::STEP * f64::from(i), inner);
            let (slope, wider) = (by_mu / a, by_inner / a);
            [
                [a.ln(), Self::STEP * slope],
                [wider, Self::STEP * (mixed / a - wider * slope)],
            ]
        });
        let knots = knots.collect();
        table.insert(Arc::new(Hollow { inner, knots })).clone()
    }

    /// With its slopes by μR and by the radius `inner` of the hollow, from cubic pieces of the
    /// logarithm.
    pub fn transmission(&self, mu_r: f64, inner: f64) -> [f64; 3] {
        let place = mu_r / Self::STEP;
        if !(0.0..f64::from(Self::STEPS)).contains(&place) {
            let [a, by_mu, by_inner, _] = self.exact(mu_r, inner);
            return [a, by_mu, by_inner];
        }
        let table = self.table(inner);
        let (k, t) = (place as usize, place.fract());
        let piece = |of: usize| {
            let ([a, m], [b, n]) = (table.knots[k][of], table.knots[k + 1][of]);
            let (second, third) = (3.0 * (b - a) - 2.0 * m - n, m + n - 2.0 * (b - a));
            [
                a + t * (m + t * (second + t * third)),
                m + t * (2.0 * second + 3.0 * t * third),
            ]
        };
        let ([log, slope], [by_inner, _]) = (piece(0), piece(1));
        let value = log.exp();
        [value, value * slope / Self::STEP, value * by_inner]
    }
}

/// The term of [`TermSpec::TimeOfFlight`].
#[derive(Debug)]
pub struct Bank {
    spec: TimeOfFlight,
    spectrum: Option<Spectrum>,
    /// Shortest and longest d-spacing of the data, where the conditions hold.
    range: Option<[f64; 2]>,
    cylinder: Cylinder,
    /// Those with [`Phase::own_widths`]: position, name and where their parameters begin.
    phases: Vec<(usize, String, usize)>,
    /// Whether a phase has none of its own.
    alone: bool,
    /// The parameters of the pattern, before those of the phases.
    of_pattern: Vec<Parameter>,
    /// Positions of the widths, the pulse and the absorption among the parameters of the pattern:
    /// all but what gives the time and the ratio of the radii.
    shared: Vec<usize>,
    first_of_absorption: usize,
    first_of_curve: usize,
    given: Given,
}

/// What a resolution file gives, on top of which come the parameters.
#[derive(Debug, Default)]
struct Given {
    /// By the parameters of the pattern.
    constants: Vec<f64>,
    /// The others are by the d-spacing.
    variance: Vec<[f64; 2]>,
    lorentzian: Vec<[f64; 2]>,
    rise: Vec<[f64; 2]>,
    fall: Vec<[f64; 2]>,
    shift: Vec<[f64; 2]>,
    calibration: Calibration,
}

/// What a resolution file says of the positions of a bank. A pattern keeps its own.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Calibration {
    /// Scattering angle of the bank (degrees).
    pub two_theta: Option<f64>,
    /// By the names of the parameters of the pattern, without `pattern/`.
    pub values: Vec<(&'static str, f64)>,
}

impl Calibration {
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.two_theta.is_none() && self.values.is_empty()
    }

    /// Both angles, if that of the pattern is another.
    #[must_use]
    pub fn other_angle(&self, own: f64) -> Option<[f64; 2]> {
        let given = self.two_theta?;
        ((given - own).abs() > 0.01).then_some([given, own])
    }

    /// The values that `own` does not have, with those it has.
    pub fn others(
        &self,
        own: impl Fn(&str) -> Option<f64>,
    ) -> impl Iterator<Item = (&'static str, f64, f64)> {
        let with_own = move |&(name, given)| Some((name, given, own(name)?));
        let differ = |(_, given, own): &(&str, f64, f64)| {
            (given - own).abs() > 1.0e-6 * given.abs().max(1.0e-3)
        };
        self.values.iter().filter_map(with_own).filter(differ)
    }
}

impl Given {
    /// Adds what is linear between the points and constant beyond them.
    fn add(points: &[[f64; 2]], d: f64, to: &mut Effect) {
        let [value, slope] = Self::at(points, d);
        to.value += value;
        to.by_wavelength += d * slope;
    }

    fn at(points: &[[f64; 2]], d: f64) -> [f64; 2] {
        let after = points.partition_point(|point| point[0] <= d);
        match (after.checked_sub(1).map(|i| points[i]), points.get(after)) {
            (Some([d0, v0]), Some([d1, v1])) => {
                let slope = (v1 - v0) / (d1 - d0);
                [v0 + slope * (d - d0), slope]
            }
            (Some([_, value]), None) | (None, Some(&[_, value])) => [value, 0.0],
            (None, None) => [0.0; 2],
        }
    }

    fn lists(&self) -> [&Vec<[f64; 2]>; 5] {
        [
            &self.variance,
            &self.lorentzian,
            &self.rise,
            &self.fall,
            &self.shift,
        ]
    }
}

/// Positions among the parameters: the time, the variance, the Lorentzian width, then those of
/// the pulse, then those of the absorption.
const SIGMA: usize = 4;
const GAMMA: usize = 9;
const PULSE: usize = 12;
/// Of the crossover pulse: where and how sharply the epithermal neutrons end, and the constants of
/// the times of rise and fall.
const PLACE: usize = PULSE + 2;
const RISE_TIME: usize = PULSE + 4;
const FALL_TIME: usize = PULSE + 8;
/// Of beta0 and kappa in the pulse of Ikeda and Carpenter.
const LEAST: f64 = 1.0e-3;
/// Of the inner radius of an annulus over the outer one.
const WIDEST: f64 = 0.999;

impl Bank {
    /// # Errors
    ///
    /// When a number has no meaning.
    pub fn new(spec: &TimeOfFlight) -> Result<Self, EngineError> {
        let positive = |x: f64| x > 0.0 && x.is_finite();
        let plate = matches!(spec.absorption, Some(BeamAbsorption::Plate { .. }));
        let (inner, wall) = match spec.absorption {
            Some(BeamAbsorption::Annulus { inner, wall, .. }) => (Some(inner), wall),
            _ => (None, None),
        };
        let smallest = match spec.absorption {
            Some(BeamAbsorption::Cylinder { smallest, .. }) => smallest,
            _ => None,
        };
        let is_wall = |wall: HolderWall| {
            (0.0..=1.0).contains(&wall.thickness)
                && [wall.mu_r, wall.per_angstrom]
                    .iter()
                    .all(|mu| (0.0..=20.0).contains(mu))
        };
        let refused = [
            (
                inner.is_some_and(|inner| !(0.0..=WIDEST).contains(&inner)),
                "an inner radius from 0 to 0.999 of that of the specimen",
            ),
            (
                wall.is_some_and(|wall| !is_wall(wall)),
                "walls of the holder from 0 to 1 times the radius of the specimen thick, with a μR \
                 from 0 to 20",
            ),
            (
                smallest.is_some_and(|least| !(0.0..=1.0).contains(&least)),
                "a smallest transmission from 0 to 1",
            ),
            (
                !(spec.two_theta > 0.0 && spec.two_theta < 180.0),
                "a scattering angle between 0 and 180°",
            ),
            (!positive(spec.dif_c), "a positive difC"),
            (
                spec.relative_bins
                    .is_some_and(|w| !(positive(w) && w < 1.0)),
                "a relative bin width between 0 and 1",
            ),
            (
                plate && (spec.two_theta - 90.0).abs() < 1.0,
                "an angle away from 90° when the specimen is a plate",
            ),
        ];
        if let Some((_, what)) = refused.iter().find(|(is, _)| *is) {
            return Err(EngineError::Unsupported(format!("a bank needs {what}")));
        }
        if let Some(what) = spec.curve.and_then(|curve| curve.lacks()) {
            return Err(EngineError::Unsupported(format!("a bank needs {what}")));
        }
        let of_pattern = of_pattern(spec);
        let of_time = match spec.pulse {
            PulseShape::Crossover => PULSE..PULSE + 4,
            PulseShape::BackToBack | PulseShape::IkedaCarpenter | PulseShape::Symmetric => {
                PULSE..PULSE
            }
        };
        // The hollow is one of the specimen and the spectrum one of the beam, not of a phase.
        let first_of_curve = of_pattern.len() - spec.curve.map_or(0, |curve| curve.terms);
        let last = first_of_curve - usize::from(inner.is_some());
        let shared = (SIGMA..last).filter(|i| !of_time.contains(i));
        Ok(Self {
            shared: shared.collect(),
            of_pattern,
            first_of_absorption: PULSE + pulse_parameters(spec).len(),
            first_of_curve,
            spectrum: spec.spectrum.as_ref().map(Spectrum::new).transpose()?,
            spec: spec.clone(),
            range: None,
            phases: Vec::new(),
            alone: true,
            cylinder: Cylinder::new(spec.two_theta),
            given: Given::default(),
        })
    }

    /// That of a pattern with its resolution file, if it is one.
    ///
    /// # Errors
    ///
    /// When a number has no meaning or the file is not one of this pulse.
    pub fn of(setup: &Setup) -> Result<Option<Self>, EngineError> {
        let Some(spec) = TimeOfFlight::of(setup) else {
            return Ok(None);
        };
        let mut bank = Self::new(&spec)?;
        for term in &setup.terms {
            if let Some(TermSpec::ResolutionFile {
                text,
                res,
                bank: number,
                wavelengths,
            }) = term.spec()
            {
                let file = ResolutionFile::new(&text, res, number, wavelengths)?;
                bank = bank.with_file(&file, res)?;
            }
        }
        Ok(Some(bank))
    }

    /// The constants of the file have the meaning of the parameters of the same pulse, those of
    /// FullProf's Npr 9 or 13 with Res = 5 and Npr 10 with Res = 6.
    fn with_file(mut self, file: &ResolutionFile, res: i32) -> Result<Self, EngineError> {
        let refuse = |what: &str| {
            Err(EngineError::Unsupported(format!(
                "resolution file: Res = {res} {what}"
            )))
        };
        let Resolution::TimeOfFlight(flight) = &file.bank().resolution else {
            return refuse("is for a scan of 2θ");
        };
        let pulse = self.spec.pulse;
        if (res == 6) != (pulse == PulseShape::Crossover) {
            return refuse(match res {
                6 => "needs the pulse crossover",
                _ => "is not for the pulse crossover, which needs 6",
            });
        }
        let by_d = !flight.rise_and_decay_by_d.is_empty();
        if by_d && matches!(pulse, PulseShape::IkedaCarpenter | PulseShape::Crossover) {
            return refuse("with rates by d is for the pulse back_to_back");
        }
        let constants = flight.rise_and_decay;
        let has_pulse = by_d || constants.iter().any(|value| *value != 0.0);
        let thermal = flight.thermal_rise_and_decay;
        if has_pulse && pulse == PulseShape::Crossover && thermal.is_none() {
            return refuse("gives ALFBE and not ALFBT");
        }
        if has_pulse && pulse == PulseShape::Symmetric {
            return refuse("gives a rise and a decay, which the pulse symmetric has not");
        }
        let of_pulse: &[&str] = match pulse {
            PulseShape::BackToBack => &["alpha0", "beta0", "alpha1", "beta1"],
            PulseShape::IkedaCarpenter => &["alpha0", "beta0", "alpha1", "kappa"],
            PulseShape::Crossover => &["alpha0_e", "beta0_e", "alpha1_e", "beta1_e"],
            PulseShape::Symmetric => &[],
        };
        let widths = ["sigma2", "sigma1", "sigma0", "gamma2", "gamma1", "gamma0"];
        let mut named: Vec<(&str, f64)> = (widths.into_iter())
            .zip(flight.sigma.into_iter().chain(flight.gamma))
            .chain(of_pulse.iter().copied().zip(constants))
            .collect();
        if let Some(thermal) = thermal.filter(|_| pulse == PulseShape::Crossover) {
            named.extend(
                ["alpha0_t", "beta0_t", "alpha1_t", "beta1_t"]
                    .into_iter()
                    .zip(thermal),
            );
        }
        self.given.constants = vec![0.0; self.of_pattern.len()];
        for (name, value) in named {
            let own = |p: &Parameter| p.name.strip_prefix("pattern/") == Some(name);
            let at = self.of_pattern.iter().position(own);
            self.given.constants[at.expect("a parameter of this pulse")] = value;
        }

        let first_of_pulse = match pulse {
            PulseShape::Crossover => RISE_TIME,
            _ => PULSE,
        };
        for own in &mut self.of_pattern[SIGMA..PULSE] {
            own.default = 0.0;
        }
        if has_pulse {
            for at in first_of_pulse..self.first_of_absorption {
                let own = &mut self.of_pattern[at];
                // beta0 and kappa of Ikeda and Carpenter: a 0 in the file is none.
                if own.limits[0] > 0.0 && self.given.constants[at] == 0.0 {
                    continue;
                }
                own.default = 0.0;
                own.limits = [f64::NEG_INFINITY, f64::INFINITY];
            }
        }

        let column = |rows: &[[f64; 3]], i: usize| rows.iter().map(|r| [r[0], r[i]]).collect();
        self.given.variance = column(&flight.widths_by_d, 1);
        self.given.lorentzian = column(&flight.widths_by_d, 2);
        self.given.rise = column(&flight.rise_and_decay_by_d, 1);
        self.given.fall = column(&flight.rise_and_decay_by_d, 2);
        self.given.shift.clone_from(&flight.shift_by_d);
        self.given.calibration = file.calibration();
        Ok(self)
    }

    /// That of the resolution file; empty without one.
    #[must_use]
    pub fn calibration(&self) -> &Calibration {
        &self.given.calibration
    }

    /// What the calibration of the resolution file has and a bank with this pulse has not.
    #[must_use]
    pub fn unknown_calibration(&self) -> Option<&'static str> {
        let has = |name: &str| {
            let mut own = self.of_pattern.iter();
            own.any(|p| p.name.strip_prefix("pattern/") == Some(name))
        };
        let mut names = self.calibration().values.iter().map(|(name, _)| *name);
        names.find(|name| !has(name))
    }

    /// Gaussian variance (µs²), Lorentzian FWHM (µs), the rates of rise and fall (1/µs) and the slow
    /// share at this d-spacing, without what size, strain and widths of its own a phase adds; the
    /// last three are 0 for a pulse without them. `own` gives the parameters by their names without
    /// `pattern/`.
    #[must_use]
    pub fn instrumental(&self, d: f64, own: impl Fn(&str) -> Option<f64>) -> Option<[f64; 5]> {
        let value = |p: &Parameter| own(p.name.strip_prefix("pattern/")?);
        let values = self.of_pattern.iter();
        let values: Vec<f64> = values.map(|p| value(p).unwrap_or(p.default)).collect();
        let ray = Ray {
            phase: usize::MAX,
            hkl: [0.0; 3],
            kind: RayKind::default(),
            cell: [0.0; 6],
            line: Line::sharp(self.wavelength(d)),
            source: 0,
            two_theta: self.spec.two_theta,
        };
        let widths = self.widths(&ray, &values)?;
        let tails = self.tails(&ray, &values);
        let tails = tails.map_or([0.0; 3], |own| {
            [own.rise, own.fall, own.share].map(|e| e.value)
        });
        let [rise, fall, share] = tails;
        Some([
            widths.variance.value,
            widths.lorentzian.value,
            rise,
            fall,
            share,
        ])
    }

    /// A constant of the law of the pulse, by its name without `pattern/`, with that of the
    /// resolution file; `own` as in [`Self::instrumental`].
    #[must_use]
    pub fn with_that_of_file(&self, name: &str, own: impl Fn(&str) -> Option<f64>) -> Option<f64> {
        let at = |p: &Parameter| p.name.strip_prefix("pattern/") == Some(name);
        let at = self.of_pattern.iter().position(at)?;
        Some(own(name).unwrap_or(self.of_pattern[at].default) + self.constant(at))
    }

    /// Where the file differs from what the pattern has and does not refine.
    pub(crate) fn calibration_warnings(&self, params: &Params) -> Vec<String> {
        let own = |name: &str| {
            let own = params.get(&format!("pattern/{name}"))?;
            (own.state == State::Fixed).then_some(own.value)
        };
        let others: Vec<String> = (self.calibration().others(own))
            .map(|(name, given, own)| format!("{name} {given}, not {own}"))
            .collect();
        let mut warnings = Vec::new();
        if !others.is_empty() {
            warnings.push(format!(
                "the resolution file has another calibration than the pattern, which keeps its \
                 own: {}",
                others.join("; ")
            ));
        }
        if let Some([given, own]) = self.calibration().other_angle(self.spec.two_theta) {
            warnings.push(format!(
                "the resolution file is of a bank at {given}°, the pattern of one at {own}°"
            ));
        }
        warnings
    }

    /// 0 without a file.
    fn constant(&self, at: usize) -> f64 {
        self.given.constants.get(at).copied().unwrap_or(0.0)
    }

    /// Gives those of `phases` that have widths of their own parameters which add to what
    /// `shared` names.
    pub(crate) fn with_phases(mut self, phases: &[Phase]) -> Self {
        let (all, each) = (self.of_pattern.len(), self.shared.len());
        let own = phases.iter().enumerate().filter(|(_, p)| p.own_widths);
        let own = own.enumerate();
        self.phases = own
            .map(|(i, (p, phase))| (p, phase.name.clone(), all + i * each))
            .collect();
        self.alone = phases.len() > self.phases.len() || phases.is_empty();
        self
    }

    /// What `make` finds with the sums of the parameters of the pattern and those of the phase of
    /// `ray`, whose slopes are the same.
    fn summed<const N: usize>(
        &self,
        ray: &Ray,
        values: &[f64],
        make: impl Fn(&[f64]) -> [Effect; N],
    ) -> [Effect; N] {
        let mut own = self.phases.iter().filter(|(p, ..)| *p == ray.phase);
        let first = own.next().map(|(.., first)| *first);
        if first.is_none() && self.given.constants.is_empty() {
            return make(values);
        }
        let shared = &self.shared;
        let mut sums = values.to_vec();
        for (sum, constant) in sums.iter_mut().zip(&self.given.constants) {
            *sum += constant;
        }
        let Some(first) = first else {
            return make(&sums);
        };
        for (i, &at) in shared.iter().enumerate() {
            sums[at] += values[first + i];
        }
        make(&sums).map(|mut effect| {
            for (i, &at) in shared.iter().enumerate() {
                effect.by_parameters[first + i] = effect.by_parameters[at];
            }
            effect
        })
    }

    /// For data from `first` to `last` µs.
    pub(crate) fn over(mut self, [first, last]: [f64; 2]) -> Result<Self, EngineError> {
        if first <= 0.0 {
            return Err(EngineError::Unsupported(format!(
                "a time of flight of {first} µs"
            )));
        }
        let table = self.spectrum.as_ref().map(Spectrum::range);
        let curve = self.spec.curve.map(|curve| curve.range);
        for (what, range) in [("incident spectrum", table), ("curve of it", curve)] {
            if let Some([low, high]) = range
                && !(low <= first && last <= high)
            {
                return Err(EngineError::Unsupported(format!(
                    "the {what} goes from {low} to {high} µs and the data from {first} to {last} µs"
                )));
            }
        }
        self.range = Some([first, last].map(|t| t / self.spec.dif_c));
        Ok(self)
    }

    fn spacing(&self, ray: &Ray) -> f64 {
        ray.line.wavelength / self.wavelength(1.0)
    }

    /// Time by d-spacing.
    pub(crate) fn time(&self, d: f64, values: &[f64]) -> Effect {
        let mut time = Effect::constant(0.0, values.len());
        let factors = [1.0, d, d * d, 1.0 / d];
        let powers = [0.0, 1.0, 2.0, -1.0];
        for (i, factor) in factors.into_iter().enumerate() {
            time.value += values[i] * factor;
            time.by_wavelength += powers[i] * values[i] * factor;
            time.by_parameters[i] = factor;
        }
        if self.spec.pulse == PulseShape::Crossover {
            let [share, by_d, by_place, by_width] = epithermal(d, &values[PULSE..]);
            let (zero, dif_c) = (values[PULSE], values[PULSE + 1]);
            let other = zero + dif_c * d;
            let step = other - time.value;
            time.by_wavelength =
                share * dif_c * d + (1.0 - share) * time.by_wavelength + by_d * step;
            time.value += share * step;
            for slope in &mut time.by_parameters[..SIGMA] {
                *slope *= 1.0 - share;
            }
            time.by_parameters[PULSE..PULSE + 4].copy_from_slice(&[
                share,
                share * d,
                by_place * step,
                by_width * step,
            ]);
        }
        Given::add(&self.given.shift, d, &mut time);
        time
    }

    /// The d-spacing that arrives at `time`.
    pub(crate) fn arriving(&self, time: f64, values: &[f64]) -> Result<f64, EngineError> {
        let at = |d: f64| self.time(d, values).value;
        let start = time / values[1];
        let refuse = || {
            EngineError::Unsupported(format!(
                "the calibration (zero, difC, difA, difB) has no d-spacing for {time} µs"
            ))
        };
        let grown = (0..200).map(|i| start * 1.02f64.powi(i));
        let mut high = grown
            .into_iter()
            .find(|&d| at(d) >= time)
            .ok_or_else(refuse)?;
        let shrunk = (0..2000).map(|i| high * 0.98f64.powi(i));
        let mut low = shrunk
            .into_iter()
            .find(|&d| at(d) <= time)
            .ok_or_else(refuse)?;
        for _ in 0..100 {
            let middle = 0.5 * (low + high);
            match at(middle) < time {
                true => low = middle,
                false => high = middle,
            }
        }
        Ok(high)
    }

    fn absorption(&self, kind: BeamAbsorption, wavelength: f64, values: &[f64]) -> Effect {
        let mut effect = Effect::constant(1.0, values.len());
        let first = self.first_of_absorption;
        let own = &values[first..];
        let [value, slope] = match kind {
            BeamAbsorption::Annulus {
                wall: Some(wall), ..
            } => {
                let [value, slope, by_inner, by_wall] =
                    self.cylinder
                        .lined([own[0], own[1]], own[2], wall, wavelength);
                effect.by_parameters[first + 2] = by_inner;
                effect.by_wavelength = by_wall * wall.per_angstrom * wavelength;
                [value, slope]
            }
            BeamAbsorption::Cylinder { .. } | BeamAbsorption::Annulus { .. } => {
                let inner = own
                    .get(2)
                    .filter(|_| matches!(kind, BeamAbsorption::Annulus { .. }));
                let mu_r = own[0] + own[1] * wavelength;
                let inside = inner.copied().unwrap_or_default();
                let [value, slope, by_inner] = self.cylinder.transmission(mu_r, inside);
                if inner.is_some() {
                    effect.by_parameters[first + 2] = by_inner;
                }
                [value, slope]
            }
            BeamAbsorption::Plate { .. } => {
                through_plate(own[0] + own[1] * wavelength, self.spec.two_theta)
            }
            BeamAbsorption::PlateBackwards { .. } => {
                through_plate(own[0] + own[1] * wavelength, 180.0)
            }
            BeamAbsorption::Exponential { .. } => {
                let square = wavelength * wavelength;
                effect.value = (-own[0] * square).exp();
                effect.by_wavelength = -2.0 * own[0] * square * effect.value;
                effect.by_parameters[first] = -square * effect.value;
                return effect;
            }
            BeamAbsorption::ExponentialLinear { .. } => {
                effect.value = (-own[0] * wavelength).exp();
                effect.by_wavelength = -own[0] * wavelength * effect.value;
                effect.by_parameters[first] = -wavelength * effect.value;
                return effect;
            }
        };
        if let BeamAbsorption::Cylinder {
            smallest: Some(least),
            ..
        } = kind
            && value < least
        {
            return Effect::constant(least, values.len());
        }
        effect.value = value;
        effect.by_wavelength += slope * own[1] * wavelength;
        effect.by_parameters[first] = slope;
        effect.by_parameters[first + 1] = slope * wavelength;
        effect
    }

    fn rates(&self, ray: &Ray, values: &[f64]) -> Tails {
        let d = self.spacing(ray);
        let own = &values[PULSE..];
        // From a sum over consecutive parameters.
        let linear = |first: usize, factors: &[f64], powers: &[f64]| {
            let mut effect = Effect::constant(0.0, values.len());
            for i in 0..factors.len() {
                let part = own[first + i] * factors[i];
                effect.value += part;
                effect.by_wavelength += powers[i] * part;
                effect.by_parameters[PULSE + first + i] = factors[i];
            }
            effect
        };
        let none = Effect::constant(0.0, values.len());
        match self.spec.pulse {
            PulseShape::BackToBack => {
                let mut rise = linear(0, &[1.0, 1.0 / d, d.powf(-0.5)], &[0.0, -1.0, -0.5]);
                let mut fall = linear(3, &[1.0, d.powi(-4), d.powi(-2)], &[0.0, -4.0, -2.0]);
                Given::add(&self.given.rise, d, &mut rise);
                Given::add(&self.given.fall, d, &mut fall);
                Tails {
                    rise,
                    fall,
                    share: none,
                }
            }
            PulseShape::IkedaCarpenter => {
                let square = ray.line.wavelength.powi(2);
                let (beta, kappa) = (1.0 / own[2], own[3]);
                let mut fall = none.clone();
                fall.value = beta;
                fall.by_parameters[PULSE + 2] = -beta * beta;
                let exponent = 81.799 / (kappa * square);
                let mut share = none;
                share.value = (-exponent).exp();
                share.by_wavelength = 2.0 * exponent * share.value;
                share.by_parameters[PULSE + 3] = exponent / kappa * share.value;
                Tails {
                    rise: linear(0, &[1.0, ray.line.wavelength], &[0.0, 1.0]).inverse(),
                    fall,
                    share,
                }
            }
            PulseShape::Crossover => {
                let [rise, fall] =
                    [RISE_TIME, FALL_TIME].map(|first| mixed_time(d, values, first).inverse());
                Tails {
                    rise,
                    fall,
                    share: none,
                }
            }
            PulseShape::Symmetric => Tails {
                rise: none.clone(),
                fall: none.clone(),
                share: none,
            },
        }
    }

    /// The mixed times of rise and fall of the crossover pulse, not those of its two kinds of
    /// neutrons, of which one may have no share where its own is negative. Not linear in where and
    /// how sharply the epithermal ones end, so linear about `values`.
    fn positive_times(
        &self,
        [low, high]: [f64; 2],
        values: &[f64],
        names: &[Parameter],
    ) -> Vec<Condition> {
        const INTERVALS: i32 = 32;
        let shared = &self.shared;
        let own = self.phases.iter().map(|(_, phase, start)| {
            let who = format!(" of the pattern and {phase} together");
            (Some(*start), who)
        });
        let pattern = self.alone.then(|| (None, String::new()));
        let mut all = Vec::new();
        for (own, who) in pattern.into_iter().chain(own) {
            let place = |at: usize| Some(own? + shared.iter().position(|i| *i == at)?);
            let mut sums = values.to_vec();
            for (at, sum) in sums.iter_mut().enumerate() {
                *sum += place(at).map_or(0.0, |own| values[own]) + self.constant(at);
            }
            for i in 0..=INTERVALS {
                let d = low * (high / low).powf(f64::from(i) / f64::from(INTERVALS));
                for (first, what) in [(RISE_TIME, "rise"), (FALL_TIME, "fall")] {
                    let time = mixed_time(d, &sums, first);
                    let slopes = [PLACE, PLACE + 1].into_iter().chain(first..first + 4);
                    let mut offset = time.value;
                    let mut terms = Vec::new();
                    for at in slopes {
                        let slope = time.by_parameters[at];
                        offset -= slope * (sums[at] - self.constant(at));
                        for at in std::iter::once(at).chain(place(at)) {
                            terms.push((names[at].name.clone(), slope));
                        }
                    }
                    all.push(Condition {
                        offset,
                        terms,
                        beside: Vec::new(),
                        slack: 0.0,
                        broken: format!("the time of {what}{who} is not positive at d = {d:.3} Å"),
                    });
                }
            }
        }
        all
    }
}

fn of_pattern(spec: &TimeOfFlight) -> Vec<Parameter> {
    let dif_c = spec.dif_c;
    // σ = 0.1 % of the time.
    let sigma1 = (1.0e-3 * dif_c).powi(2);
    let mut all = vec![
        Parameter::new("pattern/zero", 0.0),
        Parameter::new(DIF_C, dif_c),
        Parameter::new("pattern/difA", 0.0),
        Parameter::new("pattern/difB", 0.0),
        Parameter::new("pattern/sigma0", 0.0),
        Parameter::new("pattern/sigma1", sigma1),
        Parameter::new("pattern/sigma2", 0.0),
        Parameter::new("pattern/sigma_over_d2", 0.0),
        Parameter::new("pattern/sigma_times_d", 0.0),
        Parameter::new("pattern/gamma0", 0.0),
        Parameter::new("pattern/gamma1", 0.0),
        Parameter::new("pattern/gamma2", 0.0),
    ];
    all.extend(pulse_parameters(spec));
    let mut absorbing = |name: &str, default: f64| {
        all.push(Parameter {
            limits: [0.0, 20.0],
            intensity_only: true,
            caution: Some(format!(
                "pattern/{name} is refined: it is hardly separable from the displacement \
                 parameters; better fix it at a measured value"
            )),
            ..Parameter::new(&format!("pattern/{name}"), default)
        });
    };
    match spec.absorption {
        Some(
            BeamAbsorption::Cylinder {
                mu_r, per_angstrom, ..
            }
            | BeamAbsorption::Annulus {
                mu_r, per_angstrom, ..
            },
        ) => {
            absorbing("muR", mu_r);
            absorbing("muR_per_A", per_angstrom);
            if let Some(BeamAbsorption::Annulus { inner, .. }) = spec.absorption {
                all.push(Parameter {
                    limits: [0.0, WIDEST],
                    intensity_only: true,
                    caution: Some(
                        "pattern/inner is refined: it is a measure of the sample holder, and the \
                         absorption coefficient and the displacement parameters imitate it; \
                         better fix it at the measured value"
                            .to_owned(),
                    ),
                    ..Parameter::new("pattern/inner", inner)
                });
            }
        }
        Some(
            BeamAbsorption::Plate { mu_t, per_angstrom }
            | BeamAbsorption::PlateBackwards { mu_t, per_angstrom },
        ) => {
            absorbing("muT", mu_t);
            absorbing("muT_per_A", per_angstrom);
        }
        Some(
            BeamAbsorption::Exponential { coefficient }
            | BeamAbsorption::ExponentialLinear { coefficient },
        ) => {
            absorbing("absorption", coefficient);
        }
        None => {}
    }
    all.extend(spec.curve.iter().flat_map(SpectrumCurve::parameters));
    all
}

fn pulse_parameters(spec: &TimeOfFlight) -> Vec<Parameter> {
    let named = |all: &[(&str, f64)]| -> Vec<Parameter> {
        let all = all.iter();
        all.map(|(name, default)| Parameter::new(&format!("pattern/{name}"), *default))
            .collect()
    };
    match spec.pulse {
        PulseShape::BackToBack => named(&[
            ("alpha0", 0.0),
            ("alpha1", 1.0),
            ("alphaQ", 0.0),
            ("beta0", 0.03),
            ("beta1", 0.01),
            ("betaQ", 0.0),
        ]),
        PulseShape::IkedaCarpenter => {
            let mut all = named(&[
                ("alpha0", 1.0),
                ("alpha1", 1.0),
                ("beta0", 30.0),
                ("kappa", 50.0),
            ]);
            for positive in &mut all[2..] {
                positive.limits = [LEAST, f64::INFINITY];
            }
            all
        }
        PulseShape::Crossover => {
            let mut all = named(&[
                ("zero_e", 0.0),
                ("difC_e", spec.dif_c),
                ("crossover", 1.0),
                ("crossover_width", 1.0),
                ("alpha0_e", 0.0),
                ("alpha1_e", 2.0),
                ("alpha0_t", 5.0),
                ("alpha1_t", 0.0),
                ("beta0_e", 0.0),
                ("beta1_e", 10.0),
                ("beta0_t", 30.0),
                ("beta1_t", 0.0),
            ]);
            all[3].limits = [0.0, f64::INFINITY];
            all
        }
        PulseShape::Symmetric => Vec::new(),
    }
}

/// Mean time of rise or fall, whose four constants are from `first` on, over the epithermal and the
/// thermal neutrons.
fn mixed_time(d: f64, values: &[f64], first: usize) -> Effect {
    let [n, by_d, by_place, by_width] = epithermal(d, &values[PULSE..]);
    let factors = [n, n * d, 1.0 - n, (n - 1.0) / d];
    let powers = [0.0, 1.0, 0.0, -1.0];
    let constants = &values[first..first + 4];
    let step = constants[0] + constants[1] * d - constants[2] + constants[3] / d;
    let mut time = Effect::constant(0.0, values.len());
    time.by_wavelength = by_d * step;
    for (i, constant) in constants.iter().enumerate() {
        time.value += constant * factors[i];
        time.by_wavelength += powers[i] * constant * factors[i];
        time.by_parameters[first + i] = factors[i];
    }
    time.by_parameters[PLACE] = by_place * step;
    time.by_parameters[PLACE + 1] = by_width * step;
    time
}

/// Share of the epithermal neutrons, and its slopes by ln d and by where and how sharply it ends.
fn epithermal(d: f64, pulse: &[f64]) -> [f64; 4] {
    let (place, width) = (pulse[2], pulse[3]);
    let x = width * (place - 1.0 / d);
    let slope = -(-x * x).exp() / PI.sqrt();
    [
        0.5 * erfc(x),
        slope * width / d,
        slope * width,
        slope * (place - 1.0 / d),
    ]
}

impl FixedAngle for Bank {
    fn two_theta(&self) -> f64 {
        self.spec.two_theta
    }

    fn grows_with_spacing(&self) -> bool {
        true
    }

    fn shortest(
        &self,
        [first, _]: [f64; 2],
        margin: f64,
        values: &[f64],
    ) -> Result<f64, EngineError> {
        self.arriving(first - margin, values)
    }

    fn place(&self, ray: &Ray) -> [f64; 2] {
        [self.spacing(ray), 1.0]
    }

    fn places(&self, [first, last]: [f64; 2], values: &[f64]) -> Result<[f64; 2], EngineError> {
        Ok([self.arriving(first, values)?, self.arriving(last, values)?])
    }

    fn momenta(&self, x: &[f64], values: &[f64]) -> Result<Momenta, EngineError> {
        let mut known: Option<f64> = None;
        Momenta::new(x, |time| {
            // Newton's steps from the place before.
            let near = known.and_then(|mut d| {
                for _ in 0..20 {
                    let at = self.time(d, values);
                    let step = (time - at.value) / at.by_wavelength;
                    d *= 1.0 + step;
                    if !(d > 0.0 && step.abs() < 0.5) {
                        return None;
                    }
                    if step.abs() < 1.0e-14 {
                        break;
                    }
                }
                Some(d)
            });
            let d = near.map_or_else(|| self.arriving(time, values), Ok)?;
            known = Some(d);
            let q = 2.0 * PI / d;
            let at = self.time(d, values);
            let by = at.by_parameters.iter().map(|by| q * by / at.by_wavelength);
            Ok((q, by.collect()))
        })
    }

    /// Δ2θ = -2 tan θ Δd/d and Δt = difC Δd.
    fn per_degree(&self, ray: &Ray, values: &[f64]) -> Effect {
        let mut effect = Effect::constant(0.0, values.len());
        let tan = (0.5 * self.spec.two_theta).to_radians().tan();
        let factor = self.spacing(ray) / (2.0 * tan).to_degrees();
        effect.value = factor * values[1];
        effect.by_wavelength = effect.value;
        effect.by_parameters[1] = factor;
        effect
    }

    fn pulse(&self) -> Option<Pulse> {
        self.spec.pulse.exponentials()
    }
}

impl Term for Bank {
    fn spec(&self) -> Option<TermSpec> {
        Some(TermSpec::TimeOfFlight(self.spec.clone()))
    }

    fn parameters(&self) -> Vec<Parameter> {
        let mut all = self.of_pattern.clone();
        let shared = &self.shared;
        for (_, phase, _) in &self.phases {
            for &at in shared {
                let of_pattern = &all[at];
                let name = of_pattern.name.replacen("pattern", phase, 1);
                let caution = of_pattern.caution.as_ref();
                all.push(Parameter {
                    intensity_only: of_pattern.intensity_only,
                    caution: caution.map(|text| text.replace(&of_pattern.name, &name)),
                    ..Parameter::new(&name, 0.0)
                });
            }
        }
        all
    }

    /// Positive widths and rates over the data, each sum once, for the refinement needs independent
    /// conditions. Limits keep the constants of the pattern, but not their sums with those of a
    /// phase.
    fn conditions(&self, values: &[f64]) -> Vec<Condition> {
        const INTERVALS: i32 = 8;
        let Some([low, high]) = self.range else {
            return Vec::new();
        };
        let names = self.parameters();
        let shared = &self.shared;
        let sum = |first: usize, factors: &[f64], own: Option<usize>| -> Vec<(String, f64)> {
            let place = shared.iter().position(|at| *at == first);
            let place = place.expect("nothing that gives the time");
            let firsts = std::iter::once(first).chain(own.map(|start| start + place));
            let pairs = firsts.flat_map(|first| names[first..].iter().zip(factors));
            pairs.map(|(p, c)| (p.name.clone(), *c)).collect()
        };
        let mut all = Vec::new();
        let mut of_phases = |what: &str, end: &str, least: f64, first: usize, factors: &[f64]| {
            for (_, phase, start) in &self.phases {
                all.push(Condition {
                    offset: self.constant(first) - least,
                    terms: sum(first, factors, Some(*start)),
                    beside: Vec::new(),
                    slack: if least > 0.0 { 0.0 } else { 1.0e-9 },
                    broken: format!("the {what} of the pattern and {phase} together is {end}"),
                });
            }
        };
        if self.spec.pulse == PulseShape::IkedaCarpenter {
            for (first, what) in [(2, "time of fall (beta0)"), (3, "kappa")] {
                let end = format!("below {LEAST}");
                of_phases(what, &end, LEAST, PULSE + first, &[1.0]);
            }
        }
        let absorption = self.first_of_absorption;
        match self.spec.absorption {
            Some(
                BeamAbsorption::Cylinder { .. }
                | BeamAbsorption::Annulus { .. }
                | BeamAbsorption::Plate { .. }
                | BeamAbsorption::PlateBackwards { .. },
            ) => {
                for d in [low, high] {
                    let factors = [1.0, self.wavelength(d)];
                    let end = format!("negative at d = {d:.3} Å");
                    of_phases("absorption", &end, 0.0, absorption, &factors);
                }
            }
            Some(BeamAbsorption::Exponential { .. } | BeamAbsorption::ExponentialLinear { .. }) => {
                of_phases("absorption", "negative", 0.0, absorption, &[1.0]);
            }
            None => {}
        }
        if self.spec.pulse == PulseShape::IkedaCarpenter && self.alone {
            for (at, what) in [(2, "beta0"), (3, "kappa")].map(|(i, what)| (PULSE + i, what)) {
                if self.of_pattern[at].limits[0] < LEAST {
                    all.push(Condition {
                        offset: self.constant(at) - LEAST,
                        terms: vec![(names[at].name.clone(), 1.0)],
                        beside: Vec::new(),
                        slack: 0.0,
                        broken: format!("{what} with that of the resolution file is below {LEAST}"),
                    });
                }
            }
        }
        let mut add = |what: &str, d: f64, slack: f64, first: usize, factors: &[f64]| {
            let constants = factors.iter().enumerate();
            let constants = constants.map(|(i, factor)| factor * self.constant(first + i));
            let list = match first {
                SIGMA => &self.given.variance,
                GAMMA => &self.given.lorentzian,
                PULSE => &self.given.rise,
                _ => &self.given.fall,
            };
            let offset = constants.sum::<f64>() + Given::at(list, d)[0];
            let own = self.phases.iter().map(|(_, phase, start)| {
                let who = format!(" of the pattern and {phase} together");
                (Some(*start), who)
            });
            let pattern = self.alone.then(|| (None, String::new()));
            for (own, who) in pattern.into_iter().chain(own) {
                all.push(Condition {
                    offset,
                    terms: sum(first, factors, own),
                    beside: Vec::new(),
                    slack,
                    broken: format!("the {what}{who} is not positive at d = {d:.3} Å"),
                });
            }
        };
        let steps = (0..=INTERVALS).map(|i| f64::from(i) / f64::from(INTERVALS));
        let steps = steps.map(|part| low * (high / low).powf(part));
        // And where a list of the file is lowest.
        let lowest = self.given.lists().into_iter().filter_map(|list| {
            let within = list.iter().filter(|[d, _]| low < *d && *d < high);
            within.min_by(|a, b| a[1].total_cmp(&b[1])).map(|[d, _]| *d)
        });
        let mut spacings: Vec<f64> = steps.chain(lowest).collect();
        spacings.sort_by(f64::total_cmp);
        spacings.dedup();
        for d in spacings {
            let square = d * d;
            add(
                "Gaussian variance (sigma0, sigma1, sigma2, sigma_over_d2, sigma_times_d)",
                d,
                1.0e-9,
                SIGMA,
                &[1.0, square, square * square, 1.0 / square, d],
            );
            add(
                "Lorentzian width (gamma0, gamma1, gamma2)",
                d,
                1.0e-9,
                GAMMA,
                &[1.0, d, square],
            );
            if self.spec.pulse == PulseShape::BackToBack {
                let rise = "rate of rise (alpha0, alpha1, alphaQ)";
                add(rise, d, 0.0, PULSE, &[1.0, 1.0 / d, d.powf(-0.5)]);
                let fall = "rate of fall (beta0, beta1, betaQ)";
                add(fall, d, 0.0, PULSE + 3, &[1.0, d.powi(-4), d.powi(-2)]);
            }
        }
        for d in [low, high] {
            match self.spec.pulse {
                PulseShape::BackToBack | PulseShape::Crossover | PulseShape::Symmetric => {}
                PulseShape::IkedaCarpenter => {
                    let rate = "rate of rise (alpha0, alpha1)";
                    add(rate, d, 0.0, PULSE, &[1.0, self.wavelength(d)]);
                }
            }
        }
        if self.spec.pulse == PulseShape::Crossover {
            all.extend(self.positive_times([low, high], values, &names));
        }
        all
    }

    /// d⁴ sin θ, Von Dreele, Jorgensen & Windsor, J. Appl. Cryst. 15 (1982) 581, times the
    /// spectrum and the absorption.
    fn intensity(&self, ray: &Ray, values: &[f64]) -> Option<Effect> {
        let d = self.spacing(ray);
        let mut total = Effect::constant(0.0, values.len());
        total.value = d.powi(4) * (0.5 * self.spec.two_theta).to_radians().sin();
        total.by_wavelength = 4.0 * total.value;
        let all = 0..values.len();
        if let Some(spectrum) = &self.spectrum {
            let time = self.time(d, values);
            let [value, slope] = spectrum.at(time.value);
            let mut incident = time.scaled(slope);
            incident.value = value;
            total = total.times(&incident, &all);
        }
        if let Some(curve) = &self.spec.curve {
            let time = self.time(d, values);
            let (factor, slope) = curve.factor(time.value, self.first_of_curve, values);
            let mut incident = time.scaled(slope);
            incident.value = factor.value;
            let own = self.first_of_curve..self.first_of_curve + curve.terms;
            incident.by_parameters[own.clone()].copy_from_slice(&factor.by_parameters[own]);
            total = total.times(&incident, &all);
        }
        if let Some(kind) = self.spec.absorption {
            let [absorption] = self.summed(ray, values, |values| {
                [self.absorption(kind, ray.line.wavelength, values)]
            });
            total = total.times(&absorption, &all);
        }
        Some(total)
    }

    fn shift(&self, ray: &Ray, values: &[f64]) -> Option<Effect> {
        Some(self.time(self.spacing(ray), values))
    }

    fn widths(&self, ray: &Ray, values: &[f64]) -> Option<Widths> {
        let d = self.spacing(ray);
        let sum = |values: &[f64], first: usize, factors: &[f64], powers: &[f64], list| {
            let mut effect = Effect::constant(0.0, values.len());
            for (i, &factor) in factors.iter().enumerate() {
                let part = values[first + i] * factor;
                effect.value += part;
                effect.by_wavelength += powers[i] * part;
                effect.by_parameters[first + i] = factor;
            }
            Given::add(list, d, &mut effect);
            effect.not_negative(1.0e-9)
        };
        let given = &self.given;
        let factors = [1.0, d * d, d.powi(4), d.powi(-2), d];
        let [variance, lorentzian] = self.summed(ray, values, |values| {
            [
                sum(
                    values,
                    SIGMA,
                    &factors,
                    &[0.0, 2.0, 4.0, -2.0, 1.0],
                    &given.variance,
                ),
                sum(
                    values,
                    GAMMA,
                    &[1.0, d, d * d],
                    &[0.0, 1.0, 2.0],
                    &given.lorentzian,
                ),
            ]
        });
        Some(Widths {
            variance,
            lorentzian,
            form: None,
        })
    }

    fn tails(&self, ray: &Ray, values: &[f64]) -> Option<Tails> {
        self.spec.pulse.exponentials()?;
        let [rise, fall, share] = self.summed(ray, values, |values| {
            let Tails { rise, fall, share } = self.rates(ray, values);
            [rise, fall, share]
        });
        Some(Tails { rise, fall, share })
    }

    fn warnings(&self, _: [f64; 2]) -> Vec<String> {
        let mut warnings = Vec::new();
        let given = &self.given;
        if let Some([low, high]) = self.range {
            let ends = given.lists().into_iter().filter_map(|list| {
                let (first, last) = (list.first()?, list.last()?);
                (low < first[0] || last[0] < high).then_some([first[0], last[0]])
            });
            let mut ends: Vec<[f64; 2]> = ends.collect();
            ends.dedup();
            for [first, last] in ends {
                warnings.push(format!(
                    "a list of the resolution file goes from d = {first:.3} to {last:.3} Å and \
                     the data from {low:.3} to {high:.3} Å: its end values are taken beyond"
                ));
            }
        }
        warnings
    }
}

/// The pulse of the source under the pseudo-Voigt of Thompson, Cox & Hastings.
pub(crate) struct Pulsed {
    /// Variance (µs²) every peak has besides its own.
    pub floor: f64,
    pub pulse: Pulse,
}

impl PulseShape {
    /// `None` for one that gives the peaks no rise and no decay.
    pub(crate) fn exponentials(self) -> Option<Pulse> {
        match self {
            Self::BackToBack | Self::Crossover => Some(Pulse::BackToBack),
            Self::IkedaCarpenter => Some(Pulse::IkedaCarpenter),
            Self::Symmetric => None,
        }
    }
}

impl Pulse {
    /// First and last time that the pulse of a peak at 0 reaches; `None` without positive rates.
    pub(crate) fn span(self, tails: &Tails) -> Option<[f64; 2]> {
        let (rise, fall) = (tails.rise.value, tails.fall.value);
        if !(rise > 0.0 && fall > 0.0 && rise.is_finite() && fall.is_finite()) {
            return None;
        }
        Some(match self {
            Self::BackToBack => [-FALL / rise, FALL / fall],
            // t² e⁻ᵅᵗ needs longer than e⁻ᵅᵗ.
            Self::IkedaCarpenter => [0.0, (1.5 * FALL / rise).max(FALL / fall)],
        })
    }
}

/// What draws a pulse.
struct Pulsing {
    position: f64,
    own: Width,
    rates: [f64; 3],
    /// Between the tails, which are series where that is less work.
    near: Range<usize>,
    far: [Option<Far>; 2],
}

impl Shape for Pulsed {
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

    /// Without a Lorentzian part nothing is left a few widths beyond the pulse.
    fn excess(
        &self,
        distance: f64,
        _: f64,
        widths: &Widths,
        _: &[f64],
    ) -> Result<f64, EngineError> {
        if distance == 0.0 {
            return Ok(1.0);
        }
        let [[fwhm, ..], [eta, ..]] =
            thompson_cox_hastings(widths.variance.value + self.floor, widths.lorentzian.value)?;
        let square = (distance / fwhm).powi(2);
        let gaussian = (PI * LN_2).sqrt() * (-4.0 * LN_2 * square).exp() * (1.0 + 4.0 * square);
        Ok(eta + (1.0 - eta) * gaussian)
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
            let tails = peaks.tails[peak];
            let [fwhm, eta] =
                thompson_cox_hastings(widths.variance.value + self.floor, widths.lorentzian.value)?;
            let rates = [&tails.rise, &tails.fall, &tails.share].map(|part| part.value);
            // Without a Lorentzian part nothing is left beyond the exponentials. They end below the
            // rounding error, at e⁻³⁶: a point that crosses a step in the profile stops a fit.
            let support = match (eta[0] == 0.0, self.pulse.span(tails)) {
                (true, Some([low, high])) => {
                    let (low, high) = (3.0 * low, 3.0 * high);
                    let reach = 4.0 * fwhm[0];
                    let first = x.partition_point(|&x| x < position + low - reach);
                    first
                        ..x.partition_point(|&x| x <= position + high + reach)
                            .max(first)
                }
                _ => 0..x.len(),
            };
            let chains = peaks.broadening.iter().enumerate().map(|(row, slopes)| {
                let [by_variance, by_lorentzian, rise, fall, share, ..] = slopes[peak];
                let [by_fwhm, by_eta] =
                    [fwhm, eta].map(|q| q[1] * by_variance + q[2] * by_lorentzian);
                (row, [0.0, by_fwhm, by_eta, rise, fall, share])
            });
            let chains: Vec<(usize, [f64; 6])> = chains.collect();
            let own = Width {
                fwhm: fwhm[0],
                eta: eta[0],
                by_eta: chains.iter().any(|(_, by)| by[2] != 0.0),
            };
            let clear = Far::begins(self.pulse, fwhm[0], rates);
            let place = |reach: f64| {
                let place = x.partition_point(|&x| x < position + reach);
                place.clamp(support.start, support.end)
            };
            let first = place(-clear);
            let last = x.partition_point(|&x| x <= position + clear);
            let last = last.clamp(first, support.end);
            let far = [support.start..first, last..support.end].map(|part| {
                let (true, [Some(first), Some(last)]) = (
                    Far::pays(part.len()),
                    [x[part.clone()].first(), x[part].last()],
                ) else {
                    return None;
                };
                let ends = [first - position, last - position];
                Some(Far::new(self.pulse, ends, own, rates))
            });
            Ok(Drawn {
                support,
                by_position: [1.0, 0.0, 0.0, 0.0, 0.0, 0.0],
                by_angle: [0.0; 6],
                chains,
                with: Pulsing {
                    position,
                    own,
                    rates,
                    near: first..last,
                    far,
                },
            })
        };
        let draw = |drawn: &Drawn<6, Pulsing>, on: Range<usize>, samples: &mut Samples<6>| {
            let &Pulsing {
                position,
                own,
                rates,
                ref near,
                ref far,
            } = &drawn.with;
            let one_by_one = |samples: &mut Samples<6>, x: &[f64]| {
                let points: Vec<[f64; 7]> = (x.iter())
                    .map(|x| pulse(self.pulse, x - position, own, rates))
                    .collect();
                samples.extend(&points);
            };
            let in_columns =
                |samples: &mut Samples<6>,
                 x: &[f64],
                 draw: &dyn Fn(&[f64; BLOCK], &mut Columns)| {
                    let mut columns = [[0.0; BLOCK]; 7];
                    let mut away = [1.0; BLOCK];
                    for x in x.chunks(BLOCK) {
                        (away.iter_mut().zip(x)).for_each(|(away, x)| *away = x - position);
                        draw(&away, &mut columns);
                        samples.extend_columns(x.len(), &columns);
                    }
                };
            let tail = |samples: &mut Samples<6>, x: &[f64], series: &Option<Far>| {
                let Some(series) = series else {
                    return one_by_one(samples, x);
                };
                let wanted = samples.wanted();
                in_columns(samples, x, &|away, columns| {
                    series.at(away, wanted, columns);
                });
            };
            let middle = |samples: &mut Samples<6>, x: &[f64]| {
                let [rise, fall, _] = rates;
                let begins = |rate| Bare::begins(self.pulse, own, rate);
                let (Some(low), Some(high)) = (begins(rise), begins(fall)) else {
                    return one_by_one(samples, x);
                };
                let first = x.partition_point(|&x| x - position <= -low);
                let last = x.partition_point(|&x| x - position < high).max(first);
                let bare = |samples: &mut Samples<6>, x: &[f64], side, rates| {
                    let bare = Bare::new(side, own.fwhm, rates);
                    in_columns(samples, x, &|away, columns| bare.at(away, columns));
                };
                bare(samples, &x[..first], -1.0, [rise, fall]);
                one_by_one(samples, &x[first..last]);
                bare(samples, &x[last..], 1.0, [fall, rise]);
            };
            let near = near.start.clamp(on.start, on.end)..near.end.clamp(on.start, on.end);
            tail(samples, &x[on.start..near.start], &far[0]);
            middle(samples, &x[near.clone()]);
            tail(samples, &x[near.end..on.end], &far[1]);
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
