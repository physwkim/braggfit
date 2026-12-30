//! Peak shapes of closed form, all of unit area.

use std::f64::consts::{LN_2, PI};
use std::ops::Range;
use std::sync::Arc;

use fearless_simd::{Level, dispatch};
use phasesmith_core::{TchShape, TchWidths};
use serde::{Deserialize, Serialize};

use crate::engine::background::{curvature, increasing, spline};
use crate::engine::pattern::execution;
use crate::engine::sampling::Nodes;
use crate::engine::terms::{
    BLOCK, Broadening, Condition, Effect, FORM, Parameter, Peaks, Profile, Shape, Widths,
    voigt_variance,
};
use crate::engine::{EngineError, upstream};

/// Beyond this many FWHM a Gaussian is below 10⁻⁴³ of its height.
const GAUSSIAN_SUPPORT: f64 = 6.0;
/// A Pearson VII function with a larger exponent is a Gaussian in all but name.
const LARGEST_EXPONENT: f64 = 100.0;

/// Shapes with the same width on both sides, by their starting values. 2θ is in degrees.
///
/// All but the last have one FWHM, H. It is that of the Gaussian part of [`Widths`], widened by
/// the Lorentzian part as in a Voigt function, H = 0.5346 L + √(0.2166 L² + G²) (Olivero &
/// Longbothum, J. Quant. Spectrosc. Radiat. Transfer 17 (1977) 233).
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Symmetric {
    Gaussian,
    Lorentzian,
    /// (1 + bx²)⁻²
    ModifiedLorentzian,
    /// (1 + bx²)^(−3/2)
    IntermediateLorentzian,
    /// η L + (1 − η) G with η = `eta[0]` + `eta[1]`·2θ, a share of the area. A refinement looks
    /// for its minimum with η between 0 and 1 first and leaves that range only from there.
    PseudoVoigt {
        eta: [f64; 2],
    },
    /// (1 + bx²)⁻ᵐ with m = `m[0]` + `m[1]`/2θ + `m[2]`/(2θ)², which must stay above ½.
    PearsonVii {
        m: [f64; 3],
    },
    /// H and η from the two widths: J. Appl. Cryst. 20 (1987) 79.
    ThompsonCoxHastings,
}

/// Multiplies a shape by 1 + (P₁Fa + P₂Fb)/tan θ + (P₃Fa + P₄Fb)/tan 2θ, where Fa = 2z exp(−z²),
/// Fb = 2(2z² − 3)Fa and z is the distance from the peak in FWHM: Bérar & Baldinozzi, J. Appl.
/// Cryst. 26 (1993) 128. The area stays 1, but for a peak that axial divergence has made uneven. A
/// peak that is wider on the low-angle side has P₁ < 0.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Asymmetry {
    /// Starting values.
    pub p: [f64; 4],
    /// Peaks at this 2θ (degrees) and above stay symmetric.
    pub below: f64,
}

/// Two halves of pseudo-Voigt functions that meet at the peak, by their starting values.
///
/// [`Widths`] are those of the half at the low end of the axis. η is a share of the height here, so
/// that both parts of both halves are 1 at the peak before the sum is brought to unit area.
///
/// Every rule of a shape in 2θ is one in d (Å) over times of flight and one in E (keV) over
/// energies.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Split {
    /// η = `eta[0]` + `eta[1]`·2θ of the low half.
    pub eta: [f64; 2],
    /// The same of the high half.
    pub eta_right: [f64; 2],
    /// Added to the variance of the high half with tan² θ, tan θ and 1 (deg²), with d⁴, d² and 1
    /// (µs²) or with E², E and 1 (keV²).
    pub wider: [f64; 3],
}

/// What the rules of a shape go by.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Along {
    /// 2θ (degrees).
    Angle,
    /// d (Å), on an axis of times.
    Spacing,
    /// The energy of a line (keV).
    Energy,
}

impl Along {
    /// The factors of the three parts of a variance, and their slopes.
    fn powers(self, at: f64) -> [[f64; 2]; 3] {
        let (x, slope) = match self {
            Self::Angle => {
                let (sin, cos) = (0.5 * at).to_radians().sin_cos();
                (sin / cos, 0.5f64.to_radians() / (cos * cos))
            }
            Self::Spacing => (at * at, 2.0 * at),
            Self::Energy => (at, 1.0),
        };
        [[x * x, 2.0 * x * slope], [x, slope], [1.0, 0.0]]
    }

    fn place(self, at: f64) -> String {
        match self {
            Self::Angle => format!("2θ = {at:.2}°"),
            Self::Spacing => format!("d = {at:.4} Å"),
            Self::Energy => format!("{at:.3} keV"),
        }
    }

    /// What of a shape is about another axis.
    pub(crate) fn refuses(self, shape: &PeakShape) -> Option<&'static str> {
        let is_angle = self == Self::Angle;
        match shape {
            PeakShape::Folded(Folded::Split(_, InstrumentWidths::Angles(_))) if !is_angle => Some(
                "an instrument in the peak shape with widths in degrees: give it sigma and gamma",
            ),
            PeakShape::Folded(Folded::Split(_, InstrumentWidths::Axis(own))) => match self {
                Self::Angle => {
                    Some("an instrument in the peak shape with sigma and gamma: give it U to Y")
                }
                Self::Energy if own.sigma_over_d2 != 0.0 || own.sigma_times_d != 0.0 => {
                    Some("widths by d in the peak shape, which are of times of flight")
                }
                _ => None,
            },
            PeakShape::Symmetric(_, Some(_)) | PeakShape::Numerical(_, Some(_)) if !is_angle => {
                Some("an asymmetry of the peak shape, whose rule is in angles")
            }
            PeakShape::Diverging(..) if !is_angle => Some("axial divergence"),
            PeakShape::Triple(..) if !is_angle => {
                Some("a tripled peak shape, whose satellites are at angles")
            }
            _ => None,
        }
    }
}

/// Three pseudo-Voigt functions of the same width and η, by their starting values: X at 2θ + D, Y at
/// 2θ − D and 1 − X − Y at 2θ, with D = 2 tan θ · `offset`: FullProf manual (2001), eq. 3.22. Its
/// `Shp1` is not the length S that the equation suggests but already relative to the wavelength, and
/// the whole distance between the satellites: `offset` is Shp1/2.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Triple {
    /// η = `eta[0]` + `eta[1]`·2θ, a share of the area.
    pub eta: [f64; 2],
    /// X and Y.
    pub satellites: [f64; 2],
    /// Distance of the satellites in wavelength, Δλ/λ.
    pub offset: f64,
}

/// A measured or calculated profile, given at one or more angles. Its FWHM is 1, so that the widths
/// scale it. Between two angles it is interpolated linearly, beyond the first and the last it
/// is that of the nearest one: FullProf manual (2001), `CODFIL.shp`.
#[derive(Debug, PartialEq)]
pub struct Numerical {
    /// 2θ in degrees, or what a [`Split`] goes by on another axis.
    angles: Vec<f64>,
    table: Vec<Vec<f64>>,
    x: Vec<f64>,
    /// Of every angle the heights at unit area, and the second derivatives of the natural spline
    /// through them.
    curves: Vec<[Vec<f64>; 2]>,
}

impl Numerical {
    /// Every entry of `table` is a distance from the peak and the height there at every angle, of
    /// any area; the height beyond the first and the last distance is 0.
    pub fn new(angles: Vec<f64>, table: Vec<Vec<f64>>) -> Result<Self, String> {
        let columns = angles.len() + 1;
        let numbers = || angles.iter().chain(table.iter().flatten());
        if angles.is_empty() || table.len() < 3 || table.iter().any(|row| row.len() != columns) {
            return Err(
                "table needs three or more entries, each of a distance and a height for every \
                 one of angles"
                    .into(),
            );
        }
        if numbers().any(|value| !value.is_finite()) {
            return Err("table or angles is not a finite number".into());
        }
        let x: Vec<f64> = table.iter().map(|row| row[0]).collect();
        if !increasing(&x) || !increasing(&angles) {
            return Err("the distances of table and the angles have to increase".into());
        }
        if !(x[0] < 0.0 && x[x.len() - 1] > 0.0) {
            return Err("table has to reach to both sides of the peak at 0".into());
        }
        let mut curves = Vec::new();
        for column in 1..columns {
            let mut y: Vec<f64> = table.iter().map(|row| row[column]).collect();
            let mut bend = curvature(&x, &y);
            let pieces = (1..x.len()).map(|i| {
                let step = x[i] - x[i - 1];
                0.5 * step * (y[i - 1] + y[i]) - step.powi(3) / 24.0 * (bend[i - 1] + bend[i])
            });
            let area: f64 = pieces.sum();
            if area <= 0.0 {
                return Err("a profile of table has no positive area".into());
            }
            for value in y.iter_mut().chain(&mut bend) {
                *value /= area;
            }
            curves.push([y, bend]);
        }
        Ok(Self {
            angles,
            table,
            x,
            curves,
        })
    }

    /// Index of the profile at this place, with the fraction of the way to the next, and its slope.
    fn place(&self, position: f64) -> [f64; 2] {
        let last = self.angles.len() - 1;
        let next = self.angles.partition_point(|angle| *angle <= position);
        if next == 0 || next > last {
            return [if next == 0 { 0.0 } else { last as f64 }, 0.0];
        }
        let slope = 1.0 / (self.angles[next] - self.angles[next - 1]);
        let along = (position - self.angles[next - 1]) * slope;
        [(next - 1) as f64 + along, slope]
    }

    fn at(&self, x: f64, fwhm: f64, place: f64) -> Point {
        let u = x / fwhm;
        let first = (place as usize).min(self.curves.len().saturating_sub(2));
        let along = place - first as f64;
        let height = |i: usize| {
            let [y, bend] = &self.curves[i];
            spline(&self.x, y, bend, u).unwrap_or_default()
        };
        let here = height(first);
        let next = match self.curves.len() {
            1 => here,
            _ => height(first + 1),
        };
        let [value, slope] = [0, 1].map(|i| (here[i] + along * (next[i] - here[i])) / fwhm);
        Point {
            value,
            by_x: slope / fwhm,
            by: [
                -(value + u * slope) / fwhm,
                (next[0] - here[0]) / fwhm,
                0.0,
                0.0,
                0.0,
                0.0,
                0.0,
            ],
        }
    }
}

/// Fixed widths of an instrument, as `pattern/U` to `pattern/Y`: a variance (deg²) of
/// U tan² θ + V tan θ + W and a Lorentzian FWHM (degrees) of X / cos θ + Y tan θ.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields, rename_all = "UPPERCASE")]
pub struct VoigtWidths {
    #[serde(default)]
    pub u: f64,
    #[serde(default)]
    pub v: f64,
    pub w: f64,
    #[serde(default)]
    pub x: f64,
    #[serde(default)]
    pub y: f64,
}

/// Fixed widths of an instrument on an axis of times or energies, as those of the pattern: a
/// variance of sigma0 + sigma1 d² + sigma2 d⁴ + sigma_over_d2/d² + sigma_times_d d (µs²) and a Lorentzian FWHM of
/// gamma0 + gamma1 d + gamma2 d² (µs), or sigma0 + sigma1 E + sigma2 E² (keV²) and
/// gamma0 + gamma1 E + gamma2 E² (keV).
#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields, default)]
pub struct AxisWidths {
    pub sigma0: f64,
    pub sigma1: f64,
    pub sigma2: f64,
    pub sigma_over_d2: f64,
    pub sigma_times_d: f64,
    pub gamma0: f64,
    pub gamma1: f64,
    pub gamma2: f64,
}

/// Those of an instrument that a [`Split`] is folded with.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(untagged)]
pub enum InstrumentWidths {
    Angles(VoigtWidths),
    Axis(AxisWidths),
}

/// One side of a fixed [`Split`] of an instrument: the FWHM is that of the variance
/// U tan² θ + V tan θ + W, and η = `eta` + `eta_slope`·2θ; on another axis with the factors of
/// `wider` in a [`Split`].
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct HalfWidths {
    #[serde(default, rename = "U")]
    pub u: f64,
    #[serde(default, rename = "V")]
    pub v: f64,
    #[serde(rename = "W")]
    pub w: f64,
    pub eta: f64,
    #[serde(default)]
    pub eta_slope: f64,
}

/// The shape of a sample folded with the fixed one of an instrument. Each side is taken apart into
/// its Gaussian and its Lorentzian FWHM by the relations of Thompson, Cox & Hastings, J. Appl.
/// Cryst. 20 (1987) 79; the variances add up, and so do the Lorentzian FWHM, and the same relations
/// give H and η of the side. That is exact to their precision where both sides are alike, and else
/// an approximation, for a true convolution also rounds the peak.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Folded {
    /// The sample is split, and its η stay between 0 and 1 in the data.
    Split(Split, InstrumentWidths),
    /// The sample has the [`Widths`] as they are, and the instrument is split.
    ThompsonCoxHastings { left: HalfWidths, right: HalfWidths },
}

#[derive(Clone, Copy, Debug, Serialize, Deserialize)]
#[serde(
    untagged,
    expecting = "an instrument has U, V, W, X and Y, or sigma0, sigma1, sigma2, sigma_over_d2, sigma_times_d, gamma0, gamma1 and gamma2 over times and energies, or left and right with U, V, W, eta and eta_slope each"
)]
enum Instrument {
    Widths(InstrumentWidths),
    Split { left: HalfWidths, right: HalfWidths },
}

/// Written as a [`Named`].
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(try_from = "Named", into = "Named")]
pub enum PeakShape {
    Symmetric(Symmetric, Option<Asymmetry>),
    /// Of one phase, with axial divergence laid over it: S/L and H/L of its own, or without them
    /// the divergence of the pattern, which acts on no other shape that a phase has of its own.
    Diverging(Symmetric, Option<Asymmetry>, Option<[f64; 2]>),
    Split(Split),
    Folded(Folded),
    Triple(Triple, Option<Asymmetry>),
    Numerical(Arc<Numerical>, Option<Asymmetry>),
}

#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
enum Name {
    Gaussian,
    Lorentzian,
    ModifiedLorentzian,
    IntermediateLorentzian,
    PseudoVoigt,
    PearsonVii,
    ThompsonCoxHastings,
    SplitPseudoVoigt,
    TriplePseudoVoigt,
    Numerical,
}

#[derive(Clone, Copy, Debug, Serialize, Deserialize)]
#[serde(
    untagged,
    expecting = "axial is true for the divergence of the pattern, or [S/L, H/L] of the phase"
)]
enum Divergence {
    OfPattern(bool),
    Own([f64; 2]),
}

/// A [`PeakShape`] in a file: its name, and the starting values that it takes.
#[derive(Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct Named {
    name: Name,
    #[serde(skip_serializing_if = "Option::is_none")]
    eta: Option<[f64; 2]>,
    #[serde(skip_serializing_if = "Option::is_none")]
    m: Option<[f64; 3]>,
    #[serde(skip_serializing_if = "Option::is_none")]
    eta_right: Option<[f64; 2]>,
    #[serde(skip_serializing_if = "Option::is_none")]
    wider: Option<[f64; 3]>,
    #[serde(skip_serializing_if = "Option::is_none")]
    satellites: Option<[f64; 2]>,
    #[serde(skip_serializing_if = "Option::is_none")]
    offset: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    angles: Option<Vec<f64>>,
    #[serde(skip_serializing_if = "Option::is_none")]
    table: Option<Vec<Vec<f64>>>,
    /// Makes any shape but the split one asymmetric.
    #[serde(skip_serializing_if = "Option::is_none")]
    asymmetry: Option<[f64; 4]>,
    #[serde(skip_serializing_if = "Option::is_none")]
    asymmetry_below: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    axial: Option<Divergence>,
    /// Folds the shape of the sample with that of an instrument.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    instrument: Option<Instrument>,
}

const HALF_LORENTZIAN: [f64; 2] = [0.5, 0.0];

impl PeakShape {
    /// How many pairs of a FWHM and an η it has that one reflection can have of its own.
    pub fn sides(&self) -> usize {
        match self {
            Self::Symmetric(Symmetric::PseudoVoigt { .. }, _)
            | Self::Diverging(Symmetric::PseudoVoigt { .. }, ..) => 1,
            Self::Split(_) | Self::Folded(_) => 2,
            Self::Symmetric(..) | Self::Diverging(..) | Self::Triple(..) | Self::Numerical(..) => 0,
        }
    }
}

impl TryFrom<Named> for PeakShape {
    type Error = String;

    fn try_from(named: Named) -> Result<Self, String> {
        let Named {
            name,
            eta,
            m,
            eta_right,
            wider,
            satellites,
            offset,
            angles,
            table,
            asymmetry,
            asymmetry_below,
            axial,
            instrument,
        } = named;
        let split = name == Name::SplitPseudoVoigt;
        let triple = name == Name::TriplePseudoVoigt;
        let numerical = name == Name::Numerical;
        let axial = match axial {
            None | Some(Divergence::OfPattern(false)) => None,
            Some(Divergence::OfPattern(true)) => Some(None),
            Some(Divergence::Own(own)) => Some(Some(own)),
        };
        if let Some(own) = axial.flatten()
            && !own
                .iter()
                .all(|height| height.is_finite() && *height >= 0.0)
        {
            return Err(format!(
                "axial of {own:?}: S/L and H/L have to be 0 or more"
            ));
        }
        if axial.is_some() && !matches!(name, Name::PseudoVoigt | Name::ThompsonCoxHastings) {
            return Err("axial belongs to pseudo_voigt and thompson_cox_hastings".into());
        }
        if !numerical && (angles.is_some() || table.is_some()) {
            return Err("angles and table belong to the shape numerical".into());
        }
        match (name, instrument) {
            (_, None)
            | (Name::SplitPseudoVoigt, Some(Instrument::Widths(_)))
            | (Name::ThompsonCoxHastings, Some(Instrument::Split { .. })) => {}
            _ => {
                return Err(
                    "split_pseudo_voigt takes an instrument of U, V, W, X and Y, or of sigma and \
                            gamma over times and energies, and thompson_cox_hastings one of left and right"
                        .into(),
                );
            }
        }
        if instrument.is_some() && (axial.is_some() || asymmetry.is_some()) {
            return Err("a shape with an instrument has no asymmetry and no axial: \
                        thompson_cox_hastings beside a resolution file has both"
                .into());
        }
        let given =
            |key, values: Option<&[f64]>, belongs| (key, values.map(<[f64]>::to_vec), belongs);
        for (key, values, belongs) in [
            given(
                "eta",
                eta.as_ref().map(|v| &v[..]),
                split || triple || name == Name::PseudoVoigt,
            ),
            given("m", m.as_ref().map(|v| &v[..]), name == Name::PearsonVii),
            given("eta_right", eta_right.as_ref().map(|v| &v[..]), split),
            given("wider", wider.as_ref().map(|v| &v[..]), split),
            given("satellites", satellites.as_ref().map(|v| &v[..]), triple),
            given("offset", offset.as_ref().map(std::slice::from_ref), triple),
            given("asymmetry", asymmetry.as_ref().map(|v| &v[..]), !split),
            given(
                "asymmetry_below",
                asymmetry_below.as_ref().map(std::slice::from_ref),
                asymmetry.is_some(),
            ),
        ] {
            let Some(values) = values else { continue };
            if !belongs {
                return Err(match key {
                    "asymmetry_below" => "asymmetry_below needs asymmetry".into(),
                    _ => format!("{key} does not belong to this peak shape"),
                });
            }
            if values.iter().any(|value| !value.is_finite()) {
                return Err(format!("{key} is not a finite number"));
            }
        }
        let asymmetry = asymmetry.map(|p| Asymmetry {
            p,
            below: asymmetry_below.unwrap_or(180.0),
        });
        let symmetric = match name {
            Name::Gaussian => Symmetric::Gaussian,
            Name::Lorentzian => Symmetric::Lorentzian,
            Name::ModifiedLorentzian => Symmetric::ModifiedLorentzian,
            Name::IntermediateLorentzian => Symmetric::IntermediateLorentzian,
            Name::PseudoVoigt => Symmetric::PseudoVoigt {
                eta: eta.unwrap_or(HALF_LORENTZIAN),
            },
            Name::PearsonVii => Symmetric::PearsonVii {
                m: m.unwrap_or([2.0, 0.0, 0.0]),
            },
            Name::ThompsonCoxHastings => match instrument {
                Some(Instrument::Split { left, right }) => {
                    let folded = Folded::ThompsonCoxHastings { left, right };
                    return Ok(Self::Folded(folded));
                }
                _ => Symmetric::ThompsonCoxHastings,
            },
            Name::SplitPseudoVoigt => {
                let split = Split {
                    eta: eta.unwrap_or(HALF_LORENTZIAN),
                    eta_right: eta_right.unwrap_or(HALF_LORENTZIAN),
                    wider: wider.unwrap_or_default(),
                };
                return Ok(match instrument {
                    Some(Instrument::Widths(own)) => Self::Folded(Folded::Split(split, own)),
                    _ => Self::Split(split),
                });
            }
            Name::Numerical => {
                let (Some(angles), Some(table)) = (angles, table) else {
                    return Err("numerical needs angles and table".into());
                };
                let numerical = Arc::new(Numerical::new(angles, table)?);
                return Ok(Self::Numerical(numerical, asymmetry));
            }
            Name::TriplePseudoVoigt => {
                let (Some(satellites), Some(offset)) = (satellites, offset) else {
                    return Err("triple_pseudo_voigt needs satellites and offset".into());
                };
                let triple = Triple {
                    eta: eta.unwrap_or(HALF_LORENTZIAN),
                    satellites,
                    offset,
                };
                return Ok(Self::Triple(triple, asymmetry));
            }
        };
        Ok(match axial {
            Some(own) => Self::Diverging(symmetric, asymmetry, own),
            None => Self::Symmetric(symmetric, asymmetry),
        })
    }
}

impl From<PeakShape> for Named {
    fn from(shape: PeakShape) -> Self {
        let (name, eta, m) = match &shape {
            PeakShape::Symmetric(symmetric, _) | PeakShape::Diverging(symmetric, ..) => {
                match symmetric {
                    Symmetric::Gaussian => (Name::Gaussian, None, None),
                    Symmetric::Lorentzian => (Name::Lorentzian, None, None),
                    Symmetric::ModifiedLorentzian => (Name::ModifiedLorentzian, None, None),
                    Symmetric::IntermediateLorentzian => (Name::IntermediateLorentzian, None, None),
                    Symmetric::PseudoVoigt { eta } => (Name::PseudoVoigt, Some(*eta), None),
                    Symmetric::PearsonVii { m } => (Name::PearsonVii, None, Some(*m)),
                    Symmetric::ThompsonCoxHastings => (Name::ThompsonCoxHastings, None, None),
                }
            }
            PeakShape::Split(split) | PeakShape::Folded(Folded::Split(split, _)) => {
                (Name::SplitPseudoVoigt, Some(split.eta), None)
            }
            PeakShape::Folded(_) => (Name::ThompsonCoxHastings, None, None),
            PeakShape::Triple(triple, _) => (Name::TriplePseudoVoigt, Some(triple.eta), None),
            PeakShape::Numerical(..) => (Name::Numerical, None, None),
        };
        let axial = match shape {
            PeakShape::Diverging(_, _, None) => Some(Divergence::OfPattern(true)),
            PeakShape::Diverging(_, _, Some(own)) => Some(Divergence::Own(own)),
            _ => None,
        };
        let (mut asymmetry, mut split, mut triple, mut numerical) = (None, None, None, None);
        let mut instrument = None;
        match shape {
            PeakShape::Symmetric(_, given) | PeakShape::Diverging(_, given, _) => asymmetry = given,
            PeakShape::Split(given) => split = Some(given),
            PeakShape::Folded(Folded::Split(given, own)) => {
                split = Some(given);
                instrument = Some(Instrument::Widths(own));
            }
            PeakShape::Folded(Folded::ThompsonCoxHastings { left, right }) => {
                instrument = Some(Instrument::Split { left, right });
            }
            PeakShape::Triple(given, skewed) => {
                triple = Some(given);
                asymmetry = skewed;
            }
            PeakShape::Numerical(given, skewed) => {
                numerical = Some(given);
                asymmetry = skewed;
            }
        }
        Self {
            name,
            eta,
            m,
            eta_right: split.map(|split| split.eta_right),
            wider: split.map(|split| split.wider),
            satellites: triple.map(|triple| triple.satellites),
            offset: triple.map(|triple| triple.offset),
            angles: numerical.as_ref().map(|given| given.angles.clone()),
            table: numerical.map(|given| given.table.clone()),
            asymmetry: asymmetry.map(|asymmetry| asymmetry.p),
            asymmetry_below: asymmetry.map(|asymmetry| asymmetry.below),
            axial,
            instrument,
        }
    }
}

/// A [`PeakShape`] for the peaks of a pattern or of one phase.
#[derive(Clone, Debug)]
pub(crate) struct Analytic {
    pub shape: PeakShape,
    /// First part of the names of its parameters.
    pub owner: String,
    pub along: Along,
    /// Variance every peak has besides its own, in the square of the unit of the axis.
    pub floor: f64,
    /// Those of the ends of the data. The rules of η and m are known between them alone: a line
    /// outside has the value at the end, or η could go below zero there and its tails with it.
    pub span: [f64; 2],
}

/// How many [`Quantities`] fix a shape without an asymmetry. The factors of Fa and Fb come behind.
const PLAIN: usize = 5;

/// What a shape at one place is made of, or the slopes of that by one variable.
pub(crate) type Numbers = [f64; PLAIN + 2];

/// The numbers that fix the shape of one peak. For a symmetric shape: H, then η or m; for a split
/// one: H and η of the low-angle half, then of the other; for a triple one: H, η, D, X and Y; for a
/// numerical one: H and the place among its profiles. From [`PLAIN`] on for all: the factors of Fa
/// and Fb.
pub(crate) struct Quantities {
    pub value: Numbers,
    /// At constant widths.
    pub by_angle: Numbers,
    by_variance: Numbers,
    by_lorentzian: Numbers,
    pub by_own: Vec<Numbers>,
    /// How much of [`Widths::form`] counts: not what would take η out of its range.
    by_form: [f64; 4],
}

impl Quantities {
    /// The slopes by what changes the variance and the others as much as given.
    pub(crate) fn by_widths(&self, by: &Broadening) -> Numbers {
        std::array::from_fn(|i| {
            let form = self
                .by_form
                .get(i)
                .map_or(0.0, |share| share * by[FORM + i]);
            self.by_variance[i] * by[0] + self.by_lorentzian[i] * by[1] + form
        })
    }

    /// Adds what one reflection has of its own, η held between 0 and 1.
    fn reshape(&mut self, form: &[Effect; 4]) {
        self.by_form = [1.0; 4];
        for (i, added) in form.iter().enumerate() {
            let sum = self.value[i] + added.value;
            if i % 2 == 0 {
                self.value[i] = sum;
                continue;
            }
            self.value[i] = sum.clamp(0.0, 1.0);
            if self.value[i] != sum {
                self.by_form[i] = 0.0;
                let slopes = [
                    &mut self.by_angle,
                    &mut self.by_variance,
                    &mut self.by_lorentzian,
                ];
                for slope in slopes.into_iter().chain(&mut self.by_own) {
                    slope[i] = 0.0;
                }
            }
        }
    }

    /// Lays widths that change by `along` with the place over the side whose H and η begin at `side`.
    fn fold(&mut self, side: usize, added: [f64; 2], along: [f64; 2]) -> Result<(), EngineError> {
        let (parts, apart) = taken_apart(self.value[side], self.value[side + 1]);
        let sums = [parts[0] + added[0], parts[1] + added[1]];
        let (value, together) = put_together(sums)?;
        self.value[side..side + 2].copy_from_slice(&value);
        let slopes = [
            &mut self.by_angle,
            &mut self.by_variance,
            &mut self.by_lorentzian,
        ];
        for slope in slopes.into_iter().chain(&mut self.by_own) {
            let own = times(&apart, [slope[side], slope[side + 1]]);
            slope[side..side + 2].copy_from_slice(&times(&together, own));
        }
        let along = times(&together, along);
        self.by_angle[side] += along[0];
        self.by_angle[side + 1] += along[1];
        Ok(())
    }
}

/// Of η as a share of the height, its share of the area, and the slope.
fn of_area(eta: f64) -> [f64; 2] {
    let [gaussian, lorentzian] = unit_areas();
    let ratio = lorentzian / gaussian;
    let whole = 1.0 + eta * (ratio - 1.0);
    [eta * ratio / whole, ratio / (whole * whole)]
}

/// The inverse of [`of_area`].
fn of_height(share: f64) -> [f64; 2] {
    let [gaussian, lorentzian] = unit_areas();
    let ratio = lorentzian / gaussian;
    let whole = ratio - share * (ratio - 1.0);
    [share / whole, ratio / (whole * whole)]
}

/// FWHM of the Gaussian and the Lorentzian whose convolution a peak is, of its low and its high
/// side, on the axis of the pattern: from H and η by the inverse of Thompson, Cox & Hastings,
/// J. Appl. Cryst. 20 (1987) 79.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct Voigt {
    pub gaussian: [f64; 2],
    pub lorentzian: [f64; 2],
}

/// Variance and Lorentzian FWHM of a side of FWHM H and Lorentzian share η of the height, from 0 to
/// 1, and the slopes of each by H and η.
fn taken_apart(fwhm: f64, eta: f64) -> ([f64; 2], [[f64; 2]; 2]) {
    let [share, by_eta] = of_area(eta);
    // Both ratios to H, by Newton's method: the first rises evenly, and the second comes down to
    // the root from above.
    let mut q = share;
    let mut slope = 1.0;
    for _ in 0..20 {
        slope = 1.36603 - 2.0 * 0.47719 * q + 3.0 * 0.11116 * q * q;
        let value = q * (1.36603 + q * (-0.47719 + q * 0.11116));
        q -= (value - share) / slope;
    }
    // The coefficients add up to 1 to five digits only.
    let q = q.clamp(0.0, 1.0);
    let d_q = by_eta / slope;
    let mut g: f64 = 1.0;
    let mut d_g = 0.0;
    for _ in 0..60 {
        let by_g = 5.0 * g.powi(4)
            + 4.0 * 2.69269 * g.powi(3) * q
            + 3.0 * 2.42843 * g * g * q * q
            + 2.0 * 4.47163 * g * q.powi(3)
            + 0.07842 * q.powi(4);
        let by_q = 2.69269 * g.powi(4)
            + 2.0 * 2.42843 * g.powi(3) * q
            + 3.0 * 4.47163 * g * g * q * q
            + 4.0 * 0.07842 * g * q.powi(3)
            + 5.0 * q.powi(4);
        let value = g.powi(5)
            + 2.69269 * g.powi(4) * q
            + 2.42843 * g.powi(3) * q * q
            + 4.47163 * g * g * q.powi(3)
            + 0.07842 * g * q.powi(4)
            + q.powi(5);
        d_g = -by_q / by_g * d_q;
        g = (g - (value - 1.0) / by_g).max(0.0);
    }
    let unit = 1.0 / (8.0 * LN_2);
    (
        [unit * (fwhm * g).powi(2), fwhm * q],
        [
            [
                2.0 * unit * fwhm * g * g,
                2.0 * unit * fwhm * fwhm * g * d_g,
            ],
            [q, fwhm * d_q],
        ],
    )
}

/// The inverse of [`taken_apart`].
fn put_together([v, l]: [f64; 2]) -> Result<([f64; 2], [[f64; 2]; 2]), EngineError> {
    let [[fwhm, h_by_v, h_by_l], [share, by_v, by_l]] = thompson_cox_hastings(v, l)?;
    let [eta, by_share] = of_height(share);
    Ok((
        [fwhm, eta],
        [[h_by_v, h_by_l], [by_share * by_v, by_share * by_l]],
    ))
}

fn times(matrix: &[[f64; 2]; 2], by: [f64; 2]) -> [f64; 2] {
    matrix.map(|row| row[0] * by[0] + row[1] * by[1])
}

/// Variance and Lorentzian FWHM that an instrument adds to one side, and their slopes.
type Added = [[f64; 2]; 2];

fn no_width(along: Along, at: f64) -> EngineError {
    EngineError::Unsupported(format!(
        "the instrument in the peak shape has no width or no Lorentzian share between 0 and 1 at \
         {}",
        along.place(at)
    ))
}

impl InstrumentWidths {
    fn at(&self, along: Along, place: f64) -> Result<Added, EngineError> {
        match self {
            Self::Angles(own) => own.at(place),
            Self::Axis(own) => own.at(along, place),
        }
    }
}

impl AxisWidths {
    fn at(&self, along: Along, place: f64) -> Result<Added, EngineError> {
        let sum = |factors: [[f64; 2]; 3], by: [f64; 3]| {
            let parts = factors.iter().zip(by);
            parts.fold([0.0; 2], |[value, slope], (factor, by)| {
                [value + factor[0] * by, slope + factor[1] * by]
            })
        };
        let gaussian = [self.sigma2, self.sigma1, self.sigma0];
        let [mut variance, mut by_place] = sum(along.powers(place), gaussian);
        variance += self.sigma_over_d2 / (place * place) + self.sigma_times_d * place;
        by_place += self.sigma_times_d - 2.0 * self.sigma_over_d2 / place.powi(3);
        let squares = Along::Energy.powers(place);
        let lorentzian = sum(squares, [self.gamma2, self.gamma1, self.gamma0]);
        if !(variance > 0.0 && lorentzian[0] >= 0.0) {
            return Err(no_width(along, place));
        }
        Ok([[variance, lorentzian[0]], [by_place, lorentzian[1]]])
    }
}

impl VoigtWidths {
    fn at(&self, angle: f64) -> Result<Added, EngineError> {
        let (sin, cos) = (0.5 * angle).to_radians().sin_cos();
        let (tan, step) = (sin / cos, 0.5f64.to_radians());
        let d_tan = step / (cos * cos);
        let variance = self.w + tan * (self.v + tan * self.u);
        let lorentzian = self.x / cos + self.y * tan;
        if !(variance > 0.0 && lorentzian >= 0.0) {
            return Err(no_width(Along::Angle, angle));
        }
        Ok([
            [variance, lorentzian],
            [
                (2.0 * self.u * tan + self.v) * d_tan,
                self.x * tan / cos * step + self.y * d_tan,
            ],
        ])
    }
}

impl HalfWidths {
    fn at(&self, along: Along, place: f64) -> Result<Added, EngineError> {
        let factors = along
            .powers(place)
            .into_iter()
            .zip([self.u, self.v, self.w]);
        let [variance, by_place] = factors.fold([0.0; 2], |[value, slope], (factor, by)| {
            [value + factor[0] * by, slope + factor[1] * by]
        });
        let eta = self.eta + self.eta_slope * place;
        if !(variance > 0.0 && (0.0..=1.0).contains(&eta)) {
            return Err(no_width(along, place));
        }
        let fwhm = (8.0 * LN_2 * variance).sqrt();
        let (parts, slopes) = taken_apart(fwhm, eta);
        let slopes = times(&slopes, [4.0 * LN_2 * by_place / fwhm, self.eta_slope]);
        Ok([parts, slopes])
    }
}

/// Whether the axial divergence can be laid over the shape: it needs a pseudo-Voigt function of one
/// FWHM and one η.
pub(crate) fn takes_axial(shape: &PeakShape) -> bool {
    matches!(
        shape,
        PeakShape::Symmetric(
            Symmetric::ThompsonCoxHastings | Symmetric::PseudoVoigt { .. },
            _
        )
    )
}

/// A value, its slope by the distance from the peak and by the [`Quantities`].
#[derive(Clone, Copy, Default)]
pub(crate) struct Point {
    pub value: f64,
    pub by_x: f64,
    pub by: Numbers,
}

/// lnΓ(m) − lnΓ(m − ½) and its derivative.
fn half_step(m: f64) -> [f64; 2] {
    let stirling = |z: f64| {
        let w = 1.0 / (z * z);
        let series = 1.0 / 12.0 - w * (1.0 / 360.0 - w * (1.0 / 1260.0 - w / 1680.0));
        let slope = 1.0 / 12.0 - w * (1.0 / 120.0 - w * (1.0 / 252.0 - w / 240.0));
        [
            (z - 0.5) * z.ln() - z + series / z,
            z.ln() - 0.5 / z - w * slope,
        ]
    };
    let (mut z, mut below) = (m, [0.0, 0.0]);
    while z < 16.0 {
        below[0] += (-0.5 / z).ln_1p();
        below[1] += 0.5 / (z * (z - 0.5));
        z += 1.0;
    }
    let (upper, lower) = (stirling(z), stirling(z - 0.5));
    [0, 1].map(|i| upper[i] - lower[i] + below[i])
}

/// (1 + bx²)⁻ᵐ of unit area and FWHM.
#[derive(Clone, Copy)]
struct Power {
    m: f64,
    /// 2^(1/m) − 1, and its slope by m.
    k: [f64; 2],
    /// Logarithm of the height at unit FWHM, and its slope by m.
    height: [f64; 2],
}

impl Power {
    fn new(m: f64) -> Self {
        let k = (LN_2 / m).exp_m1();
        let slope = -(k + 1.0) * LN_2 / (m * m);
        let gamma = half_step(m);
        Self {
            m,
            k: [k, slope],
            height: [
                gamma[0] + 0.5 * (4.0 * k / PI).ln(),
                gamma[1] + 0.5 * slope / k,
            ],
        }
    }

    /// The value, and its slopes by x, H and m.
    fn at(&self, x: f64, fwhm: f64) -> [f64; 4] {
        let Self { m, k, height } = self;
        let u = x / fwhm;
        let w = 4.0 * k[0] * u * u;
        let value = (height[0] - m * w.ln_1p()).exp() / fwhm;
        let fall = 8.0 * m * k[0] * u / (1.0 + w);
        [
            value,
            -value * fall / fwhm,
            value * (u * fall - 1.0) / fwhm,
            value * (height[1] - w.ln_1p() - m * 4.0 * u * u * k[1] / (1.0 + w)),
        ]
    }
}

/// A Gaussian and a Lorentzian of FWHM 1 and height 1 at u, with their slopes.
fn unit_pair(u: f64) -> [[f64; 2]; 2] {
    let gaussian = (-4.0 * LN_2 * u * u).exp();
    let lorentzian = 1.0 / (1.0 + 4.0 * u * u);
    [
        [gaussian, -8.0 * LN_2 * u * gaussian],
        [lorentzian, -8.0 * u * lorentzian * lorentzian],
    ]
}

/// Areas of the two of [`unit_pair`].
fn unit_areas() -> [f64; 2] {
    [0.5 * (PI / LN_2).sqrt(), 0.5 * PI]
}

/// Of area 1, with the slopes by `x`, FWHM and η.
pub(crate) fn pseudo_voigt(x: f64, fwhm: f64, eta: f64) -> [f64; 4] {
    let u = x / fwhm;
    let [[g, dg], [l, dl]] = unit_pair(u);
    let [area_g, area_l] = unit_areas();
    let (g, dg, l, dl) = (g / area_g, dg / area_g, l / area_l, dl / area_l);
    let value = (g + eta * (l - g)) / fwhm;
    let slope = (dg + eta * (dl - dg)) / fwhm;
    [
        value,
        slope / fwhm,
        -(value + u * slope) / fwhm,
        (l - g) / fwhm,
    ]
}

/// Of unit area, with one height for both halves.
pub(crate) fn split(x: f64, quantities: &Numbers) -> Point {
    let side = if x < 0.0 { 0 } else { 2 };
    let (fwhm, eta) = (quantities[side], quantities[side + 1]);
    let u = x / fwhm;
    let [[g, dg], [l, dl]] = unit_pair(u);
    let [area_g, area_l] = unit_areas();
    let breadth = |eta: f64| 0.5 * (area_g + eta * (area_l - area_g));
    let halves = [0, 2].map(|i| breadth(quantities[i + 1]));
    let area = quantities[0] * halves[0] + quantities[2] * halves[1];
    let value = (g + eta * (l - g)) / area;
    let slope = (dg + eta * (dl - dg)) / area;
    let mut by = Numbers::default();
    for (i, half) in [(0, halves[0]), (2, halves[1])] {
        by[i] = -value * half / area;
        by[i + 1] = -value * quantities[i] * 0.5 * (area_l - area_g) / area;
    }
    by[side] -= u * slope / fwhm;
    by[side + 1] += (l - g) / area;
    Point {
        value,
        by_x: slope / fwhm,
        by,
    }
}

fn triple(x: f64, quantities: &Numbers) -> Point {
    let [fwhm, eta, distance, above, below, ..] = *quantities;
    let [high, centre, low] = [x - distance, x, x + distance].map(|x| pseudo_voigt(x, fwhm, eta));
    let [value, by_x, by_fwhm, by_eta] = std::array::from_fn(|i| {
        above * high[i] + (1.0 - above - below) * centre[i] + below * low[i]
    });
    Point {
        value,
        by_x,
        by: [
            by_fwhm,
            by_eta,
            below * low[1] - above * high[1],
            high[0] - centre[0],
            low[0] - centre[0],
            0.0,
            0.0,
        ],
    }
}

impl Asymmetry {
    pub(crate) fn parameters(self, owner: &str) -> impl Iterator<Item = Parameter> {
        (self.p.into_iter().enumerate())
            .map(move |(i, p)| Parameter::new(&format!("{owner}/asymmetry_{}", i + 1), p))
    }

    /// The factors of Fa and Fb by the parameters, and their slopes by 2θ over those parameters.
    pub(crate) fn factors(self, position: f64) -> [[f64; 2]; 2] {
        if position >= self.below {
            return [[0.0; 2]; 2];
        }
        let cotangent = |angle: f64, times: f64| {
            let (sin, cos) = angle.to_radians().sin_cos();
            [cos / sin, -times.to_radians() / (sin * sin)]
        };
        let (half, full) = (cotangent(0.5 * position, 0.5), cotangent(position, 1.0));
        [[half[0], full[0]], [half[1], full[1]]]
    }
}

/// 1 + a Fa + b Fb at z, and its slopes by z, a and b.
pub(crate) fn asymmetry_factor(z: f64, a: f64, b: f64) -> [f64; 4] {
    let gauss = (-z * z).exp();
    let (odd, d_odd) = (2.0 * z * gauss, 2.0 * (1.0 - 2.0 * z * z) * gauss);
    let (even, d_even) = (2.0 * (2.0 * z * z - 3.0), 8.0 * z);
    [
        1.0 + (a + b * even) * odd,
        (a + b * even) * d_odd + b * d_even * odd,
        odd,
        even * odd,
    ]
}

/// Multiplies a shape of FWHM `quantities[0]` by 1 + a Fa + b Fb.
fn skew(point: Point, x: f64, quantities: &Numbers) -> Point {
    let (fwhm, a, b) = (quantities[0], quantities[PLAIN], quantities[PLAIN + 1]);
    let z = x / fwhm;
    let [factor, by_z, by_a, by_b] = asymmetry_factor(z, a, b);
    let slope = by_z / fwhm;
    let mut by = point.by.map(|d| d * factor);
    by[0] -= point.value * slope * z;
    by[PLAIN] = point.value * by_a;
    by[PLAIN + 1] = point.value * by_b;
    Point {
        value: point.value * factor,
        by_x: point.by_x * factor + point.value * slope,
        by,
    }
}

/// H and η with their slopes by the variance and by the Lorentzian FWHM.
pub(crate) fn thompson_cox_hastings(v: f64, l: f64) -> Result<[[f64; 3]; 2], EngineError> {
    let [variance, by_v, by_l] = voigt_variance(v, l);
    let gaussian = (8.0 * LN_2 * variance).sqrt();
    let shape = TchShape::from_component_fwhm(TchWidths {
        gaussian_fwhm: gaussian,
        lorentzian_fwhm: l,
    })
    .map_err(upstream)?;
    let chain = |value: f64, by_gaussian: f64, by_lorentzian: f64| {
        let by_variance = by_gaussian * 4.0 * LN_2 / gaussian;
        [
            value,
            by_variance * by_v,
            by_variance * by_l + by_lorentzian,
        ]
    };
    Ok([
        chain(
            shape.total_fwhm,
            shape.d_total_fwhm_d_gaussian_fwhm,
            shape.d_total_fwhm_d_lorentzian_fwhm,
        ),
        chain(
            shape.eta,
            shape.d_eta_d_gaussian_fwhm,
            shape.d_eta_d_lorentzian_fwhm,
        ),
    ])
}

/// The one FWHM of [`Symmetric`], with its slopes by the variance and by the Lorentzian FWHM.
fn single_width(v: f64, l: f64) -> Result<[f64; 3], EngineError> {
    if !(v > 0.0 && l >= 0.0) {
        return Err(EngineError::Unsupported(format!(
            "a peak of variance {v} deg² and Lorentzian width {l}°"
        )));
    }
    let root = (0.2166 * l * l + 8.0 * LN_2 * v).sqrt();
    // 0.5346 to one digit more, so that H = L where G = 0.
    let share = 1.0 - 0.2166f64.sqrt();
    Ok([
        share * l + root,
        4.0 * LN_2 / root,
        share + 0.2166 * l / root,
    ])
}

impl Analytic {
    fn asymmetry(&self) -> Option<Asymmetry> {
        match &self.shape {
            PeakShape::Symmetric(_, own)
            | PeakShape::Diverging(_, own, _)
            | PeakShape::Triple(_, own)
            | PeakShape::Numerical(_, own) => *own,
            PeakShape::Split(_) | PeakShape::Folded(_) => None,
        }
    }

    fn variance(&self, widths: &Widths) -> f64 {
        widths.variance.value + self.floor
    }

    /// The Lorentzian shares between 0 and 1 at both ends of the data.
    fn mixtures(&self) -> Vec<Condition> {
        let names: &[&str] = match &self.shape {
            PeakShape::Symmetric(Symmetric::PseudoVoigt { .. }, _)
            | PeakShape::Diverging(Symmetric::PseudoVoigt { .. }, ..)
            | PeakShape::Triple(..) => &["eta"],
            PeakShape::Split(_) | PeakShape::Folded(Folded::Split(..)) => &["eta", "eta_right"],
            PeakShape::Symmetric(..)
            | PeakShape::Diverging(..)
            | PeakShape::Folded(Folded::ThompsonCoxHastings { .. })
            | PeakShape::Numerical(..) => &[],
        };
        let of = |name: &&str| {
            let constant = format!("{}/{name}", self.owner);
            self.span.map(|angle| {
                [("below 0", 0.0, 1.0), ("above 1", 1.0, -1.0)].map(|(side, offset, sign)| {
                    Condition {
                        offset,
                        terms: vec![
                            (constant.clone(), sign),
                            (format!("{constant}_slope"), sign * angle),
                        ],
                        beside: Vec::new(),
                        slack: 0.0,
                        broken: format!(
                            "the Lorentzian share {constant} is {side} at {}",
                            self.along.place(angle)
                        ),
                    }
                })
            })
        };
        names.iter().flat_map(of).flatten().collect()
    }

    /// `angle` is what [`Along`] says, on every axis.
    pub(crate) fn quantities(
        &self,
        angle: f64,
        widths: &Widths,
        values: &[f64],
    ) -> Result<Quantities, EngineError> {
        let (v, l) = (self.variance(widths), widths.lorentzian.value);
        let held = angle.clamp(self.span[0], self.span[1]);
        let moves = f64::from(u8::from(held == angle));
        let mut q = Quantities {
            value: Numbers::default(),
            by_angle: Numbers::default(),
            by_variance: Numbers::default(),
            by_lorentzian: Numbers::default(),
            by_own: vec![Numbers::default(); values.len()],
            by_form: [0.0; 4],
        };
        let mut width = |i: usize, [value, by_v, by_l]: [f64; 3]| {
            q.value[i] = value;
            q.by_variance[i] = by_v;
            q.by_lorentzian[i] = by_l;
        };
        match &self.shape {
            PeakShape::Symmetric(symmetric, _) | PeakShape::Diverging(symmetric, ..) => {
                match symmetric {
                    Symmetric::ThompsonCoxHastings => {
                        let [fwhm, eta] = thompson_cox_hastings(v, l)?;
                        width(0, fwhm);
                        width(1, eta);
                    }
                    _ => {
                        width(0, single_width(v, l)?);
                        symmetric.own((self.along, held), values, &mut q)?;
                        q.by_angle[1] *= moves;
                    }
                }
            }
            PeakShape::Split(_) | PeakShape::Folded(Folded::Split(..)) => {
                let powers = self.along.powers(angle);
                let sum = |k: usize| powers.iter().zip(&values[4..]).map(|(p, v)| p[k] * v).sum();
                let (wider, by_place): (f64, f64) = (sum(0), sum(1));
                width(0, single_width(v, l)?);
                let right = single_width(v + wider, l)?;
                width(2, right);
                q.by_angle[2] = right[1] * by_place;
                for (i, [power, _]) in powers.into_iter().enumerate() {
                    q.by_own[4 + i][2] = right[1] * power;
                }
                for (of, i) in [(1, 0), (3, 2)] {
                    q.value[of] = values[i] + values[i + 1] * held;
                    q.by_angle[of] = values[i + 1] * moves;
                    q.by_own[i][of] = 1.0;
                    q.by_own[i + 1][of] = held;
                }
                if let PeakShape::Folded(Folded::Split(_, instrument)) = &self.shape {
                    let [added, along] = instrument.at(self.along, held)?;
                    for side in [0, 2] {
                        q.fold(side, added, along.map(|slope| slope * moves))?;
                    }
                }
            }
            PeakShape::Folded(Folded::ThompsonCoxHastings { left, right }) => {
                for (side, half) in [(0, left), (2, right)] {
                    let [added, along] = half.at(self.along, held)?;
                    let (value, slopes) = put_together([v + added[0], l + added[1]])?;
                    let along = times(&slopes, along.map(|slope| slope * moves));
                    for i in 0..2 {
                        width(side + i, [value[i], slopes[i][0], slopes[i][1]]);
                        q.by_angle[side + i] = along[i];
                    }
                }
            }
            PeakShape::Numerical(numerical, _) => {
                width(0, single_width(v, l)?);
                [q.value[1], q.by_angle[1]] = numerical.place(angle);
            }
            PeakShape::Triple(..) => {
                let (sin, cos) = (0.5 * angle).to_radians().sin_cos();
                width(0, single_width(v, l)?);
                q.value[1] = values[0] + values[1] * held;
                q.by_angle[1] = values[1] * moves;
                q.by_own[0][1] = 1.0;
                q.by_own[1][1] = held;
                for i in [2, 3] {
                    q.value[1 + i] = values[i];
                    q.by_own[i][1 + i] = 1.0;
                }
                let by_offset = (2.0 * sin / cos).to_degrees();
                q.value[2] = values[4] * by_offset;
                q.by_angle[2] = values[4] / (cos * cos);
                q.by_own[4][2] = by_offset;
            }
        }
        if let Some(form) = &widths.form {
            q.reshape(form);
            let sides = [0, 2].into_iter().take(self.shape.sides());
            if let Some(fwhm) = sides
                .map(|i| q.value[i])
                .find(|fwhm| fwhm.is_nan() || *fwhm <= 0.0)
            {
                return Err(EngineError::Unsupported(format!(
                    "a reflection at {} with a FWHM of {fwhm:.3e} in total",
                    self.along.place(angle)
                )));
            }
        }
        if let Some(asymmetry) = self.asymmetry() {
            let [factors, slopes] = asymmetry.factors(angle);
            // Its four parameters are the last ones of a shape.
            let own = values.len() - 4;
            for (i, p) in values[own..].iter().enumerate() {
                let (over, of) = (i / 2, PLAIN + i % 2);
                q.value[of] += p * factors[over];
                q.by_angle[of] += p * slopes[over];
                q.by_own[own + i][of] = factors[over];
            }
        }
        Ok(q)
    }

    /// The shape of one peak by the distance from it.
    fn at(&self, q: &Numbers) -> Box<dyn Fn(f64) -> Point> {
        let q = *q;
        let is_skewed = self.asymmetry().is_some();
        let skewed = move |point: Point, x: f64| match is_skewed {
            true => skew(point, x, &q),
            false => point,
        };
        let symmetric = match &self.shape {
            PeakShape::Symmetric(symmetric, _) | PeakShape::Diverging(symmetric, ..) => *symmetric,
            PeakShape::Numerical(numerical, _) => {
                let numerical = Arc::clone(numerical);
                return Box::new(move |x| skewed(numerical.at(x, q[0], q[1]), x));
            }
            PeakShape::Split(_) | PeakShape::Folded(_) => {
                return Box::new(move |x| split(x, &q));
            }
            PeakShape::Triple(..) => return Box::new(move |x| skewed(triple(x, &q), x)),
        };
        let point = |[value, by_x, by_fwhm, by_form]: [f64; 4]| Point {
            value,
            by_x,
            by: [by_fwhm, by_form, 0.0, 0.0, 0.0, 0.0, 0.0],
        };
        match symmetric.exponent(q[1]) {
            Some(m) => {
                let power = Power::new(m);
                Box::new(move |x| skewed(point(power.at(x, q[0])), x))
            }
            None => Box::new(move |x| skewed(point(pseudo_voigt(x, q[0], q[1])), x)),
        }
    }

    /// The indices of `x` where a peak is not negligible.
    fn support(&self, x: &[f64], position: f64, fwhm: f64) -> Range<usize> {
        let [low, high] = match &self.shape {
            PeakShape::Symmetric(Symmetric::Gaussian, _) => [-GAUSSIAN_SUPPORT, GAUSSIAN_SUPPORT],
            PeakShape::Numerical(numerical, _) => {
                [numerical.x[0], numerical.x[numerical.x.len() - 1]]
            }
            _ => return 0..x.len(),
        };
        x.partition_point(|x| *x < position + low * fwhm)
            ..x.partition_point(|x| *x <= position + high * fwhm)
    }
}

impl Symmetric {
    fn parameters(self) -> Vec<Parameter> {
        match self {
            Self::PseudoVoigt { eta } => vec![
                Parameter::new("eta", eta[0]),
                Parameter::new("eta_slope", eta[1]),
            ],
            Self::PearsonVii { m } => {
                let limits = [0.5, LARGEST_EXPONENT];
                vec![
                    Parameter {
                        limits,
                        ..Parameter::new("m", m[0])
                    },
                    Parameter::new("m_1", m[1]),
                    Parameter::new("m_2", m[2]),
                ]
            }
            _ => Vec::new(),
        }
    }

    /// m, where it is not a pseudo-Voigt function; `form` is the second of [`Quantities`].
    fn exponent(self, form: f64) -> Option<f64> {
        match self {
            Self::Lorentzian => Some(1.0),
            Self::ModifiedLorentzian => Some(2.0),
            Self::IntermediateLorentzian => Some(1.5),
            Self::PearsonVii { .. } => Some(form),
            Self::Gaussian | Self::PseudoVoigt { .. } | Self::ThompsonCoxHastings => None,
        }
    }

    /// Puts η or m, by the first of `values`, in its place.
    fn own(
        self,
        (along, angle): (Along, f64),
        values: &[f64],
        q: &mut Quantities,
    ) -> Result<(), EngineError> {
        let (powers, slopes) = match self {
            Self::PseudoVoigt { .. } => (vec![1.0, angle], vec![0.0, 1.0]),
            Self::PearsonVii { .. } => {
                let t = 1.0 / angle;
                (vec![1.0, t, t * t], vec![0.0, -t * t, -2.0 * t * t * t])
            }
            _ => return Ok(()),
        };
        for (i, (power, slope)) in powers.iter().zip(slopes).enumerate() {
            q.value[1] += values[i] * power;
            q.by_angle[1] += values[i] * slope;
            q.by_own[i][1] = *power;
        }
        if matches!(self, Self::PearsonVii { .. })
            && q.value[1].partial_cmp(&0.5).is_none_or(|o| o.is_le())
        {
            return Err(EngineError::Unsupported(format!(
                "the exponent of the Pearson VII function is {:.3} at {}; at ½ and below it has \
                 no area",
                q.value[1],
                along.place(angle)
            )));
        }
        Ok(())
    }
}

/// Local derivatives of a peak: by intensity, by position and by Bragg angle.
pub(crate) const LOCAL: usize = 3;

/// A row and the slopes of the intensity, the position and the Bragg angle of a line by what the
/// row is for, the last two times the intensity.
pub(crate) type Moves = (usize, [f64; LOCAL]);

/// One peak of unit area at the points from `start` on, zero elsewhere.
pub(crate) struct Heights {
    pub start: usize,
    pub values: Vec<f64>,
}

/// The sum of the peaks and its derivatives at the points of the data.
pub(crate) struct Accumulation {
    pub y: Vec<f64>,
    /// By each global parameter.
    pub global: Vec<Vec<f64>>,
    /// Of each row of [`Moves`].
    pub moved: Vec<Vec<f64>>,
    /// Of every peak, if asked for.
    pub heights: Vec<Heights>,
}

/// One peak of unit area at the nodes of `support`, whose [`Samples`] have slopes by N numbers.
pub(crate) struct Drawn<const N: usize, P> {
    pub support: Range<usize>,
    /// Slopes of the N numbers by the position, by the Bragg angle, and by the global parameters they
    /// depend on, the last times the intensity.
    pub by_position: [f64; N],
    pub by_angle: [f64; N],
    pub chains: Vec<(usize, [f64; N])>,
    /// What draws it.
    pub with: P,
}

/// What a sum takes of the value of a peak and of its slopes by N numbers.
struct Share<const N: usize> {
    sum: usize,
    by_value: f64,
    by: [f64; N],
}

/// The values of a peak and its slopes by N numbers, those only that something depends on.
pub(crate) struct Samples<const N: usize> {
    used: [bool; N],
    value: Vec<f64>,
    slopes: [Vec<f64>; N],
}

impl<const N: usize> Samples<N> {
    fn begin(&mut self, used: [bool; N]) {
        self.used = used;
        self.value.clear();
        self.slopes.iter_mut().for_each(Vec::clear);
    }

    /// The next points: the value, then the slopes.
    pub fn extend<const M: usize>(&mut self, points: &[[f64; M]]) {
        const { assert!(M > N) };
        self.value.extend(points.iter().map(|point| point[0]));
        let slopes = self.slopes.iter_mut().enumerate().zip(self.used);
        for ((i, slopes), _) in slopes.filter(|(_, used)| *used) {
            slopes.extend(points.iter().map(|point| point[i + 1]));
        }
    }

    /// The slopes that will be read.
    pub fn wanted(&self) -> [bool; N] {
        self.used
    }

    /// The next `count` points: a column of values, then one for each slope.
    pub fn extend_columns<const M: usize>(&mut self, count: usize, columns: &[[f64; M]]) {
        self.value.extend_from_slice(&columns[0][..count]);
        let slopes = self.slopes.iter_mut().zip(&columns[1..]).zip(self.used);
        for ((slopes, column), _) in slopes.filter(|(_, used)| *used) {
            slopes.extend_from_slice(&column[..count]);
        }
    }

    /// To the `sums` of `count` nodes each, from the node `first` of them on.
    fn add(&self, sums: &mut [f64], count: usize, first: usize, shares: &[Share<N>]) {
        dispatch!(Level::new(), _simd => self.add_with(sums, count, first, shares));
    }

    #[inline(always)]
    fn add_with(&self, sums: &mut [f64], count: usize, first: usize, shares: &[Share<N>]) {
        let mut terms = Vec::with_capacity(N + 1);
        for share in shares {
            terms.clear();
            terms.push((share.by_value, &*self.value));
            terms.extend(
                share
                    .by
                    .iter()
                    .zip(&self.slopes)
                    .map(|(by, own)| (*by, &**own)),
            );
            terms.retain(|(by, _)| *by != 0.0);
            let target = &mut sums[share.sum * count + first..][..self.value.len()];
            let mut rest = terms.as_slice();
            while let [(a, one), (b, other), others @ ..] = rest {
                for ((t, one), other) in target.iter_mut().zip(*one).zip(*other) {
                    *t = *t + a * one + b * other;
                }
                rest = others;
            }
            if let [(a, one)] = rest {
                (target.iter_mut().zip(*one)).for_each(|(t, one)| *t += a * one);
            }
        }
    }
}

/// The sum of the peaks, with `global` derivatives by what all of them share. It goes by blocks of
/// points, to which every peak is added in turn: what is drawn of a peak is read while it is in the
/// cache, and the rounding does not depend on the threads.
pub(crate) fn accumulate<const N: usize, P: Send + Sync>(
    nodes: &Nodes,
    peaks: &Peaks,
    global: usize,
    prepare: impl Fn(usize) -> Result<Drawn<N, P>, EngineError> + Sync,
    draw: impl Fn(&Drawn<N, P>, Range<usize>, &mut Samples<N>) + Sync,
) -> Result<Accumulation, EngineError> {
    let count = peaks.intensity.len();
    let prepared = execution().map_ordered(count, 16, |peak| {
        let drawn = prepare(peak)?;
        let whole = Share {
            sum: 0,
            by_value: peaks.intensity[peak],
            by: [0.0; N],
        };
        let chains = drawn.chains.iter().map(|&(row, by)| Share {
            sum: 1 + row,
            by_value: 0.0,
            by,
        });
        let moves = peaks.moves[peak].iter();
        let moves = moves.map(|&(row, [by_value, position, angle])| Share {
            sum: 1 + global + row,
            by_value,
            by: std::array::from_fn(|i| {
                position * drawn.by_position[i] + angle * drawn.by_angle[i]
            }),
        });
        let shares: Vec<_> = [whole].into_iter().chain(chains).chain(moves).collect();
        let used = std::array::from_fn(|i| shares.iter().any(|share| share.by[i] != 0.0));
        Ok((drawn, shares, used))
    });
    let prepared = prepared
        .into_iter()
        .collect::<Result<Vec<_>, EngineError>>()?;
    let sums = 1 + global + peaks.rows;
    // Enough of them for all threads.
    let blocks = nodes.blocks((nodes.x.len() / 64).clamp(64, BLOCK));
    let blocks = execution().map_ordered(blocks.len(), 2, |block| {
        let own = blocks[block].clone();
        let mut fine = vec![0.0; sums * own.len()];
        let mut heights = Vec::new();
        let mut samples = Samples {
            used: [false; N],
            value: Vec::with_capacity(BLOCK),
            slopes: std::array::from_fn(|_| Vec::with_capacity(BLOCK)),
        };
        for (peak, (drawn, shares, used)) in prepared.iter().enumerate() {
            let on = drawn.support.start.max(own.start)..drawn.support.end.min(own.end);
            if on.is_empty() {
                continue;
            }
            samples.begin(*used);
            draw(drawn, on.clone(), &mut samples);
            samples.add(&mut fine, own.len(), on.start - own.start, shares);
            if peaks.heights {
                heights.push((peak, nodes.mean_from(on.start, &samples.value)));
            }
        }
        let means = fine.chunks_exact(own.len());
        let means: Vec<_> = means
            .map(|own_sum| nodes.mean_from(own.start, own_sum))
            .collect();
        (means, heights)
    });
    let mut whole = execution().map_ordered(sums, 2, |sum| {
        let parts: Vec<&[f64]> = blocks.iter().map(|(means, _)| &*means[sum]).collect();
        parts.concat()
    });
    let moved = whole.split_off(1 + global);
    let global = whole.split_off(1);
    let y = whole.swap_remove(0);
    let asked = if peaks.heights { count } else { 0 };
    let heights = execution().map_ordered(asked, 2, |peak| {
        let parts = blocks.iter().filter_map(|(_, heights)| {
            let at = heights.binary_search_by_key(&peak, |(peak, _)| *peak);
            at.ok().map(|at| &*heights[at].1)
        });
        Heights {
            start: nodes.point(prepared[peak].0.support.start),
            values: parts.collect::<Vec<&[f64]>>().concat(),
        }
    });
    Ok(Accumulation {
        y,
        global,
        moved,
        heights,
    })
}

impl Shape for Analytic {
    fn hold_beyond(&mut self, ends: [f64; 2]) {
        self.span = ends;
    }

    fn shares(&self) -> Vec<Condition> {
        match self.shape {
            PeakShape::Folded(_) => Vec::new(),
            _ => self.mixtures(),
        }
    }

    fn conditions(&self) -> Vec<Condition> {
        match self.shape {
            PeakShape::Folded(_) => self.mixtures(),
            _ => Vec::new(),
        }
    }

    fn parameters(&self) -> Vec<Parameter> {
        let named = |parameter: &mut Parameter| {
            parameter.name = format!("{}/{}", self.owner, parameter.name);
        };
        let mut parameters = match &self.shape {
            PeakShape::Symmetric(symmetric, _) | PeakShape::Diverging(symmetric, ..) => {
                symmetric.parameters()
            }
            PeakShape::Split(split) | PeakShape::Folded(Folded::Split(split, _)) => [
                ("eta", split.eta[0]),
                ("eta_slope", split.eta[1]),
                ("eta_right", split.eta_right[0]),
                ("eta_right_slope", split.eta_right[1]),
                ("wider_U", split.wider[0]),
                ("wider_V", split.wider[1]),
                ("wider_W", split.wider[2]),
            ]
            .map(|(name, value)| Parameter::new(name, value))
            .into(),
            PeakShape::Folded(_) | PeakShape::Numerical(..) => Vec::new(),
            PeakShape::Triple(
                Triple {
                    eta,
                    satellites,
                    offset,
                },
                _,
            ) => [
                ("eta", eta[0]),
                ("eta_slope", eta[1]),
                ("satellite_above", satellites[0]),
                ("satellite_below", satellites[1]),
                ("satellite_offset", *offset),
            ]
            .map(|(name, value)| Parameter::new(name, value))
            .into(),
        };
        parameters.iter_mut().for_each(named);
        // Behind all others: `quantities` counts them from the end.
        let asymmetry = self.asymmetry().into_iter();
        parameters.extend(asymmetry.flat_map(|own| own.parameters(&self.owner)));
        parameters
    }

    fn end(&self, angle: f64, _values: &[f64]) -> Option<f64> {
        (angle > 0.0 && angle < 180.0).then_some(angle)
    }

    fn fwhm(&self, angle: f64, widths: &Widths, values: &[f64]) -> Result<[f64; 2], EngineError> {
        let q = self.quantities(angle, widths, values)?.value;
        Ok(match self.shape {
            PeakShape::Symmetric(..)
            | PeakShape::Diverging(..)
            | PeakShape::Triple(..)
            | PeakShape::Numerical(..) => [q[0]; 2],
            PeakShape::Split(_) | PeakShape::Folded(_) => [q[0], q[2]],
        })
    }

    fn voigt(
        &self,
        angle: f64,
        widths: &Widths,
        values: &[f64],
    ) -> Result<Option<Voigt>, EngineError> {
        let q = self.quantities(angle, widths, values)?.value;
        let by_height = |fwhm: f64, eta: f64| {
            (0.0..=1.0).contains(&eta).then(|| {
                let [variance, lorentzian] = taken_apart(fwhm, eta).0;
                [(8.0 * LN_2 * variance).sqrt(), lorentzian]
            })
        };
        let by_area = |fwhm: f64, share: f64| by_height(fwhm, of_height(share)[0]);
        let sides = match &self.shape {
            PeakShape::Symmetric(symmetric, _) | PeakShape::Diverging(symmetric, ..) => {
                let one = match symmetric {
                    Symmetric::ThompsonCoxHastings => {
                        let gaussian = (8.0 * LN_2 * self.variance(widths)).sqrt();
                        Some([gaussian, widths.lorentzian.value])
                    }
                    Symmetric::PseudoVoigt { .. } => by_area(q[0], q[1]),
                    Symmetric::Gaussian => Some([q[0], 0.0]),
                    Symmetric::Lorentzian => Some([0.0, q[0]]),
                    _ => None,
                };
                [one; 2]
            }
            PeakShape::Triple(..) => [by_area(q[0], q[1]); 2],
            PeakShape::Split(_) | PeakShape::Folded(_) => {
                [by_height(q[0], q[1]), by_height(q[2], q[3])]
            }
            PeakShape::Numerical(..) => [None; 2],
        };
        Ok(match sides {
            [Some(low), Some(high)] => Some(Voigt {
                gaussian: [low[0], high[0]],
                lorentzian: [low[1], high[1]],
            }),
            _ => None,
        })
    }

    fn excess(
        &self,
        distance: f64,
        angle: f64,
        widths: &Widths,
        values: &[f64],
    ) -> Result<f64, EngineError> {
        let [low, high] = self.fwhm(angle, widths, values)?;
        let half = 0.25 * (low + high);
        let shape = self.at(&self.quantities(angle, widths, values)?.value);
        let ratio = |x: f64| shape(x).value * PI * (x * x + half * half) / half;
        Ok(match distance == 0.0 {
            true => ratio(0.0).min(1.0),
            false => ratio(-distance).max(ratio(distance)).max(1.0),
        })
    }

    fn warning(&self, _span: f64, _position: f64) -> Option<String> {
        None
    }

    fn profile(
        &self,
        nodes: &Nodes,
        peaks: &Peaks,
        values: &[f64],
    ) -> Result<Profile, EngineError> {
        match self.asymmetry() {
            Some(_) => self.profile_by::<{ PLAIN + 3 }>(nodes, peaks, values),
            None => self.profile_by::<{ PLAIN + 1 }>(nodes, peaks, values),
        }
    }
}

impl Analytic {
    /// `N` is the [`Quantities`] that the shape has, with or without those of an asymmetry, and the
    /// distance from the peak before them.
    fn profile_by<const N: usize>(
        &self,
        nodes: &Nodes,
        peaks: &Peaks,
        values: &[f64],
    ) -> Result<Profile, EngineError> {
        let x = nodes.x.as_slice();
        let rows = peaks.broadening.len() + values.len();
        let prepare = |peak: usize| {
            let (position, angle) = (peaks.position[peak], peaks.angle[peak]);
            let intensity = peaks.intensity[peak];
            let widths = peaks.widths[peak];
            let q = self.quantities(angle, widths, values)?;
            // On another axis the widths change through what broadens the lines alone.
            let mut by_angle = match self.along {
                Along::Angle => q.by_widths(&widths.by_two_theta()),
                Along::Spacing | Along::Energy => Numbers::default(),
            };
            for (total, slope) in by_angle.iter_mut().zip(q.by_angle) {
                *total += slope;
            }
            let broadening = (peaks.broadening.iter()).map(|slopes| q.by_widths(&slopes[peak]));
            let with = |by: Numbers, by_x: f64| -> [f64; N] {
                std::array::from_fn(|i| if i == 0 { by_x } else { by[i - 1] })
            };
            Ok(Drawn {
                support: self.support(x, position, q.value[0]),
                by_position: with(Numbers::default(), -1.0),
                by_angle: with(by_angle, 0.0),
                chains: broadening
                    .chain(q.by_own.iter().map(|own| own.map(|by| intensity * by)))
                    .map(|chain| with(chain, 0.0))
                    .enumerate()
                    .collect(),
                with: (position, q.value),
            })
        };
        let draw =
            |drawn: &Drawn<N, (f64, Numbers)>, on: Range<usize>, samples: &mut Samples<N>| {
                let (position, q) = &drawn.with;
                let shape = self.at(q);
                let points = x[on].iter().map(|x| {
                    let point = shape(x - position);
                    let [a, b, c, d, e, f, g] = point.by;
                    [point.value, point.by_x, a, b, c, d, e, f, g]
                });
                samples.extend(&points.collect::<Vec<_>>());
            };
        let accumulation = accumulate(nodes, peaks, rows, prepare, draw)?;
        Ok(Profile {
            accumulation,
            broadening: 0,
            own: peaks.broadening.len(),
        })
    }
}

#[cfg(test)]
mod tests;
