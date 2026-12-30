//! The points of a pattern put on another axis.

use std::str::FromStr;

use crate::io::Pattern;

use super::{Changed, Source};
use crate::project::Axis;
use crate::project::axis::Places;

/// What the x axis of data stands for, with what leads from it to spacings.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Scale {
    /// 2θ (°) at a wavelength (Å), with the zero shift that is in it.
    Angle {
        wavelength: f64,
        zero: f64,
    },
    /// µs: zero + difC d + difA d² + difB / d.
    Time {
        dif_c: f64,
        zero: f64,
        dif_a: f64,
        dif_b: f64,
    },
    /// keV, in a detector at this angle (°).
    Energy {
        two_theta: f64,
    },
    Spacing,
    /// 2π/d.
    Q,
    /// 1/d.
    S,
    /// 1/(2d).
    SinThetaOverLambda,
}

impl Scale {
    /// The word of each, with its constants; those in brackets are 0 if they are left out.
    pub const WORDS: [(&'static str, &'static str); 7] = [
        ("angle", "wavelength[,zero]"),
        ("time", "difC[,zero[,difA[,difB]]]"),
        ("energy", "2θ of the detector"),
        ("d", ""),
        ("Q", ""),
        ("s", ""),
        ("stl", ""),
    ];

    #[must_use]
    pub fn title(self) -> &'static str {
        match self {
            Self::Angle { .. } => Axis::Angle.title(),
            Self::Time { .. } => Axis::Time.title(),
            Self::Energy { .. } => Axis::Energy.title(),
            Self::Spacing => "d (Å)",
            Self::Q => "Q (Å⁻¹)",
            Self::S => "1/d (Å⁻¹)",
            Self::SinThetaOverLambda => "sin θ/λ (Å⁻¹)",
        }
    }

    fn column(self) -> &'static str {
        match self {
            Self::Angle { .. } => Axis::Angle.column(),
            Self::Time { .. } => Axis::Time.column(),
            Self::Energy { .. } => Axis::Energy.column(),
            Self::Spacing => "d_angstrom",
            Self::Q => "q_per_angstrom",
            Self::S => "s_per_angstrom",
            Self::SinThetaOverLambda => "sin_theta_over_lambda",
        }
    }

    fn way(self) -> Result<Way, String> {
        Ok(match self {
            Self::Angle { wavelength, zero } => Way::Places(Places::Angle {
                wavelength,
                zero,
                displacement: 0.0,
                radius: None,
            }),
            Self::Time {
                dif_c,
                zero,
                dif_a,
                dif_b,
            } => Way::Places(Places::bank([zero, dif_c, dif_a, dif_b])?),
            Self::Energy { two_theta } => Way::Places(Places::detector(two_theta)?),
            Self::Spacing => Way::Spacing,
            Self::Q => Way::Over(std::f64::consts::TAU),
            Self::S => Way::Over(1.0),
            Self::SinThetaOverLambda => Way::Over(0.5),
        })
    }
}

/// Such as `angle:1.5406,0.02`, `time:5000`, `energy:8` or `d`.
impl FromStr for Scale {
    type Err = String;

    fn from_str(text: &str) -> Result<Self, String> {
        let (word, constants) = text.trim().split_once(':').unwrap_or((text.trim(), ""));
        let known = Self::WORDS.iter().find(|(own, _)| *own == word);
        let Some((_, needs)) = known else {
            let words = Self::WORDS.map(|(word, _)| word).join(", ");
            return Err(format!("an axis is one of {words}, not {word}"));
        };
        let needs = || match needs.is_empty() {
            true => format!("{word} has no constants"),
            false => format!("{word} is given as {word}:{needs}"),
        };
        let numbers = match constants.trim() {
            "" => Vec::new(),
            constants => {
                let number =
                    |own: &str| own.trim().parse().ok().filter(|own: &f64| own.is_finite());
                let numbers: Option<Vec<f64>> = constants.split(',').map(number).collect();
                numbers.ok_or_else(needs)?
            }
        };
        let or_zero = |at: usize| numbers.get(at).copied().unwrap_or(0.0);
        let scale = match (word, &numbers[..]) {
            ("angle", [wavelength, rest @ ..]) if *wavelength > 0.0 && rest.len() < 2 => {
                Self::Angle {
                    wavelength: *wavelength,
                    zero: or_zero(1),
                }
            }
            ("time", [dif_c, rest @ ..]) if *dif_c > 0.0 && rest.len() < 4 => Self::Time {
                dif_c: *dif_c,
                zero: or_zero(1),
                dif_a: or_zero(2),
                dif_b: or_zero(3),
            },
            ("energy", [two_theta]) if *two_theta > 0.0 && *two_theta < 180.0 => Self::Energy {
                two_theta: *two_theta,
            },
            ("d", []) => Self::Spacing,
            ("Q", []) => Self::Q,
            ("s", []) => Self::S,
            ("stl", []) => Self::SinThetaOverLambda,
            _ => return Err(needs()),
        };
        Ok(scale)
    }
}

enum Way {
    Places(Places),
    Spacing,
    /// Places are this by the spacing.
    Over(f64),
}

fn positive(value: f64) -> Option<f64> {
    (value > 0.0 && value.is_finite()).then_some(value)
}

fn spacing(places: &Places, at: f64) -> Option<f64> {
    places.spacing(places.unshifted(at))
}

impl Way {
    fn spacing(&self, at: f64) -> Option<f64> {
        match self {
            Self::Places(places) => spacing(places, at),
            Self::Spacing => positive(at),
            Self::Over(all) => positive(all / at),
        }
    }

    fn place(&self, d: f64) -> Option<f64> {
        match self {
            // No wave is diffracted by a spacing below half its length.
            Self::Places(Places::Angle { wavelength, .. }) if 2.0 * d < *wavelength => None,
            Self::Places(places) => Some(places.place(d)).filter(|at| at.is_finite()),
            Self::Spacing => Some(d),
            Self::Over(all) => Some(all / d),
        }
    }
}

pub(super) fn convert(source: &Source, from: Option<Scale>, to: Scale) -> Result<Changed, String> {
    let own = source.places.as_deref();
    if own.is_some() && from.is_some() {
        return Err(format!(
            "the x axis of {} is known: do not say what it is",
            source.name
        ));
    }
    if source.axis == Some(Axis::Distance) {
        return Err("G(r) is over distances between atoms, which have no angles".into());
    }
    let given = from.map(Scale::way).transpose()?;
    if own.is_none() && given.is_none() {
        return Err(format!(
            "{} does not say what its x axis is: give it, such as angle:1.5406 or time:5000",
            source.name
        ));
    }
    let way = to.way()?;
    let old = &source.pattern;
    let mut points = Vec::with_capacity(old.two_theta.len());
    for (i, at) in old.two_theta.iter().enumerate() {
        let d = match (own, &given) {
            (Some(places), _) => spacing(places, *at),
            (None, Some(given)) => given.spacing(*at),
            (None, None) => None,
        };
        if let Some(at) = d.and_then(|d| way.place(d)) {
            points.push((at, i));
        }
    }
    if points.len() < 2 {
        return Err(format!(
            "the points of {} have no places on it",
            source.name
        ));
    }
    if points[0].0 > points[points.len() - 1].0 {
        points.reverse();
    }
    if points.windows(2).any(|two| two[0].0 >= two[1].0) {
        return Err("the calibration gives two points the same place".into());
    }
    let mut notes = source.notes.clone();
    let left_out = old.two_theta.len() - points.len();
    if left_out > 0 {
        notes.push(format!(
            "{left_out} points were left out: they have no place on it"
        ));
    }
    notes.push("the intensities are as they were, in other steps, so areas differ".into());
    let taken = |of: &[f64]| points.iter().map(|(_, i)| of[*i]).collect::<Vec<_>>();
    Ok(Changed {
        title: format!("{} over {}", source.name, to.title()),
        column: "observed",
        x: Some((to.column(), to.title())),
        notes,
        pattern: Pattern {
            two_theta: points.iter().map(|(at, _)| *at).collect(),
            intensity: taken(&old.intensity),
            sigma: old.sigma.as_deref().map(taken),
        },
    })
}
