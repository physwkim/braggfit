//! Names and values as other programs have them. Only what is on the screen changes: the project,
//! its files and the tools for an AI client keep those of BraggFit.

use std::f64::consts::{LN_2, PI};

use braggfit_engine::{Experiment, State};
use braggfit_project::units::unit;
use serde::{Deserialize, Serialize};

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub enum Notation {
    #[default]
    // In settings from before the program was named BraggFit.
    #[serde(alias = "Hrpd")]
    BraggFit,
    FullProf,
    Gsas,
}

/// A parameter in a notation.
#[derive(Clone, Debug, PartialEq)]
pub struct Shown {
    pub name: String,
    /// What a value of BraggFit is multiplied with.
    pub factor: f64,
    unit: Option<&'static str>,
}

impl Notation {
    pub const ALL: [Self; 3] = [Self::BraggFit, Self::FullProf, Self::Gsas];

    pub const fn word(self) -> &'static str {
        match self {
            Self::BraggFit => "BraggFit",
            Self::FullProf => "FullProf",
            Self::Gsas => "GSAS-II",
        }
    }

    /// Stands above values that are widths.
    pub const fn widths(self) -> &'static str {
        match self {
            Self::BraggFit => {
                "BraggFit notation: U V W are Gaussian variances in deg²; X (1/cos θ) and Y (tan θ) \
                 Lorentzian FWHM in deg"
            }
            Self::FullProf => {
                "FullProf notation: U V W are Gaussian FWHM² in deg²; X (tan θ) and Y (1/cos θ) \
                 Lorentzian FWHM in deg"
            }
            Self::Gsas => {
                "GSAS-II notation: U V W are Gaussian variances in 0.0001 deg²; X (1/cos θ) and \
                 Y (tan θ) Lorentzian FWHM in 0.01 deg"
            }
        }
    }

    /// Stands where text of the engine or a formula has names or values in it.
    pub const fn texts(self) -> Option<&'static str> {
        match self {
            Self::BraggFit => None,
            Self::FullProf | Self::Gsas => {
                Some("Formulas and messages keep the names and values of BraggFit.")
            }
        }
    }

    pub fn of(self, experiment: &Experiment, name: &str) -> Shown {
        let same = || Shown {
            name: name.to_owned(),
            factor: 1.0,
            unit: None,
        };
        let start = name.rfind('/').map_or(0, |slash| slash + 1);
        let last = &name[start..];
        let start = start + if last.starts_with("magnetic_") { 9 } else { 0 };
        let (owner, last) = name.split_at(start);
        let letter = last.trim_end_matches(|c: char| c.is_ascii_digit());
        let kind = match letter {
            "U" | "V" | "W" => "degree^2",
            "X" | "Y" => "degree",
            "uiso" => "angstrom^2",
            _ => return same(),
        };
        if self == Self::BraggFit || unit(experiment, name) != Some(kind) {
            return same();
        }
        let (letter, factor, unit) = match (self, letter) {
            (Self::FullProf, "U" | "V" | "W") => (letter, 8.0 * LN_2, "FWHM², degree^2"),
            (Self::FullProf, "X") => ("Y", 1.0, "degree"),
            (Self::FullProf, "Y") => ("X", 1.0, "degree"),
            (Self::FullProf, _) => ("Biso", 8.0 * PI * PI, "angstrom^2"),
            (_, "U" | "V" | "W") => (letter, 1e4, "variance, 0.0001 degree^2"),
            (_, "X" | "Y") => (letter, 100.0, "0.01 degree"),
            _ => ("Uiso", 1.0, "angstrom^2"),
        };
        let number = last.trim_start_matches(|c: char| !c.is_ascii_digit());
        Shown {
            name: format!("{owner}{letter}{number}"),
            factor,
            unit: Some(unit),
        }
    }
}

fn tidy(value: f64) -> f64 {
    format!("{value:.11e}").parse().unwrap_or(value)
}

fn scaled(state: &State, by: impl Fn(f64) -> f64) -> State {
    match state {
        State::Free { min, max } => State::Free {
            min: min.map(&by),
            max: max.map(&by),
        },
        other => other.clone(),
    }
}

impl Shown {
    /// Where it is not that of BraggFit.
    pub fn unit(&self) -> Option<&'static str> {
        self.unit
    }

    pub fn value(&self, ours: f64) -> f64 {
        ours * self.factor
    }

    pub fn esd(&self, ours: Option<f64>) -> Option<f64> {
        ours.map(|esd| self.value(esd))
    }

    pub fn ours(&self, shown: f64) -> f64 {
        shown / self.factor
    }

    /// A formula stays as it is.
    pub fn state(&self, ours: &State) -> State {
        scaled(ours, |limit| match self.factor {
            1.0 => limit,
            // Without the last digits, which are only there because of the factor.
            _ => tidy(self.value(limit)),
        })
    }

    pub fn our_state(&self, shown: &State) -> State {
        scaled(shown, |limit| self.ours(limit))
    }

    /// The name as it is read on the screen.
    pub fn spaced(&self) -> String {
        self.name.replace('/', " ▸ ")
    }
}
