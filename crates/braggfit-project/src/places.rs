//! A plain list of the places of lines, from a table or another program, without a pattern.

use std::f64::consts::PI;

use braggfit_index::Line;
use serde::{Deserialize, Serialize};

/// What the numbers of a list are.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum PlaceKind {
    /// In Å.
    D,
    /// 2π/d in Å⁻¹.
    Q,
    /// In degrees.
    TwoTheta,
}

impl PlaceKind {
    pub const ALL: [Self; 3] = [Self::D, Self::Q, Self::TwoTheta];

    #[must_use]
    pub fn word(self) -> &'static str {
        match self {
            Self::D => "d",
            Self::Q => "q",
            Self::TwoTheta => "2theta",
        }
    }
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Places {
    pub kind: PlaceKind,
    /// In Å; for angles, and for them only.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub wavelength: Option<f64>,
    pub places: Vec<f64>,
    /// How far a cell may put its reflection from a place, in the same unit: one for each, one for
    /// all, or none for the usual one.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub errors: Vec<f64>,
}

impl Places {
    /// Of an angle in degrees.
    pub const USUAL_ANGLE: f64 = 0.02;
    /// Of Q in Å⁻¹, for d too: about that angle with Cu Kα.
    pub const USUAL_Q: f64 = 0.0015;

    /// A place on each line, with its error behind it or not; # and ! begin a remark.
    pub fn parse(kind: PlaceKind, wavelength: Option<f64>, text: &str) -> Result<Self, String> {
        let mut own = Self {
            kind,
            wavelength,
            places: Vec::new(),
            errors: Vec::new(),
        };
        for (index, line) in text.lines().enumerate() {
            let line = line.split(['#', '!']).next().unwrap_or_default();
            let numbers: Result<Vec<f64>, _> = line
                .split([',', ';', ' ', '\t', '\r'])
                .filter(|word| !word.is_empty())
                .map(str::parse)
                .collect();
            match numbers.as_deref() {
                Ok([]) => {}
                Ok([place]) => own.places.push(*place),
                Ok([place, error]) => {
                    own.places.push(*place);
                    own.errors.push(*error);
                }
                _ => {
                    return Err(format!(
                        "line {} of the list is no place, or a place and its error",
                        index + 1
                    ));
                }
            }
        }
        if !own.errors.is_empty() && own.errors.len() != own.places.len() {
            return Err("give the error of every place or of none".into());
        }
        Ok(own)
    }

    fn q(&self, place: f64) -> Option<f64> {
        let q = match self.kind {
            PlaceKind::D => place.powi(-2),
            PlaceKind::Q => (place / (2.0 * PI)).powi(2),
            PlaceKind::TwoTheta if place < 180.0 => {
                (2.0 * (0.5 * place).to_radians().sin() / self.wavelength?).powi(2)
            }
            PlaceKind::TwoTheta => return None,
        };
        (place > 0.0 && q > 0.0 && q.is_finite()).then_some(q)
    }

    fn slope(&self, place: f64, q: f64) -> f64 {
        match self.kind {
            PlaceKind::D => -2.0 * q / place,
            PlaceKind::Q => 2.0 * q / place,
            PlaceKind::TwoTheta => q / (0.5 * place).to_radians().tan() * PI / 180.0,
        }
    }

    fn usual_error(&self, place: f64) -> f64 {
        match self.kind {
            PlaceKind::D => place * place * Self::USUAL_Q / (2.0 * PI),
            PlaceKind::Q => Self::USUAL_Q,
            PlaceKind::TwoTheta => Self::USUAL_ANGLE,
        }
    }

    pub(crate) fn lines(&self) -> Result<Vec<Line>, String> {
        let angles = self.kind == PlaceKind::TwoTheta;
        match self.wavelength {
            None if angles => return Err("angles need a wavelength".into()),
            Some(_) if !angles => return Err("only angles take a wavelength".into()),
            Some(own) if !(own > 0.0 && own.is_finite()) => {
                return Err("the wavelength is a number above zero".into());
            }
            _ => {}
        }
        if self.errors.len() > 1 && self.errors.len() != self.places.len() {
            return Err(format!(
                "{} errors for {} places: give one for each, or one for all",
                self.errors.len(),
                self.places.len()
            ));
        }
        let line = |(index, &place): (usize, &f64)| {
            let word = self.kind.word();
            let q = (self.q(place)).ok_or_else(|| format!("{place} is no place in {word}"))?;
            let given = self.errors.get(index).or(match &self.errors[..] {
                [all] => Some(all),
                _ => None,
            });
            let tolerance = given.copied().unwrap_or_else(|| self.usual_error(place));
            if !(tolerance > 0.0 && tolerance < 0.1 * place) {
                return Err(format!(
                    "{tolerance} is no error of a place at {place}: the second number of a line is \
                     not its intensity"
                ));
            }
            Ok(Line {
                place,
                q,
                slope: self.slope(place, q),
                tolerance,
                weight: 1.0,
            })
        };
        self.places.iter().enumerate().map(line).collect()
    }
}
