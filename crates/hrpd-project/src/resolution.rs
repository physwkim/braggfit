//! The peak widths of an instrument from the peaks of a standard, without a cell or a structure.

use std::path::Path;

use hrpd_engine::{Radiation, TermSpec};
use hrpd_index::resolution::{CONSTANTS, Found, Law, NAMES, Start, law};
use hrpd_io::TangentLaw;

use crate::axis::Axis;
use crate::create::{Beam, Instrument, Widths};
use crate::instrument::Given;
use crate::{Command, Snapshot, mirror, specs};

/// The names of [`Asked::constants`].
pub const LETTERS: [&str; CONSTANTS] = ["U", "V", "W", "X", "Y", "axial"];

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Constant {
    Free,
    /// At this value, else at that of the pattern.
    Held(Option<f64>),
}

#[derive(Clone, Debug, PartialEq)]
pub struct Asked {
    pub pattern: String,
    /// By [`LETTERS`]; the last is S/L + H/L.
    pub constants: [Constant; CONSTANTS],
}

/// A fitted law with the pattern it is from.
#[derive(Clone, Debug, PartialEq)]
pub struct Resolution {
    pub pattern: String,
    pub found: Found,
    /// Place and FWHM of each peak by itself, with its error.
    pub own: Vec<[f64; 3]>,
    pub notes: Vec<String>,
    beam: Beam,
    wavelengths: Option<[f64; 3]>,
}

impl Asked {
    /// The widths free, and the axial divergence too if the pattern has one.
    #[must_use]
    pub fn of(snapshot: &Snapshot, pattern: &str) -> Self {
        let mut constants = [Constant::Free; CONSTANTS];
        let mut members = snapshot.experiment.patterns.iter();
        let member = members.find(|own| own.name == pattern);
        if member.is_none_or(|own| own.setup.axial.is_none()) {
            constants[CONSTANTS - 1] = Constant::Held(None);
        }
        Self {
            pattern: pattern.into(),
            constants,
        }
    }

    fn start(&self, snapshot: &Snapshot, from_file: bool) -> Result<Start, String> {
        let value = |name: &str| {
            let own = snapshot.params.get(&format!("{}/{name}", self.pattern));
            own.map_or(0.0, |own| own.value)
        };
        let axial = [value("S_L"), value("H_L")];
        let sum: f64 = axial.iter().sum();
        let mut values = [0.0; CONSTANTS];
        let mut free = [false; CONSTANTS];
        for (i, constant) in self.constants.iter().enumerate() {
            values[i] = match constant {
                Constant::Held(Some(value)) => *value,
                Constant::Held(None) if i < 5 && from_file => {
                    return Err(format!(
                        "the widths of {} come from a resolution file too: free {name} or give \
                         the value at which it is held",
                        self.pattern,
                        name = LETTERS[i]
                    ));
                }
                _ if i < 5 => value(LETTERS[i]),
                _ => sum,
            };
            free[i] = *constant == Constant::Free;
            if !values[i].is_finite() || (i >= 3 && values[i] < 0.0) {
                return Err(format!("{} cannot be {}", LETTERS[i], values[i]));
            }
        }
        let share = if sum > 0.0 { axial[0] / sum } else { 0.5 };
        let [u, v, w, x, y, sum] = values;
        Ok(Start {
            law: Law {
                widths: [u, v, w, x, y],
                axial: [share * sum, (1.0 - share) * sum],
            },
            free,
        })
    }

    /// Fits the peaks in use of the list of the pattern together.
    pub fn run(&self, snapshot: &Snapshot) -> Result<Resolution, String> {
        let words = |error: hrpd_engine::EngineError| error.to_string();
        let (data, lines) = crate::peaks::data(snapshot, &self.pattern).map_err(words)?;
        let mut members = snapshot.experiment.patterns.iter();
        let member = members.find(|own| own.name == self.pattern);
        let setup = &member.ok_or("no such pattern")?.setup;
        if Axis::of(setup) != Axis::Angle {
            return Err(format!("{} is not a pattern of angles", self.pattern));
        }
        let listed = snapshot.peaks(&self.pattern);
        let peaks: Vec<_> = (listed.iter().filter(|own| own.used))
            .map(|own| own.peak.clone())
            .collect();
        if peaks.is_empty() {
            return Err("there is no list of peaks: find them first".into());
        }
        let from_file = specs(setup).map_err(words)?.iter().any(is_file);
        let start = self.start(snapshot, from_file)?;
        let found = law(&data, &lines, &peaks, &start).map_err(|error| error.to_string())?;
        let mut notes = Vec::new();
        if listed.len() > peaks.len() {
            notes.push(format!(
                "{} peaks of the list are out of use; where they overlap others they disturb the fit",
                listed.len() - peaks.len()
            ));
        }
        for (i, name) in NAMES.iter().enumerate() {
            if found.at_zero[i] {
                notes.push(format!("{name} ended at 0, below which it cannot go"));
            } else if start.free[i] && found.esds[i].is_infinite() {
                notes.push(format!("the peaks do not determine {name}"));
            }
        }
        notes.push(
            "size and strain of the specimen are in these widths: only a standard without them \
             gives those of the instrument"
                .into(),
        );
        let lines = mirror::lines(snapshot, &self.pattern);
        Ok(Resolution {
            pattern: self.pattern.clone(),
            own: (peaks.iter())
                .map(|peak| [peak.at, peak.fwhm, peak.fwhm_esd])
                .collect(),
            found,
            notes,
            beam: match setup.radiation {
                Radiation::XRay { .. } => Beam::Xray,
                Radiation::Neutron => Beam::Neutron,
                Radiation::Electron => Beam::Electron,
            },
            wavelengths: match &lines[..] {
                [] => None,
                [one] => Some([one.wavelength, one.wavelength, 0.0]),
                [one, two, ..] => Some([one.wavelength, two.wavelength, two.weight / one.weight]),
            },
        })
    }
}

fn is_file(term: &TermSpec) -> bool {
    matches!(term, TermSpec::ResolutionFile { .. })
}

impl Resolution {
    fn axial(&self) -> Option<[f64; 2]> {
        let axial = self.found.law.axial;
        (axial[0] + axial[1] > 0.0).then_some(axial)
    }

    #[must_use]
    pub fn instrument(&self) -> Instrument {
        Instrument {
            name: format!("widths of {}", self.pattern),
            radiation: Some(self.beam),
            axial: self.axial(),
            widths: Some(Widths::from(self.found.law.widths)),
            ..Instrument::default()
        }
    }

    /// The constants of FullProf, whose Gaussian ones are of the squared FWHM and whose X goes
    /// with tan θ.
    #[must_use]
    pub fn irf(&self) -> TangentLaw {
        let [u, v, w, x, y] = self.found.law.widths;
        let square = 8.0 * std::f64::consts::LN_2;
        TangentLaw {
            title: format!(
                "Resolution fitted to {} peaks of {}",
                self.own.len(),
                self.pattern
            ),
            job: match self.beam {
                Beam::Xray => Some("xr"),
                Beam::Neutron => Some("neut"),
                Beam::Electron => None,
            },
            wavelengths: self.wavelengths,
            asymmetry: self.axial(),
            constants: [square * u, square * v, square * w, y, x, 0.0],
        }
    }

    /// As a resolution file of FullProf (Res = 1) or values of an instrument, by the ending.
    pub fn file(&self, path: &Path) -> Result<String, String> {
        let end = path.extension().unwrap_or_default().to_string_lossy();
        match &*end.to_ascii_lowercase() {
            "irf" => Ok(self.irf().text()),
            "json" => Ok(self.instrument().text()),
            _ => Err("the name of the file has to end in .irf or .json".into()),
        }
    }

    /// Puts the law on the pattern, in place of its present widths and of a resolution file.
    pub fn commands(&self, snapshot: &Snapshot) -> Result<Vec<Command>, String> {
        let mut members = snapshot.experiment.patterns.iter();
        let member = members.find(|own| own.name == self.pattern);
        let member = member.ok_or_else(|| format!("there is no pattern {}", self.pattern))?;
        let mut commands = Vec::new();
        let mut terms = specs(&member.setup).map_err(|error| error.to_string())?;
        if terms.iter().any(is_file) {
            terms.retain(|term| !is_file(term));
            commands.push(Command::SetTerms {
                pattern: self.pattern.clone(),
                terms,
            });
        }
        if self.axial().is_none() && member.setup.axial.is_some() {
            commands.push(Command::SetAxial {
                pattern: self.pattern.clone(),
                axial: None,
            });
        }
        let given = Given {
            instrument: Instrument {
                radiation: None,
                ..self.instrument()
            },
            ..Given::default()
        };
        commands.extend(given.commands(snapshot, &self.pattern)?);
        Ok(commands)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_file_of_fullprof_has_the_widths_of_the_law() {
        let law = Law {
            widths: [4.0e-4, -2.0e-4, 1.5e-4, 0.006, 0.012],
            axial: [0.011, 0.013],
        };
        let resolution = Resolution {
            pattern: "p".into(),
            found: Found {
                law,
                esds: [0.0; CONSTANTS],
                at_zero: [false; CONSTANTS],
                peaks: Vec::new(),
                rwp: 0.1,
                chi2: 1.0,
                points: 1,
            },
            own: Vec::new(),
            notes: Vec::new(),
            beam: Beam::Xray,
            wavelengths: Some([1.5406, 1.5444, 0.5]),
        };
        let irf = hrpd_io::Irf::parse(
            &resolution.irf().text(),
            hrpd_io::Form::Law(hrpd_io::Law::Tangent),
        )
        .unwrap();
        let bank = &irf.banks[0];
        assert_eq!(bank.asymmetry, Some([0.011, 0.013]));
        for at in [15.0, 60.0, 130.0] {
            let [variance, lorentz] = law.parts(at);
            let [square, own] = bank.widths(true, at).unwrap();
            assert!((square - 8.0 * std::f64::consts::LN_2 * variance).abs() < 1e-6);
            assert!((own - lorentz).abs() < 1e-6, "{own} for {lorentz}");
        }
    }
}
