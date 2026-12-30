//! The values of an instrument in the files of other programs, in the units of BraggFit.

use std::collections::BTreeMap;
use std::path::Path;

use crate::engine::{Line, Radiation};
use crate::io::{Form, InstprmBank, Irf, is_gsas_instrument, read_instprm};

use crate::project::axis::Axis;
use crate::project::create::{Beam, Instrument, Polarization, Resolution, Widths};
use crate::project::{Command, Snapshot, mirror};

mod old_gsas;

pub use old_gsas::Flight;

/// What a file does not say itself.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Choice {
    /// Res, the number that says how to read a resolution file of FullProf.
    pub res: Option<i32>,
    /// From 1; needed when there are several.
    pub bank: Option<usize>,
}

/// A second line beside the first, such as Kα2.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Second {
    pub wavelength: f64,
    /// Its intensity over that of the first.
    pub ratio: f64,
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct Given {
    pub instrument: Instrument,
    pub wavelength: Option<f64>,
    pub second: Option<Second>,
    /// Only of a file for times of flight.
    pub flight: Option<Flight>,
    /// What was converted, and what was left out, in words.
    pub notes: Vec<String>,
}

/// Whether the file needs [`Choice::res`].
#[must_use]
pub fn needs_res(path: &Path) -> bool {
    is(path, &["irf"])
}

/// Whether the file is that of an instrument of another program. An `.ins` may as well be a
/// structure of SHELX.
#[must_use]
pub fn is_of_other_program(path: &Path) -> bool {
    let has_records = || {
        let text = std::fs::read(path).unwrap_or_default();
        is_gsas_instrument(&String::from_utf8_lossy(&text))
    };
    is(path, &["instprm", "instparm", "irf"])
        || is(path, &OLD_GSAS)
        || is(path, &["ins"]) && has_records()
}

const OLD_GSAS: [&str; 3] = ["prm", "inst", "iparm"];

fn is(path: &Path, ends: &[&str]) -> bool {
    let own = path.extension().unwrap_or_default().to_string_lossy();
    ends.iter().any(|end| own.eq_ignore_ascii_case(end))
}

impl Given {
    pub fn read(path: &Path, choice: Choice) -> Result<Self, String> {
        let fail = |error: String| format!("{}: {error}", path.display());
        let text = || {
            let bytes = std::fs::read(path).map_err(|error| fail(error.to_string()))?;
            Ok::<_, String>(String::from_utf8_lossy(&bytes).into_owned())
        };
        let is_old = is(path, &OLD_GSAS) || is(path, &["ins"]);
        if is_old || is(path, &["instprm", "instparm"]) {
            if choice.res.is_some() {
                return Err(fail("Res is for a resolution file (.irf)".into()));
            }
            let read = if is_old { old_gsas::read } else { gsas };
            let mut given = read(&text()?, choice.bank).map_err(fail)?;
            given.instrument.name = stem(path);
            Ok(given)
        } else if needs_res(path) {
            let mut given = fullprof(path, &text()?, choice).map_err(fail)?;
            given.instrument.name = stem(path);
            Ok(given)
        } else if is(path, &["json"]) {
            let instrument = Instrument::read(path)?;
            Ok(Self {
                instrument,
                ..Self::default()
            })
        } else {
            let reason = "an instrument is a file .json, .instprm (GSAS-II), .prm, .ins, .inst or \
                          .iparm (GSAS) or .irf (FullProf)";
            Err(fail(reason.into()))
        }
    }
}

/// S/L and H/L, which are above 0 both or not at all.
fn halved([s, d]: [f64; 2], notes: &mut Vec<String>, names: &str) -> Option<[f64; 2]> {
    if s > 0.0 && d > 0.0 {
        return Some([s, d]);
    }
    let sum = s.max(d);
    (sum > 0.0).then(|| {
        notes.push(format!(
            "only one of {names} is above 0, and each starts from half of its {sum}"
        ));
        [0.5 * sum; 2]
    })
}

fn stem(path: &Path) -> String {
    let stem = path.file_stem().unwrap_or_default();
    stem.to_string_lossy().into_owned()
}

/// The one asked for, or the only one. `numbers` are those of the banks in the file.
fn chosen(numbers: &[usize], asked: Option<usize>) -> Result<usize, String> {
    let words = || {
        let words: Vec<String> = numbers.iter().map(usize::to_string).collect();
        words.join(", ")
    };
    match (asked, numbers) {
        (None, [_]) => Ok(0),
        (None, _) => Err(format!("it has the banks {}: choose one", words())),
        (Some(own), _) => (numbers.iter().position(|number| *number == own))
            .ok_or_else(|| format!("there is no bank {own}, but {}", words())),
    }
}

struct Values<'a> {
    left: BTreeMap<&'a str, &'a str>,
}

impl Values<'_> {
    fn number(&mut self, name: &str) -> Result<Option<f64>, String> {
        let Some(text) = self.left.remove(name) else {
            return Ok(None);
        };
        let number = text.parse::<f64>().ok().filter(|value| value.is_finite());
        let number = number.ok_or_else(|| format!("{name}: {text:?} is not a number"))?;
        Ok(Some(number))
    }

    /// Without one it is zero, as in the program itself.
    fn or_zero(&mut self, name: &str) -> Result<f64, String> {
        Ok(self.number(name)?.unwrap_or_default())
    }
}

/// Units after the help of GSAS-II on peak lists: U V W give the Gaussian variance in centidegrees²
/// and X Y Z the Lorentzian FWHM in centidegrees. Polarization: Von Dreele & Xi (2021), Eq. 1.
fn gsas(text: &str, bank: Option<usize>) -> Result<Given, String> {
    let banks = read_instprm(text)?;
    let numbers: Vec<usize> = banks.iter().map(|bank| bank.number).collect();
    let InstprmBank { values, .. } = &banks[chosen(&numbers, bank)?];
    let mut values = Values {
        left: values.iter().map(|(k, v)| (&**k, &**v)).collect(),
    };
    let radiation = match values.left.remove("Type") {
        Some("PXC") => Beam::Xray,
        Some("PNC") => Beam::Neutron,
        Some(kind) => {
            return Err(format!(
                "Type {kind} is not a powder pattern of one wavelength (PXC or PNC)"
            ));
        }
        None => return Err("it has no Type".into()),
    };
    let mut notes = Vec::new();

    let (one, first) = (values.number("Lam")?, values.number("Lam1")?);
    let (other, ratio) = (values.number("Lam2")?, values.number("I(L2)/I(L1)")?);
    let second = match (other, ratio) {
        (Some(wavelength), Some(ratio)) if ratio > 0.0 => Some(Second { wavelength, ratio }),
        _ => None,
    };

    let azimuth = values.or_zero("Azimuth")?;
    let polarized = values.number("Polariz.")?;
    let polarization = polarized.filter(|_| radiation == Beam::Xray).map(|p| {
        let square = azimuth.to_radians().cos().powi(2);
        let fraction = p * square + (1.0 - p) * (1.0 - square);
        if azimuth != 0.0 {
            notes.push(format!(
                "Polariz. {p} at the azimuth {azimuth}° is the polarized fraction {fraction:.4}"
            ));
        }
        Polarization::Fraction(fraction)
    });

    let mut widths = [0.0; 5];
    let mut known = false;
    for (width, (name, unit)) in (widths.iter_mut()).zip([
        ("U", 1.0e4),
        ("V", 1.0e4),
        ("W", 1.0e4),
        ("X", 100.0),
        ("Y", 100.0),
    ]) {
        if let Some(value) = values.number(name)? {
            *width = value / unit;
            known = true;
        }
    }
    if known {
        notes.push(
            "U V W are in deg² and X Y in deg, a ten thousandth and a hundredth of the numbers \
             in the file"
                .into(),
        );
    }
    let constant = values.or_zero("Z")?;
    if constant != 0.0 {
        notes.push(format!(
            "Z = {constant}, a Lorentzian width that is the same at every angle, is left out: \
             BraggFit has none"
        ));
    }

    let sum = values.or_zero("SH/L")?;
    let axial = (sum > 0.0).then(|| {
        notes.push(format!(
            "SH/L = {sum} is the sum of S/L and H/L, and each of them starts from half of it"
        ));
        [0.5 * sum; 2]
    });
    let zero = values.number("Zero")?;
    for known in ["Bank", "Source"] {
        values.left.remove(known);
    }
    if !values.left.is_empty() {
        let names: Vec<&str> = values.left.into_keys().collect();
        notes.push(format!("not used: {}", names.join(", ")));
    }
    Ok(Given {
        instrument: Instrument {
            radiation: Some(radiation),
            polarization,
            axial,
            widths: known.then(|| Widths::from(widths)),
            zero,
            ..Instrument::default()
        },
        wavelength: first.or(one),
        second,
        notes,
        ..Given::default()
    })
}

fn fullprof(path: &Path, text: &str, choice: Choice) -> Result<Given, String> {
    let res = choice
        .res
        .ok_or("the file does not say how it is to be read: give Res of its control file")?;
    let form = Form::from_res(res).ok_or_else(|| format!("Res = {res} is unknown"))?;
    if form == Form::TimeOfFlight {
        return Err(
            "it is for times of flight: load it as the resolution file of a pattern of a \
                    bank"
                .into(),
        );
    }
    let irf = Irf::parse(text, form).map_err(|error| error.to_string())?;
    let numbers: Vec<usize> = (1..=irf.banks.len()).collect();
    let index = chosen(&numbers, choice.bank)?;
    let bank = &irf.banks[index];
    crate::engine::ResolutionFile::new(text, res, index, None)
        .map_err(|error| error.to_string())?;
    let mut notes = Vec::new();
    if !bank.passed_over.is_empty() {
        let at = |(word, line): &(String, usize)| format!("{word} (line {line})");
        let words: Vec<String> = bank.passed_over.iter().map(at).collect();
        notes.push(format!("not taken over: {}", words.join(", ")));
    }
    let radiation = bank.job.as_deref().and_then(|job| match job {
        "xr" | "xrc" => Some(Beam::Xray),
        "neut" | "neuc" => Some(Beam::Neutron),
        _ => None,
    });
    if let Some(value) = bank
        .polarization
        .filter(|_| radiation != Some(Beam::Neutron))
    {
        notes.push(format!(
            "Cthm = {value} is left out: it says how the monochromator polarizes only together \
             with K of the control file. Give the polarized fraction yourself"
        ));
    }
    let axial = (bank.asymmetry).and_then(|own| halved(own, &mut notes, "S_L and D_L"));
    let [first, second, ratio] = bank.wavelengths.unwrap_or_default();
    notes.push("the widths of the resolution file are added to U V W X Y, which start at 0".into());
    Ok(Given {
        instrument: Instrument {
            radiation,
            axial,
            widths: Some(Widths::default()),
            resolution: Some(Resolution {
                file: path.to_owned(),
                res,
                bank: index,
            }),
            ..Instrument::default()
        },
        wavelength: (first > 0.0).then_some(first),
        second: (second > 0.0 && ratio > 0.0).then_some(Second {
            wavelength: second,
            ratio,
        }),
        notes,
        ..Given::default()
    })
}

impl Given {
    /// Refused for a new refinement, which starts from angles.
    pub fn of_angles(self) -> Result<Self, String> {
        match self.flight {
            None => Ok(self),
            Some(_) => Err(
                "it is for times of flight: load the data into a project as those of \
                            a bank, then import the file onto that pattern"
                    .into(),
            ),
        }
    }

    /// What puts these values on a pattern of an open project. States stay, and what the file does
    /// not have stays as it is.
    pub fn commands(&self, snapshot: &Snapshot, pattern: &str) -> Result<Vec<Command>, String> {
        let mut patterns = snapshot.experiment.patterns.iter();
        let member = (patterns.find(|own| own.name == pattern))
            .ok_or_else(|| format!("there is no pattern {pattern}"))?;
        match (&self.flight, Axis::of(&member.setup)) {
            (Some(flight), Axis::Time) => return flight.commands(snapshot, pattern),
            (Some(_), _) => {
                return Err(format!(
                    "the file is for times of flight and {pattern} is not: load its data as those \
                     of a bank first"
                ));
            }
            (None, Axis::Angle) => {}
            (None, _) => return Err(format!("{pattern} is not a pattern of angles")),
        }
        let pattern = || member.name.clone();
        let own = &self.instrument;
        let mut commands = Vec::new();
        let radiation = match (own.radiation, own.polarization) {
            (Some(Beam::Neutron), _) => Some(Radiation::Neutron),
            (Some(Beam::Electron), _) => Some(Radiation::Electron),
            (_, Some(polarization)) => Some(Radiation::XRay {
                polarization: polarization.fraction()?,
            }),
            (Some(Beam::Xray), None) => match member.setup.radiation {
                Radiation::XRay { .. } => None,
                Radiation::Neutron | Radiation::Electron => {
                    return Err("the file is for X-rays and does not say how they are \
                                polarized: set the radiation first"
                        .into());
                }
            },
            (None, None) => None,
        };
        if let Some(radiation) = radiation {
            commands.push(Command::SetRadiation {
                pattern: pattern(),
                radiation,
            });
        }
        if let Some(wavelength) = self.wavelength {
            let second = self.second.map(|second| Line {
                weight: second.ratio,
                ..Line::sharp(second.wavelength)
            });
            commands.push(Command::SetLines {
                pattern: pattern(),
                lines: std::iter::once(Line::sharp(wavelength))
                    .chain(second)
                    .collect(),
            });
        }
        if own.axial.is_some() {
            commands.push(Command::SetAxial {
                pattern: pattern(),
                axial: own.axial,
            });
        }
        if let Some(resolution) = &own.resolution {
            commands.push(Command::LoadResolution {
                pattern: pattern(),
                path: resolution.file.clone(),
                res: resolution.res,
                bank: resolution.bank,
                wavelengths: None,
            });
        }
        let owner = mirror::owner(&snapshot.experiment, &member.name);
        for (name, value) in own.starts() {
            let name = format!("{owner}/{name}");
            if snapshot.params.contains_key(&name) {
                commands.push(Command::Set { name, value });
            } else if value != 0.0 {
                return Err(format!(
                    "{name} is in the file, but the peak shape of the pattern has none"
                ));
            }
        }
        Ok(commands)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const HEAD: &str = "#GSAS-II instrument parameter file\nType:PXC\nBank:1.0\n";

    fn read(rest: &str) -> Result<Given, String> {
        gsas(&format!("{HEAD}{rest}"), None)
    }

    fn near(is: f64, expected: f64) {
        assert!((is - expected).abs() < 1e-12, "{is} for {expected}");
    }

    #[test]
    fn units_and_letters_are_those_worked_out_by_hand() {
        let given = read(
            "Lam:1.5403\nZero:0.0123\nPolariz.:0.5\nU:418.99\nV:-227.11\nW:48.81\nX:0.0\n\
             Y:15.737\nZ:0.0\nSH/L:0.02729\nAzimuth:0.0\nSource:CuKa\n",
        )
        .unwrap();
        let own = &given.instrument;
        let widths = own.widths.unwrap();
        near(widths.u, 0.041899);
        near(widths.v, -0.022711);
        near(widths.w, 0.004881);
        near(widths.x, 0.0);
        near(widths.y, 0.15737);
        let [s, d] = own.axial.unwrap();
        near(s, 0.013645);
        near(d, 0.013645);
        assert_eq!(own.zero, Some(0.0123));
        assert_eq!(given.wavelength, Some(1.5403));
        assert_eq!(given.second, None);
        assert_eq!(own.polarization, Some(Polarization::Fraction(0.5)));
        assert!(!given.notes.join(" ").contains("not used"), "{given:?}");
        // At 2θ = 60°: σ² = 0.041899/3 − 0.022711/√3 + 0.004881 deg², as in centidegrees².
        let t = 30f64.to_radians().tan();
        let variance = widths.u * t * t + widths.v * t + widths.w;
        near(
            variance,
            (418.99 / 3.0 - 227.11 / 3f64.sqrt() + 48.81) / 1e4,
        );
    }

    #[test]
    fn a_polarization_is_turned_by_the_azimuth() {
        for (azimuth, expected) in [(0.0, 0.95), (90.0, 0.05), (180.0, 0.95), (45.0, 0.5)] {
            let given = read(&format!("Lam:0.7\nPolariz.:0.95\nAzimuth:{azimuth}\n")).unwrap();
            let Some(Polarization::Fraction(fraction)) = given.instrument.polarization else {
                panic!("{given:?}");
            };
            near(fraction, expected);
        }
    }

    #[test]
    fn two_lines_and_what_has_no_counterpart() {
        let given =
            read("Lam1:1.5405;Lam2:1.5443;I(L2)/I(L1):0.5\nZ:1.5\nW:5.0\nWhat:3\nSH/L:0.0\n")
                .unwrap();
        assert_eq!(given.wavelength, Some(1.5405));
        let second = Second {
            wavelength: 1.5443,
            ratio: 0.5,
        };
        assert_eq!(given.second, Some(second));
        assert_eq!(given.instrument.axial, None);
        assert_eq!(given.instrument.zero, None);
        assert_eq!(given.instrument.polarization, None);
        let notes = given.notes.join("\n");
        assert!(notes.contains("Z = 1.5"), "{notes}");
        assert!(notes.contains("not used: What"), "{notes}");
    }

    #[test]
    fn what_cannot_be_taken_is_refused() {
        let other = |text: &str, bank| gsas(text, bank).unwrap_err();
        assert!(other("Type:PNT\ndifC:5000\n", None).contains("PNT"));
        assert!(other("Lam:1.5\n", None).contains("no Type"));
        assert!(other("Type:PXC\nLam:one\n", None).contains("Lam"));
        let two = "#Bank 1: first\nType:PNC\nLam:1.5\n#Bank 4: second\nType:PNC\nLam:2.5\n";
        assert!(other(two, None).contains("1, 4"));
        assert!(other(two, Some(2)).contains("1, 4"));
        let given = gsas(two, Some(4)).unwrap();
        assert_eq!(given.wavelength, Some(2.5));
        assert_eq!(given.instrument.radiation, Some(Beam::Neutron));
    }

    #[test]
    fn a_resolution_file_needs_its_res_and_keeps_its_own_widths() {
        let text = "Made up\n0.002 0 0.001 0.01 0.02 0\n0.002 0 0.001 0.01 0.02 0\n";
        let path = Path::new("a.irf");
        let refused = fullprof(path, text, Choice::default()).unwrap_err();
        assert!(refused.contains("Res"), "{refused}");
        let choice = Choice {
            res: Some(1),
            bank: None,
        };
        let given = fullprof(path, text, choice).unwrap();
        assert_eq!(given.wavelength, None);
        let own = given.instrument;
        assert_eq!(own.widths, Some(Widths::default()));
        let resolution = own.resolution.unwrap();
        assert_eq!((resolution.res, resolution.bank), (1, 0));
        for res in [5, 7] {
            let choice = Choice {
                res: Some(res),
                bank: None,
            };
            assert!(fullprof(path, text, choice).is_err(), "Res {res}");
        }
    }
}
