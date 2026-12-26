//! The peak widths of an instrument from the peaks of a standard, without a cell or a structure.

use std::path::Path;

use hrpd_engine::{Bank, Line, PulseShape, Radiation, Setup, TermSpec, TimeOfFlight};
pub use hrpd_index::flight::PART_NAMES;
use hrpd_index::flight::{self, LAW, PARTS, Shaped, is_shape};
use hrpd_index::resolution::{CONSTANTS, Fitted, Found, Law, NAMES, Start, law};
use hrpd_index::{Data, Peak};
use hrpd_io::TangentLaw;

use crate::axis::{Axis, Places};
use crate::create::{Beam, Instrument, Widths};
use crate::instrument::Given;
use crate::{Command, Snapshot, mirror, specs};

/// The names of [`Asked::constants`] of a pattern of angles; the last is S/L + H/L.
pub const LETTERS: [&str; CONSTANTS] = ["U", "V", "W", "X", "Y", "axial"];

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Kind {
    Angles,
    /// Of flight, with back-to-back exponentials.
    Times,
}

impl Kind {
    #[must_use]
    pub fn of(setup: &Setup) -> Option<Self> {
        match TimeOfFlight::of(setup) {
            Some(bank) => (bank.pulse == PulseShape::BackToBack).then_some(Self::Times),
            None => (Axis::of(setup) == Axis::Angle).then_some(Self::Angles),
        }
    }

    /// Of the constants, in their order.
    #[must_use]
    pub fn names(self) -> Vec<&'static str> {
        match self {
            Self::Angles => LETTERS.to_vec(),
            Self::Times => LAW.map(|own| own.0).to_vec(),
        }
    }

    /// Whether the constant may not be below zero.
    #[must_use]
    pub fn is_width(self, constant: usize) -> bool {
        match self {
            Self::Angles => constant >= 3,
            Self::Times => LAW[constant].0.starts_with("gamma"),
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Constant {
    Free,
    /// At this value, else at that of the pattern.
    Held(Option<f64>),
}

#[derive(Clone, Debug, PartialEq)]
pub struct Asked {
    pub pattern: String,
    pub kind: Kind,
    /// By [`Kind::names`].
    pub constants: Vec<Constant>,
    /// Of times of flight, by [`flight::PART_NAMES`]: those of which every peak gets a value of its
    /// own after the fit of the law.
    pub own: [bool; PARTS],
    /// Of the places of the points, in steps to the next. Above 0 the distance to the curve is made
    /// least along both axes.
    pub place_error: f64,
}

/// A fitted law with the pattern it is from.
#[derive(Clone, Debug, PartialEq)]
pub struct Resolution {
    pub pattern: String,
    pub fit: Fit,
    /// Place and FWHM of each peak by itself, with its error.
    pub own: Vec<[f64; 3]>,
    pub notes: Vec<String>,
    /// Place and FWHM by the law from the first peak to the last.
    pub curve: Vec<[f64; 2]>,
}

#[derive(Clone, Debug, PartialEq)]
pub enum Fit {
    Angles {
        found: Found,
        beam: Beam,
        wavelengths: Option<[f64; 3]>,
    },
    Times {
        found: flight::Found,
        /// Whether the peaks have values of their own.
        own: bool,
        /// The resolution file of FullProf.
        file: String,
    },
}

/// Rwp, reduced χ² and the number of points.
pub type Quality = (f64, f64, usize);

impl Asked {
    /// Of angles the widths are free, and the axial divergence too if the pattern has one; of
    /// times those constants that the pattern has, and one of each part of which it has none.
    #[must_use]
    pub fn of(snapshot: &Snapshot, pattern: &str) -> Self {
        let mut members = snapshot.experiment.patterns.iter();
        let member = members.find(|own| own.name == pattern);
        let kind = member.and_then(|own| Kind::of(&own.setup));
        let kind = kind.unwrap_or(Kind::Angles);
        let mut constants = vec![Constant::Free; kind.names().len()];
        if kind == Kind::Times {
            let has_file = member
                .and_then(|own| specs(&own.setup).ok())
                .is_some_and(|terms| terms.iter().any(is_file));
            let owner = mirror::owner(&snapshot.experiment, pattern);
            let present = |i: usize| {
                let own = snapshot.params.get(&format!("{owner}/{}", LAW[i].0));
                own.is_some_and(|own| own.value != 0.0) && !has_file
            };
            for (i, constant) in constants.iter_mut().enumerate() {
                let (name, part, _) = LAW[i];
                let none = !(0..LAW.len()).any(|other| LAW[other].1 == part && present(other));
                let usual = ["sigma1", "gamma1", "alpha1", "beta0"].contains(&name);
                if !(present(i) || (none && usual)) {
                    *constant = Constant::Held(has_file.then_some(0.0));
                }
            }
        } else if member.is_none_or(|own| own.setup.axial.is_none()) {
            constants[CONSTANTS - 1] = Constant::Held(None);
        }
        Self {
            pattern: pattern.into(),
            kind,
            constants,
            own: [false; PARTS],
            place_error: 0.0,
        }
    }

    fn values(&self, snapshot: &Snapshot, from_file: bool) -> Result<Vec<f64>, String> {
        let value = |name: &str| present(snapshot, &self.pattern, name);
        let names = self.kind.names();
        if names.len() != self.constants.len() {
            return Err(format!(
                "{} constants are not {}",
                self.constants.len(),
                names.len()
            ));
        }
        let mut values = Vec::with_capacity(names.len());
        for (i, (name, constant)) in names.iter().zip(&self.constants).enumerate() {
            let axial = self.kind == Kind::Angles && i == CONSTANTS - 1;
            let own = match constant {
                Constant::Held(Some(value)) => *value,
                Constant::Held(None) if !axial && from_file => {
                    return Err(format!(
                        "the widths of {} come from a resolution file too: free {name} or give \
                         the value at which it is held",
                        self.pattern,
                    ));
                }
                _ if axial => value("S_L") + value("H_L"),
                _ => value(name),
            };
            if !own.is_finite() || (self.kind.is_width(i) && own < 0.0) {
                return Err(format!("{name} cannot be {own}"));
            }
            values.push(own);
        }
        Ok(values)
    }

    fn free(&self, constant: usize) -> bool {
        self.constants[constant] == Constant::Free
    }

    fn angles(
        &self,
        snapshot: &Snapshot,
        setup: &Setup,
        (data, lines): (&Data<'_>, &hrpd_index::Wavelengths),
        peaks: &[Peak],
        values: &[f64],
    ) -> Result<(Fit, Vec<[f64; 2]>), String> {
        let value = |name: &str| present(snapshot, &self.pattern, name);
        let [s, h] = [value("S_L"), value("H_L")];
        let share = if s + h > 0.0 { s / (s + h) } else { 0.5 };
        let sum = values[CONSTANTS - 1];
        let start = Start {
            law: Law {
                widths: std::array::from_fn(|i| values[i]),
                axial: [share * sum, (1.0 - share) * sum],
            },
            free: std::array::from_fn(|i| self.free(i)),
            place_error: self.place_error,
        };
        let found = law(data, lines, peaks, &start).map_err(|error| error.to_string())?;
        let curve = across(&found.peaks).filter_map(|at| Some([at, found.law.fwhm(at)?]));
        let curve = curve.collect();
        let fit = Fit::Angles {
            found,
            beam: beam(setup.radiation),
            wavelengths: wavelengths(&mirror::lines(snapshot, &self.pattern)),
        };
        Ok((fit, curve))
    }

    fn times(
        &self,
        snapshot: &Snapshot,
        setup: &Setup,
        data: &Data<'_>,
        peaks: &[Peak],
        values: &[f64],
    ) -> Result<(Fit, Vec<[f64; 2]>), String> {
        let places = Places::of(&snapshot.experiment, &snapshot.params, &self.pattern)?;
        let spacing = |at: f64| places.spacing(at).unwrap_or(f64::NAN);
        let start = flight::Start {
            values: std::array::from_fn(|i| values[i]),
            free: std::array::from_fn(|i| self.free(i)),
            own: self.own,
            place_error: self.place_error,
        };
        let pulse = hrpd_engine::back_to_back;
        let found = flight::law(data, pulse, &spacing, peaks, &start);
        let found = found.map_err(|error| error.to_string())?;
        let of_law = |d: f64| flight::parts(&found.values, d);
        let parts = across(&found.peaks.iter().map(|own| own.peak).collect::<Vec<_>>())
            .map(|at| (at, of_law(spacing(at))));
        let parts = parts.filter(|(_, parts)| is_shape(*parts));
        let curve = parts.map(|(at, parts)| [at, flight::fwhm(pulse, parts)]);
        let curve = curve.collect();
        let own = self.own.contains(&true);
        let mut rows: Vec<Row> = match own {
            true => (found.peaks.iter())
                .map(|own| (own.spacing, own.parts))
                .collect(),
            false => spacings(setup, &value_of(snapshot, &self.pattern)?)?
                .map(|d| (d, of_law(d)))
                .filter(|(_, parts)| is_shape(*parts))
                .collect(),
        };
        rows.sort_by(|a, b| a.0.total_cmp(&b.0));
        let file = table(
            setup,
            &self.pattern,
            &value_of(snapshot, &self.pattern)?,
            &rows,
        )?;
        Ok((Fit::Times { found, own, file }, curve))
    }

    /// Fits the peaks in use of the list of the pattern together.
    pub fn run(&self, snapshot: &Snapshot) -> Result<Resolution, String> {
        let words = |error: hrpd_engine::EngineError| error.to_string();
        let (data, lines) = crate::peaks::data(snapshot, &self.pattern).map_err(words)?;
        let mut members = snapshot.experiment.patterns.iter();
        let member = members.find(|own| own.name == self.pattern);
        let setup = &member.ok_or("no such pattern")?.setup;
        if Kind::of(setup) != Some(self.kind) {
            return Err(format!(
                "{} has to be of angles, or of times of flight with the pulse back_to_back",
                self.pattern
            ));
        }
        let listed = snapshot.peaks(&self.pattern);
        let peaks: Vec<_> = (listed.iter().filter(|own| own.used))
            .map(|own| own.peak.clone())
            .collect();
        if peaks.is_empty() {
            return Err("there is no list of peaks: find them first".into());
        }
        let from_file = specs(setup).map_err(words)?.iter().any(is_file);
        let values = self.values(snapshot, from_file)?;
        let (fit, curve) = match self.kind {
            Kind::Angles => self.angles(snapshot, setup, (&data, &lines), &peaks, &values),
            Kind::Times => self.times(snapshot, setup, &data, &peaks, &values),
        }?;
        let mut notes = Vec::new();
        if listed.len() > peaks.len() {
            notes.push(format!(
                "{} peaks of the list are out of use; where they overlap others they disturb the fit",
                listed.len() - peaks.len()
            ));
        }
        let (names, at_zero) = match &fit {
            Fit::Angles { found, .. } => (NAMES.to_vec(), &found.at_zero[..]),
            Fit::Times { found, .. } => (self.kind.names(), &found.at_zero[..]),
        };
        for (i, (_, _, esd)) in fit.constants().iter().enumerate() {
            let name = names[i];
            if at_zero[i] {
                notes.push(format!("{name} ended at 0, below which it cannot go"));
            } else if self.free(i) && esd.is_infinite() {
                notes.push(format!("the peaks do not determine {name}"));
            }
        }
        notes.push(
            "size and strain of the specimen are in these widths: only a standard without them \
             gives those of the instrument"
                .into(),
        );
        Ok(Resolution {
            pattern: self.pattern.clone(),
            own: (peaks.iter())
                .map(|peak| [peak.at, peak.fwhm, peak.fwhm_esd])
                .collect(),
            fit,
            notes,
            curve,
        })
    }
}

/// Places from the first peak to the last.
fn across(peaks: &[Fitted]) -> impl Iterator<Item = f64> + use<> {
    const STEPS: u32 = 200;
    let ends = peaks.first().zip(peaks.last());
    let [from, to] = ends.map_or([f64::NAN; 2], |(a, b)| [a.at, b.at]);
    (0..=STEPS).map(move |i| from + (to - from) * f64::from(i) / f64::from(STEPS))
}

impl Fit {
    /// The name of each with its value and error, 0 for one that was held.
    #[must_use]
    pub fn constants(&self) -> Vec<(&'static str, f64, f64)> {
        match self {
            Self::Angles { found, .. } => {
                let [s, h] = found.law.axial;
                let values = found.law.widths.into_iter().chain([s + h]);
                let named = LETTERS.into_iter().zip(values).zip(found.esds);
                named
                    .map(|((name, value), esd)| (name, value, esd))
                    .collect()
            }
            Self::Times { found, .. } => {
                let named = LAW.iter().zip(found.values).zip(found.esds);
                named
                    .map(|((own, value), esd)| (own.0, value, esd))
                    .collect()
            }
        }
    }

    #[must_use]
    pub fn quality(&self) -> Quality {
        match self {
            Self::Angles { found, .. } => (found.rwp, found.chi2, found.points),
            Self::Times { found, .. } => (found.rwp, found.chi2, found.points),
        }
    }

    #[must_use]
    pub fn peaks(&self) -> Vec<Fitted> {
        match self {
            Self::Angles { found, .. } => found.peaks.clone(),
            Self::Times { found, .. } => found.peaks.iter().map(|own| own.peak).collect(),
        }
    }

    /// Of times of flight, by the peaks.
    #[must_use]
    pub fn shapes(&self) -> &[Shaped] {
        match self {
            Self::Angles { .. } => &[],
            Self::Times { found, .. } => &found.peaks,
        }
    }
}

fn beam(radiation: Radiation) -> Beam {
    match radiation {
        Radiation::XRay { .. } => Beam::Xray,
        Radiation::Neutron => Beam::Neutron,
        Radiation::Electron => Beam::Electron,
    }
}

fn wavelengths(lines: &[Line]) -> Option<[f64; 3]> {
    match lines {
        [] => None,
        [one] => Some([one.wavelength, one.wavelength, 0.0]),
        [one, two, ..] => Some([one.wavelength, two.wavelength, two.weight / one.weight]),
    }
}

fn axial(law: &Law) -> Option<[f64; 2]> {
    (law.axial[0] + law.axial[1] > 0.0).then_some(law.axial)
}

/// The constants of FullProf, whose Gaussian ones are of the squared FWHM and whose X goes with
/// tan θ.
fn tangent_law(title: String, beam: Beam, wavelengths: Option<[f64; 3]>, law: &Law) -> TangentLaw {
    let [u, v, w, x, y] = law.widths;
    let square = 8.0 * std::f64::consts::LN_2;
    TangentLaw {
        title,
        job: match beam {
            Beam::Xray => Some("xr"),
            Beam::Neutron => Some("neut"),
            Beam::Electron => None,
        },
        wavelengths,
        asymmetry: axial(law),
        constants: [square * u, square * v, square * w, y, x, 0.0],
    }
}

fn is_file(term: &TermSpec) -> bool {
    matches!(term, TermSpec::ResolutionFile { .. })
}

impl Resolution {
    /// `None` for times of flight, of which an instrument has no widths.
    #[must_use]
    pub fn instrument(&self) -> Option<Instrument> {
        let Fit::Angles { found, beam, .. } = &self.fit else {
            return None;
        };
        Some(Instrument {
            name: format!("widths of {}", self.pattern),
            radiation: Some(*beam),
            axial: axial(&found.law),
            widths: Some(Widths::from(found.law.widths)),
            ..Instrument::default()
        })
    }

    /// The text of a resolution file of FullProf: Res = 1 for angles, 5 for times of flight.
    #[must_use]
    pub fn irf(&self) -> String {
        match &self.fit {
            Fit::Times { file, .. } => file.clone(),
            Fit::Angles {
                found,
                beam,
                wavelengths,
            } => {
                let title = format!(
                    "Resolution fitted to {} peaks of {}",
                    self.own.len(),
                    self.pattern
                );
                tangent_law(title, *beam, *wavelengths, &found.law).text()
            }
        }
    }

    /// As a resolution file of FullProf or values of an instrument, by the ending.
    pub fn file(&self, path: &Path) -> Result<String, String> {
        let end = path.extension().unwrap_or_default().to_string_lossy();
        match &*end.to_ascii_lowercase() {
            "irf" => Ok(self.irf()),
            "json" => (self.instrument())
                .map(|own| own.text())
                .ok_or_else(|| "the widths over times of flight go to an .irf file".into()),
            _ => Err("the name of the file has to end in .irf or .json".into()),
        }
    }

    /// Puts the law on the pattern, in place of its present widths and of a resolution file; where
    /// the peaks have values of their own, the list of them as a resolution file.
    pub fn commands(&self, snapshot: &Snapshot) -> Result<Vec<Command>, String> {
        let mut members = snapshot.experiment.patterns.iter();
        let member = members.find(|own| own.name == self.pattern);
        let member = member.ok_or_else(|| format!("there is no pattern {}", self.pattern))?;
        let own = specs(&member.setup).map_err(|error| error.to_string())?;
        let mut terms: Vec<TermSpec> = own.iter().filter(|term| !is_file(term)).cloned().collect();
        if let Fit::Times { own: true, .. } = &self.fit {
            terms.push(TermSpec::ResolutionFile {
                text: self.irf(),
                res: 5,
                bank: 0,
                wavelengths: None,
            });
        }
        let mut commands = Vec::new();
        if terms != own {
            commands.push(Command::SetTerms {
                pattern: self.pattern.clone(),
                terms,
            });
        }
        if let Fit::Times { found, own, .. } = &self.fit {
            let owner = mirror::owner(&snapshot.experiment, &self.pattern);
            let set = |((name, ..), value): (&(&str, usize, f64), f64)| Command::Set {
                name: format!("{owner}/{name}"),
                value: if *own { 0.0 } else { value },
            };
            commands.extend(LAW.iter().zip(found.values).map(set));
            return Ok(commands);
        }
        let Some(instrument) = self.instrument() else {
            return Ok(commands);
        };
        if instrument.axial.is_none() && member.setup.axial.is_some() {
            commands.push(Command::SetAxial {
                pattern: self.pattern.clone(),
                axial: None,
            });
        }
        let given = Given {
            instrument: Instrument {
                radiation: None,
                ..instrument
            },
            ..Given::default()
        };
        commands.extend(given.commands(snapshot, &self.pattern)?);
        Ok(commands)
    }
}

/// Rows of the list for times of flight, of which FullProf reads fewer than 400.
const ROWS: u32 = 100;

/// The widths that the pattern has now as a resolution file of FullProf: of a scan of angles the
/// law of Res = 1, of a bank a list by d-spacing and its calibration for Res = 5. What a phase adds
/// is not in it.
pub fn file_of_pattern(snapshot: &Snapshot, pattern: &str) -> Result<String, String> {
    let words = |error: hrpd_engine::EngineError| error.to_string();
    let member = (snapshot.experiment.patterns.iter()).find(|own| own.name == pattern);
    let member = member.ok_or_else(|| format!("there is no pattern {pattern}"))?;
    let setup = &member.setup;
    let value = value_of(snapshot, pattern)?;
    if Bank::of(setup).map_err(words)?.is_some() {
        return list_by_spacing(setup, pattern, value);
    }
    if Axis::of(setup) != Axis::Angle {
        return Err(format!(
            "{pattern} is neither a scan of angles nor of times of flight"
        ));
    }
    let terms = specs(setup).map_err(words)?;
    if terms.iter().any(is_file) {
        return Err(format!(
            "the widths of {pattern} already come from a resolution file, which a law of U, V, W, \
             X and Y cannot replace"
        ));
    }
    if (terms.iter()).any(|term| matches!(term, TermSpec::LineWidths { .. })) {
        return Err(format!(
            "the lines of {pattern} have widths of their own, which this file has no place for"
        ));
    }
    let of = |name: &str| value(name).unwrap_or(0.0);
    let axial = [of("S_L"), of("H_L")];
    let law = Law {
        widths: ["U", "V", "W", "X", "Y"].map(of),
        axial,
    };
    let title = format!("Widths of the pattern {pattern}");
    let lines = mirror::lines(snapshot, pattern);
    Ok(tangent_law(title, beam(setup.radiation), wavelengths(&lines), &law).text())
}

/// The value that a constant of the widths has now; 0 without one.
#[must_use]
pub fn present(snapshot: &Snapshot, pattern: &str, name: &str) -> f64 {
    let experiment = &snapshot.experiment;
    let name = format!("{}/{name}", mirror::owner(experiment, pattern));
    mirror::present(experiment, &snapshot.params, &name).unwrap_or(0.0)
}

/// The parameters by which a pattern is calculated, by their names without the pattern.
fn value_of(snapshot: &Snapshot, pattern: &str) -> Result<impl Fn(&str) -> Option<f64>, String> {
    let owner = mirror::owner(&snapshot.experiment, pattern).to_owned();
    let params = hrpd_engine::resolve(&*snapshot.experiment, &snapshot.params);
    let params = params.map_err(|error| error.to_string())?;
    Ok(move |name: &str| Some(params.get(&format!("{owner}/{name}"))?.value))
}

/// A d-spacing with σ², γ and the rates of rise and fall.
type Row = (f64, [f64; PARTS]);

/// Over the range of the data.
fn spacings(
    setup: &Setup,
    value: &impl Fn(&str) -> Option<f64>,
) -> Result<impl Iterator<Item = f64>, String> {
    let times = &setup.data.two_theta;
    let dif_c = value("difC").unwrap_or(0.0);
    let ends = (times.first().zip(times.last())).map(|(a, b)| [a / dif_c, b / dif_c]);
    let ends = ends.filter(|[low, high]| *low > 0.0 && low < high && high.is_finite());
    let [low, high] = ends.ok_or("the times and difC give no range of d")?;
    let step = move |i: u32| low * (high / low).powf(f64::from(i) / f64::from(ROWS - 1));
    Ok((0..ROWS).map(step))
}

fn list_by_spacing(
    setup: &Setup,
    pattern: &str,
    value: impl Fn(&str) -> Option<f64>,
) -> Result<String, String> {
    let bank = Bank::of(setup).map_err(|error| error.to_string())?;
    let bank = bank.ok_or("no bank")?;
    let row = |d: f64| Some((d, bank.instrumental(d, &value)?));
    let rows: Option<Vec<Row>> = spacings(setup, &value)?.map(row).collect();
    let rows = rows.ok_or("a list by d-spacing is for the pulse back_to_back alone")?;
    table(setup, pattern, &value, &rows)
}

fn table(
    setup: &Setup,
    pattern: &str,
    value: &impl Fn(&str) -> Option<f64>,
    rows: &[Row],
) -> Result<String, String> {
    let angle = TimeOfFlight::of(setup).ok_or("no bank")?.two_theta;
    let of = |name: &str| value(name).unwrap_or(0.0);
    let mut text = format!(
        "Widths of the pattern {}\nJOBT tof\nNPROF 9\n",
        pattern.replace(['\n', '\r', '!'], " ")
    );
    if of("difB") != 0.0 {
        text += "! difB of the pattern has no place in this file\n";
    }
    text += &format!(
        "TWOTH {angle}\n!     Dtt1  Dtt2  Zero\nD2TOF {} {} {}\n\
         !  d  sigma^2  gamma  alpha  beta\nLIST_SIG_GAM_ALF_BET {}\n",
        of("difC"),
        of("difA"),
        of("zero"),
        rows.len()
    );
    for (d, [variance, lorentzian, rise, fall]) in rows {
        text += &format!("{d:.7} {variance:.7e} {lorentzian:.7e} {rise:.7e} {fall:.7e}\n");
    }
    Ok(text)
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
            fit: Fit::Angles {
                found: Found {
                    law,
                    esds: [0.0; CONSTANTS],
                    at_zero: [false; CONSTANTS],
                    peaks: Vec::new(),
                    rwp: 0.1,
                    chi2: 1.0,
                    points: 1,
                },
                beam: Beam::Xray,
                wavelengths: Some([1.5406, 1.5444, 0.5]),
            },
            own: Vec::new(),
            notes: Vec::new(),
            curve: Vec::new(),
        };
        let irf = hrpd_io::Irf::parse(&resolution.irf(), hrpd_io::Form::Law(hrpd_io::Law::Tangent))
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
