//! A new refinement from data, structures and the values of an instrument.

use std::collections::BTreeSet;
use std::path::{Path, PathBuf};

use braggfit_engine::{EngineError, Weighting};
use braggfit_index::{Data as Points, Search, Wavelengths};
use braggfit_io::{Azint, Distances, Loaded, Pattern};
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};

use crate::cell::typical;
use crate::instrument::{Given, Second};

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Geometry {
    Capillary,
    Plate,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Beam {
    Xray,
    Neutron,
    Electron,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Applied {
    Corrected,
}

#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(untagged)]
pub enum Polarization {
    /// p of the factor p + (1 - p)cos²2θ.
    Fraction(f64),
    /// The data are already corrected.
    Applied(Applied),
    Monochromator(Monochromator),
}

/// A crystal in the beam of an unpolarized tube, before or behind the specimen.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Monochromator {
    /// 2θ of the reflection that it uses, in degrees.
    pub monochromator: f64,
    /// The share R that reflects as a mosaic crystal, which weakens the light in the plane by
    /// cos²2θ; a perfect one weakens it by |cos 2θ|.
    #[serde(default = "Monochromator::whole")]
    pub mosaic: f64,
}

impl Monochromator {
    #[must_use]
    pub const fn whole() -> f64 {
        1.0
    }

    /// R(1 + c²cos²2θ)/(1 + c²) + (1 - R)(1 + c cos²2θ)/(1 + c) is p + (1 - p)cos²2θ with this p.
    pub fn fraction(self) -> Result<f64, String> {
        let Self {
            monochromator,
            mosaic,
        } = self;
        if !(monochromator > 0.0 && monochromator < 180.0) {
            return Err(format!(
                "the monochromator reflects at a 2θ between 0 and 180°, not {monochromator}"
            ));
        }
        if !(0.0..=1.0).contains(&mosaic) {
            return Err(format!("mosaic is a share from 0 to 1, not {mosaic}"));
        }
        let c = monochromator.to_radians().cos().abs();
        Ok(mosaic / (1.0 + c * c) + (1.0 - mosaic) / (1.0 + c))
    }
}

impl Polarization {
    pub const CORRECTED: Self = Self::Applied(Applied::Corrected);

    /// p of the factor p + (1 - p)cos²2θ, which is the Lorentz factor alone for 1.
    pub fn fraction(self) -> Result<f64, String> {
        match self {
            Self::Fraction(p) => Ok(p),
            Self::Applied(Applied::Corrected) => Ok(1.0),
            Self::Monochromator(own) => own.fraction(),
        }
    }
}

/// What one point of the data is.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Sampling {
    Point,
    #[serde(untagged)]
    Bins {
        /// Degrees.
        bin_width: f64,
    },
}

/// Starting values of the peak widths: U V W of the Gaussian variance in deg², X / cos θ and Y tan θ
/// of the Lorentzian FWHM in deg.
#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Widths {
    pub u: f64,
    pub v: f64,
    pub w: f64,
    pub x: f64,
    pub y: f64,
}

impl From<[f64; 5]> for Widths {
    fn from([u, v, w, x, y]: [f64; 5]) -> Self {
        Self { u, v, w, x, y }
    }
}

/// A resolution file of FullProf (`.irf`), whose widths are added.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Resolution {
    pub file: PathBuf,
    /// The number that says how to read it.
    pub res: i32,
    /// From 0.
    pub bank: usize,
}

/// What a file of an instrument holds: a value that is not known is `None`, and nothing stands in
/// for it. The wavelength is not here, as it changes from one experiment to the next.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct Instrument {
    pub name: String,
    pub radiation: Option<Beam>,
    pub geometry: Option<Geometry>,
    /// For X-rays.
    pub polarization: Option<Polarization>,
    pub sampling: Option<Sampling>,
    /// S/L and H/L.
    pub axial: Option<[f64; 2]>,
    /// From the specimen to the detector.
    pub radius_mm: Option<f64>,
    pub capillary_radius_mm: Option<f64>,
    pub widths: Option<Widths>,
    /// Degrees.
    pub zero: Option<f64>,
    pub resolution: Option<Resolution>,
}

/// A value of an [`Instrument`] that is not known.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Missing {
    pub what: &'static str,
    /// What the refinement does without it; `None` when there is no refinement without it.
    pub without: Option<&'static str>,
}

impl Instrument {
    pub fn read(path: &Path) -> Result<Self, String> {
        let fail = |error: &dyn std::fmt::Display| format!("{}: {error}", path.display());
        let text = std::fs::read(path).map_err(|error| fail(&error))?;
        serde_json::from_slice(&text)
            .map_err(|error| fail(&format!("not the values of an instrument: {error}")))
    }

    /// The parameters that start from what is known, without the name of the pattern.
    pub(crate) fn starts(&self) -> impl Iterator<Item = (&'static str, f64)> {
        let widths = self
            .widths
            .map(|w| [("U", w.u), ("V", w.v), ("W", w.w), ("X", w.x), ("Y", w.y)]);
        let zero = self.zero.map(|zero| ("zero", zero));
        widths.into_iter().flatten().chain(zero)
    }

    /// The text of a file. What is not known is there as `null`.
    #[must_use]
    pub fn text(&self) -> String {
        let mut text = serde_json::to_string_pretty(self).expect("plain values");
        text.push('\n');
        text
    }

    #[must_use]
    pub fn missing(&self) -> Vec<Missing> {
        let xray = matches!(self.radiation, None | Some(Beam::Xray));
        let polarized = xray && self.polarization.is_none();
        let capillary = self.geometry == Some(Geometry::Capillary);
        [
            (self.radiation.is_none(), "radiation", None),
            (polarized, "polarization", None),
            (self.sampling.is_none(), "sampling", None),
            (
                self.geometry.is_none(),
                "geometry",
                Some("no correction for the shape of the specimen"),
            ),
            (
                self.axial.is_none(),
                "axial divergence",
                Some("the asymmetry of the peaks at low angles is not calculated"),
            ),
            (
                self.radius_mm.is_none(),
                "detector radius",
                Some("a specimen off its place cannot be refined"),
            ),
            (
                capillary && self.capillary_radius_mm.is_none(),
                "capillary radius",
                Some("no correction for absorption"),
            ),
        ]
        .into_iter()
        .filter_map(|(missing, what, without)| missing.then_some(Missing { what, without }))
        .collect()
    }
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct Structure {
    pub path: PathBuf,
    /// Without one it is that of the file.
    pub name: Option<String>,
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct New {
    /// Several are refined together. Without any there is only the model, to simulate data of.
    pub patterns: Vec<PathBuf>,
    /// Files of G(r), refined together with the patterns.
    pub pairs: Vec<PathBuf>,
    /// Of the patterns with more than one, from 1.
    pub frame: Option<usize>,
    pub structures: Vec<Structure>,
    pub instrument: Instrument,
    pub wavelength: Option<f64>,
    pub second: Option<Second>,
    /// Of the patterns that have no σ.
    pub weighting: Option<Weighting>,
    /// Of the packed powder.
    pub mu_per_cm: Option<f64>,
    /// Å⁻¹, of the `pairs`.
    pub qmax: Option<f64>,
    /// The first and the last distance (Å) that is taken of the `pairs`.
    pub distances: [Option<f64>; 2],
}

/// `wanted` in the letters that a name may have, and unlike the `taken` ones.
fn named(wanted: &str, taken: &mut BTreeSet<String>) -> String {
    let valid = |c: char| c.is_ascii_alphanumeric() || "_-".contains(c);
    let name = wanted.replace(|c| !valid(c), "_");
    let name = match &*name {
        "" | "pattern" => format!("{name}_1"),
        _ => name,
    };
    let numbered = (2..).map(|number| format!("{name}_{number}"));
    let mut names = std::iter::once(name.clone()).chain(numbered);
    let free = names.find(|name| !taken.contains(name));
    let free = free.expect("there is no end of numbers");
    taken.insert(free.clone());
    free
}

fn stem(path: &Path) -> String {
    let stem = path.file_stem().unwrap_or_default();
    stem.to_string_lossy().into_owned()
}

/// What a file of data holds, for a person who chooses it.
#[derive(Clone, Debug, PartialEq)]
pub struct Data {
    pub points: usize,
    pub from: f64,
    pub to: f64,
    pub has_sigma: bool,
    pub frames: usize,
    /// G(r) over distances, not a pattern over angles.
    pub is_pairs: bool,
    pub told: Told,
}

/// The first frame of `path`.
pub fn look(path: &Path) -> Result<Data, String> {
    let read = Loaded::read(path, Some(1)).map_err(|error| error.to_string())?;
    let (data, azint, distances) = (read.pattern, read.azint, read.distances);
    let end = |angle: Option<&f64>| *angle.expect("a pattern has points");
    Ok(Data {
        points: data.two_theta.len(),
        from: end(data.two_theta.first()),
        to: end(data.two_theta.last()),
        has_sigma: data.sigma.is_some(),
        frames: azint.as_ref().map_or(1, |azint| azint.frames),
        is_pairs: distances.is_some(),
        told: match (&azint, distances) {
            (Some(azint), _) => Told::of(azint),
            (None, Some(own)) => Told {
                radiation: own.probe.and_then(beam),
                qmax: own.qmax,
                ..Told::default()
            },
            (None, None) => Told::default(),
        },
    })
}

/// What files of data themselves say of the experiment; those of text say nothing.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Told {
    pub wavelength: Option<f64>,
    pub radiation: Option<Beam>,
    pub polarization: Option<Polarization>,
    pub sampling: Option<Sampling>,
    pub qmax: Option<f64>,
}

pub(crate) fn cut(what: &str, value: f64) -> String {
    format!("{what}, {value} Å⁻¹, is from the data file")
}

fn beam(probe: &str) -> Option<Beam> {
    match probe {
        "x-ray" => Some(Beam::Xray),
        "neutron" => Some(Beam::Neutron),
        "electron" => Some(Beam::Electron),
        _ => None,
    }
}

impl Told {
    fn of(azint: &Azint) -> Self {
        let radiation = azint.probe.as_deref().and_then(beam);
        let corrected = azint.polarization_applied == Some(true);
        Self {
            wavelength: azint.wavelength,
            radiation,
            polarization: (corrected && matches!(radiation, None | Some(Beam::Xray)))
                .then_some(Polarization::CORRECTED),
            sampling: azint
                .bin_width
                .map(|bin_width| Sampling::Bins { bin_width }),
            qmax: None,
        }
    }

    /// Only what every one of the files says, as one instrument is for them all.
    pub fn by_all(files: impl IntoIterator<Item = Self>) -> Self {
        fn same<T: PartialEq>(one: Option<T>, other: Option<T>) -> Option<T> {
            if one == other { one } else { None }
        }
        let both = |one: Self, other: Self| Self {
            wavelength: same(one.wavelength, other.wavelength),
            radiation: same(one.radiation, other.radiation),
            polarization: same(one.polarization, other.polarization),
            sampling: same(one.sampling, other.sampling),
            qmax: same(one.qmax, other.qmax),
        };
        files.into_iter().reduce(both).unwrap_or_default()
    }
}

/// From a CIF, a structure file of SHELXL, a crystal file (.cfl) or one of PowderCell (.cel). A refusal names the file.
pub fn read_structure(name: &str, path: &Path) -> Result<braggfit_pcr::Structure, EngineError> {
    braggfit_pcr::structure(name, path).map_err(|error| {
        let reason = match error {
            EngineError::PhaseSmith(reason) => reason,
            other => other.to_string(),
        };
        let place = format!("{}: ", path.display());
        let reason = reason.strip_prefix(&place).unwrap_or(&reason);
        EngineError::Unsupported(format!("{place}{reason}"))
    })
}

impl New {
    /// Puts the files of G(r) among the patterns where they belong, and takes what nobody gave
    /// from the files of data. What was taken, in words.
    pub fn fill(&mut self) -> Vec<String> {
        let is_pairs = |path: &PathBuf| Distances::of(path).is_some();
        let (pairs, patterns) = std::mem::take(&mut self.patterns)
            .into_iter()
            .partition(is_pairs);
        self.patterns = patterns;
        self.pairs.extend::<Vec<PathBuf>>(pairs);
        let files = self.patterns.iter().chain(&self.pairs);
        let told =
            Told::by_all(files.map(|path| look(path).map(|own| own.told).unwrap_or_default()));
        let mut taken = Vec::new();
        if let (None, Some(value)) = (self.wavelength, told.wavelength) {
            self.wavelength = Some(value);
            taken.push(format!("the wavelength, {value} Å, is from the data file"));
        }
        if let (None, Some(value)) = (self.qmax, told.qmax) {
            self.qmax = Some(value);
            taken.push(cut("Qmax", value));
        }
        for own in self.pairs.iter().filter_map(|path| Distances::of(path)) {
            taken.extend(own.falls().map(|(name, value)| cut(name, value)));
        }
        let own = &mut self.instrument;
        if let (None, Some(value)) = (own.radiation, told.radiation) {
            own.radiation = Some(value);
            let word = match value {
                Beam::Xray => "X-rays",
                Beam::Neutron => "neutrons",
                Beam::Electron => "electrons",
            };
            taken.push(format!("the radiation, {word}, is from the data file"));
        }
        if let (None, Some(value)) = (own.polarization, told.polarization) {
            own.polarization = Some(value);
            taken.push("the data file says that it is corrected for polarization".into());
        }
        if let (None, Some(value)) = (own.sampling, told.sampling) {
            own.sampling = Some(value);
            if let Sampling::Bins { bin_width } = value {
                taken.push(format!(
                    "the bin width, {bin_width:.5}°, is from the data file"
                ));
            }
        }
        taken
    }

    /// Takes the wavelength of the file of the instrument where neither a person nor the data gave
    /// one. What was taken, in words.
    pub fn propose(&mut self, given: &Given) -> Vec<String> {
        let mut taken = Vec::new();
        let Some(first) = given.wavelength else {
            return taken;
        };
        let own = *self.wavelength.get_or_insert_with(|| {
            taken.push(format!(
                "the wavelength, {first} Å, is from the file of the instrument"
            ));
            first
        });
        if let (None, Some(second)) = (self.second, given.second) {
            let text = format!("the second line, {} Å", second.wavelength);
            if own == first {
                self.second = given.second;
                taken.push(format!("{text}, is from the file of the instrument"));
            } else {
                taken.push(format!(
                    "{text}, is left out, as the wavelength is not that of its file"
                ));
            }
        }
        taken
    }

    /// A model without data.
    #[must_use]
    pub fn is_bare(&self) -> bool {
        self.patterns.is_empty() && self.pairs.is_empty() && !self.structures.is_empty()
    }

    /// Whether there are data and all of them are G(r), which knows no wavelength and no instrument
    /// but its radiation.
    #[must_use]
    pub fn is_pairs(&self) -> bool {
        self.patterns.is_empty() && !self.pairs.is_empty()
    }

    /// What has to be known first.
    #[must_use]
    pub fn needed(&self) -> Vec<&'static str> {
        if self.is_pairs() {
            let missing = [
                (self.structures.is_empty(), "a structure"),
                (self.instrument.radiation.is_none(), "radiation"),
            ];
            let missing = missing.into_iter().filter(|(missing, _)| *missing);
            return missing.map(|(_, what)| what).collect();
        }
        let none = self.patterns.is_empty() && self.structures.is_empty();
        let missing = self.instrument.missing().into_iter();
        let missing = missing.filter(|m| !(self.is_bare() && m.what == "sampling"));
        [
            (none, "data or a structure"),
            (self.wavelength.is_none(), "wavelength"),
        ]
        .into_iter()
        .filter_map(|(missing, what)| missing.then_some(what))
        .chain(missing.filter(|m| m.without.is_none()).map(|m| m.what))
        .collect()
    }

    /// The words of an input file (`.toml`) for this, with the scale and the background refined.
    /// Every path is as it was given. Refused while something is missing that has no good default.
    pub fn input(&self) -> Result<Value, String> {
        let instrument = &self.instrument;
        let needed = self.needed();
        if !needed.is_empty() {
            return Err(format!("missing: {}", needed.join(", ")));
        }

        let mut read = json!({ "radiation": instrument.radiation });
        match &self.second {
            None => read["wavelength"] = json!(self.wavelength),
            Some(second) => {
                read["line"] = json!([
                    { "wavelength": self.wavelength, "weight": 1.0 },
                    { "wavelength": second.wavelength, "weight": second.ratio },
                ]);
            }
        }
        read["resolution"] = json!(instrument.resolution);
        if instrument.radiation == Some(Beam::Xray) {
            read["polarization"] = json!(instrument.polarization);
        }
        read["axial"] = json!(instrument.axial);
        read["radius_mm"] = json!(instrument.radius_mm);
        let mu = self.mu_per_cm;
        let specimen = match instrument.geometry {
            None if mu.is_some() => return Err("absorption needs the geometry".into()),
            None => Value::Null,
            Some(geometry) => match geometry {
                Geometry::Plate => json!({ "plate": { "mu_per_cm": mu } }),
                Geometry::Capillary => {
                    let radius = instrument.capillary_radius_mm;
                    if mu.is_some() && radius.is_none() {
                        return Err("absorption needs the capillary radius".into());
                    }
                    let mu_r = mu.zip(radius).map(|(mu, radius)| mu * radius / 10.0);
                    let offset = instrument.radius_mm.is_some();
                    json!({ "capillary": { "mu_r": mu_r, "offset": offset } })
                }
            },
        };

        let mut taken = BTreeSet::new();
        let phases: Vec<Value> = (self.structures.iter())
            .map(|own| {
                let name = own.name.clone().unwrap_or_else(|| stem(&own.path));
                json!({ "name": named(&name, &mut taken), "cif": own.path })
            })
            .collect();
        let mut patterns = Vec::new();
        let mut starts = Vec::new();
        for path in &self.patterns {
            let fail = |error| format!("{}: {error}", path.display());
            let count = braggfit_io::frames(path).map_err(fail)?;
            let frame = self.frame.filter(|_| count > 1);
            let data = Loaded::read(path, frame).map_err(fail)?.pattern;
            if data.sigma.is_none() && self.weighting.is_none() {
                return Err(format!(
                    "{}: there is no σ in it: choose the weights",
                    path.display()
                ));
            }
            starts.push(match (instrument.widths, &instrument.resolution) {
                (None, None) => self.widths_in(&data),
                _ => None,
            });
            let weighting = self.weighting.filter(|_| data.sigma.is_none());
            patterns.push(json!({
                "data": {
                    "file": path,
                    "frame": frame,
                    "sampling": instrument.sampling,
                    "weighting": weighting,
                },
                "instrument": read,
                "specimen": specimen,
            }));
        }
        let mut falls = Vec::new();
        for path in &self.pairs {
            let data = Loaded::read(path, None);
            let data = data.map_err(|error| format!("{}: {error}", path.display()))?;
            let bare = data.pattern.sigma.is_none();
            falls.push(data.distances.unwrap_or_default());
            patterns.push(json!({
                "data": {
                    "file": path,
                    "min": self.distances[0],
                    "max": self.distances[1],
                    "weighting": bare.then_some(Weighting::Unit),
                    "pair_distribution": { "qmax": self.qmax },
                },
                "instrument": { "radiation": instrument.radiation },
            }));
        }
        let mut names = vec!["pattern".to_owned()];
        let mut input = match &mut patterns[..] {
            [] => json!({ "instrument": read, "specimen": specimen }),
            [alone] => alone.take(),
            several => {
                let files = self.patterns.iter().chain(&self.pairs);
                names = files.map(|path| named(&stem(path), &mut taken)).collect();
                for (name, pattern) in names.iter().zip(several) {
                    pattern["name"] = json!(name);
                }
                json!({ "pattern": patterns })
            }
        };
        input["phase"] = json!(phases);
        input["parameters"] = json!({});
        let is_pairs = self.is_pairs();
        if !is_pairs {
            input["parameters"]["*/background/*"] = json!({ "refine": true });
        }
        if !self.structures.is_empty() {
            input["parameters"]["*/scale"] = json!({ "refine": true });
        }
        let of_pairs = names.iter().rev().take(falls.len()).rev();
        for (own, told) in of_pairs.zip(&falls) {
            for (name, value) in told.falls() {
                input["parameters"][format!("{own}/{name}")] = json!(value);
            }
        }
        for (own, [w, x]) in names.iter().zip(starts).filter_map(|(n, s)| Some((n, s?))) {
            input["parameters"][format!("{own}/W")] = json!(w);
            input["parameters"][format!("{own}/X")] = json!(x);
        }
        for (name, value) in instrument.starts().filter(|_| !is_pairs) {
            input["parameters"][format!("*/{name}")] = json!(value);
        }
        Ok(input)
    }

    /// W and X of peaks as wide as those that stand out in the data; none if there are none. How
    /// they change with the angle is left to the refinement.
    fn widths_in(&self, data: &Pattern) -> Option<[f64; 2]> {
        let first = self.wavelength?;
        let second = self.second.iter();
        let second = second.map(|line| [line.wavelength / first, line.ratio]);
        let lines = match &self.second {
            None => Vec::new(),
            Some(_) => std::iter::once([1.0, 1.0]).chain(second).collect(),
        };
        let points = Points {
            places: &data.two_theta,
            counts: &data.intensity,
            errors: data.sigma.as_deref(),
        };
        let found =
            braggfit_index::find(&points, &Wavelengths(lines), &Search::default(), 0).ok()?;
        let clear = found.iter().filter(|peak| peak.fwhm_esd < 0.2 * peak.fwhm);
        let clear: Vec<_> = clear.collect();
        (!clear.is_empty()).then(|| typical(&clear))
    }

    /// What a person has to know about the refinement that this made.
    #[must_use]
    pub fn notes(&self) -> Vec<String> {
        let cut = (!self.pairs.is_empty() && self.qmax.is_none()).then(|| {
            "Qmax is not known: G(r) is calculated without the ripples of a cut-off".to_owned()
        });
        if self.is_pairs() {
            return cut.into_iter().collect();
        }
        let missing = self.instrument.missing().into_iter();
        let mut notes: Vec<String> = missing
            .filter_map(|m| {
                let without = m.without?;
                Some(format!("the {} is not known: {without}", m.what))
            })
            .collect();
        notes.extend(cut);
        if self.is_bare() {
            notes.push(
                "there are no data: the model can be changed and data simulated, but nothing \
                 refined or saved as a project"
                    .into(),
            );
        }
        if self.structures.is_empty() {
            notes.push(
                "there is no structure yet: the peaks of the data can be found and their cell \
                 searched"
                    .into(),
            );
        }
        if self.instrument.geometry.is_some() && self.mu_per_cm.is_none() {
            notes.push("no absorption coefficient was given: absorption is not corrected".into());
        }
        notes
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn known() -> Instrument {
        Instrument {
            name: "made up".into(),
            radiation: Some(Beam::Xray),
            geometry: Some(Geometry::Capillary),
            polarization: Some(Polarization::Fraction(0.9)),
            sampling: Some(Sampling::Bins { bin_width: 0.01 }),
            axial: Some([0.001, 0.002]),
            radius_mm: Some(700.0),
            capillary_radius_mm: Some(0.2),
            widths: Some(Widths::from([0.1, -0.1, 0.05, 0.01, 0.02])),
            zero: Some(0.01),
            resolution: Some(Resolution {
                file: "made-up.irf".into(),
                res: 1,
                bank: 0,
            }),
        }
    }

    #[test]
    fn a_monochromator_weakens_the_light_in_its_plane() {
        let square = |degrees: f64| degrees.to_radians().cos().powi(2);
        for (monochromator, mosaic) in [(26.6_f64, 1.0), (26.6, 0.0), (45.3, 0.3), (120.0, 0.5)] {
            let own = Monochromator {
                monochromator,
                mosaic,
            };
            let p = own.fraction().unwrap();
            let c = monochromator.to_radians().cos().abs();
            for angle in [0.0, 40.0, 90.0] {
                let light = |weak: f64| (1.0 + weak * square(angle)) / (1.0 + weak);
                let expected = mosaic * light(c * c) + (1.0 - mosaic) * light(c);
                assert!((p + (1.0 - p) * square(angle) - expected).abs() < 1e-14);
            }
        }
        let wrong = |monochromator, mosaic| {
            let own = Monochromator {
                monochromator,
                mosaic,
            };
            own.fraction().is_err()
        };
        assert!(wrong(0.0, 1.0) && wrong(180.0, 1.0) && wrong(26.6, -0.1));
        let read: Polarization = serde_json::from_str(r#"{ "monochromator": 90.0 }"#).unwrap();
        assert!((read.fraction().unwrap() - 1.0).abs() < 1e-12);
    }

    #[test]
    fn a_file_gives_back_what_is_known_and_what_is_not() {
        let corrected = Instrument {
            polarization: Some(Polarization::CORRECTED),
            sampling: Some(Sampling::Point),
            ..Instrument::default()
        };
        for own in [known(), corrected, Instrument::default()] {
            assert_eq!(
                serde_json::from_str::<Instrument>(&own.text()).unwrap(),
                own
            );
        }
        assert!(Instrument::default().text().contains("\"radiation\": null"));
        assert!(serde_json::from_str::<Instrument>("{ \"radius\": 1 }").is_err());
    }

    #[test]
    fn every_value_that_is_not_known_is_missing() {
        let what = |own: &Instrument| -> Vec<_> {
            own.missing().iter().map(|missing| missing.what).collect()
        };
        assert_eq!(what(&known()), [""; 0]);
        let all = [
            "radiation",
            "polarization",
            "sampling",
            "geometry",
            "axial divergence",
            "detector radius",
        ];
        assert_eq!(what(&Instrument::default()), all);
        let neutrons = Instrument {
            radiation: Some(Beam::Neutron),
            polarization: None,
            capillary_radius_mm: None,
            ..known()
        };
        assert_eq!(what(&neutrons), ["capillary radius"]);
    }

    #[test]
    fn what_has_no_good_default_is_refused_by_name() {
        assert_eq!(
            New::default().input().unwrap_err(),
            "missing: data or a structure, wavelength, radiation, polarization, sampling"
        );
        let bare = New {
            structures: vec![Structure::default()],
            ..New::default()
        };
        assert_eq!(
            bare.input().unwrap_err(),
            "missing: wavelength, radiation, polarization"
        );
    }

    #[test]
    fn names_are_valid_and_differ() {
        let mut taken = BTreeSet::new();
        let mut name = |wanted| named(wanted, &mut taken);
        assert_eq!(name("LaB6 (1)"), "LaB6__1_");
        assert_eq!(name("a"), "a");
        assert_eq!(name("a"), "a_2");
        assert_eq!(name("a_2"), "a_2_2");
        assert_eq!(name("pattern"), "pattern_1");
    }
}
