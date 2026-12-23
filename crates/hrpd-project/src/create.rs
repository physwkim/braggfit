//! A new refinement from data, structures and the values of an instrument.

use std::collections::BTreeSet;
use std::path::{Path, PathBuf};

use hrpd_engine::Weighting;
use hrpd_io::{Azint, Loaded};
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};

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
}

impl Polarization {
    pub const CORRECTED: Self = Self::Applied(Applied::Corrected);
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

    /// The text of a file. What is not known is there as `null`.
    #[must_use]
    pub fn text(&self) -> String {
        let mut text = serde_json::to_string_pretty(self).expect("plain values");
        text.push('\n');
        text
    }

    #[must_use]
    pub fn missing(&self) -> Vec<Missing> {
        let polarized = self.radiation != Some(Beam::Neutron) && self.polarization.is_none();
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
    /// Several are refined together.
    pub patterns: Vec<PathBuf>,
    /// Of the patterns with more than one, from 1.
    pub frame: Option<usize>,
    pub structures: Vec<Structure>,
    pub instrument: Instrument,
    pub wavelength: Option<f64>,
    /// Of the patterns that have no σ.
    pub weighting: Option<Weighting>,
    /// Of the packed powder.
    pub mu_per_cm: Option<f64>,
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
    pub told: Told,
}

/// The first frame of `path`.
pub fn look(path: &Path) -> Result<Data, String> {
    let read = Loaded::read(path, Some(1)).map_err(|error| error.to_string())?;
    let (data, azint) = (read.pattern, read.azint);
    let end = |angle: Option<&f64>| *angle.expect("a pattern has points");
    Ok(Data {
        points: data.two_theta.len(),
        from: end(data.two_theta.first()),
        to: end(data.two_theta.last()),
        has_sigma: data.sigma.is_some(),
        frames: azint.as_ref().map_or(1, |azint| azint.frames),
        told: azint.as_ref().map(Told::of).unwrap_or_default(),
    })
}

/// What files of data themselves say of the experiment; those of text say nothing.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Told {
    pub wavelength: Option<f64>,
    pub radiation: Option<Beam>,
    pub polarization: Option<Polarization>,
    pub sampling: Option<Sampling>,
}

impl Told {
    fn of(azint: &Azint) -> Self {
        let radiation = azint.probe.as_deref().and_then(|probe| match probe {
            "x-ray" => Some(Beam::Xray),
            "neutron" => Some(Beam::Neutron),
            _ => None,
        });
        let corrected = azint.polarization_applied == Some(true);
        Self {
            wavelength: azint.wavelength,
            radiation,
            polarization: (corrected && radiation != Some(Beam::Neutron))
                .then_some(Polarization::CORRECTED),
            sampling: azint
                .bin_width
                .map(|bin_width| Sampling::Bins { bin_width }),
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
        };
        files.into_iter().reduce(both).unwrap_or_default()
    }
}

impl New {
    /// Takes what nobody gave from the files of data. What was taken, in words.
    pub fn fill(&mut self) -> Vec<String> {
        let files = self.patterns.iter();
        let told =
            Told::by_all(files.map(|path| look(path).map(|own| own.told).unwrap_or_default()));
        let mut taken = Vec::new();
        if let (None, Some(value)) = (self.wavelength, told.wavelength) {
            self.wavelength = Some(value);
            taken.push(format!("the wavelength, {value} Å, is from the data file"));
        }
        let own = &mut self.instrument;
        if let (None, Some(value)) = (own.radiation, told.radiation) {
            own.radiation = Some(value);
            let word = match value {
                Beam::Xray => "X-rays",
                Beam::Neutron => "neutrons",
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

    /// What has to be known first.
    #[must_use]
    pub fn needed(&self) -> Vec<&'static str> {
        let missing = self.instrument.missing().into_iter();
        [
            (self.patterns.is_empty(), "data"),
            (self.structures.is_empty(), "structure"),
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

        let mut read = json!({
            "wavelength": self.wavelength,
            "radiation": instrument.radiation,
        });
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
        for path in &self.patterns {
            let fail = |error| format!("{}: {error}", path.display());
            let count = hrpd_io::frames(path).map_err(fail)?;
            let frame = self.frame.filter(|_| count > 1);
            let data = Loaded::read(path, frame).map_err(fail)?.pattern;
            if data.sigma.is_none() && self.weighting.is_none() {
                return Err(format!(
                    "{}: there is no σ in it: choose the weights",
                    path.display()
                ));
            }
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
        let mut input = match &mut patterns[..] {
            [alone] => alone.take(),
            several => {
                for (path, pattern) in self.patterns.iter().zip(several) {
                    pattern["name"] = json!(named(&stem(path), &mut taken));
                }
                json!({ "pattern": patterns })
            }
        };
        input["phase"] = json!(phases);
        input["parameters"] = json!({
            "*/scale": { "refine": true },
            "*/background/*": { "refine": true },
        });
        Ok(input)
    }

    /// What a person has to know about the refinement that this made.
    #[must_use]
    pub fn notes(&self) -> Vec<String> {
        let missing = self.instrument.missing().into_iter();
        let mut notes: Vec<String> = missing
            .filter_map(|m| {
                let without = m.without?;
                Some(format!("the {} is not known: {without}", m.what))
            })
            .collect();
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
        }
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
            "missing: data, structure, wavelength, radiation, polarization, sampling"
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
