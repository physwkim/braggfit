//! The TOML project file.

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};
use std::sync::Arc;

use hrpd_engine::{
    Anomalous, Capillary, EngineError, Formula, Line, March, Phase, Plate, Radiation, Roughness,
    Sampling, Setup, State, Term, TextureAxis, Weighting,
};
use hrpd_io::Pattern;
use hrpd_project::{Command, Project};
use serde::Deserialize;

pub type Error = Box<dyn std::error::Error>;

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Input {
    data: Data,
    instrument: Instrument,
    specimen: Option<Specimen>,
    #[serde(default)]
    model: Model,
    #[serde(rename = "phase")]
    phases: Vec<PhaseFile>,
    /// By name or pattern; see [`Input::entry`].
    #[serde(default)]
    parameters: BTreeMap<String, Entry>,
    #[serde(default, rename = "stage")]
    pub stages: Vec<Stage>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Data {
    file: PathBuf,
    sampling: SamplingEntry,
    min: Option<f64>,
    max: Option<f64>,
    weighting: Option<String>,
}

/// `"point"` for a step scan, `{ bin_width = … }` (degrees) for a histogram.
#[derive(Deserialize)]
#[serde(rename_all = "snake_case")]
enum SamplingEntry {
    Point,
    #[serde(untagged)]
    Bins(Bins),
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Bins {
    bin_width: f64,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Instrument {
    /// A single sharp line; exclusive with `lines`.
    wavelength: Option<f64>,
    #[serde(default, rename = "line")]
    lines: Vec<LineEntry>,
    #[serde(default)]
    radiation: RadiationEntry,
    /// For X-rays alone, which need it.
    polarization: Option<Polarization>,
    axial: Option<[f64; 2]>,
    radius_mm: Option<f64>,
}

#[derive(Deserialize)]
#[serde(rename_all = "snake_case", deny_unknown_fields)]
enum Specimen {
    /// At right angles to a parallel beam and wholly in it.
    Capillary {
        /// Adds `pattern/muR`.
        mu_r: Option<f64>,
    },
    /// In symmetric reflection.
    Plate {
        /// Of the packed powder; adds `pattern/mu`.
        mu_per_cm: Option<f64>,
        /// Adds `pattern/thickness`; opaque without it.
        thickness_mm: Option<f64>,
        /// p and q of Suortti's model.
        roughness: Option<[f64; 2]>,
    },
}

impl Specimen {
    fn texture_axis(&self) -> TextureAxis {
        match self {
            Self::Capillary { .. } => TextureAxis::Spindle,
            Self::Plate { .. } => TextureAxis::ScatteringVector,
        }
    }

    fn terms(&self, radius_mm: Option<f64>) -> Result<Vec<Arc<dyn Term>>, Error> {
        let mut terms: Vec<Arc<dyn Term>> = Vec::new();
        match *self {
            Self::Capillary { mu_r } => {
                if let Some(mu_r) = mu_r {
                    terms.push(Arc::new(Capillary::new(mu_r)));
                }
            }
            Self::Plate {
                mu_per_cm,
                thickness_mm,
                roughness,
            } => {
                match (mu_per_cm, thickness_mm) {
                    (Some(mu), _) => {
                        terms.push(Arc::new(Plate::new(mu, thickness_mm, radius_mm)?));
                    }
                    (None, Some(_)) => {
                        return Err("the thickness of the plate needs its mu_per_cm".into());
                    }
                    (None, None) => {}
                }
                if let Some([p, q]) = roughness {
                    terms.push(Arc::new(Roughness { p, q }));
                }
            }
        }
        Ok(terms)
    }
}

#[derive(Clone, Copy, Default, Deserialize, PartialEq)]
#[serde(rename_all = "lowercase")]
enum RadiationEntry {
    #[default]
    Xray,
    Neutron,
}

/// Either the fraction p of the factor p + (1 − p)cos²2θ, or `"corrected"` for data
/// whose polarisation was already removed in reduction.
#[derive(Deserialize)]
#[serde(untagged)]
enum Polarization {
    Fraction(f64),
    Applied(Applied),
}

#[derive(Deserialize)]
#[serde(rename_all = "lowercase")]
enum Applied {
    Corrected,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct LineEntry {
    wavelength: f64,
    weight: f64,
    #[serde(default)]
    width: f64,
}

impl Instrument {
    fn radiation(&self) -> Result<Radiation, Error> {
        match (self.radiation, &self.polarization) {
            (RadiationEntry::Xray, Some(polarization)) => Ok(Radiation::XRay {
                // p = 1 leaves the Lorentz factor alone.
                polarization: match *polarization {
                    Polarization::Fraction(p) => p,
                    Polarization::Applied(Applied::Corrected) => 1.0,
                },
            }),
            (RadiationEntry::Xray, None) => Err("an X-ray instrument needs a polarization".into()),
            (RadiationEntry::Neutron, None) => Ok(Radiation::Neutron),
            (RadiationEntry::Neutron, Some(_)) => {
                Err("polarization is for X-rays, not for neutrons".into())
            }
        }
    }

    fn lines(&self) -> Result<Vec<Line>, Error> {
        let positive = |v: f64| v.is_finite() && v > 0.0;
        match (self.wavelength, self.lines.as_slice()) {
            (Some(wavelength), []) if positive(wavelength) => Ok(vec![Line::sharp(wavelength)]),
            (None, [_, ..]) => self
                .lines
                .iter()
                .map(|l| {
                    if !positive(l.wavelength)
                        || !positive(l.weight)
                        || !(l.width == 0.0 || positive(l.width))
                    {
                        return Err("an instrument.line needs a positive wavelength and weight and a non-negative width".into());
                    }
                    Ok(Line {
                        wavelength: l.wavelength,
                        weight: l.weight,
                        width: l.width,
                    })
                })
                .collect(),
            _ => Err("instrument needs a positive wavelength or one or more lines, not both".into()),
        }
    }
}

#[derive(Deserialize)]
#[serde(default, deny_unknown_fields)]
struct Model {
    background_terms: usize,
    max_iterations: usize,
}

impl Default for Model {
    fn default() -> Self {
        Self {
            background_terms: 6,
            max_iterations: 100,
        }
    }
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct PhaseFile {
    name: String,
    cif: PathBuf,
    /// For X-rays.
    anomalous: Option<AnomalousEntry>,
    /// For neutrons: coherent scattering lengths (fm) by atom, `{ Li1 = -2.22 }`, in place of
    /// those of the built-in table.
    lengths: Option<BTreeMap<String, f64>>,
    march: Option<MarchEntry>,
    /// Parameters U, V, W, X, Y of this phase besides those of the pattern.
    #[serde(default)]
    own_widths: bool,
    /// Atoms with an anisotropic displacement, `*` for any text; left out, those the CIF gives
    /// a tensor for.
    anisotropic: Option<Vec<String>>,
    /// Diameter, for the weight fractions; in every phase or in none.
    particle_um: Option<f64>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct MarchEntry {
    /// Miller indices of the planes whose normals gather at the texture axis if r < 1.
    direction: [i32; 3],
    r: f64,
}

/// `"table"`, `"none"`, or a table by atom: `{ Pb1 = [f′, f″] }` holds for every emission line,
/// `{ Pb1 = [[f′, f″], …] }` has one pair per line. Atoms left out come from the built-in table.
#[derive(Deserialize)]
#[serde(untagged)]
enum AnomalousEntry {
    Named(AnomalousSource),
    Sites(BTreeMap<String, Pairs>),
}

#[derive(Deserialize)]
#[serde(rename_all = "lowercase")]
enum AnomalousSource {
    Table,
    None,
}

#[derive(Deserialize)]
#[serde(untagged)]
enum Pairs {
    Every([f64; 2]),
    ByLine(Vec<[f64; 2]>),
}

impl PhaseFile {
    fn read(&self, directory: &Path) -> Result<Phase, EngineError> {
        let mut phase = Phase::from_cif(&self.name, &directory.join(&self.cif))?;
        phase.anomalous = match &self.anomalous {
            None | Some(AnomalousEntry::Named(AnomalousSource::None)) => Anomalous::default(),
            Some(AnomalousEntry::Named(AnomalousSource::Table)) => Anomalous {
                table: true,
                sites: BTreeMap::new(),
            },
            Some(AnomalousEntry::Sites(sites)) => Anomalous {
                table: true,
                sites: (sites.iter())
                    .map(|(label, pairs)| {
                        let pairs = match pairs {
                            Pairs::Every(pair) => vec![*pair],
                            Pairs::ByLine(pairs) => pairs.clone(),
                        };
                        (label.clone(), pairs)
                    })
                    .collect(),
            },
        };
        phase.lengths = self.lengths.clone().unwrap_or_default();
        phase.own_widths = self.own_widths;
        phase.particle_um = self.particle_um;
        if let Some(patterns) = &self.anisotropic {
            let sites = phase.sites();
            for pattern in patterns {
                if !sites.iter().any(|site| matches(pattern, &site.label)) {
                    return Err(EngineError::Unsupported(format!(
                        "{}: no atom matches {pattern}",
                        self.name
                    )));
                }
            }
            phase.set_anisotropic(|label| patterns.iter().any(|p| matches(p, label)))?;
        }
        Ok(phase)
    }
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Entry {
    value: Option<f64>,
    #[serde(default)]
    refine: bool,
    min: Option<f64>,
    max: Option<f64>,
    tie: Option<String>,
    factor: Option<f64>,
    offset: Option<f64>,
}

/// Parameters freed in addition to those of earlier stages.
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Stage {
    free: Vec<String>,
}

fn missing(setup: &Setup, pattern: &str) -> Error {
    match pattern.contains('*') {
        true => format!("no parameter matches {pattern}").into(),
        false => hrpd_engine::explain(setup, EngineError::UnknownParameter(pattern.into())).into(),
    }
}

/// `*` in a pattern stands for any text.
fn matches(pattern: &str, name: &str) -> bool {
    let Some((prefix, rest)) = pattern.split_once('*') else {
        return pattern == name;
    };
    name.strip_prefix(prefix).is_some_and(|tail| {
        (0..=tail.len())
            .filter(|&i| tail.is_char_boundary(i))
            .any(|i| matches(rest, &tail[i..]))
    })
}

impl Input {
    pub fn read(path: &Path) -> Result<Self, Error> {
        let text = std::fs::read_to_string(path)
            .map_err(|error| format!("{}: {error}", path.display()))?;
        Ok(toml::from_str(&text)?)
    }

    pub fn project(&self, directory: &Path) -> Result<Project, Error> {
        let mut data = Pattern::read(&directory.join(&self.data.file))?;
        if self.data.min.is_some() || self.data.max.is_some() {
            data = data.window(
                self.data.min.unwrap_or(f64::NEG_INFINITY),
                self.data.max.unwrap_or(f64::INFINITY),
            );
        }
        let phases = self
            .phases
            .iter()
            .map(|p| p.read(directory))
            .collect::<Result<Vec<_>, _>>()?;
        let mut terms = Vec::new();
        if let Some(specimen) = &self.specimen {
            terms.extend(specimen.terms(self.instrument.radius_mm)?);
        }
        for (index, (entry, phase)) in self.phases.iter().zip(&phases).enumerate() {
            if let Some(MarchEntry { direction, r }) = entry.march {
                let Some(specimen) = &self.specimen else {
                    return Err(format!(
                        "{}: march needs [specimen.capillary] or [specimen.plate]",
                        phase.name
                    )
                    .into());
                };
                let axis = specimen.texture_axis();
                terms.push(Arc::new(March::new(index, phase, direction, axis, r)?));
            }
        }
        let instrument = &self.instrument;
        for phase in &self.phases {
            let (field, meant) = match instrument.radiation {
                RadiationEntry::Xray if phase.lengths.is_some() => ("lengths", "neutrons"),
                RadiationEntry::Neutron if phase.anomalous.is_some() => ("anomalous", "X-rays"),
                _ => continue,
            };
            return Err(format!("{}: {field} is for {meant}", phase.name).into());
        }
        let mut project = Project::new(Setup {
            data,
            sampling: match self.data.sampling {
                SamplingEntry::Point => Sampling::Point,
                SamplingEntry::Bins(Bins { bin_width: width }) => Sampling::Bins { width },
            },
            weighting: None,
            lines: instrument.lines()?,
            radiation: instrument.radiation()?,
            axial: instrument.axial,
            radius_mm: instrument.radius_mm,
            phases,
            background_terms: self.model.background_terms,
            max_iterations: self.model.max_iterations,
            terms,
        })?;
        if let Some(weighting) = &self.data.weighting {
            let weighting = match weighting.as_str() {
                "sqrt" => Weighting::Sqrt,
                "unit" => Weighting::Unit,
                other => return Err(format!("weighting is sqrt or unit, not {other}").into()),
            };
            project.apply(Command::SetWeighting(weighting))?;
        }
        let snapshot = project.snapshot();
        for pattern in self.parameters.keys() {
            if !snapshot.params.keys().any(|name| matches(pattern, name)) {
                return Err(missing(&snapshot.setup, pattern));
            }
        }
        for name in snapshot.params.keys() {
            let Some(entry) = self.entry(name)? else {
                continue;
            };
            if let Some(value) = entry.value {
                project.apply(Command::Set {
                    name: name.clone(),
                    value,
                })?;
            }
            let state = if let Some(formula) = &entry.tie {
                if entry.refine || entry.min.is_some() || entry.max.is_some() {
                    return Err(format!("{name}: a tied parameter has no refine or bounds").into());
                }
                State::Tied(
                    Formula::parse(formula)?
                        .linear(entry.factor.unwrap_or(1.0), entry.offset.unwrap_or(0.0)),
                )
            } else if entry.refine {
                State::Free {
                    min: entry.min,
                    max: entry.max,
                }
            } else {
                State::Fixed
            };
            project.apply(Command::SetState {
                name: name.clone(),
                state,
            })?;
        }
        Ok(project)
    }

    /// The entry of a parameter: under its own name, else under the matching pattern with the
    /// most text besides `*`.
    fn entry(&self, name: &str) -> Result<Option<&Entry>, Error> {
        if let Some(entry) = self.parameters.get(name) {
            return Ok(Some(entry));
        }
        let length = |pattern: &str| pattern.chars().filter(|c| *c != '*').count();
        let mut found: Vec<_> = (self.parameters.iter())
            .filter(|(pattern, _)| matches(pattern, name))
            .collect();
        found.sort_by_key(|(pattern, _)| std::cmp::Reverse(length(pattern)));
        if let [(a, _), (b, _), ..] = found[..]
            && length(a) == length(b)
        {
            return Err(format!("{a} and {b} both match {name}: give it its own entry").into());
        }
        Ok(found.first().map(|(_, entry)| *entry))
    }

    pub fn free_stage(&self, project: &mut Project, stage: &Stage) -> Result<(), Error> {
        for pattern in &stage.free {
            let snapshot = project.snapshot();
            let names: Vec<&String> = snapshot
                .params
                .keys()
                .filter(|name| matches(pattern, name))
                .collect();
            if names.is_empty() {
                return Err(missing(&snapshot.setup, pattern));
            }
            for name in names {
                let entry = self.entry(name)?;
                if entry.is_some_and(|e| e.tie.is_some()) {
                    continue;
                }
                project.apply(Command::SetState {
                    name: name.clone(),
                    state: State::Free {
                        min: entry.and_then(|e| e.min),
                        max: entry.and_then(|e| e.max),
                    },
                })?;
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn project(parameters: &str) -> Result<Project, Error> {
        let directory = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
        let text = std::fs::read_to_string(directory.join("tiny.toml"))?;
        let input: Input = toml::from_str(&format!("{text}\n{parameters}"))?;
        let mut project = input.project(&directory)?;
        for stage in &input.stages {
            input.free_stage(&mut project, stage)?;
        }
        Ok(project)
    }

    #[test]
    fn an_exact_name_goes_before_a_pattern_and_a_long_pattern_before_a_short_one() {
        let project = project(
            r#"
            [[stage]]
            free = ["g/*/uiso", "g/*/x"]
            [parameters]
            "g/*" = { refine = true }
            "g/*/uiso" = { value = 0.02, min = 0.0, max = 0.05 }
            "g/S1/uiso" = { tie = "2 * {g/Pb1/uiso}", offset = 0.001 }
            "g/Pb1/occ" = { value = 0.9 }
            "#,
        )
        .unwrap();
        let params = &project.snapshot().params;
        let free = |min, max| State::Free { min, max };
        assert_eq!(params["g/Pb1/x"].state, free(None, None));
        assert_eq!(params["g/Pb1/occ"].state, State::Fixed);
        assert_eq!(params["g/Pb1/occ"].value, 0.9);
        assert_eq!(params["g/Pb1/uiso"].value, 0.02);
        assert_eq!(params["g/Pb1/uiso"].state, free(Some(0.0), Some(0.05)));
        let formula = Formula::parse("2 * {g/Pb1/uiso}").unwrap();
        assert_eq!(
            params["g/S1/uiso"].state,
            State::Tied(formula.linear(1.0, 0.001))
        );
        assert_eq!(params["pattern/zero"].state, State::Fixed);
    }

    #[test]
    fn bad_entries_are_named() {
        for (entries, message) in [
            (r#""g/q*" = {}"#, "no parameter matches g/q*"),
            (r#""g/q" = {}"#, "unknown parameter g/q"),
            (r#""g/beta" = {}"#, "g/beta is fixed at 90 by symmetry"),
            (
                "\"g/*/x\" = {}\n\"g/S1/*\" = {}\n\"g/Pb*\" = {}",
                "g/*/x and g/Pb* both match g/Pb1/x",
            ),
            (
                r#""g/a" = { tie = "g/b", min = 1.0 }"#,
                "g/a: a tied parameter has no refine or bounds",
            ),
            (r#""g/a" = { tie = "2 * {g/b" }"#, "cannot read"),
            (r#""g/*/x" = { tie = "g/Pb1/x" }"#, "ties form a cycle"),
        ] {
            let Err(error) = project(&format!("[parameters]\n{entries}")) else {
                panic!("{entries} is accepted");
            };
            assert!(error.to_string().starts_with(message), "{error}");
        }
    }

    #[test]
    fn anomalous_scattering_from_the_table_and_by_atom() {
        let anomalous = |entry: &str| {
            let project = project(&format!("anomalous = {entry}"))?;
            Ok::<_, Error>(project.snapshot().setup.phases[0].anomalous.clone())
        };
        let table = anomalous("\"table\"").unwrap();
        assert!(table.table && table.sites.is_empty());
        assert_eq!(anomalous("\"none\"").unwrap(), Anomalous::default());
        let mixed = anomalous("{ Pb1 = [-4.0, 8.5] }").unwrap();
        assert!(mixed.table);
        assert_eq!(mixed.sites["Pb1"], [[-4.0, 8.5]]);
        for (entry, message) in [
            ("{ Pb7 = [-4.0, 8.5] }", "f′ and f″ are given for g/Pb7"),
            ("{ Pb1 = [[1.0, 2.0], [1.0, 2.0]] }", "g/Pb1 has 2 pairs"),
            ("{ Pb1 = [1.0, -2.0] }", "g/Pb1 needs a finite"),
        ] {
            let error = anomalous(entry).unwrap_err().to_string();
            assert!(error.starts_with(message), "{error}");
        }
    }

    #[test]
    fn neutrons_take_lengths_and_no_polarization() {
        let directory = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
        let text = std::fs::read_to_string(directory.join("tiny.toml")).unwrap();
        let polarization = text
            .lines()
            .find(|l| l.starts_with("polarization"))
            .unwrap();
        let project = |instrument: &str, phase: &str| -> Result<Project, Error> {
            let text = text.replace(polarization, instrument);
            toml::from_str::<Input>(&format!("{text}\n{phase}"))?.project(&directory)
        };
        let neutron = "radiation = \"neutron\"";
        let given = project(neutron, "lengths = { Pb1 = 9.5 }").unwrap();
        let setup = &given.snapshot().setup;
        assert_eq!(setup.radiation, Radiation::Neutron);
        assert_eq!(setup.phases[0].lengths["Pb1"], 9.5);
        for (instrument, phase, message) in [
            ("", "", "an X-ray instrument needs a polarization"),
            (
                polarization,
                "lengths = { Pb1 = 9.5 }",
                "g: lengths is for neutrons",
            ),
            (
                neutron,
                "anomalous = \"table\"",
                "g: anomalous is for X-rays",
            ),
            (
                &format!("{neutron}\n{polarization}"),
                "",
                "polarization is for X-rays",
            ),
        ] {
            let error = project(instrument, phase).unwrap_err().to_string();
            assert!(error.starts_with(message), "{error}");
        }
    }

    #[test]
    fn a_capillary_has_a_parameter_when_its_absorption_is_given() {
        let value = |specimen: &str| {
            let project = project(specimen).unwrap();
            (project.snapshot().params.get("pattern/muR")).map(|p| (p.value, p.state.clone()))
        };
        assert_eq!(value(""), None);
        assert_eq!(value("[specimen.capillary]"), None);
        let given = value("[specimen.capillary]\nmu_r = 0.7");
        assert_eq!(given, Some((0.7, State::Fixed)));
        assert!(project("[specimen.capillary]\nmuR = 0.7").is_err());
    }

    #[test]
    fn march_needs_a_geometry() {
        let march = "march = { direction = [0, 0, 1], r = 0.8 }";
        for specimen in ["capillary", "plate"] {
            let project = project(&format!("{march}\n[specimen.{specimen}]")).unwrap();
            assert_eq!(project.snapshot().params["g/march"].value, 0.8);
        }
        let error = project(march).unwrap_err().to_string();
        assert!(error.starts_with("g: march needs [specimen"), "{error}");
    }

    #[test]
    fn a_plate_absorbs_when_that_has_an_effect() {
        let names = |specimen: &str| -> Result<Vec<String>, Error> {
            let project = project(&format!("[specimen.plate]\n{specimen}"))?;
            let params = project.snapshot().params.clone();
            Ok((params.into_keys())
                .filter(|n| {
                    ["pattern/mu", "pattern/roughness", "pattern/thickness"]
                        .iter()
                        .any(|start| n.starts_with(start))
                })
                .collect())
        };
        assert!(names("").unwrap().is_empty());
        assert_eq!(
            names("mu_per_cm = 50.0\nthickness_mm = 0.2").unwrap(),
            ["pattern/mu", "pattern/thickness"]
        );
        assert_eq!(
            names("roughness = [0.4, 0.1]").unwrap(),
            ["pattern/roughness_p", "pattern/roughness_q"]
        );
        assert!(names("mu_per_cm = 50.0").is_err());
        assert!(names("thickness_mm = 0.2").is_err());
    }
}
