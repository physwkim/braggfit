//! The TOML project file.

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

use hrpd_engine::{Line, Phase, Sampling, Setup, State, Weighting};
use hrpd_io::Pattern;
use hrpd_project::{Command, Project};
use serde::Deserialize;

pub type Error = Box<dyn std::error::Error>;

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Input {
    data: Data,
    instrument: Instrument,
    #[serde(default)]
    model: Model,
    #[serde(rename = "phase")]
    phases: Vec<PhaseFile>,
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
    polarization: Polarization,
    axial: Option<[f64; 2]>,
    radius_mm: Option<f64>,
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

/// Parameters freed in addition to those of earlier stages; `prefix/*` matches a group.
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Stage {
    free: Vec<String>,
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
            .map(|p| Phase::from_cif(&p.name, &directory.join(&p.cif)))
            .collect::<Result<_, _>>()?;
        let instrument = &self.instrument;
        let mut project = Project::new(Setup {
            data,
            sampling: match self.data.sampling {
                SamplingEntry::Point => Sampling::Point,
                SamplingEntry::Bins(Bins { bin_width: width }) => Sampling::Bins { width },
            },
            weighting: None,
            lines: instrument.lines()?,
            // p = 1 leaves the Lorentz factor alone.
            polarization: match instrument.polarization {
                Polarization::Fraction(p) => p,
                Polarization::Applied(Applied::Corrected) => 1.0,
            },
            axial: instrument.axial,
            radius_mm: instrument.radius_mm,
            phases,
            background_terms: self.model.background_terms,
            max_iterations: self.model.max_iterations,
        })?;
        if let Some(weighting) = &self.data.weighting {
            let weighting = match weighting.as_str() {
                "sqrt" => Weighting::Sqrt,
                "unit" => Weighting::Unit,
                other => return Err(format!("weighting is sqrt or unit, not {other}").into()),
            };
            project.apply(Command::SetWeighting(weighting))?;
        }
        for (name, entry) in &self.parameters {
            if let Some(value) = entry.value {
                project.apply(Command::Set {
                    name: name.clone(),
                    value,
                })?;
            }
            let state = if let Some(source) = &entry.tie {
                if entry.refine || entry.min.is_some() || entry.max.is_some() {
                    return Err(format!("{name}: a tied parameter has no refine or bounds").into());
                }
                State::Tied {
                    source: source.clone(),
                    factor: entry.factor.unwrap_or(1.0),
                    offset: entry.offset.unwrap_or(0.0),
                }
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

    pub fn free_stage(&self, project: &mut Project, stage: &Stage) -> Result<(), Error> {
        for pattern in &stage.free {
            let snapshot = project.snapshot();
            let names: Vec<&String> = snapshot
                .params
                .keys()
                .filter(|name| match pattern.strip_suffix('*') {
                    Some(prefix) => name.starts_with(prefix),
                    None => *name == pattern,
                })
                .collect();
            if names.is_empty() {
                return Err(format!("no parameter matches {pattern}").into());
            }
            for name in names {
                let entry = self.parameters.get(name);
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
