//! A Fourier map of coefficients in a file, or the map in a file, whatever made them.

use std::path::{Path, PathBuf};

use braggfit_engine::{Amplitude, Coefficients, Density, Synthesis};
use braggfit_io::{Coefficient, USUAL_COLUMNS, Volume};

use crate::Snapshot;

#[derive(Clone, Debug, PartialEq)]
pub struct Given {
    /// With one of the endings of [`Volume`] it is a map.
    pub path: PathBuf,
    /// What the values of a line are; `h k l A B` if left out.
    pub columns: Option<String>,
    /// F(000)
    pub whole: f64,
    /// What F(000) and all coefficients, or the values of a map, are times.
    pub scale: f64,
}

impl Given {
    #[must_use]
    pub fn of(path: PathBuf) -> Self {
        Self {
            path,
            columns: None,
            whole: 0.0,
            scale: 1.0,
        }
    }

    /// In the cell and the group of `phase`.
    pub fn density(
        &self,
        snapshot: &Snapshot,
        phase: &str,
        wanted: Synthesis,
    ) -> Result<Density, String> {
        let told = |why: String| format!("{}: {why}", self.path.display());
        if !self.scale.is_finite() || self.scale == 0.0 {
            return Err("the scale of the coefficients is a number other than 0".into());
        }
        let (experiment, params) = (&*snapshot.experiment, &snapshot.params);
        let found = if let Some(ending) = self.map_ending() {
            let map = self.map(&ending).map_err(told)?;
            braggfit_engine::read_density(experiment, params, phase, &map, &wanted)
        } else {
            let given = self.coefficients(&self.path, wanted).map_err(told)?;
            braggfit_engine::given_density(experiment, params, phase, &given, &wanted)
        };
        found.map_err(|error| told(error.to_string()))
    }

    fn map_ending(&self) -> Option<String> {
        let ending = self.path.extension()?.to_str()?.to_ascii_lowercase();
        Volume::ENDINGS.contains(&ending.as_str()).then_some(ending)
    }

    fn map(&self, ending: &str) -> Result<Volume, String> {
        if self.columns.is_some() || self.whole != 0.0 {
            return Err("a map has neither columns nor an F(000) of its own".into());
        }
        let bytes = std::fs::read(&self.path).map_err(|error| error.to_string())?;
        let mut map = Volume::read(ending, &bytes)?;
        for value in &mut map.values {
            *value = (f64::from(*value) * self.scale) as f32;
        }
        Ok(map)
    }

    fn coefficients(&self, path: &Path, wanted: Synthesis) -> Result<Coefficients, String> {
        let text = braggfit_io::text(path).map_err(|error| error.to_string())?;
        let columns = self.columns.as_deref().unwrap_or(USUAL_COLUMNS);
        let list = Coefficient::list(&text, columns)?.into_iter().map(|own| {
            Ok(Amplitude {
                hkl: own.hkl,
                factor: factor(&own, wanted)?.map(|part| part * self.scale),
                esd: own.sigma.map(|esd| esd * self.scale.abs()),
            })
        });
        Ok(Coefficients {
            list: list.collect::<Result<_, String>>()?,
            whole: self.whole * self.scale,
        })
    }
}

/// A + iB as it is, or the amplitudes that the kind of map takes, with the phase.
fn factor(own: &Coefficient, wanted: Synthesis) -> Result<[f64; 2], String> {
    if let (Some(parts), None, None, None) = (own.parts, own.observed, own.calculated, own.phase) {
        return Ok(parts);
    }
    let angle = match (own.phase, own.parts) {
        (Some(phase), _) => phase.to_radians(),
        (None, Some([a, b])) => b.atan2(a),
        (None, None) => return Err("a column phase, or A and B, is needed for the phases".into()),
    };
    let calculated = own.calculated.or(own.parts.map(|[a, b]| a.hypot(b)));
    let mut size = 0.0;
    for (weight, value, name) in [
        (wanted.kind.weights()[0], own.observed, "Fo"),
        (wanted.kind.weights()[1], calculated, "Fc"),
    ] {
        if weight != 0.0 {
            size += weight
                * value.ok_or_else(|| {
                    format!("a {} map needs the column {name}", wanted.kind.name())
                })?;
        }
    }
    Ok([size * angle.cos(), size * angle.sin()])
}
