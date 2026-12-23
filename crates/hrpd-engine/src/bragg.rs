//! What a pattern says about the intensity of every reflection of a structure model.

use crate::experiment::{Patterns, Reflections, Stack};
use crate::known::resolve;
use crate::model::Params;
use crate::pattern::Extracted;
use crate::{EngineError, unsupported};

/// The intensities of one pattern, by its reference line.
#[derive(Clone, Debug, PartialEq)]
pub struct Observed {
    /// Phase by phase in the order of the pattern; empty for a list of integrated intensities,
    /// whose data are observed intensities themselves.
    pub reflections: Vec<Reflection>,
    /// By phase: Σ|Io − Ic| / ΣIo on integrated intensities, each as far as it was measured.
    /// `None` where nothing was observed.
    pub bragg: Vec<(String, Option<f64>)>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Reflection {
    pub phase: String,
    /// Whole numbers but for a satellite.
    pub hkl: [f64; 3],
    pub multiplicity: usize,
    pub d: f64,
    /// On the axis of the pattern.
    pub position: f64,
    /// The area of the reference line. With several wavelengths the others follow it by their
    /// weights and corrections, not by an anomalous scattering of their own.
    pub calculated: f64,
    /// The calculated one times the share it has, by Rietveld's partition, of what was observed
    /// above the background; below 0 where the data are. `None` without a measured point.
    pub observed: Option<f64>,
    /// How much of its profile lies on measured points, 0 to 1.
    pub measured: f64,
}

/// The observed intensities at the given parameter values, by pattern. `extracted` are those of
/// the [fit](crate::Fitted::extracted) by pattern, for the phases that have their intensities from
/// it: they take their share of the data and are not in the answer.
pub fn observed_intensities<'a>(
    patterns: impl Into<Patterns<'a>>,
    params: &Params,
    extracted: &[Vec<Extracted>],
) -> Result<Vec<Observed>, EngineError> {
    let patterns = patterns.into();
    let params = resolve(patterns.clone(), params)?;
    let stack = Stack::new(&patterns, &Reflections::Calculated(&params))?;
    let parts = stack.parts.iter().enumerate();
    parts
        .map(|(i, part)| {
            let local = part.local(&params)?;
            let own = extracted.get(i).map_or(&[][..], Vec::as_slice);
            if own.is_empty() && part.model.extracted_count() > 0 {
                let names: Vec<_> = part.model.extracted_phases().collect();
                return Err(unsupported(part.say(format!(
                    "the intensities of {} are those a fit extracts, and none are given",
                    names.join(", ")
                ))));
            }
            let areas = part.model.areas(own, &local)?;
            let observed = part.model.observed(&local, &areas);
            observed.map_err(|error| match error {
                EngineError::Unsupported(text) => unsupported(part.say(text)),
                error => error,
            })
        })
        .collect()
}
