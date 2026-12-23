//! What a pattern says about the intensity of every reflection of a structure model.

use crate::experiment::{Patterns, Reflections, Stack};
use crate::known::resolve;
use crate::model::Params;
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

/// The observed intensities at the given parameter values, by pattern.
pub fn observed_intensities<'a>(
    patterns: impl Into<Patterns<'a>>,
    params: &Params,
) -> Result<Vec<Observed>, EngineError> {
    let patterns = patterns.into();
    let params = resolve(patterns.clone(), params)?;
    let stack = Stack::new(&patterns, &Reflections::Calculated(&params))?;
    let parts = stack.parts.iter();
    parts
        .map(|part| {
            let observed = part.model.observed(&part.local(&params)?);
            observed.map_err(|error| match error {
                EngineError::Unsupported(text) => unsupported(part.say(text)),
                error => error,
            })
        })
        .collect()
}
