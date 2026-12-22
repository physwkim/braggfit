//! The only crate that talks to PhaseSmith.

mod fit;
mod model;
mod pattern;
mod refine;
mod sampling;
mod stats;

pub use model::{
    Cancel, Line, Outcome, Param, Params, Phase, Sampling, Setup, Site, State, Status, Value,
    Weighting,
};
pub use refine::{Calculation, calculate, initial_parameters, lebail, rietveld};
pub use stats::RFactors;

#[derive(Debug, thiserror::Error)]
pub enum EngineError {
    #[error("no standard uncertainty in the data: choose a weighting (sqrt or unit)")]
    NoWeighting,
    #[error("unknown parameter {0}")]
    UnknownParameter(String),
    #[error("{0}")]
    Unsupported(String),
    #[error("PhaseSmith: {0}")]
    PhaseSmith(String),
}

pub(crate) fn upstream(error: impl std::fmt::Display) -> EngineError {
    EngineError::PhaseSmith(error.to_string())
}
