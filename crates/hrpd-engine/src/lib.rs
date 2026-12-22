//! The only crate that talks to PhaseSmith.

mod lebail;
mod model;
mod rietveld;
mod stats;

pub use lebail::lebail;
pub use model::{
    Cancel, Kalpha2, Outcome, Param, Params, Phase, Setup, Site, State, Status, Value, Weighting,
};
pub use rietveld::{Calculation, calculate, initial_parameters, rietveld};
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
