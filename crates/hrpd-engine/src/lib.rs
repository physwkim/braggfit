//! The only crate that talks to PhaseSmith.

mod absorption;
mod anomalous;
mod background;
mod displacement;
mod experiment;
mod fit;
mod form_factors;
mod harmonics;
mod instrument;
#[cfg(test)]
#[path = "../tests/made/mod.rs"]
mod made;
mod model;
mod neutron;
mod pattern;
mod plate;
mod quantity;
mod refine;
mod sampling;
mod shapes;
mod size;
mod stats;
mod strain;
mod terms;
mod texture;
mod tie;

pub use absorption::Capillary;
pub use anomalous::Anomalous;
pub use background::{
    Background, BackgroundSpec, Curve, Debye, Interpolation, Measured, Points, fourier_filter,
};
pub use experiment::{Experiment, Member, Patterns};
pub use form_factors::form_factor;
pub use harmonics::{Distribution, Harmonics};
pub use instrument::ResolutionFile;
pub use model::{
    Control, Fitted, Fraction, Line, Outcome, Param, Params, Phase, Radiation, Sampling, Setup,
    Site, State, Status, Step, Texture, Value, Weighting,
};
pub use plate::{Plate, Roughness};
pub use refine::{
    Calculation, calculate, calculate_all, explain, initial_parameters, lebail, rietveld, shared,
};
pub use shapes::{Asymmetry, PeakShape, Split, Symmetric};
pub use size::{ExtraSize, HklRule, HklShift, HklShifts, Size, SizeShape};
pub use stats::RFactors;
pub use strain::Strain;
pub use terms::{Condition, Depth, Effect, Parameter, Ray, Term, TermSpec, Widths};
pub use texture::{March, TextureAxis};
pub use tie::{Formula, check_ties};

#[derive(Debug, thiserror::Error)]
pub enum EngineError {
    #[error("no standard uncertainty in the data: choose a weighting (sqrt or unit)")]
    NoWeighting,
    #[error("unknown parameter {0}")]
    UnknownParameter(String),
    #[error("{0} by symmetry and is not a parameter")]
    Symmetry(String),
    #[error("{0}")]
    Unsupported(String),
    #[error("PhaseSmith: {0}")]
    PhaseSmith(String),
}

pub(crate) fn upstream(error: impl std::fmt::Display) -> EngineError {
    EngineError::PhaseSmith(error.to_string())
}
