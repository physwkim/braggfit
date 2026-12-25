//! Global search for a structure that explains integrated intensities: simulated annealing over
//! the free positions of atoms and rigid bodies.

mod anneal;
mod contacts;
mod data;
mod geometry;
mod problem;
mod random;
mod same;
mod scattering;
mod target;

pub use anneal::{Options, Report, Run, Solution, search};
pub use contacts::{Contact, Weights};
pub use data::{
    Observed, Overlap, Reflection, Sum, clusters, group, read_intensities, read_points, sums,
    write_intensities,
};
pub use problem::{Around, Problem, positions};
pub use random::Random;

#[derive(Debug, thiserror::Error)]
pub enum SearchError {
    #[error(transparent)]
    Engine(#[from] hrpd_engine::EngineError),
    #[error("{0}")]
    Input(String),
}

pub(crate) fn input(text: impl Into<String>) -> SearchError {
    SearchError::Input(text.into())
}

pub(crate) fn upstream(error: impl std::fmt::Display) -> SearchError {
    SearchError::Engine(hrpd_engine::EngineError::PhaseSmith(error.to_string()))
}
