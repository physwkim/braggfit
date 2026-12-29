//! Global search for a structure that explains integrated intensities: simulated annealing over
//! the free positions of atoms and rigid bodies, over the magnetic moments of its atoms, or over
//! both together.

mod anneal;
mod contacts;
mod data;
mod geometry;
mod held;
mod joint;
mod knobs;
mod moments;
mod problem;
mod random;
mod same;
mod scattering;
mod several;
mod shares;
mod target;
mod walk;
mod waves;

pub use anneal::{Options, Report, Run, Solution, Start, search};
pub use contacts::{Contact, Weights};
pub use data::{
    Observed, Overlap, ProfilePoint, Reflection, Sum, clusters, group, observed_points,
    read_intensities, read_points, sums, write_intensities,
};
pub use held::HeldSum;
pub use joint::{JointProblem, beside_positions, extinctions, search_joint};
pub use moments::{Intensities, MomentProblem, Scale, domain_shares, moments, search_moments};
pub use problem::{Around, Problem, positions};
pub use random::Random;
pub use several::{search_several, search_several_joint, search_several_moments};
pub use target::Cost;
pub use waves::{WaveProblem, search_waves, waves};

#[derive(Debug, thiserror::Error)]
pub enum SearchError {
    #[error(transparent)]
    Engine(#[from] braggfit_engine::EngineError),
    #[error("{0}")]
    Input(String),
}

pub(crate) fn input(text: impl Into<String>) -> SearchError {
    SearchError::Input(text.into())
}

pub(crate) fn upstream(error: impl std::fmt::Display) -> SearchError {
    SearchError::Engine(braggfit_engine::EngineError::PhaseSmith(error.to_string()))
}
