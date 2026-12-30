//! From a powder pattern to its lattice: peaks found and fitted one by one, and the cells that
//! explain their places, by successive dichotomy (Boultif & Louër, J. Appl. Cryst. 37 (2004) 724)
//! and by trial of the indices of base lines (Werner, Eriksson & Westdahl, J. Appl. Cryst. 18
//! (1985) 367), and by zones (Visser, J. Appl. Cryst. 2 (1969) 89).

mod conventional;
mod dichotomy;
pub mod flight;
pub mod form;
mod given;
mod indexing;
mod jobs;
mod limits;
mod merit;
pub mod peaks;
mod reduce;
pub mod resolution;
pub mod smooth;
mod solve;
mod supercell;
mod together;
mod trial;
pub mod wave;
pub mod whole;
mod zones;

pub use conventional::{Conventional, Conventionals, conventional};
pub use form::{Lattice, System, inverse};
pub use given::{refined, sound};
pub use indexing::{Method, Options, Stage, index};
pub use limits::{Content, Limits};
pub use merit::{Assigned, Cell, Line, explained};
pub use peaks::{Data, Peak, Search, Wavelengths, find, fit, merged, profile, repeated};
pub use reduce::{niggli, same_lattice};
pub use smooth::{Filter, Smoothing};
pub use supercell::{Beside, MOST as MOST_TIMES, Supercell, supercells};
pub use zones::{Known, Zone, zones};

#[derive(Debug, thiserror::Error)]
#[error("{0}")]
pub struct IndexError(pub String);

pub(crate) fn refuse<T>(text: impl Into<String>) -> Result<T, IndexError> {
    Err(IndexError(text.into()))
}
