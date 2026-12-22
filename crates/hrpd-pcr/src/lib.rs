//! FullProf control files (PCR): [`Pcr::parse`] reads one into a typed structure, `Display`
//! writes it back.

mod model;
mod read;
mod text;
mod write;

pub use model::*;
pub use text::{At, Issue, Number};
