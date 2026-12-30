//! FullProf control files (PCR): [`Pcr::parse`] reads one into a typed structure, `Display`
//! writes it back, and [`convert`] makes a project of BraggFit of it.

mod cel;
mod cfl;
mod convert;
mod data;
mod elements;
mod export;
mod mcif;
mod model;
mod read;
mod representations;
mod shelx;
mod text;
mod write;

pub use cfl::{
    Rewritten, asks_for_pairs, asks_for_pawley, asks_for_search, convert_pairs, convert_search,
    rewrite_pawley,
};
pub use convert::{
    BackgroundPeak, Conversion, Folded, Geometry, Input, Options, OwnStrain, PeakForm,
    RefinedWidth, SampleWidth, SampleWidths, SizeShare, convert, convert_with,
};
pub use data::Data;
pub use elements::{atomic_number, covalent_radius, element};
pub use export::{ExportError, FORM_FACTORS, Left, Loss, Source, Written, export};
pub use mcif::magnetic_cif;
pub use model::*;
pub use representations::{Irrep, LittleGroup, little_group};
pub use shelx::{Structure, cif_notes, structure};
pub use text::{At, Issue, IssueKind, Number};
