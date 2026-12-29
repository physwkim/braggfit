//! Work on a single crystal's data and symmetry that needs no project: a request in, an answer out,
//! the same from the command line, an AI client and the window.

use braggfit_io::PatternError;

mod affine;
mod calculate;
pub mod classes;
mod congruence;
mod displacement;
mod faces;
mod factors;
mod file;
mod geometry;
pub mod hall;
pub mod input;
mod ion;
mod lattice;
mod matrices;
mod matter;
mod molecule;
mod obverse;
mod operations;
mod orientation;
mod plane;
mod positions;
mod radii;
mod reduce;
mod settings;
mod star;
mod subgroups;
mod superspace;
mod symmetry;
mod twins;
mod ub;
mod waves;

pub use affine::{Affine, element};
pub use calculate::{Calculate, Calculated, Named, Radiation, Unit, calculate};
pub use displacement::{AskDisplacements, Displaced, Displacement, Displacements, Tensor};
pub use faces::{AskFaces, Face, Habit};
pub use factors::{Factor, Factors};
pub use file::{AskFile, CellOf, FileOf};
pub use geometry::{Angle, Angles, Nearest, Plane, Planes, Points, Position, Transformed};
pub use ion::{AskIons, Ion, Ions, Term};
pub use lattice::{Hkl, Matrix, Rotation, Vector, any_metric};
pub use matrices::{AskMatrices, Eigenvector, Matrices};
pub use matter::{Absorption, Matter, Properties};
pub use molecule::{
    AsBody, AskBody, AskFragment, AskMolecule, Fragment, Given as GivenMolecule, Listed, Molecule,
    Molecules, Torsion, fragment,
};
pub use obverse::{Kind as RhombohedralKind, Rhombohedral, Second};
pub use operations::{Nature, Operations};
pub use orientation::{DomainLaw, DomainLaws, Given, Orientations, domain_laws};
pub use plane::{AskPlane, Intense, Node, ReciprocalPlane, Setting, indices, reciprocal_plane};
pub use positions::{AskPositions, At, Between, Frame, Positions};
pub use radii::{AskRadii, Radii, Radius, Sum};
pub use reduce::{
    Absent, Class, Condition, Disagreeing, Forbidding, Friedel, MeanIntensity, Natures, Place,
    Reduce, Reduced, Shell, reduce,
};
pub use settings::{Standard, standard};
pub use star::{Arm, AskStar, StarOf};
pub use superspace::{Phasing, Superspace, superspace_groups};
pub use symmetry::{
    AskSymmetry, Cosets, Domain, DomainKind, Keeps, Operator, Site, Split, Subgroup, SymmetryOf,
    Wyckoff,
};
pub use twins::{FindTwins, Kind, TwinLaw, TwinLaws, find_twins};
pub use ub::{AskOrientation, Orientation};
pub use waves::{Amplitudes, AskWaves, Image, SiteWaves, Wave, WaveOf, site_waves};

#[derive(Debug, thiserror::Error)]
pub enum CrystalError {
    #[error(transparent)]
    File(#[from] PatternError),
    #[error("{0}")]
    Refused(String),
}

fn refuse<T>(reason: impl Into<String>) -> Result<T, CrystalError> {
    Err(CrystalError::Refused(reason.into()))
}

/// Leaves the first `most` of the list there and says how many follow.
fn shorten(shown: &mut serde_json::Value, path: &str, most: usize) {
    if let Some(serde_json::Value::Array(own)) = shown.pointer_mut(path)
        && own.len() > most
    {
        let left = own.len() - most;
        own.truncate(most);
        own.push(format!("and {left} more").into());
    }
}
