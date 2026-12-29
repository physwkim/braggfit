//! Magnetic neutron diffraction of a powder.
//!
//! A [`Structure`] is built from plain values ([`Model`]). It lists its reflections down to a
//! spacing and gives, for each, the spacing and the intensity of unpolarised neutrons with their
//! derivatives by every parameter. Nuclear intensity is not included: for unpolarised neutrons
//! the two add.
//!
//! Vectors are in the axes of the given cell; moments are in Bohr magnetons along unit vectors
//! parallel to a, b and c. The moment of an atom in the cell at R is the sum over the waves of
//! `real·cos(2πk·R) + imaginary·sin(2πk·R)`. [`SphericalAxes`] turns a size and two angles into
//! such components, with their derivatives.
//!
//! The moments follow from operations with time reversal ([`Model`]), or are sums of basis
//! vectors ([`ModeModel`]), which a [`Star`] computes from the space group and the wave vector.
//!
//! In a [`ModulatedStructure`] positions, occupancies, displacement parameters and moments are
//! functions of up to three waves with their harmonics, or an atom fills a window of the one wave,
//! under operations of superspace. It gives nuclear and magnetic intensity together.
//!
//! The two count a wave from different places. For an atom at r in the cell at R:
//!
//! | | moment |
//! |---|---|
//! | [`Structure`] | `real·cos(2πk·R) + imaginary·sin(2πk·R)` |
//! | [`ModulatedStructure`] | `cosine·cos(2πk·(R + r)) + sine·sin(2πk·(R + r))` |
//!
//! with r the average position, so that they are the same moments where
//! `real + i·imaginary = (cosine + i·sine)·exp(−2πi k·r)`.

mod basis;
mod cell;
mod factor;
mod filled;
mod form_factor;
mod images;
mod legendre;
mod mode;
mod modulated;
mod number;
mod operation;
mod polarization;
mod reflection;
mod representation;
mod rounding;
mod satellite;
mod spherical;
mod star;
mod structure;
pub mod superspace;
mod table;

pub use basis::{Amplitudes, Quantity};
pub use factor::{Aspherical, Domain, LENGTH_PER_MAGNETON, NoShapes, Polarized, Shapes, Standing};
pub use filled::{Filled, FilledWaves};
pub use form_factor::{FormFactor, RadialIntegral};
pub use images::Contribution;
pub use mode::{Mode, ModeModel, ModeParameter, ModeStructure, Site, SitePart};
pub use modulated::{
    Harmonic, Magnetism, ModulatedAtom, ModulatedModel, ModulatedParameter, ModulatedPart,
    ModulatedStructure, Period, Satellite, Term, Vibration, Window,
};
pub use num_complex::Complex64;
pub use number::SatelliteNumbers;
pub use operation::{Fourth, Operation};
pub use polarization::{helix, sine_wave};
pub use reflection::{Reflection, Strength};
pub use representation::Representation;
pub use rounding::Summands;
pub use satellite::{ModulatedAmplitude, ModulatedSums};
pub use spherical::{Helix, HelixSlopes, Slopes, Spherical, SphericalAxes};
pub use star::{Arm, Orbit, SpaceGroup, Star};
pub use structure::{Atom, Displacement, Model, Moment, Parameter, Part, Structure};
pub use table::Table;

#[derive(Clone, Debug, PartialEq, thiserror::Error)]
pub enum Error {
    #[error("the cell {0:?} is not possible")]
    Cell([f64; 6]),
    #[error("{0:?} is not a symmetry operation")]
    Syntax(String),
    #[error("operation {operation} does not take wave vector {k:?} to itself or its opposite")]
    WaveVector { operation: usize, k: [f64; 3] },
    #[error("operation {operation} has {found} extra coordinates for {expected} waves")]
    ExtraCoordinates {
        operation: usize,
        found: usize,
        expected: usize,
    },
    #[error("operation {operation}: the extra coordinate does not follow from its rotation")]
    ExtraCoordinate { operation: usize },
    #[error(
        "the operations do not form a finite group; with an incommensurate wave vector they need \
         the extra coordinate"
    )]
    Unclosed,
    #[error("operation {operation} does not fit the cell")]
    Metric { operation: usize },
    #[error("operation {operation} is not one of a space group without time reversal")]
    Paramagnetic { operation: usize },
    #[error("wave vectors {0} and {1} are the same or opposite; give one wave")]
    RepeatedWave(usize, usize),
    #[error("atom {atom} has {found} moments for {expected} waves")]
    Moments {
        atom: usize,
        found: usize,
        expected: usize,
    },
    #[error(
        "mode {mode} of site {site} has no wave, not one amplitude for each atom, or not as many \
             domains as the others"
    )]
    Mode { site: usize, mode: usize },
    #[error("representation {} {what}", number + 1)]
    Given { number: usize, what: &'static str },
    #[error(
        "the representations have no matrix for the operation with rotation {rotation:?} and \
         translation {translation:?}, which keeps the wave vector"
    )]
    Missing {
        rotation: [[i32; 3]; 3],
        translation: [f64; 3],
    },
    #[error("the representations are of {found} operations, but {expected} keep the wave vector")]
    LittleGroup { found: usize, expected: usize },
    #[error("there is no atom of the site at {0:?}, or it is there twice")]
    Sublattice([f64; 3]),
    #[error("{0:?} is not a direction")]
    Direction([f64; 3]),
    #[error("the symmetry of its site does not allow the moment of atom {atom} in wave {wave}")]
    Forbidden { atom: usize, wave: usize },
    #[error("the symmetry of its site does not allow the modulation of the {what} of atom {atom}")]
    Modulation { atom: usize, what: &'static str },
    #[error("the crenel of atom {atom} is {width} wide, not between 0 and 1")]
    Window { atom: usize, width: f64 },
    #[error("a crenel cannot go along the combination {0:?} of the waves, which needs a 1 or -1")]
    WindowAlong([i32; 3]),
    #[error("{0} wave vectors, not 1, 2 or 3")]
    Waves(usize),
    #[error("with several wave vectors {0} is not possible")]
    SeveralWaves(&'static str),
    #[error(
        "no satellite {orders:?} among those up to order {order}, whose combinations are other than 0"
    )]
    NoSatellite { orders: [i32; 3], order: u32 },
    #[error("a commensurate structure has all its satellites: a list of them is not possible")]
    ChosenSatellites,
    #[error("the combination {0:?} of the wave vectors is 0, or there twice or with its opposite")]
    Combination([i32; 3]),
    #[error("symmetry takes the combination {from:?} of the wave vectors to {to:?}: give that too")]
    OpenCombinations { from: [i32; 3], to: [i32; 3] },
    #[error(
        "atom {atom} has {found} harmonics, but {expected} combinations of the waves are given"
    )]
    Combinations {
        atom: usize,
        found: usize,
        expected: usize,
    },
    #[error("wave vector {0:?} is not a fraction with a denominator up to 1000")]
    Fraction([f64; 3]),
    #[error("a smallest spacing of {0} Å gives too many reflections")]
    Range(f64),
    #[error("the table of magnetic form factors cannot be read at {0}")]
    Table(String),
    #[error(
        "no <j{order}> of {ion} in the table of magnetic form factors: get one with \
         scripts/fetch-magnetic-form-factors.sh, or give its coefficients in a file with the line \
         `{ion} {order} A a B b C c D`"
    )]
    MissingIntegral { ion: String, order: u8 },
}
