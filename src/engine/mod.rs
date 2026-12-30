//! Diffraction patterns and their refinement: the calculation behind BraggFit.

mod absorption;
mod anomalous;
mod axial;
mod background;
mod becker_coppens;
mod bragg;
mod cif;
mod density;
mod displacement;
mod domains;
mod electrons;
mod energy;
mod experiment;
mod extinction;
mod extraction;
mod factors;
pub mod faults;
mod fit;
mod fixed;
mod form_factors;
mod geometry;
mod harmonics;
mod instrument;
mod known;
mod lattice;
mod layers;
mod likelihood;
mod list;
#[cfg(test)]
#[path = "../../tests/engine/made/mod.rs"]
mod made;
mod magnetic;
mod model;
mod modes;
mod modulated;
mod neutron;
mod nuclides;
mod offset;
mod paired;
pub mod pairs;
mod pattern;
mod plate;
mod quantity;
mod refine;
mod reflections;
pub mod representative;
mod restraints;
mod rigid;
mod sampling;
mod shapes;
mod shell;
mod single;
mod size;
mod solid;
mod squares;
mod stacked;
mod stats;
mod strain;
mod symmetry;
mod tails;
mod terms;
mod texture;
mod tie;
mod tof;
mod valence;

pub use crate::io::IntensityFormat;
pub use crate::magnetic::{ModulatedAmplitude, Spherical, SphericalAxes};
pub use absorption::{Capillary, LineAbsorption};
pub use anomalous::{Anomalous, anomalous_factors, atomic_mass};
pub use background::{
    Background, BackgroundSpec, Curve, Debye, Hump, Humps, Interpolation, Inverse, Measured,
    Points, Sides, background_part_at, fourier_filter,
};
pub use becker_coppens::{BeckerCoppens, BeckerCoppensForm, ExtinctionPart, MosaicSpread};
pub use bragg::{
    Kind, KindFit, Observed, PairPeak, PhaseFit, Reflection, density, effective_reflections,
    measured_shares, observed_intensities, pair_peaks,
};
pub use cif::{CifRead, read_cif, read_filled};
pub use density::{
    Multipole, OrbitalCoefficient, OrbitalRadial, Orbitals, SOrbital, SlaterDensity,
    SlaterMultipole,
};
pub use displacement::OverallDisplacement;
pub use domains::{MagneticDomain, MagneticDomains};
pub use energy::{
    EnergyAbsorption, EnergyDetector, EnergyDispersive, SpecimenShape, SpectrumCurve,
};
pub use experiment::{Experiment, Member, Patterns};
pub use extinction::{Beam, ELECTRON, Extinction, ExtinctionModel, Extinguished, FEMTOMETRE};
pub use extraction::{Extraction, Held, Overlap, Part, Tie, read_held, read_indices};
pub use factors::{HklFactor, HklFactors};
pub use faults::Spread as StackSpread;
pub use fixed::{Amount, FixedIntensities, Listed, Listing, read_intensities};
pub use form_factors::{FormFactor, form_factor};
pub use geometry::{
    AngleCurve, Film, FilmLayer, FixedIncidence, IntensityCurve, LineThickness, Lorentz,
    LorentzLaw, Overflow, PhaseShift, PhaseZero, Transmission, VariableSlit,
};
pub use harmonics::{Distribution, Harmonics};
pub use instrument::ResolutionFile;
pub use known::{
    Found, Volume, charges, esds, geometry, given_density, landscape, placed, polyhedra,
    read_density, resolve, restrained, restraints, valences, volumes,
};
pub use lattice::Lattice;
pub use layers::{CellAxis, Turbostratic};
pub use likelihood::{Counts, Maximum};
pub use list::{
    Component, Flipping, Integrated, IntensityList, Least, ListFile, ListKind, Mean, Merged,
    OwnBeam, Spread, average, cell_axes, field_of,
};
pub use magnetic::{
    BasisVector, FourierMoment, Magnetic, MagneticAtom, MagneticCurve, MagneticFormFactor,
    MagneticSite, MomentForm, Moments, RadialTerm,
};
pub use model::{
    Control, DEFAULT_U_ISO, Fitted, Fraction, Line, Outcome, Param, Params, Phase, Radiation,
    Sampling, Setup, Site, SiteSpecies, State, Status, Step, Texture, Value, Watched, Weighting,
};
pub use modes::ModeAmplitudes;
pub use modulated::{
    Crenel, DisplacementWave, Harmonic, Modulated, ModulatedAtom, ModulatedMoment, Period,
};
pub use neutron::ScatteringLength;
pub use nuclides::{TabulatedLength, tabulated_length};
pub use offset::Offset;
pub use paired::{Molecule, PairDistribution, Sheet, Sphere};
pub use pattern::MagneticFactor;
pub use pattern::{
    Amplitude, Coefficients, Density, MapKind, MapOf, Mark, Neighbour, Peak, Plane, Section,
    Synthesis,
};
pub use pattern::{Amplitudes, Cause, Extracted, amplitudes, esd_of_sum};
pub use pattern::{Contrast, Difference, contrast};
pub use pattern::{Generated, Generation, Spot, generate};
pub use pattern::{MagneticImages, SiteImage, magnetic_images};
pub use pattern::{TrialReflection, TrialWaves, wave_names};
pub use plate::{Pitschke, Plate, PlateLine, Roughness};
pub use refine::{
    Calculation, calculate, calculate_all, calculate_extracted, estimated_scales, explain,
    initial_parameters, is_scale, lebail, not_in_lebail, parameters, phases_at, rietveld, shared,
    sigma_of,
};
pub use restraints::polyhedra::{
    Contacts, Coordination, Corner, Hull, Polyhedra, Polyhedron, Regularity,
};
pub use restraints::{Covariance, Estimate, Image, Quantity, Restrained, Restraint, Soft};
pub use rigid::{Body, Internal, Link, Placed, Tls};
pub use sampling::{bin_width_of, check_bins};
pub use shapes::{
    Asymmetry, AxisWidths, Folded, HalfWidths, InstrumentWidths, Numerical, PeakShape, Split,
    Symmetric, Triple, Voigt, VoigtWidths,
};
pub use shell::{Cloud, Shell, ShellFunctions};
pub use single::{MagneticLines, Single};
pub use size::{
    ExtraSize, HklRule, HklShift, HklShifts, ListedSize, SatelliteSize, Size, SizeShape,
};
pub use solid::Solid;
pub use squares::{AreaSquares, area_squares};
pub use stacked::{
    Average, StackCount, StackLayer, StackOrder, StackPiece, StackTexture, StackTransition,
    Stacked, stack_at, stack_intensities, stack_structure,
};
pub use stats::{ProfileR, RFactors, SerialCorrelation, Statistics};
pub use strain::{
    CorrelatedStrain, DirectedPart, DirectedStrain, HarmonicStrain, Strain, StrainComponent,
    StrainLaw,
};
pub use symmetry::{
    centring, centring_vectors, identity_first, inversion, inversion_centre, laue_class, operation,
    parse_operation, setting_symbol, space_group,
};
pub use tails::{back_to_back, erfc, pulsed};
pub use terms::{
    Condition, Depth, Effect, HeldBackground, LeastMeasured, LineRatio, LineWavelength, LineWidths,
    Parameter, PhaseLineWidths, Ray, RayKind, SmallestMagneticSpacing, SmallestSatelliteSpacing,
    SmallestSpacing, Tails, Term, TermSpec, Wavelength, Widths,
};
pub use texture::{March, Oriented, PoleDensity, PoleShare, Poles, TextureAxis, TextureMixture};
pub use tie::{Formula, Resolved, check_ties};
pub use tof::{
    Bank, BeamAbsorption, Calibration, HolderWall, IncidentSpectrum, PulseShape, TimeOfFlight,
    is_of_times,
};
pub use valence::charges::{Charges, Choice};
pub use valence::ions::{Ion, ValenceTable};
pub use valence::landscape::{Basin, Energies, Landscape, Probe, Well};
pub use valence::survey::{Answer, Inquiry, Passage, Passing};
pub use valence::{Bond, BondValences, Instability, Pair, Species, ValenceSum, Valences};

#[derive(Debug, thiserror::Error)]
pub enum EngineError {
    #[error("no standard uncertainty in the data: choose a weighting (sqrt, unit or likelihood)")]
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

pub(crate) fn unsupported(text: String) -> EngineError {
    EngineError::Unsupported(text)
}

pub(crate) fn upstream(error: impl std::fmt::Display) -> EngineError {
    EngineError::PhaseSmith(error.to_string())
}
