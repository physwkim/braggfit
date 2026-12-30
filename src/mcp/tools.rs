use std::collections::BTreeMap;
use std::path::{Path, PathBuf};
use std::sync::Arc;

use crate::engine::{
    Amount, Anomalous, Coordination, FormFactor, Formula, Line, Listed, Listing, MapKind, Params,
    PeakShape, Radiation, Sampling, ScatteringLength, Soft, State, Synthesis, TermSpec, Valences,
    Weighting,
};
use crate::project::area::{Area, Limits};
use crate::project::axis::Axis;
use crate::project::background::{self, Find};
use crate::project::beside::Target;
use crate::project::change;
use crate::project::control::{self, Beside, Options, Place};
use crate::project::control_file::{Compared, ControlFile};
use crate::project::create::{Beam, Monochromator, New, Polarization, Structure};
use crate::project::emission;
use crate::project::given;
use crate::project::groups::{self, Group, group};
use crate::project::instrument::{Choice, Given, Second, is_of_other_program};
use crate::project::pairs;
use crate::project::resolution::file_of_pattern;
use crate::project::units::NOTE;
use crate::project::{
    Author, Caller, Command, CrystalSimulation, FieldAt, FileList, FilesOf, Frames, Method,
    Polarized, Project, ProjectError, RWP_FACTOR, Reply, Sequence, Simulation, Snapshot, Start,
    Steps, XAxis, azint, forms, guarded,
};
use base64::Engine as _;
use rmcp::handler::server::tool::ToolCallContext;
use rmcp::handler::server::wrapper::Parameters;
use rmcp::model::{
    CallToolRequestParams, CallToolResponse, CallToolResult, ContentBlock, JsonObject,
};
use rmcp::service::RequestContext;
use rmcp::{ErrorData, RoleServer, ServerHandler, schemars, tool, tool_handler, tool_router};
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};

use crate::mcp::absences::{self, GroupsFromReflections};
use crate::mcp::cells::{self, AddCell, CompareCells, Index};
use crate::mcp::change::{ChangePattern, IntegratePattern};
use crate::mcp::contrast::contrast;
use crate::mcp::conventional::{
    ChangeAxes, ConventionalCell, LowerSymmetry, RandomDisplacements, RandomMoments, StackLayers,
    axes_for, conventional_cell,
};
use crate::mcp::correlation::{self, Correlations};
use crate::mcp::crystal;
use crate::mcp::density::{self, AskedSection};
use crate::mcp::drawing::{self, Arrows, Look};
use crate::mcp::groups::placed::places;
use crate::mcp::groups::subgroups::{AskSubgroups, subgroups};
use crate::mcp::groups::superspace::{AskSuperspace, superspaces};
use crate::mcp::groups::{AskMagneticGroup, FindGroups, find_groups, magnetic_group};
use crate::mcp::irreps;
use crate::mcp::landscape;
use crate::mcp::layers;
use crate::mcp::magnetic;
use crate::mcp::modulated;
use crate::mcp::paper::{self, Further};
use crate::mcp::peaks::{self, EditPeaks, FindPeaks};
use crate::mcp::planes::{self, AskedPlane};
use crate::mcp::plot::{Format, Plot, contours, converted, picture};
use crate::mcp::polyhedra;
use crate::mcp::reflections;
use crate::mcp::resolution::{FitResolution, told};
use crate::mcp::restraints;
use crate::mcp::search::{self, Search};
use crate::mcp::simulate::{simulated, simulated_crystal};
use crate::mcp::site_waves::{AskModulatedSite, modulated_sites};
use crate::mcp::stack::{self, CombinePatterns, PlotSeries, ValuesOfFiles};
use crate::mcp::structure::fragment::{FragmentOf, fragment};
use crate::mcp::structure::{self, Along, Basis, Eye, Mode, Part, Shown as Drawn, Sight, Volume};
use crate::mcp::survey;
use crate::mcp::trial::{TrialCell, trial_cell};
use crate::mcp::valence;
use crate::mcp::view::{
    Entry, LOOK_FIRST, REACH, Together, background_parts, bodies, compare, corrections,
    curves_text, cycles_of_file, cycles_text, data_text, diverging_shapes, example_bodies,
    example_faults, example_form_factors, example_restraints, example_scattering_lengths,
    example_shells, found, geometry, history, job_status, makes_parameters_anew, matches, model,
    one, parts, pattern_name, progress, reached, report_text, shapes, shapes_by, shown, structure,
    structure_file, terms, went_on, words,
};
use crate::mcp::waves::{self, PropagationVector};
use crate::mcp::williamson_hall::{self, AskWilliamsonHall};
use crate::mcp::zone::{self, BrillouinZone};
use crate::mcp::{Created, Opened, Server, Source, create, read_pcr};

#[derive(Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct NewProject {
    /// Files of 2theta, intensity and optional sigma, or of an area detector (NXazint1d, HDF5), or
    /// G(r) (.gr), which needs a structure and of the instrument only its radiation.
    /// Several are refined together; a series of measurements that are fitted one by one is for
    /// run_sequence. Without any there is only the model: export of `simulated` with steps writes
    /// data of it, and nothing can be refined or saved as a project.
    #[serde(default)]
    patterns: Vec<PathBuf>,
    /// The frame of the NXazint1d files with more than one, from 1; run_sequence does the others.
    frame: Option<usize>,
    /// Without one the peaks of the data can be found, and their cell; a phase comes later, with
    /// import_model.
    #[serde(default)]
    structures: Vec<CifFile>,
    /// Angstrom. An NXazint1d file has its own; it, the radiation, the bin width and whether the
    /// data are corrected for polarization are then taken from the file where nobody gave them.
    wavelength: Option<f64>,
    /// The values of the instrument, unless they come from `instrument_file`.
    instrument: Option<InstrumentValues>,
    /// A file that the window or `save_instrument` wrote (.json), instrument parameters of GSAS-II
    /// (.instprm) or GSAS (.prm, .ins, .inst, .iparm) or a resolution file of FullProf (.irf). The notes say what was converted and
    /// what was left out. Its wavelength is taken where nobody gave one.
    instrument_file: Option<PathBuf>,
    /// Res, the number in the control file that says how to read a resolution file (.irf).
    resolution_function: Option<i32>,
    /// Of an instrument file with several, from 1.
    bank: Option<usize>,
    /// The element of the anode of an X-ray tube that sends K-alpha1 and K-alpha2, such as "Cu", in
    /// place of `wavelength` and `second_line`. The ratio is 0.5.
    tube: Option<String>,
    /// A second line such as K-alpha2: its wavelength, and its intensity over that of the first.
    second_line: Option<[f64; 2]>,
    /// Keeps the values of the instrument in this new file, with those that are not known empty.
    save_instrument: Option<PathBuf>,
    /// Needed for data without sigma, and only used for them. Square root is for raw counts;
    /// normalized intensities are not counts.
    weighting: Option<NewWeighting>,
    /// Absorption coefficient (1/cm) of the packed powder; without it absorption is not corrected.
    mu_per_cm: Option<f64>,
    /// 1/Angstrom, where the measurement of a G(r) was cut off, unless its file says it.
    qmax: Option<f64>,
    /// The first and the last distance (Angstrom) that is taken of a G(r). The time that it takes
    /// grows with the cube of the last: beyond some 50 it is long.
    distances: Option<[f64; 2]>,
    /// The current revision; needed when a project is open, which this replaces.
    base_revision: Option<u64>,
    /// Gives up the changes of the open project that are not saved. Never without being asked to.
    /// In a window a person works in it is refused all the same.
    #[serde(default)]
    discard_unsaved: bool,
}

#[derive(Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct CifFile {
    path: PathBuf,
    /// Of the phase; without it that of the file.
    name: Option<String>,
}

/// A value that nobody told you stays out: never fill in a usual one.
#[derive(Debug, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct InstrumentValues {
    #[serde(default)]
    name: String,
    /// Needed.
    radiation: Option<BeamName>,
    geometry: Option<GeometryName>,
    /// Needed for X-rays: the fraction p of p + (1 - p)cos^2(2theta), "corrected" for data that
    /// are corrected already, or `{"monochromator": 26.6}` for a crystal at that 2theta in the beam
    /// of an unpolarized tube.
    polarization: Option<PolarizationValue>,
    /// Needed.
    sampling: Option<PointName>,
    /// S/L and H/L of the axial divergence.
    axial: Option<[f64; 2]>,
    /// From the specimen to the detector.
    radius_mm: Option<f64>,
    capillary_radius_mm: Option<f64>,
    /// Starting values of the peak widths. Left out, W and X are estimated from the peaks of the
    /// data, where these are over angles.
    widths: Option<WidthValues>,
    /// Degrees.
    zero: Option<f64>,
}

/// U V W are Gaussian variances in deg^2 and x (1/cos theta) and y (tan theta) Lorentzian FWHM in
/// deg.
#[derive(Debug, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct WidthValues {
    u: f64,
    v: f64,
    w: f64,
    x: f64,
    y: f64,
}

#[derive(Debug, Deserialize, Serialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
enum BeamName {
    Xray,
    Neutron,
    Electron,
}

#[derive(Debug, Deserialize, Serialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
enum GeometryName {
    Capillary,
    /// Flat, in symmetric reflection.
    Plate,
}

#[derive(Clone, Copy, Debug, Deserialize, Serialize, JsonSchema)]
#[serde(untagged)]
enum PolarizationValue {
    Fraction(f64),
    Applied(PolarizationName),
    Monochromator(MonochromatorValue),
}

impl PolarizationValue {
    fn fraction(self) -> Result<f64, String> {
        match self {
            Self::Fraction(p) => Polarization::Fraction(p),
            Self::Applied(PolarizationName::Corrected) => Polarization::CORRECTED,
            Self::Monochromator(own) => Polarization::Monochromator(Monochromator {
                monochromator: own.monochromator,
                mosaic: own.mosaic.unwrap_or(Monochromator::whole()),
            }),
        }
        .fraction()
    }
}

#[derive(Clone, Copy, Debug, Deserialize, Serialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
enum PolarizationName {
    Corrected,
}

/// A crystal in the beam of an unpolarized tube.
#[derive(Clone, Copy, Debug, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct MonochromatorValue {
    /// 2θ of the reflection that it uses, in degrees.
    monochromator: f64,
    /// The share that reflects as a mosaic crystal, 1 if not given; 0 for a perfect one.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    mosaic: Option<f64>,
}

/// What one point of the data is.
#[derive(Debug, Deserialize, Serialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
enum PointName {
    /// The intensity at its 2theta, as in a step scan.
    Point,
    /// The mean over a bin of this width (degrees), as from a position-sensitive detector, no
    /// wider than the points are apart. A refinement warns of one that is below every step.
    #[serde(untagged)]
    Bins { bin_width: f64 },
}

#[derive(Clone, Copy, Debug, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
enum NewWeighting {
    Sqrt,
    Unit,
    Likelihood,
}

impl From<NewWeighting> for Weighting {
    fn from(name: NewWeighting) -> Self {
        match name {
            NewWeighting::Sqrt => Self::Sqrt,
            NewWeighting::Unit => Self::Unit,
            NewWeighting::Likelihood => Self::Likelihood,
        }
    }
}

#[derive(Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct OpenProject {
    /// A saved project (.h5, or .json) or an input file of BraggFit (.toml).
    path: PathBuf,
    /// The current revision; needed when a project is open, which this replaces.
    base_revision: Option<u64>,
    /// Gives up the changes of the open project that are not saved. Never without being asked to.
    /// In a window a person works in it is refused all the same.
    #[serde(default)]
    discard_unsaved: bool,
}

#[derive(Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct LoadData {
    base_revision: u64,
    /// Text with the columns 2θ in degrees (for a time-of-flight pattern the time in µs, for an
    /// energy-dispersive one the energy in keV), intensity and, if known, its standard
    /// uncertainty; or an NXazint1d file (HDF5) of an area detector, whose q is converted into 2θ
    /// with its own wavelength; or a list of intensities as `intensity_list` says.
    path: PathBuf,
    /// Of an NXazint1d file with more than one, from 1.
    frame: Option<usize>,
    /// How the file is laid out, where it does not show it, as in change_pattern:
    /// "fullprof:INS[,BANK]" with FullProf's number of the format (14: banks of time, intensity and
    /// σ of ISIS), "gsas-times:BANK" or "columns:X,Y[,SIGMA]".
    #[serde(rename = "as")]
    layout: Option<String>,
    /// The pattern whose data these replace; not needed when there is only one.
    pattern: Option<String>,
    /// Leaves out the points below this 2θ, time or energy.
    min: Option<f64>,
    /// Leaves out the points above this 2θ, time or energy.
    max: Option<f64>,
    /// The neutron detector bank of the file, whose first column are then times in µs: as in
    /// `time_of_flight` of the corrections that list_models offers, of which `two_theta` (angle in
    /// degrees), `dif_c` (µs/Å) and `pulse` are needed. In this one step a pattern of angles becomes
    /// one of times, whatever it was before: neutrons, no wavelength, radius, peak shape or
    /// excluded regions; its scales, background and instrument start anew, and corrections
    /// that a bank cannot have go. Without it a pattern of times keeps its bank.
    time_of_flight: Option<Value>,
    /// The X-ray detector that told the energies of the file apart, whose first column are then
    /// keV: as in `energy_dispersive` of the corrections that list_models offers, of which only
    /// `two_theta` (the scattering angle of the detector in degrees) is needed. In this one step
    /// the pattern becomes one of energies as with `time_of_flight`, with X-rays. Without it a
    /// pattern of energies keeps its detector.
    energy_dispersive: Option<Value>,
    /// The file has G(r) in Å⁻² over r in Å: as in `pair_distribution` of the corrections that
    /// list_models offers, all of it optional ({} will do): `qmax` (Å⁻¹) where the measurement in Q
    /// ended, `within` (Å) below which the peaks of pairs have a width of their own, `molecules`, whose
    /// pairs have it at any distance (without `atoms` all atoms listed in the phase are one, each where
    /// it is listed), `exponential` to make that width 1 - exp(-sharpening r) times the usual one in
    /// place of a ratio, and `spheres`, whose
    /// `diameter` is the mean one of a distribution d^n exp(-d (n + 1)/mean) with the `degree` n,
    /// or `sheets`, [{"phase": 0, "thickness": 20.0}], for particles thin beside their other lengths.
    /// In this one step the pattern becomes one of G(r) with the same radiation: no wavelength,
    /// background, peak shape or corrections, and its scales start anew, refined. Without `qmax`
    /// that of the settings in the file is taken, and so are its qdamp and qbroad. Without it a G(r)
    /// keeps its own.
    pair_distribution: Option<Value>,
    /// The file is a list of integrated intensities with their σ, of a crystal or a powder, and
    /// not a pattern: how to read it. In this one step the pattern becomes such a list: no peak
    /// shape, background, radius or excluded regions, and corrections that a list cannot have go.
    intensity_list: Option<ListName>,
}

#[derive(Debug, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct ListName {
    format: FormatName,
    /// The phase of the reflections; not needed when there is only one.
    #[serde(skip_serializing_if = "Option::is_none")]
    phase: Option<String>,
    /// Without it that of the file, else crystal.
    #[serde(skip_serializing_if = "Option::is_none")]
    kind: Option<KindName>,
    /// For every twin domain but the first the matrix, by rows, that turns h, k, l into the
    /// indices in the axes of that domain. Their shares are then `PHASE/twin2` and so on.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    twins: Vec<[[f64; 3]; 3]>,
    /// Adds what half the wavelength gives at 2h, 2k, 2l, times `pattern/half_wavelength`.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    half_wavelength: bool,
    /// Gives every domain but the first a scale of its own, `PHASE/scale2` and so on, instead of
    /// a share: to hold, refine or tie them one by one.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    domain_scales: bool,
    /// The values are flipping ratios of polarized neutrons, spins along the field over spins
    /// against it: `{"field": [0, 0, 1], "polarization": 0.95, "flipper": 0.98}`, the field along
    /// a, b, c of the crystal, both shares 1 without them. A fullprof file of flipping ratios
    /// brings its own. `twins` turn the field as well; for domains that the file has, `twin_fields`
    /// is the list of the fields in the axes of domain 2, 3, …. With `kind` powder the moments keep
    /// their place to the field in every crystal, and `angle` is that between the field and the
    /// scattering vector in degrees, 90 without it.
    #[serde(skip_serializing_if = "Option::is_none")]
    flipping: Option<Value>,
    /// Leaves out what is below this many σ: a number, or one for each phase by its name.
    #[serde(skip_serializing_if = "Option::is_none")]
    min_over_sigma: Option<LeastOfList>,
    /// By the name of the phase, what the weights of its intensities are multiplied by, 1 without:
    /// for phases that share parameters, or a list against restraints.
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    weights: BTreeMap<String, f64>,
    /// Adds the partial structure factors that a fullprof file has, times this: 1 for electrons,
    /// 10 for the 10⁻¹² cm of neutron lengths. In flipping ratios they stand for all the nuclei:
    /// 10 times the lattice points of the cell, times 2 with a centre of symmetry.
    #[serde(skip_serializing_if = "Option::is_none")]
    partial: Option<f64>,
    /// Multiplies what is calculated by the absorption column of a `white` file, for values that
    /// are not corrected by it.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    transmission: bool,
    /// In Å. Without it that of the file, else of the pattern before.
    #[serde(skip_serializing)]
    wavelength: Option<f64>,
}

#[derive(Debug, Deserialize, Serialize, JsonSchema)]
#[serde(untagged)]
enum LeastOfList {
    All(f64),
    ByPhase(BTreeMap<String, f64>),
}

#[derive(Debug, Deserialize, Serialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
enum FormatName {
    /// A reflection file of FullProf, whose third line says what the values are, or its list of
    /// several phases and domains with `dim 3` on the second line.
    Fullprof,
    /// SHELX, h, k, l, F, σ in the format (3I4,2F8.2).
    Hklf3,
    /// The same with F².
    Hklf4,
    /// The same with F² and the number of the twin domain.
    Hklf5,
    /// FullProf's file of a crystal in a white beam (Laue or time of flight): h, k, l, F², σ, the
    /// number of the scale, which becomes the domain, wavelength, 2θ, absorption and mean path.
    White,
    /// h, k, l, F², σ and, if there are several, the domain from 1, or phase and domain,
    /// separated by blanks or commas.
    Columns,
}

#[derive(Debug, Deserialize, Serialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
enum KindName {
    Crystal,
    Powder,
}

#[derive(Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct ImportModel {
    /// A CIF, also a magnetic one (.mcif), whose moments come with it, a structure file of SHELX (.ins, .res) or a crystal file of the programs around
    /// FullProf (.cfl) or a file of PowderCell (.cel), whose structure is added as a phase; a control file of FullProf (.pcr) or a
    /// crystal file that says how to search for its structure (GLOpSAnn) or holds the patterns of a
    /// Pawley refinement or a measured G(r) (MolPDF), which replace the whole model and the data; or instrument parameters of GSAS-II (.instprm) or GSAS (.prm, .ins, .inst, .iparm) or a
    /// resolution file of FullProf (.irf), whose wavelength, polarization, zero, widths and axial
    /// divergence, or calibration, pulse and widths of a bank of times of flight, take the place of
    /// those of a pattern.
    path: PathBuf,
    /// The current revision; not needed for a PCR when no project is open.
    base_revision: Option<u64>,
    /// CIF: the name of the new phase; without it the name of the file.
    name: Option<String>,
    /// PCR: the data file, in the format the control file names. Without it, the one beside the
    /// control file with the name that is given there, or with the name of the control file.
    data: Option<PathBuf>,
    /// PCR: look for no data; without a file the observed intensities are zero.
    #[serde(default)]
    without_data: bool,
    /// PCR with moments: the table that scripts/fetch-magnetic-form-factors.sh makes.
    magnetic_form_factors: Option<PathBuf>,
    /// PCR: which of its patterns, from 1.
    pattern: Option<usize>,
    /// PCR: goniometer radius in mm.
    radius_mm: Option<f64>,
    /// PCR: how the specimen was held; without it, what the control file shows of it.
    geometry: Option<GeometryName>,
    /// PCR: temperature of the sample in K, for restraints that depend on it; without it, that of
    /// the data file.
    temperature: Option<f64>,
    /// PCR: leave out, with a note, what a project cannot hold, instead of refusing the file.
    #[serde(default)]
    drop_unsupported: bool,
    /// Instrument: the name of the pattern; needed when there are several.
    to_pattern: Option<String>,
    /// Instrument: of a file with several, from 1.
    bank: Option<usize>,
    /// Resolution file: Res, the number in its control file that says how to read it.
    resolution_function: Option<i32>,
}

/// The steps in which a refinement is usually built up. Every parameter is in one of them.
#[derive(Clone, Copy, Debug, PartialEq, Deserialize, Serialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
enum GroupName {
    /// The wavelength.
    Data,
    /// Nothing to refine: the phases themselves.
    Phases,
    /// Scales and background.
    Scale,
    /// Zero, place of the sample, calibration of a time-of-flight bank or detector.
    Zero,
    Cell,
    /// Widths and shape of the peaks, with size and strain.
    Widths,
    /// Coordinates, occupancies and displacements.
    Atoms,
    /// Absorption, texture, extinction, moments, waves, rigid bodies.
    More,
}

impl From<GroupName> for Group {
    fn from(name: GroupName) -> Self {
        match name {
            GroupName::Data => Self::Data,
            GroupName::Phases => Self::Phases,
            GroupName::Scale => Self::Scale,
            GroupName::Zero => Self::Zero,
            GroupName::Cell => Self::Cell,
            GroupName::Widths => Self::Widths,
            GroupName::Atoms => Self::Atoms,
            GroupName::More => Self::More,
        }
    }
}

#[derive(Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct ListParameters {
    /// Only names that match; * stands for any text.
    name: Option<String>,
    group: Option<GroupName>,
    /// Only those that are refined.
    #[serde(default)]
    refined: bool,
    /// Those of an earlier snapshot.
    revision: Option<u64>,
}

#[derive(Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct SetParameters {
    base_revision: u64,
    /// Made in this order, all or none; each makes at least one snapshot.
    changes: Vec<Change>,
}

/// A new value, a new state or both.
#[derive(Clone, Debug, Default, PartialEq, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct Change {
    /// As in list_parameters. * stands for any text; a pattern with `refine` passes over tied
    /// parameters. `<pattern>/<phase>/a` gives one of several patterns its own copy of the shared
    /// `<phase>/a`. Not needed with `group`, which then stands for all of it.
    #[serde(default, skip_serializing_if = "String::is_empty")]
    name: String,
    /// Those of a group that match `name`, without the tied ones.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    group: Option<GroupName>,
    /// With `group` and `refine`: true, only those that a refinement usually frees: of the widths
    /// U, V, W, X and Y (sigma1 over times of flight, sigma0 over energies), of the atoms the
    /// coordinates and displacements but not the occupancies.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    usual: bool,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    value: Option<f64>,
    /// true refines the parameter, within `min` and `max` if given; false fixes it. A uiso or
    /// occ stops at 0 unless its `min` is below 0; one that ends there is not physical, and the
    /// result says so.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    refine: Option<bool>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    min: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    max: Option<f64>,
    /// Ties the parameter to others by a formula, such as "pattern/S_L" or
    /// "1 - {LaB6/B/occ}": a name that is not a plain word goes in braces. `min` and `max`, or
    /// words at the end as in "1 - {LaB6/B/occ} from 0 to 1", keep what comes out within limits.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    tie: Option<String>,
    /// Returns a pattern from its own copy to the shared parameter; goes with nothing else.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    share: bool,
}

#[derive(Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct SetModel {
    base_revision: u64,
    /// Not needed when there is only one.
    pattern: Option<String>,
    /// The phase that `symmetry`, `intensities`, `form_factors`, `scattering_lengths`, `shells`,
    /// `faults`, `anomalous`, `own_widths`, `lebail`, `magnetic` and `modulated` are for; not needed when there is only
    /// one. With `shape`, gives this phase its own peak shape instead of changing that of the pattern.
    phase: Option<String>,
    /// One of the shapes of list_models with its numbers, or "default": the default of a
    /// pattern, that of the pattern for a phase. `asymmetry` and `asymmetry_below` (degrees 2θ)
    /// go with every shape but the split one. `axial` true lays the
    /// axial divergence of the pattern over a pseudo_voigt or thompson_cox_hastings of a phase,
    /// which has none otherwise; `axial` [S/L, H/L] gives the phase a divergence of its own, <phase>/S_L
    /// and <phase>/H_L. `instrument` folds the sample with fixed widths: U, V, W, X and Y
    /// for a split_pseudo_voigt, left and right for thompson_cox_hastings. Over times of flight (only
    /// with the pulse symmetric) and energies the rules go by d (Å) and E (keV): `wider` and U, V, W
    /// with d⁴, d², 1 or E², E, 1, and the instrument of a split one is sigma0 to gamma2.
    shape: Option<Value>,
    /// Axial divergence of a pattern: "none", or {"start": [S/L, H/L]}, half the height of the
    /// sample and of the receiving slit over the radius, from which pattern/S_L and pattern/H_L
    /// start. Only with the default shape, thompson_cox_hastings or pseudo_voigt, with asymmetry
    /// or without, of the pattern or, with its `axial`, of a phase; "none" goes with a change to another shape.
    axial: Option<AxialName>,
    /// Goniometer radius of a pattern in Bragg-Brentano geometry: "none", or {"mm": 217.5}, which
    /// brings in pattern/displacement (mm). A plate with `transmission` or `fixed_incidence` has no
    /// such parameter: the correction `offset` has the law for it. The radius in an absorption
    /// correction is its own.
    radius: Option<RadiusName>,
    /// What a point of the data is: "point" of a step scan, or {"bins": {"width": 0.01}}, the mean
    /// over a bin that wide (degrees 2θ, µs of time of flight or keV), no wider than the points are apart. One
    /// below every step is right only where the detector sees no more than that at each point; a
    /// refinement warns of it.
    sampling: Option<SamplingName>,
    /// How points without a standard uncertainty are weighted.
    weighting: Option<WeightingName>,
    /// How much the pattern counts among several.
    weight: Option<f64>,
    /// Iterations after which a refinement gives up. Of several patterns the largest counts.
    max_iterations: Option<usize>,
    radiation: Option<RadiationName>,
    /// Replaces all emission lines of the pattern; the first is the reference. A single
    /// wavelength is one line.
    lines: Option<Vec<LineName>>,
    /// Replaces all excluded regions of the pattern: [low, high] in 2θ (degrees), time of
    /// flight (µs) or energy (keV), or the numbers from 1 of the reflections of a list, both limits
    /// excluded too. Their points stay in the project and count nowhere: not in a fit, its
    /// agreement factors, a plot or an exported file. An empty list brings them back.
    excluded: Option<Vec<[f64; 2]>>,
    /// Replaces all corrections of the pattern (absorption, texture, strain, size, shifts, a
    /// refinable wavelength, wavelength, widths and intensity ratio of a further emission line, widths and shift of
    /// the magnetic lines of a phase, single reflections), `time_of_flight`, `energy_dispersive`,
    /// `pair_distribution` and `intensities`;
    /// write out those that stay, as list_models shows them. `phase` in one is the position in the phases of
    /// the pattern, `line` that in its emission lines, both from 0. `overall_displacement` gives a
    /// phase `b_overall`, B in Å² on top of what its atoms have: every |F|² times
    /// exp(-2B sin²θ/λ²), below 0 where the atoms were given too much, and not to be told from the
    /// uiso of all atoms freed with it. `line_wavelength` gives the second line or a later one a
    /// wavelength of its own (`line` 1 is `pattern/wavelength2`), which stays where
    /// `pattern/wavelength` moves the others, and `line_ratio` its intensity over that of the first
    /// line, `pattern/ratio2`, in place of the ratio of their weights, and `line_absorption` its own μR
    /// in the `capillary`, `pattern/muR2`, or `line_thickness` its own μt in the `transmission`,
    /// `pattern/mu_t2`; in the `plate`, `lines` give further lines a μ of their own, `pattern/mu2`. `line_widths` adds `pattern/U2`, `pattern/V2` and `pattern/W2`
    /// to U, V and W for that line, and `phase_line_widths` `<phase>/U2` … for one phase alone. Of `capillary`, `plate`, `fixed_incidence` (an opaque plate, the
    /// beam `incidence` degrees to its surface), `transmission` (`mu_t` attenuation lengths thick,
    /// `incidence` null where the scattering vector stays in the plate) and `film` (layers of
    /// single phases from the surface down, `<phase>/mu_t`) a pattern takes one. A plate in reflection can be rough: `roughness` (Suortti, also under a fixed
    /// beam) or `pitschke` (not there). `variable_slit`
    /// keeps the illuminated length, `overflow` says below which 2θ the plate is shorter than the
    /// beam, `lorentz` is `corrected` for data without Lorentz and polarization factors or `in_plane`
    /// for 1/sin 2θ, and `intensity_curve` a factor over 2θ, times or energies. `phase_shift` moves the lines of one
    /// phase by `<phase>/zero` + `shift_cos_theta` cos θ + `shift_sin_2theta` sin 2θ, in degrees,
    /// and with `cos_2theta` true also `shift_cos_2theta` cos 2θ; over times (µs) or energies (keV)
    /// `phase_zero` moves them by `<phase>/zero` alone. The `cosine` and `sine` of `hkl_shifts` are
    /// in the unit of the axis too; its `listed` rules and `listed_form` (coefficients of h², k², l²,
    /// kl, hl, hk) ask only the one of the equivalent reflections that FullProf lists. So do the
    /// `listed` rules in `extra` of `size`, of which the first that holds counts alone. `mode_amplitudes` changes nothing by itself: it adds the unknowns
    /// `<phase>/amplitude_<name>`, one for all patterns, to which the ties of positions, occupancies,
    /// displacements or moments can refer, as for the modes of a distorted structure.
    /// `magnetic_domains`, for a list of intensities alone, has the magnetic domains after the first with
    /// their shares `<phase>/domain2`, …, the first having the rest: `rotation`, by rows of whole
    /// numbers, turns the moments, with `turns_atoms` true the atoms as well, and `conjugate` true gives
    /// a helix its other sense. `amplitudes` n above 0 takes instead of the `amplitudes` of the basis
    /// vectors the n-th entry of their `domains`, with the same coefficients. What the nuclei scatter
    /// is the same in all, but in flipping ratios the nuclei of a domain with `turns_atoms` turn too.
    /// `texture_mixture` has several directions of preferred orientation side by side, with a
    /// `density` that is `march` (`coefficient` r) or `exponential` (exp(G α²), G < 0 for platelets
    /// on a plate): `<phase>/pole1`, …, and the shares `<phase>/pole_share1`, …; what the shares leave
    /// is `rest` or, where that is null, lies at random. Its `axis` and that of `march` and
    /// `harmonics` is `scattering_vector`, `spindle` or `beam`, for an anvil cell pressed along the
    /// beam. `oriented` leaves of a phase only the reflections parallel to `direction`.
    /// `hkl_factors` multiplies the intensities of the reflections in a list and of their
    /// equivalents, for a texture that was measured on its own, and with `only_listed` true leaves
    /// the others out of the pattern; `hkl` is not whole for a satellite.
    /// `turbostratic` is for layers lying on each other at random: the cell is `layers` layer
    /// spacings long along `stacking` (`a`, `b` or `c`) and holds one layer. Give the phase widths
    /// above the steps of its rods, or a `broadening`: the FWHM of a Gaussian part of its own, in
    /// such steps, 2 for FullProf's.
    /// `smallest_spacing` leaves the reflections of a phase
    /// with a spacing below `d` (Å) out of this pattern, and `smallest_magnetic_spacing` only what
    /// its moments scatter there, `smallest_satellite_spacing` only the satellites of a modulated
    /// one. `least_measured` leaves the reflections with less than a `share` of
    /// their profile on measured points, beside an excluded region or an end of the data, out of the
    /// R values of the phases and the list of reflections, not out of the fit. `held_background` keeps
    /// the refined parameters of the background as they are for the first `iterations`, or until
    /// the others have converged. `single` with `of_axis` true has its shift and
    /// widths in µs or keV, for a time-of-flight or an energy-dispersive pattern; without, in
    /// degrees 2θ. With `pulse` true too, in a time-of-flight pattern, it has `rise_h_k_l` and
    /// `fall_h_k_l` (1/µs), which add to the rates of the pulse. With `sides` 1, where the shape is a
    /// pseudo-Voigt with a rule for eta, `fwhm_h_k_l` and `eta_h_k_l` add to the FWHM and to eta,
    /// which stays between 0 and 1; `sides` 2 is for a split shape, whose high half has
    /// `fwhm_right_h_k_l` and `eta_right_h_k_l`. A `form` of `correlated_strain`
    /// has the coefficients of h², k², l², kl, hl and hk in what 1/d² (Å⁻²) gains by one unit of
    /// the component, with the symmetry of the phase. The parts of `directed_strain` add their
    /// variances of Δd/d, `strain_variance1`, …, by the angle φ to a lattice vector (`stretch`
    /// cos⁴ φ, `cosine` cos² φ), `uniform` or by the indices as in LaNi5 (`l4`, `h2l2_k2l2`,
    /// `h2k2_k2l2`, `h2k2_plus_k2l2_over_n2`, `h2k2`); `harmonic_strain` has Δd/d itself as
    /// harmonics up to the even `order`; of these strains a phase takes one. `time_of_flight` makes the
    /// pattern that of a neutron bank at the angle `two_theta` (degrees): the positions of its data,
    /// excluded regions, bins, background points and plots are then times in µs. A pattern of
    /// angles gets one with its data, by load_data. `energy_dispersive` is the X-ray detector at the
    /// angle `two_theta` of a pattern of energies, whose places are all in keV; it comes and goes
    /// with its data, by load_data, as `pair_distribution` does for a G(r), and here only its angle, `spectrum` ([keV, photons per keV]), `curve` and
    /// `absorption` change. `curve` is a factor of the spectrum with `terms` parameters
    /// `pattern/spectrum/i` over `range` (keV, or µs for the same key of `time_of_flight`), to refine. The `coefficients` of that are [keV, 1/mm], an edge the same energy
    /// twice, and `size_mm` is the radius of a cylinder or the thickness of a plate. A spectrum and
    /// coefficients have to cover the data. `intensities` is a list, loaded by load_data; here only
    /// its `kind`, `half_wavelength` and `flipping` (the beam of flipping ratios) change. A list of a crystal takes `extinction`, whose
    /// model `anisotropic` has six coefficients, or `becker_coppens` as the only other correction; one of a powder takes
    /// absorption in a capillary and texture.
    corrections: Option<Vec<Value>>,
    /// Adds the widths of the instrument from a file, in place of those of another file.
    resolution: Option<ResolutionName>,
    /// Gives a time-of-flight pattern the zero, difC, difA, difB and angle of its resolution file, which
    /// list_models shows as `calibration_in_file` where they differ from its own: {} or, to
    /// replace refined values too, {"refined": true}.
    calibration: Option<CalibrationName>,
    background: Option<BackgroundName>,
    /// A measured background (2θ, time or energy, intensity), as of an empty holder, that is scaled and added to
    /// the others in place of another measured one.
    background_file: Option<PathBuf>,
    /// Symmetry operations such as "-x,y+1/2,-z" for the phase, in place of those of its CIF; an
    /// empty list returns to the CIF.
    symmetry: Option<Vec<String>>,
    intensities: Option<IntensitiesName>,
    /// Replaces all scattering curves given for atoms of the phase, by label: as list_models shows
    /// them. Not for neutrons.
    form_factors: Option<BTreeMap<String, Value>>,
    /// Replaces all scattering lengths (fm) given for atoms of the phase, by label: a number, or
    /// [real, imaginary]; an atom left out has that of the table. For neutrons only.
    scattering_lengths: Option<BTreeMap<String, Value>>,
    /// Replaces all atoms of the phase, in every pattern that has it, that are spread over a sphere
    /// about their site or through a body, by label:
    /// the start of `radius` (Å) and the highest `order` of the harmonics of the density on it,
    /// or a `ball`, a `thinning_ball` (density as (1 - r/radius)²), an `ellipsoid` or a `cylinder` with semi-axes in Å, `z` and `x` being the
    /// lattice vectors along its last axis and towards its first.
    /// Adds <phase>/<atom>/radius and the shell_… that the symmetry of the site allows, or
    /// radius_1 to radius_3 and length; the occupancy is then the number of atoms in it.
    shells: Option<BTreeMap<String, Value>>,
    /// The layers of the phase and how they follow each other, in every pattern that has it, or
    /// "none": a perfect crystal. The cell is then that of one layer, a and b in its plane, and
    /// the space group that of a single layer. `layers` name their atoms; each of the
    /// `transitions` has the `probability` that `to` comes after `from` (one of the same `from`
    /// has none: it takes the rest), the `shift` between the origins of the two in cell edges,
    /// and `spread`, the mean square deviation (Å²) from it in the plane and normal to it, or six
    /// numbers U11, U22, U33, U23, U13, U12 as of an atom in a CIF.
    /// `count` is "infinite", {"exactly": n} or {"mean": n} layers in a crystal. The parameters
    /// are <phase>/stacking_1_probability, _x, _y, _z, _spread and _spread_normal
    /// (_spread_11 to _spread_12 of six numbers) of transition 1
    /// and <phase>/layers of a mean, and start with the numbers given. `average`, {"cell": [a, b,
    /// c, α, β, γ], "group": "R -3 m"} or {"cycle": [1, 2], "group": …} with transitions that
    /// repeat, is the crystal whose reflections are marked; it does not change the pattern.
    /// `width`, [120, 80], gives the layers mean widths (Å) along a and in their plane normal to
    /// it, <phase>/layer_width_a and _b; pictures and rods of `layers` leave it out. `texture`,
    /// {"axis": "scattering_vector" of a flat plate or "spindle" of a capillary, "march": 0.8}, is
    /// for layers that lie flat (below 1) or upright, <phase>/layer_march; those leave it out too.
    faults: Option<Value>,
    /// Replaces f′ and f″ of the phase. Not for neutrons.
    anomalous: Option<AnomalousName>,
    /// Whether the phase has <phase>/U, V, W, X and Y, which add to the widths of the pattern; over
    /// energies sigma0 to gamma1; in time of flight sigma0 to gamma2, the alpha, beta and kappa of the pulse and the absorption,
    /// which add to theirs. With those of every phase free, those of the pattern have to be fixed.
    own_widths: Option<bool>,
    /// Whether a fit by "rietveld" takes the intensities of the phase from the data, as a Le Bail
    /// fit does, and those of the other phases from their structure: for an impurity with a known
    /// cell and unknown atoms. There are no weight fractions then.
    lebail: Option<bool>,
    /// What an extraction of the intensities of the phase leaves as it is and how it divides
    /// overlaps, in place of what was said before; {} takes every intensity from the data. Any of
    /// `region` [low, high] on the axis of the pattern: only reflections there are taken from the
    /// data; `only` "main", "satellites" or "magnetic"; `listed` [[1, 0, 0]], only these and their equivalents;
    /// `held`, areas that stay as given, [{"hkl": [1, 0, 0], "area": 25.5}], with those of all
    /// equivalents in one; reflections outside `region`, `only` or `listed` and not among `held`
    /// have none; `start`, areas or multiplicity times |F|² in any unit and of the form of `held`:
    /// reflections at one place keep this ratio, equal areas without it; `overlap` {"within": 0.3, "spread": 1.4}:
    /// neighbours nearer than 0.3 FWHM have |F|² that are alike within 1.4 times their mean, or
    /// {"within": 0.3, "weight": 1.0}: the closer they are the more alike, against what the data
    /// say of each, as with Restraint_Weight in the Pawley program of FullProf.
    extraction: Option<Value>,
    /// Replaces the particle diameters (µm) of the pattern, by phase: {"A": 28.0, "B": 5.0}. They
    /// correct the weight fractions of a mixture for microabsorption and change no fit; give every
    /// phase one, or an empty object for no correction. Not for neutrons.
    particle_um: Option<BTreeMap<String, f64>>,
    /// The magnetic structure of the phase in every neutron pattern, as list_models shows it, or
    /// "none". Moments (μ_B) are given in one of three ways: by atom ("atoms"), as coefficients of
    /// basis vectors ("modes"), or with those of a representation as the tool representations
    /// numbers them ("representations", `vectors` left out for a first choice of them, with
    /// `irreps` and `sublattices` if that tool was given them). The moment
    /// in the cell at R is real·cos(2πk·R) + imaginary·sin(2πk·R), along unit vectors parallel to
    /// a, b and c. An atom with `form` "spherical" has a size and angles in degrees as parameters in
    /// place of components (x along a, y in the plane of a and b, z across it; theta from z, phi
    /// from x towards y) and takes `real` and `imaginary` as {"size", "theta", "phi"} too.
    /// With `form` "helix" the two parts stay at right angles: `size` of the real one, `isize` of
    /// the imaginary one, `theta` and `phi` of the axis across both and `chi`, the turn about it,
    /// and a moment may be given as {"size", "isize", "theta", "phi", "chi"}; for one atom of a
    /// circular helix chi is only the phase and stays fixed. Change `form` ("components" for
    /// neither) in the structure as shown to change between them with the moment kept.
    /// `form_factor` is one as shown, an ion of a table file with c₂ of ⟨j₂⟩, or a curve of
    /// one's own as pairs of sin θ/λ (Å⁻¹) and value that reach every magnetic reflection, a
    /// Slater density or orbitals; exponents zeta are in Å⁻¹. `axes` of orbitals are z and x as
    /// lattice vectors, or labels of the atoms they point to (the nearest one, or "O1 x,y,z+1").
    /// `multipoles` add to its density.
    /// Give those of the numbers that stay as list_models shows them.
    magnetic: Option<Value>,
    /// Waves of occupancy, position, displacement parameters and moment along the phase in every
    /// pattern, and atoms that are there for a part of a wave alone, as list_models shows them, or
    /// "none"; in place of `magnetic`, not beside it. The atoms of the phase are the
    /// average structure. Harmonic n (from 1, in the order of each list) adds cosine·cos(2πn x₄) +
    /// sine·sin(2πn x₄), x₄ = k·r, with r the average position of the atom and not its cell R as
    /// in `magnetic`: the same moment there has real + i·imaginary = (cosine + i·sine)·exp(-2πi
    /// k·x). `occupancy` has [cosine, sine], `position` parts of a, b and c, `moment` μ_B along
    /// unit vectors parallel to them, for neutrons alone, and `displacement` Å², one number for an
    /// isotropic atom, u11 u22 u33 u23 u13 u12 for an anisotropic one. With a `crenel` an atom is
    /// there only for x₄ from centre - width/2 to centre + width/2 (in periods), its occupancy
    /// being that inside, and item n of its `position` and `displacement` is multiplied by the
    /// Legendre polynomial Pₙ of what goes from -1 to 1 across it (g/Mn1/crenel_centre,
    /// crenel_width, x_l1, uiso_l1); its `along`, [1, 1] with two wave vectors, puts x₄ + x₅ in
    /// the place of x₄. `operations` generate the superspace
    /// group ("-x1,x2+1/2,-x3,-x4,1", the last item 1 or -1 for time reversal); without x4 they
    /// have to be the space group of the phase. `period` is {"incommensurate": {"order": 1}},
    /// with satellites up to that order, or {"commensurate": {"phase": 0}}, with x₄ = k·r + phase
    /// and k fixed. With `further_waves`, one or two more vectors k₂ and k₃ of an incommensurate
    /// structure, x₅ = k₂·r and x₆ = k₃·r, the operations have 5 or 6 coordinates
    /// before that of time reversal, harmonic n goes with sums such as x₄ + x₅ that item n of
    /// `harmonics` counts ([[1, 0], [0, 1], [1, 1]]; by itself [1, 0] and [0, 1]), `order` is the
    /// largest sum of the |n| of a satellite, and k₂ is g/kx_2 to kz_2. `satellites` ([[1, 0],
    /// [0, 1]], or [[1], [3]] with one vector) keeps in a pattern only these of them and those that
    /// symmetry takes them to. Only numbers that these operations leave free become parameters
    /// (g/Mn1/x_c1).
    /// `form_factor` and `multipoles` of a `moment` are as in `magnetic`, the same all along the
    /// wave, with the coefficients g/Mn1/multipole_2_0 that the symmetry at every x₄ allows.
    modulated: Option<Value>,
    /// Replaces all restraints of the project, one text each: "A: Si - O = 1.61 ± 0.01" for a
    /// distance in phase A, "A: O - Si - O x,-y,z = 109.5 ± 1" for the angle at the second atom,
    /// "A: Si - O minus Al - O = 0 ± 0.02" for the difference of two distances,
    /// "A: moment Fe1 = 4 ± 0.1" for the size of a magnetic moment (μ_B),
    /// "sum: 1 A/Si/occ + 1 A/Al/occ = 1 ± 0.01" for parameters. An atom takes a symmetry
    /// operation, as the tool geometry writes them.
    restraints: Option<Vec<String>>,
    /// Whether the restraints count by the reduced χ² of the patterns, as in FullProf, so that they
    /// hold as tightly against data whose misfit is larger than their σ says.
    restraints_by_chi2: Option<bool>,
    /// Replaces all rigid bodies of the project, each as list_models shows it. With `along` and
    /// `beside` the body is made from its atoms where they stand now. One given back unchanged
    /// keeps its parameters; those of a new or changed one start from its numbers.
    bodies: Option<Vec<Value>>,
}

/// The intensities of the phase: from its atoms, or fixed ones in their place.
#[derive(Debug, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case", deny_unknown_fields)]
enum IntensitiesName {
    Atoms,
    /// Two title lines, then h k l, multiplicity and value on each line.
    File {
        path: PathBuf,
        amount: AmountName,
    },
    List {
        amount: AmountName,
        reflections: Vec<ReflectionName>,
    },
}

#[derive(Clone, Copy, Debug, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
enum AmountName {
    /// Areas as a Le Bail fit gives them, with the corrections in them.
    Area,
    /// Multiplicity times |F|².
    Strength,
    /// |F| of the conventional cell.
    Amplitude,
    /// |F| of the primitive cell, and of one half of it where there is a centre of symmetry.
    ReducedAmplitude,
}

#[derive(Clone, Copy, Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct ReflectionName {
    hkl: [i32; 3],
    /// How many equivalent reflections it stands for, Friedel mates among them.
    multiplicity: u32,
    value: f64,
}

impl From<AmountName> for Amount {
    fn from(name: AmountName) -> Self {
        match name {
            AmountName::Area => Self::Area,
            AmountName::Strength => Self::Strength,
            AmountName::Amplitude => Self::Amplitude,
            AmountName::ReducedAmplitude => Self::ReducedAmplitude,
        }
    }
}

#[derive(Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct AskedCorrelations {
    /// The current snapshot if left out.
    revision: Option<u64>,
    /// Only pairs whose correlation is at least this, whatever its sign; 0.5 if left out.
    above: Option<f64>,
    /// Also the whole matrix, in the order of `names`.
    #[serde(default)]
    matrix: bool,
}

#[derive(Clone, Copy, Debug, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
enum MapName {
    /// Fo − Fc
    Difference,
    /// Fo
    Observed,
    /// Fc
    Calculated,
    /// 2Fo − Fc
    Double,
    /// Fo²: the vectors between the atoms, also from the intensities of a Le Bail fit
    Patterson,
    /// Fc²
    PattersonCalculated,
}

/// The coefficients of a map in a text file, one line for each reflection; lines that begin with # or
/// ! are left out. The unique reflections are enough, and more are averaged by the group. Or a map
/// itself, as of maximum entropy, when the path ends in .pgrid, .ggrid, .grd, .ccp4, .map or .mrc:
/// only `scale` goes with it, and the map has its own step and all its reflections.
#[derive(Clone, Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct AskedCoefficients {
    path: PathBuf,
    /// The names of the columns: h, k, l, A and B for F = A + iB, Fo, Fc, phase (degrees), sigma of
    /// |F|, and - for one that is not used. `h k l A B` if left out, which are summed as they are;
    /// with Fo or Fc `kind` says what is summed.
    columns: Option<String>,
    /// F(000); 0 if left out.
    f000: Option<f64>,
    /// What F(000) and all coefficients, or the values of a map, are times; 1 if left out.
    scale: Option<f64>,
}

#[derive(Clone, Debug, Default, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct AskedMap {
    /// Of these coefficients in place of those of a pattern, which is then not named.
    from: Option<AskedCoefficients>,
    /// difference if left out
    kind: Option<MapName>,
    /// Of the magnetic moment (μB/Å³) in place of the electrons or nuclei; the phase needs a
    /// magnetic structure. Moments that repeat after several cells have a map of all of them.
    #[serde(default)]
    moment: bool,
    /// The direction [u, v, w] in the cell along which the moment is shown; that of the largest
    /// moment if left out.
    along: Option<[f64; 3]>,
    /// Leaves out reflections of a smaller d (Å).
    d_min: Option<f64>,
    /// Leaves out reflections of a larger d (Å).
    d_max: Option<f64>,
    /// Leaves out reflections whose |F| is less than this many of its esds.
    sigmas: Option<f64>,
    /// The largest distance of grid points (Å); a quarter of the smallest d if left out.
    step: Option<f64>,
    /// How many peaks and holes to look for; 20 if left out.
    peaks: Option<usize>,
}

impl AskedMap {
    fn synthesis(&self) -> Result<Synthesis, String> {
        let usual = Synthesis::default();
        Ok(Synthesis {
            of: density::map_of(self.moment, self.along)?,
            kind: match self.kind {
                None => usual.kind,
                Some(MapName::Difference) => MapKind::Difference,
                Some(MapName::Observed) => MapKind::Observed,
                Some(MapName::Calculated) => MapKind::Calculated,
                Some(MapName::Double) => MapKind::Double,
                Some(MapName::Patterson) => MapKind::Patterson,
                Some(MapName::PattersonCalculated) => MapKind::PattersonCalculated,
            },
            d_min: self.d_min,
            d_max: self.d_max,
            sigmas: self.sigmas,
            step: self.step,
            peaks: self.peaks.unwrap_or(usual.peaks),
        })
    }
}

#[derive(Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct AskedDensity {
    /// The current snapshot if left out.
    revision: Option<u64>,
    /// Not needed when there is only one.
    pattern: Option<String>,
    /// Not needed when there is only one.
    phase: Option<String>,
    map: Option<AskedMap>,
    /// A plane through the map, whose contour lines are added to the answer as a picture.
    section: Option<AskedSection>,
}

#[derive(Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct AskedReflections {
    /// The current snapshot if left out.
    revision: Option<u64>,
    /// Not needed when there is only one.
    pattern: Option<String>,
    /// All if left out.
    phase: Option<String>,
    /// From this position, in the units of the pattern.
    min: Option<f64>,
    /// Up to this position.
    max: Option<f64>,
    /// At most this many, from the lowest position on; 50 if left out.
    most: Option<usize>,
}

#[derive(Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct AskedPairs {
    /// The current snapshot if left out.
    revision: Option<u64>,
    /// Not needed when there is only one.
    pattern: Option<String>,
    /// All if left out.
    phase: Option<String>,
    /// The longest distance in Å, at most 50; if left out the end of the data, but not beyond 20.
    reach: Option<f64>,
    /// At most this many, from the shortest distance of each phase on; 50 if left out.
    most: Option<usize>,
}

#[derive(Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct Geometry {
    /// The current snapshot if left out.
    revision: Option<u64>,
    /// The longest distance in Å, at most 5; 2.5 if left out.
    reach: Option<f64>,
    /// Å. With one, `restraints` in the answer has the distances as set_model takes them, each
    /// held to its present value.
    sigma_distances: Option<f64>,
    /// Degrees, the same for the angles.
    sigma_angles: Option<f64>,
}

/// One of `draw`, `rod`, `image` and `structure`.
#[derive(Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct AskedLayers {
    /// The current snapshot if left out.
    revision: Option<u64>,
    /// Not needed when there is only one.
    phase: Option<String>,
    /// The pattern whose radiation and values count; the first that has the phase if left out.
    pattern: Option<String>,
    /// An order of layers with the probabilities of the transitions.
    draw: Option<layers::Draw>,
    /// With `draw`: the revision of the current snapshot, to give the phase this order in place of
    /// its number of layers. One step of the history.
    base_revision: Option<u64>,
    /// The intensity along h k l.
    rod: Option<layers::Rod>,
    /// A plane of reciprocal space.
    image: Option<layers::Image>,
    /// The atoms of one stack as a structure without symmetry; needs `path`.
    structure: Option<layers::Structure>,
    /// Writes the rod (.txt, .csv), the picture (.png, .bmp, or its numbers as .txt) or the structure
    /// (.cif, .vesta, or .fst for FullProf Studio) to a new file in the project folder or the
    /// export folder.
    path: Option<PathBuf>,
}

/// Where a map has one value; of the difference map of the phase if no map is named.
#[derive(Clone, Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct AskedSurface {
    /// A Fourier map. It has a surface at −level too.
    density: Option<AskedMap>,
    /// For a Fourier map; not needed when there is only one.
    pattern: Option<String>,
    /// In the place of a Fourier map what an ion meets, as for the tool valence_map; revision and
    /// phase are those of the structure.
    valence_map: Option<landscape::Asked>,
    /// In the unit of the map; if left out one that suits it, which the answer names.
    level: Option<f64>,
}

#[derive(Clone, Debug, Default, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct AskedStructure {
    /// The current snapshot if left out.
    revision: Option<u64>,
    /// Not needed when there is only one.
    phase: Option<String>,
    /// The structure of the best run that the last search has done so far, not that of a snapshot.
    #[serde(default)]
    best_run: bool,
    /// The structure at the latest step of the refinement that is running, or of the file that a
    /// running sequence is at.
    #[serde(default)]
    running: bool,
    /// The axis that points at the eye; a little beside a if no view is given.
    along: Option<Along>,
    /// [u, v, w] of the direction that points at the eye.
    direction: Option<[f64; 3]>,
    /// [h, k, l] of the planes that are seen from above.
    plane: Option<[f64; 3]>,
    /// The longest bond in Å, at most 10, 0 for none; the covalent radii decide if left out.
    longest_bond: Option<f64>,
    /// Pairs of elements whose bonds are left out, such as [["Ba", "O"]].
    #[serde(default)]
    without_bonds: Vec<[String; 2]>,
    /// Along a, b and c; if left out those after which moments and waves repeat.
    cells: Option<[usize; 3]>,
    /// In the place of cells what is drawn along a, b and c, fractional, such as
    /// [[-0.5, 0.5], [0, 1], [0, 2]].
    range: Option<[[f64; 2]; 3]>,
    /// The surface of a map in the picture.
    surface: Option<AskedSurface>,
    /// Factor on the radii of the balls, 0.1 to 2; if left out 1, and 0.35 with a surface, which
    /// they would hide.
    ball_size: Option<f64>,
    /// The ellipsoid that holds an atom half of the time, in the place of its ball.
    #[serde(default)]
    ellipsoids: bool,
    /// Arrows for the moments, if there are any; drawn if left out.
    moments: Option<bool>,
    /// Å for 1 μB; the longest arrow has 2 Å if left out.
    moment_length: Option<f64>,
    /// The curve that a turning moment goes along from cell to cell.
    #[serde(default)]
    envelopes: bool,
    /// Arrows from the average places to where the waves put the atoms, which are then drawn at
    /// the average places.
    #[serde(default)]
    displacements: bool,
    /// Å for 1 Å; the longest arrow has 2 Å if left out.
    displacement_length: Option<f64>,
    /// What one symmetry mode or one representation alone does to the atoms, as `displacements` of
    /// a structure without the others.
    mode: Option<AskedMode>,
    /// Labels or elements of the atoms in the middle of polyhedra; their corners are the atoms
    /// bound to them, also those of bonds left out.
    #[serde(default)]
    polyhedra: Vec<String>,
    /// Label of an atom whose neighbours are listed.
    around: Option<String>,
    /// Pixels, 200 to 2000; 900 if left out.
    width: Option<u32>,
    /// Pixels, 200 to 2000; 700 if left out.
    height: Option<u32>,
}

/// Give one of the two.
#[derive(Clone, Debug, Default, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct AskedMode {
    /// Names of amplitudes of the phase, such as ["Q1"] for the parameter <phase>/amplitude_Q1.
    /// Each has its value, or 1 where that is 0, and the others are 0.
    #[serde(default)]
    amplitudes: Vec<String>,
    /// Displacements that a wave vector allows in one representation, whatever the model has.
    representation: Option<AskedBasis>,
}

#[derive(Clone, Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct AskedBasis {
    /// Propagation vector in reciprocal lattice units.
    k: [f64; 3],
    /// From 1, in the order of the tool representations.
    number: usize,
    /// Labels; all atoms if left out.
    #[serde(default)]
    atoms: Vec<String>,
    /// From 1, in the order of the tool representations with `displacements`, for one atom. Each
    /// has the coefficient 1. If left out the first one of each orbit.
    #[serde(default)]
    vectors: Vec<usize>,
    /// As for the tool representations.
    irreps: Option<irreps::Source>,
    /// As for the tool representations, for one atom.
    #[serde(default)]
    sublattices: Vec<[f64; 3]>,
}

impl AskedMode {
    fn read(self, server: &Server) -> Result<Mode, String> {
        match (self.amplitudes.is_empty(), self.representation) {
            (false, None) => Ok(Mode::Amplitudes(self.amplitudes)),
            (true, Some(own)) => {
                let irreps = own
                    .irreps
                    .map(|source| source.read(|path| text(server, path)));
                Ok(Mode::Representation(Basis {
                    wave: own.k,
                    number: own.number,
                    atoms: own.atoms,
                    vectors: own.vectors,
                    own: magnetic::Own {
                        irreps: irreps.transpose()?,
                        sublattices: own.sublattices,
                    },
                }))
            }
            _ => Err("a mode is given by `amplitudes` or by `representation`".into()),
        }
    }
}

impl AskedStructure {
    fn choice(&self) -> Result<structure::Choice, String> {
        let known = structure::Choice::default();
        Ok(structure::Choice {
            longest: self.longest_bond,
            without: self.without_bonds.clone(),
            part: match (self.cells, self.range) {
                (Some(_), Some(_)) => return Err("give cells or range, not both".into()),
                (Some(cells), None) => Some(Part::Cells(cells)),
                (None, range) => range.map(Part::Range),
            },
            size: structure::ball_size(self.ball_size, self.surface.is_some()),
            ellipsoids: self.ellipsoids,
            moments: self.moments.unwrap_or(known.moments),
            moment_length: self.moment_length,
            envelopes: self.envelopes,
            displacements: self.displacements || self.mode.is_some(),
            displacement_length: self.displacement_length,
            polyhedra: self.polyhedra.clone(),
        })
    }

    fn sight(&self) -> Result<Sight, String> {
        sight(
            [self.width, self.height],
            (self.along, self.direction, self.plane),
        )
    }
}

pub fn sight(
    [width, height]: [Option<u32>; 2],
    (along, direction, plane): (Option<Along>, Option<[f64; 3]>, Option<[f64; 3]>),
) -> Result<Sight, String> {
    let size = [width.unwrap_or(900), height.unwrap_or(700)];
    let eyes = [
        along.map(Eye::Axis),
        direction.map(Eye::Direction),
        plane.map(Eye::Plane),
    ];
    let mut eyes = eyes.into_iter().flatten();
    let eye = eyes.next().map(Eye::check).transpose()?;
    if eyes.next().is_some() {
        return Err("give one of along, direction and plane".into());
    }
    Sight::new(eye, size)
}

#[derive(Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct AskedPolyhedra {
    /// The current snapshot if left out.
    revision: Option<u64>,
    /// Not needed when there is only one.
    phase: Option<String>,
    /// Label or element of the atoms in the middle; every atom if left out.
    centre: Option<String>,
    /// Labels or elements of the corners; every neighbour if left out.
    #[serde(default)]
    corners: Vec<String>,
    /// The longest distance to a corner in Å, at most 5; 2.5 if left out.
    reach: Option<f64>,
    /// Gives with each pair of elements how its distances are spread, in intervals of this many Å:
    /// where each begins and how many of the cell are in it.
    step: Option<f64>,
}

#[derive(Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct AskedValences {
    /// The current snapshot if left out.
    revision: Option<u64>,
    /// Not needed when there is only one.
    phase: Option<String>,
    /// By element or by the label of an atom, such as { "La": 3, "B1": -1 }; those left out have the
    /// charge that the CIF gives. An atom with 0 takes no part.
    #[serde(default)]
    charges: BTreeMap<String, i32>,
    /// "La3+ O2- 2.172 0.37": cation, anion, r0 and b in Å; b is 0.37 if left out. These go before
    /// those of the table.
    #[serde(default)]
    pairs: Vec<String>,
    /// CIF with bond valence parameters as the IUCr publishes them, or lines of text with ions,
    /// "Li+ 0.1 0.59 4" (softness in 1/eV, radius in Å, number of bonds; an anion without the last),
    /// from which r0 and b follow by the softBV rule, and with pairs as above. This program has none
    /// itself.
    table: Option<PathBuf>,
    /// The longest bond in Å, at most 6; 4.5 if left out.
    reach: Option<f64>,
}

#[derive(Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct AskedSurvey {
    base_revision: u64,
    /// CIFs; one that cannot be read does not stop the others.
    files: Vec<PathBuf>,
    /// As for bond_valences, for all files; atoms that a structure does not have do no harm.
    #[serde(default)]
    charges: BTreeMap<String, i32>,
    /// As for bond_valences. Without these and `table` only charges and the ion that may move are
    /// found.
    #[serde(default)]
    pairs: Vec<String>,
    /// As for bond_valences.
    table: Option<PathBuf>,
    /// Make the map of valence_map for each, which takes seconds or minutes per structure.
    #[serde(default)]
    map: bool,
    /// The ion of the maps, such as "Li+"; in each the one that may move if left out.
    #[serde(default)]
    ion: String,
    /// As for valence_map, like the following ones.
    #[serde(default)]
    wells: Vec<String>,
    #[serde(default)]
    energy: bool,
    #[serde(default)]
    radii: BTreeMap<String, f64>,
    screening: Option<f64>,
    reach: Option<f64>,
    step: Option<f64>,
    above: Option<f64>,
}

#[derive(Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct PlaceMagneticGroup {
    /// BNS number, OG number or BNS symbol, as in magnetic_group.
    group: String,
    /// Not needed when there is only one.
    phase: Option<String>,
    /// Propagation vector in reciprocal lattice units; that of the phase, or 0 0 0, if left out.
    k: Option<[f64; 3]>,
}

#[derive(Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct Representations {
    /// Not needed when there is only one.
    phase: Option<String>,
    /// Label of an atom of the phase; its symmetry equivalents belong to it.
    atom: String,
    /// Propagation vector in reciprocal lattice units.
    k: [f64; 3],
    /// Of shifts of the atoms, which are polar vectors, in place of moments. `position` of a
    /// vector is then the same as a wave of `position` in `modulated`, of a shift of 1 Å.
    #[serde(default)]
    displacements: bool,
    /// Irreducible representations of a table of one's own in place of those of this program: a
    /// JSON file or an input file of BasIreps (.smb) in the folder, or the JSON. They are numbered as they stand there.
    irreps: Option<irreps::Source>,
    /// Positions of the atom and its equivalents, in the order and the cells wanted. Those left
    /// out come after them.
    #[serde(default)]
    sublattices: Vec<[f64; 3]>,
}

#[derive(Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct ResolutionName {
    /// An instrumental resolution file of FullProf (.irf).
    path: PathBuf,
    /// The kind of the file, as Res in a control file of FullProf.
    res: i32,
    /// Which bank of the file, from 0.
    #[serde(default)]
    bank: usize,
    /// Those of the file where it holds one law for each.
    wavelengths: Option<[f64; 2]>,
}

#[derive(Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct CalibrationName {
    /// Values that are free or that the last refinement found, too.
    #[serde(default)]
    refined: bool,
}

#[derive(Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct FindBackground {
    base_revision: u64,
    /// Not needed when there is only one.
    pattern: Option<String>,
    /// The range, in the unit of the axis; the whole pattern if left out.
    from: Option<f64>,
    to: Option<f64>,
    /// At most so many points, from 2 to 100; 15 if left out.
    points: Option<usize>,
    /// A part whose lowest data stand above those of its neighbours by more than this share of the
    /// height of the pattern lies within a peak; 0.02 if left out.
    threshold: Option<f64>,
}

/// Replaces the whole background of the pattern.
#[derive(Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct BackgroundName {
    /// Terms of the polynomial, at most 100.
    terms: usize,
    /// Parts on top of it, as list_models shows them. The fwhm and eta of a broad peak are one
    /// number, or two, of the side of low x and of the other.
    #[serde(default)]
    parts: Vec<Value>,
    /// Shortest wave, in points, that a Fourier filter takes from what the fit leaves; it has to
    /// be much longer than a peak is wide.
    filter: Option<usize>,
    /// A fit keeps the background from going below this value anywhere; not with a filter.
    least: Option<f64>,
}

#[derive(Clone, Copy, Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct LineName {
    /// Å
    wavelength: f64,
    /// Integrated intensity, 1 if absent. Only the ratios between the lines matter.
    weight: Option<f64>,
    /// Full width at half maximum in Å, 0 (sharp) if absent.
    width: Option<f64>,
}

#[derive(Clone, Copy, Debug, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
enum AxialName {
    None,
    Start([f64; 2]),
}

#[derive(Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct AnomalousName {
    /// f′ and f″ of the atoms not in `sites`: those of the built-in table, or 0.
    table: bool,
    /// [f′, f″] (electrons) by atom label: {"Pb1": [[-4.0, 8.5]]} for all emission lines, or one
    /// pair for each line.
    #[serde(default)]
    sites: BTreeMap<String, Vec<[f64; 2]>>,
}

#[derive(Clone, Copy, Debug, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
enum RadiusName {
    None,
    Mm(f64),
}

#[derive(Clone, Copy, Debug, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case", deny_unknown_fields)]
enum SamplingName {
    Point,
    Bins { width: f64 },
}

#[derive(Clone, Copy, Debug, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case", deny_unknown_fields)]
enum RadiationName {
    Neutron,
    /// Scattered once, by the electrostatic potential.
    Electron,
    XRay {
        /// The fraction p of the factor p + (1 - p) cos²2θ; "corrected" for data that are corrected
        /// already, which is 1; or `{"monochromator": 26.6, "mosaic": 1}` for a crystal at that 2θ
        /// in the beam of an unpolarized tube, from which p follows.
        polarization: PolarizationValue,
    },
}

#[derive(Clone, Copy, Debug, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
enum WeightingName {
    Sqrt,
    Unit,
    /// From the calculated pattern.
    Likelihood,
    /// For a list of intensities: the mean of the σ² of all for each.
    Common,
    /// For a list of intensities: its σ² times the reduced χ² that its own intensities have in the
    /// result.
    Chi2,
    /// The scheme WGHT of SHELXL, of which only a list of intensities has c and e:
    /// 1/w = (σ² + (aP)² + bP + d + e sin θ/λ) / q, P = f max(I, 0) + (1 - f) I_calc; q is 1, or
    /// exp(c s²) for c > 0 and 1 - exp(c s²) for c < 0, with s = sin θ/λ.
    Shelx {
        a: f64,
        #[serde(default)]
        b: f64,
        #[serde(default)]
        c: f64,
        #[serde(default)]
        d: f64,
        #[serde(default)]
        e: f64,
        /// Without it 1/3.
        f: Option<f64>,
    },
}

#[derive(Clone, Copy, Debug, Default, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
enum MethodName {
    #[default]
    Rietveld,
    /// The intensities are fitted without a structure. Scales, atoms and what else they alone
    /// determine are held in this fit and stay refined for the next one.
    LeBail,
}

impl From<MethodName> for Method {
    fn from(name: MethodName) -> Self {
        match name {
            MethodName::Rietveld => Self::Rietveld,
            MethodName::LeBail => Self::LeBail,
        }
    }
}

#[derive(Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct Refine {
    base_revision: u64,
    #[serde(default)]
    method: MethodName,
}

#[derive(Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct JobId {
    job: u64,
}

#[derive(Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct Progress {
    job: u64,
    /// Number of the first file of a sequence to show in full, or of survey_structures, from 1.
    first_file: Option<usize>,
    /// Number of a cell that index found, from 1: then the peaks come with the indices that this
    /// one gives them, instead of those of the best. Of propagation_vector, number of a solution.
    cell: Option<usize>,
    /// Of a sequence, what the slopes in `summary` are by: "file number", or a name in `x_axis` or
    /// `from_file`, such as "temperature (K)"; what is in `x_axis` if left out.
    against: Option<String>,
}

#[derive(Clone, Debug, Default, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct Which {
    /// Of this refinement, also when it did not converge. The last one is kept, and the last
    /// that made a snapshot.
    job: Option<u64>,
    /// With `job`, that of a sequence: the number of one of its files, from 1.
    file: Option<usize>,
    /// Of this snapshot. Without `job` and `revision` it is the last refinement.
    revision: Option<u64>,
}

#[derive(Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct PointAt {
    /// Its full name, as in list_parameters.
    parameter: Option<String>,
    /// Not needed when there is only one.
    pattern: Option<String>,
    /// Lower end of the range: 2θ in degrees, time of flight in µs, energy in keV or number of a
    /// reflection.
    min: Option<f64>,
    max: Option<f64>,
    /// One line, at most 200 characters.
    words: String,
}

#[derive(Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct Compare {
    from: u64,
    to: u64,
}

#[derive(Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct Revert {
    base_revision: u64,
    /// The snapshot to make current again. Those since then stay in the history.
    revision: u64,
}

#[derive(Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct Step {
    base_revision: u64,
}

#[derive(Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct RunSequence {
    base_revision: u64,
    #[serde(default)]
    method: MethodName,
    /// The data files, in order; left out with `list`.
    #[serde(default)]
    files: Vec<PathBuf>,
    /// Text file that names the data files instead, one in each line, with its temperature if it
    /// has one: "run_1.xye T=5K", "run_1.xye 5" (K) or "run_1.xye P=2GPa". They are looked for
    /// beside the list. With `others`, whose files are then left out, a line names a file of each
    /// pattern.
    list: Option<PathBuf>,
    /// Of each NXazint1d file with more than one frame: "all" (the default), "3", "2 to 9" or
    /// "1 to 500 by 10". Each frame is fitted like a file.
    frames: Option<String>,
    /// The pattern whose data they replace; not needed when there is only one.
    pattern: Option<String>,
    /// Files of further patterns, as many for each: the first ones are refined together, then the
    /// second ones, and so on, each pattern with its own instrument and corrections. A pattern
    /// that is not named keeps its data. What their NXazint1d files say of each frame has the
    /// pattern before the name, as "far/sample/temperature (K)".
    #[serde(default)]
    others: Vec<FilesOfPattern>,
    /// Where each file starts: at the result of the last accepted one, or at the current values.
    #[serde(default)]
    start: StartName,
    /// An accepted file gets a warning if its Rwp is above the lowest before it times this; 1.5 if
    /// left out.
    rwp_factor: Option<f64>,
    /// What was different from file to file and is not in the files, such as the temperature. It
    /// comes back with each file and is a column of the table, to plot the parameters against.
    x_axis: Option<ValuesOfFiles>,
    /// Also write a CSV file with a line for each file. At the end the same values go into an
    /// HDF5 (NeXus) file beside it, whose name is in the answer.
    table: Option<PathBuf>,
    /// Keep the calculated pattern at the start and after every iteration of each file, which
    /// `export` then writes with the kind cycles, `job` and `file`.
    #[serde(default)]
    cycles: bool,
}

#[derive(Clone, Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct FilesOfPattern {
    pattern: String,
    /// In order; left out with `list`.
    #[serde(default)]
    files: Vec<PathBuf>,
}

#[derive(Clone, Copy, Debug, Default, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
enum StartName {
    #[default]
    Last,
    Initial,
}

#[derive(Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct TakeSolution {
    base_revision: u64,
    /// The search.
    job: u64,
    /// Its number in the list of job_status; the first, which is the best, if left out.
    solution: Option<usize>,
}

#[derive(Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct Export {
    kind: Kind,
    /// Where to write. A relative path starts from the export folder, or from the project folder
    /// if there is none. Files that this server did not write are never overwritten.
    path: PathBuf,
    /// Of this snapshot instead of the current one; not for a project, which has its history.
    revision: Option<u64>,
    /// For pairs: the longest distance in Å, as for the tool pairs.
    reach: Option<f64>,
    /// For anomalous_difference, which needs it and `pattern`: the pattern to compare with, of the
    /// same phases at a wavelength away from the absorption edge.
    reference: Option<String>,
    /// For cif, density, simulated_crystal, drawing and shape, not needed when there is only one, and for reflections and pairs, all if left out.
    phase: Option<String>,
    /// For reflections in .pow: not as the manual of XLENS has it, but as FullProf writes it, with the
    /// sum over the reflections of a group in the place of its root, the groups numbered from 1
    /// and no widths.
    #[serde(default)]
    fullprof_pow: bool,
    /// For cif, xye, curves, cycles, simulated, simulated_crystal, peaks, reflections and density; not needed when there is only one.
    pattern: Option<String>,
    /// For plot: what is in the picture, as for the tool plot; all of the pattern if left out.
    plot: Option<Plot>,
    /// For density; a difference map if left out.
    map: Option<AskedMap>,
    /// For density: a plane through the map in place of the whole.
    section: Option<AskedSection>,
    /// For series: the number of the job that run_sequence gave. For cycles with `file`: those of
    /// this file of a sequence that was run with `cycles`, in place of the last refinement.
    job: Option<u64>,
    /// For cycles with `job`: the number of the file, from 1.
    file: Option<usize>,
    /// For valence_map, which needs it: as for the tool of that name.
    valence_map: Option<landscape::Asked>,
    /// For drawing: what is in it.
    drawing: Option<AskedDrawing>,
    /// For shape, which needs it: the polyhedra, all with the same number of corners.
    polyhedra: Option<AskedBonds>,
    /// For picture: what is in it, as for the tool structure.
    structure: Option<AskedStructure>,
    /// For picture: a Brillouin zone in the place of the structure, as for the tool brillouin_zone.
    zone: Option<BrillouinZone>,
    /// For simulated; with the seed 1 and the points of the data if left out.
    simulation: Option<AskedSimulation>,
    /// For simulated_crystal, which needs it. `phase` may be left out when there is only one.
    crystal: Option<AskedCrystal>,
    /// For pcr: writes also where FullProf would calculate another curve than this project.
    #[serde(default)]
    anyway: bool,
    /// For archive: a CIF with what a refinement does not know, such as the authors, the
    /// temperature and the instrument. A block named like a pattern or a phase goes to the block of
    /// that, any other to the first; an item that the refinement gives is refused.
    items: Option<PathBuf>,
    /// For archive in .html or .tex: a picture of the structure in PNG or JPEG, for .html also SVG,
    /// for .tex also PDF.
    picture: Option<PathBuf>,
}

#[derive(Clone, Debug, Default, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct AskedDrawing {
    /// Along a, b and c; those after which the waves repeat, at most 12, if left out.
    cells: Option<[usize; 3]>,
    /// The moments, if there are any, if left out.
    arrows: Option<Arrows>,
    /// Å for 1 μB, or for a displacement of 1 Å; the longest arrow is 2 Å if left out.
    length: Option<f64>,
    /// Bonds to draw; none if left out.
    bonds: Option<AskedBonds>,
    /// For .vesta: the name of a map in the folder of the drawing, which VESTA then opens with it.
    /// Write it first as density or valence_map in .grd. The drawing is then of one cell.
    map: Option<String>,
    /// For .fst: draws the ellipses that moments go round from cell to cell, of atoms with one
    /// wave.
    #[serde(default)]
    envelopes: bool,
    /// Number of the magnetic domain whose moments are drawn, from 1; the first if left out.
    domain: Option<usize>,
    /// What one symmetry mode or one representation alone does to the atoms, drawn as
    /// displacements. Without bonds and map.
    mode: Option<AskedMode>,
}

#[derive(Clone, Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct AskedBonds {
    /// The longest in Å, at most 5.
    reach: f64,
    /// Label or element in the middle of the polyhedra; a drawing has bonds only if left out, a
    /// file for SHAPE takes every atom.
    centre: Option<String>,
    /// Labels or elements that the bonds go to; every neighbour if left out.
    #[serde(default)]
    corners: Vec<String>,
}

impl AskedDrawing {
    fn read(self, server: &Server) -> Result<Look, String> {
        Ok(Look {
            cells: self.cells,
            arrows: self.arrows,
            length: self.length,
            bonds: self.bonds.map(AskedBonds::read),
            map: self.map,
            envelopes: self.envelopes,
            domain: self.domain,
            mode: self.mode.map(|own| own.read(server)).transpose()?,
        })
    }
}

impl AskedBonds {
    fn read(self) -> Coordination {
        Coordination {
            centre: self.centre,
            corners: self.corners,
            reach: self.reach,
        }
    }
}

#[derive(Clone, Copy, Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct AskedSimulation {
    /// The same seed gives the same data.
    seed: u64,
    /// Expected at the highest point; the calculated intensities are the counts if left out. The
    /// scale of the data stays that of the model.
    counts: Option<f64>,
    /// Other points than those of the data.
    steps: Option<AskedSteps>,
}

#[derive(Clone, Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct AskedCrystal {
    /// 2θ in degrees, as `to`; there are the reflections between them, all equivalents apart.
    from: f64,
    to: f64,
    /// Å; that of the pattern if left out.
    wavelength: Option<f64>,
    /// Expected of the strongest reflection, for the noise of counting; without them the values are
    /// the calculated ones and have no standard uncertainty.
    counts: Option<f64>,
    /// The same seed gives the same noise; 1 if left out.
    seed: Option<u64>,
    /// For neutrons and a magnetic phase: flipping ratios in place of F², of satellites too, with the field in
    /// components along a, b, c. Either this or `orientation`.
    field: Option<[f64; 3]>,
    /// The same with the field along the vertical, the third axis of the diffractometer: the matrix
    /// UB, by rows, that turns h, k, l into Å⁻¹ without 2π.
    orientation: Option<[[f64; 3]; 3]>,
    /// Of the beam, with `field` or `orientation`; 1 if left out.
    polarization: Option<f64>,
    /// Polarization with the flipper on over that with it off, with `field` or `orientation`; 1 if left out.
    flipper: Option<f64>,
}

impl AskedCrystal {
    fn read(self, phase: Option<String>) -> Result<CrystalSimulation, String> {
        let field = match (self.field, self.orientation) {
            (Some(_), Some(_)) => return Err("give `field` or `orientation`, not both".into()),
            (Some(field), None) => Some(FieldAt::Along(field)),
            (None, own) => own.map(FieldAt::Orientation),
        };
        if field.is_none() && (self.polarization.is_some() || self.flipper.is_some()) {
            return Err("`polarization` and `flipper` need `field` or `orientation`".into());
        }
        Ok(CrystalSimulation {
            phase,
            from: self.from,
            to: self.to,
            wavelength: self.wavelength,
            counts: self.counts,
            seed: self.seed.unwrap_or(1),
            polarized: field.map(|field| Polarized {
                field,
                polarization: self.polarization.unwrap_or(1.0),
                flipper: self.flipper.unwrap_or(1.0),
            }),
        })
    }
}

/// In the unit of the axis of the pattern.
#[derive(Clone, Copy, Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct AskedSteps {
    from: f64,
    to: f64,
    step: f64,
}

impl AskedSimulation {
    fn read(self) -> Simulation {
        Simulation {
            seed: self.seed,
            counts: self.counts,
            steps: self.steps.map(|own| Steps {
                from: own.from,
                to: own.to,
                step: own.step,
            }),
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
enum Kind {
    /// The whole refinement as one CIF for an archive or a journal: every phase with its bonds and
    /// angles, every pattern point by point with its curves, reflections and agreement. `items`
    /// adds what is not known here. A `path` in .html or .tex: the same as a report to read and
    /// print, without the points and reflections; .html has a plot of every fit.
    Archive,
    /// The structure of a phase, with standard uncertainties after a refinement; of a modulated
    /// phase the average structure, without the waves. A `path` in .mcif: magnetic CIF, with the
    /// moments and the operations that keep them, in the cell after which they repeat. In .ace for
    /// CaRIne, .cel for PowderCell or .stin for STRUCTURE TIDY: cell, group and atoms alone.
    Cif,
    /// The observed data: 2θ (`two_theta`), time of flight in µs (`time_us`) energy in keV (`energy_kev`) or number of the reflection in a list (`number`), intensity, standard uncertainty.
    Xye,
    /// 2θ, time, energy or number, observed, calculated, background, difference; as Igor Text where
    /// the path ends in .itx, with tabs and titles, as KaleidaGraph opens it, in .tsv.
    Curves,
    /// 2θ, time, energy or number, observed, and the calculated pattern at the start and after
    /// every iteration of the last refinement, also of one that runs or did not converge; with
    /// `revision` of the refinement that made it.
    Cycles,
    /// The calculated pattern with the noise of counting (Poisson), as data for load_data: a
    /// refinement of them shows what such a measurement could tell.
    Simulated,
    /// Every reflection of a single crystal of one phase between two angles, satellites included:
    /// F² or flipping ratios as a list that a pattern of integrated intensities reads (format
    /// columns), with the noise of counting if asked.
    SimulatedCrystal,
    /// Of a joint fit of X-ray patterns near an absorption edge and away from it, what the
    /// resonance changes in `pattern`: against the same model with the f′ and f″ of `reference`,
    /// and against the data of `reference` at the same 1/d, freed of background and
    /// Lorentz-polarization, with esds.
    AnomalousDifference,
    /// The list of peaks: place, standard uncertainty, spacing d, width, height, area, and 1 where
    /// the cell has to explain the peak. A path that ends in .dic, .tre, .ito, .mcm or .cdt gets the
    /// peaks in use as the input of DICVOL, TREOR, ITO, McMaille or CRYSFIRE.
    Peaks,
    /// The widths that the pattern has now as a resolution file of FullProf (.irf), without those
    /// of the phases: the law of Res = 1, or for times of flight the calibration and a list by
    /// d-spacing of Res = 5. load_resolution reads it for another sample.
    Widths,
    /// The pairs of atoms of a G(r) as the tool pairs lists them, all of them.
    Pairs,
    /// The picture that the tool plot shows; the path ends in .png or .bmp, or for a drawing made of
    /// lines in .svg, .eps or, on a page to print, .ps.
    Plot,
    /// The result, all parameters and the history as text.
    Report,
    /// The whole correlation matrix of the refined parameters.
    Correlations,
    /// The reflections with d, position, F² observed and calculated, width, apparent size and
    /// strain; the path ends in .cif for a CIF, in .inflip for an input of Superflip (charge
    /// flipping, which needs no phases: right for a Le Bail fit), in .edma for one of EDMA, which
    /// finds the atoms in the result of Superflip, in .int for the intensities of one phase of a
    /// Le Bail fit with those that overlap in one sum, which `search` reads, in .mstf for the
    /// magnetic structure factors and interaction vectors of the reflections from moments, in .hkl
    /// and .ins for |F|² and the crystal as SHELXS reads them for direct methods, one phase each,
    /// in .sir for the crystal as SIR97 reads it with the .hkl of the same name, in .cdr and .pow for
    /// the crystal and the intensities of a pattern as XLENS reads them;
    /// else it is a table. Those of a list of
    /// intensities are merged, as a table or, in .int, as a list to load again.
    Reflections,
    /// The Fourier map that `map` describes, over one cell; the path ends in .ccp4, .map or .mrc,
    /// in .grd for VESTA, or in .txt for its peaks. For a density of maximum entropy, .mem has the structure factors of
    /// an observed or a difference map for Dysnomia, on a grid of `step` (0.1 Å if left out), and
    /// .prf of the same name its settings. For GFourier, .fou has the coefficients of any map and
    /// .inp of the same name the input. With `section` it is a plane of the map: .png, .bmp, .svg, .eps or .ps for
    /// its contour lines, .txt for its values.
    Density,
    /// The map that `valence_map` describes, over one cell; the path ends in .ccp4, .map or .mrc, in
    /// .grd for VESTA, or in .txt for its minima and ways.
    ValenceMap,
    /// A phase with its moments for a program that draws it: the path ends in .vesta, in .fst for
    /// FullProf Studio, in .mcif for a magnetic CIF of the cells drawn, or without the moments in
    /// .sch for SCHAKAL and in .dat for STRUPLO. `drawing` says what is in it.
    Drawing,
    /// Coordination polyhedra as input of the program SHAPE, which measures how far they are from
    /// ideal ones; the path ends in .dat. `polyhedra` says which.
    Shape,
    /// The picture that the tool structure shows, as .png or .bmp; `structure` says what is in it, or
    /// `zone` for that of brillouin_zone. It needs the window.
    Picture,
    /// The results of a sequence that has ended, in a table (CSV) with a line for each file, and
    /// with the summary in NAME-sequence.h5 beside it.
    Series,
    /// The project as a control file of FullProf (.pcr), with the measured points and, where a
    /// phase needs one, its list of reflections in files beside it. The answer names them, and under
    /// `left` what the control file cannot say. Where the calculated curve could differ by it, the
    /// file is read back and both curves are compared: `curves` has the largest difference by
    /// pattern, in % of the highest point, and Rwp of both. Above 0.1 % nothing is written and the
    /// error says so, unless `anyway` is true.
    Pcr,
    /// The project with its history (.h5, where any HDF5 reader finds the results as a NeXus
    /// tree, or .json).
    Project,
}

#[derive(Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct ListPeaks {
    /// Not needed when there is only one.
    pattern: Option<String>,
    /// Of this snapshot instead of the current one.
    revision: Option<u64>,
}

#[derive(Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct OtherLines {
    /// The latest if left out.
    revision: Option<u64>,
    /// Not needed when there is only one.
    pattern: Option<String>,
    /// The place of the peak in the first line of the pattern, in degrees.
    two_theta: f64,
    /// More wavelengths, in Å.
    #[serde(default)]
    wavelengths: Vec<f64>,
}

type Answer = Result<CallToolResult, String>;

/// JSON text rather than structured content, whose fields a client may put in another order.
fn answer(value: &impl Serialize) -> Answer {
    let text = serde_json::to_string(value).map_err(|error| error.to_string())?;
    Ok(CallToolResult::success(vec![ContentBlock::text(text)]))
}

fn image(png: &[u8]) -> ContentBlock {
    let text = base64::engine::general_purpose::STANDARD.encode(png);
    ContentBlock::image(text, "image/png")
}

/// With what the names and values of its parameters are.
fn with_units<T: Serialize>(value: &T) -> Answer {
    #[derive(Serialize)]
    struct Noted<'a, T> {
        #[serde(flatten)]
        value: &'a T,
        units: &'static str,
    }
    answer(&Noted { value, units: NOTE })
}

/// A table of magnetic form factors.
fn text(server: &Server, path: &str) -> Result<String, String> {
    let path = server.folders.input(Path::new(path))?;
    crate::io::text(&path).map_err(|error| format!("{}: {error}", path.display()))
}

fn table(server: &Server, path: &str) -> Result<String, String> {
    crate::project::magnetic::ion_table(&server.folders.input(Path::new(path))?)
}

fn caller(base: u64) -> Caller {
    Caller {
        author: Author::Ai,
        base: Some(base),
        threads: 0,
    }
}

/// For what does not depend on the revision.
const ANY: Caller = Caller {
    author: Author::Ai,
    base: None,
    threads: 0,
};

/// The revision that a change is meant for.
const BASES: [&str; 2] = ["base_revision", "apply_at_revision"];

/// The first of `names` that the arguments give, at any depth.
fn named_revision(names: &[&str], arguments: &JsonObject) -> Option<u64> {
    arguments.iter().find_map(|(name, value)| match value {
        Value::Object(inner) => named_revision(names, inner),
        _ if names.contains(&name.as_str()) => value.as_u64(),
        _ => None,
    })
}

/// What a call is about, in a few words from its arguments.
fn about(arguments: Option<&JsonObject>) -> String {
    fn say(value: &Value) -> Option<String> {
        match value {
            Value::String(text) => Some(text.clone()),
            Value::Number(number) => Some(number.to_string()),
            Value::Array(all) => {
                let first = say(all.first()?)?;
                Some(match all.len() {
                    1 => first,
                    count => format!("{first} and {} more", count - 1),
                })
            }
            Value::Object(fields) => say(fields.get("name").or(fields.get("group"))?),
            Value::Null | Value::Bool(_) => None,
        }
    }
    let Some(arguments) = arguments else {
        return String::new();
    };
    let named = [
        ("changes", ""),
        ("parameter", ""),
        ("name", ""),
        ("path", ""),
        ("files", ""),
        ("patterns", ""),
        ("pattern", ""),
        ("phase", ""),
        ("kind", ""),
        ("method", ""),
        ("job", "job "),
        ("revision", "revision "),
        ("from", "from revision "),
        ("to", "to revision "),
    ];
    let said = named.iter().filter_map(|(key, before)| {
        let text = say(arguments.get(*key)?)?;
        Some(format!("{before}{text}"))
    });
    let said: Vec<String> = said.collect();
    said.join(", ").chars().take(120).collect()
}

impl Change {
    fn of(name: &str, state: &State) -> Self {
        let mut change = Self {
            name: name.to_owned(),
            ..Self::default()
        };
        match state {
            State::Fixed => change.refine = Some(false),
            State::Free { min, max } => {
                (change.refine, change.min, change.max) = (Some(true), *min, *max);
            }
            State::Tied(formula) => change.tie = Some(formula.to_string()),
        }
        change
    }

    fn state(&self) -> Result<Option<State>, String> {
        let name = &self.name;
        let bounds = self.min.is_some() || self.max.is_some();
        match (self.refine, &self.tie) {
            (Some(_), Some(_)) => Err(format!("{name}: `tie` and `refine` exclude each other")),
            (Some(true), None) => Ok(Some(State::Free {
                min: self.min,
                max: self.max,
            })),
            (None, Some(formula)) => Formula::parse(formula)
                .and_then(|formula| match bounds {
                    true => formula.within([self.min, self.max]),
                    false => Ok(formula),
                })
                .map(|formula| Some(State::Tied(formula)))
                .map_err(|error| format!("{name}: {error}")),
            _ if bounds => Err(format!(
                "{name}: `min` and `max` need `refine`: true or `tie`"
            )),
            (Some(false), None) => Ok(Some(State::Fixed)),
            (None, None) => Ok(None),
        }
    }

    fn commands(&self, snapshot: &Snapshot, commands: &mut Vec<Command>) -> Result<(), String> {
        let state = self.state()?;
        let what = match self.group {
            Some(group) if self.name.is_empty() => format!("the group {group:?}"),
            Some(group) => format!("{} of the group {group:?}", self.name),
            None if self.name.is_empty() => {
                return Err("a change needs a `name` or a `group`".into());
            }
            None => self.name.clone(),
        };
        if self.usual && (self.group.is_none() || self.refine != Some(true)) {
            return Err(format!(
                "{what}: `usual` goes with `group` and `refine`: true"
            ));
        }
        if self.share {
            if state.is_some() || self.value.is_some() || self.group.is_some() {
                return Err(format!("{what}: `share` goes with nothing else"));
            }
            let name = self.name.clone();
            commands.push(Command::Share { name });
            return Ok(());
        }
        if state.is_none() && self.value.is_none() {
            return Err(format!("{what}: nothing to change"));
        }
        let names = self.names(snapshot);
        if names.is_empty() {
            return Err(format!("no parameter matches {what}"));
        }
        let glob = self.name.contains('*');
        for name in names {
            if let Some(value) = self.value {
                let name = name.clone();
                commands.push(Command::Set { name, value });
            }
            let tied = is_tied(&snapshot.params, &name);
            if let Some(state) = &state
                && !(glob && tied && self.refine == Some(true))
            {
                let (name, state) = (name.clone(), state.clone());
                commands.push(Command::SetState { name, state });
            }
        }
        Ok(())
    }

    fn names(&self, snapshot: &Snapshot) -> Vec<String> {
        let matching = |name: &String| match self.name.contains('*') {
            true => matches(&self.name, name),
            false => self.name.is_empty() || self.name == *name,
        };
        let Some(wanted) = self.group.map(Group::from) else {
            return match self.name.contains('*') {
                true => snapshot
                    .params
                    .keys()
                    .filter(|n| matching(n))
                    .cloned()
                    .collect(),
                false => vec![self.name.clone()],
            };
        };
        let (experiment, params) = (&snapshot.experiment, &snapshot.params);
        let mut names = match self.usual {
            true => groups::usual(experiment, params, wanted),
            false => (params.keys())
                .filter(|name| group(experiment, name) == wanted && !is_tied(params, name))
                .cloned()
                .collect(),
        };
        names.retain(matching);
        names
    }
}

fn is_tied(params: &Params, name: &str) -> bool {
    (params.get(name)).is_some_and(|param| matches!(param.state, State::Tied(_)))
}

fn open_stages(opened: &Opened) -> Vec<Vec<Change>> {
    let change = |(name, state): &(String, State)| Change::of(name, state);
    let stages = opened.stages.iter();
    stages
        .map(|stage| stage.iter().map(change).collect())
        .collect()
}

#[derive(Serialize)]
struct Changed {
    revision: u64,
    #[serde(skip_serializing_if = "Vec::is_empty")]
    notes: Vec<String>,
    model: Value,
    #[serde(flatten)]
    together: Together,
    /// Each stage as the changes to give to set_parameters before a refinement.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    stages: Vec<Vec<Change>>,
    /// What the input asks of a search, as the arguments of that tool.
    #[serde(skip_serializing_if = "Option::is_none")]
    search: Option<Value>,
    /// Positions of a solution, which no refinement moves until they are freed.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    fixed: Vec<String>,
    /// The step that undo took back, or that redo brought back.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    undone: Vec<Entry>,
    #[serde(skip_serializing_if = "Vec::is_empty")]
    redone: Vec<Entry>,
}

impl Changed {
    fn of(snapshot: &Snapshot) -> Self {
        Self {
            revision: snapshot.revision,
            notes: snapshot.notes().to_vec(),
            model: model(snapshot),
            together: Together::of(snapshot),
            stages: Vec::new(),
            search: None,
            fixed: Vec::new(),
            undone: Vec::new(),
            redone: Vec::new(),
        }
    }
}

impl Server {
    /// The pattern of a data file, or without one a measured pattern of the project.
    fn source(
        &self,
        (file, layout): (Option<&Path>, Option<&str>),
        frame: Option<usize>,
        pattern: Option<&str>,
    ) -> Result<change::Source, String> {
        if let Some(layout) = layout {
            return match (file, frame, pattern) {
                (Some(file), None, None) => {
                    change::Source::laid_out(&self.folders.input(file)?, layout.parse()?)
                }
                _ => Err("`as` is of a data file, without a frame or the name of a pattern".into()),
            };
        }
        match (file, frame, pattern) {
            (Some(file), frame, None) => change::Source::read(&self.folders.input(file)?, frame),
            (None, None, pattern) => {
                let snapshot = self.project()?.snapshot();
                change::Source::of(&snapshot, &pattern_name(&snapshot, pattern)?)
            }
            (Some(_), _, Some(_)) => Err("a data file has one pattern, without a name".into()),
            (None, Some(_), _) => Err("a frame is one of a file: give the file".into()),
        }
    }

    fn project(&self) -> Result<Project, String> {
        let project = self.slot().clone().zip(self.called_on);
        project
            .map(|(project, opening)| project.seen_in(opening))
            .ok_or_else(|| "no project is open: call open_project or new_project first".into())
    }

    /// Runs `work` where it may take its time.
    async fn run(
        &self,
        work: impl FnOnce(&Self) -> Answer + Send + 'static,
    ) -> Result<CallToolResult, ErrorData> {
        let server = self.clone();
        let done = tokio::task::spawn_blocking(move || guarded(|| work(&server))).await;
        let done = done.unwrap_or_else(|error| Err(format!("the server failed: {error}")));
        Ok(done.unwrap_or_else(|reason| CallToolResult::error(vec![ContentBlock::text(reason)])))
    }

    fn valences(&self, asked: AskedValences) -> Result<Valences, String> {
        let mut pairs = valence::pairs(&asked.pairs.join(";"))?;
        if let Some(table) = &asked.table {
            pairs.extend(valence::read(&self.folders.input(table)?)?.pairs);
        }
        Ok(Valences {
            charges: asked.charges,
            pairs,
            reach: asked.reach.unwrap_or(Valences::default().reach),
        })
    }

    fn with_table(&self, asked: landscape::Asked) -> Result<landscape::Asked, String> {
        let table = (asked.table.as_deref()).map(|table| self.folders.input(table));
        Ok(landscape::Asked {
            table: table.transpose()?,
            ..asked
        })
    }

    fn map(
        &self,
        project: &Project,
        revision: Option<u64>,
        [pattern, phase]: [Option<&str>; 2],
        map: Option<&AskedMap>,
    ) -> Result<density::Drawn, String> {
        let wanted = map.map_or_else(|| Ok(Synthesis::default()), AskedMap::synthesis)?;
        let Some(from) = map.and_then(|map| map.from.as_ref()) else {
            return density::density(project, revision, pattern, phase, wanted);
        };
        let given = given::Given {
            path: self.folders.input(&from.path)?,
            columns: from.columns.clone(),
            whole: from.f000.unwrap_or(0.0),
            scale: from.scale.unwrap_or(1.0),
        };
        density::given(project, revision, pattern, phase, &given, wanted)
    }

    fn painted(&self, drawn: Drawn<'_>, sight: Sight) -> Result<ContentBlock, String> {
        Ok(match &self.painter {
            Some(paint) => image(&paint(drawn, sight)?),
            None => ContentBlock::text("There is no picture: this server runs without the window."),
        })
    }

    /// The structure as it is asked for, with the snapshot it is of.
    fn drawn(
        &self,
        asked: &AskedStructure,
    ) -> Result<(u64, structure::Structure, structure::Choice), String> {
        let (project, phase) = (self.project()?, asked.phase.as_deref());
        let choice = asked.choice()?;
        let mode = asked.mode.clone().map(|own| own.read(self)).transpose()?;
        let (snapshot, values) = match (asked.best_run, asked.running, asked.revision) {
            (true, true, _) | (true, _, Some(_)) | (_, true, Some(_)) => {
                return Err("give one of revision, best_run and running".into());
            }
            (false, true, None) => {
                let reached = reached(&project)?;
                (reached.values, BTreeMap::new())
            }
            (true, false, None) => {
                if asked.surface.is_some() {
                    return Err("a map is of a snapshot, not of a run of a search".into());
                }
                let search = project
                    .last(crate::project::Kind::Search)
                    .map(|job| job.status());
                let search = search.ok_or("there was no search")?;
                let best = structure::best(&search).ok_or("no run is done yet")?;
                let values = best.values.clone();
                (Arc::clone(&search.snapshot), values)
            }
            (false, false, revision) => (shown(&project, revision)?, BTreeMap::new()),
        };
        let revision = snapshot.revision;
        let mut found = structure::drawn(&snapshot, &values, phase, mode.as_ref(), &choice)?;
        found.knows(&choice)?;
        if let Some(own) = &asked.surface {
            found.draw(self.volume(own, revision, &found.phase)?, own.level)?;
        }
        Ok((revision, found, choice))
    }

    fn volume(
        &self,
        asked: &AskedSurface,
        revision: u64,
        phase: &str,
    ) -> Result<Arc<Volume>, String> {
        let project = self.project()?;
        let made = match (&asked.valence_map, &asked.density) {
            (Some(_), density) if density.is_some() || asked.pattern.is_some() => {
                return Err(
                    "a surface is of a Fourier map or of `valence_map`, not of both".into(),
                );
            }
            (Some(own), _) if own.revision.is_some() || own.phase.is_some() => {
                return Err("revision and phase of the map are those of the structure".into());
            }
            (Some(own), _) => {
                let asked = landscape::Asked {
                    revision: Some(revision),
                    phase: Some(phase.to_owned()),
                    ..self.with_table(own.clone())?
                };
                Volume::of_landscape(&landscape::landscape(&project, &asked)?)
            }
            (None, map) => {
                let of = [asked.pattern.as_deref(), Some(phase)];
                let found = self.map(&project, Some(revision), of, map.as_ref())?;
                Volume::of_density(&found)
            }
        };
        Ok(Arc::new(made))
    }

    fn change(&self, base: u64, command: Command) -> Answer {
        let project = self.project()?;
        let snapshot = project.change(caller(base), vec![command]).map_err(words)?;
        answer(&Changed::of(&snapshot))
    }

    fn step(&self, base: u64, command: Command) -> Answer {
        let project = self.project()?;
        let undoes = matches!(command, Command::Undo);
        let Reply::Snapshot(made) = project.execute_as(caller(base), command).map_err(words)?
        else {
            unreachable!("the reply to this request");
        };
        let mut until = history(&project)?;
        until.retain(|own| own.revision <= made.revision);
        let steps = crate::project::steps::steps(&until);
        let end = if undoes { steps.redo } else { Some(steps.at) };
        let moved = crate::project::steps::grouped(&until)
            .find(|step| step.last().map(|last| last.revision) == end)
            .map(|step| step.iter().map(|own| Entry::new(own)).collect());
        let moved = moved.unwrap_or_default();
        let (undone, redone) = match undoes {
            true => (moved, Vec::new()),
            false => (Vec::new(), moved),
        };
        answer(&Changed {
            undone,
            redone,
            ..Changed::of(&made)
        })
    }

    /// Puts `opened` in the place of what is open, by `replace` when there is something.
    fn put(
        &self,
        opened: &Opened,
        base: Option<u64>,
        replace: impl FnOnce(&Project, Caller) -> Result<Arc<Snapshot>, ProjectError>,
    ) -> Result<Arc<Snapshot>, String> {
        let mut slot = self.slot();
        let Some(project) = &*slot else {
            *slot = Some(opened.project.clone());
            let snapshot = opened.project.snapshot();
            self.knows(&snapshot);
            return Ok(snapshot);
        };
        let project = match self.called_on {
            Some(opening) => &project.seen_in(opening),
            None => project,
        };
        let Some(base) = base else {
            if !self.has_seen(project.snapshot().opening) {
                return Err(format!(
                    "a project is open: give its revision as base_revision. {LOOK_FIRST}"
                ));
            }
            if let Some(current) = self.unseen(project) {
                return Err(format!(
                    "a project is open: give its revision as base_revision; {}",
                    went_on(&current)
                ));
            }
            return Err(format!(
                "a project is open: give base_revision, which is {} now",
                project.snapshot().revision
            ));
        };
        let snapshot = replace(project, caller(base)).map_err(words)?;
        self.knows(&snapshot);
        Ok(snapshot)
    }

    /// Adds to an answer, whose revision may be the current one, that others changed the project.
    /// A call that was meant for revision `base` knew it, and got the one that it made.
    fn tell_changes(&self, project: &Project, base: Option<u64>, result: &mut CallToolResult) {
        if let Some(base) = base {
            let said = result.content.first().and_then(|part| part.as_text());
            let said = said.and_then(|own| serde_json::from_str::<Value>(&own.text).ok());
            let made = said.and_then(|value| value["revision"].as_u64());
            if let Some(known) = &mut *self.known()
                && Some(known.opening) == self.called_on
            {
                known.revision = known.revision.max(made.unwrap_or(base));
            }
        }
        if let Some(current) = self.unseen(project) {
            result.content.push(ContentBlock::text(went_on(&current)));
            self.knows(&current);
        }
    }

    fn start(&self, base: u64, command: Command) -> Result<Value, String> {
        let project = self.project()?;
        let started = project.execute_as(caller(base), command).map_err(words)?;
        let Reply::Started(job) = started else {
            unreachable!("this request starts a job");
        };
        if let Some(call) = self.call {
            project.call_started(call, job.id());
        }
        if let Some(known) = &mut *self.known() {
            known.job = Some(job.id());
        }
        Ok(json!({ "job": job.id(), "base_revision": base }))
    }

    fn import_pcr(&self, asked: &ImportModel, path: &Path) -> Answer {
        let options = Options {
            pattern: asked.pattern,
            radius_mm: asked.radius_mm,
            drop_unsupported: asked.drop_unsupported,
        };
        let input =
            |path: &Option<PathBuf>| path.as_deref().map(|p| self.folders.input(p)).transpose();
        let (data, table) = (input(&asked.data)?, input(&asked.magnetic_form_factors)?);
        let beside = Beside {
            data: data.as_slice(),
            seek: !asked.without_data,
            magnetic_form_factors: table.as_deref(),
            table_with: "magnetic_form_factors",
            place: Place::Before,
            geometry: asked.geometry.as_ref().map(|given| match given {
                GeometryName::Plate => control::Geometry::Plate,
                GeometryName::Capillary => control::Geometry::Capillary,
            }),
            temperature: asked.temperature,
        };
        let place = |opened: &Opened| {
            opened.project.started_by(Author::Ai);
            self.put(opened, asked.base_revision, |project, caller| {
                project.import(caller, path.to_owned(), &opened.project)
            })
        };
        let folders = &self.folders;
        let read = read_pcr(path, beside, &options, folders, &self.reader, place)?;
        answer(&Changed {
            notes: read.notes,
            stages: open_stages(&read.opened),
            search: read.opened.search.map(search::arguments),
            ..Changed::of(&read.placed)
        })
    }

    fn import_instrument(&self, asked: &ImportModel, path: &Path, base: u64) -> Answer {
        let project = self.project()?;
        let choice = Choice {
            res: asked.resolution_function,
            bank: asked.bank,
        };
        let given = Given::read(path, choice)?;
        let snapshot = project.snapshot();
        let pattern = one(
            snapshot.experiment.patterns.iter().collect(),
            asked.to_pattern.as_deref(),
            "pattern",
            |own| &own.name,
        )?;
        let commands = given.commands(&snapshot, &pattern.name)?;
        let snapshot = project.change(caller(base), commands).map_err(words)?;
        answer(&Changed {
            notes: given.notes,
            ..Changed::of(&snapshot)
        })
    }

    fn picture(&self, asked: &Plot) -> Answer {
        let picture = picture(&self.project()?, asked, Format::Png)?;
        Ok(CallToolResult::success(vec![
            ContentBlock::text(picture.words),
            image(&picture.file),
        ]))
    }

    fn write_control_file(&self, snapshot: &Snapshot, asked: &Export) -> Answer {
        if asked.path.extension().is_none_or(|ending| ending != "pcr") {
            return Err("the name of a control file ends in .pcr".into());
        }
        let made = ControlFile::new(snapshot, &asked.path).map_err(|e| e.to_string())?;
        let read = |path: &Path| Ok((self.reader)(crate::mcp::Source::File(path))?.project);
        let lost = made.lost(snapshot, &read);
        if !asked.anyway
            && let Some(refusal) = lost.refusal()
        {
            return Err(format!("{refusal}\n`anyway` writes it all the same"));
        }
        let paths: Vec<&Path> = made.files.iter().map(|(path, _)| &**path).collect();
        let (paths, ()) = self.folders.write_all(&paths, |paths| {
            for (path, (_, text)) in paths.iter().zip(&made.files) {
                std::fs::write(path, text).map_err(|e| format!("{}: {e}", path.display()))?;
            }
            Ok(())
        })?;
        let left = lost.left.iter().map(|item| {
            json!({ "what": item.what, "reason": item.reason,
                    "curve_differs": lost.moves_curve(item) })
        });
        let curves = match &lost.compared {
            Compared::Same => json!([]),
            Compared::Failed(reason) => json!({ "not_compared": reason }),
            Compared::Curves(all) => all
                .iter()
                .map(|own| {
                    json!({ "pattern": own.pattern, "largest_difference_percent": own.largest,
                            "at": own.at, "rwp": own.rwp.map(|rwp| rwp[0]),
                            "rwp_of_file": own.rwp.map(|rwp| rwp[1]) })
                })
                .collect(),
        };
        answer(
            &json!({ "path": paths[0], "beside": paths[1..], "revision": snapshot.revision,
                        "left": left.collect::<Vec<_>>(), "curves": curves }),
        )
    }

    fn write_out(&self, asked: &Export) -> Answer {
        let project = self.project()?;
        project.may_change(ANY).map_err(words)?;
        if asked.plot.is_some() && asked.kind != Kind::Plot {
            return Err("`plot` is for the kind plot".into());
        }
        if asked.kind == Kind::Project {
            if asked.revision.is_some() {
                return Err("a project is written with its whole history, not one revision".into());
            }
            let (path, revision) = self.folders.write(&asked.path, |path| {
                let request = Command::Save {
                    path: path.to_owned(),
                };
                match project.execute_as(ANY, request).map_err(words)? {
                    Reply::Saved(snapshot) => Ok(snapshot.revision),
                    _ => unreachable!("the reply to this request"),
                }
            })?;
            return answer(&json!({ "path": path, "revision": revision }));
        }
        if asked.anyway && asked.kind != Kind::Pcr {
            return Err("`anyway` is for the kind pcr".into());
        }
        if asked.kind == Kind::Pcr {
            if asked.pattern.is_some() || asked.phase.is_some() {
                return Err("a control file has every pattern and phase: leave them out".into());
            }
            return self.write_control_file(&*shown(&project, asked.revision)?, asked);
        }
        if (asked.items.is_some() || asked.picture.is_some()) && asked.kind != Kind::Archive {
            return Err("`items` and `picture` are for the kind archive".into());
        }
        if asked.kind == Kind::Archive {
            if asked.pattern.is_some() || asked.phase.is_some() {
                return Err("an archive has every pattern and phase: leave them out".into());
            }
            let input =
                |path: &Option<PathBuf>| path.as_deref().map(|p| self.folders.input(p)).transpose();
            let (items, picture) = (input(&asked.items)?, input(&asked.picture)?);
            let further = Further {
                items: items.as_deref(),
                picture: picture.as_deref(),
            };
            let revision = shown(&project, asked.revision)?.revision;
            let (path, ()) = self.folders.write(&asked.path, |path| {
                let text = paper::file(&project, Some(revision), further, path)?;
                std::fs::write(path, text).map_err(|e| format!("{}: {e}", path.display()))
            })?;
            return answer(&json!({ "path": path, "revision": revision }));
        }
        if asked.map.is_some() && asked.kind != Kind::Density {
            return Err("`map` is for the kind density".into());
        }
        if asked.section.is_some() && asked.kind != Kind::Density {
            return Err("`section` is for the kind density".into());
        }
        if asked.valence_map.is_some() != (asked.kind == Kind::ValenceMap) {
            return Err(
                "the kind valence_map needs `valence_map`, and no other kind takes it".into(),
            );
        }
        if asked.simulation.is_some() && asked.kind != Kind::Simulated {
            return Err("`simulation` is for the kind simulated".into());
        }
        if asked.crystal.is_some() != (asked.kind == Kind::SimulatedCrystal) {
            return Err(
                "the kind simulated_crystal needs `crystal`, and no other kind takes it".into(),
            );
        }
        if asked.reference.is_some() != (asked.kind == Kind::AnomalousDifference) {
            return Err(
                "the kind anomalous_difference needs `reference`, and no other kind takes it"
                    .into(),
            );
        }
        if (asked.structure.is_some() || asked.zone.is_some()) && asked.kind != Kind::Picture {
            return Err("`structure` and `zone` are for the kind picture".into());
        }
        if asked.structure.is_some() && asked.zone.is_some() {
            return Err("a picture shows `structure` or `zone`, not both".into());
        }
        if asked.drawing.is_some() && asked.kind != Kind::Drawing {
            return Err("`drawing` is for the kind drawing".into());
        }
        if asked.polyhedra.is_some() != (asked.kind == Kind::Shape) {
            return Err("the kind shape needs `polyhedra`, and no other kind takes it".into());
        }
        let of_file = asked.kind == Kind::Cycles && asked.job.is_some();
        if asked.job.is_some() != (asked.kind == Kind::Series || of_file)
            || asked.file.is_some() != of_file
        {
            return Err(
                "the kind series needs `job`, cycles of a sequence `job` and `file`, and no other \
                 kind takes them"
                    .into(),
            );
        }
        if of_file && asked.revision.is_some() {
            return Err("a file of a sequence has no `revision`".into());
        }
        if let Some(id) = asked.job.filter(|_| !of_file) {
            if asked.revision.is_some() || asked.pattern.is_some() || asked.phase.is_some() {
                return Err("a series is written whole: give only `job`".into());
            }
            let beside = Sequence::beside(&asked.path);
            let (paths, ()) = self.folders.write_all(&[&asked.path, &beside], |paths| {
                let path = paths[0].clone();
                let written = project.execute_as(ANY, Command::WriteTable { id, path });
                written.map(drop).map_err(words)
            })?;
            return answer(&json!({ "path": paths[0], "hdf5": paths[1] }));
        }
        if asked.kind == Kind::Density {
            let of = [asked.pattern.as_deref(), asked.phase.as_deref()];
            let found = self.map(&project, asked.revision, of, asked.map.as_ref())?;
            let cut = asked
                .section
                .map(|asked| found.section(asked))
                .transpose()?;
            let (file, about) = match cut {
                None => (found.file(&asked.path)?, found.summary()),
                Some(cut) => {
                    let about = [cut.plane(), cut.summary()].join("; ");
                    (cut.file(&asked.path)?, about)
                }
            };
            let (path, ()) = self.folders.write(&asked.path, |path| {
                std::fs::write(path, &file).map_err(|e| format!("{}: {e}", path.display()))
            })?;
            let about = [found.title(), about].join("; ");
            return answer(&json!({ "path": path, "shows": about, "revision": found.revision }));
        }
        if let Some(own) = &asked.valence_map {
            if asked.pattern.is_some() || asked.phase.is_some() || asked.revision.is_some() {
                return Err("say of what the map is in `valence_map`".into());
            }
            let found = landscape::landscape(&project, &self.with_table(own.clone())?)?;
            let file = found.file(&asked.path)?;
            let (path, ()) = self.folders.write(&asked.path, |path| {
                std::fs::write(path, &file).map_err(|e| format!("{}: {e}", path.display()))
            })?;
            let about = [vec![found.title()], found.summary()].concat().join("; ");
            return answer(&json!({ "path": path, "shows": about, "revision": found.revision }));
        }
        if let Some(own) = asked.polyhedra.clone() {
            if asked.pattern.is_some() {
                return Err("polyhedra are of a phase, not of a pattern".into());
            }
            let phase = asked.phase.as_deref();
            let made = polyhedra::shape(&project, asked.revision, phase, own.read())?;
            let path = self.folders.write_text(&asked.path, &made.text)?;
            return answer(
                &json!({ "path": path, "shows": made.about, "revision": made.revision }),
            );
        }
        if asked.kind == Kind::Drawing {
            if asked.pattern.is_some() {
                return Err("a drawing is of a phase, not of a pattern".into());
            }
            let look = asked.drawing.clone().unwrap_or_default().read(self)?;
            let phase = asked.phase.as_deref();
            let target = self.folders.output().join(&asked.path);
            let made = drawing::drawing(&project, asked.revision, phase, &look, &target)?;
            let path = self.folders.write_text(&asked.path, &made.text)?;
            return answer(
                &json!({ "path": path, "shows": made.about, "revision": made.revision }),
            );
        }
        if asked.kind == Kind::Picture {
            if asked.pattern.is_some() || asked.phase.is_some() || asked.revision.is_some() {
                return Err("say what is in a picture in `structure` or `zone`".into());
            }
            if !matches!(Format::of(&asked.path)?, Format::Png | Format::Bmp) {
                return Err("a picture in 3D is written as .png or .bmp".into());
            }
            let paint = self.painter.as_ref();
            let paint = paint.ok_or("there is no picture: this server runs without the window")?;
            let write = |file: &[u8]| {
                let file = converted(file, &asked.path)?;
                self.folders.write(&asked.path, |path| {
                    std::fs::write(path, file).map_err(|e| format!("{}: {e}", path.display()))
                })
            };
            if let Some(own) = &asked.zone {
                let (snapshot, zone) = zone::zone(&project, own)?;
                let (path, ()) = write(&paint(Drawn::Zone(&zone), own.sight()?)?)?;
                let (shows, revision) = (json!({ "phase": zone.phase }), snapshot.revision);
                return answer(&json!({ "path": path, "shows": shows, "revision": revision }));
            }
            let own = asked.structure.clone().unwrap_or_default();
            let (sight, (revision, found, choice)) = (own.sight()?, self.drawn(&own)?);
            let told = serde_json::to_value(found.told(&choice, own.around.as_deref())?);
            let mut told = told.map_err(|error| error.to_string())?;
            let shows = ["phase", "range", "surface"].map(|own| (own, told[own].take()));
            let shows: serde_json::Map<_, _> = shows
                .map(|(own, value)| (own.to_owned(), value))
                .into_iter()
                .collect();
            let (path, ()) = write(&paint(Drawn::Structure(&found), sight)?)?;
            return answer(&json!({ "path": path, "shows": shows, "revision": revision }));
        }
        if asked.kind == Kind::Plot {
            if asked.pattern.is_some() || asked.phase.is_some() || asked.revision.is_some() {
                return Err("say what is in a picture in `plot`".into());
            }
            let look = asked.plot.clone().unwrap_or_default();
            let made = picture(&project, &look, Format::of(&asked.path)?)?;
            let (path, ()) = self.folders.write(&asked.path, |path| {
                std::fs::write(path, &made.file).map_err(|e| format!("{}: {e}", path.display()))
            })?;
            return answer(
                &json!({ "path": path, "shows": made.words, "revision": made.revision }),
            );
        }
        let snapshot = shown(&project, asked.revision)?;
        let pattern = asked.pattern.as_deref();
        let text = match asked.kind {
            Kind::Plot
            | Kind::Project
            | Kind::Density
            | Kind::ValenceMap
            | Kind::Drawing
            | Kind::Shape
            | Kind::Picture
            | Kind::Archive
            | Kind::Pcr
            | Kind::Series => unreachable!("handled above"),
            Kind::Cif => {
                let phase = asked.phase.as_deref();
                let file = structure_file(&snapshot, pattern, phase, &asked.path)?;
                let (path, ()) = self.folders.write(&asked.path, |path| {
                    std::fs::write(path, &file).map_err(|e| format!("{}: {e}", path.display()))
                })?;
                return answer(&json!({ "path": path, "revision": snapshot.revision }));
            }
            Kind::Xye => data_text(&snapshot, pattern)?,
            Kind::Curves => curves_text(&project, &snapshot, pattern, &asked.path)?,
            Kind::Cycles => match (asked.job, asked.file) {
                (Some(job), Some(file)) => cycles_of_file(&project, job, file, pattern)?,
                _ => cycles_text(&project, asked.revision, pattern)?,
            },
            Kind::Simulated => {
                let usual = Simulation {
                    seed: 1,
                    counts: None,
                    steps: None,
                };
                let simulation = asked.simulation.map_or(usual, AskedSimulation::read);
                simulated(&project, asked.revision, pattern, simulation)?.text()
            }
            Kind::SimulatedCrystal => {
                let crystal = asked.crystal.clone().expect("checked above");
                let simulation = crystal.read(asked.phase.clone())?;
                simulated_crystal(&project, asked.revision, pattern, simulation)?.text()?
            }
            Kind::AnomalousDifference => {
                let pattern = pattern.ok_or("say in `pattern` which one is near the edge")?;
                let reference = asked.reference.as_deref().unwrap_or_default();
                contrast(&project, asked.revision, pattern, reference)?.text()
            }
            Kind::Peaks => peaks::file(&snapshot, pattern, asked.path.as_ref())?,
            Kind::Pairs => {
                let pattern = pattern_name(&snapshot, pattern)?;
                pairs::text(&pairs::listed(
                    &snapshot,
                    &pattern,
                    asked.phase.as_deref(),
                    asked.reach,
                )?)
            }
            Kind::Widths => file_of_pattern(&snapshot, &pattern_name(&snapshot, pattern)?)?,
            Kind::Report => report_text(&project, asked.revision)?,
            Kind::Correlations => Correlations::of(&snapshot)?.text(),
            Kind::Reflections => {
                let phase = asked.phase.as_deref();
                let found = reflections::reflections(&project, asked.revision, pattern, phase)?;
                let layout = match asked.fullprof_pow {
                    true => reflections::Pow::FullProf,
                    false => reflections::Pow::Manual,
                };
                reflections::file_text(&project, asked.revision, &found, &asked.path, layout)?
            }
        };
        let path = self.folders.write_text(&asked.path, &text)?;
        answer(&json!({ "path": path, "revision": snapshot.revision }))
    }
}

#[tool_router]
impl Server {
    #[tool(
        description = "Open a saved project (.h5 or .json) an input file of BraggFit (.toml) or a structure alone (.cif, .mcif), in the place of what is open; refused while that has unsaved changes. An input without [data] gives a model to simulate data of or to search with a list of intensities; a structure alone is for geometry, polyhedra, valences and the like, and its instrument, neutrons of 1 Å, is only a stand-in. The stages it returns are the changes for set_parameters before each refinement of a staged fit; the `search` it returns are the arguments of the tool search that the input gives, base_revision aside."
    )]
    async fn open_project(
        &self,
        Parameters(asked): Parameters<OpenProject>,
    ) -> Result<CallToolResult, ErrorData> {
        self.run(move |server| {
            let path = server.folders.input(&asked.path)?;
            let opened = (server.reader)(Source::File(&path))?;
            let snapshot = server.put(&opened, asked.base_revision, |project, caller| {
                project.take_over(caller, &opened.project, asked.discard_unsaved)
            })?;
            answer(&Changed {
                stages: open_stages(&opened),
                notes: opened.notes,
                search: opened.search.map(search::arguments),
                ..Changed::of(&snapshot)
            })
        })
        .await
    }

    #[tool(
        description = "Start a refinement from data, structures (CIF) if they are known, and the values of the instrument, with the scale and the background refined, in the place of what is open. A value of the instrument that is not known stays out: ask the person, never invent one. The notes say what is done without. Save it with export."
    )]
    async fn new_project(
        &self,
        Parameters(asked): Parameters<NewProject>,
    ) -> Result<CallToolResult, ErrorData> {
        self.run(move |server| {
            let folders = &server.folders;
            let choice = Choice {
                res: asked.resolution_function,
                bank: asked.bank,
            };
            if asked.instrument_file.is_none() && choice != Choice::default() {
                return Err("`resolution_function` and `bank` are for an `instrument_file`".into());
            }
            let given = match (asked.instrument, &asked.instrument_file) {
                (Some(_), Some(_)) => {
                    return Err("give `instrument` or `instrument_file`, not both".into());
                }
                (None, None) => Given::default(),
                (None, Some(path)) => Given::read(&folders.input(path)?, choice)?.of_angles()?,
                (Some(values), None) => Given {
                    instrument: serde_json::from_value(json!(values)).map_err(|e| e.to_string())?,
                    ..Given::default()
                },
            };
            let structures = asked.structures.into_iter().map(|own| {
                Ok(Structure {
                    path: folders.input(&own.path)?,
                    name: own.name,
                })
            });
            let mut lines = (
                asked.wavelength,
                (asked.second_line).map(|[wavelength, ratio]| Second { wavelength, ratio }),
            );
            if let Some(tube) = &asked.tube {
                if lines != (None, None) {
                    return Err("give `tube` or the wavelengths, not both".into());
                }
                let (first, second) = emission::tube(tube)?;
                lines = (Some(first), Some(second));
            }
            let mut new = New {
                patterns: folders.inputs(&asked.patterns)?,
                pairs: Vec::new(),
                frame: asked.frame,
                structures: structures.collect::<Result<_, String>>()?,
                instrument: given.instrument.clone(),
                wavelength: lines.0,
                second: lines.1,
                weighting: asked.weighting.map(Weighting::from),
                mu_per_cm: asked.mu_per_cm,
                qmax: asked.qmax,
                distances: asked.distances.map_or([None; 2], |own| own.map(Some)),
            };
            if asked.tube.is_some() {
                new.instrument.radiation.get_or_insert(Beam::Xray);
            }
            let mut notes = new.fill();
            notes.extend(new.propose(&given));
            notes.extend(given.notes);
            let Created {
                opened,
                notes: more,
            } = create(&new, &server.reader)?;
            opened.project.started_by(Author::Ai);
            notes.extend(more);
            notes.extend(opened.notes.iter().cloned());
            let place = || {
                server.put(&opened, asked.base_revision, |project, caller| {
                    project.take_over(caller, &opened.project, asked.discard_unsaved)
                })
            };
            let snapshot = match &asked.save_instrument {
                None => place()?,
                Some(path) => {
                    let (path, snapshot) = folders.write(path, |path| {
                        std::fs::write(path, given.instrument.text())
                            .map_err(|e| format!("{}: {e}", path.display()))?;
                        place()
                    })?;
                    notes.push(format!("the instrument is in {}", path.display()));
                    snapshot
                }
            };
            answer(&Changed {
                notes,
                ..Changed::of(&snapshot)
            })
        })
        .await
    }

    #[tool(
        description = "Put the merged data of a file (2theta, time of flight, energy or, for G(r), distance; intensity; optional sigma) in the place of those of a pattern. With `time_of_flight` it becomes the pattern of a neutron detector bank, with `energy_dispersive` that of an energy-dispersive X-ray detector, with `pair_distribution` G(r) that is fitted with the same structure, and with `intensity_list` the file is a list of integrated intensities."
    )]
    async fn load_data(
        &self,
        Parameters(asked): Parameters<LoadData>,
    ) -> Result<CallToolResult, ErrorData> {
        self.run(move |server| {
            let snapshot = server.project()?.snapshot();
            let layout: Option<change::Layout> =
                asked.layout.as_deref().map(str::parse).transpose()?;
            if let Some(list) = asked.intensity_list {
                if layout.is_some() {
                    return Err(
                        "`as` is of a pattern: `format` of the list says how it is read".into(),
                    );
                }
                if asked.time_of_flight.is_some() || asked.energy_dispersive.is_some() {
                    return Err("a list of intensities has no detector".into());
                }
                if asked.pair_distribution.is_some() {
                    return Err("the file is a list of intensities or G(r), not both".into());
                }
                if asked.frame.is_some() {
                    return Err("a list of intensities has no frames".into());
                }
                if asked.min.is_some() || asked.max.is_some() {
                    return Err(
                        "a list of intensities is loaded whole: `min_over_sigma` leaves \
                                out weak ones, and `excluded` of set_model those of given numbers"
                            .into(),
                    );
                }
                let read = serde_json::from_value(json!(list)).map_err(|e| e.to_string())?;
                let command = Command::LoadIntensityList {
                    pattern: pattern_name(&snapshot, asked.pattern.as_deref())?,
                    path: server.folders.input(&asked.path)?,
                    list: read,
                    wavelength: list.wavelength,
                };
                return server.change(asked.base_revision, command);
            }
            let mut kinds = [
                ("time_of_flight", asked.time_of_flight),
                ("energy_dispersive", asked.energy_dispersive),
                ("pair_distribution", asked.pair_distribution),
            ]
            .into_iter()
            .filter_map(|(kind, own)| Some(json!({ kind: own? })));
            let detector = kinds.next();
            if kinds.next().is_some() {
                return Err("data are times of flight, energies or G(r), only one of them".into());
            }
            let detector = detector.map(|detector| terms(vec![detector], Vec::new()));
            let detector = detector
                .transpose()?
                .and_then(|read| read.into_iter().next());
            let pattern = pattern_name(&snapshot, asked.pattern.as_deref())?;
            let path = server.folders.input(&asked.path)?;
            let (at, read) = (pattern.clone(), path.clone());
            let (min, max) = (asked.min, asked.max);
            let command = match detector {
                Some(TermSpec::EnergyDispersive(_) | TermSpec::PairDistribution(_))
                    if asked.frame.is_some() =>
                {
                    return Err("`frame` is for an NXazint1d file, which has angles".into());
                }
                Some(TermSpec::EnergyDispersive(detector)) => Command::LoadEnergies {
                    pattern,
                    path,
                    layout,
                    min,
                    max,
                    detector,
                },
                Some(TermSpec::PairDistribution(pairs)) => Command::LoadPairs {
                    pattern,
                    path,
                    layout,
                    min,
                    max,
                    pairs,
                },
                detector => Command::LoadData {
                    pattern,
                    path,
                    layout,
                    frame: asked.frame,
                    min,
                    max,
                    time_of_flight: match detector {
                        Some(TermSpec::TimeOfFlight(bank)) => Some(bank),
                        _ => None,
                    },
                },
            };
            let angles = matches!(command, Command::LoadData { .. });
            let project = server.project()?;
            let made = project.change(caller(asked.base_revision), vec![command]);
            let snapshot = made.map_err(words)?;
            let mut patterns = snapshot.experiment.patterns.iter();
            let own = patterns.find(|own| own.name == at);
            let notes = match own {
                Some(own) if angles => azint::notes(&read, asked.frame, layout, &own.setup),
                _ => snapshot.notes().to_vec(),
            };
            answer(&Changed {
                notes,
                ..Changed::of(&snapshot)
            })
        })
        .await
    }

    #[tool(
        description = "Add the structure of a CIF or magnetic CIF (.mcif) or of a SHELX file (.ins, .res) or a crystal file (.cfl) or a PowderCell file (.cel) as a phase, bring in the model of a FullProf control file (PCR) or the search, the Pawley refinement or the refinement against G(r) that a crystal file (.cfl) asks for, or the values of an instrument from GSAS-II (.instprm), GSAS (.prm, .ins, .inst, .iparm) or FullProf (.irf). Read the notes: they name what was changed or left out."
    )]
    async fn import_model(
        &self,
        Parameters(asked): Parameters<ImportModel>,
    ) -> Result<CallToolResult, ErrorData> {
        self.run(move |server| {
            let path = server.folders.input(&asked.path)?;
            let is = |end: &str| {
                path.extension()
                    .is_some_and(|e| e.eq_ignore_ascii_case(end))
            };
            if control::converts(&path) {
                if asked.name.is_some() {
                    return Err("`name` is for a CIF".into());
                }
                return server.import_pcr(&asked, &path);
            }
            let for_instrument = [
                asked.to_pattern.is_some(),
                asked.bank.is_some(),
                asked.resolution_function.is_some(),
            ];
            let is_instrument = is_of_other_program(&path);
            if !is_instrument {
                if !["cif", "mcif", "ins", "res", "cfl", "cel"]
                    .iter()
                    .any(|end| is(end))
                {
                    let path = path.display();
                    return Err(format!(
                        "{path}: neither .cif, .mcif, .ins, .res, .cfl, .cel, .pcr, .instprm, .prm, .inst, .iparm nor .irf"
                    ));
                }
                if for_instrument.contains(&true) {
                    return Err(
                        "`to_pattern`, `bank` and `resolution_function` are for the file \
                                of an instrument"
                            .into(),
                    );
                }
            }
            let pcr = [
                asked.data.is_some(),
                asked.magnetic_form_factors.is_some(),
                asked.pattern.is_some(),
                asked.radius_mm.is_some(),
                asked.geometry.is_some(),
                asked.temperature.is_some(),
                asked.drop_unsupported,
            ];
            if pcr.contains(&true) {
                return Err("`data`, `magnetic_form_factors`, `pattern`, `radius_mm`, \
                     `geometry`, `temperature` and `drop_unsupported` are for a PCR"
                    .into());
            }
            let base = asked.base_revision.ok_or("give base_revision")?;
            if is_instrument {
                if asked.name.is_some() {
                    return Err("`name` is for a CIF".into());
                }
                return server.import_instrument(&asked, &path, base);
            }
            let stem = path.file_stem().unwrap_or_default().to_string_lossy();
            let name = asked.name.unwrap_or_else(|| stem.into_owned());
            server.change(base, Command::AddPhase { name, path })
        })
        .await
    }

    #[tool(
        description = "The parameters with their values and states: fixed, refined within bounds, or tied by a formula. `groups` counts those of each step of a refinement: data, scale, zero, cell, widths, atoms, more.",
        annotations(read_only_hint = true)
    )]
    async fn list_parameters(
        &self,
        Parameters(asked): Parameters<ListParameters>,
    ) -> Result<CallToolResult, ErrorData> {
        self.run(move |server| {
            let snapshot = shown(&server.project()?, asked.revision)?;
            let wanted = |name: &str| (asked.name.iter()).all(|pattern| matches(pattern, name));
            let experiment = &snapshot.experiment;
            let in_group =
                |name: &str| (asked.group).is_none_or(|g| group(experiment, name) == g.into());
            let list: Vec<Change> = (snapshot.params.iter())
                .filter(|(name, _)| wanted(name) && in_group(name))
                .filter(|(_, p)| !asked.refined || matches!(p.state, State::Free { .. }))
                .map(|(name, param)| Change {
                    value: Some(param.value),
                    ..Change::of(name, &param.state)
                })
                .collect();
            let counts = groups::counts(experiment, &snapshot.params);
            let groups: Vec<_> = counts.iter().filter(|c| c.parameters > 0).collect();
            answer(&json!({
                "revision": snapshot.revision, "units": NOTE, "groups": groups,
                "parameters": list,
            }))
        })
        .await
    }

    #[tool(
        description = "Change values, fix, refine within bounds, or tie parameters. All changes of a call are made or none, and one undo takes them all back."
    )]
    async fn set_parameters(
        &self,
        Parameters(asked): Parameters<SetParameters>,
    ) -> Result<CallToolResult, ErrorData> {
        self.run(move |server| {
            let project = server.project()?;
            let (base, current) = (asked.base_revision, project.snapshot());
            if current.revision != base {
                let current = current.revision;
                return Err(words(ProjectError::Stale { base, current }));
            }
            let mut commands = Vec::new();
            for change in &asked.changes {
                change.commands(&current, &mut commands)?;
            }
            if commands.is_empty() {
                return Err("no changes were given".into());
            }
            let count = commands.len();
            let snapshot = project.change(caller(base), commands).map_err(words)?;
            answer(&json!({ "revision": snapshot.revision, "snapshots_made": count }))
        })
        .await
    }

    #[tool(
        description = "The models that set_model can choose from and those in use. Places and widths on the axis of a time-of-flight pattern, such as the nodes of a background, are times in µs, and those of an energy-dispersive pattern energies in keV; those of a list of intensities are the numbers of its reflections from 1.",
        annotations(read_only_hint = true)
    )]
    async fn list_models(&self) -> Result<CallToolResult, ErrorData> {
        self.run(move |server| {
            let snapshot = server.project()?.snapshot();
            answer(&json!({
                "revision": snapshot.revision,
                "in_use": model(&snapshot),
                "together": Together::of(&snapshot),
                "shapes": shapes(),
                "shapes_of_a_phase": diverging_shapes(),
                "shapes_over_times": shapes_by(Axis::Time),
                "shapes_over_energies": shapes_by(Axis::Energy),
                "axial": ["none", { "start": [0.01, 0.01] }],
                "radius": ["none", { "mm": 217.5 }],
                "sampling": ["point", { "bins": { "width": 0.01 } }],
                "corrections": corrections(),
                "background_parts": background_parts(),
                "weightings": [
                    "sqrt", "unit", "likelihood", "common",
                    { "shelx": { "a": 0.1, "b": 0.0, "c": 0.0, "d": 0.0, "e": 0.0, "f": 1.0 / 3.0 } },
                ],
                "radiations": ["neutron", { "x_ray": { "polarization": 0.95 } }],
                "form_factors": example_form_factors(),
                "scattering_lengths": example_scattering_lengths(),
                "shells": example_shells(),
                "faults": example_faults(),
                "anomalous": [{ "table": true }, { "table": true, "sites": { "Pb1": [[-4.0, 8.5]] } }],
                "magnetic": magnetic::examples(),
                "modulated": modulated::examples(),
                "restraints": example_restraints(),
                "bodies": example_bodies(),
            }))
        })
        .await
    }

    #[tool(
        description = "Choose the peak shape of a pattern or of one phase, its axial divergence, goniometer radius, sampling (step scan or bins), corrections (absorption, extinction, texture, strain, size, shifts, wavelength, single reflections, detector of times of flight or energies), resolution file, background, weighting, weight, iteration limit, radiation or particle sizes for microabsorption; the symmetry, fixed intensities, scattering curves, scattering lengths, atoms spread over a sphere (molecules that turn), stacking faults of layers, f′ and f″, own widths, intensities from the data, magnetic structure or modulation (waves, satellites) of a phase; restraints and rigid bodies. New parameters start fixed."
    )]
    async fn set_model(
        &self,
        Parameters(asked): Parameters<SetModel>,
    ) -> Result<CallToolResult, ErrorData> {
        self.run(move |server| {
            let project = server.project()?;
            let pattern = pattern_name(&project.snapshot(), asked.pattern.as_deref())?;
            let of_phase = asked.symmetry.is_some()
                || asked.intensities.is_some()
                || asked.form_factors.is_some()
                || asked.scattering_lengths.is_some()
                || asked.shells.is_some()
                || asked.faults.is_some()
                || asked.anomalous.is_some()
                || asked.own_widths.is_some()
                || asked.lebail.is_some()
                || asked.extraction.is_some()
                || asked.magnetic.is_some()
                || asked.modulated.is_some();
            if asked.phase.is_some() && asked.shape.is_none() && !of_phase {
                return Err(
                    "`phase` needs `shape`, `symmetry`, `intensities`, `form_factors`, \
                     `scattering_lengths`, `shells`, `faults`, `anomalous`, `own_widths`, `lebail`, \
                     `extraction`, `magnetic` or `modulated`"
                        .into(),
                );
            }
            let mut commands = Vec::new();
            // Another shape refuses an axial divergence: an old one goes before, a new one comes
            // after.
            let axial = |axial| Command::SetAxial {
                pattern: pattern.clone(),
                axial,
            };
            if let Some(AxialName::None) = asked.axial {
                commands.push(axial(None));
            }
            if let Some(shape) = asked.shape {
                let shape = match shape.as_str() {
                    Some("default") => None,
                    _ => Some(
                        serde_json::from_value::<PeakShape>(shape)
                            .map_err(|error| format!("shape: {error}"))?,
                    ),
                };
                let (pattern, phase) = (pattern.clone(), asked.phase.clone());
                commands.push(Command::SetShape {
                    pattern,
                    phase,
                    shape,
                });
            }
            if let Some(AxialName::Start(start)) = asked.axial {
                commands.push(axial(Some(start)));
            }
            if let Some(radius) = asked.radius {
                commands.push(Command::SetRadius {
                    pattern: pattern.clone(),
                    radius_mm: match radius {
                        RadiusName::None => None,
                        RadiusName::Mm(radius) => Some(radius),
                    },
                });
            }
            if let Some(sampling) = asked.sampling {
                commands.push(Command::SetSampling {
                    pattern: pattern.clone(),
                    sampling: match sampling {
                        SamplingName::Point => Sampling::Point,
                        SamplingName::Bins { width } => Sampling::Bins { width },
                    },
                });
            }
            if let Some(weighting) = asked.weighting {
                commands.push(Command::SetWeighting {
                    pattern: pattern.clone(),
                    weighting: match weighting {
                        WeightingName::Sqrt => Weighting::Sqrt,
                        WeightingName::Unit => Weighting::Unit,
                        WeightingName::Likelihood => Weighting::Likelihood,
                        WeightingName::Common => Weighting::Common,
                        WeightingName::Chi2 => Weighting::Chi2,
                        WeightingName::Shelx { a, b, c, d, e, f } => Weighting::Shelx {
                            a,
                            b,
                            c,
                            d,
                            e,
                            f: f.unwrap_or(1.0 / 3.0),
                        },
                    },
                });
            }
            if let Some(weight) = asked.weight {
                commands.push(Command::SetWeight {
                    pattern: pattern.clone(),
                    weight,
                });
            }
            if let Some(max_iterations) = asked.max_iterations {
                commands.push(Command::SetMaxIterations {
                    pattern: pattern.clone(),
                    max_iterations,
                });
            }
            if let Some(lines) = asked.lines {
                let line = |given: LineName| Line {
                    wavelength: given.wavelength,
                    weight: given.weight.unwrap_or(1.0),
                    width: given.width.unwrap_or(0.0),
                };
                commands.push(Command::SetLines {
                    pattern: pattern.clone(),
                    lines: lines.into_iter().map(line).collect(),
                });
            }
            if let Some(radiation) = asked.radiation {
                commands.push(Command::SetRadiation {
                    pattern: pattern.clone(),
                    radiation: match radiation {
                        RadiationName::Neutron => Radiation::Neutron,
                        RadiationName::Electron => Radiation::Electron,
                        RadiationName::XRay { polarization } => Radiation::XRay {
                            polarization: polarization.fraction()?,
                        },
                    },
                });
            }
            if let Some(regions) = asked.excluded {
                commands.push(Command::SetExcluded {
                    pattern: pattern.clone(),
                    regions,
                });
            }
            let snapshot = project.snapshot();
            let members = &snapshot.experiment.patterns;
            let setup = members.iter().find(|member| member.name == pattern);
            let setup = &setup.ok_or("the project was changed meanwhile")?.setup;
            let names = || {
                setup
                    .phases
                    .iter()
                    .map(|phase| phase.name.clone())
                    .collect()
            };
            let phase = match of_phase {
                true => Some(one(names(), asked.phase.as_deref(), "phase", |name| name)?),
                false => None,
            };
            // Widths of magnetic lines need the structure: a new one goes before the corrections,
            // the old one after them.
            let mut without = None;
            let has_magnetic = asked.magnetic.is_some();
            if let (Some(given), Some(phase)) = (asked.magnetic, &phase) {
                let own = magnetic::phase(&snapshot, Some(phase))?;
                let wanted = magnetic::read(given, &own, |path| table(server, path), |path| {
                    text(server, path)
                })?;
                match wanted {
                    None => {
                        without = Some(Command::SetMagnetic {
                            phase: phase.clone(),
                            magnetic: None,
                        });
                    }
                    // One with the numbers of a fit differs from the one that the fit started from.
                    Some(wanted) => {
                        if own.magnetic.as_ref() != Some(&wanted) {
                            commands.extend(forms::switched(&own, &snapshot.params, wanted));
                        }
                    }
                }
            }
            if let Some(asked) = asked.corrections {
                let loaded = setup.terms.iter().filter_map(|term| term.spec());
                commands.push(Command::SetTerms {
                    pattern: pattern.clone(),
                    terms: terms(asked, loaded.collect())?,
                });
            }
            commands.extend(without);
            // The operations have to fit the symmetry, and a phase has one of the two structures:
            // an old one goes before all, a new one comes after both.
            let mut waves = None;
            if let (Some(given), Some(phase)) = (asked.modulated, &phase) {
                let own = magnetic::phase(&snapshot, Some(phase))?;
                let wanted = modulated::read(given, &own, |path| table(server, path))?;
                let set = |modulated| Command::SetModulated {
                    phase: phase.clone(),
                    modulated,
                };
                let now = modulated::current(&snapshot, phase)?;
                if wanted.is_none() {
                    commands.insert(0, set(None));
                } else if now != wanted {
                    if now.is_some() && asked.symmetry.is_some() {
                        commands.insert(0, set(None));
                    }
                    waves = Some(set(wanted));
                }
            }
            // Much of what a phase can have besides rules faults out.
            let mut stack = None;
            if let (Some(given), Some(phase)) = (asked.faults, &phase) {
                let set = |faults| Command::SetFaults {
                    phase: phase.clone(),
                    faults,
                };
                if given == "none" {
                    commands.insert(0, set(None));
                } else {
                    let faults = serde_json::from_value(given);
                    let faults = faults.map_err(|error| format!("faults: {error}"))?;
                    stack = Some(set(Some(faults)));
                }
            }
            if let Some(file) = asked.resolution {
                commands.push(Command::LoadResolution {
                    pattern: pattern.clone(),
                    path: server.folders.input(&file.path)?,
                    res: file.res,
                    bank: file.bank,
                    wavelengths: file.wavelengths,
                });
            }
            if let Some(asked) = asked.background {
                if asked.terms > 100 {
                    return Err("background: at most 100 terms".into());
                }
                let points = setup.data.two_theta.len();
                if asked
                    .filter
                    .is_some_and(|window| !(1..=points).contains(&window))
                {
                    return Err(format!("background: a filter from 1 to {points} points"));
                }
                let loaded = setup.background_parts.iter().filter_map(|part| part.spec());
                commands.push(Command::SetBackground {
                    pattern: pattern.clone(),
                    terms: asked.terms,
                    parts: parts(asked.parts, loaded.collect())?,
                    filter: asked.filter,
                    least: asked.least,
                });
            }
            if let Some(path) = &asked.background_file {
                commands.push(Command::LoadBackground {
                    pattern: pattern.clone(),
                    path: server.folders.input(path)?,
                });
            }
            let mut list = None;
            if let Some(phase) = phase {
                // A list fits one symmetry and rules out bodies and restraints of the atoms: an old
                // one goes before these are set, a new one comes after.
                if let Some(IntensitiesName::Atoms) = asked.intensities {
                    commands.push(Command::SetIntensities {
                        pattern: pattern.clone(),
                        phase: phase.clone(),
                        intensities: None,
                    });
                }
                if let Some(operations) = asked.symmetry {
                    commands.push(Command::SetSymmetry {
                        phase: phase.clone(),
                        operations,
                    });
                }
                list = match asked.intensities {
                    None | Some(IntensitiesName::Atoms) => None,
                    Some(IntensitiesName::File { path, amount }) => {
                        Some(Command::LoadIntensities {
                            pattern: pattern.clone(),
                            phase: phase.clone(),
                            path: server.folders.input(&path)?,
                            amount: amount.into(),
                        })
                    }
                    Some(IntensitiesName::List {
                        amount,
                        reflections,
                    }) => {
                        let reflections = reflections.iter().map(|one| Listed {
                            hkl: one.hkl,
                            multiplicity: one.multiplicity,
                            value: one.value,
                        });
                        Some(Command::SetIntensities {
                            pattern: pattern.clone(),
                            phase: phase.clone(),
                            intensities: Some(Listing {
                                amount: amount.into(),
                                reflections: reflections.collect(),
                            }),
                        })
                    }
                };
                if let Some(asked) = asked.form_factors {
                    let read = asked.into_iter().map(|(label, curve)| {
                        let curve = serde_json::from_value::<FormFactor>(curve);
                        let curve =
                            curve.map_err(|error| format!("form_factors: {label}: {error}"));
                        curve.map(|curve| (label, curve))
                    });
                    commands.push(Command::SetFormFactors {
                        pattern: pattern.clone(),
                        phase: phase.clone(),
                        form_factors: read.collect::<Result<_, String>>()?,
                    });
                }
                if let Some(asked) = asked.shells {
                    let read = asked.into_iter().map(|(label, shell)| {
                        let shell = serde_json::from_value::<crate::engine::Cloud>(shell);
                        let shell = shell.map_err(|error| format!("shells: {label}: {error}"));
                        shell.map(|shell| (label, shell))
                    });
                    let shells: BTreeMap<_, _> = read.collect::<Result<_, String>>()?;
                    // A magnetic structure or waves given along with none can come only after them.
                    let at = if shells.is_empty() { 0 } else { commands.len() };
                    let phase = phase.clone();
                    commands.insert(at, Command::SetShells { phase, shells });
                }
                if let Some(asked) = asked.scattering_lengths {
                    let read = asked.into_iter().map(|(label, length)| {
                        let wrong = format!(
                            "scattering_lengths: {label}: {length} is neither a number nor [real, \
                             imaginary]"
                        );
                        let length = serde_json::from_value::<ScatteringLength>(length);
                        length.map(|length| (label, length)).map_err(|_| wrong)
                    });
                    commands.push(Command::SetScatteringLengths {
                        pattern: pattern.clone(),
                        phase: phase.clone(),
                        lengths: read.collect::<Result<_, String>>()?,
                    });
                }
                if let Some(AnomalousName { table, sites }) = asked.anomalous {
                    commands.push(Command::SetAnomalous {
                        pattern: pattern.clone(),
                        phase: phase.clone(),
                        anomalous: Anomalous { table, sites },
                    });
                }
                if let Some(own_widths) = asked.own_widths {
                    commands.push(Command::SetOwnWidths {
                        pattern: pattern.clone(),
                        phase: phase.clone(),
                        own_widths,
                    });
                }
                if let Some(extraction) = asked.extraction {
                    let extraction = serde_json::from_value(extraction);
                    commands.push(Command::SetExtraction {
                        pattern: pattern.clone(),
                        phase: phase.clone(),
                        extraction: extraction.map_err(|error| format!("extraction: {error}"))?,
                    });
                }
                if let Some(lebail) = asked.lebail {
                    // Waves without moments ask for it.
                    let at = if lebail && has_magnetic {
                        0
                    } else {
                        commands.len()
                    };
                    let own = Command::SetLeBail {
                        pattern: pattern.clone(),
                        phase,
                        lebail,
                    };
                    commands.insert(at, own);
                }
            }
            if let Some(particle_um) = asked.particle_um {
                commands.push(Command::SetParticles {
                    pattern: pattern.clone(),
                    particle_um,
                });
            }
            if let Some(texts) = asked.restraints {
                let read = texts.iter().map(|text| restraints::parse(text));
                commands.push(Command::SetRestraints(read.collect::<Result<_, _>>()?));
            }
            commands.extend(asked.restraints_by_chi2.map(Command::SetRestraintsByChi2));
            if let Some(asked) = asked.bodies {
                commands.push(Command::SetBodies(bodies(&snapshot, asked)?));
            }
            commands.extend(list);
            commands.extend(waves);
            commands.extend(stack);
            // Last, as only the last change's notes are in the answer.
            if let Some(CalibrationName { refined }) = asked.calibration {
                commands.push(Command::TakeCalibration {
                    pattern: pattern.clone(),
                    refined,
                });
            }
            if commands.is_empty() {
                return Err("nothing to change".into());
            }
            let anew = commands.iter().any(makes_parameters_anew);
            let before = snapshot;
            let snapshot = project
                .change(caller(asked.base_revision), commands)
                .map_err(words)?;
            let mut changed = Changed::of(&snapshot);
            if anew {
                changed.notes.extend(snapshot.lost_ties(&before));
            }
            answer(&changed)
        })
        .await
    }

    #[tool(
        description = "Start a refinement and return its job number at once. The project refuses changes until it ends, and is changed only if it converges."
    )]
    async fn refine(
        &self,
        Parameters(asked): Parameters<Refine>,
    ) -> Result<CallToolResult, ErrorData> {
        self.run(move |server| {
            let method = asked.method.into();
            answer(&server.start(asked.base_revision, Command::Refine { method })?)
        })
        .await
    }

    #[tool(
        description = "How far a job is and how it ended: `revision`, the one that it made, or started from if it made none, for the base_revision of the next call; `changed_since` if the project has gone on from there, so that view_state comes first; iteration, chi2, the files of a sequence, the solutions of a search, the cells that index found, and the candidates of compare_cells, and the structures of survey_structures, 50 at once: `behind` is ln of the odds of the first one against each, and below 5 nothing is decided. Of a sequence the last 20 files come with their end and Rwp only; `first_file` gives 10 in full from that one on: values, problems, warnings and notes. `verdict` is the whole in one sentence, to be passed on as it is; `not_accepted`, `warned` and `rwp_risen` have numbers of files. Accepted means only that the fit converged on a solution: one with `warnings` may have a model that no longer fits. `from_file` is what the data file says of the pattern, such as its temperature, and `x_axis` the value that was given with run_sequence. get_result and plot open one file with `file`. A note on the data comes only with the first file it is true of, so look at file 1 too. `summary`, once the job has ended and without `first_file`, has each refined quantity, share and cell volume over all accepted files: extremes, weighted mean, and slope; a `chi2` near 1 means that the values scatter as their esds say, as a constant or, in `trend`, as a straight line.",
        annotations(read_only_hint = true)
    )]
    async fn job_status(
        &self,
        Parameters(asked): Parameters<Progress>,
    ) -> Result<CallToolResult, ErrorData> {
        self.run(move |server| {
            let project = server.project()?;
            // Before the status, which then has what the job itself made up to here.
            let now = project.snapshot();
            let status = job_status(&project, asked.job)?;
            let mut value = progress(&status, asked.first_file);
            if status.snapshot.opening != now.opening {
                value["revision"] = Value::Null;
                value["former_project"] = json!(format!(
                    "another project is open now, so that no revision of the job counts. {LOOK_FIRST}"
                ));
            } else if value["revision"].as_u64() < Some(now.revision) {
                value["changed_since"] = json!(went_on(&now));
                server.knows(&now);
            }
            let sequence = status.kind == crate::project::Kind::Sequence;
            let whole = sequence && status.end.is_some() && asked.first_file.is_none();
            if asked.against.is_some() || whole && status.tally().accepted > 1 {
                let summary = status.summary(asked.against.as_deref()).map_err(words)?;
                value["summary"] = json!(summary);
            }
            if let Some(number) = asked.cell {
                value["indexed"] = match &status.end {
                    Some(crate::project::End::Waves { found, .. }) => waves::assigned(found, number)?,
                    _ => cells::assigned(&status, number)?,
                };
            }
            answer(&value)
        })
        .await
    }

    #[tool(description = "Stop a job at its next iteration. The project stays as it was.")]
    async fn cancel(
        &self,
        Parameters(asked): Parameters<JobId>,
    ) -> Result<CallToolResult, ErrorData> {
        self.run(move |server| {
            let request = Command::Cancel { id: asked.job };
            (server.project()?.execute_as(ANY, request)).map_err(words)?;
            answer(&json!({ "job": asked.job, "cancel_requested": true }))
        })
        .await
    }

    #[tool(
        description = "The result of a refinement. First a verdict in one sentence and what speaks against the result (not converged, iteration limit, parameters at bounds, negative displacements, large correlations, warnings), then notes, which only tell what the result rests on and ask for nothing, then R values, values with standard uncertainties, and the regions with the largest misfit. A low R value does not make up for a problem, and converged alone only means that the calculation ended. If it did not converge, last_freed names the parameters to fix again first. `job` with `file` gives that of one file of a sequence.",
        annotations(read_only_hint = true)
    )]
    async fn get_result(
        &self,
        Parameters(asked): Parameters<Which>,
    ) -> Result<CallToolResult, ErrorData> {
        self.run(move |server| {
            with_units(&found(&server.project()?, asked.job, asked.file, asked.revision)?.judged)
        })
        .await
    }

    #[tool(
        description = "A picture (PNG) of the observed and calculated patterns, their difference and the reflection marks of each phase, in a range of 2theta, time of flight or energy. Of a list of intensities it shows the observed against the calculated ones, for a range of reflection numbers. `against` lays the calculated curve of a second snapshot over it, to see where two models differ. `job` with `file` shows one file of a sequence with its own values. Regions that are left out of the fit are shaded.",
        annotations(read_only_hint = true)
    )]
    async fn plot(&self, Parameters(asked): Parameters<Plot>) -> Result<CallToolResult, ErrorData> {
        self.run(move |server| server.picture(&asked)).await
    }

    #[tool(
        description = "A picture of many patterns at once, from data files or from the frames of an NXazint1d file, to see what changes in a series before it is refined: lines one behind the other (stacked), a surface in 3D, or from above with the intensity as colour (contour). The data are not changed and the project is not needed. With `path` it goes to a PNG or SVG file in the project folder or the export folder.",
        annotations(destructive_hint = false)
    )]
    async fn plot_series(
        &self,
        Parameters(asked): Parameters<PlotSeries>,
    ) -> Result<CallToolResult, ErrorData> {
        self.run(move |server| {
            let mut asked = asked;
            for file in &mut asked.files {
                *file = server.folders.input(file)?;
            }
            let axis = match server.project() {
                Err(_) => Axis::default(),
                Ok(project) => {
                    let snapshot = shown(&project, None)?;
                    let patterns = &snapshot.experiment.patterns;
                    patterns
                        .first()
                        .map_or_else(Axis::default, |own| Axis::of(&own.setup))
                }
            };
            let format = asked.path.as_deref().map_or(Ok(Format::Png), Format::of)?;
            let (file, words) = stack::picture(&asked, axis.title(), format)?;
            let Some(path) = &asked.path else {
                return Ok(CallToolResult::success(vec![
                    ContentBlock::text(words),
                    image(&file),
                ]));
            };
            let (path, ()) = server.folders.write(path, |path| {
                std::fs::write(path, &file).map_err(|e| format!("{}: {e}", path.display()))
            })?;
            answer(&json!({ "path": path, "shows": words }))
        })
        .await
    }

    #[tool(
        description = "A picture of a plane of the reciprocal lattice perpendicular to a direction u v w of the crystal, at any level h·u + k·v + l·w, or with `all_levels` of the whole body, seen from the side that `view` says: allowed nodes as dots, those that the group forbids as crosses, satellites of propagation vectors. Of a phase of the project, or of a cell and a group. Intensities are discs whose area goes with |F|: F² of the phase in a pattern with `shown`, or a file of measured intensities of a crystal; equivalents of the group get the same one unless `as_measured`. `angles` puts settings of a four-circle diffractometer on it as rings and gives their h k l, as a help to index a crystal; with `ub` in the orientation of the crystal. Nothing of the project is changed. With `path` the picture goes to a PNG or SVG file in the project folder or the export folder.",
        annotations(destructive_hint = false)
    )]
    async fn reciprocal_plane(
        &self,
        Parameters(asked): Parameters<AskedPlane>,
    ) -> Result<CallToolResult, ErrorData> {
        self.run(move |server| {
            let mut asked = asked;
            for file in [&mut asked.file, &mut asked.angles].into_iter().flatten() {
                *file = server.folders.input(file)?;
            }
            let project = asked.needs_phase().then(|| server.project()).transpose()?;
            let format = asked.path.as_deref().map_or(Ok(Format::Png), Format::of)?;
            let found = asked.answer(project.as_ref())?;
            let file = planes::picture(&found, &asked.view, asked.size, format)?;
            let Some(path) = &asked.path else {
                return Ok(CallToolResult::success(vec![
                    ContentBlock::text(found.text()),
                    image(&file),
                ]));
            };
            let (path, ()) = server.folders.write(path, |path| {
                std::fs::write(path, &file).map_err(|e| format!("{}: {e}", path.display()))
            })?;
            answer(&json!({ "path": path, "shows": found.text() }))
        })
        .await
    }

    #[tool(
        description = "The sum, the mean or the difference (the first less the second) of the patterns of data files or of the frames of an NXazint1d file, written to a new data file in the project folder or the export folder, for new_project or load_data. Uncertainties are carried along; a file without them is taken as counts, and one that was normalised leaves the result without. A name that ends in .h5 gives an NXazint1d file, which keeps the wavelength, the corrections and values such as the temperature (the mean of those of the patterns; of a difference those of the first) of NXazint1d files; any other name gives text (xye), which does not. Patterns with other points are brought to those of the first. The files themselves are not changed, and the project is not needed.",
        annotations(destructive_hint = false)
    )]
    async fn combine_patterns(
        &self,
        Parameters(asked): Parameters<CombinePatterns>,
    ) -> Result<CallToolResult, ErrorData> {
        self.run(move |server| {
            let files = server.folders.inputs(&asked.files)?;
            let made = asked.combination(files)?.run()?;
            let write = |path: &Path| made.write(path);
            let (path, ()) = server.folders.write(&asked.path, write)?;
            let places = &made.pattern.two_theta;
            answer(&json!({
                "path": path,
                "made_of": made.title,
                "points": places.len(),
                "range": [places[0], places[places.len() - 1]],
                "has_uncertainties": made.pattern.sigma.is_some(),
                "notes": made.notes,
            }))
        })
        .await
    }

    #[tool(
        description = "The area of a pattern between two places of its x axis by trapezoids: in all, of the straight background through the means of a few points at each limit, and net of it, with the highest point, the centroid, the full width at half height and the net area by the height of what stands above the background. Uncertainties are those of the counts; data without them are taken as counts. The pattern is that of a data file, or a measured one of the project. Nothing is fitted: for overlapping peaks use find_peaks.",
        annotations(read_only_hint = true)
    )]
    async fn integrate_pattern(
        &self,
        Parameters(asked): Parameters<IntegratePattern>,
    ) -> Result<CallToolResult, ErrorData> {
        self.run(move |server| {
            let source = server.source(
                (asked.file.as_deref(), asked.layout.as_deref()),
                asked.frame,
                asked.pattern.as_deref(),
            )?;
            let limits = Limits {
                from: asked.from,
                to: asked.to,
                ends: asked.ends.unwrap_or(3),
            };
            let area = limits.area(&source)?;
            let known = |(value, esd): (f64, Option<f64>)| json!({ "value": value, "esd": esd });
            let Area { from, to, .. } = area;
            answer(&json!({
                "pattern": area.of,
                "range": [from, to],
                "points": area.points,
                "area": known(area.total),
                "background": known(area.background),
                "net_area": known(area.net),
                "highest_at": area.at,
                "height": known(area.height),
                "centroid": area.centroid.map(known),
                "fwhm": area.fwhm,
                "net_area_by_height": area.breadth,
                "background_at_limits": area.line,
                "notes": area.notes,
            }))
        })
        .await
    }

    #[tool(
        description = "One pattern made into other data, written as text (xye) to a new file in the project folder or the export folder, for new_project or load_data. derivative: the slope at every point, from the parabola fitted to the points around it, not over gaps. convert: the same points over 2θ at another wavelength, time of flight, energy, d, Q, 1/d or sin θ/λ. efficiency and correct: how much the detector counts at each point, from a sample that scatters evenly, and a pattern divided by it. adjust: the points moved, cut, smoothed, freed of a background, scaled and brought to equal steps; it also says what share of the area is above the background. The pattern is that of a data file, or a measured one of the project. Uncertainties are carried along; data without them are taken as counts. The source is not changed.",
        annotations(destructive_hint = false)
    )]
    async fn change_pattern(
        &self,
        Parameters(asked): Parameters<ChangePattern>,
    ) -> Result<CallToolResult, ErrorData> {
        self.run(move |server| {
            let source = server.source(
                (asked.file.as_deref(), asked.layout.as_deref()),
                asked.frame,
                asked.pattern.as_deref(),
            )?;
            let made = asked
                .change
                .of(|file| server.folders.input(file))?
                .run(&source)?;
            let write = |path: &Path| made.write(path);
            let (path, ()) = server.folders.write(&asked.path, write)?;
            let places = &made.pattern.two_theta;
            answer(&json!({
                "path": path,
                "made_of": made.title,
                "points": places.len(),
                "range": [places[0], places[places.len() - 1]],
                "has_uncertainties": made.pattern.sigma.is_some(),
                "notes": made.notes,
            }))
        })
        .await
    }

    #[tool(
        description = "The history: every snapshot with who made it (human or ai) and by which command. Those marked same_step were made by the same call as the one before.",
        annotations(read_only_hint = true)
    )]
    async fn list_snapshots(&self) -> Result<CallToolResult, ErrorData> {
        self.run(move |server| {
            let history = history(&server.project()?)?;
            server.knows(history.last().expect("never empty"));
            let list: Vec<Entry> = history
                .iter()
                .map(|snapshot| Entry::new(snapshot))
                .collect();
            answer(&json!({
                "current": history.last().map(|snapshot| snapshot.revision),
                "snapshots": list,
            }))
        })
        .await
    }

    #[tool(
        description = "What differs between two snapshots: parameters, models and R values.",
        annotations(read_only_hint = true)
    )]
    async fn compare(
        &self,
        Parameters(asked): Parameters<Compare>,
    ) -> Result<CallToolResult, ErrorData> {
        self.run(move |server| {
            let project = server.project()?;
            let (from, to) = (
                shown(&project, Some(asked.from))?,
                shown(&project, Some(asked.to))?,
            );
            with_units(&compare(&from, &to))
        })
        .await
    }

    #[tool(
        description = "Correlations between the refined parameters of the refinement that made a snapshot: the strong pairs, the strongest first, and on request the whole matrix. A parameter at a bound is not among them. Two parameters near ±1 are not told apart by the data: fix one, tie them, or add data or a restraint.",
        annotations(read_only_hint = true)
    )]
    async fn correlations(
        &self,
        Parameters(asked): Parameters<AskedCorrelations>,
    ) -> Result<CallToolResult, ErrorData> {
        self.run(move |server| {
            let snapshot = shown(&server.project()?, asked.revision)?;
            let found = Correlations::of(&snapshot)?;
            let above = asked.above.unwrap_or(correlation::STRONG);
            let mut told = json!({
                "revision": snapshot.revision,
                "above": above,
                "pairs": found.strong(above),
            });
            if asked.matrix {
                told["names"] = json!(found.names);
                told["matrix"] = json!(found.matrix);
            }
            answer(&told)
        })
        .await
    }

    #[tool(
        description = "The reflections of a snapshot in the order of their positions: indices, d, position, width, |F|² observed and calculated, and the size and strain that the refined widths stand for. For a reflection that overlaps with others the observed value leans on the model. `count` is how many there are in the range; export writes all to a file. Of a list of integrated intensities it has the means over the equivalents by the magnetic or space group, with R_int.",
        annotations(read_only_hint = true)
    )]
    async fn reflections(
        &self,
        Parameters(asked): Parameters<AskedReflections>,
    ) -> Result<CallToolResult, ErrorData> {
        self.run(move |server| {
            let project = server.project()?;
            let (pattern, phase) = (asked.pattern.as_deref(), asked.phase.as_deref());
            let found = reflections::reflections(&project, asked.revision, pattern, phase)?;
            if let Some(Ok(merged)) = &found.merged {
                if asked.min.or(asked.max).is_some() {
                    return Err("the reflections of a list have no position".into());
                }
                return answer(&json!({
                    "pattern": found.pattern,
                    "merged": reflections::shown_merged(merged, asked.most.unwrap_or(50)),
                    "about": reflections::ABOUT_MERGED,
                }));
            }
            let (min, max) = (
                asked.min.unwrap_or(f64::NEG_INFINITY),
                asked.max.unwrap_or(f64::INFINITY),
            );
            let inside = found.list.iter();
            let inside: Vec<_> = inside
                .filter(|own| (min..=max).contains(&own.position))
                .collect();
            let shown = inside.iter().take(asked.most.unwrap_or(50));
            let shown = shown.map(|own| reflections::shown(found.axis, own));
            answer(&json!({
                "pattern": found.pattern,
                "count": inside.len(),
                "reflections": shown.collect::<Vec<_>>(),
                "about": reflections::ABOUT,
            }))
        })
        .await
    }

    #[tool(
        description = "The pairs of atoms whose peaks make a G(r), by distance: which atoms, how many of them the cell has, and the area and width of their peak. It tells what a peak of the data is made of, and from which distance on the peaks overlap.",
        annotations(read_only_hint = true)
    )]
    async fn pairs(
        &self,
        Parameters(asked): Parameters<AskedPairs>,
    ) -> Result<CallToolResult, ErrorData> {
        self.run(move |server| {
            let snapshot = shown(&server.project()?, asked.revision)?;
            let pattern = pattern_name(&snapshot, asked.pattern.as_deref())?;
            let found = pairs::listed(&snapshot, &pattern, asked.phase.as_deref(), asked.reach)?;
            let most = asked.most.unwrap_or(50);
            let mut kept = Vec::new();
            for phase in snapshot.experiment.patterns.iter().flat_map(|own| {
                let own = (own.name == pattern).then_some(&own.setup.phases);
                own.into_iter().flatten()
            }) {
                let of_phase = found.list.iter().filter(|own| own.phase == phase.name);
                kept.extend(of_phase.take(most).map(|own| {
                    json!({
                        "phase": own.phase, "atoms": own.atoms, "distance": own.distance,
                        "count": own.count, "area": own.area, "fwhm": own.fwhm,
                        "factor": own.factor,
                    })
                }));
            }
            answer(&json!({
                "pattern": found.pattern,
                "reach": found.reach,
                "count": found.list.len(),
                "pairs": kept,
                "about": pairs::ABOUT,
            }))
        })
        .await
    }

    #[tool(
        description = "The peaks and holes of a Fourier map of a phase, with the phases of its model: a difference map shows what the model lacks, by a peak away from every atom, or has too much of. The amplitudes come from Rietveld's partition of the data, which leans on the model where reflections overlap, so that a peak is a hint to test by a refinement. A patterson map needs no phases: its peaks are vectors between atoms, with their length and the pair of atoms whose vector is nearest. Magnetic scattering has no map. `section` adds a picture of a plane through the map. `map.from` makes the map of coefficients in a file instead. export writes the map itself.",
        annotations(read_only_hint = true)
    )]
    async fn density(
        &self,
        Parameters(asked): Parameters<AskedDensity>,
    ) -> Result<CallToolResult, ErrorData> {
        self.run(move |server| {
            let project = server.project()?;
            let of = [asked.pattern.as_deref(), asked.phase.as_deref()];
            let found = server.map(&project, asked.revision, of, asked.map.as_ref())?;
            let mut told = answer(&found.shown())?;
            if let Some(asked) = asked.section {
                let cut = found.section(asked)?;
                let words = [cut.plane(), cut.summary()].join("; ");
                told.content.push(ContentBlock::text(words));
                told.content.push(image(&contours(&cut, Format::Png)?));
            }
            Ok(told)
        })
        .await
    }

    #[tool(
        description = "Put points found in the data in the place of the points of the background, or of its polynomial: the range is divided into parts of as many data points each, and each gives the mean of its lowest stretch, unless it lies within a peak. The answer is the snapshot and the points [position, height]. Look at them with plot. They are fixed; set_parameters frees the heights, `pattern/background/point*`. The background must not have a Fourier filter."
    )]
    async fn find_background(
        &self,
        Parameters(asked): Parameters<FindBackground>,
    ) -> Result<CallToolResult, ErrorData> {
        self.run(move |server| {
            let project = server.project()?;
            let base = shown(&project, Some(asked.base_revision))?;
            let pattern = pattern_name(&base, asked.pattern.as_deref())?;
            let usual = Find::default();
            let how = Find {
                from: asked.from,
                to: asked.to,
                points: asked.points.unwrap_or(usual.points),
                threshold: asked.threshold.unwrap_or(usual.threshold),
            };
            let commands = background::pick_found(&base, &pattern, how)?;
            let made = project.change(caller(asked.base_revision), commands);
            let snapshot = made.map_err(words)?;
            let mut told = json!(Changed::of(&snapshot));
            told["points"] = json!(background::points(&snapshot, &pattern)?);
            answer(&told)
        })
        .await
    }

    #[tool(
        description = "Find the peaks of a pattern and fit each by itself, without a model of the sample, in the place of the list it has. The answer is the new list: place, spacing d, width, height and area with uncertainties, and whether it is used. A weak one whose like stands beside the other strong lines too, as from the band of a monochromator or a weak line of the source, is part of the shape of the lines and is not used; `notes` tells how many. The parameters and the last refinement stay as they are. The list is what a search of the cell starts from; put it right with edit_peaks, then call index."
    )]
    async fn find_peaks(
        &self,
        Parameters(asked): Parameters<FindPeaks>,
    ) -> Result<CallToolResult, ErrorData> {
        self.run(move |server| {
            let pattern = pattern_name(&server.project()?.snapshot(), asked.pattern.as_deref())?;
            let command = Command::FindPeaks {
                pattern: pattern.clone(),
                search: asked.search(),
            };
            let caller = Caller {
                threads: asked.threads.unwrap_or(0),
                ..caller(asked.base_revision)
            };
            let made = server.project()?.change(caller, vec![command]);
            let snapshot = made.map_err(words)?;
            answer(&peaks::found(&snapshot, &pattern)?)
        })
        .await
    }

    #[tool(
        description = "Change the list of peaks of a pattern: add, remove, move or fit peaks, or say which of them the cell has to explain; for a mixture, rest leaves those that the cell of one phase does not explain, for index to go on with. The answer is the new list. Peaks of a region that is excluded, or of data that are replaced, leave the list by themselves."
    )]
    async fn edit_peaks(
        &self,
        Parameters(asked): Parameters<EditPeaks>,
    ) -> Result<CallToolResult, ErrorData> {
        self.run(move |server| {
            let pattern = pattern_name(&server.project()?.snapshot(), asked.pattern.as_deref())?;
            let command = Command::EditPeaks {
                pattern: pattern.clone(),
                edit: asked.change.of(&server.project()?)?,
            };
            let caller = Caller {
                threads: asked.threads.unwrap_or(0),
                ..caller(asked.base_revision)
            };
            let made = server.project()?.change(caller, vec![command]);
            let snapshot = made.map_err(words)?;
            answer(&peaks::list(&snapshot, Some(&pattern))?)
        })
        .await
    }

    #[tool(
        description = "The list of peaks of a pattern, in which a person at the window sees the same numbers. An uncertainty that the data do not determine is null, and so is d where the place has none.",
        annotations(read_only_hint = true)
    )]
    async fn list_peaks(
        &self,
        Parameters(asked): Parameters<ListPeaks>,
    ) -> Result<CallToolResult, ErrorData> {
        self.run(move |server| {
            let snapshot = shown(&server.project()?, asked.revision)?;
            answer(&peaks::list(&snapshot, asked.pattern.as_deref())?)
        })
        .await
    }

    #[tool(
        description = "Where the planes of a peak at two_theta also reflect the other lines of the X-ray tube: Kα2, Kβ and Lα of tungsten from the filament, and any wavelengths that you give, such as half of the wavelength behind a monochromator. A weak peak at one of these places is not of the sample, so keep it out of use with edit_peaks. The tube is known by the pattern's wavelength; others need wavelengths. two_theta is null where the line has no reflection.",
        annotations(read_only_hint = true)
    )]
    async fn other_lines(
        &self,
        Parameters(asked): Parameters<OtherLines>,
    ) -> Result<CallToolResult, ErrorData> {
        self.run(move |server| {
            let snapshot = shown(&server.project()?, asked.revision)?;
            let (pattern, own) = (asked.pattern.as_deref(), &asked.wavelengths);
            answer(&peaks::other_lines(
                &snapshot,
                pattern,
                asked.two_theta,
                own,
            )?)
        })
        .await
    }

    #[tool(
        description = "Distances and angles between the atoms of a snapshot, with uncertainties where a refinement ended. Each is written as set_model takes it for a restraint; with a σ the answer has whole restraints to the present values, one for those that symmetry makes the same and none for what no position changes. A restraint should say what is known from elsewhere: put the known value in place of the present one where there is one, and leave out what is not known. Those of a modulated phase are between the average positions.",
        annotations(read_only_hint = true)
    )]
    async fn geometry(
        &self,
        Parameters(asked): Parameters<Geometry>,
    ) -> Result<CallToolResult, ErrorData> {
        self.run(move |server| {
            let reach = asked.reach.unwrap_or(REACH);
            let project = server.project()?;
            let (snapshot, found) = geometry(&project, asked.revision, reach)?;
            let soft = Soft {
                reach,
                distances: asked.sigma_distances,
                angles: asked.sigma_angles,
            };
            let made = restraints::made(&project, Some(snapshot.revision), soft)?;
            let found = found.iter().map(
                |one| json!({ "of": one.quantity.to_string(), "value": one.value, "esd": one.esd }),
            );
            answer(&json!({
                "revision": snapshot.revision,
                "found": found.collect::<Vec<_>>(),
                "restraints": made.iter().map(restraints::text).collect::<Vec<_>>(),
                "average_positions_of": modulated::phases(&snapshot),
            }))
        })
        .await
    }

    #[tool(
        description = "What an ion meets at every place of the cell of a phase, by bond valences: |sum − charge| in valence units, or with `wells` its energy in eV (bonds as Morse potentials and a screened repulsion of like charges). Gives the minima with the nearest atom, the values at the ion's own atoms, the share of the cell near the minimum, and how far above the minimum the ion can first go without end along a, b and c and in one, two and three directions. These heights are for a rigid crystal: compare them between structures, they are not measured activation energies. Never take r0, distances of lowest energy or radii from memory: ask the person for them and where they are from. export writes the map.",
        annotations(read_only_hint = true)
    )]
    async fn valence_map(
        &self,
        Parameters(asked): Parameters<landscape::Asked>,
    ) -> Result<CallToolResult, ErrorData> {
        self.run(move |server| {
            let asked = server.with_table(asked)?;
            answer(&landscape::landscape(&server.project()?, &asked)?.shown())
        })
        .await
    }

    #[tool(
        description = "Bond valences of many structures in one run, each as its CIF has it: the charges as charges finds them, the instability indices, and with `map` how far the ion that may move has to rise to go through, as in valence_map. Returns the job number at once; job_status has the structures and a summary. The project may be empty and stays as it is. Charges and the ion are guesses, and the parameters are for the person to give, as for bond_valences."
    )]
    async fn survey_structures(
        &self,
        Parameters(asked): Parameters<AskedSurvey>,
    ) -> Result<CallToolResult, ErrorData> {
        self.run(move |server| {
            let files = server.folders.inputs(&asked.files)?;
            let wanted = server.with_table(landscape::Asked {
                ion: asked.ion,
                charges: asked.charges,
                pairs: asked.pairs,
                table: asked.table,
                wells: asked.wells,
                energy: asked.energy,
                radii: asked.radii,
                screening: asked.screening,
                reach: asked.reach,
                step: asked.step,
                above: asked.above,
                ..landscape::Asked::default()
            })?;
            let survey = survey::survey(files, &wanted, asked.map)?;
            answer(&server.start(asked.base_revision, Command::Survey(Box::new(survey)))?)
        })
        .await
    }

    #[tool(
        description = "The layers of a phase with faults (set_model `faults`) apart from its pattern. `draw` gives an order of layers at random with the probabilities, the same for the same seed, with pieces held if wanted, and `base_revision` makes it the order of the phase. `rod` gives |F|² per layer along h k l for any l, `image` a plane of reciprocal space as electron diffraction shows it (one scattering, a flat Ewald sphere), in arbitrary units. `structure` writes a stack, or transitions that repeat, as a CIF or a drawing.",
        annotations(destructive_hint = false)
    )]
    async fn layers(
        &self,
        Parameters(asked): Parameters<AskedLayers>,
    ) -> Result<CallToolResult, ErrorData> {
        self.run(move |server| {
            let project = server.project()?;
            let snapshot = shown(&project, asked.revision)?;
            let of = layers::Of {
                phase: asked.phase,
                pattern: asked.pattern,
            };
            if asked.base_revision.is_some() && (asked.draw.is_none() || asked.revision.is_some()) {
                return Err("`base_revision` goes with `draw` and the current snapshot".into());
            }
            if asked.path.is_some() {
                project.may_change(ANY).map_err(words)?;
            }
            let write = |file: &[u8]| -> Result<Option<PathBuf>, String> {
                let Some(path) = &asked.path else {
                    return Ok(None);
                };
                let (path, ()) = server.folders.write(path, |path| {
                    std::fs::write(path, file).map_err(|e| format!("{}: {e}", path.display()))
                })?;
                Ok(Some(path))
            };
            match (&asked.draw, &asked.rod, &asked.image, &asked.structure) {
                (Some(draw), None, None, None) => {
                    if asked.path.is_some() {
                        return Err("`path` is for a rod, an image or a structure".into());
                    }
                    let found = layers::draw(&snapshot, &of, draw)?;
                    if let Some(base) = asked.base_revision {
                        let command = vec![found.command()];
                        project.change(caller(base), command).map_err(words)?;
                    }
                    answer(&found.shown())
                }
                (None, None, None, Some(own)) => {
                    let path = asked.path.as_deref();
                    let path = path.ok_or("a structure needs the `path` of its file")?;
                    let order = own.order(&snapshot, &of)?;
                    let made = layers::structure(&snapshot, &of, &order, own.cells, path)?;
                    let path = write(made.text.as_bytes())?;
                    answer(&json!({ "revision": made.revision, "path": path, "about": made.about }))
                }
                (None, Some(rod), None, None) => {
                    let found = layers::rod(&snapshot, &of, rod)?;
                    let path = asked.path.as_deref();
                    let file = path.map(|path| found.file(path)).unwrap_or_default();
                    let mut shown = found.shown(1000);
                    if let Some(path) = write(file.as_bytes())? {
                        shown["path"] = json!(path);
                    }
                    answer(&shown)
                }
                (None, None, Some(own), None) => {
                    let found = layers::image(&snapshot, &of, own)?;
                    let path = asked.path.as_deref().unwrap_or(Path::new("image.png"));
                    let file = found.file(path)?;
                    let mut shown = found.shown();
                    if let Some(path) = write(&file)? {
                        shown["path"] = json!(path);
                        return answer(&shown);
                    }
                    let mut told = answer(&shown)?;
                    told.content.push(image(&file));
                    Ok(told)
                }
                _ => Err("ask for one of `draw`, `rod`, `image` and `structure`".into()),
            }
        })
        .await
    }

    #[tool(
        description = "The structure of a phase in 3D: the atoms of one or more cells, the bonds, moments and displacements by waves as arrows, polyhedra, ellipsoids of displacement (50 %), a surface of a Fourier or bond valence map, the neighbours of an atom within 3.5 Å, and a picture. Atoms on a face of the cells are drawn on each. An atom of a shared or partly empty place has sectors, white for the empty part. The colours are listed by element. The picture is drawn by the window; without one the answer has only the numbers. export writes the picture alone.",
        annotations(read_only_hint = true)
    )]
    async fn structure(
        &self,
        Parameters(asked): Parameters<AskedStructure>,
    ) -> Result<CallToolResult, ErrorData> {
        self.run(move |server| {
            let sight = asked.sight()?;
            let (_, found, choice) = server.drawn(&asked)?;
            let mut told = answer(&found.told(&choice, asked.around.as_deref())?)?;
            told.content
                .push(server.painted(Drawn::Structure(&found), sight)?);
            Ok(told)
        })
        .await
    }

    #[tool(
        description = "Atoms of a phase, picked by label or with all that bonds lead to (`whole`), as a molecule: its Z-matrix, whose torsions turn about bonds, the torsions that can be varied, and with a name in `body` a rigid body of the atoms where they are. The list gets the body from set_model with `bodies`, beside those that are to stay. An atom that is there by symmetry is written as in restraints, \"O2 -x+1,y,z\"; in a body it is a point without an atom.",
        annotations(read_only_hint = true)
    )]
    async fn fragment(
        &self,
        Parameters(asked): Parameters<FragmentOf>,
    ) -> Result<CallToolResult, ErrorData> {
        self.run(move |server| answer(&fragment(&server.project()?, &asked)?))
            .await
    }

    #[tool(
        description = "The first Brillouin zone of a phase: its corners and faces, and the special points and lines, with their letters, in one part of it that the symmetry repeats. The propagation vectors of the phase and those in `vectors` are moved into this part and marked. All in a*, b* and c* of the phase, without 2π; `axes` has these at right angles in Å⁻¹. The picture is drawn by the window; without one the answer has only the numbers.",
        annotations(read_only_hint = true)
    )]
    async fn brillouin_zone(
        &self,
        Parameters(asked): Parameters<BrillouinZone>,
    ) -> Result<CallToolResult, ErrorData> {
        self.run(move |server| {
            let sight = asked.sight()?;
            let (_, found) = zone::zone(&server.project()?, &asked)?;
            let mut told = answer(&zone::told(&found))?;
            told.content
                .push(server.painted(Drawn::Zone(&found), sight)?);
            Ok(told)
        })
        .await
    }

    #[tool(
        description = "Coordination polyhedra of the atoms of a phase: corners, mean distance, effective distance (N/Σd⁻³)^⅓, distortion as the mean of ((d − mean)/mean)², distance of the atom from the middle of its corners, and volume of the convex hull; for a tetrahedron or an octahedron also the quadratic elongation, 1 when regular, and the variance of the angles in degrees². `contacts` has the spread of the distances between each pair of elements. Look at the distances first and choose `reach` in the gap after the first shell.",
        annotations(read_only_hint = true)
    )]
    async fn polyhedra(
        &self,
        Parameters(asked): Parameters<AskedPolyhedra>,
    ) -> Result<CallToolResult, ErrorData> {
        self.run(move |server| {
            let wanted = Coordination {
                centre: asked.centre,
                corners: asked.corners,
                reach: asked.reach.unwrap_or(REACH),
            };
            let (project, phase) = (server.project()?, asked.phase.as_deref());
            answer(
                &polyhedra::polyhedra(&project, asked.revision, phase, wanted, asked.step)?.shown(),
            )
        })
        .await
    }

    #[tool(
        description = "Bond valence sums of the atoms of a phase, sum of exp((r0 − d)/b) over the neighbours of the opposite charge, beside the charge that each should come near, and the global instability index with its other forms. A sum far from the charge points to a wrong position, species or occupancy, or to parameters that do not fit. Never take r0 from memory: ask the person for a table, or for the numbers and where they are from.",
        annotations(read_only_hint = true)
    )]
    async fn bond_valences(
        &self,
        Parameters(asked): Parameters<AskedValences>,
    ) -> Result<CallToolResult, ErrorData> {
        self.run(move |server| {
            let phase = asked.phase.clone();
            let revision = asked.revision;
            let wanted = server.valences(asked)?;
            let project = server.project()?;
            let found = valence::valences(&project, revision, phase.as_deref(), wanted)?;
            answer(&found.shown())
        })
        .await
    }

    #[tool(
        description = "The charges of the atoms of a phase, for bond_valences and valence_map: common ones of the elements that make the cell neutral, the sign of S, N, P, C and the like by the atoms bonded to them; with a guess of the ion that may move. With pairs or a table the choice of the least instability index comes first. Each atom has one whole charge, so mixed valence on one site is not found; where nothing is neutral the net charge says by how much. Say to the person that it is a guess.",
        annotations(read_only_hint = true)
    )]
    async fn charges(
        &self,
        Parameters(asked): Parameters<AskedValences>,
    ) -> Result<CallToolResult, ErrorData> {
        self.run(move |server| {
            let phase = asked.phase.clone();
            let revision = asked.revision;
            let wanted = server.valences(asked)?;
            let project = server.project()?;
            let found = valence::find_charges(&project, revision, phase.as_deref(), wanted)?;
            answer(&found.shown())
        })
        .await
    }

    #[tool(
        description = "What a propagation vector allows the magnetic moments of an atom, or with `displacements` its shifts, to do: the star and whether −k is in it, the operations that keep k, and for each irreducible representation its characters and its basis vectors as complex components along a, b and c on every atom. The numbers are those of this program; compare characters with other tables. `elements` names the symmetry element of each operation, and `matrices` writes the representation with letters for special numbers, whose values and formulas stand in `constants`: a* is the complex conjugate of a. set_model takes a choice in `magnetic`.",
        annotations(read_only_hint = true)
    )]
    async fn representations(
        &self,
        Parameters(asked): Parameters<Representations>,
    ) -> Result<CallToolResult, ErrorData> {
        self.run(move |server| {
            let snapshot = server.project()?.snapshot();
            let phase = magnetic::phase(&snapshot, asked.phase.as_deref())?;
            let site = magnetic::site(&phase, &asked.atom)?;
            let quantity = match asked.displacements {
                true => magnetic::Quantity::Displacement,
                false => magnetic::Quantity::Moment,
            };
            let irreps = asked
                .irreps
                .map(|source| source.read(|path| text(server, path)));
            let own = magnetic::Own {
                irreps: irreps.transpose()?,
                sublattices: asked.sublattices,
            };
            let choices = magnetic::choices(&phase, site.xyz, asked.k, quantity, &own)?;
            answer(&magnetic::shown(&choices))
        })
        .await
    }

    #[tool(description = "Make an earlier snapshot the current one again.")]
    async fn revert(
        &self,
        Parameters(asked): Parameters<Revert>,
    ) -> Result<CallToolResult, ErrorData> {
        self.run(move |server| {
            let revision = asked.revision;
            server.change(asked.base_revision, Command::Restore { revision })
        })
        .await
    }

    #[tool(
        description = "Take back the last step, whoever made it: everything one call changed, a refinement or an import. The history keeps it, and redo brings it back."
    )]
    async fn undo(&self, Parameters(asked): Parameters<Step>) -> Result<CallToolResult, ErrorData> {
        self.run(move |server| server.step(asked.base_revision, Command::Undo))
            .await
    }

    #[tool(
        description = "Bring back what undo took back, unless something else was changed since."
    )]
    async fn redo(&self, Parameters(asked): Parameters<Step>) -> Result<CallToolResult, ErrorData> {
        self.run(move |server| server.step(asked.base_revision, Command::Redo))
            .await
    }

    #[tool(
        description = "Refine the current model against one data file after another, or the frames of an NXazint1d file, and return the job number at once. The project stays as it is; job_status has the results."
    )]
    async fn run_sequence(
        &self,
        Parameters(asked): Parameters<RunSequence>,
    ) -> Result<CallToolResult, ErrorData> {
        self.run(move |server| {
            let input = |files: &[PathBuf]| server.folders.inputs(files);
            let (files, others, x_axis) = match &asked.list {
                None => {
                    let others = asked.others.iter().map(|other| {
                        Ok(FilesOf {
                            pattern: other.pattern.clone(),
                            files: input(&other.files)?,
                        })
                    });
                    let others = others.collect::<Result<_, String>>()?;
                    let x_axis = asked.x_axis.clone().map(XAxis::from);
                    (input(&asked.files)?, others, x_axis)
                }
                Some(list) => {
                    let named = asked.others.iter().any(|other| !other.files.is_empty());
                    if named || !asked.files.is_empty() || asked.x_axis.is_some() {
                        return Err(
                            "the list names the files and their values: leave out files \
                                    and x_axis"
                                .into(),
                        );
                    }
                    let list = FileList::read(&server.folders.input(list)?)?;
                    let first = asked.pattern.clone().unwrap_or_default();
                    let others = asked.others.iter().map(|other| other.pattern.clone());
                    let patterns: Vec<String> = std::iter::once(first).chain(others).collect();
                    let (files, others) = list.of_patterns(&patterns)?;
                    (files, others, list.x_axis)
                }
            };
            let frames: Option<Frames> = asked.frames.as_deref().map(str::parse).transpose()?;
            let sequence = |table: Option<PathBuf>| {
                Command::Sequence(Sequence {
                    method: asked.method.into(),
                    pattern: asked.pattern.clone(),
                    files: files.clone(),
                    others: others.clone(),
                    frames,
                    start: match asked.start {
                        StartName::Last => Start::Last,
                        StartName::Initial => Start::Initial,
                    },
                    rwp_factor: asked.rwp_factor.unwrap_or(RWP_FACTOR),
                    x_axis: x_axis.clone(),
                    table,
                    cycles: asked.cycles,
                })
            };
            let base = asked.base_revision;
            let Some(table) = &asked.table else {
                return answer(&server.start(base, sequence(None))?);
            };
            let beside = Sequence::beside(table);
            let (paths, mut started) = server.folders.write_all(&[table, &beside], |paths| {
                server.start(base, sequence(Some(paths[0].clone())))
            })?;
            started["table"] = json!(paths[0]);
            started["hdf5"] = json!(paths[1]);
            answer(&started)
        })
        .await
    }

    #[tool(
        description = "Look for the positions of the atoms of one phase, from nothing but its cell, space group and atoms, and return the job number at once. The model is first refined by Le Bail for the intensities, with what is free now, so do that with refine first until it fits; a pattern that is itself a list of a crystal gives its own instead. Then simulated annealing runs several times from random positions. With `moments` it looks for the magnetic moments of a phase of known atoms instead: give it its `magnetic` with set_model first, and refine by Le Bail; texture and scale count as the project has them, except that the scale is fitted where nuclei scatter too. With `waves` it looks for the coefficients of the waves of a `modulated` phase, whose average structure and wave vector stay. The project stays as it is: job_status has the solutions, and take_solution puts one into the project. The solutions are kept until the next search, also while one of them is refined, but not in a saved project."
    )]
    async fn search(
        &self,
        Parameters(asked): Parameters<Search>,
    ) -> Result<CallToolResult, ErrorData> {
        self.run(move |server| {
            let base = asked.base_revision;
            let search = asked.of(&server.project()?.snapshot(), &server.folders)?;
            answer(&server.start(base, Command::Search(Box::new(search)))?)
        })
        .await
    }

    #[tool(
        description = "Look for the cell of an unknown phase from the list of peaks of a pattern, in all crystal systems by two independent methods, and return the job number at once. Find the peaks first with find_peaks, and look at them: the first 20 in use count most, a missing one does no harm, a false one may. A zero shift of the pattern is found with the cell. The project stays as it is: job_status has the cells, the best first by rank, the ln of the odds against so good an agreement by chance, with M(N), F(N) and the indices of the peaks. Below a rank of 10 a cell may be one of chance, whatever its M(N) if many peaks are left over; compare_cells tells the first few apart by the whole pattern. For a mixture allow more lines and more of them left over (lines 40, impurities 30), then edit_peaks with rest and index again for the next phase. `places` gives a plain list of d, q or 2θ to use instead of the peaks of the pattern."
    )]
    async fn index(
        &self,
        Parameters(asked): Parameters<Index>,
    ) -> Result<CallToolResult, ErrorData> {
        self.run(move |server| {
            let base = asked.base_revision;
            let file = asked.cells_file.clone();
            let mut index = crate::project::index::Index::from(asked);
            if let Some(path) = file {
                let path = server.folders.input(Path::new(&path))?;
                index.cells.extend(crate::project::index::cells_of(&path)?);
            }
            answer(&server.start(base, Command::Index(Box::new(index)))?)
        })
        .await
    }

    #[tool(
        description = "Look for the propagation vector k of a magnetic structure or a modulation from the peaks of a pattern that no reflection of its phases explains, and return the job number at once. Refine the cell and the shift of the pattern first, then find_peaks. The special points, lines and planes of the Brillouin zone of the phase are tried before a general vector, which is refined with its esd. The project stays as it is: job_status has the solutions, the best first by rank, the ln of one over the number of vectors that would do as well by chance, and the satellite of each peak. Below a rank of 3 a vector may be one of chance: a general one has three components to fit, so it needs a dozen peaks or more. A powder gives only one of the vectors that symmetry makes equal. To go on, give the k to set_model as the waves of `magnetic`."
    )]
    async fn propagation_vector(
        &self,
        Parameters(asked): Parameters<PropagationVector>,
    ) -> Result<CallToolResult, ErrorData> {
        self.run(move |server| {
            let base = asked.base_revision;
            answer(&server.start(base, Command::Waves(Box::new(asked.try_into()?)))?)
        })
        .await
    }

    #[tool(
        description = "Compare cells, and the space groups that each may have, by the whole pattern: a wrong cell leaves peaks unexplained or predicts reflections that are not there, and a group is ruled out by a reflection that it forbids and the pattern shows. Takes the first cells of index unless `cells` are given, and returns the job number at once. The project stays as it is: job_status has the candidates, the best first. Groups in one candidate forbid the same reflections, so only the structure tells them apart."
    )]
    async fn compare_cells(
        &self,
        Parameters(asked): Parameters<CompareCells>,
    ) -> Result<CallToolResult, ErrorData> {
        self.run(move |server| {
            let base = asked.base_revision;
            let compare = asked.of(&server.project()?)?;
            answer(&server.start(base, Command::Compare(Box::new(compare)))?)
        })
        .await
    }

    #[tool(
        description = "Add a phase that is a cell and a space group without atoms, by default the best of compare_cells or index, so that refine with the method le_bail can follow at once. If the pattern has no other phase, its zero shift, widths and background start from the list of peaks and are free, as are the cell constants. One step of the history."
    )]
    async fn add_cell(
        &self,
        Parameters(asked): Parameters<AddCell>,
    ) -> Result<CallToolResult, ErrorData> {
        self.run(move |server| {
            let base = asked.base_revision;
            let add = asked.of(&server.project()?)?;
            server.change(base, Command::AddCell(Box::new(add)))
        })
        .await
    }

    #[tool(
        description = "Put the atoms where a search found them, with its rigid bodies and its known distances as restraints, or the magnetic moments or the waves as a search for them found them, and set the scale to match. One step of the history. The positions, moments or waves stay fixed: the answer names them, to be freed with set_parameters for a Rietveld refinement."
    )]
    async fn take_solution(
        &self,
        Parameters(asked): Parameters<TakeSolution>,
    ) -> Result<CallToolResult, ErrorData> {
        self.run(move |server| {
            let project = server.project()?;
            let status = job_status(&project, asked.job)?;
            let solved = search::solution(&status, asked.solution.unwrap_or(1))?;
            let command = vec![Command::TakeSolution(solved.clone())];
            let snapshot = (project.change(caller(asked.base_revision), command)).map_err(words)?;
            answer(&Changed {
                fixed: search::still_fixed(&snapshot, &solved),
                ..Changed::of(&snapshot)
            })
        })
        .await
    }

    #[tool(
        description = "Merge the measured intensities of a single crystal, which needs no project: one mean for each reflection with its esd, R_int and R_sigma, in shells of d too; the Laue classes that the cell allows with the R_int of each; the reflection conditions that hold and the space groups that forbid the same, with how many of the forbidden reflections are seen; what disagrees with its equivalents. `group` may also be operations that generate a magnetic group or one of superspace; `natures` then tells what the nuclei and what the moments give. It takes satellites and twins, and `out` writes a list for load_data. Without `group` it merges by the highest Laue class in which equivalents agree. A group is a proposal: say which others forbid the same, and that absences never tell an inversion."
    )]
    async fn reduce_crystal_data(
        &self,
        Parameters(asked): Parameters<crystal::AskedReduction>,
    ) -> Result<CallToolResult, ErrorData> {
        self.run(move |server| {
            let path = server.folders.input(&asked.path)?;
            let found = crystal::reduction(&path, &asked.file, &asked.how)?;
            let mut shown = found.shown();
            if let Some(out) = &asked.out {
                let text = found.list_text().map_err(|error| error.to_string())?;
                shown["path"] = json!(server.folders.write_text(out, &text)?);
            }
            if let Some(out) = &asked.powder {
                let text = found.powder_text().map_err(|error| error.to_string())?;
                shown["powder_path"] = json!(server.folders.write_text(out, &text)?);
            }
            answer(&shown)
        })
        .await
    }

    #[tool(
        description = "The space groups that go with the intensities of a Le Bail or Pawley fit, or with an .hkl file of FullProf from profile matching: those that forbid no reflection that is seen, the ones with the fewest reflections first, then those with a single place against them, in every setting of the crystal system. Reflections that overlap within `apart` widths count as one, so that only what stands alone refutes a group. Fit with a primitive group without glide planes and screw axes first, for only listed reflections are judged, and leave out with `to` where everything overlaps. `compare_cells` instead fits the pattern anew for each cell. An absence never tells an inversion: say which groups share a set.",
        annotations(read_only_hint = true)
    )]
    async fn groups_from_reflections(
        &self,
        Parameters(asked): Parameters<GroupsFromReflections>,
    ) -> Result<CallToolResult, ErrorData> {
        self.run(move |server| {
            let path = asked.path.as_deref().map(|own| server.folders.input(own));
            let path = path.transpose()?;
            let asked = GroupsFromReflections { path, ..asked };
            let found = absences::from_reflections(&asked, || server.project())?;
            answer(&absences::shown(&found, asked.most))
        })
        .await
    }

    #[tool(
        description = "Laws by which a crystal may twin, from its cell and space group, without a project: every rotation that brings the lattice, or one in `largest_index` of its points, nearly onto itself (merohedral, pseudo-merohedral, reticular), once for all that the symmetry of the crystal makes equal, the lowest index first. Each has its axis, angle, obliquity, misfit and the matrix that turns h k l into the indices in the twin, as `twins` of load_data and reduce_crystal_data take it. The metric makes a law possible, no more: ask for the data that show it.",
        annotations(read_only_hint = true)
    )]
    async fn twin_laws(
        &self,
        Parameters(asked): Parameters<crate::crystal::FindTwins>,
    ) -> Result<CallToolResult, ErrorData> {
        self.run(move |_| {
            let found = crate::crystal::find_twins(&asked).map_err(|error| error.to_string())?;
            answer(&found.shown())
        })
        .await
    }

    #[tool(
        description = "Twin laws from how the domains of a crystal lie, without a project: from their UB matrices, their cells in the axes of a smaller cell that all share, or the directions of a, b, c in one frame, the domain of the indices first. `matrix` of each law goes as it is into `twins` of reduce_crystal_data and of the intensities of load_data; `shared` is the part of the reflections that fall on one of the other domain.",
        annotations(read_only_hint = true)
    )]
    async fn twin_domains(
        &self,
        Parameters(asked): Parameters<crate::crystal::Orientations>,
    ) -> Result<CallToolResult, ErrorData> {
        self.run(move |_| {
            let found = crate::crystal::domain_laws(&asked).map_err(|error| error.to_string())?;
            answer(&found)
        })
        .await
    }

    #[tool(
        description = "Put a phase, in every pattern, on other axes of the same lattice: a conventional, primitive, larger or otherwise turned cell with, if wanted, another origin. Atoms, displacements, moments, waves, rigid bodies, symmetry, special positions, restraints, preferred orientation, strain and size by direction, ties, limits and what is free go along, layer faults only while c stays the stacking axis, and the calculated pattern has to stay as it was, or nothing changes. No symmetry is added: set_model does that. The notes tell what could not be kept, such as limits of a value that now belongs to several. A phase that holds something with no form on the new axes is refused by name. One step of the history."
    )]
    async fn change_axes(
        &self,
        Parameters(asked): Parameters<ChangeAxes>,
    ) -> Result<CallToolResult, ErrorData> {
        self.run(move |server| {
            let base = asked.base_revision;
            let snapshot = server.project()?.snapshot();
            let change = axes_for(&snapshot, &asked.phase, &asked.axes, asked.origin)?;
            server.change(base, Command::ChangeAxes(Box::new(change)))
        })
        .await
    }

    #[tool(
        description = "Write a phase, in every pattern, in a subgroup of its symmetry that keeps the cell. The crystal stays the same and so does the calculated pattern: atoms that are no longer equivalent become atoms of their own, Fe into Fe_1, Fe_2 and so on, each with its moment in a magnetic phase, and what the lower symmetry leaves free can then be refined. A number that depended on a refined one is refined, one that depended on a tie is tied, and those that the symmetry held are fixed and named in the notes. Occupancies and isotropic displacements of the parts follow the first one. For a subgroup that loses translations of the lattice, change_axes to the larger cell comes first. magnetic_subgroups lists the subgroups; change_axes to \"standard\" gives the usual setting afterwards. Refused by name: modulated phases, layer faults, rigid bodies, moments with another wave vector than 0. One step of the history."
    )]
    async fn lower_symmetry(
        &self,
        Parameters(asked): Parameters<LowerSymmetry>,
    ) -> Result<CallToolResult, ErrorData> {
        self.run(move |server| {
            let base = asked.base_revision;
            server.change(base, Command::LowerSymmetry(Box::new(asked.into())))
        })
        .await
    }

    #[tool(
        description = "Write a phase, in every pattern, as layers along c that follow each other without a fault, the start for a model with stacking faults: `faults` of set_model then takes the probabilities of other shifts or layers. Each plane of the atoms that `origin` names is a layer with the atoms nearest to it, and one of those atoms is its origin; layers that hold the same are of one kind. The phase gets the cell of one layer, c divided by their number, and no symmetry; the scale follows, and the calculated pattern stays what it was within the accuracy of the calculation for faulted phases. Atoms start with the numbers of theirs and are fixed. Turn the stacking axis to c with change_axes first. Refused by name: phases with moments, waves, faults or intensities of their own, and restraints or ties on their atoms. One step of the history."
    )]
    async fn stack_layers(
        &self,
        Parameters(asked): Parameters<StackLayers>,
    ) -> Result<CallToolResult, ErrorData> {
        self.run(move |server| {
            let base = asked.base_revision;
            server.change(base, Command::StackLayers(Box::new(asked.into())))
        })
        .await
    }

    #[tool(
        description = "Give the atoms of a magnetic phase, or of one whose waves have moments, random moments to start a refinement from: each between a half of `size` and all of it. The moment parameters that are refined change, or all that are not tied where none of them is refined; atoms tied to others follow them. The same seed gives the same moments. For a structure that is not known, search tries many starts by itself; this is for a few refinements from different sides. One step of the history."
    )]
    async fn random_moments(
        &self,
        Parameters(asked): Parameters<RandomMoments>,
    ) -> Result<CallToolResult, ErrorData> {
        self.run(move |server| {
            let project = server.project()?;
            let (size, seed) = (asked.size, asked.seed.unwrap_or(1));
            let commands =
                crate::project::random_moments(&project.snapshot(), &asked.phase, size, seed)?;
            let base = caller(asked.base_revision);
            let made = project.change(base, commands).map_err(words)?;
            answer(&Changed::of(&made))
        })
        .await
    }

    #[tool(
        description = "Write a phase as a cell or supercell without symmetry and move every atom in it by itself, anywhere in a cube with the edge `edge` (Å) round its place: the model of a crystal with that disorder, whose pattern `export` then writes as simulated data. The mean square displacement along any direction is a twelfth of the square of the edge and comes on top of the displacement parameters. The larger the supercell, the finer the diffuse scattering between the reflections; it has as many reflections more, so a few hundred atoms are a good size. The same seed moves the atoms in the same way. Phases that lower_symmetry refuses are refused. One step of the history."
    )]
    async fn random_displacements(
        &self,
        Parameters(asked): Parameters<RandomDisplacements>,
    ) -> Result<CallToolResult, ErrorData> {
        self.run(move |server| {
            let project = server.project()?;
            let wanted = crate::project::RandomDisplacements {
                phase: asked.phase,
                supercell: asked.supercell.unwrap_or([1; 3]),
                edge: asked.edge,
                seed: asked.seed.unwrap_or(1),
            };
            let commands = crate::project::random_displacements(&project.snapshot(), &wanted)?;
            let base = caller(asked.base_revision);
            let made = project.change(base, commands).map_err(words)?;
            answer(&Changed::of(&made))
        })
        .await
    }

    #[tool(
        description = "The conventional cells of a lattice that is given by any of its cells, or by a phase of the project as it is now. First Niggli's reduced cell, then in `cells` one for each symmetry that the lattice has within the tolerance, the highest first, and in `monoclinic` for each two-fold axis one that is P or C, and after a C one the I-centred one of the same axis. `off` is the largest angle in degrees by which an axis misses its direction: 0 is exact, a larger one may be chance or a small distortion, which the splitting of peaks decides and not this. `measured` has the edges and angles as they come out, `constants` with those that the system asks for. `axes` are the new axes in the old ones by rows, as `transform` of calculator takes them; `coordinates` turns old x y z into new ones, by rows. The lattice may have more symmetry than the crystal. system, lattice and constants of a cell can go to add_cell as `given`. `axes` can go to change_axes, which takes a phase of the project there with its atoms.",
        annotations(read_only_hint = true)
    )]
    async fn conventional_cell(
        &self,
        Parameters(asked): Parameters<ConventionalCell>,
    ) -> Result<CallToolResult, ErrorData> {
        self.run(move |server| {
            let found = conventional_cell(&asked, || shown(&server.project()?, None))?;
            answer(&found.shown())
        })
        .await
    }

    #[tool(
        description = "The peak widths of the instrument from the peaks of a standard, without a cell or a structure: all peaks in use of the list (find_peaks) are fitted together with one law of the widths, U V W X Y and the axial divergence, or over times of flight sigma, gamma, alpha and beta by the d-spacing, while their places and areas are free. Of times, `each` gives single peaks values of their own (`sigma` is the Gaussian variance in µs², `gamma` the Lorentzian FWHM in µs, `alpha` and `beta` the rates in 1/µs). `own_fwhm` is the width of a peak fitted by itself: one that is much broader than `fwhm` is of something else or two peaks, so take it out of use or split it with edit_peaks. The answer holds the text of a FullProf resolution file; path writes it or the values of an instrument, for new_project and other patterns. The project changes only with apply_at_revision.",
        annotations(destructive_hint = false)
    )]
    async fn fit_resolution(
        &self,
        Parameters(asked): Parameters<FitResolution>,
    ) -> Result<CallToolResult, ErrorData> {
        self.run(move |server| {
            let project = server.project()?;
            let snapshot = shown(&project, asked.revision)?;
            let found = asked.asked(&snapshot)?.run(&snapshot)?;
            let mut all = told(&found);
            if let Some(path) = &asked.path {
                all["path"] = json!(server.folders.write_text(path, &found.file(path)?)?);
            }
            if let Some(base) = asked.apply_at_revision {
                let commands = found.commands(&project.snapshot())?;
                let changed = project.change(caller(base), commands).map_err(words)?;
                all["revision"] = json!(changed.revision);
            }
            answer(&all)
        })
        .await
    }

    #[tool(
        description = "The size of the crystallites and the strain in them from the breadths of the peaks in use of the list (find_peaks), without a structure: `williamson_hall` is the line β* = 1/D + 2ε/d, `average` the line (β* d)² = β* d²/D + (2ε)² for a Lorentzian of the size and a Gaussian of the strain. The size D is in Å and is averaged over the volume, the strain ε is Δd/d. Read `notes`: unless without_instrument is given, the breadth of the instrument is still in the points, which makes the size too small. Points far off the line by their indices speak for a shape or a strain that depends on the direction. path writes the points as a file of WinPLOTR.",
        annotations(destructive_hint = false)
    )]
    async fn williamson_hall(
        &self,
        Parameters(asked): Parameters<AskWilliamsonHall>,
    ) -> Result<CallToolResult, ErrorData> {
        self.run(move |server| {
            let snapshot = shown(&server.project()?, asked.revision)?;
            let found = asked.run(&snapshot)?;
            let mut all = williamson_hall::told(&found);
            if let Some(path) = &asked.path {
                all["path"] = json!(server.folders.write_text(path, &found.file(path)?)?);
            }
            answer(&all)
        })
        .await
    }

    #[tool(
        description = "Where a pattern has the reflections of a cell that you try, without a change to the project: that of a phase with other constants, or any with a space group. Only the constants that the space group leaves `free` are given. `explained` counts the peaks in use of the list (list_peaks) that have a reflection within half their width; `off` is the place of the nearest reflection less that of the peak. To take the cell over, set the constants of the phase, or call add_cell with `given`.",
        annotations(read_only_hint = true)
    )]
    async fn trial_cell(
        &self,
        Parameters(asked): Parameters<TrialCell>,
    ) -> Result<CallToolResult, ErrorData> {
        self.run(move |server| {
            let snapshot = shown(&server.project()?, asked.revision)?;
            answer(&trial_cell(&snapshot, &asked)?)
        })
        .await
    }

    #[tool(
        description = "The space groups, or with `magnetic` the 1651 magnetic space groups, that fit a part of a symbol, a number, a crystal system, a lattice letter or a type; `found` counts all, `groups` lists the first of them. calculator with `symmetry` has the operations, positions and subgroups of a space group, magnetic_group those of a magnetic one.",
        annotations(read_only_hint = true)
    )]
    async fn find_groups(
        &self,
        Parameters(asked): Parameters<FindGroups>,
    ) -> Result<CallToolResult, ErrorData> {
        self.run(move |_| answer(&find_groups(&asked).shown(asked.most)))
            .await
    }

    #[tool(
        description = "One magnetic space group by its BNS number, OG number or BNS symbol, or the one that a list of operations or a magnetic Hall symbol makes, with `axes_of_the_tables` in its own: its magnetic point group, its operations with their elements, as x,-y+1/2,z,-1 with -1 for time reversal, the translations to be added, the space group without regard to time reversal, that of the operations without it, and the net moment that it allows. Of a `point` the site, the moment allowed there by its components along a, b, c, and the moments of the other atoms of the orbit. The setting is that of the BNS tables, or that of the operations given, unless `axes` or `origin` say otherwise, and place_magnetic_group brings it to that of a phase. `generators` can go to set_magnetic as the operations of moments that are given by atom, if each is an operation of the space group of the phase: a translation with time reversal that the nuclear cell does not have is given by a wave vector instead.",
        annotations(read_only_hint = true)
    )]
    async fn magnetic_group(
        &self,
        Parameters(asked): Parameters<AskMagneticGroup>,
    ) -> Result<CallToolResult, ErrorData> {
        self.run(move |_| answer(&magnetic_group(&asked)?.shown()))
            .await
    }

    #[tool(
        description = "The subgroups of a magnetic space group that keep its cell, one of each class of conjugates: index, type (1 without time reversal, 2 grey, 3 with it on half of the rotations, 4 with it on a translation), BNS number and symbol, `axes_of_the_tables` in those of the group, how many conjugates there are (1 for a normal subgroup), and `operations` that make it. Without `group` it is the space group of a phase of the project with time reversal by itself, so that the list has the magnetic groups which moments with wave vector 0 can have; for another wave vector take `axes` of the cell after which the moments repeat. The index is 2 unless `index` or `all` say otherwise. `pick` takes one by its number: `picked.domains` has one operation for each domain with its relation to the first, time reversal, antiphase, inversion or orientation, and with `point` `picked.sites` the sites into which that one falls, with the moment allowed at each. Operations of superspace are taken too: what is named then is the group of the average crystal.",
        annotations(read_only_hint = true)
    )]
    async fn magnetic_subgroups(
        &self,
        Parameters(asked): Parameters<AskSubgroups>,
    ) -> Result<CallToolResult, ErrorData> {
        self.run(move |server| {
            let phase = match asked.group {
                Some(_) => None,
                None => {
                    let snapshot = server.project()?.snapshot();
                    Some(magnetic::phase(&snapshot, asked.phase.as_deref())?)
                }
            };
            answer(&subgroups(&asked, phase.as_ref())?.shown())
        })
        .await
    }

    #[tool(
        description = "What a superspace group lets the waves of an atom be. For the atoms of a modulated phase of the project, or for `point` with the operations in `group`: the operations that keep the average position, and `allowed` by kind (position, occupancy, uiso, tensor, moment) the cosines and sines of each harmonic, in the names of the parameters of a phase, so that `x_c1, -x_c1, 0` has one free part and 0 none; `free` counts them. `orbit` has the waves of each equivalent atom, all with x4 = k·r of its own average position. `amplitudes`, or those of the atom, are brought to what the site allows (`taken`, `changed`), and `orbit` then has numbers. The forms of a crenel are not told.",
        annotations(read_only_hint = true)
    )]
    async fn modulated_site(
        &self,
        Parameters(asked): Parameters<AskModulatedSite>,
    ) -> Result<CallToolResult, ErrorData> {
        self.run(move |server| {
            let phase = match asked.group {
                Some(_) => None,
                None => {
                    let snapshot = server.project()?.snapshot();
                    Some(magnetic::phase(&snapshot, asked.phase.as_deref())?)
                }
            };
            answer(&modulated_sites(&asked, phase.as_ref())?)
        })
        .await
    }

    #[tool(
        description = "The superspace groups that a space group or a magnetic one makes with one to three waves, one of each class that a choice of axes, origin or wave vectors joins. Of `group`, or of the space group of a phase of the project; `grey` adds time reversal by itself, for a crystal whose moments are all in the waves. `waves` leaves the groups with these wave vectors, and a modulated phase brings its own; otherwise `count` waves of every kind that the average group allows. Each has `operations` that make it, as set_modulated takes them for one wave in the axes of the phase, and a symbol such as `Pnma(0,0,γ)0s0`: a letter for each place of the average symbol, whose phase goes by 0, s 1/2, t 1/3, q 1/4 or h 1/6 of a turn, with one more for time reversal. A group can have several such symbols, so another list may write it otherwise. The numbers are those of this list, not of a published table. `pick` adds all operations of one, with its centring translations.",
        annotations(read_only_hint = true)
    )]
    async fn superspace_groups(
        &self,
        Parameters(asked): Parameters<AskSuperspace>,
    ) -> Result<CallToolResult, ErrorData> {
        self.run(move |server| {
            let phase = match asked.group {
                Some(_) => None,
                None => {
                    let snapshot = server.project()?.snapshot();
                    Some(magnetic::phase(&snapshot, asked.phase.as_deref())?)
                }
            };
            answer(&superspaces(&asked, phase.as_ref())?)
        })
        .await
    }

    #[tool(
        description = "Where a magnetic space group can lie in the axes of a phase of the project with its wave vector: each place that is not a domain of another one, with the `axes` and the `origin` of the tables in those of the phase, the `operations` that set_magnetic takes as they are together with the wave vector, and the moment that each site may have. A site that the group takes apart has one entry for each part, whose `image` is the operation of an atom of its own in set_magnetic. If the moments of the phase are given by atom, `magnetic` is what set_magnetic takes for the whole structure: one atom for each part that may have a moment, of its size before and turned to where the group lets it be, as a start for the refinement. The wave vector has to be 0 or half a vector of the reciprocal lattice.",
        annotations(read_only_hint = true)
    )]
    async fn place_magnetic_group(
        &self,
        Parameters(asked): Parameters<PlaceMagneticGroup>,
    ) -> Result<CallToolResult, ErrorData> {
        self.run(move |server| {
            let snapshot = server.project()?.snapshot();
            let phase = magnetic::phase(&snapshot, asked.phase.as_deref())?;
            answer(&places(&asked.group, &phase, asked.k)?.shown())
        })
        .await
    }

    #[tool(
        description = "Small calculations that need no project, one by `what`: `planes` gives d, Q, 2θ, multiplicity and absence of reflections, by a list or down to d_min; `convert` one of d, 2θ, Q and sin θ/λ to the others, also to another wavelength; `angles` those between planes (h k l) and directions [u v w]; `transform` cell, indices and coordinates with other axes; `points` a distance, an angle or a torsion, and the shortest distance between equivalents; `positions` those in Å in axes at right angles, of x y z or of the atoms of a CIF or a phase, with their centroid and, with `along`, the place at that distance from the first towards the second, as a hydrogen between its donor and acceptor; `displacements` U, B and β from each other, with the axes of the ellipsoids; `matrices` the product, inverse and eigenvectors of matrices; `orientation` the cell and its axes from a UB matrix; `star` the arms and the little group of a propagation vector; `ions` the electrons, ground state and magnetic moments of atoms and ions; `radii` those of ions, and their sums, from a table that the person has; `faces` the volume, areas and widths of a crystal from its faces and their distances in mm; `file` the cell, wavelength, group, formula and orientation that a .p4p of SAINT, .m50 of Jana or .x of DENZO gives, with notes on what in it does not agree; `matter` density, F(000), X-ray absorption, μR and neutron scattering length density of a formula; `factors` the structure factors of a CIF or of a phase of the project in its present state; `symmetry` the operations, Wyckoff positions and maximal subgroups of a space group, also with other axes, the site of a point with what it leaves free, and the cosets of a subgroup; `molecule` the Z-matrix of a molecule of an xyz, mol, sdf, pdb or cif file with the torsions about its bonds, or the list of molecules where a file has several, and with `body` the molecule as a rigid body for set_model (name its `phase`), where it stands in its CIF or in a new `cell` and `group` with the CIF of that crystal. The tables have no neutron absorption: say so and do not supply it from memory.",
        annotations(read_only_hint = true)
    )]
    async fn calculator(
        &self,
        Parameters(asked): Parameters<crystal::Calculation>,
    ) -> Result<CallToolResult, ErrorData> {
        self.run(move |server| {
            let mut calculation = asked.calculation;
            match &mut calculation {
                crate::crystal::Calculate::Factors { cif: Some(own), .. }
                | crate::crystal::Calculate::Positions(crate::crystal::AskPositions {
                    cif: Some(own),
                    ..
                })
                | crate::crystal::Calculate::Molecule(crate::crystal::AskMolecule {
                    file: own,
                    ..
                })
                | crate::crystal::Calculate::Faces(crate::crystal::AskFaces {
                    file: Some(own),
                    ..
                })
                | crate::crystal::Calculate::File(crate::crystal::AskFile { file: own })
                | crate::crystal::Calculate::Radii(crate::crystal::AskRadii {
                    file: own, ..
                }) => {
                    *own = server.folders.input(own)?;
                }
                _ => {}
            }
            let found = crate::crystal::calculate(&calculation, |phase| {
                let snapshot = shown(&server.project()?, None)?;
                structure(&snapshot, asked.pattern.as_deref(), phase)
            });
            answer(&found.map_err(|error| error.to_string())?.shown())
        })
        .await
    }

    #[tool(
        description = "Write a CIF, the data (xye), the calculated curves, those of every iteration, simulated data with the noise of counting, the reflections of a simulated crystal, the anomalous difference of two patterns, the list of peaks, the widths of the instrument as a resolution file, the plot (PNG or SVG), the picture of the structure (PNG), a text report, a control file of FullProf (.pcr) or the whole project to a file in the project folder or the export folder."
    )]
    async fn export(
        &self,
        Parameters(asked): Parameters<Export>,
    ) -> Result<CallToolResult, ErrorData> {
        self.run(move |server| server.write_out(&asked)).await
    }

    #[tool(
        description = "What the person at the window sees now: the chosen step, the pattern and its range in the plot, the parameter being edited, how names are written, and whether \"Read only\" is on. `window` is null where there is none. Look here first when the person says \"this peak\" or \"this value\".",
        annotations(read_only_hint = true)
    )]
    async fn view_state(&self) -> Result<CallToolResult, ErrorData> {
        self.run(move |server| {
            let project = server.project()?;
            let beside = project.beside();
            let job = project.job().filter(|job| job.running());
            let snapshot = project.snapshot();
            server.knows(&snapshot);
            answer(&json!({
                "window": beside.seen,
                "revision": snapshot.revision,
                "running_job": job.map(|job| job.id()),
                "read_only": beside.read_only,
            }))
        })
        .await
    }

    #[tool(
        description = "Show the person at the window a parameter, or a range of a pattern, with a few words. It is highlighted there; the person decides whether to go to it. The project stays as it is. A new one takes the place of the last.",
        annotations(read_only_hint = true)
    )]
    async fn point_at(
        &self,
        Parameters(asked): Parameters<PointAt>,
    ) -> Result<CallToolResult, ErrorData> {
        self.run(move |server| {
            let project = server.project()?;
            let target = match (asked.parameter, asked.pattern, asked.min, asked.max) {
                (Some(name), None, None, None) => Target::Parameter(name),
                (None, pattern, Some(min), Some(max)) => Target::Range {
                    pattern: pattern_name(&project.snapshot(), pattern.as_deref())?,
                    range: [min, max],
                },
                _ => {
                    let reason = "give either `parameter`, or `min` and `max` with the `pattern`";
                    return Err(reason.into());
                }
            };
            let request = Command::Point {
                target,
                words: asked.words,
            };
            project.execute_as(ANY, request).map_err(words)?;
            answer(&json!({ "shown": true }))
        })
        .await
    }
}

#[tool_handler(
    name = "braggfit",
    instructions = "Rietveld and Le Bail refinement of powder diffraction patterns. Every change names the revision it is meant for (base_revision) and is refused if someone changed the project since; answers of changes and finished jobs give the new one, and the first answer after a change by someone else says so. In a project that you did not open yourself, call view_state first. Work in steps: open_project or new_project, set_parameters, refine (group by group, in the order scale, zero, cell, widths, atoms, with `usual`), job_status until it ends, get_result, plot. Of an unknown phase, find_peaks, index and compare_cells give the cell and the space groups, and add_cell takes them to a Le Bail refinement. Without known positions of the atoms, a Le Bail refinement, search, job_status and take_solution come before the Rietveld refinement. A person may work in the same project at a window: view_state says what they see, point_at shows them something. Read the problems of get_result before its R values, and look at the plot. A relative path to read is looked for in the project folder and in the export folder; one to write goes to the export folder, if there is one. Nothing is overwritten that this server did not write; input data are only read."
)]
impl ServerHandler for Server {
    /// Tells the project of the call, so that a window can show what the client does.
    async fn call_tool(
        &self,
        request: CallToolRequestParams,
        context: RequestContext<RoleServer>,
    ) -> Result<CallToolResponse, ErrorData> {
        let tool = request.name.to_string();
        let about = about(request.arguments.as_ref());
        let before = self.slot().clone();
        let number = before
            .as_ref()
            .map(|project| project.called(&*tool, &*about));
        let router = Self::tool_router();
        let hints = router.get(&tool).and_then(|tool| tool.annotations.as_ref());
        let reads = hints.is_some_and(|hints| hints.read_only_hint == Some(true));
        let opening = before.as_ref().map(|project| project.snapshot().opening);
        let named = |names: &[&str]| {
            let given = request.arguments.as_ref();
            given.and_then(|given| named_revision(names, given))
        };
        let base = named(&BASES);
        let shown: &[&str] = match &*tool {
            "compare" => &["from", "to"],
            _ => &["revision"],
        };
        let named = base.or_else(|| named(shown));
        let known = match (opening, named) {
            (Some(opening), Some(revision)) if !self.has_seen(opening) => {
                Err(ProjectError::Replaced(revision))
            }
            _ => Ok(()),
        };
        let allowed = match &before {
            Some(project) if !reads => project.may_change(ANY).and(known),
            _ => known,
        };
        let server = Self {
            called_on: opening,
            call: number,
            ..self.clone()
        };
        let mut answer = match allowed {
            Ok(()) => {
                let context = ToolCallContext::new(&server, request, context);
                router.call(context).await
            }
            Err(refused) => {
                Ok(CallToolResult::error(vec![ContentBlock::text(words(refused))]).into())
            }
        };
        if let (Ok(CallToolResponse::Complete(result)), Some(project)) = (&mut answer, &before)
            && result.is_error != Some(true)
        {
            server.tell_changes(project, base, result);
        }
        let end = match &answer {
            Ok(CallToolResponse::Complete(result)) if result.is_error == Some(true) => {
                let said = result.content.iter().find_map(|part| part.as_text());
                Err(said.map_or_else(String::new, |text| text.text.clone()))
            }
            Ok(_) => Ok(()),
            Err(error) => Err(error.message.to_string()),
        };
        if let (Some(project), Some(number)) = (before, number) {
            project.call_ended(number, end);
        }
        answer
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_state_becomes_the_change_that_makes_it() {
        let tied = State::Tied(Formula::parse("2 * {a/b}").unwrap());
        let free = State::Free {
            min: Some(0.0),
            max: None,
        };
        for state in [State::Fixed, free, tied] {
            assert_eq!(Change::of("x", &state).state().unwrap(), Some(state));
        }
    }
}
