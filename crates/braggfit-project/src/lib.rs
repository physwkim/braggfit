//! Sole owner of project state. Whatever a user interface or a server asks for is a [`Command`],
//! which [`Project::execute`] carries out; each change adds an immutable [`Snapshot`] to the
//! history.

pub mod absences;
pub mod area;
pub mod arrows;
mod axes;
pub mod axis;
pub mod azint;
pub mod background;
pub mod beside;
mod beside_lines;
pub mod bragg;
pub mod calibration;
mod cell;
pub mod change;
pub mod combine;
pub mod compare;
mod container;
pub mod control;
pub mod control_file;
pub mod create;
mod crystal;
mod cut;
mod displacement;
pub mod emission;
mod file;
mod file_list;
pub mod forms;
pub mod given;
pub mod groups;
mod guard;
pub mod index;
pub mod instrument;
mod job;
pub mod magnetic;
pub mod mirror;
pub mod moments;
pub mod net;
mod nexus;
pub mod notes;
pub mod numbers;
pub mod pairs;
pub mod peaks;
mod placed;
mod places;
mod random;
pub mod reflections;
pub mod resolution;
mod results;
pub mod search;
mod sequence;
mod simulate;
pub mod stack;
pub mod steps;
mod summary;
mod survey;
mod tally;
pub mod trial;
pub mod units;
pub mod waves;
pub mod williamson_hall;
pub mod zone;

use std::collections::{BTreeMap, BTreeSet};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::mpsc::{Receiver, Sender, channel};
use std::sync::{Arc, Mutex, MutexGuard, PoisonError};

use braggfit_engine::{
    Amount, Anomalous, Background, BackgroundSpec, Body, BondValences, Calculation, Charges, Cloud,
    Contrast, Coordination, Covariance, Debye, Density, EnergyDispersive, EngineError, Experiment,
    Extracted, Extraction, FormFactor, Found, Fraction, IntensityList, Landscape, Line, ListFile,
    Listing, Magnetic, MagneticCurve, Measured, Member, Modulated, Moments, Multipole, Outcome,
    PairDistribution, Param, Params, PeakShape, Phase, Polyhedra, Probe, PulseShape, RFactors,
    Radiation, Restrained, Restraint, Sampling, ScatteringLength, Setup, Soft, SpectrumCurve,
    Stacked, State, Status, Synthesis, TermSpec, Texture, TimeOfFlight, Valences, Value, Weighting,
    is_scale,
};
use braggfit_io::{Distances, Intensities, Loaded, Pattern};
use serde::{Deserialize, Serialize};

pub use axis::Axis;
use beside::{Beside, Seen, Target};
use change::{Layout, unread};
use cut::Cuts;
use mirror::Form;
use peaks::{Listed, PeakEdit};

pub use axes::{ChangeAxes, LowerSymmetry, StackLayers};
pub use azint::Frames;
pub use cell::AddCell;
pub use compare::Compare;
pub use crystal::{CrystalSimulation, FieldAt, Polarized};
pub use displacement::LeftOut;
pub use file::{VERSION, is_project};
pub use file_list::FileList;
pub use guard::{Panicked, guarded};
pub use index::Index;
pub use job::{End, Job, JobStatus, Kind, Reached};
pub use moments::read_cif;
pub use placed::structures;
pub use random::{RandomDisplacements, random_displacements, random_moments};
use reflections::Reflections;
pub use search::{Search, Solved};
pub use sequence::{
    FileEnd, FileFit, FileResult, FilesOf, Opened, RWP_FACTOR, Rise, Sequence, Start, XAxis,
};
pub use simulate::{Simulation, Steps};
pub use summary::{Extreme, NUMBER, RWP, Summary, Summed, Trend};
pub use survey::{Survey, Surveyed};
pub use tally::Tally;
pub use waves::Waves;

/// A converged fit that leaves more than this share of the peaks unexplained is a false minimum
/// or a wrong structure.
pub const UNEXPLAINED: f64 = 0.5;

/// One opening of a project. Opening a file, the same one included, gives another one, never equal
/// to any before it in this process.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Opening(u64);

impl Opening {
    fn new() -> Self {
        static COUNT: AtomicU64 = AtomicU64::new(0);
        Self(COUNT.fetch_add(1, Ordering::Relaxed))
    }
}

#[derive(Clone, Debug)]
pub struct Snapshot {
    /// With [`Self::revision`] it names one snapshot, also after [`Command::Open`].
    pub opening: Opening,
    /// The place in the history, from 0, as in the file of the project.
    pub revision: u64,
    pub author: Author,
    pub origin: Origin,
    /// Made by the same call as the one before it, so that both are one step to undo.
    pub same_step: bool,
    /// What the engine is given: the data here are without the points of [`Self::excluded`].
    pub experiment: Arc<Experiment>,
    /// Private, so that the regions and the data in [`Self::experiment`] cannot disagree.
    cuts: Arc<Cuts>,
    pub params: Params,
    /// Of the fit that ended at these values. The next change drops it.
    pub fit: Option<Arc<Fit>>,
    /// What the fit reported, for as long as the model stays what it left.
    report: Option<Arc<(Method, Report)>>,
    /// By pattern, by rising place; without those that have none.
    peaks: Arc<BTreeMap<String, Vec<Listed>>>,
    /// The data are only a stand-in, see [`Project::without_data`].
    no_data: bool,
    notes: Arc<[String]>,
}

impl Snapshot {
    /// The regions (2θ, or time of flight) left out of a pattern, both edges included in what is left out.
    #[must_use]
    pub fn excluded(&self, pattern: &str) -> &[[f64; 2]] {
        self.cuts.regions(pattern)
    }

    /// What the change that made this snapshot has to say of the file it read, or of what did not go
    /// over to other axes; of an opened project or an input, what it had that is no more.
    #[must_use]
    pub fn notes(&self) -> &[String] {
        &self.notes
    }

    /// To be changed into the next one.
    fn successor(&self) -> Self {
        Self {
            notes: Arc::default(),
            ..self.clone()
        }
    }

    #[must_use]
    pub fn has_data(&self) -> bool {
        !self.no_data
    }

    /// The refinement that left the model as it is.
    #[must_use]
    pub fn refined(&self) -> Option<(Method, &Report)> {
        let (method, report) = self.report.as_deref()?;
        Some((*method, report))
    }

    /// The peaks of a pattern as the last search and what was changed by hand left them.
    #[must_use]
    pub fn peaks(&self, pattern: &str) -> &[Listed] {
        self.peaks.get(pattern).map_or(&[], Vec::as_slice)
    }

    fn covariance(&self) -> Option<&Covariance> {
        self.fit.as_ref()?.covariance.as_ref()
    }

    /// Refuses `what` where there are no data.
    pub fn need_data(&self, what: &str) -> Result<(), ProjectError> {
        if self.no_data {
            return Err(ProjectError::Refused(format!(
                "{what} needs data, and there are none: add [data] to the input and open it again, \
                 or start a new refinement with them"
            )));
        }
        Ok(())
    }

    /// A control file without its data file gives zeros, which can be calculated and kept only.
    fn need_counts(&self) -> Result<(), ProjectError> {
        self.need_data("a refinement")?;
        let blank = |own: &&braggfit_engine::Member| {
            let intensity = &own.setup.data.intensity;
            intensity.iter().all(|value| *value == 0.0)
        };
        match self.experiment.patterns.iter().find(blank) {
            None => Ok(()),
            Some(own) => Err(ProjectError::Refused(format!(
                "a refinement needs data, and every intensity of {} is 0: load its data file first",
                own.name
            ))),
        }
    }

    /// The data of a pattern with the points that are left out.
    #[must_use]
    pub fn measured(&self, pattern: &str) -> Option<&Arc<Pattern>> {
        if self.no_data {
            return None;
        }
        self.cuts.all(&self.experiment, pattern)
    }

    /// The parameters that have another value or state than in `before`, or are in only one.
    #[must_use]
    pub fn parameters_since(&self, before: &Self) -> BTreeSet<String> {
        let names = before.params.keys().chain(self.params.keys());
        let other = names.filter(|name| before.params.get(*name) != self.params.get(*name));
        other.cloned().collect()
    }

    /// What was tied in `before` and is not any more, with its formula. A magnetic or modulated
    /// structure that is changed loses the ties to parameters that go with it, unless
    /// [`forms::switched`] gave the same atom new ones in their place.
    #[must_use]
    pub fn lost_ties(&self, before: &Self) -> Vec<String> {
        let tied = |param: &Param| matches!(param.state, State::Tied(_));
        let atom = |name: &str| Some(name.rsplit_once('/')?.0.to_owned());
        let anew: BTreeSet<Option<String>> = (self.params.iter())
            .filter(|(name, param)| tied(param) && !before.params.contains_key(*name))
            .map(|(name, _)| atom(name))
            .collect();
        let lost = before.params.iter().filter_map(|(name, was)| {
            let State::Tied(formula) = &was.state else {
                return None;
            };
            let stays = match self.params.get(name) {
                Some(param) => tied(param),
                None => anew.contains(&atom(name)),
            };
            (!stays).then(|| format!("no longer tied: {name} = {formula}"))
        });
        lost.collect()
    }

    /// The only way to give a pattern other data or regions.
    fn observe(
        &mut self,
        pattern: &str,
        all: Arc<Pattern>,
        regions: Vec<[f64; 2]>,
    ) -> Result<(), EngineError> {
        self.need_data("this pattern")
            .map_err(|error| EngineError::Unsupported(error.to_string()))?;
        let experiment = Arc::make_mut(&mut self.experiment);
        Arc::make_mut(&mut self.cuts).set(experiment, pattern, all, regions)
    }
}

/// What a fit says beside its [`Report`]. Since version 7 of the project file.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Fit {
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub deviance: Option<f64>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub restraints: Vec<Restrained>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub covariance: Option<Covariance>,
    /// The intensities that it took from the data, by pattern; empty when it took none, and
    /// without their covariances. Since version 29.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub extracted: Vec<Vec<Extracted>>,
    /// Of `extracted`, the sums over reflections that overlap, by pattern. Since version 55.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub overlapped: Vec<Vec<Joint>>,
}

/// Reflections that overlap, by their places in the list of their pattern.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Joint {
    pub members: Vec<usize>,
    /// Of the sum of their areas. It is far below what their own esds give, as the pattern does
    /// not say which has how much of it. `None` as [`braggfit_engine::esd_of_sum`].
    pub esd: Option<f64>,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Author {
    #[default]
    Human,
    Ai,
}

/// Who gives a command, and what they have seen.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Caller {
    pub author: Author,
    /// The revision that a change or a job is meant for. If another one is current by the time it
    /// would take effect it is refused.
    pub base: Option<u64>,
    /// How many threads find and fit peaks, 0 for one on each processor. A job has its own number.
    pub threads: usize,
}

/// What made a snapshot out of the one before it.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Origin {
    Start,
    Changed(Command),
    Refined {
        method: Method,
        report: Report,
    },
    /// By [`Project::import`].
    Imported {
        from: PathBuf,
    },
    /// By [`Command::Undo`], back to the state of the snapshot `revision`. Since version 23 of the
    /// project file, like the next one.
    Undone {
        revision: u64,
    },
    Redone {
        revision: u64,
    },
}

/// An [`Outcome`] without its curves and values of the fixed parameters.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Report {
    pub status: Status,
    pub iterations: usize,
    pub factors: RFactors,
    pub values: Vec<Value>,
    pub unresolved: Vec<(String, String)>,
    pub warnings: Vec<String>,
    pub patterns: Vec<PatternReport>,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct PatternReport {
    pub name: String,
    pub factors: RFactors,
    pub fractions: Vec<Fraction>,
    /// Since version 4 of the project file.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub textures: Vec<Texture>,
}

impl From<&Outcome> for Report {
    fn from(outcome: &Outcome) -> Self {
        let patterns = outcome.patterns.iter().map(|fitted| PatternReport {
            name: fitted.name.clone(),
            factors: fitted.factors,
            fractions: fitted.fractions.clone(),
            textures: fitted.textures.clone(),
        });
        Self {
            status: outcome.status.clone(),
            iterations: outcome.iterations,
            factors: outcome.factors,
            values: outcome.values.clone(),
            unresolved: outcome.unresolved.clone(),
            warnings: outcome.warnings.clone(),
            patterns: patterns.collect(),
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Method {
    Rietveld,
    LeBail,
}

/// Paths are taken from the current directory of the process.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case", deny_unknown_fields)]
pub enum Command {
    /// The name `<pattern>/<phase>/a` of a shared parameter `<phase>/a`, here and in
    /// [`Self::SetState`], gives that pattern its own one.
    Set {
        name: String,
        value: f64,
    },
    SetState {
        name: String,
        state: State,
    },
    /// Returns a pattern from its own parameter `<pattern>/<phase>/a` to the shared one.
    Share {
        name: String,
    },
    SetWeighting {
        pattern: String,
        weighting: Weighting,
    },
    /// Weight of a pattern among several.
    SetWeight {
        pattern: String,
        weight: f64,
    },
    /// Of several patterns the largest limit counts, as they are refined together.
    SetMaxIterations {
        pattern: String,
        max_iterations: usize,
    },
    /// Puts these emission lines in the place of those of a pattern; the first is the reference, and
    /// only the ratios of the weights matter. Debye parts of the background take its wavelength, as
    /// does `pattern/wavelength` where there is one, and `pattern/ratio2` the ratio of the weights. The other parameters stay.
    SetLines {
        pattern: String,
        lines: Vec<Line>,
    },
    /// The wavelengths stay.
    SetRadiation {
        pattern: String,
        radiation: Radiation,
    },
    /// Peak shape of a pattern, or of one of its phases. Without one a pattern has the default and
    /// a phase that of its pattern. The parameters of another shape start from its values, fixed;
    /// those of the old one are gone. In the same shape a parameter takes a number that differs from
    /// its own, and the rest stay.
    SetShape {
        pattern: String,
        phase: Option<String>,
        shape: Option<PeakShape>,
    },
    /// Axial divergence of a pattern whose shape is a pseudo-Voigt function of one width: the
    /// values of `pattern/S_L` and `pattern/H_L`, or nothing to take it out.
    SetAxial {
        pattern: String,
        axial: Option<[f64; 2]>,
    },
    /// Goniometer radius of a pattern in Bragg-Brentano geometry, which brings in
    /// `pattern/displacement`, or nothing to take that out. Another radius keeps its value. A plate
    /// that the beam passes or meets at a fixed angle has no such parameter. An
    /// absorption term has a radius of its own.
    SetRadius {
        pattern: String,
        radius_mm: Option<f64>,
    },
    /// Whether the points of a pattern are those of a step scan or means over bins.
    SetSampling {
        pattern: String,
        sampling: Sampling,
    },
    /// Puts these in the place of the terms of a pattern: absorption, texture, size, strain, shifts
    /// by indices and a resolution file. The parameters of a term that was there stay, and take
    /// a number of it that differs from their own; those of a new or otherwise changed one start
    /// from its values, fixed.
    SetTerms {
        pattern: String,
        terms: Vec<TermSpec>,
    },
    /// Adds the widths in a resolution file to those of a pattern, in place of those of another
    /// file. See [`TermSpec::ResolutionFile`].
    LoadResolution {
        pattern: String,
        path: PathBuf,
        res: i32,
        #[serde(default)]
        bank: usize,
        wavelengths: Option<[f64; 2]>,
    },
    /// Gives a pattern of times of flight the zero, difC, difA, difB and angle that its resolution file
    /// has, see [`calibration::offered`]. Refined values are replaced only when `refined` says so.
    TakeCalibration {
        pattern: String,
        #[serde(default)]
        refined: bool,
    },
    /// The background of a pattern: a polynomial of so many terms, parts on top of it and a
    /// Fourier filter, see [`braggfit_engine::Setup::background_filter`]. Its parameters stay or start as
    /// in [`Self::SetTerms`].
    SetBackground {
        pattern: String,
        terms: usize,
        #[serde(default)]
        parts: Vec<BackgroundSpec>,
        filter: Option<usize>,
        /// See [`braggfit_engine::Setup::background_least`].
        #[serde(default, skip_serializing_if = "Option::is_none")]
        least: Option<f64>,
    },
    /// Adds a measured background to that of a pattern, in place of another measured one.
    LoadBackground {
        pattern: String,
        path: PathBuf,
    },
    /// Puts the data of a file in the place of those of a pattern, cut to a range of 2θ or time of
    /// flight. The excluded regions stay.
    LoadData {
        pattern: String,
        path: PathBuf,
        /// How the file is laid out, where it does not show it.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        layout: Option<Layout>,
        /// Of an area detector's file (NXazint1d), from 1. It may be left out if there is only one.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        frame: Option<usize>,
        min: Option<f64>,
        max: Option<f64>,
        /// Makes the pattern that of this neutron bank. Of what it had, only the phases, its weight
        /// and the terms that go with a bank stay; its scales, background and instrument start
        /// anew, without excluded regions.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        time_of_flight: Option<TimeOfFlight>,
    },
    /// Puts the data of a file, cut to a range of energy (keV), in the place of those of a pattern
    /// and makes it that of this detector of X-rays. Of what the pattern had, only the phases, its
    /// weight and the terms that go with such a detector stay; its scales, background and
    /// instrument start anew, without excluded regions. [`Self::LoadData`] then loads other data of
    /// the same detector.
    LoadEnergies {
        pattern: String,
        path: PathBuf,
        /// How the file is laid out, where it does not show it.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        layout: Option<Layout>,
        min: Option<f64>,
        max: Option<f64>,
        detector: EnergyDispersive,
    },
    /// Puts G(r) of a file, r in Å and cut to a range of it, in the place of the data of a pattern,
    /// whose radiation tells how the atoms are weighted. Of what the pattern had, only the phases
    /// and its weight stay; its scales start anew and it loses its background, instrument and
    /// excluded regions. A `qmax` that is not given, qdamp and qbroad are those that the file
    /// states. [`Self::LoadData`] then loads another G(r).
    LoadPairs {
        pattern: String,
        path: PathBuf,
        /// How the file is laid out, where it does not show it.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        layout: Option<Layout>,
        min: Option<f64>,
        max: Option<f64>,
        pairs: PairDistribution,
    },
    /// Puts a list of integrated intensities, of a crystal or of groups of powder lines, in the
    /// place of the data of a pattern. Of what the pattern had, only the phases, the radiation, its
    /// weight and the terms that go with such a list stay; its scales start anew and it loses its
    /// background, its instrument and the excluded regions, which are now numbers of the list.
    LoadIntensityList {
        pattern: String,
        path: PathBuf,
        list: ListFile,
        /// In Å; else that of the file or, if it has none, of the first line of the pattern.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        wavelength: Option<f64>,
    },
    /// Leaves the points in these regions out of a pattern, `low <= 2θ or time <= high`, in place of the
    /// regions given before. The project keeps the points. Regions may overlap.
    SetExcluded {
        pattern: String,
        regions: Vec<[f64; 2]>,
    },
    /// Adds the structure of a CIF to every pattern, with the starting values of a new phase.
    AddPhase {
        name: String,
        path: PathBuf,
    },
    /// Adds a phase that is a cell and a space group without atoms, with the start of the values
    /// from the peaks: a Le Bail fit can follow at once.
    AddCell(Box<AddCell>),
    /// Gives a phase, in every pattern, the smallest space group with these operations
    /// (`x+1/2, -y, z`) and lattices (`C`), or without any that of its CIF. Parameters that only the
    /// new group has start from the CIF.
    SetSymmetry {
        phase: String,
        operations: Vec<String>,
    },
    /// Puts a phase, in every pattern, on other axes of the same lattice: atoms, moments,
    /// displacements, symmetry, ties and scale go along, and the calculated pattern stays.
    ChangeAxes(Box<ChangeAxes>),
    /// Writes a phase in a subgroup of its symmetry with the same cell, in every pattern that has
    /// it. Atoms that are no longer equivalent become atoms of their own: `Fe` falls into `Fe_1`,
    /// `Fe_2` and so on, and the calculated pattern stays what it is. See [`Snapshot::notes`].
    LowerSymmetry(Box<LowerSymmetry>),
    /// Writes a crystal, in every pattern that has it, as layers along c that follow each other
    /// without a fault, for [`Self::SetFaults`] to add faults to. The phase gets the cell of one
    /// layer without symmetry, and the calculated pattern stays what it is but for the grid that
    /// such a phase is calculated on. See [`Snapshot::notes`].
    StackLayers(Box<StackLayers>),
    /// Gives a phase of a pattern intensities in place of those of its atoms, or the atoms back.
    SetIntensities {
        pattern: String,
        phase: String,
        intensities: Option<Listing>,
    },
    /// As [`Self::SetIntensities`] with the list of a file: two title lines, then h, k, l,
    /// multiplicity and value.
    LoadIntensities {
        pattern: String,
        phase: String,
        path: PathBuf,
        amount: Amount,
    },
    /// X-ray form factors by atom of a phase of a pattern, in place of those given before; the
    /// atoms left out have those of the built-in table.
    SetFormFactors {
        pattern: String,
        phase: String,
        form_factors: BTreeMap<String, FormFactor>,
    },
    /// Neutron scattering lengths by atom of a phase of a pattern, in place of those given before;
    /// the atoms left out have those of the built-in table.
    SetScatteringLengths {
        pattern: String,
        phase: String,
        lengths: BTreeMap<String, ScatteringLength>,
    },
    /// The atoms of a phase that are spread over a sphere, by label, in every pattern that has the
    /// phase. The radius and coefficients of one that is not as it was start anew.
    SetShells {
        phase: String,
        shells: BTreeMap<String, Cloud>,
    },
    /// The layers of a phase and how they follow each other with faults, in every pattern that has
    /// the phase, or none: a perfect crystal. Its parameters start with the numbers given.
    SetFaults {
        phase: String,
        faults: Option<Stacked>,
    },
    /// The magnetic structure of a phase in every neutron pattern that has the phase, or none. The
    /// moments and k of one that is not as it was start with its own numbers.
    SetMagnetic {
        phase: String,
        magnetic: Option<Magnetic>,
    },
    /// Waves of position, occupancy and moment along a phase in every pattern that has the phase,
    /// or none. X-rays have no part in the moments. Values of one that is not as it was start with
    /// its own numbers.
    SetModulated {
        phase: String,
        modulated: Option<Modulated>,
    },
    /// Where f′ and f″ of a phase of a pattern come from.
    SetAnomalous {
        pattern: String,
        phase: String,
        anomalous: Anomalous,
    },
    /// Whether a phase of a pattern has widths U, V, W, X and Y that add to those of the pattern.
    SetOwnWidths {
        pattern: String,
        phase: String,
        own_widths: bool,
    },
    /// Whether a fit takes the intensities of a phase of a pattern from the data, as a Le Bail fit
    /// does, beside phases that have them from their structure.
    SetLeBail {
        pattern: String,
        phase: String,
        lebail: bool,
    },
    /// Which intensities such a fit leaves as they are, and how it divides those that overlap; the
    /// default takes every one from the data.
    SetExtraction {
        pattern: String,
        phase: String,
        extraction: Extraction,
    },
    /// Diameters of the particles by phase of a pattern (µm), which correct the weight fractions
    /// for microabsorption: of all phases, or none.
    SetParticles {
        pattern: String,
        particle_um: BTreeMap<String, f64>,
    },
    /// Every restraint, in place of those there are.
    SetRestraints(Vec<Restraint>),
    /// Whether the restraints count by the reduced χ² of the patterns.
    SetRestraintsByChi2(bool),
    /// Every rigid body, in place of those there are. The parameters of one that is new or not as
    /// it was start with its own numbers; atoms no body has any more stay where they are.
    SetBodies(Vec<Body>),
    /// Puts the atoms where a [`Command::Search`] found them, with its rigid bodies and its contacts
    /// as restraints next to those there are, in one step, and gives the phase the scale that fits.
    /// The cell and the zero of the Le Bail fit in the search come along. The states of the
    /// parameters stay.
    TakeSolution(Solved),
    /// Looks for the peaks of a pattern and fits each, in place of those listed before in the
    /// range that is searched.
    FindPeaks {
        pattern: String,
        #[serde(default)]
        search: braggfit_index::Search,
    },
    EditPeaks {
        pattern: String,
        edit: PeakEdit,
    },
    /// Makes an earlier snapshot the current one again; those since then stay in the history.
    Restore {
        revision: u64,
    },
    /// Takes back the last step, whoever made it: everything that one call of [`Project::change`]
    /// changed, a refinement or an import. Again and again it goes back to the start.
    Undo,
    /// Brings back what [`Command::Undo`] took back, unless something else was changed since.
    Redo,
    /// The current snapshot, or an earlier one.
    Show {
        revision: Option<u64>,
    },
    History,
    /// The calculated patterns of the current snapshot, or of an earlier one.
    Calculate {
        revision: Option<u64>,
    },
    /// Data as a counter would give them for a pattern of the current snapshot, or of an earlier one.
    Simulate {
        revision: Option<u64>,
        pattern: String,
        simulation: Simulation,
    },
    /// Every reflection of a crystal of one phase, as a diffractometer would measure them.
    SimulateCrystal {
        revision: Option<u64>,
        pattern: String,
        simulation: CrystalSimulation,
    },
    /// The reflections of the current snapshot, or of an earlier one, with what the data say of
    /// each.
    Reflections {
        revision: Option<u64>,
    },
    /// A Fourier map of a phase, with the observed intensities of a pattern.
    Density {
        revision: Option<u64>,
        pattern: String,
        phase: String,
        synthesis: Synthesis,
    },
    /// What resonant scattering changes in `pattern`, against `reference`: a pattern of the same
    /// phases away from the absorption edge.
    Contrast {
        revision: Option<u64>,
        pattern: String,
        reference: String,
    },
    /// The pattern `file`, from 1, of the sequence `id`, as if it had been refined alone. Reads its
    /// data again.
    OpenFile {
        id: u64,
        file: usize,
    },
    /// What [`Sequence::table`] gives, of the sequence `id` after its end.
    WriteTable {
        id: u64,
        path: PathBuf,
    },
    /// The distances up to `reach` (Å) from every atom of the current snapshot, or of an earlier
    /// one, and the angles between them; with esds where a fit ended.
    Geometry {
        revision: Option<u64>,
        reach: f64,
    },
    /// Restraints to the present distances and angles, which the project does not take.
    Restraints {
        revision: Option<u64>,
        soft: Soft,
    },
    /// The bond valence sums of a phase; with esds where a fit ended.
    Valences {
        revision: Option<u64>,
        phase: String,
        asked: Box<Valences>,
    },
    /// The charges of the atoms of a phase from common ones and neutrality. `asked` has those that
    /// are known, and pairs if the sums are to choose between neutral ones.
    Charges {
        revision: Option<u64>,
        phase: String,
        asked: Box<Valences>,
    },
    /// What an ion meets at every place of the cell of a phase, by bond valences.
    ValenceMap {
        revision: Option<u64>,
        phase: String,
        asked: Box<Probe>,
    },
    /// The coordination polyhedra of a phase; with esds where a fit ended.
    Polyhedra {
        revision: Option<u64>,
        phase: String,
        asked: Box<Coordination>,
    },
    /// Starts a job. Until it ends the project refuses changes; it is changed by the result if
    /// this converges.
    Refine {
        method: Method,
    },
    /// Starts a job that leaves the project as it is.
    Sequence(Sequence),
    /// Starts a job that leaves the project as it is.
    Search(Box<Search>),
    /// Starts a job that leaves the project as it is: it looks for the cell that explains the
    /// peaks of a pattern.
    Index(Box<Index>),
    /// Starts a job that leaves the project as it is: it looks for the propagation vector of the
    /// peaks that the phases leave over.
    Waves(Box<Waves>),
    /// Starts a job that leaves the project as it is: it compares cells and the space groups that
    /// each may have by the whole pattern.
    Compare(Box<Compare>),
    /// Starts a job that leaves the project as it is: it asks the structures of many files about
    /// their bond valences. The project may be empty.
    Survey(Box<Survey>),
    Job {
        id: u64,
    },
    /// The job ends at its next iteration.
    Cancel {
        id: u64,
    },
    /// Says what the window shows, see [`Project::beside`].
    Focus(Seen),
    /// Shows the person at the window something, with a few words. Leaves the project as it is.
    Point {
        target: Target,
        words: String,
    },
    /// Writes the whole history.
    Save {
        path: PathBuf,
    },
    /// Replaces the project and its history by those of a file. For an AI only when nothing is
    /// lost with them, see [`Project::take_over`].
    Open {
        path: PathBuf,
    },
}

#[derive(Clone, Debug)]
pub enum Reply {
    Snapshot(Arc<Snapshot>),
    History(Vec<Arc<Snapshot>>),
    Calculated {
        snapshot: Arc<Snapshot>,
        patterns: Vec<Calculation>,
    },
    Simulated {
        snapshot: Arc<Snapshot>,
        data: Pattern,
    },
    SimulatedCrystal {
        snapshot: Arc<Snapshot>,
        list: Intensities,
    },
    Reflections {
        snapshot: Arc<Snapshot>,
        /// By pattern.
        patterns: Vec<Reflections>,
    },
    Contrast {
        snapshot: Arc<Snapshot>,
        contrast: Box<Contrast>,
    },
    Density {
        snapshot: Arc<Snapshot>,
        density: Box<Density>,
    },
    Opened {
        opened: Opened,
        method: Method,
    },
    Geometry {
        snapshot: Arc<Snapshot>,
        found: Vec<Found>,
    },
    Restraints {
        snapshot: Arc<Snapshot>,
        found: Vec<Restraint>,
    },
    Valences {
        snapshot: Arc<Snapshot>,
        found: BondValences,
    },
    Charges {
        snapshot: Arc<Snapshot>,
        found: Charges,
    },
    ValenceMap {
        snapshot: Arc<Snapshot>,
        found: Box<Landscape>,
    },
    Polyhedra {
        snapshot: Arc<Snapshot>,
        found: Polyhedra,
    },
    Started(Arc<Job>),
    Job(JobStatus),
    /// Holds the history up to this snapshot.
    Saved(Arc<Snapshot>),
    /// To [`Command::WriteTable`], [`Command::Focus`] and [`Command::Point`].
    Told,
}

#[derive(Debug, thiserror::Error)]
pub enum ProjectError {
    #[error(transparent)]
    Engine(#[from] EngineError),
    #[error("job {0} is running: cancel it or wait for its end")]
    Busy(u64),
    #[error(
        "there is no job {0}: only the last refinement, the last that made a snapshot, the last \
         sequence and the last search are kept"
    )]
    NoJob(u64),
    #[error("there is no revision {0}")]
    NoRevision(u64),
    #[error(
        "the open project has changes that no file holds, up to revision {0}, and opening another \
         one discards them: save it first or say to discard them"
    )]
    Unsaved(u64),
    #[error(
        "the open project has changes that no file holds, up to revision {0}, and a person works \
         in it: save it first or let the person open the file"
    )]
    Attended(u64),
    #[error("revision {base} is out of date: the current one is {current}")]
    Stale { base: u64, current: u64 },
    #[error("this is not the project that revision {0} was seen in: another one is open")]
    Replaced(u64),
    #[error(
        "the person at the window has switched on \"Read only\": reading, plot and point_at are \
         allowed, changes, jobs and files are not"
    )]
    ReadOnly,
    #[error("{path}: {source}")]
    Io {
        path: String,
        source: std::io::Error,
    },
    #[error("{path}: {reason}")]
    File { path: String, reason: String },
    #[error("{0}")]
    Refused(String),
    #[error(transparent)]
    Panicked(#[from] Panicked),
}

impl ProjectError {
    fn io(path: &Path) -> impl Fn(std::io::Error) -> Self {
        let path = path.display().to_string();
        move |source| Self::Io {
            path: path.clone(),
            source,
        }
    }
}

/// A command with the contents of the file it names, read before the project is locked.
struct Change {
    command: Command,
    content: Content,
}

enum Content {
    None,
    Data {
        data: Arc<Pattern>,
        holds: Holds,
        distances: Option<Distances>,
    },
    List(Box<Intensities>),
    /// Of a resolution file that can be read.
    Resolution(String),
    Listed(Vec<braggfit_engine::Listed>),
    Phase(Box<braggfit_pcr::Structure>),
}

/// What the points of a file are over, as far as the file tells.
#[derive(Clone, Copy)]
enum Holds {
    Points,
    Angles,
    Distances,
}

impl Holds {
    fn of(read: &Loaded) -> Self {
        match (&read.azint, &read.distances) {
            (Some(_), _) => Self::Angles,
            (None, Some(_)) => Self::Distances,
            (None, None) => Self::Points,
        }
    }

    fn misplaced(self, axis: Axis) -> Option<&'static str> {
        match (self, axis) {
            (Self::Angles, Axis::Time | Axis::Energy | Axis::Distance) => {
                Some("the file is of angles, and this pattern is not")
            }
            (Self::Distances, axis) if axis != Axis::Distance => Some(IS_PAIRS),
            _ => None,
        }
    }
}

/// Why a file cannot be the data of a pattern with this axis, as far as the file tells.
#[must_use]
pub fn misplaced(read: &Loaded, axis: Axis) -> Option<&'static str> {
    Holds::of(read).misplaced(axis)
}

const IS_PAIRS: &str = "the file is a G(r): load it as one, with its Qmax";

impl Change {
    fn read(command: Command) -> Result<Self, ProjectError> {
        let pattern = |path: &Path| Pattern::read(path).map_err(|error| unread(path, error));
        let text = |path: &Path| braggfit_io::text(path).map_err(ProjectError::io(path));
        let not_that = |path: &Path, error: EngineError| ProjectError::File {
            path: path.display().to_string(),
            reason: error.to_string(),
        };
        let content = match &command {
            Command::LoadData {
                path,
                layout,
                min,
                max,
                ..
            }
            | Command::LoadEnergies {
                path,
                layout,
                min,
                max,
                ..
            }
            | Command::LoadPairs {
                path,
                layout,
                min,
                max,
                ..
            } => {
                let frame = match &command {
                    Command::LoadData {
                        frame,
                        time_of_flight: None,
                        ..
                    } => Some(*frame),
                    _ => None,
                };
                let loaded = match (frame, layout) {
                    (None, None) => Loaded::of_text(path).map_err(|e| unread(path, e))?,
                    _ => change::load(path, frame.flatten(), *layout)?,
                };
                let holds = Holds::of(&loaded);
                let is_pairs = matches!(command, Command::LoadPairs { .. });
                if frame.is_none() && !is_pairs && matches!(holds, Holds::Distances) {
                    return Err(ProjectError::File {
                        path: path.display().to_string(),
                        reason: IS_PAIRS.into(),
                    });
                }
                let (data, distances) = (loaded.pattern, loaded.distances);
                let (min, max) = (min.unwrap_or(f64::MIN), max.unwrap_or(f64::MAX));
                let data = data.window(min, max);
                if data.two_theta.len() < 2 {
                    return Err(ProjectError::File {
                        path: path.display().to_string(),
                        reason: "no data in this range".into(),
                    });
                }
                Content::Data {
                    data: Arc::new(data),
                    holds,
                    distances,
                }
            }
            Command::LoadIntensityList { path, list, .. } => {
                let found = Intensities::read(path, list.format);
                Content::List(Box::new(found.map_err(|error| unread(path, error))?))
            }
            Command::LoadBackground { path, .. } => Content::Data {
                data: Arc::new(pattern(path)?),
                holds: Holds::Points,
                distances: None,
            },
            Command::LoadResolution {
                path,
                res,
                bank,
                wavelengths,
                ..
            } => {
                let text = text(path)?;
                braggfit_engine::ResolutionFile::new(&text, *res, *bank, *wavelengths)
                    .map_err(|error| not_that(path, error))?;
                Content::Resolution(text)
            }
            Command::LoadIntensities { path, .. } => {
                let listed = braggfit_engine::read_intensities(&text(path)?);
                Content::Listed(listed.map_err(|error| not_that(path, error))?)
            }
            Command::AddPhase { name, path } => {
                Content::Phase(Box::new(create::read_structure(name, path)?))
            }
            _ => Content::None,
        };
        Ok(Self { command, content })
    }
}

/// Clones act on the same project.
#[derive(Clone, Debug)]
pub struct Project {
    state: Arc<Mutex<Owned>>,
    /// Held while a file is written, so that the last of two saves is the one that stays.
    saving: Arc<Mutex<()>>,
    /// Of the revisions that this clone is given, see [`Project::seen_in`].
    known: Option<Opening>,
}

#[derive(Debug)]
struct Owned {
    /// Never empty. The last one is current.
    history: Vec<Arc<Snapshot>>,
    /// The last revision that can be read again from a file, if there is one.
    saved: Option<u64>,
    /// A person sees this project and has to be asked before it goes.
    attended: bool,
    /// Not in the file of the project.
    jobs: job::Jobs,
    beside: Beside,
    listeners: Vec<Sender<()>>,
}

impl Owned {
    fn current(&self) -> &Arc<Snapshot> {
        self.history.last().expect("never empty")
    }

    fn at(&self, revision: Option<u64>) -> Result<Arc<Snapshot>, ProjectError> {
        let Some(revision) = revision else {
            return Ok(Arc::clone(self.current()));
        };
        let mut history = self.history.iter();
        let found = history.find(|snapshot| snapshot.revision == revision);
        found.cloned().ok_or(ProjectError::NoRevision(revision))
    }

    fn commit(&mut self, next: Snapshot) -> Arc<Snapshot> {
        self.commit_step(vec![next])
    }

    fn commit_step(&mut self, made: Vec<Snapshot>) -> Arc<Snapshot> {
        for (index, mut next) in made.into_iter().enumerate() {
            next.opening = self.current().opening;
            next.revision = self.current().revision + 1;
            next.same_step = index > 0;
            self.history.push(Arc::new(next));
        }
        if self.current().author == Author::Human {
            self.beside.touched = self.current().revision;
        }
        self.tell();
        Arc::clone(self.current())
    }

    fn tell(&mut self) {
        self.listeners.retain(|listener| listener.send(()).is_ok());
    }

    fn unsaved(&self) -> bool {
        self.saved != Some(self.current().revision)
    }

    fn job(&self, id: u64) -> Result<&Arc<Job>, ProjectError> {
        self.jobs.get(id).ok_or(ProjectError::NoJob(id))
    }

    /// A refinement ends on the snapshot it started from.
    fn changeable(&self) -> Result<(), ProjectError> {
        let last = self.jobs.of(Kind::Refinement);
        let refining = last.filter(|job| job.running());
        refining.map_or(Ok(()), |job| Err(ProjectError::Busy(job.id())))
    }

    fn replace(&mut self, history: Vec<Arc<Snapshot>>, filed: bool) -> Arc<Snapshot> {
        let opening = Opening::new();
        let of_this = |snapshot| {
            let snapshot = Arc::unwrap_or_clone(snapshot);
            Arc::new(Snapshot {
                opening,
                ..snapshot
            })
        };
        self.history = history.into_iter().map(of_this).collect();
        self.saved = filed.then(|| self.current().revision);
        self.beside.touched = self.current().revision;
        self.beside.pointed = None;
        self.tell();
        Arc::clone(self.current())
    }
}

impl Project {
    /// Without patterns it is empty and waits for [`Project::import`] or [`Project::take_over`].
    pub fn new(experiment: impl Into<Experiment>) -> Result<Self, ProjectError> {
        Self::excluding(experiment, BTreeMap::new())
    }

    /// As [`Self::new`], with excluded regions by pattern from the start, see
    /// [`Command::SetExcluded`]: the starting values are those of the points that are left.
    pub fn excluding(
        experiment: impl Into<Experiment>,
        regions: BTreeMap<String, Vec<[f64; 2]>>,
    ) -> Result<Self, ProjectError> {
        let experiment = experiment.into();
        guarded(|| Self::of(experiment, regions, false))
    }

    /// For work that does not look at the data, such as a search from its own list: those of
    /// `experiment` only stand in for them. What needs data is refused, and so is saving.
    pub fn without_data(experiment: impl Into<Experiment>) -> Result<Self, ProjectError> {
        let experiment = experiment.into();
        guarded(|| Self::of(experiment, BTreeMap::new(), true))
    }

    fn of(
        mut experiment: Experiment,
        regions: BTreeMap<String, Vec<[f64; 2]>>,
        no_data: bool,
    ) -> Result<Self, ProjectError> {
        let mut cuts = Cuts::default();
        for (pattern, regions) in regions {
            let all = Arc::clone(cut::data(&mut experiment, &pattern)?);
            cuts.set(&mut experiment, &pattern, all, regions)?;
        }
        let params = initial(&experiment)?;
        Ok(Self::with(vec![Arc::new(Snapshot {
            opening: Opening::new(),
            revision: 0,
            author: Author::default(),
            origin: Origin::Start,
            same_step: false,
            experiment: Arc::new(experiment),
            cuts: Arc::new(cuts),
            params,
            fit: None,
            report: None,
            peaks: Arc::default(),
            no_data,
            notes: Arc::default(),
        })]))
    }

    pub fn open(path: &Path) -> Result<Self, ProjectError> {
        guarded(|| Ok(Self::with(file::read(path)?)))
    }

    fn with(history: Vec<Arc<Snapshot>>) -> Self {
        let revision = history.last().expect("never empty").revision;
        Self {
            state: Arc::new(Mutex::new(Owned {
                saved: Some(revision),
                attended: false,
                history,
                jobs: job::Jobs::default(),
                beside: Beside::new(revision),
                listeners: Vec::new(),
            })),
            saving: Arc::default(),
            known: None,
        }
    }

    /// The same project for one who knows its revisions from `opening`: once another project has
    /// come in its place, a revision that they name is refused.
    #[must_use]
    pub fn seen_in(&self, opening: Opening) -> Self {
        Self {
            known: Some(opening),
            ..self.clone()
        }
    }

    fn check_seen(&self, owned: &Owned, revision: u64) -> Result<(), ProjectError> {
        match self.known {
            Some(known) if known != owned.current().opening => {
                Err(ProjectError::Replaced(revision))
            }
            _ => Ok(()),
        }
    }

    fn at(&self, revision: Option<u64>) -> Result<Arc<Snapshot>, ProjectError> {
        let owned = self.owned();
        if let Some(revision) = revision {
            self.check_seen(&owned, revision)?;
        }
        owned.at(revision)
    }

    /// Every change is one push or one assignment, so a panic leaves nothing half done.
    fn owned(&self) -> MutexGuard<'_, Owned> {
        self.state.lock().unwrap_or_else(PoisonError::into_inner)
    }

    /// The project as its caller knows it. What the caller asks for has to happen before the guard
    /// is dropped.
    fn owned_by(&self, caller: Caller) -> Result<MutexGuard<'_, Owned>, ProjectError> {
        let owned = self.owned();
        let current = owned.current().revision;
        if caller.author == Author::Ai && owned.beside.read_only {
            return Err(ProjectError::ReadOnly);
        }
        if let Some(base) = caller.base {
            self.check_seen(&owned, base)?;
        }
        match caller.base {
            Some(base) if base != current => Err(ProjectError::Stale { base, current }),
            _ => Ok(owned),
        }
    }

    #[must_use]
    pub fn snapshot(&self) -> Arc<Snapshot> {
        Arc::clone(self.owned().current())
    }

    /// Whether something changed since the project was made, opened or last saved.
    #[must_use]
    pub fn unsaved(&self) -> bool {
        self.owned().unsaved()
    }

    /// From now on no AI can discard changes that are not saved, whatever it says.
    pub fn attend(&self) {
        self.owned().attended = true;
    }

    /// Refuses a caller who may only read. For what is written without a command.
    pub fn may_change(&self, caller: Caller) -> Result<(), ProjectError> {
        self.owned_by(caller).map(|_| ())
    }

    #[must_use]
    pub fn beside(&self) -> Beside {
        self.owned().beside.clone()
    }

    /// Whether an AI may only look and point.
    pub fn set_read_only(&self, read_only: bool) {
        let mut owned = self.owned();
        owned.beside.read_only = read_only;
        owned.tell();
    }

    /// Takes away what [`Command::Point`] showed.
    pub fn point_at_nothing(&self) {
        let mut owned = self.owned();
        owned.beside.pointed = None;
        owned.tell();
    }

    /// An AI client called a tool. Gives the number for [`Self::call_ended`].
    pub fn called(&self, tool: impl Into<String>, about: impl Into<String>) -> u64 {
        let mut owned = self.owned();
        let number = owned.beside.called(tool.into(), about.into());
        owned.tell();
        number
    }

    pub fn call_started(&self, number: u64, job: u64) {
        let mut owned = self.owned();
        owned.beside.call_started(number, job);
        owned.tell();
    }

    /// With the reason if the call was refused.
    pub fn call_ended(&self, number: u64, end: Result<(), String>) {
        let mut owned = self.owned();
        owned.beside.call_ended(number, end);
        owned.tell();
    }

    /// The last one started, by whomever.
    #[must_use]
    pub fn job(&self) -> Option<Arc<Job>> {
        self.owned().jobs.last().cloned()
    }

    pub fn job_by_id(&self, id: u64) -> Result<Arc<Job>, ProjectError> {
        self.owned().job(id).cloned()
    }

    /// The last one of its kind, unless it was for a project that this one has replaced. The
    /// solutions of a search are here until the next search.
    #[must_use]
    pub fn last(&self, kind: Kind) -> Option<Arc<Job>> {
        let owned = self.owned();
        let job = owned.jobs.of(kind)?;
        let known = owned.history.iter().any(|s| Arc::ptr_eq(s, job.about()));
        known.then(|| Arc::clone(job))
    }

    /// The refinement that made the snapshot `revision`, if none has made another since.
    #[must_use]
    pub fn refinement_of(&self, revision: u64) -> Option<Arc<Job>> {
        let owned = self.owned();
        owned.jobs.made(&owned.at(Some(revision)).ok()?).cloned()
    }

    /// Receives something after every change of the history, every start and end of a job and
    /// every file of a sequence, until nobody holds the project any more.
    #[must_use]
    pub fn changes(&self) -> Receiver<()> {
        let (sender, receiver) = channel();
        self.owned().listeners.push(sender);
        receiver
    }

    /// For a person who sees every change as it happens.
    pub fn execute(&self, command: Command) -> Result<Reply, ProjectError> {
        self.execute_as(Caller::default(), command)
    }

    /// A command that panics is an error like any other, and leaves the project as it was.
    pub fn execute_as(&self, caller: Caller, command: Command) -> Result<Reply, ProjectError> {
        guarded(|| self.reply(caller, command))
    }

    fn reply(&self, caller: Caller, command: Command) -> Result<Reply, ProjectError> {
        match command {
            Command::Set { .. }
            | Command::SetState { .. }
            | Command::Share { .. }
            | Command::SetWeighting { .. }
            | Command::SetWeight { .. }
            | Command::SetMaxIterations { .. }
            | Command::SetLines { .. }
            | Command::SetRadiation { .. }
            | Command::SetShape { .. }
            | Command::SetAxial { .. }
            | Command::SetRadius { .. }
            | Command::SetSampling { .. }
            | Command::SetTerms { .. }
            | Command::LoadResolution { .. }
            | Command::TakeCalibration { .. }
            | Command::SetBackground { .. }
            | Command::LoadBackground { .. }
            | Command::LoadData { .. }
            | Command::LoadEnergies { .. }
            | Command::LoadPairs { .. }
            | Command::LoadIntensityList { .. }
            | Command::SetExcluded { .. }
            | Command::AddPhase { .. }
            | Command::AddCell(_)
            | Command::SetSymmetry { .. }
            | Command::ChangeAxes(_)
            | Command::LowerSymmetry(_)
            | Command::StackLayers(_)
            | Command::SetIntensities { .. }
            | Command::LoadIntensities { .. }
            | Command::SetFormFactors { .. }
            | Command::SetScatteringLengths { .. }
            | Command::SetShells { .. }
            | Command::SetFaults { .. }
            | Command::SetMagnetic { .. }
            | Command::SetModulated { .. }
            | Command::SetAnomalous { .. }
            | Command::SetOwnWidths { .. }
            | Command::SetLeBail { .. }
            | Command::SetExtraction { .. }
            | Command::SetParticles { .. }
            | Command::SetRestraints(_)
            | Command::SetRestraintsByChi2(_)
            | Command::SetBodies(_)
            | Command::TakeSolution(_)
            | Command::FindPeaks { .. }
            | Command::EditPeaks { .. }
            | Command::Restore { .. } => self.change(caller, vec![command]).map(Reply::Snapshot),
            Command::Undo => self.step(caller, false).map(Reply::Snapshot),
            Command::Redo => self.step(caller, true).map(Reply::Snapshot),
            Command::Show { revision } => self.at(revision).map(Reply::Snapshot),
            Command::History => Ok(Reply::History(self.owned().history.clone())),
            Command::Calculate { revision } => {
                let snapshot = self.at(revision)?;
                snapshot.need_data("a calculated pattern")?;
                let patterns = braggfit_engine::calculate_extracted(
                    &*snapshot.as_fitted(),
                    &snapshot.params,
                    snapshot.extracted(),
                )?;
                Ok(Reply::Calculated { snapshot, patterns })
            }
            Command::Simulate {
                revision,
                pattern,
                simulation,
            } => {
                let snapshot = self.at(revision)?;
                let data = simulate::simulated(&snapshot, &pattern, &simulation)?;
                Ok(Reply::Simulated { snapshot, data })
            }
            Command::SimulateCrystal {
                revision,
                pattern,
                simulation,
            } => {
                let snapshot = self.at(revision)?;
                let list = crystal::simulated(&snapshot, &pattern, &simulation)?;
                Ok(Reply::SimulatedCrystal { snapshot, list })
            }
            Command::Reflections { revision } => {
                let snapshot = self.at(revision)?;
                let patterns = reflections::listed(&snapshot)?;
                Ok(Reply::Reflections { snapshot, patterns })
            }
            Command::Density {
                revision,
                pattern,
                phase,
                synthesis,
            } => {
                let snapshot = self.at(revision)?;
                let density = reflections::density(&snapshot, [&pattern, &phase], &synthesis)?;
                Ok(Reply::Density { snapshot, density })
            }
            Command::Contrast {
                revision,
                pattern,
                reference,
            } => {
                let snapshot = self.at(revision)?;
                let contrast = reflections::contrast(&snapshot, [&pattern, &reference])?;
                Ok(Reply::Contrast { snapshot, contrast })
            }
            Command::OpenFile { id, file } => {
                let job = Arc::clone(self.owned().job(id)?);
                Ok(Reply::Opened {
                    opened: job.open(file)?,
                    method: job.method(),
                })
            }
            Command::WriteTable { id, path } => {
                let job = Arc::clone(self.owned_by(caller)?.job(id)?);
                job.write_table(&path)?;
                Ok(Reply::Told)
            }
            Command::Geometry { revision, reach } => {
                let snapshot = self.at(revision)?;
                let found = braggfit_engine::geometry(
                    &*snapshot.experiment,
                    &snapshot.params,
                    snapshot.covariance(),
                    reach,
                )?;
                Ok(Reply::Geometry { snapshot, found })
            }
            Command::Restraints { revision, soft } => {
                let snapshot = self.at(revision)?;
                let experiment = &*snapshot.experiment;
                let found = braggfit_engine::restraints(experiment, &snapshot.params, &soft)?;
                Ok(Reply::Restraints { snapshot, found })
            }
            Command::Valences {
                revision,
                phase,
                asked,
            } => {
                let snapshot = self.at(revision)?;
                let found = braggfit_engine::valences(
                    &*snapshot.experiment,
                    &snapshot.params,
                    snapshot.covariance(),
                    &phase,
                    &asked,
                )?;
                Ok(Reply::Valences { snapshot, found })
            }
            Command::Charges {
                revision,
                phase,
                asked,
            } => {
                let snapshot = self.at(revision)?;
                let (experiment, params) = (&*snapshot.experiment, &snapshot.params);
                let found = braggfit_engine::charges(experiment, params, &phase, &asked)?;
                Ok(Reply::Charges { snapshot, found })
            }
            Command::ValenceMap {
                revision,
                phase,
                asked,
            } => {
                let snapshot = self.at(revision)?;
                let (experiment, params) = (&*snapshot.experiment, &snapshot.params);
                let found = braggfit_engine::landscape(experiment, params, &phase, &asked)?;
                Ok(Reply::ValenceMap {
                    snapshot,
                    found: Box::new(found),
                })
            }
            Command::Polyhedra {
                revision,
                phase,
                asked,
            } => {
                let snapshot = self.at(revision)?;
                let found = braggfit_engine::polyhedra(
                    &*snapshot.experiment,
                    &snapshot.params,
                    snapshot.covariance(),
                    &phase,
                    &asked,
                )?;
                Ok(Reply::Polyhedra { snapshot, found })
            }
            Command::Refine { method } => self.start(caller, job::Task::Refine(method)),
            Command::Sequence(sequence) => {
                // A stale caller hears of that before its files, which are read without the lock.
                drop(self.owned_by(caller)?);
                self.start(caller, job::Task::sequence(sequence)?)
            }
            Command::Search(search) => self.start(caller, job::Task::Search(search)),
            Command::Index(index) => self.start(caller, job::Task::Index(index)),
            Command::Waves(waves) => self.start(caller, job::Task::Waves(waves)),
            Command::Compare(compare) => self.start(caller, job::Task::Compare(compare)),
            Command::Survey(survey) => self.start(caller, job::Task::Survey(survey)),
            Command::Job { id } => Ok(Reply::Job(self.owned().job(id)?.status())),
            Command::Cancel { id } => {
                let job = Arc::clone(self.owned_by(caller)?.job(id)?);
                job.cancel();
                Ok(Reply::Job(job.status()))
            }
            // Nobody waits for news of what the window itself says.
            Command::Focus(seen) => {
                self.owned().beside.seen = Some(seen);
                Ok(Reply::Told)
            }
            Command::Point { target, words } => {
                let mut owned = self.owned();
                let current = Arc::clone(owned.current());
                owned.beside.point(target, words, &current)?;
                owned.tell();
                Ok(Reply::Told)
            }
            Command::Save { path } => {
                let _alone = self.saving.lock().unwrap_or_else(PoisonError::into_inner);
                let history = self.owned_by(caller)?.history.clone();
                let current = &history[history.len() - 1];
                current.need_data("a project file")?;
                file::write(&path, &history)?;
                let mut owned = self.owned();
                // Another project may have come in its place meanwhile.
                if owned.history.iter().any(|s| Arc::ptr_eq(s, current)) {
                    owned.saved = Some(current.revision);
                    owned.tell();
                }
                Ok(Reply::Saved(Arc::clone(current)))
            }
            Command::Open { path } => {
                let history = file::read(&path)?;
                self.replace(caller, history, true, false)
                    .map(Reply::Snapshot)
            }
        }
    }

    /// What [`Command::Open`] does, with a project that is already read. An AI loses unsaved
    /// changes only if it says `discard`, and never those of a project that is attended; a person
    /// has been asked by their window.
    pub fn take_over(
        &self,
        caller: Caller,
        other: &Self,
        discard: bool,
    ) -> Result<Arc<Snapshot>, ProjectError> {
        let (history, filed) = {
            let other = other.owned();
            (other.history.clone(), other.saved.is_some())
        };
        self.replace(caller, history, filed, discard)
    }

    /// Makes the current state the start of the history: what led to it cannot be undone.
    /// `notes` are what there is to say of it, see [`Snapshot::notes`].
    pub fn begin(&self, notes: Vec<String>) {
        let mut owned = self.owned();
        let mut start = owned.current().successor();
        start.opening = Opening::new();
        start.revision = 0;
        start.origin = Origin::Start;
        start.same_step = false;
        start.notes = notes.into();
        owned.history = vec![Arc::new(start)];
    }

    /// Says who made what the history starts with.
    pub fn started_by(&self, author: Author) {
        let mut owned = self.owned();
        Arc::make_mut(&mut owned.history[0]).author = author;
    }

    /// Says that no file holds what this project was made of.
    pub fn without_file(&self) {
        self.owned().saved = None;
    }

    fn replace(
        &self,
        caller: Caller,
        history: Vec<Arc<Snapshot>>,
        filed: bool,
        discard: bool,
    ) -> Result<Arc<Snapshot>, ProjectError> {
        let mut owned = self.owned_by(caller)?;
        owned.changeable()?;
        if caller.author == Author::Ai && owned.unsaved() {
            let revision = owned.current().revision;
            if owned.attended {
                return Err(ProjectError::Attended(revision));
            }
            if !discard {
                return Err(ProjectError::Unsaved(revision));
            }
        }
        Ok(owned.replace(history, filed))
    }

    /// Adds the current state of a project made from the file `from` to this history. A history has
    /// data in every snapshot or in none: a file holds all of it, and none without data.
    pub fn import(
        &self,
        caller: Caller,
        from: PathBuf,
        other: &Self,
    ) -> Result<Arc<Snapshot>, ProjectError> {
        let mut next = (*other.snapshot()).clone();
        next.author = caller.author;
        next.origin = Origin::Imported { from };
        let mut owned = self.owned_by(caller)?;
        owned.changeable()?;
        if owned.current().has_data() != next.has_data() {
            return Err(ProjectError::Refused(
                "of this project and what is imported only one has data, and such a history could \
                 not be saved: import into an empty or a saved project"
                    .into(),
            ));
        }
        Ok(owned.commit(next))
    }

    fn start(&self, caller: Caller, task: job::Task) -> Result<Reply, ProjectError> {
        let mut owned = self.owned_by(caller)?;
        let of_model = match &task {
            job::Task::Survey(_) => false,
            job::Task::Index(index) => index.places.is_none(),
            _ => true,
        };
        if of_model && owned.current().experiment.patterns.is_empty() {
            let reason = "the project is empty: there is nothing to refine";
            return Err(ProjectError::Refused(reason.into()));
        }
        match &task {
            job::Task::Refine(_) => owned.current().need_counts()?,
            job::Task::Sequence(sequence, steps) => {
                owned.current().need_data("a sequence")?;
                sequence.check(steps, owned.current())?;
            }
            job::Task::Search(search) => search.check(owned.current())?,
            job::Task::Index(index) => index.check(owned.current())?,
            job::Task::Waves(waves) => waves.check(owned.current())?,
            job::Task::Compare(compare) => compare.check(owned.current())?,
            job::Task::Survey(survey) => survey.check().map_err(ProjectError::Refused)?,
        }
        if let Some(job) = owned.jobs.last().filter(|job| job.running()) {
            return Err(ProjectError::Busy(job.id()));
        }
        let id = owned.jobs.last().map_or(1, |job| job.id() + 1);
        let job = Job::start(
            (id, caller.author),
            task,
            Arc::clone(owned.current()),
            self.clone(),
        )?;
        owned.jobs.add(Arc::clone(&job));
        owned.tell();
        Ok(Reply::Started(job))
    }

    /// Every command or, if one is refused, none; each accepted one adds its own snapshot, and all
    /// of them are one step for [`Command::Undo`]. They have to be changes of the current snapshot.
    pub fn change(
        &self,
        caller: Caller,
        commands: Vec<Command>,
    ) -> Result<Arc<Snapshot>, ProjectError> {
        guarded(|| self.make(caller, commands))
    }

    fn make(&self, caller: Caller, commands: Vec<Command>) -> Result<Arc<Snapshot>, ProjectError> {
        let changes = commands.into_iter().map(Change::read);
        let changes = changes.collect::<Result<Vec<_>, _>>()?;
        let mut owned = self.owned_by(caller)?;
        owned.changeable()?;
        let mut made: Vec<Snapshot> = Vec::new();
        for change in changes {
            let mut next = match change.command {
                Command::Restore { revision } => owned.at(Some(revision))?.successor(),
                _ => {
                    let mut current = made.last().unwrap_or(owned.current());
                    let cleared;
                    if let Command::TakeSolution(solved) = &change.command {
                        let past = owned.history.iter().map(AsRef::as_ref).chain(&made);
                        cleared = solved.instead(&past.collect::<Vec<_>>(), current);
                        current = &cleared;
                    }
                    changed_by(current, &change, caller.threads)
                        .map_err(|error| braggfit_engine::explain(&*current.experiment, error))?
                }
            };
            next.author = caller.author;
            next.origin = Origin::Changed(change.command);
            made.push(next);
        }
        Ok(owned.commit_step(made))
    }

    fn step(&self, caller: Caller, forward: bool) -> Result<Arc<Snapshot>, ProjectError> {
        let mut owned = self.owned_by(caller)?;
        owned.changeable()?;
        let steps = steps::steps(&owned.history);
        let (to, name) = match forward {
            true => (steps.redo, "redo"),
            false => (steps.undo, "undo"),
        };
        let revision =
            to.ok_or_else(|| ProjectError::Refused(format!("there is nothing to {name}")))?;
        let mut next = owned.at(Some(revision))?.successor();
        next.author = caller.author;
        next.origin = match forward {
            true => Origin::Redone { revision },
            false => Origin::Undone { revision },
        };
        Ok(owned.commit(next))
    }
}

fn changed(current: &Snapshot, change: &Change) -> Result<Snapshot, EngineError> {
    changed_by(current, change, 0)
}

fn changed_by(
    current: &Snapshot,
    change: &Change,
    threads: usize,
) -> Result<Snapshot, EngineError> {
    let mut next = current.successor();
    // A list of peaks is no part of the model, so the fit stays with it.
    match &change.command {
        Command::FindPeaks { pattern, search } => {
            peaks::find(&mut next, pattern, search, threads)?;
            return Ok(next);
        }
        Command::EditPeaks { pattern, edit } => {
            peaks::edit(&mut next, pattern, edit, threads)?;
            return Ok(next);
        }
        _ => (next.fit, next.report) = (None, None),
    }
    match &change.command {
        Command::Set { name, value } => {
            if !value.is_finite() {
                return Err(EngineError::Unsupported(format!("{name}: {value}")));
            }
            parameter(&mut next, name)?.value = *value;
        }
        Command::SetState { name, state } => {
            parameter(&mut next, name)?.state = state.clone();
            braggfit_engine::check_ties(&next.params)?;
        }
        Command::Share { name } => {
            let shared = braggfit_engine::shared(&*next.experiment, name)?;
            if shared.is_none() || next.params.remove(name).is_none() {
                return Err(EngineError::Unsupported(format!(
                    "{name} is not a pattern's own value of a shared parameter"
                )));
            }
            braggfit_engine::check_ties(&next.params)?;
        }
        Command::SetWeighting { pattern, weighting } => {
            let setup = &mut member(&mut next, pattern)?.setup;
            if setup.data.sigma.is_some() && !weighting.takes_sigma() {
                return Err(EngineError::Unsupported(
                    "the data carry their own uncertainties".into(),
                ));
            }
            setup.weighting = Some(*weighting);
            braggfit_engine::parameters(&*next.experiment)?;
        }
        Command::SetWeight { pattern, weight } => {
            member(&mut next, pattern)?.weight = *weight;
            braggfit_engine::parameters(&*next.experiment)?;
        }
        Command::SetMaxIterations {
            pattern,
            max_iterations,
        } => {
            if *max_iterations == 0 {
                return Err(EngineError::Unsupported(
                    "a refinement needs at least one iteration".into(),
                ));
            }
            member(&mut next, pattern)?.setup.max_iterations = *max_iterations;
        }
        Command::SetLines { pattern, lines } if *lines == mirror::lines(current, pattern) => {}
        Command::SetLines { pattern, lines } => {
            let positive = |v: f64| v.is_finite() && v > 0.0;
            for line in lines {
                let width = line.width == 0.0 || positive(line.width);
                if !(positive(line.wavelength) && positive(line.weight) && width) {
                    return Err(EngineError::Unsupported(
                        "a line needs a wavelength and a weight above 0 and a width that is not \
                         negative"
                            .into(),
                    ));
                }
            }
            let setup = &mut member(&mut next, pattern)?.setup;
            setup.lines.clone_from(lines);
            Debye::renew(setup)?;
            let own = match &*next.experiment.patterns {
                [_] => "pattern",
                _ => pattern.as_str(),
            };
            for (index, line) in lines.iter().enumerate() {
                if let Some(refined) = next.params.get_mut(&mirror::wavelength(own, index)) {
                    refined.value = line.wavelength;
                }
                if let Some(refined) = next.params.get_mut(&mirror::ratio(own, index)) {
                    refined.value = line.weight / lines[0].weight;
                }
            }
            braggfit_engine::initial_parameters(&*next.experiment)?;
        }
        Command::SetRadiation { pattern, radiation } => {
            if let Radiation::XRay { polarization } = radiation
                && !(0.0..=1.0).contains(polarization)
            {
                return Err(EngineError::Unsupported(format!(
                    "a polarization of {polarization} is not between 0 and 1"
                )));
            }
            member(&mut next, pattern)?.setup.radiation = *radiation;
            braggfit_engine::initial_parameters(&*next.experiment)?;
        }
        Command::SetShape {
            pattern,
            phase,
            shape,
        } => {
            let own = slot(&mut next, pattern, phase.as_deref())?;
            if own.as_ref().map(Form::form) != shape.as_ref().map(Form::form) {
                *own = None;
            }
            let common = Arc::clone(&next.experiment);
            *slot(&mut next, pattern, phase.as_deref())? = shape.clone();
            renew(&mut next, current, &common)?;
            mirror::take(&mut next, current);
        }
        Command::SetAxial { pattern, axial } => {
            if let Some([s, h]) = axial
                && !axial
                    .iter()
                    .flatten()
                    .all(|part| part.is_finite() && *part >= 0.0)
            {
                return Err(EngineError::Unsupported(format!(
                    "axial divergence S/L = {s}, H/L = {h}: both have to be 0 or more"
                )));
            }
            let own = &mut member(&mut next, pattern)?.setup.axial;
            if own.is_some() != axial.is_some() {
                *own = None;
            }
            let common = Arc::clone(&next.experiment);
            member(&mut next, pattern)?.setup.axial = *axial;
            renew(&mut next, current, &common)?;
            mirror::take(&mut next, current);
        }
        Command::SetRadius { pattern, radius_mm } => {
            if let Some(radius) = radius_mm
                && !(radius.is_finite() && *radius > 0.0)
            {
                return Err(EngineError::Unsupported(format!(
                    "a goniometer radius of {radius} mm: it has to be above 0"
                )));
            }
            let common = Arc::clone(&next.experiment);
            member(&mut next, pattern)?.setup.radius_mm = *radius_mm;
            renew(&mut next, current, &common)?;
        }
        Command::SetSampling { pattern, sampling } => {
            let own = member(&mut next, pattern)?;
            if let Sampling::Bins { width } = sampling {
                let unit = axis::Axis::of(&own.setup).unit();
                braggfit_engine::check_bins(&own.setup.data.two_theta, *width, unit)?;
            }
            own.setup.sampling = *sampling;
            braggfit_engine::initial_parameters(&*next.experiment)?;
        }
        Command::SetTerms { pattern, terms } => {
            set_terms(&mut next, current, pattern, terms)?;
        }
        Command::LoadResolution {
            pattern,
            res,
            bank,
            wavelengths,
            ..
        } => {
            let Content::Resolution(text) = &change.content else {
                unreachable!("read before");
            };
            let mut terms = specs(&member(&mut next, pattern)?.setup)?;
            terms.retain(|term| !matches!(term, TermSpec::ResolutionFile { .. }));
            terms.push(TermSpec::ResolutionFile {
                text: text.clone(),
                res: *res,
                bank: *bank,
                wavelengths: *wavelengths,
            });
            set_terms(&mut next, current, pattern, &terms)?;
        }
        Command::TakeCalibration { pattern, refined } => {
            calibration::take(&mut next, current, pattern, *refined)?;
        }
        Command::SetBackground {
            pattern,
            terms,
            parts,
            filter,
            least,
        } => {
            let built = parts.iter().map(BackgroundSpec::build);
            let built = built.collect::<Result<_, _>>()?;
            set_background(
                &mut next,
                current,
                pattern,
                *terms,
                built,
                (*filter, *least),
            )?;
        }
        Command::LoadBackground { pattern, .. } => {
            let Content::Data { data, .. } = &change.content else {
                unreachable!("read before");
            };
            let setup = &member(&mut next, pattern)?.setup;
            let (terms, filter) = (setup.background_terms, setup.background_filter);
            let least = setup.background_least;
            let measured = |part: &Arc<dyn Background>| {
                matches!(part.spec(), Some(BackgroundSpec::Measured { .. }))
            };
            let mut parts = setup.background_parts.clone();
            parts.retain(|part| !measured(part));
            parts.push(Arc::new(Measured::new((**data).clone())?));
            set_background(&mut next, current, pattern, terms, parts, (filter, least))?;
        }
        Command::LoadData {
            pattern,
            time_of_flight: Some(bank),
            ..
        } => {
            let Content::Data { data, .. } = &change.content else {
                unreachable!("read before");
            };
            let bank = TermSpec::TimeOfFlight(bank.clone());
            set_bank(&mut next, pattern, Arc::clone(data), &bank)?;
        }
        Command::LoadEnergies {
            pattern, detector, ..
        } => {
            let Content::Data { data, .. } = &change.content else {
                unreachable!("read before");
            };
            let detector = TermSpec::EnergyDispersive(detector.clone());
            set_bank(&mut next, pattern, Arc::clone(data), &detector)?;
        }
        Command::LoadPairs { pattern, pairs, .. } => {
            let Content::Data {
                data, distances, ..
            } = &change.content
            else {
                unreachable!("read before");
            };
            let told = distances.unwrap_or_default();
            let mut pairs = pairs.clone();
            let from_file = told.qmax.filter(|_| pairs.qmax.is_none());
            pairs.qmax = pairs.qmax.or(from_file);
            let pairs = TermSpec::PairDistribution(pairs);
            set_bank(&mut next, pattern, Arc::clone(data), &pairs)?;
            let own = match &next.experiment.patterns[..] {
                [_] => "pattern",
                _ => pattern,
            };
            let mut stated = Vec::from_iter(from_file.map(|qmax| ("Qmax", qmax)));
            for (name, value) in told.falls() {
                parameter(&mut next, &format!("{own}/{name}"))?.value = value;
                stated.push((name, value));
            }
            let stated = stated.into_iter();
            next.notes = stated
                .map(|(what, value)| create::cut(what, value))
                .collect();
        }
        Command::LoadIntensityList {
            pattern,
            list,
            wavelength,
            ..
        } => {
            let Content::List(file) = &change.content else {
                unreachable!("read before");
            };
            let setup = &member(&mut next, pattern)?.setup;
            let own = (!is_of_bank(setup)).then(|| setup.lines[0].wavelength);
            let wavelength = wavelength.or(file.wavelength).or(own).ok_or_else(|| {
                EngineError::Unsupported(
                    "neither the file nor the pattern has the wavelength: give it with the list"
                        .into(),
                )
            })?;
            let (list, data) = list.take(file, &setup.phases)?;
            let (radiation, absorption) = ListFile::conditions(file, setup.radiation)?;
            let setup = &mut member(&mut next, pattern)?.setup;
            setup.radiation = radiation;
            if let Some(absorption) = absorption {
                (setup.terms)
                    .retain(|term| !matches!(term.spec(), Some(TermSpec::Capillary { .. })));
                setup.terms.push(absorption.build(&setup.phases)?);
            }
            let list = TermSpec::Intensities(list);
            set_bank(&mut next, pattern, Arc::new(data), &list)?;
            member(&mut next, pattern)?.setup.lines = vec![Line::sharp(wavelength)];
            braggfit_engine::initial_parameters(&*next.experiment)?;
        }
        Command::LoadData { pattern, .. } => {
            let Content::Data { data, holds, .. } = &change.content else {
                unreachable!("read before");
            };
            let setup = &member(&mut next, pattern)?.setup;
            if IntensityList::of(setup).is_some() {
                return Err(EngineError::Unsupported(
                    "this pattern is a list of intensities, whose place only another list or the \
                     data of a detector bank can take"
                        .into(),
                ));
            }
            if let Some(reason) = holds.misplaced(Axis::of(setup)) {
                return Err(EngineError::Unsupported(reason.into()));
            }
            let no_angles = data.two_theta.last().is_some_and(|last| *last > 180.0);
            if no_angles && !is_of_bank(setup) {
                return Err(EngineError::Unsupported(
                    "these are times of flight, not angles: load them together with \
                     their detector bank"
                        .into(),
                ));
            }
            next.observe(
                pattern,
                Arc::clone(data),
                current.excluded(pattern).to_vec(),
            )?;
            braggfit_engine::initial_parameters(&*next.experiment)?;
        }
        Command::SetExcluded { pattern, regions } => {
            let all = Arc::clone(cut::known(
                current.cuts.all(&current.experiment, pattern),
                pattern,
            )?);
            next.observe(pattern, all, regions.clone())?;
            braggfit_engine::initial_parameters(&*next.experiment)?;
        }
        Command::AddPhase { name, .. } => {
            let Content::Phase(read) = &change.content else {
                unreachable!("read before");
            };
            for member in &mut Arc::make_mut(&mut next.experiment).patterns {
                let phases = &mut member.setup.phases;
                if phases.iter().any(|other| other.name == *name) {
                    return Err(EngineError::Unsupported(format!(
                        "there is a phase named {name}"
                    )));
                }
                let mut phase = read.phase.clone();
                if member.setup.radiation != Radiation::Neutron {
                    phase.magnetic = None;
                }
                phases.push(phase);
            }
            let bodies = &mut Arc::make_mut(&mut next.experiment).bodies;
            bodies.extend_from_slice(&read.bodies);
            for (name, param) in started(&next.experiment)? {
                next.params.entry(name).or_insert(param);
            }
            for (name, formula) in &read.ties {
                parameter(&mut next, name)?.state = State::Tied(formula.clone());
            }
            braggfit_engine::check_ties(&next.params)?;
            next.params =
                braggfit_engine::estimated_scales(&*next.experiment, &next.params, |name| {
                    current.params.contains_key(name)
                })?;
            if !read.restraints.is_empty() {
                let experiment = Arc::make_mut(&mut next.experiment);
                experiment.restraints.extend_from_slice(&read.restraints);
            }
            let before = moments::without_form_factors(&current.experiment);
            let mut notes = read.notes.clone();
            let without = moments::without_form_factors(&next.experiment);
            notes.extend(without.into_iter().filter(|one| !before.contains(one)));
            next.notes = notes.into();
        }
        Command::AddCell(add) => add.apply(&mut next, current)?,
        Command::ChangeAxes(change) => change.apply(&mut next, current)?,
        Command::LowerSymmetry(change) => change.apply(&mut next, current)?,
        Command::StackLayers(change) => change.apply(&mut next, current)?,
        Command::SetSymmetry { phase, operations } => {
            let mut found = false;
            for member in &mut Arc::make_mut(&mut next.experiment).patterns {
                let setup = &mut member.setup;
                let Ok(own) = phase_mut(setup, phase) else {
                    continue;
                };
                own.set_symmetry(operations)?;
                found = true;
                // They hold what the old group allows.
                let terms = specs(setup)?.into_iter();
                let terms = terms.map(|spec| spec.build(&setup.phases));
                setup.terms = terms.collect::<Result<_, _>>()?;
            }
            if !found {
                return Err(EngineError::Unsupported(format!(
                    "no phase is named {phase}"
                )));
            }
            let common = Arc::clone(&next.experiment);
            renew(&mut next, current, &common)?;
        }
        Command::SetIntensities {
            pattern,
            phase,
            intensities,
        } => set_intensities(&mut next, current, pattern, phase, intensities.clone())?,
        Command::LoadIntensities {
            pattern,
            phase,
            amount,
            ..
        } => {
            let Content::Listed(reflections) = &change.content else {
                unreachable!("read before");
            };
            let listing = Listing {
                amount: *amount,
                reflections: reflections.clone(),
            };
            set_intensities(&mut next, current, pattern, phase, Some(listing))?;
        }
        Command::SetFormFactors {
            pattern,
            phase,
            form_factors,
        } => {
            let setup = &mut member(&mut next, pattern)?.setup;
            if setup.radiation == Radiation::Neutron {
                let reason = format!("{phase}: form factors are for X-rays and electrons");
                return Err(EngineError::Unsupported(reason));
            }
            phase_mut(setup, phase)?
                .form_factors
                .clone_from(form_factors);
            let common = Arc::clone(&next.experiment);
            renew(&mut next, current, &common)?;
        }
        Command::SetFaults { phase, faults } => {
            set_faults(&mut next, current, phase, faults.as_ref())?;
        }
        Command::SetShells { phase, shells } => set_shells(&mut next, current, phase, shells)?,
        Command::SetScatteringLengths {
            pattern,
            phase,
            lengths,
        } => {
            let setup = &mut member(&mut next, pattern)?.setup;
            if setup.radiation != Radiation::Neutron {
                let reason = format!("{phase}: scattering lengths are for neutrons");
                return Err(EngineError::Unsupported(reason));
            }
            phase_mut(setup, phase)?.lengths.clone_from(lengths);
            let common = Arc::clone(&next.experiment);
            renew(&mut next, current, &common)?;
        }
        Command::SetMagnetic { phase, magnetic } => {
            set_magnetic(&mut next, current, phase, magnetic.as_ref())?;
        }
        Command::SetModulated { phase, modulated } => {
            set_modulated(&mut next, current, phase, modulated.as_ref())?;
        }
        Command::SetAnomalous {
            pattern,
            phase,
            anomalous,
        } => {
            let setup = &mut member(&mut next, pattern)?.setup;
            if !setup.radiation.is_x_ray() {
                let reason = format!("{phase}: f′ and f″ are for X-rays");
                return Err(EngineError::Unsupported(reason));
            }
            phase_mut(setup, phase)?.anomalous.clone_from(anomalous);
            braggfit_engine::initial_parameters(&*next.experiment)?;
        }
        Command::SetOwnWidths {
            pattern,
            phase,
            own_widths,
        } => {
            let common = Arc::clone(&next.experiment);
            let setup = &mut member(&mut next, pattern)?.setup;
            phase_mut(setup, phase)?.own_widths = *own_widths;
            renew(&mut next, current, &common)?;
        }
        Command::SetLeBail {
            pattern,
            phase,
            lebail,
        } => {
            let setup = &mut member(&mut next, pattern)?.setup;
            phase_mut(setup, phase)?.lebail = *lebail;
            braggfit_engine::initial_parameters(&*next.experiment)?;
        }
        Command::SetExtraction {
            pattern,
            phase,
            extraction,
        } => {
            let setup = &mut member(&mut next, pattern)?.setup;
            phase_mut(setup, phase)?.extraction.clone_from(extraction);
            braggfit_engine::initial_parameters(&*next.experiment)?;
        }
        Command::SetParticles {
            pattern,
            particle_um,
        } => set_particles(&mut member(&mut next, pattern)?.setup, particle_um)?,
        Command::SetRestraints(restraints) => {
            Arc::make_mut(&mut next.experiment)
                .restraints
                .clone_from(restraints);
        }
        Command::SetRestraintsByChi2(by_chi2) => {
            Arc::make_mut(&mut next.experiment).restraints_by_chi2 = *by_chi2;
        }
        Command::SetBodies(bodies) => {
            set_bodies(&mut next, current, bodies)?;
        }
        Command::TakeSolution(solved) => take_solution(&mut next, current, solved)?,
        other => {
            return Err(EngineError::Unsupported(format!(
                "{other:?} is not a change of the current snapshot"
            )));
        }
    }
    let placed = braggfit_engine::placed(&*next.experiment, &next.params)?;
    if !placed.is_empty() {
        if let Command::Set { name, .. } = &change.command
            && let Some(body) = placed.get(name)
        {
            return Err(EngineError::Unsupported(format!(
                "{name} is what rigid body {body} makes it"
            )));
        }
        let mut now = braggfit_engine::resolve(&*next.experiment, &next.params)?;
        for name in placed.keys() {
            next.params.extend(now.remove_entry(name));
        }
    }
    // Any change can take away what a restraint is about.
    braggfit_engine::restrained(&*next.experiment, &next.params)?;
    mirror::settle(&mut next);
    peaks::follow(&mut next, current);
    Ok(next)
}

fn set_bodies(next: &mut Snapshot, current: &Snapshot, bodies: &[Body]) -> Result<(), EngineError> {
    let mut common = (*next.experiment).clone();
    let wanted: Vec<_> = bodies.iter().map(Form::form).collect();
    common.bodies.retain(|body| wanted.contains(&body.form()));
    Arc::make_mut(&mut next.experiment).bodies = bodies.to_vec();
    renew(next, current, &common)?;
    mirror::take(next, current);
    Ok(())
}

fn take_solution(
    next: &mut Snapshot,
    current: &Snapshot,
    solved: &Solved,
) -> Result<(), EngineError> {
    if let Some(bodies) = &solved.bodies {
        set_bodies(next, current, bodies)?;
    }
    let placed = braggfit_engine::placed(&*next.experiment, &next.params)?;
    for (name, value) in &solved.values {
        let refuse = |reason: String| Err(EngineError::Unsupported(format!("{name} {reason}")));
        if !value.is_finite() {
            return refuse(format!("cannot be {value}"));
        }
        if let Some(body) = placed.get(name) {
            return refuse(format!("is what rigid body {body} makes it"));
        }
        let param = parameter(next, name)?;
        if let State::Tied(formula) = &param.state {
            return refuse(format!("is tied to {formula}"));
        }
        param.value = *value;
    }
    let restraints = solved.join(next)?;
    if restraints != next.experiment.restraints {
        Arc::make_mut(&mut next.experiment).restraints = restraints;
    }
    if next.has_data() {
        for phase in solved.phases() {
            rescale(next, phase, &solved.values)?;
        }
    }
    Ok(())
}

/// The scale of a phase in every pattern, by linear least squares with everything else as it is. The
/// one there was belongs to where the atoms were, and a refinement that starts far off can lose the
/// shape of the peaks before it has found the scale. Those that are `given` stay.
fn rescale(
    next: &mut Snapshot,
    phase: &str,
    given: &BTreeMap<String, f64>,
) -> Result<(), EngineError> {
    let experiment = Arc::clone(&next.experiment);
    for (i, member) in experiment.patterns.iter().enumerate() {
        // Ratios are the same at every scale.
        if IntensityList::of(&member.setup).is_some_and(|list| list.flipping.is_some()) {
            continue;
        }
        let name = match experiment.patterns.len() {
            1 => format!("{phase}/scale"),
            _ => format!("{}/{phase}/scale", member.name),
        };
        let Some(own) = next.params.get(&name).cloned() else {
            continue;
        };
        if matches!(own.state, State::Tied(_)) || given.contains_key(&name) {
            continue;
        }
        // Those of further domains keep their ratio to it.
        let start = name.trim_end_matches("scale");
        let domains = (next.params.iter()).filter(|(other, param)| {
            **other != name
                && own.value > 0.0
                && !matches!(param.state, State::Tied(_))
                && other.strip_prefix(start).is_some_and(is_scale)
        });
        let ratios: Vec<(String, f64)> = domains
            .map(|(other, param)| (other.clone(), param.value / own.value))
            .collect();
        let set = |next: &mut Snapshot, value: f64| {
            parameter(next, &name)?.value = value;
            for (other, ratio) in &ratios {
                parameter(next, other)?.value = ratio * value;
            }
            Ok::<_, EngineError>(())
        };
        let mut with = |value| {
            set(next, value)?;
            let mut all = braggfit_engine::calculate_all(&*experiment, &next.params)?;
            Ok::<_, EngineError>(all.swap_remove(i).calculated)
        };
        let (whole, rest) = (with(1.0)?, with(0.0)?);
        let sigma = member.setup.sigma();
        let (mut both, mut square) = (0.0, 0.0);
        for (k, (whole, rest)) in whole.iter().zip(&rest).enumerate() {
            let weight = sigma.as_ref().map_or(1.0, |s| 1.0 / (s[k] * s[k]));
            both += weight * (whole - rest) * (member.setup.data.intensity[k] - rest);
            square += weight * (whole - rest).powi(2);
        }
        let best = both / square;
        let found = best.is_finite() && best > 0.0;
        set(next, if found { best } else { own.value })?;
    }
    Ok(())
}

/// The snapshot with the values of a fit that started from it.
fn refined(from: &Snapshot, method: Method, outcome: &Outcome) -> Snapshot {
    let mut next = from.successor();
    let report = Report::from(outcome);
    next.report = Some(Arc::new((method, report.clone())));
    next.origin = Origin::Refined { method, report };
    next.params.clone_from(&outcome.params);
    next.fit = Some(Arc::new(Fit {
        deviance: outcome.deviance,
        restraints: outcome.restraints.clone(),
        covariance: outcome.covariance.clone(),
        extracted: bragg::extracted(&from.experiment, outcome),
        overlapped: bragg::overlapped(&from.experiment, outcome),
    }));
    let members = &mut Arc::make_mut(&mut next.experiment).patterns;
    for member in members {
        // One that the fit left out has none.
        let mut fitted = outcome.patterns.iter();
        if let Some(fitted) = fitted.find(|fitted| fitted.name == member.name) {
            member.setup.phases.clone_from(&fitted.phases);
        }
    }
    mirror::settle(&mut next);
    next
}

fn parameter<'a>(snapshot: &'a mut Snapshot, name: &str) -> Result<&'a mut Param, EngineError> {
    if !snapshot.params.contains_key(name) {
        let shared = braggfit_engine::shared(&*snapshot.experiment, name)?;
        let value = shared.and_then(|shared| Some(snapshot.params.get(&shared)?.value));
        let value = value.ok_or_else(|| EngineError::UnknownParameter(name.to_owned()))?;
        let state = State::Fixed;
        (snapshot.params).insert(name.to_owned(), Param { value, state });
    }
    Ok(snapshot.params.get_mut(name).expect("inserted above"))
}

/// The engine refuses an experiment without patterns, a project may start with one.
fn initial(experiment: &Experiment) -> Result<Params, EngineError> {
    match experiment.patterns.is_empty() {
        true => Ok(Params::new()),
        false => braggfit_engine::initial_parameters(experiment),
    }
}

/// [`initial`] without a look at the data: for the names.
fn parameters(experiment: &Experiment) -> Result<Params, EngineError> {
    match experiment.patterns.is_empty() {
        true => Ok(Params::new()),
        false => braggfit_engine::parameters(experiment),
    }
}

/// Gives `next` the parameters of its experiment. Those that `common`, what it shares with
/// `current`, has too stay as they are; the others start anew.
fn renew(next: &mut Snapshot, current: &Snapshot, common: &Experiment) -> Result<(), EngineError> {
    let others = braggfit_engine::parameters(common)?;
    let wanted = braggfit_engine::initial_parameters(&*next.experiment)?;
    let before = braggfit_engine::parameters(&*current.experiment)?;
    let mut gone = Vec::new();
    for name in next.params.keys() {
        let shared = braggfit_engine::shared(&*current.experiment, name)?;
        let name_in_all = shared.as_ref().unwrap_or(name);
        let stays = others.contains_key(name_in_all) && wanted.contains_key(name_in_all);
        if before.contains_key(name_in_all) && !stays {
            gone.push(name.clone());
        }
    }
    for name in gone {
        next.params.remove(&name);
    }
    for (name, param) in wanted {
        next.params.entry(name).or_insert(param);
    }
    braggfit_engine::check_ties(&next.params)
}

fn specs(setup: &Setup) -> Result<Vec<TermSpec>, EngineError> {
    let specs = setup.terms.iter().map(|term| {
        let spec = term.spec();
        spec.ok_or_else(|| EngineError::Unsupported(format!("{term:?} cannot be written down")))
    });
    specs.collect()
}

fn set_terms(
    next: &mut Snapshot,
    current: &Snapshot,
    pattern: &str,
    terms: &[TermSpec],
) -> Result<(), EngineError> {
    let setup = &mut member(next, pattern)?.setup;
    let own = specs(setup)?;
    let [has, wants] = [&own[..], terms].map(|terms| terms.iter().find_map(kind_of_data));
    if has != wants {
        return Err(EngineError::Unsupported(match (has, wants) {
            (None, Some(TIMES)) => "the data of this pattern are angles: load the times of flight \
                                    together with their detector bank"
                .into(),
            (kind, other) => format!(
                "{} comes and goes with its data: load them together",
                kind.or(other).unwrap_or_default()
            ),
        }));
    }
    let wanted = terms.iter().map(|spec| spec.build(&setup.phases));
    let wanted = wanted.collect::<Result<Vec<_>, _>>()?;
    let bank = |terms: &[TermSpec]| {
        terms
            .iter()
            .find(|spec| kind_of_data(spec).is_some())
            .cloned()
    };
    let banks = bank(&own).zip(bank(terms));
    // Such a term has the rise and the fall of the pulse.
    let has_pulse = |spec: &TermSpec| match spec {
        TermSpec::Single { of_axis, .. } => *of_axis,
        TermSpec::ResolutionFile { res, .. } => braggfit_engine::is_of_times(*res),
        _ => false,
    };
    let pulse = |spec: &TermSpec| match spec {
        TermSpec::TimeOfFlight(bank) => Some(bank.pulse),
        _ => None,
    };
    let is_same_pulse = (banks.as_ref()).is_none_or(|(own, wanted)| pulse(own) == pulse(wanted));
    let forms: Vec<_> = terms.iter().map(Form::form).collect();
    let stays = |spec: &TermSpec| {
        let is_of_bank = kind_of_data(spec).is_some();
        !is_of_bank && forms.contains(&spec.form()) && (is_same_pulse || !has_pulse(spec))
    };
    setup
        .terms
        .retain(|term| term.spec().is_some_and(|spec| stays(&spec)));
    let bank = banks.map(|(own, wanted)| common_to(&own, &wanted).build(&setup.phases));
    let bank = bank.transpose()?;
    setup.terms.extend(bank);
    let common = Arc::clone(&next.experiment);
    let setup = &mut member(next, pattern)?.setup;
    setup.terms = wanted;
    if is_of_bank(setup) {
        Debye::renew(setup)?;
    }
    renew(next, current, &common)?;
    mirror::take(next, current);
    Ok(())
}

const TIMES: &str = "a bank of times of flight";

/// What the term says the data are, where they are no angles. Their values never tell.
fn kind_of_data(term: &TermSpec) -> Option<&'static str> {
    match term {
        TermSpec::TimeOfFlight(_) => Some(TIMES),
        TermSpec::EnergyDispersive(_) => Some("a detector of energies"),
        TermSpec::Intensities(_) => Some("a list of intensities"),
        TermSpec::PairDistribution(_) => Some("G(r)"),
        _ => None,
    }
}

fn common_curve(curves: Option<(SpectrumCurve, SpectrumCurve)>) -> Option<SpectrumCurve> {
    let (curve, own) = curves.filter(|(curve, own)| curve.range == own.range)?;
    let terms = curve.terms.min(own.terms);
    Some(SpectrumCurve { terms, ..curve })
}

/// `wanted` with those of its parameters alone that mean the same in `own`, of the same [`kind_of_data`].
fn common_to(own: &TermSpec, wanted: &TermSpec) -> TermSpec {
    let mut common = wanted.clone();
    let (mut form, own) = (wanted.form(), own.form());
    match (&mut common, &mut form, own) {
        (
            TermSpec::TimeOfFlight(common),
            TermSpec::TimeOfFlight(wanted),
            TermSpec::TimeOfFlight(own),
        ) => {
            if wanted.pulse != own.pulse {
                common.pulse = PulseShape::Symmetric;
            }
            if wanted.absorption != own.absorption {
                common.absorption = None;
            }
            let alike = wanted.spectrum == own.spectrum;
            common.curve = common_curve(common.curve.zip(own.curve).filter(|_| alike));
        }
        (
            TermSpec::EnergyDispersive(common),
            TermSpec::EnergyDispersive(wanted),
            TermSpec::EnergyDispersive(own),
        ) => {
            if wanted.absorption != own.absorption {
                common.absorption = None;
            }
            let alike = wanted.spectrum == own.spectrum;
            common.curve = common_curve(common.curve.zip(own.curve).filter(|_| alike));
        }
        (
            TermSpec::PairDistribution(common),
            TermSpec::PairDistribution(wanted),
            TermSpec::PairDistribution(own),
        ) => {
            let has = |phase| own.spheres.iter().any(|sphere| sphere.phase == phase);
            common.spheres.retain(|sphere| has(sphere.phase));
            let has = |phase| own.sheets.iter().any(|sheet| sheet.phase == phase);
            common.sheets.retain(|sheet| has(sheet.phase));
            let is_narrowed = |of: &PairDistribution, phase| {
                of.within > 0.0 || of.molecules.iter().any(|own| own.phase == phase)
            };
            let has_one_law = wanted.exponential == own.exponential;
            common.molecules.extend(own.molecules.iter().cloned());
            (common.molecules).retain(|molecule| {
                let phase = molecule.phase;
                has_one_law && is_narrowed(wanted, phase) && is_narrowed(&own, phase)
            });
            if !has_one_law || own.within == 0.0 {
                common.within = 0.0;
            }
        }
        _ => {}
    }
    common
}

/// Whether the lines of the pattern are no wavelengths.
fn is_of_bank(setup: &Setup) -> bool {
    matches!(Axis::of(setup), Axis::Time | Axis::Energy | Axis::Distance)
}

/// The parameters of an experiment as they start, for what is new in it.
fn started(experiment: &Experiment) -> Result<Params, EngineError> {
    let start = braggfit_engine::initial_parameters(experiment)?;
    Ok(with_free_scales(experiment, start))
}

/// The scale of a structure is free from the start, as in a new project: the number it starts with means
/// nothing.
fn with_free_scales(experiment: &Experiment, mut params: Params) -> Params {
    let alone = experiment.patterns.len() == 1;
    for member in &experiment.patterns {
        let phases = member.setup.phases.iter();
        for phase in phases.filter(|phase| !phase.lebail) {
            let start = match alone {
                true => format!("{}/", phase.name),
                false => format!("{}/{}/", member.name, phase.name),
            };
            let scales = (params.iter_mut())
                .filter(|(name, _)| name.strip_prefix(&start).is_some_and(is_scale));
            for (_, scale) in scales {
                scale.state = State::Free {
                    min: None,
                    max: None,
                };
            }
        }
    }
    params
}

/// `bank` says what the data are: that of a time of flight, of energies, of a list or of G(r).
fn set_bank(
    next: &mut Snapshot,
    pattern: &str,
    data: Arc<Pattern>,
    bank: &TermSpec,
) -> Result<(), EngineError> {
    let setup = &mut member(next, pattern)?.setup;
    let stays_in_times =
        TimeOfFlight::of(setup).is_some() && matches!(bank, TermSpec::TimeOfFlight(_));
    // The rules of a peak shape go by d or by E, and none goes with a pulse of its own.
    let stays_on_axis = match bank {
        TermSpec::EnergyDispersive(_) => EnergyDispersive::of(setup).is_some(),
        _ => stays_in_times,
    };
    let keeps_shape = stays_on_axis
        && !matches!(bank, TermSpec::TimeOfFlight(bank) if bank.pulse != PulseShape::Symmetric);
    let before = std::mem::take(&mut setup.terms);
    setup.radiation = match (bank, setup.radiation) {
        (TermSpec::Intensities(_) | TermSpec::PairDistribution(_), own) => own,
        (TermSpec::TimeOfFlight(_), _) => Radiation::Neutron,
        (_, own) if own.is_x_ray() => own,
        _ => Radiation::XRay { polarization: 1.0 },
    };
    setup.lines = vec![Line::sharp(1.0)];
    (setup.axial, setup.radius_mm) = (None, None);
    setup.shape = setup.shape.take().filter(|_| keeps_shape);
    setup.sampling = Sampling::Point;
    setup.background_parts.clear();
    (setup.background_filter, setup.background_least) = (None, None);
    let is_list = matches!(bank, TermSpec::Intensities(_));
    let has_peaks = !is_list && !matches!(bank, TermSpec::PairDistribution(_));
    if !has_peaks {
        setup.background_terms = 0;
    }
    // What is only for a list, or for anything but a list.
    let goes = |own: &Weighting| match is_list {
        true => !own.suits_list(),
        false => own.is_of_list(),
    };
    setup.weighting = setup.weighting.filter(|own| !goes(own));
    if matches!(bank, TermSpec::PairDistribution(_)) {
        // The weights of counts mean nothing here, which leaves one choice without esds.
        let own = data.sigma.is_none().then_some(Weighting::Unit);
        setup.weighting = own.or(setup.weighting.filter(|own| !own.follows()));
    }
    for phase in &mut setup.phases {
        phase.shape = phase.shape.take().filter(|_| keeps_shape);
        phase.own_widths &= stays_on_axis;
        phase.lebail = phase.lebail && has_peaks;
        phase.extraction.region = phase.extraction.region.filter(|_| stays_in_times);
        if !has_peaks {
            phase.extraction = Extraction::default();
        }
        phase.particle_um = phase.particle_um.filter(|_| has_peaks);
    }
    setup.terms.push(bank.build(&setup.phases)?);
    next.observe(pattern, data, Vec::new())?;
    let mut wanted = braggfit_engine::initial_parameters(&*next.experiment)?;
    // Whether a term goes with a bank is for the engine to say.
    for term in before {
        if matches!(
            term.spec(),
            Some(
                TermSpec::TimeOfFlight(_)
                    | TermSpec::EnergyDispersive(_)
                    | TermSpec::Intensities(_)
                    | TermSpec::PairDistribution(_)
            )
        ) {
            continue;
        }
        member(next, pattern)?.setup.terms.push(term);
        match braggfit_engine::initial_parameters(&*next.experiment) {
            Ok(params) => wanted = params,
            Err(_) => drop(member(next, pattern)?.setup.terms.pop()),
        }
    }
    let alone = next.experiment.patterns.len() == 1;
    let own = if alone { "pattern" } else { pattern };
    let experiment = &*next.experiment;
    let stays = |name: &String| -> Result<bool, EngineError> {
        if let Some(shared) = braggfit_engine::shared(experiment, name)? {
            return Ok(wanted.contains_key(&shared));
        }
        let anew = name.split('/').next() == Some(own)
            || (alone && name.rsplit('/').next().is_some_and(is_scale));
        Ok(wanted.contains_key(name) && !anew)
    };
    let mut params = Params::new();
    for (name, param) in &next.params {
        if stays(name)? {
            params.insert(name.clone(), param.clone());
        }
    }
    for (name, param) in with_free_scales(experiment, wanted) {
        params.entry(name).or_insert(param);
    }
    next.params = params;
    braggfit_engine::check_ties(&next.params)
}

fn set_magnetic(
    next: &mut Snapshot,
    current: &Snapshot,
    name: &str,
    magnetic: Option<&Magnetic>,
) -> Result<(), EngineError> {
    let refuse = |reason: String| Err(EngineError::Unsupported(reason));
    let alone = magnetic.is_some_and(|magnetic| !magnetic.nuclear);
    // Extracted satellites go into X-ray patterns when no neutrons share the phase.
    let bare = magnetic.is_none_or(|magnetic| !magnetic.has_moments());
    let mut members = next.experiment.patterns.iter();
    let shared = members.any(|member| {
        member.setup.radiation == Radiation::Neutron
            && member.setup.phases.iter().any(|own| own.name == name)
    });
    let takes = |setup: &Setup, phase: &Phase| {
        setup.radiation == Radiation::Neutron || (!shared && bare && phase.lebail)
    };
    let (mut known, mut found, mut without) = (false, false, None);
    for member in &mut Arc::make_mut(&mut next.experiment).patterns {
        let Some(phase) = member.setup.phases.iter().find(|own| own.name == name) else {
            continue;
        };
        known = true;
        let taken = takes(&member.setup, phase);
        let phase = phase_mut(&mut member.setup, name)?;
        // What is not as it was is no part of what the two experiments share.
        phase.magnetic = phase.magnetic.take().filter(|own| Some(own) == magnetic);
        if taken {
            found = true;
        } else {
            without.get_or_insert_with(|| member.name.clone());
        }
    }
    if !known {
        return refuse(format!("no phase is named {name}"));
    }
    if !found {
        return refuse(format!(
            "{name}: a magnetic structure is for neutrons alone, but without moments in \
             a phase whose intensities are extracted"
        ));
    }
    if let Some(without) = without.filter(|_| alone) {
        return refuse(format!(
            "{name}: magnetic reflections alone are for neutrons, and {without} has others"
        ));
    }
    let common = Arc::clone(&next.experiment);
    for member in &mut Arc::make_mut(&mut next.experiment).patterns {
        let setup = &mut member.setup;
        let own = setup.phases.iter().find(|own| own.name == name);
        if !own.is_some_and(|own| takes(setup, own)) {
            continue;
        }
        if let Ok(phase) = phase_mut(setup, name) {
            phase.magnetic = magnetic.cloned();
            // One can be about the magnetic lines.
            let terms = specs(setup)?.into_iter();
            let terms = terms.map(|spec| spec.build(&setup.phases));
            setup.terms = terms.collect::<Result<_, _>>()?;
        }
    }
    renew(next, current, &common)?;
    if let Some(magnetic) = magnetic {
        let before = phases_named(current, name).find_map(|own| own.magnetic.as_ref());
        let before = before.map(magnetic_densities).unwrap_or_default();
        keep_densities(next, current, name, magnetic_densities(magnetic), before);
        keep_states(next, current);
    }
    Ok(())
}

/// Of all patterns.
fn phases_named<'a>(snapshot: &'a Snapshot, name: &'a str) -> impl Iterator<Item = &'a Phase> {
    let phases = (snapshot.experiment.patterns.iter()).flat_map(|member| &member.setup.phases);
    phases.filter(move |own| own.name == name)
}

/// Of each atom with a moment its name in the parameters and what its density is made of.
type MomentDensities<'a> = Vec<(String, &'a MagneticCurve, &'a [Multipole])>;

fn magnetic_densities(magnetic: &Magnetic) -> MomentDensities<'_> {
    match &magnetic.moments {
        Moments::Atoms(atoms) => (atoms.iter())
            .map(|own| (own.name.clone(), &own.form_factor.curve, &*own.multipoles))
            .collect(),
        Moments::Modes(sites) => (sites.iter())
            .map(|own| (own.name.clone(), &own.form_factor.curve, &*own.multipoles))
            .collect(),
    }
}

fn modulated_densities(modulated: &Modulated) -> MomentDensities<'_> {
    (modulated.atoms.iter())
        .filter_map(|atom| Some((atom.site.replace('/', "_"), atom.moment.as_ref()?)))
        .map(|(name, own)| (name, &own.form_factor.curve, &*own.multipoles))
        .collect()
}

/// The coefficients and exponents of densities that stay are not in the structure itself.
fn keep_densities(
    next: &mut Snapshot,
    current: &Snapshot,
    phase: &str,
    now: MomentDensities<'_>,
    before: MomentDensities<'_>,
) {
    for (name, curve, multipoles) in now {
        let Some((_, old, known)) = before.iter().find(|own| own.0 == name) else {
            continue;
        };
        let mut kept = Vec::new();
        if curve == *old {
            kept.extend(["zeta".to_owned(), "orbital_".to_owned()]);
        }
        for own in multipoles {
            let (kind, l) = match own {
                Multipole::Integral(term) => ("multipole", term.order),
                Multipole::Isotropic { isotropic } => ("isotropic", isotropic.order),
                Multipole::Slater { slater } => ("multipole", slater.order),
            };
            let same = |other: &&Multipole| match (own, other) {
                (Multipole::Slater { slater: a }, Multipole::Slater { slater: b }) => {
                    (a.order, a.power) == (b.order, b.power)
                }
                (own, other) => own == *other,
            };
            if known.iter().any(|other| same(&other)) {
                kept.push(format!("{kind}_{l}"));
            }
            if known.contains(own) {
                kept.push(format!("multipole_zeta_{l}"));
            }
        }
        for (param, was) in &current.params {
            let own = param.strip_prefix(phase).and_then(|rest| {
                let rest = rest.strip_prefix('/')?;
                rest.strip_prefix(&*name)?.strip_prefix('/')
            });
            if own.is_some_and(|own| kept.iter().any(|kept| own.starts_with(&**kept)))
                && let Some(param) = next.params.get_mut(param)
            {
                param.value = was.value;
            }
        }
    }
}

fn set_modulated(
    next: &mut Snapshot,
    current: &Snapshot,
    name: &str,
    modulated: Option<&Modulated>,
) -> Result<(), EngineError> {
    let mut known = false;
    for member in &mut Arc::make_mut(&mut next.experiment).patterns {
        if let Ok(phase) = phase_mut(&mut member.setup, name) {
            known = true;
            // As in `set_magnetic`.
            phase.modulated = phase.modulated.take().filter(|own| Some(own) == modulated);
        }
    }
    if !known {
        let reason = format!("no phase is named {name}");
        return Err(EngineError::Unsupported(reason));
    }
    let common = Arc::clone(&next.experiment);
    for member in &mut Arc::make_mut(&mut next.experiment).patterns {
        if let Ok(phase) = phase_mut(&mut member.setup, name) {
            phase.modulated = modulated.cloned();
        }
    }
    renew(next, current, &common)?;
    if let Some(modulated) = modulated {
        let before = phases_named(current, name).find_map(|own| own.modulated.as_ref());
        let before = before.map(modulated_densities).unwrap_or_default();
        keep_densities(next, current, name, modulated_densities(modulated), before);
        keep_states(next, current);
    }
    Ok(())
}

fn set_faults(
    next: &mut Snapshot,
    current: &Snapshot,
    name: &str,
    faults: Option<&Stacked>,
) -> Result<(), EngineError> {
    let mut known = false;
    for member in &mut Arc::make_mut(&mut next.experiment).patterns {
        if let Ok(phase) = phase_mut(&mut member.setup, name) {
            known = true;
            phase.faults = None;
        }
    }
    if !known {
        let reason = format!("no phase is named {name}");
        return Err(EngineError::Unsupported(reason));
    }
    let common = Arc::clone(&next.experiment);
    for member in &mut Arc::make_mut(&mut next.experiment).patterns {
        if let Ok(phase) = phase_mut(&mut member.setup, name) {
            phase.faults = faults.cloned();
        }
    }
    renew(next, current, &common)?;
    keep_states(next, current);
    Ok(())
}

fn set_shells(
    next: &mut Snapshot,
    current: &Snapshot,
    name: &str,
    shells: &BTreeMap<String, Cloud>,
) -> Result<(), EngineError> {
    let mut known = false;
    for member in &mut Arc::make_mut(&mut next.experiment).patterns {
        if let Ok(phase) = phase_mut(&mut member.setup, name) {
            known = true;
            // As in `set_magnetic`.
            (phase.shells).retain(|label, own| shells.get(label) == Some(own));
        }
    }
    if !known {
        let reason = format!("no phase is named {name}");
        return Err(EngineError::Unsupported(reason));
    }
    let common = Arc::clone(&next.experiment);
    for member in &mut Arc::make_mut(&mut next.experiment).patterns {
        if let Ok(phase) = phase_mut(&mut member.setup, name) {
            phase.shells.clone_from(shells);
        }
    }
    renew(next, current, &common)?;
    keep_states(next, current);
    Ok(())
}

/// What started anew under the same name is refined or tied again as it was, where that is allowed.
fn keep_states(next: &mut Snapshot, current: &Snapshot) {
    for (name, was) in &current.params {
        let Some(param) = next.params.get_mut(name) else {
            continue;
        };
        let value = param.value;
        match was.state {
            State::Free { min, max }
                if min.is_none_or(|min| min <= value) && max.is_none_or(|max| value <= max) =>
            {
                param.state = was.state.clone();
            }
            State::Tied(_) => {
                let anew = std::mem::replace(&mut param.state, was.state.clone());
                // One to a parameter that is gone.
                if braggfit_engine::check_ties(&next.params).is_err()
                    && let Some(param) = next.params.get_mut(name)
                {
                    param.state = anew;
                }
            }
            _ => {}
        }
    }
}

fn set_background(
    next: &mut Snapshot,
    current: &Snapshot,
    pattern: &str,
    terms: usize,
    parts: Vec<Arc<dyn Background>>,
    (filter, least): (Option<usize>, Option<f64>),
) -> Result<(), EngineError> {
    let setup = &mut member(next, pattern)?.setup;
    setup.background_terms = setup.background_terms.min(terms);
    (setup.background_filter, setup.background_least) = (None, None);
    let form = |part: &Arc<dyn Background>| part.spec().map(|spec| spec.form());
    let wanted: Vec<_> = parts.iter().map(form).collect();
    (setup.background_parts).retain(|part| wanted.contains(&form(part)));
    let common = Arc::clone(&next.experiment);
    let setup = &mut member(next, pattern)?.setup;
    setup.background_terms = terms;
    setup.background_parts = parts;
    (setup.background_filter, setup.background_least) = (filter, least);
    next.cuts.allow_filter(&next.experiment, pattern)?;
    renew(next, current, &common)?;
    mirror::take(next, current);
    mirror::keep_points(next, current, pattern);
    Ok(())
}

fn set_intensities(
    next: &mut Snapshot,
    current: &Snapshot,
    pattern: &str,
    name: &str,
    intensities: Option<Listing>,
) -> Result<(), EngineError> {
    let own = phase_mut(&mut member(next, pattern)?.setup, name)?;
    own.intensities = intensities;
    let common = Arc::clone(&next.experiment);
    renew(next, current, &common)
}

fn set_particles(
    setup: &mut Setup,
    particle_um: &BTreeMap<String, f64>,
) -> Result<(), EngineError> {
    if !particle_um.is_empty() && !setup.radiation.is_x_ray() {
        return Err(EngineError::Unsupported(
            "particle sizes correct for microabsorption, which is for X-rays".into(),
        ));
    }
    for (phase, size) in particle_um {
        phase_mut(setup, phase)?;
        if !(size.is_finite() && *size > 0.0) {
            return Err(EngineError::Unsupported(format!(
                "{phase}: a particle size of {size} µm: it has to be above 0"
            )));
        }
    }
    for phase in &mut setup.phases {
        phase.particle_um = particle_um.get(&phase.name).copied();
        if phase.particle_um.is_none() && !particle_um.is_empty() {
            return Err(EngineError::Unsupported(format!(
                "{} has no particle size; the correction for microabsorption needs one for every \
                 phase",
                phase.name
            )));
        }
    }
    Ok(())
}

fn phase_mut<'a>(setup: &'a mut Setup, name: &str) -> Result<&'a mut Phase, EngineError> {
    let found = setup.phases.iter_mut().find(|phase| phase.name == name);
    found.ok_or_else(|| EngineError::Unsupported(format!("no phase is named {name}")))
}

fn slot<'a>(
    snapshot: &'a mut Snapshot,
    pattern: &str,
    phase: Option<&str>,
) -> Result<&'a mut Option<PeakShape>, EngineError> {
    let setup = &mut member(snapshot, pattern)?.setup;
    let Some(name) = phase else {
        return Ok(&mut setup.shape);
    };
    Ok(&mut phase_mut(setup, name)?.shape)
}

fn member<'a>(snapshot: &'a mut Snapshot, name: &str) -> Result<&'a mut Member, EngineError> {
    let experiment = Arc::make_mut(&mut snapshot.experiment);
    let mut members = experiment.patterns.iter_mut();
    let found = members.find(|member| member.name == name);
    found.ok_or_else(|| EngineError::Unsupported(format!("no pattern is named {name}")))
}
