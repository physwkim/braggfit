//! The calculated pattern and its derivatives, shared by Rietveld and Le Bail refinement.

mod alike;
mod contrast;
pub(crate) mod density;
mod extracted;
mod faulted;
mod generated;
mod images;
mod integrated;
mod listed;
mod paired;
mod polarized;
mod shelled;
mod trial;
mod vectors;

use alike::Alike;
pub use contrast::{Contrast, Difference, contrast};
pub use density::{
    Amplitude, Coefficients, Density, MapKind, MapOf, Mark, Neighbour, Peak, Plane, Section,
    Synthesis,
};
pub use extracted::{Amplitudes, Cause, Extracted, amplitudes, esd_of_sum};
pub(crate) use extracted::{Areas, Division, Pair};
use faulted::StackedModel;
pub use generated::{Generated, Generation, Spot, generate};
pub use images::{MagneticImages, SiteImage, magnetic_images};
pub use trial::{TrialReflection, TrialWaves, wave_names};
pub use vectors::MagneticFactor;

use std::borrow::Cow;
use std::collections::{BTreeMap, HashMap, HashSet};
use std::sync::{Arc as Shared, Mutex, OnceLock, PoisonError};

use crate::magnetic::{Complex64, Summands};
use phasesmith_crystallography::{
    CellGeometry, P1ParameterLayout, StructureFactorBatchView, UnitCell,
    calculate_powder_structure_factor_selected_with_context,
    calculate_structure_factor_selected_with_context,
};
use phasesmith_execution::ExecutionContext;
use phasesmith_workflows::SiteCoordinateModel;

use crate::engine::anomalous::Dispersion;
use crate::engine::background::{BackgroundSpec, Curve, Debye, fourier_filter};
use crate::engine::displacement::{self, COMPONENTS, Displacement, INDICES};
use crate::engine::energy::Plain;
use crate::engine::faults::Spread;
use crate::engine::fixed::FixedIntensities;
use crate::engine::form_factors::{ElectronFactors, FormFactors, SiteAmplitudes, form_factor};
use crate::engine::harmonics::Metric;
use crate::engine::lattice::{Bounds, Lattice};
use crate::engine::magnetic::{By, Kind, MagneticModel, Now, Nuclear, Own, SiteNow, from_crate};
use crate::engine::model::{
    DEFAULT_U_ISO, Line, Params, Phase, Setup, State, Texture, cell_array, unit_cell,
};
use crate::engine::modulated::{ModulatedModel, Satellite, Waves};
use crate::engine::reflections::{reflections, smallest_spacing};
use crate::engine::sampling::{self, Bins, Nodes};
use crate::engine::shapes::{Along, Analytic, LOCAL, PeakShape, Symmetric, Voigt, takes_axial};
use crate::engine::shell::ShellModel;
use crate::engine::stacked::Stacked;
use crate::engine::terms::{
    AXIAL, Broadening, Condition, Divergence, Effect, FORM, FixedAngle, Parameter,
    Peaks as ShapePeaks, Profile, PseudoVoigt, Ray, RayKind, Shape, SmallestMagneticSpacing,
    SmallestSatelliteSpacing, SmallestSpacing, Tails, Term, TermSpec, Terms, Widths, beyond,
    nothing_of_a_list,
};
use crate::engine::tof::{FALL, Pulsed};
use crate::engine::{
    Beam, EnergyDispersive, EngineError, Radiation, TimeOfFlight, anomalous, neutron, unsupported,
    upstream,
};

/// Part of a pattern below which a slope by a moment is rounding.
const ROUNDED: f64 = 1.0e-12;
/// Free cell lengths stay within this fraction of their value, angles within one degree.
const LATTICE_RANGE: f64 = 0.01;
const COORDINATE_TOLERANCE: f64 = 1.0e-4;
pub(crate) const EIGHT_PI_SQUARED: f64 = 8.0 * std::f64::consts::PI * std::f64::consts::PI;
/// U_ij (Å²) of a CIF are taken to be rounded to this.
const TENSOR_ROUNDING: f64 = 1.0e-4;
const HIGHEST: f64 = 179.0;
/// How far the share of a mixture may be from 0 to 1 before the result says so.
const SHARE_BEYOND: f64 = 0.01;
/// Part by which the extinction of a line may be off before the result says so.
const EXTINCTION_BEYOND: f64 = 0.05;
/// Towards 180° the area and the width of a line go to infinity, and there it ends. A refined cell
/// can take a line across, so it fades out over these degrees before [`HIGHEST`].
const FADING: f64 = 1.0;
/// The tails of all reflections left out reach together at most this fraction of the highest
/// calculated point where the data have no uncertainties of their own size. What is calculated so
/// may be fitted later, by [`UNSEEN`].
const TAIL: f64 = 1.0e-7;
/// Where they have, those tails shift no parameter by more than this many of its esds.
const UNSEEN: f64 = 0.01;
/// Groups of points in which the tails are summed.
const GROUPS: usize = 256;
/// Reflections that one thread takes at a time.
const RUN: usize = 64;
/// d (Å) from which a satellite counts as the origin.
const LONGEST: f64 = 1.0e4;

/// The parameter of the wavelength of a line, counted from 0.
fn wavelength_name(line: usize) -> String {
    match line {
        0 => "pattern/wavelength".into(),
        _ => format!("pattern/wavelength{}", line + 1),
    }
}

pub(crate) fn execution() -> &'static ExecutionContext {
    static CONTEXT: OnceLock<ExecutionContext> = OnceLock::new();
    CONTEXT.get_or_init(|| {
        let threads = std::thread::available_parallelism().map_or(1, |n| n.get().min(16));
        ExecutionContext::new(threads).expect("a small thread pool")
    })
}

/// Consecutive samples of one derivative; zero elsewhere.
#[derive(Clone, Debug)]
pub(crate) struct Column {
    pub start: usize,
    pub values: Vec<f64>,
}

#[derive(Clone, Copy, Debug)]
enum Slot {
    /// Index in [`Terms::parameters`].
    Term(usize),
    /// Of a phase. Only what is tied to it changes the pattern.
    Amplitude(usize),
    /// Index in [`Model::shapes`] and in its [`Shape::parameters`].
    /// In [`Model::of_shapes`].
    Shape(usize),
    Background(usize),
    /// Index in [`Setup::background_parts`] and in the parameters of that part.
    BackgroundPart(usize, usize),
    Lattice(usize, usize),
    /// Of a line.
    Wavelength(usize),
    Scale(usize),
    /// Phase, site and allowed direction.
    Coordinate(usize, usize, usize),
    Occupancy(usize, usize),
    UIso(usize, usize),
    /// Phase, site and allowed tensor.
    UAniso(usize, usize, usize),
    /// Phase and index in [`MagneticModel::own`]: of a propagation vector, of a moment.
    Wave(usize, usize),
    Moment(usize, usize),
    /// Phase and index in [`PhaseModel::shell_parameters`]: a radius, a coefficient.
    Radius(usize, usize),
    Shell(usize, usize),
    /// Phase and index in [`crate::engine::Stacked::parameters`].
    Fault(usize, usize),
}

impl Slot {
    /// Whether |F|² of phase `p` may follow it, but by its faults.
    fn is_structural_of(self, p: usize) -> bool {
        match self {
            Self::Lattice(own, _)
            | Self::Coordinate(own, ..)
            | Self::Occupancy(own, _)
            | Self::UIso(own, _)
            | Self::UAniso(own, ..)
            | Self::Wave(own, _)
            | Self::Moment(own, _)
            | Self::Radius(own, _)
            | Self::Shell(own, _) => own == p,
            Self::Term(_)
            | Self::Amplitude(_)
            | Self::Shape(_)
            | Self::Background(_)
            | Self::BackgroundPart(..)
            | Self::Wavelength(_)
            | Self::Scale(_)
            | Self::Fault(..) => false,
        }
    }
}

#[derive(Clone, Copy, Debug)]
struct Entry {
    slot: Slot,
    default: f64,
}

struct SiteModel {
    /// Symmetry-allowed directions, each scaled to move its own axis by one unit; the
    /// parameter named after that axis is therefore the coordinate itself.
    directions: Vec<(usize, [f64; 3])>,
    reference: [f64; 3],
    /// Tensors the site symmetry allows, scaled and named as the directions are; `None` for an
    /// isotropic site.
    tensors: Option<Vec<(usize, [f64; 6])>>,
}

enum Scattering {
    XRay(FormFactors),
    Electron(ElectronFactors),
    /// With f′ and f″, since each reflection has its own wavelength.
    EnergyDispersive(FormFactors, Dispersion),
    /// Real part of the length (fm) by site, the same at every angle.
    Neutron(Vec<f64>),
    /// Why neutron lengths are missing: the names and a Le Bail fit do without them.
    Unknown(String),
}

impl Scattering {
    fn evaluate(&self, s: &[f64], seen: f64) -> Result<SiteAmplitudes, EngineError> {
        match self {
            Self::XRay(factors) => factors.evaluate(s, seen),
            Self::Electron(factors) => factors.evaluate(s, seen),
            Self::EnergyDispersive(factors, dispersion) => {
                let mut batch = factors.evaluate(s, seen)?;
                let sites = batch.site_count;
                for (r, &s) in s.iter().enumerate() {
                    for (i, [[f1, f2], [slope1, slope2]]) in dispersion.at(s).enumerate() {
                        let at = r * sites + i;
                        batch.real[at] += f1;
                        batch.imag[at] += f2;
                        batch.d_real_d_s[at] += slope1;
                        batch.d_imag_d_s[at] += slope2;
                    }
                }
                Ok(batch)
            }
            Self::Neutron(lengths) => {
                let zeros = vec![0.0; s.len() * lengths.len()];
                Ok(SiteAmplitudes {
                    real: lengths.repeat(s.len()),
                    imag: zeros.clone(),
                    d_real_d_s: zeros.clone(),
                    d_imag_d_s: zeros,
                    site_count: lengths.len(),
                })
            }
            Self::Unknown(reason) => Err(unsupported(reason.clone())),
        }
    }
}

struct PhaseModel {
    /// [`Phase::lebail`], or a Le Bail fit of the whole pattern.
    extracted: bool,
    fixed: Option<FixedIntensities>,
    /// By reflection, where `fixed` has it; empty without `fixed`.
    listed: Vec<Option<f64>>,
    /// Reflections inside the data that `fixed` does not have.
    lacking: Vec<[i32; 3]>,
    /// Without an intensity of their own, since too little of their reference line is inside the
    /// data, which a line of theirs reaches all the same.
    beside: Vec<[f64; 3]>,
    /// The reflections of the space group that stand for a magnetic one at their place too.
    joined: HashSet<[i32; 3]>,
    lattice: Lattice,
    lattice_names: Vec<String>,
    sites: Vec<SiteModel>,
    scattering: Scattering,
    /// f′ and f″ by site, each set once; for neutrons 0 and b″ (fm).
    anomalous: Vec<Vec<[f64; 2]>>,
    /// Index in `anomalous` for every emission line.
    set: Vec<usize>,
    warnings: Vec<String>,
    waves: Option<Waves>,
    /// Never beside `waves` where the intensities are those of the atoms.
    shells: Vec<ShellModel>,
    /// Its `hkl` are then the points of a grid of 1/d.
    stack: Option<StackedModel>,
    /// How far [`Model::apart`] moves each of [`Waves::own`]: not at all what the refinement
    /// keeps, and tied ones as their ties say. Empty where nothing is refined.
    steps: Vec<f64>,
    /// Of the space group. `multiplicity` goes on with the satellites, which are magnetic
    /// or all that a modulated structure has.
    hkl: Vec<[i32; 3]>,
    /// [`crate::engine::Component::partial`] of each of `hkl`; empty without a list.
    partial: Vec<[f64; 2]>,
    satellites: Vec<Satellite>,
    multiplicity: Vec<usize>,
    /// By reflection; empty where nothing coincides.
    arms: Vec<Vec<Arm>>,
    /// Å², where the reflections were chosen: the lowest displacement below zero makes intensities
    /// grow at most as the exponential of this times (sin θ/λ)².
    growth: f64,
}

/// Those of the equivalents of a reflection that come with the same other one: a nuclear and a
/// magnetic reflection with k = 0 are one ray, which extinction weakens by the sum of their |F|².
#[derive(Clone, Copy, Debug)]
struct Arm {
    /// Of the equivalents.
    share: f64,
    other: Option<usize>,
    /// Of the one with fewer equivalents.
    hkl: [f64; 3],
    /// The magnetic domain that it is of alone.
    domain: Option<usize>,
}

/// A reflection after extinction.
struct Weakened {
    factor: Effect,
    /// [`Peaks::gain`]
    gain: f64,
    /// [`Peaks::others`]
    others: Vec<(usize, f64)>,
}

/// What one unit cell of a phase holds.
pub(crate) struct Contents {
    pub scale: f64,
    pub volume: f64,
    /// Number of atoms by site.
    pub atoms: Vec<f64>,
}

/// Those that are given are integrated intensities of the reference line.
pub(crate) enum Intensities<'a> {
    /// From the structures; those of an extracted phase are zero.
    Structure,
    /// Of every reflection of the extracted phases. The other phases have those of their structure.
    Extracted(&'a [f64]),
    /// Of every reflection of every phase.
    All(&'a [f64]),
}

/// Derivatives at each point of the data.
type ByName = Vec<(String, Vec<f64>)>;

struct BackgroundParts {
    curves: Vec<Curve>,
    /// Slopes of their sum by the parameters that place the lines on the axis.
    by_place: ByName,
}

/// What keeps the background of a fit at [`Setup::background_least`] or above.
pub(crate) struct Floor {
    /// At each point of the data.
    pub above: Vec<f64>,
    /// By the parameters of the background.
    pub slopes: ByName,
}

pub(crate) struct Evaluation {
    pub y: Vec<f64>,
    pub background: Vec<f64>,
    /// One per requested parameter.
    pub columns: Vec<Column>,
    /// One per reflection; empty for a structure model.
    pub reflections: Vec<Column>,
}

/// How the bins and the depths of the specimen are sampled.
#[derive(Default)]
struct Dense {
    /// Nodes in each marked point; the others have one.
    count: usize,
    points: Vec<bool>,
    /// Layers of every line; 0 when no term spreads them.
    layers: usize,
}

/// The reflections beside the data and what they put there, by step of their distance.
#[derive(Default)]
struct Outside {
    /// How far from the data each reflection of each phase stays.
    distances: Vec<Vec<f64>>,
    /// Sum of the tails in every group of points, and the number of reflections, by step.
    tails: Vec<Vec<f64>>,
    counts: Vec<usize>,
    /// Highest calculated point.
    top: f64,
}

impl Outside {
    fn of<'a>(
        phases: impl Iterator<Item = &'a [Beside]>,
        groups: &Groups,
        step: impl Fn(f64) -> usize,
    ) -> Self {
        let mut found = Self::default();
        for phase in phases {
            for own in phase {
                found.top = found.top.max(own.top);
                if own.distance == 0.0 || !own.distance.is_finite() {
                    continue;
                }
                let step = step(own.distance);
                if found.tails.len() <= step {
                    found.tails.resize(step + 1, vec![0.0; groups.ends.len()]);
                    found.counts.resize(step + 1, 0);
                }
                found.counts[step] += 1;
                for &(square, [low, high]) in &own.tails {
                    for (sum, [from, to]) in found.tails[step].iter_mut().zip(&groups.ends) {
                        *sum += square / (low - to).max(from - high).powi(2);
                    }
                }
            }
            (found.distances).push(phase.iter().map(|own| own.distance).collect());
        }
        found
    }
}

/// Where a reflection stands to the data.
struct Beside {
    /// How far from the data it stays.
    distance: f64,
    /// Its height, if it is inside.
    top: f64,
    /// By line outside, the tail times the square of the distance from its two ends.
    tails: Vec<(f64, [f64; 2])>,
}

/// Neighbouring points, over which a tail from outside is even.
struct Groups {
    ends: Vec<[f64; 2]>,
    /// Sum of 1/σ² by group and height of the data; `None` where one of them is missing.
    counted: Option<(Vec<f64>, f64)>,
    limit: f64,
}

impl Groups {
    fn of(setup: &Setup, limit: f64) -> Self {
        let x = &setup.data.two_theta;
        let size = x.len().div_ceil(GROUPS);
        let y = &setup.data.intensity;
        let ends = |y: &[f64]| {
            (y.iter()).fold([f64::INFINITY, 0.0], |[low, high]: [f64; 2], &y| {
                [low.min(y), high.max(y)]
            })
        };
        let [low, high] = ends(y);
        let unit =
            setup.data.sigma.is_none() && setup.weighting == Some(crate::engine::Weighting::Unit);
        let counted = setup.sigma().filter(|_| high > low && !unit);
        let counted = counted.map(|sigma| {
            let weights = sigma.chunks(size);
            let weights = weights.map(|part| part.iter().map(|sigma| sigma.powi(-2)).sum());
            (weights.collect(), high - low.max(0.0))
        });
        Self {
            ends: x.chunks(size).map(ends).collect(),
            counted,
            limit,
        }
    }

    /// What the `tails` add up to beside peaks as high as `top`, over the limit. A pattern Δ left
    /// out shifts no parameter by more than |Δ/σ| of its esds: Δ/σ is projected on a unit vector.
    fn size<'a>(&self, tails: impl Iterator<Item = &'a Vec<f64>>, top: f64) -> f64 {
        let mut sum = vec![0.0; self.ends.len()];
        for tail in tails {
            sum.iter_mut().zip(tail).for_each(|(sum, y)| *sum += y);
        }
        let highest = sum.iter().copied().fold(0.0, f64::max);
        if highest == 0.0 && top > 0.0 {
            return 0.0;
        }
        let relative = highest / (self.limit * top);
        // The scale may still be far off, the height of the data is not.
        let seen = self.counted.as_ref().map(|(weights, height)| {
            let square: f64 = sum.iter().zip(weights).map(|(y, w)| w * y * y).sum();
            square.sqrt() * height / top / UNSEEN
        });
        seen.unwrap_or(relative)
    }
}

pub(crate) struct Model<'a> {
    setup: &'a Setup,
    phases: Vec<PhaseModel>,
    terms: Terms,
    shapes: Vec<Box<dyn Shape>>,
    /// The shape and the place among its own of every parameter of the shapes.
    of_shapes: Vec<Vec<(usize, usize)>>,
    /// Index in `shapes` for every phase.
    shape_of: Vec<usize>,
    entries: BTreeMap<String, Entry>,
    nodes: Nodes,
    /// [`Self::chebyshev`] at these nodes.
    polynomials: OnceLock<Vec<Vec<f64>>>,
    dense: Dense,
    /// Quadrature points on (0, 1) and weights for [`crate::engine::terms::Depth::layer`].
    layers: Vec<(f64, f64)>,
    /// Of every point, when they are integrated intensities.
    observed: Vec<Vec<integrated::Part>>,
    /// (sin θ/λ)² (Å⁻²) at the end of the data of a bank.
    farthest: f64,
    /// By phase the reflections whose intensities were extracted before. They take part and no
    /// others, so that the sum has the same terms as that of the fit, to the last digit.
    known: HashMap<String, HashSet<[i64; 3]>>,
    /// How far beyond the end of the data the shortest spacing of these lies.
    known_beyond: f64,
    /// First and last Bragg angle of the data, where the reflections were chosen.
    ends: [f64; 2],
}

/// More layers than this would take minutes.
const MOST_LAYERS: usize = 500;

const AXES: [&str; 3] = ["x", "y", "z"];

/// Reduced echelon form of a row-major `N × n` basis.
fn directions<const N: usize>(basis: &[f64]) -> Vec<(usize, [f64; N])> {
    let count = basis.len() / N;
    let mut columns: Vec<[f64; N]> = (0..count)
        .map(|k| std::array::from_fn(|axis| basis[axis * count + k]))
        .collect();
    let mut axes = Vec::new();
    for axis in 0..N {
        let done = axes.len();
        let Some(pivot) = (done..count).find(|&k| columns[k][axis].abs() > 1.0e-9) else {
            continue;
        };
        columns.swap(done, pivot);
        let scale = columns[done][axis];
        let direction = columns[done].map(|v| v / scale);
        for column in &mut columns {
            let factor = column[axis];
            *column = std::array::from_fn(|i| column[i] - factor * direction[i]);
        }
        columns[done] = direction;
        axes.push(axis);
    }
    axes.into_iter().zip(columns).collect()
}

/// The tensors a site allows, which must be the same for every cell the lattice allows.
fn tensors(
    lattice: &Lattice,
    cell: UnitCell,
    xyz: [f64; 3],
) -> Result<Vec<(usize, [f64; 6])>, EngineError> {
    let at = |cell| {
        let group = lattice.space_group();
        displacement::projector(group, xyz, cell, COORDINATE_TOLERANCE)
            .map(|projector| directions(projector.as_flattened()))
    };
    let allowed: Vec<(usize, [f64; 6])> = at(cell)?;
    let values = lattice.values_from_cell(cell)?;
    for j in 0..values.len() {
        let mut moved = values.clone();
        moved[j] *= 1.01;
        let other = at(lattice.to_cell(&moved)?)?;
        let same = allowed
            .iter()
            .zip(&other)
            .all(|(a, b)| a.0 == b.0 && a.1.iter().zip(b.1).all(|(a, b)| (a - b).abs() < 1.0e-9));
        if !same || allowed.len() != other.len() {
            return Err(EngineError::Unsupported(
                "anisotropic displacement in this setting of the space group, where the site \
                 symmetry relates axes of different length"
                    .into(),
            ));
        }
    }
    Ok(allowed)
}

/// d-spacings (Å) and their row-major derivatives by the independent lattice parameters. `indices`
/// are those of every reflection of the phase.
fn spacing(
    phase: &PhaseModel,
    values: &[f64],
    indices: &[[f64; 3]],
) -> Result<(Vec<f64>, Vec<f64>), EngineError> {
    if let Some(stack) = &phase.stack {
        let d = phase.hkl.iter();
        let d = d.map(|[_, _, k]| (f64::from(*k) * stack.step).recip());
        return Ok((d.collect(), vec![0.0; phase.hkl.len() * values.len()]));
    }
    let cell = phase.lattice.to_cell(values)?;
    let jacobian = phase.lattice.cell_jacobian(values)?;
    let geometry = cell.geometry().map_err(upstream)?;
    let mut d = Vec::with_capacity(indices.len());
    let mut slopes = Vec::with_capacity(indices.len() * values.len());
    for &hkl in &phase.hkl {
        let (spacing, by_cell) = geometry.d_spacing_and_derivatives(hkl).map_err(upstream)?;
        d.push(spacing);
        slopes.extend((0..values.len()).map(|j| {
            let by = by_cell.iter().enumerate();
            by.map(|(c, by)| by * jacobian[c * values.len() + j])
                .sum::<f64>()
        }));
    }
    let satellites = &indices[phase.hkl.len()..];
    if !satellites.is_empty() {
        let metric = Metric::new(cell_array(&cell));
        for &index in satellites {
            let (square, by_cell) = metric.q_squared(index);
            let spacing = square.sqrt().recip();
            d.push(spacing);
            slopes.extend((0..values.len()).map(|j| {
                let by = by_cell.iter().enumerate();
                let by: f64 = by.map(|(c, by)| jacobian[c * values.len() + j] * by).sum();
                -0.5 * spacing.powi(3) * by
            }));
        }
    }
    Ok((d, slopes))
}

/// The values of the parameters of [`Terms`] and [`Shape`], in their order.
struct Values {
    terms: Vec<f64>,
    /// One list per shape.
    shapes: Vec<Vec<f64>>,
}

/// One line at its observed place.
struct Placed {
    /// At the Bragg angle.
    ray: Ray,
    shift: Effect,
    position: f64,
    /// Over which the profile shape spreads it.
    span: [f64; 2],
    tails: Option<Tails>,
}

/// Variance of a Gaussian a tenth of the mean step wide, or of the least one of times, whose steps
/// grow; far below what the data can show.
fn variance_floor(setup: &Setup) -> f64 {
    let x = &setup.data.two_theta;
    let step = match TimeOfFlight::of(setup) {
        None => (x[x.len() - 1] - x[0]) / (x.len() - 1) as f64,
        Some(_) => (x.windows(2).map(|pair| pair[1] - pair[0])).fold(f64::INFINITY, f64::min),
    };
    (0.1 * step).powi(2) / (8.0 * std::f64::consts::LN_2)
}

/// Where on the axis `x` of a bank the shortest d-spacings are.
fn short_end(bank: &dyn FixedAngle, x: &[f64]) -> f64 {
    match bank.grows_with_spacing() {
        true => x[0],
        false => x[x.len() - 1],
    }
}

fn data_ends(setup: &Setup) -> [f64; 2] {
    let x = &setup.data.two_theta;
    [x[0], x[x.len() - 1]]
}

/// That of the pattern, if a phase uses it, and those of the phases; and which one each phase has.
type Shapes = (Vec<Box<dyn Shape>>, Vec<usize>);

/// A width and a share of single reflections need a shape that has them.
fn check_sides(setup: &Setup) -> Result<(), EngineError> {
    let pulse = TimeOfFlight::of(setup).and_then(|bank| bank.pulse.exponentials());
    for spec in setup.terms.iter().filter_map(|term| term.spec()) {
        let TermSpec::Single { phase, sides, .. } = spec else {
            continue;
        };
        let phase = &setup.phases[phase];
        let shape = phase.shape.as_ref().or(setup.shape.as_ref());
        let own = shape
            .filter(|_| pulse.is_none())
            .map_or(0, PeakShape::sides);
        if sides != 0 && sides != own {
            return Err(EngineError::Unsupported(format!(
                "single reflections of {} with {sides} sides, where the shape of its peaks has \
                 {own}: 1 is for a pseudo-Voigt shape with a rule for eta, 2 for a split one",
                phase.name
            )));
        }
    }
    Ok(())
}

fn shapes(setup: &Setup, floor: f64) -> Result<Shapes, EngineError> {
    check_sides(setup)?;
    let bank = TimeOfFlight::of(setup);
    let along = match bank {
        Some(_) => Along::Spacing,
        None if EnergyDispersive::of(setup).is_some() => Along::Energy,
        None => Along::Angle,
    };
    if let Some(pulse) = bank.and_then(|bank| bank.pulse.exponentials()) {
        let own = Box::new(Pulsed { floor, pulse });
        return Ok((vec![own], vec![0; setup.phases.len()]));
    }
    let analytic = |shape: &PeakShape, owner: &str| Analytic {
        along,
        shape: shape.clone(),
        floor,
        span: data_ends(setup),
        owner: owner.to_owned(),
    };
    let shared = setup.phases.iter().any(|phase| phase.shape.is_none());
    let common =
        (setup.shape.clone()).unwrap_or(PeakShape::Symmetric(Symmetric::ThompsonCoxHastings, None));
    let diverging = |shape: &PeakShape| matches!(shape, PeakShape::Diverging(..));
    let mut own = setup.phases.iter().filter_map(|phase| phase.shape.as_ref());
    let own = own.any(|shape| matches!(shape, PeakShape::Diverging(_, _, None)));
    let refused = |reason: &str| Err(EngineError::Unsupported(reason.into()));
    let given = setup.phases.iter().filter_map(|phase| phase.shape.as_ref());
    let unfit = |shape| along.refuses(shape);
    if let Some(what) = setup.shape.iter().chain(given).find_map(unfit) {
        return refused(&format!("this axis cannot have {what}"));
    }
    if setup.shape.as_ref().is_some_and(diverging) {
        return refused(
            "axial in a shape belongs to that of a phase; that of the pattern has the divergence \
             whenever the pattern has one",
        );
    }
    let spread = shared && takes_axial(&common);
    if setup.axial.is_some() && !(spread || own) {
        return refused(
            "the axial divergence belongs to a Thompson-Cox-Hastings or a pseudo-Voigt shape of \
             the pattern, or to one of a phase with axial, and no phase of this one has it",
        );
    }
    let divergence = |start, owner: &str| Divergence {
        owner: owner.to_owned(),
        start,
    };
    let of_pattern = || setup.axial.map(|start| divergence(start, "pattern"));
    let mut shapes: Vec<Box<dyn Shape>> = Vec::new();
    if shared && setup.shape.is_none() && along != Along::Angle {
        shapes.push(Box::new(Plain { floor }));
    } else if shared {
        let form = analytic(&common, "pattern");
        shapes.push(
            match spread && (setup.axial.is_some() || setup.shape.is_none()) {
                true => Box::new(PseudoVoigt {
                    form,
                    axial: of_pattern(),
                }),
                false => Box::new(form),
            },
        );
    }
    let mut of = Vec::new();
    for phase in &setup.phases {
        of.push(match &phase.shape {
            None => 0,
            Some(shape) => {
                let form = analytic(shape, &phase.name);
                shapes.push(match shape {
                    PeakShape::Diverging(_, _, own) => Box::new(PseudoVoigt {
                        form,
                        axial: own
                            .map_or_else(of_pattern, |start| Some(divergence(start, &phase.name))),
                    }),
                    _ => Box::new(form),
                });
                shapes.len() - 1
            }
        });
    }
    Ok((shapes, of))
}

#[derive(Default)]
struct Peaks {
    /// Those of every shape are together: one end per shape.
    ends: Vec<usize>,
    position: Vec<f64>,
    intensity: Vec<f64>,
    widths: Vec<Widths>,
    /// On an axis of times.
    tails: Vec<Tails>,
    shift: Vec<Effect>,
    /// Index in [`PhaseModel::anomalous`].
    set: Vec<usize>,
    /// Phase and reflection within it.
    owner: Vec<(usize, usize)>,
    /// At the Bragg angle.
    ray: Vec<Ray>,
    /// The peak area is phase scale × factor × strength, where strength is multiplicity
    /// times |F|², or the extracted intensity at unit scale.
    factor: Vec<Effect>,
    /// Relative change of the factor by that of the first wavelength, through an area that is
    /// given for the first line.
    by_first: Vec<f64>,
    strength: Vec<f64>,
    /// Relative change of the intensity per relative change of |F|², at constant factor.
    gain: Vec<f64>,
    /// Relative change of the intensity by the strength of other reflections of the phase, times
    /// the own one.
    others: Vec<Vec<(usize, f64)>>,
    /// One per phase.
    scale: Vec<f64>,
    /// Those whose factor has the scale in it, a domain's own; none where this is empty.
    is_apart: Vec<bool>,
    /// Of the Bragg angle 2θ (degrees).
    d_bragg_d_spacing: Vec<f64>,
    /// Relative change of the wavelength.
    d_wave_d_spacing: Vec<f64>,
    /// The point that has the whole of it, for integrated intensities.
    point: Vec<usize>,
}

impl Peaks {
    /// All but `ends` and `scale`, which are not by line.
    fn append(&mut self, mut other: Self) {
        self.position.append(&mut other.position);
        self.intensity.append(&mut other.intensity);
        self.widths.append(&mut other.widths);
        self.tails.append(&mut other.tails);
        self.shift.append(&mut other.shift);
        self.set.append(&mut other.set);
        self.owner.append(&mut other.owner);
        self.ray.append(&mut other.ray);
        self.factor.append(&mut other.factor);
        self.by_first.append(&mut other.by_first);
        self.strength.append(&mut other.strength);
        self.gain.append(&mut other.gain);
        self.others.append(&mut other.others);
        self.d_bragg_d_spacing.append(&mut other.d_bragg_d_spacing);
        self.d_wave_d_spacing.append(&mut other.d_wave_d_spacing);
        self.point.append(&mut other.point);
        self.is_apart.append(&mut other.is_apart);
    }

    /// What the factor is still to be multiplied by.
    fn scale_of(&self, peak: usize) -> f64 {
        match self.is_apart.get(peak) {
            Some(true) => 1.0,
            _ => self.scale[self.owner[peak].0],
        }
    }
}

/// Derivatives by a component of a propagation vector. All but that of the d-spacing are at
/// constant 2θ and wavelength, and that of the factor is relative.
#[derive(Clone, Copy, Default)]
struct Turn {
    d_spacing: f64,
    factor: f64,
    shift: f64,
    broadening: Broadening,
}

/// One line over the angles the profile shape spreads it.
struct Arc {
    position: f64,
    span: [f64; 2],
    /// By how much this lowers it, at the most, as if it were wider.
    lowered: f64,
    /// Of both halves.
    fwhm: [f64; 2],
    /// How far the depth of the specimen takes it further, with its sign.
    depth: f64,
    /// Layers that takes.
    layers: f64,
}

impl Arc {
    fn mean(&self) -> f64 {
        0.5 * (self.fwhm[0] + self.fwhm[1])
    }

    fn narrow(&self) -> f64 {
        self.fwhm[0].min(self.fwhm[1])
    }

    fn wide(&self) -> f64 {
        self.fwhm[0].max(self.fwhm[1])
    }

    /// The position, and with a pulse as far as its exponentials have 1 % of their area left.
    fn body(&self, pulsed: bool) -> [f64; 2] {
        let part = if pulsed { 100.0_f64.ln() / FALL } else { 0.0 };
        (self.span).map(|end| self.position + part * (end - self.position))
    }

    fn low(&self) -> f64 {
        self.span[0] + self.depth.min(0.0)
    }

    fn high(&self) -> f64 {
        self.span[1] + self.depth.max(0.0)
    }
}

/// |F|² of every phase at the last values asked for, for those who ask again and again.
#[derive(Default)]
pub(crate) struct Memory(Mutex<HashMap<usize, Remembered>>);

struct Remembered {
    /// The bits of all they were calculated from.
    of: [Vec<u64>; 3],
    structures: Shared<Vec<Structure>>,
}

#[derive(Default)]
struct Structure {
    /// Multiplicity times mean |F|², at unit scale.
    intensity: Vec<f64>,
    /// What rounding alone can leave of each; empty where they are given or of a grid.
    rounding: Vec<f64>,
    /// Parameter-major.
    derivatives: Vec<f64>,
    /// By the six U_ij of every site, parameter-major; empty if all sites are isotropic.
    by_tensor: Vec<f64>,
    /// By [`Waves::own`], parameter-major.
    by_own: Vec<f64>,
    /// By [`PhaseModel::shell_parameters`], parameter-major.
    by_shell: Vec<f64>,
    /// By [`crate::engine::Stacked::parameters`], parameter-major.
    by_fault: Vec<f64>,
}

/// The intensity of a satellite with its rounding, and the slopes.
type OfSatellite = ([f64; 2], Vec<(By, f64)>);

impl Structure {
    /// A reflection whose terms cancel is calculated as nothing.
    fn settled(mut self) -> Self {
        let count = self.intensity.len();
        for (r, rounding) in self.rounding.iter().enumerate() {
            // A NaN is not nothing, and stays.
            if self.intensity[r] <= *rounding {
                self.intensity[r] = 0.0;
                for slopes in [
                    &mut self.derivatives,
                    &mut self.by_tensor,
                    &mut self.by_own,
                    &mut self.by_shell,
                ] {
                    (slopes.iter_mut().skip(r).step_by(count)).for_each(|slope| *slope = 0.0);
                }
            }
        }
        self
    }
}

/// The first of `reflections`, for a message.
fn listed(reflections: &[[f64; 3]]) -> String {
    let index = |v: f64| (1.0e3 * v).round() / 1.0e3 + 0.0;
    let some = reflections.iter().take(5).map(|hkl| {
        let [h, k, l] = hkl.map(index);
        format!("{h} {k} {l}")
    });
    let some: Vec<_> = some.collect();
    let more = if reflections.len() > some.len() {
        ", …"
    } else {
        ""
    };
    some.join(", ") + more
}

/// Atoms whose tensor in the CIF is not one their site symmetry allows.
fn adapted(phase: &Phase) -> Result<Vec<String>, EngineError> {
    let mut warnings = Vec::new();
    for site in phase.atoms() {
        let Some(tensor) = &site.anisotropic_displacement else {
            continue;
        };
        let allowed = site_tensor(phase, tensor.u_cif_angstrom2, site.fractional_xyz)?;
        let pairs = allowed.iter().zip(tensor.u_cif_angstrom2);
        let change = pairs.map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
        if change > TENSOR_ROUNDING {
            warnings.push(format!(
                "{}/{}: the displacement tensor of the CIF breaks the site symmetry; the nearest \
                 allowed one, up to {change:.4} Å² away, takes its place",
                phase.name, site.site_id
            ));
        }
    }
    Ok(warnings)
}

fn site_tensor(phase: &Phase, tensor: [f64; 6], xyz: [f64; 3]) -> Result<[f64; 6], EngineError> {
    let structure = &phase.structure;
    let (group, cell) = (&structure.space_group, structure.cell);
    let projector = displacement::projector(group, xyz, cell, COORDINATE_TOLERANCE)?;
    Ok(displacement::apply(&projector, tensor))
}

/// The form factor of every site: that of the ion, or of the neutral atom if the table lacks it.
fn species(phase: &Phase, warnings: &mut Vec<String>) -> Vec<String> {
    let sites = phase.structure.sites.iter();
    sites
        .map(|site| {
            let element = &site.element_symbol;
            form_factor(element, site.charge).unwrap_or_else(|| {
                // An element the table lacks altogether is an error later.
                let own = phase.form_factors.contains_key(&site.site_id);
                if !own && form_factor(element, None).is_some() {
                    warnings.push(format!(
                        "{}/{}: the table has no X-ray form factor for {}; that of neutral \
                         {element} is used",
                        phase.name, site.site_id, site.type_symbol
                    ));
                }
                element.clone()
            })
        })
        .collect()
}

impl PhaseModel {
    fn new(phase: &Phase, setup: &Setup) -> Result<Self, EngineError> {
        let structure = &phase.structure;
        let lattice = Lattice::new(structure.space_group.clone(), structure.cell)?;
        let fixed = (phase.intensities.as_ref())
            .map(|own| FixedIntensities::new(phase, own.amount, &own.reflections));
        let atoms = phase.atoms();
        let mut sites = atoms
            .iter()
            .map(|site| {
                SiteCoordinateModel::new(
                    &structure.space_group,
                    site.fractional_xyz,
                    COORDINATE_TOLERANCE,
                )
                .map_err(upstream)
                .and_then(|model| {
                    let tensors = (site.anisotropic_displacement.as_ref())
                        .map(|_| tensors(&lattice, structure.cell, site.fractional_xyz));
                    Ok(SiteModel {
                        directions: directions(model.basis()),
                        reference: site.fractional_xyz,
                        tensors: tensors.transpose()?,
                    })
                })
            })
            .collect::<Result<Vec<SiteModel>, _>>()?;
        let lattice_names = lattice
            .parameter_names()
            .iter()
            .map(|n| n.trim_end_matches("_angstrom").trim_end_matches("_deg"))
            .map(|n| format!("{}/{n}", phase.name))
            .collect();
        let constant = |values: Vec<[f64; 2]>| anomalous::Resolved {
            values: vec![values; setup.lines.len()],
            warnings: Vec::new(),
        };
        phase.extraction.check(phase)?;
        if phase.lebail {
            check_given_sites(phase)?;
        }
        let mut neutrons = Scattering::Neutron(Vec::new());
        let detector = EnergyDispersive::of(setup);
        let anomalous::Resolved {
            values,
            mut warnings,
        } = match setup.radiation {
            _ if fixed.is_some() || phase.lebail || detector.is_some() => {
                constant(vec![[0.0; 2]; atoms.len()])
            }
            Radiation::Electron => constant(vec![[0.0; 2]; atoms.len()]),
            Radiation::XRay { .. } => anomalous::resolve(phase, &setup.lines)?,
            Radiation::Neutron => {
                let own = neutron::lengths(phase)?;
                let imaginary = match own.by_site {
                    Ok(known) => {
                        neutrons = Scattering::Neutron(known.iter().map(|b| b.real).collect());
                        known.iter().map(|b| [0.0, b.imaginary.abs()]).collect()
                    }
                    Err(reason) => {
                        neutrons = Scattering::Unknown(reason);
                        vec![[0.0; 2]; atoms.len()]
                    }
                };
                anomalous::Resolved {
                    warnings: own.warnings,
                    ..constant(imaginary)
                }
            }
        };
        warnings.extend(adapted(phase)?);
        let waves = waves(phase, setup)?;
        let stack = StackedModel::new(phase, &lattice, setup)?;
        let shells = ShellModel::all(phase, |xyz| Self::site_rotations(&lattice, xyz))?;
        let carrier = (phase.magnetic.iter())
            .flat_map(|own| own.carriers())
            .chain(phase.modulated.iter().flat_map(|own| own.carriers()))
            .find(|label| phase.shells.contains_key(*label));
        if let Some(label) = carrier
            && !phase.lebail
        {
            return Err(unsupported(format!(
                "{}/{label}: an atom that is a shell has no place for a moment",
                phase.name
            )));
        }
        match &waves {
            None => {}
            Some(Waves::Magnetic(magnetic)) => {
                let told = magnetic.warnings.iter();
                warnings.extend(told.map(|warning| format!("{}: {warning}", phase.name)));
            }
            Some(Waves::Modulated(modulated)) => {
                for (s, (site, atom)) in sites.iter_mut().zip(atoms).enumerate() {
                    let free = site.directions.len();
                    (site.directions).retain(|(_, direction)| !modulated.holds(s, *direction));
                    if site.directions.len() < free {
                        warnings.push(format!(
                            "{}/{}: held in place along the axis on which the phase of its waves \
                             depends",
                            phase.name, atom.site_id
                        ));
                    }
                }
            }
        }
        let mut anomalous: Vec<Vec<[f64; 2]>> = Vec::new();
        let set = values.into_iter().map(|values| {
            let known = anomalous.iter().position(|other| *other == values);
            known.unwrap_or_else(|| {
                anomalous.push(values);
                anomalous.len() - 1
            })
        });
        let set = set.collect();
        let scattering = match setup.radiation {
            Radiation::XRay { .. } if fixed.is_none() && !phase.lebail => {
                let species = species(phase, &mut warnings);
                let factors = FormFactors::new(phase, species)?;
                match detector {
                    None => Scattering::XRay(factors),
                    Some(detector) => {
                        let x = &setup.data.two_theta;
                        let range = [x[0], x[x.len() - 1]];
                        let (dispersion, told) = Dispersion::new(phase, detector.two_theta, range)?;
                        warnings.extend(told);
                        Scattering::EnergyDispersive(factors, dispersion)
                    }
                }
            }
            Radiation::Electron if fixed.is_none() && !phase.lebail => {
                let species = species(phase, &mut warnings);
                let wavelength = setup.lines[0].wavelength;
                Scattering::Electron(ElectronFactors::new(phase, species, wavelength)?)
            }
            _ => neutrons,
        };
        Ok(Self {
            extracted: phase.lebail,
            fixed: fixed.transpose()?,
            listed: Vec::new(),
            lacking: Vec::new(),
            steps: Vec::new(),
            beside: Vec::new(),
            joined: HashSet::new(),
            growth: 0.0,
            lattice,
            lattice_names,
            sites,
            scattering,
            anomalous,
            set,
            warnings,
            waves,
            shells,
            stack,
            hkl: Vec::new(),
            partial: Vec::new(),
            satellites: Vec::new(),
            multiplicity: Vec::new(),
            arms: Vec::new(),
        })
    }
}

impl Arm {
    /// Adds what comes alone, unless all does.
    fn complete(arms: &mut Vec<Self>, hkl: [f64; 3]) {
        let rest = 1.0 - arms.iter().map(|arm| arm.share).sum::<f64>();
        if !arms.is_empty() && rest > 1.0e-9 {
            arms.push(Self {
                share: rest,
                other: None,
                hkl,
                domain: None,
            });
        }
    }
}

impl PhaseModel {
    /// Of the space group's reflections and the satellites.
    fn count(&self) -> usize {
        self.hkl.len() + self.satellites.len()
    }

    fn indices(&self, own: &[f64]) -> Vec<[f64; 3]> {
        let nuclear = self.hkl.iter().map(|hkl| hkl.map(f64::from));
        let satellites = self.satellites.iter().map(|satellite| {
            let waves = self.waves.as_ref();
            let along = waves.map_or([0.0; 3], |waves| waves.along(satellite, own));
            std::array::from_fn(|i| f64::from(satellite.hkl[i]) + along[i])
        });
        nuclear.chain(satellites).collect()
    }

    /// What tells the reflections of a phase from each other, whatever its cell.
    fn labels(&self) -> impl Iterator<Item = (Option<(usize, i32, usize)>, [i32; 3])> {
        let nuclear = self.hkl.iter().map(|&hkl| (None, hkl));
        nuclear.chain(
            self.satellites
                .iter()
                .map(|s| (Some((s.wave, s.order, s.domain)), s.hkl)),
        )
    }

    /// Whether the intensities are areas of the reference line, which have every correction but
    /// that between the lines in them.
    fn has_areas(&self) -> bool {
        self.fixed.as_ref().is_some_and(FixedIntensities::areas)
    }
}

/// An extracted phase does without numbers of its atoms, but goes back to its structure with them.
fn check_given_sites(phase: &Phase) -> Result<(), EngineError> {
    let sites = &phase.structure.sites;
    let given = (phase.anomalous.sites.keys())
        .chain(phase.form_factors.keys())
        .chain(phase.lengths.keys())
        .chain(phase.shells.keys());
    for label in given {
        if !sites.iter().any(|site| site.site_id == *label) {
            return Err(unsupported(format!(
                "{}/{label} has scattering of its own, but is not an atom of the phase",
                phase.name
            )));
        }
    }
    Ok(())
}

pub(crate) fn waves(phase: &Phase, setup: &Setup) -> Result<Option<Waves>, EngineError> {
    let refuse = |why: &str| Err(unsupported(format!("{}: {why}", phase.name)));
    let neutrons = setup.radiation == Radiation::Neutron;
    match (&phase.magnetic, &phase.modulated) {
        (None, None) => return Ok(None),
        (Some(_), Some(_)) => {
            return refuse("a modulated structure has its moments itself, not beside it");
        }
        (Some(own), _) if !neutrons && (own.has_moments() || !phase.lebail) => {
            return refuse(
                "a magnetic structure is for neutrons alone, but without moments in a \
                 phase whose intensities are extracted",
            );
        }
        _ => {}
    }
    if phase.intensities.is_some() {
        return refuse(
            "a magnetic or modulated structure needs the atoms, not a list of intensities",
        );
    }
    let bare = phase
        .magnetic
        .as_ref()
        .is_some_and(|own| !own.has_moments());
    if bare && !phase.lebail {
        return refuse(
            "a magnetic structure needs an atom, but in a phase whose intensities are extracted",
        );
    }
    let nuclear = phase.nuclear()?;
    let made = match (&phase.magnetic, &phase.modulated) {
        (Some(spec), _) => MagneticModel::new(spec, &nuclear).map(Waves::Magnetic),
        (_, Some(spec)) => ModulatedModel::new(spec, &nuclear, neutrons).map(Waves::Modulated),
        _ => return Ok(None),
    };
    made.map(Some)
        .map_err(|error| unsupported(format!("{}: {error}", phase.name)))
}

impl Phase {
    pub(crate) fn nuclear(&self) -> Result<Nuclear<'_>, EngineError> {
        let mut sites = Vec::new();
        for site in &self.structure.sites {
            let displacement = match &site.anisotropic_displacement {
                Some(tensor) => Displacement::Anisotropic(site_tensor(
                    self,
                    tensor.u_cif_angstrom2,
                    site.fractional_xyz,
                )?),
                None => Displacement::Isotropic(site.u_iso_angstrom2.unwrap_or(DEFAULT_U_ISO)),
            };
            sites.push(SiteNow {
                position: site.fractional_xyz,
                occupancy: site.occupancy,
                displacement,
            });
        }
        let labels = self.structure.sites.iter();
        let operations = self.structure.space_group.operations().iter();
        Ok(Nuclear {
            cell: self.cell(),
            labels: labels.map(|site| site.site_id.as_str()).collect(),
            sites,
            group: operations
                .map(|operation| (operation.rotation(), operation.apply_fractional([0.0; 3])))
                .collect(),
        })
    }
}

/// Derivatives of [`displacement::unit`] by one angle (degrees⁻¹).
fn unit_slopes(cell: &[f64; 6], angle: usize) -> Result<[f64; 6], EngineError> {
    const STEP: f64 = 1.0e-4;
    let at = |step: f64| {
        let mut moved = *cell;
        moved[angle] += step;
        let cell = unit_cell(moved);
        (cell.geometry().map_err(upstream)).map(|geometry| displacement::unit(&geometry))
    };
    let (up, down) = (at(STEP)?, at(-STEP)?);
    Ok(std::array::from_fn(|c| {
        let slope = (up[c] - down[c]) / (2.0 * STEP);
        if slope.abs() < 1.0e-10 { 0.0 } else { slope }
    }))
}

struct Atoms<'a> {
    xyz: &'a [[f64; 3]],
    occupancy: &'a [f64],
    displacements: &'a [Displacement],
}

/// Of the scattering vector as an image sees it, by which U_ij count.
fn products(lengths: &[f64; 3], hkl: [f64; 3], rotation: &[[i32; 3]; 3]) -> [f64; 6] {
    let own: [f64; 3] = std::array::from_fn(|i| {
        let turned = (0..3).map(|k| hkl[k] * f64::from(rotation[k][i]));
        lengths[i] * turned.sum::<f64>()
    });
    INDICES.map(|(i, j)| if i == j { 1.0 } else { 2.0 } * own[i] * own[j])
}

/// By reflection.
fn terms_of_atoms(
    phase: &PhaseModel,
    geometry: &CellGeometry,
    s: &[f64],
    atoms: &Atoms,
    scattering: &SiteAmplitudes,
) -> Result<Vec<Summands>, EngineError> {
    use std::f64::consts::PI;
    let sites = phase.sites.len();
    let lengths = displacement::reciprocal_lengths(geometry);
    let images = (phase.lattice.space_group())
        .expand_sites(atoms.xyz, COORDINATE_TOLERANCE)
        .map_err(upstream)?;
    Ok(execution().map_ordered(s.len(), 16, |r| {
        let hkl = phase.hkl[r].map(f64::from);
        let sum = hkl.iter().map(|h| h.abs()).sum();
        let mut terms = Summands::default();
        let mut last = None;
        for (&site, rotation) in (images.source_site.iter()).zip(&images.representative_rotation) {
            let at = r * sites + site;
            let size = match (&atoms.displacements[site], last) {
                (Displacement::Isotropic(_), Some((of, size))) if of == site => size,
                (displacement, _) => {
                    let exponent = match displacement {
                        Displacement::Isotropic(u) => EIGHT_PI_SQUARED * u * s[r] * s[r],
                        Displacement::Anisotropic(tensor) => {
                            let products = products(&lengths, hkl, rotation);
                            let sum = products.iter().zip(tensor).map(|(h, u)| h * u);
                            2.0 * PI * PI * sum.sum::<f64>()
                        }
                    };
                    let length = scattering.real[at].abs() + scattering.imag[at].abs();
                    atoms.occupancy[site].abs() * length * (-exponent).exp()
                }
            };
            last = Some((site, size));
            terms.add(size, sum, 0);
        }
        terms
    }))
}

/// Derivatives of the multiplicity times the mean |F|² of the Friedel mates by the U_ij, or of
/// |F|² of the reflection itself.
///
/// With the real and the imaginary parts of the scattering factors summed apart, P and Q, the
/// mates are P ± iQ but for a conjugation, and the mean of their |F|² is |P|² + |Q|².
fn by_tensor(
    phase: &PhaseModel,
    geometry: &CellGeometry,
    s: &[f64],
    atoms: &Atoms,
    scattering: [&[f64]; 2],
    mates_apart: bool,
) -> Result<Vec<f64>, EngineError> {
    use std::f64::consts::{PI, TAU};
    let sites = phase.sites.len();
    let count = s.len();
    let lengths = displacement::reciprocal_lengths(geometry);
    let images = (phase.lattice.space_group())
        .expand_sites(atoms.xyz, COORDINATE_TOLERANCE)
        .map_err(upstream)?;
    let rows = execution().map_ordered(count, 16, |r| {
        let hkl = phase.hkl[r].map(f64::from);
        // The part of the atoms outside the model goes with P.
        let mut sums = [phase.partial.get(r).copied().unwrap_or_default(), [0.0; 2]];
        let mut slopes = vec![[[0.0; 2]; 6]; sites];
        let places = images.source_site.iter().zip(&images.fractional_xyz);
        for ((&site, xyz), rotation) in places.zip(&images.representative_rotation) {
            let products = products(&lengths, hkl, rotation);
            let exponent = match &atoms.displacements[site] {
                Displacement::Isotropic(u) => EIGHT_PI_SQUARED * u * s[r] * s[r],
                Displacement::Anisotropic(tensor) => {
                    let sum: f64 = products.iter().zip(tensor).map(|(h, u)| h * u).sum();
                    2.0 * PI * PI * sum
                }
            };
            let turns: f64 = hkl.iter().zip(xyz).map(|(h, x)| h * x).sum();
            let (sin, cos) = (TAU * turns).sin_cos();
            let weight = atoms.occupancy[site] * (-exponent).exp();
            let wave = [weight * cos, weight * sin];
            for (sum, part) in sums.iter_mut().zip(scattering) {
                for (sum, wave) in sum.iter_mut().zip(wave) {
                    *sum += part[r * sites + site] * wave;
                }
            }
            if matches!(atoms.displacements[site], Displacement::Anisotropic(_)) {
                for (slope, product) in slopes[site].iter_mut().zip(products) {
                    for (slope, wave) in slope.iter_mut().zip(wave) {
                        *slope -= 2.0 * PI * PI * product * wave;
                    }
                }
            }
        }
        let multiplicity = phase.multiplicity[r] as f64;
        let mut row = Vec::with_capacity(6 * sites);
        let [[p0, p1], [q0, q1]] = sums;
        let [re, im] = [p0 - q1, p1 + q0];
        for (site, slopes) in slopes.iter().enumerate() {
            for slope in slopes {
                if mates_apart {
                    let [f, g] = scattering.map(|part| part[r * sites + site]);
                    let by_re = f * slope[0] - g * slope[1];
                    let by_im = f * slope[1] + g * slope[0];
                    row.push(2.0 * multiplicity * (re * by_re + im * by_im));
                    continue;
                }
                let parts = sums.iter().zip(scattering).map(|(sum, part)| {
                    part[r * sites + site] * (sum[0] * slope[0] + sum[1] * slope[1])
                });
                row.push(2.0 * multiplicity * parts.sum::<f64>());
            }
        }
        row
    });
    Ok((0..6 * sites)
        .flat_map(|c| rows.iter().map(move |row| row[c]))
        .collect())
}

impl<'a> Model<'a> {
    /// The parameter list alone; [`Model::with_reflections`] makes it calculable.
    pub fn new(setup: &'a Setup) -> Result<Self, EngineError> {
        let lacking = [
            (setup.data.two_theta.len() < 2, "two points in its range"),
            (setup.lines.is_empty(), "a wavelength"),
        ];
        if let Some((_, what)) = lacking.iter().find(|(lacks, _)| *lacks) {
            return Err(EngineError::Unsupported(format!(
                "a pattern needs at least {what}"
            )));
        }
        let other = 1..setup.lines.len();
        for (lines, what) in [
            (
                crate::engine::LineWidths::of(setup)
                    .iter()
                    .map(|own| own.0)
                    .collect(),
                "widths of its own are",
            ),
            (
                crate::engine::LineWavelength::of(setup),
                "a wavelength of its own is",
            ),
            (
                crate::engine::LineRatio::of(setup),
                "a ratio to the first line is",
            ),
            (
                crate::engine::LineAbsorption::of(&setup.terms),
                "an absorption of its own is",
            ),
            (
                crate::engine::Plate::lines_of(&setup.terms),
                "an absorption of its own is",
            ),
            (
                crate::engine::LineThickness::of(&setup.terms),
                "a thickness of its own is",
            ),
        ] {
            if let Some(line) = lines.iter().find(|line| !other.contains(line)) {
                return Err(EngineError::Unsupported(format!(
                    "{what} for the second emission line and the following, not for line {} of {}",
                    line + 1,
                    setup.lines.len()
                )));
            }
        }
        let floor = variance_floor(setup);
        let terms = Terms::new(setup, floor)?;
        let (shapes, shape_of) = match terms.has_peaks() {
            true => shapes(setup, floor)?,
            false => (Vec::new(), vec![0; setup.phases.len()]),
        };
        let mut entries = BTreeMap::new();
        let mut twice = None;
        let mut add = |name: String, slot, default| {
            if entries
                .insert(name.clone(), Entry { slot, default })
                .is_some()
            {
                twice = Some(name);
            }
        };
        for (i, parameter) in terms.parameters.iter().enumerate() {
            let slot = terms.structure_of(i).map_or(Slot::Term(i), Slot::Amplitude);
            add(parameter.name.clone(), slot, parameter.default);
        }
        let mut of_shapes: Vec<(String, Vec<(usize, usize)>)> = Vec::new();
        for (k, shape) in shapes.iter().enumerate() {
            for (i, parameter) in shape.parameters().into_iter().enumerate() {
                // That of the pattern is one for all shapes that have it.
                let known = of_shapes
                    .iter_mut()
                    .find(|(name, _)| *name == parameter.name && AXIAL.contains(&name.as_str()));
                if let Some((_, places)) = known {
                    places.push((k, i));
                    continue;
                }
                let slot = Slot::Shape(of_shapes.len());
                add(parameter.name.clone(), slot, parameter.default);
                of_shapes.push((parameter.name, vec![(k, i)]));
            }
        }
        let of_shapes: Vec<_> = of_shapes.into_iter().map(|(_, places)| places).collect();
        for i in 0..setup.background_terms {
            add(format!("pattern/background/{i}"), Slot::Background(i), 0.0);
        }
        let has_inverse = (setup.background_parts.iter())
            .any(|part| matches!(part.spec(), Some(BackgroundSpec::Inverse { .. })));
        if has_inverse && setup.data.two_theta.iter().any(|&x| x <= 0.0) {
            return Err(EngineError::Unsupported(
                "a background in inverse powers needs data above 0 only".into(),
            ));
        }
        for (k, part) in setup.background_parts.iter().enumerate() {
            for (i, parameter) in part.parameters().into_iter().enumerate() {
                add(
                    parameter.name,
                    Slot::BackgroundPart(k, i),
                    parameter.default,
                );
            }
        }
        if let Some(window) = setup.background_filter {
            evenly_spaced(&setup.data.two_theta, window)?;
        }
        if setup
            .background_least
            .is_some_and(|least| !least.is_finite())
        {
            return Err(EngineError::Unsupported(
                "the least value of the background is not a number".into(),
            ));
        }
        let refinable = |term: &Shared<dyn Term>| term.spec() == Some(TermSpec::Wavelength);
        if setup.terms.iter().any(refinable) {
            add(wavelength_name(0), Slot::Wavelength(0), setup.wavelength());
        }
        for line in crate::engine::LineWavelength::of(setup) {
            let own = setup.lines[line].wavelength;
            add(wavelength_name(line), Slot::Wavelength(line), own);
        }
        let mut phases = Vec::new();
        for (p, phase) in setup.phases.iter().enumerate() {
            let model = PhaseModel::new(phase, setup)?;
            let values = model
                .lattice
                .values_from_cell(phase.structure.cell)
                .map_err(upstream)?;
            for (j, (name, value)) in model.lattice_names.iter().zip(values).enumerate() {
                add(name.clone(), Slot::Lattice(p, j), value);
            }
            add(format!("{}/scale", phase.name), Slot::Scale(p), 1.0);
            for (s, site) in phase.atoms().iter().enumerate() {
                let prefix = format!("{}/{}", phase.name, site.site_id.replace('/', "_"));
                for (k, (axis, _)) in model.sites[s].directions.iter().enumerate() {
                    add(
                        format!("{prefix}/{}", AXES[*axis]),
                        Slot::Coordinate(p, s, k),
                        site.fractional_xyz[*axis],
                    );
                }
                add(
                    format!("{prefix}/occ"),
                    Slot::Occupancy(p, s),
                    site.occupancy,
                );
                match (&site.anisotropic_displacement, &model.sites[s].tensors) {
                    (Some(tensor), Some(tensors)) => {
                        let tensor =
                            site_tensor(phase, tensor.u_cif_angstrom2, site.fractional_xyz)?;
                        for (k, (component, _)) in tensors.iter().enumerate() {
                            add(
                                format!("{prefix}/{}", COMPONENTS[*component]),
                                Slot::UAniso(p, s, k),
                                tensor[*component],
                            );
                        }
                    }
                    _ => add(
                        format!("{prefix}/uiso"),
                        Slot::UIso(p, s),
                        site.u_iso_angstrom2.unwrap_or(DEFAULT_U_ISO),
                    ),
                }
            }
            for (i, own) in model.waves.iter().flat_map(|w| w.own().iter().enumerate()) {
                let slot = match own.kind {
                    Kind::Wave => Slot::Wave(p, i),
                    Kind::Coefficient => Slot::Moment(p, i),
                };
                add(format!("{}/{}", phase.name, own.name), slot, own.default);
            }
            for (i, (name, default)) in model.shell_parameters(phase).into_iter().enumerate() {
                let slot = match name.contains("/shell_") {
                    true => Slot::Shell(p, i),
                    false => Slot::Radius(p, i),
                };
                add(format!("{}/{name}", phase.name), slot, default);
            }
            let faults = phase.faults.iter().flat_map(Stacked::parameters);
            for (i, (name, default, _)) in faults.enumerate() {
                add(format!("{}/{name}", phase.name), Slot::Fault(p, i), default);
            }
            phases.push(model);
        }
        if let Some(name) = twice {
            return Err(EngineError::Unsupported(format!(
                "two parameters are named {name}"
            )));
        }
        Ok(Self {
            setup,
            phases,
            terms,
            shapes,
            of_shapes,
            shape_of,
            entries,
            nodes: Nodes::default(),
            polynomials: OnceLock::new(),
            dense: Dense::default(),
            layers: Vec::new(),
            observed: Vec::new(),
            farthest: 0.0,
            known: HashMap::new(),
            known_beyond: 0.0,
            ends: data_ends(setup),
        })
    }

    pub fn defaults(&self) -> impl Iterator<Item = (&String, f64)> {
        self.entries.iter().map(|(name, e)| (name, e.default))
    }

    /// Why a Le Bail extraction cannot determine a parameter.
    pub fn no_lebail(&self, name: &str) -> Option<String> {
        match self.entries.get(name)?.slot {
            Slot::Scale(p)
            | Slot::Coordinate(p, ..)
            | Slot::Occupancy(p, ..)
            | Slot::UIso(p, ..)
            | Slot::UAniso(p, ..)
            | Slot::Moment(p, ..)
            | Slot::Radius(p, ..)
            | Slot::Shell(p, ..)
            | Slot::Fault(p, ..)
            | Slot::Amplitude(p)
                if self.phases[p].extracted =>
            {
                Some(format!("{name} is not a Le Bail parameter"))
            }
            Slot::Term(i) if self.terms.parameters[i].intensity_only => {
                let of = name.split('/').next();
                let mut all = self.setup.phases.iter().zip(&self.phases);
                let own = all.clone().find(|(phase, _)| Some(&*phase.name) == of);
                let extracted = match own {
                    Some((_, phase)) => phase.extracted,
                    None => all.all(|(_, phase)| phase.extracted),
                };
                extracted.then(|| {
                    format!(
                        "{name} is not a Le Bail parameter: it changes only the intensities, \
                         which the extraction leaves free"
                    )
                })
            }
            _ => None,
        }
    }

    /// What the terms say about the parameters that are not fixed.
    pub fn cautions(&self, params: &Params) -> Vec<String> {
        let parameters = self.terms.parameters.iter();
        let mut refined = parameters.filter(|p| params[&p.name].state != State::Fixed);
        let mut found: Vec<String> = refined.clone().filter_map(|p| p.caution.clone()).collect();
        let mut structure = self.entries.iter().filter(|(name, entry)| {
            let of_intensities = matches!(
                entry.slot,
                Slot::Coordinate(..)
                    | Slot::Occupancy(..)
                    | Slot::UIso(..)
                    | Slot::UAniso(..)
                    | Slot::Radius(..)
                    | Slot::Shell(..)
                    | Slot::Fault(..)
            );
            of_intensities && params[*name].state != State::Fixed
        });
        if self.setup.phases.len() == 1
            && refined.any(|p| p.name.starts_with(crate::engine::energy::SPECTRUM))
            && let Some((name, _)) = structure.next()
        {
            found.push(format!(
                "the incident spectrum is refined together with the structure ({name}) of the only \
                 phase of the pattern: it can take up the intensities, and from two terms on an \
                 overall displacement parameter looks just like it; better refine it on a \
                 standard of known structure and fix it"
            ));
        }
        found
    }

    pub fn textures(&self, params: &Params) -> Result<Vec<Texture>, EngineError> {
        let found = self.terms.textures(&self.values(params)?.terms).into_iter();
        let found = found.filter(|(phase, _)| !self.phases[*phase].extracted);
        let named = found.map(|(phase, distribution)| Texture {
            phase: self.setup.phases[phase].name.clone(),
            distribution,
        });
        Ok(named.collect())
    }

    /// Whether a parameter belongs to the structure rather than to the measurement.
    pub fn is_structural(&self, name: &str) -> bool {
        matches!(
            self.entries.get(name).map(|entry| entry.slot),
            Some(
                Slot::Lattice(..)
                    | Slot::Coordinate(..)
                    | Slot::Occupancy(..)
                    | Slot::UIso(..)
                    | Slot::UAniso(..)
                    | Slot::Wave(..)
                    | Slot::Moment(..)
                    | Slot::Radius(..)
                    | Slot::Shell(..)
                    | Slot::Fault(..)
                    | Slot::Amplitude(_)
            )
        )
    }

    /// The error for a name that is not a parameter.
    pub fn missing(&self, name: &str) -> EngineError {
        self.symmetry(name).map_or_else(
            || EngineError::UnknownParameter(name.to_owned()),
            EngineError::Symmetry,
        )
    }

    /// What the space group does to a cell length, angle or coordinate that has no entry.
    fn symmetry(&self, name: &str) -> Option<String> {
        const CELL: [&str; 6] = ["a", "b", "c", "alpha", "beta", "gamma"];
        let (phase, rest) = name.split_once('/')?;
        let p = (self.setup.phases.iter()).position(|other| other.name == phase)?;
        let (model, structure) = (&self.phases[p], &self.setup.phases[p].structure);
        if let Some((value, sources)) = model.waves.as_ref().and_then(|w| w.absent(rest)) {
            let sources = sources.iter().map(|source| format!("{phase}/{source}"));
            return Some(governed(name, value, &sources.collect::<Vec<_>>()));
        }
        let (value, sources): (f64, Vec<String>) = if let Some((label, axis)) = rest.split_once('/')
        {
            let mut sites = self.setup.phases[p].atoms().iter();
            let s = sites.position(|site| site.site_id.replace('/', "_") == label)?;
            if let Some(component) = COMPONENTS.iter().position(|other| *other == axis) {
                let Some(tensors) = &model.sites[s].tensors else {
                    return Some(format!("{phase}/{label} is isotropic and has uiso alone"));
                };
                let moving = (tensors.iter())
                    .filter(|(_, tensor)| tensor[component] != 0.0)
                    .map(|(free, _)| format!("{phase}/{label}/{}", COMPONENTS[*free]));
                return Some(governed(name, 0.0, &moving.collect::<Vec<_>>()));
            }
            if axis == "uiso" {
                return Some(format!(
                    "{phase}/{label} is anisotropic and has u11 to u12 instead"
                ));
            }
            let axis = AXES.iter().position(|other| *other == axis)?;
            let moving = (model.sites[s].directions.iter())
                .filter(|(_, direction)| direction[axis] != 0.0)
                .map(|(free, _)| format!("{phase}/{label}/{}", AXES[*free]));
            (structure.sites[s].fractional_xyz[axis], moving.collect())
        } else {
            let row = CELL.iter().position(|other| *other == rest)?;
            let values = model.lattice.values_from_cell(structure.cell).ok()?;
            let jacobian = model.lattice.cell_jacobian(&values).ok()?;
            let slopes = &jacobian[row * values.len()..(row + 1) * values.len()];
            let moving = (model.lattice_names.iter().zip(slopes))
                .filter(|(_, slope)| **slope != 0.0)
                .map(|(name, _)| name.clone());
            (self.setup.phases[p].cell()[row], moving.collect())
        };
        Some(governed(name, value, &sources))
    }

    fn lattice_values(&self, phase: usize, params: &Params) -> Result<Vec<f64>, EngineError> {
        self.phases[phase]
            .lattice_names
            .iter()
            .map(|name| value(params, name))
            .collect()
    }

    fn values(&self, params: &Params) -> Result<Values, EngineError> {
        let all = |parameters: &[Parameter]| {
            let names = parameters.iter().map(|p| value(params, &p.name));
            names.collect::<Result<Vec<_>, _>>()
        };
        Ok(Values {
            terms: all(&self.terms.parameters)?,
            shapes: (self.shapes.iter())
                .map(|shape| all(&shape.parameters()))
                .collect::<Result<_, _>>()?,
        })
    }

    /// Limits the fit must respect: the lattice range the reflections were generated for, and
    /// what the terms and the shapes declare.
    pub fn limits(&self, name: &str, params: &Params) -> Result<[f64; 2], EngineError> {
        Ok(match self.entries.get(name).map(|e| e.slot) {
            Some(Slot::Lattice(p, j)) => {
                let bounds = self.lattice_bounds(p, params)?;
                [bounds.lower[j], bounds.upper[j]]
            }
            Some(Slot::Wavelength(line)) => self.wavelength_bounds(line, params)?,
            Some(Slot::Wave(p, i)) => self.wave_bounds(p, i, params)?,
            Some(Slot::Moment(p, i)) => self.own_parameter(p, i).limits,
            Some(Slot::Term(i)) => self.terms.parameters[i].limits,
            Some(Slot::Fault(p, i)) => {
                let own = self.setup.phases[p].faults.as_ref();
                own.map_or([f64::NEG_INFINITY, f64::INFINITY], |own| {
                    own.parameters()[i].2
                })
            }
            Some(Slot::Shape(n)) => {
                let (k, i) = self.of_shapes[n][0];
                self.shapes[k].parameters()[i].limits
            }
            Some(Slot::BackgroundPart(k, i)) => {
                self.setup.background_parts[k].parameters()[i].limits
            }
            Some(Slot::UIso(..) | Slot::Occupancy(..)) => {
                let asked = match params[name].state {
                    State::Free { min, .. } => min.unwrap_or(0.0),
                    State::Tied(ref formula) => formula.limits()[0].unwrap_or(0.0),
                    State::Fixed => 0.0,
                };
                [asked.min(0.0), f64::INFINITY]
            }
            Some(Slot::Scale(_) | Slot::Radius(..)) => [0.0, f64::INFINITY],
            _ => [f64::NEG_INFINITY, f64::INFINITY],
        })
    }

    pub fn may_go_below_zero(&self, name: &str) -> bool {
        matches!(
            self.entries.get(name),
            Some(Entry {
                slot: Slot::UIso(..) | Slot::Occupancy(..),
                ..
            })
        )
    }

    /// The line whose parameter moves `line`: its own, or the first.
    fn mover(&self, line: usize) -> usize {
        match self.entries.contains_key(&wavelength_name(line)) {
            true => line,
            false => 0,
        }
    }

    /// The names of the parameters that move the emission lines, or `None` where a line has a
    /// given wavelength.
    pub fn wavelengths(&self) -> Option<Vec<String>> {
        let movers = (0..self.setup.lines.len()).map(|line| wavelength_name(self.mover(line)));
        movers
            .map(|name| self.entries.contains_key(&name).then_some(name))
            .collect()
    }

    /// The emission lines at the refined wavelengths.
    pub fn lines(&self, params: &Params) -> Result<Vec<Line>, EngineError> {
        let given = &self.setup.lines;
        let lines = given.iter().enumerate().map(|(index, line)| {
            let mover = self.mover(index);
            let name = wavelength_name(mover);
            let factor = match self.entries.contains_key(&name) {
                true => value(params, &name)? / given[mover].wavelength,
                false => 1.0,
            };
            Ok(line.scaled(factor))
        });
        lines.collect()
    }

    /// The intensity of every emission line over that of the first.
    fn shares(&self, params: &Params) -> Result<Vec<f64>, EngineError> {
        let given = &self.setup.lines;
        let shares = given.iter().enumerate().map(|(index, line)| {
            let name = crate::engine::LineRatio::name(index);
            match self.entries.contains_key(&name) {
                true => value(params, &name),
                false => Ok(line.weight / given[0].weight),
            }
        });
        shares.collect()
    }

    /// Between which the wavelength of a line may move. As for the cell a fixed one has a range
    /// too, so that a calculation and a refinement take the same reflections.
    fn wavelength_bounds(&self, line: usize, params: &Params) -> Result<[f64; 2], EngineError> {
        let now = self.lines(params)?[line].wavelength;
        let name = wavelength_name(line);
        if !self.entries.contains_key(&name) {
            return Ok([now; 2]);
        }
        let mut bounds = [now * (1.0 - LATTICE_RANGE), now * (1.0 + LATTICE_RANGE)];
        if let State::Free { min, max } = params[&name].state {
            bounds = [min.unwrap_or(bounds[0]), max.unwrap_or(bounds[1])];
        }
        Ok(bounds)
    }

    /// The least and the largest factor that a wavelength may change by.
    fn wavelength_reach(&self, params: &Params) -> Result<[f64; 2], EngineError> {
        let lines = self.lines(params)?;
        let mut reach = [f64::INFINITY, 0.0_f64];
        for line in 0..lines.len() {
            let mover = self.mover(line);
            let [low, high] = self.wavelength_bounds(mover, params)?;
            let now = lines[mover].wavelength;
            reach = [reach[0].min(low / now), reach[1].max(high / now)];
        }
        Ok(reach)
    }

    fn own_parameter(&self, p: usize, i: usize) -> &Own {
        let own = self.phases[p].waves.iter().flat_map(|w| w.own()).nth(i);
        own.expect("a slot of the waves")
    }

    /// Between which a component of a propagation vector may move.
    fn wave_bounds(&self, p: usize, i: usize, params: &Params) -> Result<[f64; 2], EngineError> {
        let own = self.own_parameter(p, i);
        let mut bounds = own.limits;
        let name = format!("{}/{}", self.setup.phases[p].name, own.name);
        if let State::Free { min, max } = params[&name].state {
            bounds = [min.unwrap_or(bounds[0]), max.unwrap_or(bounds[1])];
        }
        Ok(bounds)
    }

    /// The values of [`Waves::own`].
    fn own(&self, p: usize, params: &Params) -> Result<Vec<f64>, EngineError> {
        let own = self.phases[p].waves.iter().flat_map(|w| w.own());
        own.map(|own| {
            value(
                params,
                &format!("{}/{}", self.setup.phases[p].name, own.name),
            )
        })
        .collect()
    }

    fn indices(&self, p: usize, params: &Params) -> Result<Vec<[f64; 3]>, EngineError> {
        Ok(self.phases[p].indices(&self.own(p, params)?))
    }

    /// Angles of moments that mean nothing at these values.
    pub fn idle(&self, params: &Params) -> Result<Vec<String>, EngineError> {
        let mut found = Vec::new();
        for (p, phase) in self.phases.iter().enumerate() {
            if let Some(waves) = &phase.waves {
                let idle = waves.idle(self.cell(p, params)?, &self.own(p, params)?)?;
                let names = idle.iter().map(|own| &own.name);
                found.extend(names.map(|name| format!("{}/{name}", self.setup.phases[p].name)));
            }
        }
        Ok(found)
    }

    /// Furthest (Å⁻¹) the bounds let every propagation vector move, in any cell of `corners`.
    fn wave_reach(
        &self,
        p: usize,
        params: &Params,
        corners: &[[f64; 6]],
    ) -> Result<Vec<f64>, EngineError> {
        let Some(waves) = &self.phases[p].waves else {
            return Ok(Vec::new());
        };
        let own = self.own(p, params)?;
        let mut reach = vec![0.0; waves.wave_count()];
        for i in (0..own.len()).filter(|&i| waves.own()[i].kind != Kind::Coefficient) {
            let [low, high] = self.wave_bounds(p, i, params)?;
            let step = (own[i] - low).abs().max((high - own[i]).abs());
            for (wave, reach) in reach.iter_mut().enumerate() {
                let moved = waves.wave_by(wave, i).map(|v| v * step);
                let lengths = corners
                    .iter()
                    .map(|&cell| Metric::new(cell).q_squared(moved).0);
                *reach += lengths.fold(0.0, f64::max).sqrt();
            }
        }
        Ok(reach)
    }

    fn sites(&self, p: usize, params: &Params) -> Result<Vec<SiteNow>, EngineError> {
        let sites = (self.coordinates(p, params)?.into_iter())
            .zip(self.site_values(p, params, "occ")?)
            .zip(self.displacements(p, params)?);
        let sites = sites.map(|((position, occupancy), displacement)| SiteNow {
            position,
            occupancy,
            displacement,
        });
        Ok(sites.collect())
    }

    /// Of every site of a modulated phase the filled part and its displacements along the waves.
    fn seen(
        &self,
        p: usize,
        params: &Params,
    ) -> Result<Option<Vec<crate::engine::modulated::AlongWave>>, EngineError> {
        let Some(waves) = &self.phases[p].waves else {
            return Ok(None);
        };
        let sites = self.sites(p, params)?;
        let seen = waves.seen(self.cell(p, params)?, &sites, &self.own(p, params)?);
        seen.map_err(|error| unsupported(format!("{}: {error}", self.setup.phases[p].name)))
    }

    /// The magnetic or modulated structure; `None` for a phase without one.
    fn waves(&self, p: usize, params: &Params) -> Result<Option<Now>, EngineError> {
        let Some(waves) = &self.phases[p].waves else {
            return Ok(None);
        };
        let sites = self.sites(p, params)?;
        let made = waves.at(self.cell(p, params)?, &sites, &self.own(p, params)?);
        made.map(Some)
            .map_err(|error| unsupported(format!("{}: {error}", self.setup.phases[p].name)))
    }

    /// Names of the cell lengths of all phases.
    pub fn cell_lengths(&self) -> impl Iterator<Item = &str> {
        let phases = match self.terms.list() {
            None => self.phases.as_slice(),
            Some(_) => &[],
        };
        let names = phases.iter().flat_map(|phase| &phase.lattice_names);
        let length = |name: &&str| ["/a", "/b", "/c"].iter().any(|end| name.ends_with(end));
        names.map(String::as_str).filter(length)
    }

    fn lattice_bounds(&self, phase: usize, params: &Params) -> Result<Bounds, EngineError> {
        let model = &self.phases[phase];
        let values = self.lattice_values(phase, params)?;
        let mut bounds = model.lattice.around(&values, LATTICE_RANGE, 1.0);
        for (j, name) in model.lattice_names.iter().enumerate() {
            if let State::Free { min, max } = params[name].state {
                bounds.lower[j] = min.unwrap_or(bounds.lower[j]);
                bounds.upper[j] = max.unwrap_or(bounds.upper[j]);
            }
        }
        bounds.check(&model.lattice, &values)?;
        Ok(bounds)
    }

    /// The lines, and 2θ, of the shortest d-spacing that comes within `margin` of the data: above
    /// the largest angle or energy, or before the first time.
    fn edge(&self, params: &Params, margin: f64) -> Result<(Vec<Line>, f64), EngineError> {
        let x = &self.setup.data.two_theta;
        let mut lines = self.lines(params)?;
        let Some(bank) = self.terms.bank() else {
            return Ok((lines, (x[x.len() - 1] + margin).min(HIGHEST)));
        };
        let values = self.values(params)?;
        let ends = [x[0], x[x.len() - 1]];
        let d = bank.shortest(ends, margin, self.terms.of_bank(&values.terms))?;
        for line in &mut lines {
            line.wavelength = bank.wavelength(d);
        }
        Ok((lines, bank.two_theta()))
    }

    /// Every reflection any emission line can bring up to `edge` within the lattice bounds.
    fn generate(
        &mut self,
        params: &Params,
        (lines, high): (&[Line], f64),
    ) -> Result<(), EngineError> {
        let shortest = lines
            .iter()
            .map(|l| l.wavelength)
            .fold(f64::INFINITY, f64::min);
        let [least, _] = self.wavelength_reach(params)?;
        let shortest = shortest * least;
        for p in 0..self.phases.len() {
            if self.phases[p].stack.is_some() {
                let (step, points) = self.grid(params, p, (lines, high, shortest))?;
                let slow = self.slow_layers(params, p, (high, shortest))?;
                let model = &mut self.phases[p];
                model.multiplicity = vec![1; points.len()];
                model.hkl = points;
                if let Some(stack) = &mut model.stack {
                    stack.step = step;
                    stack.slow = slow;
                }
                continue;
            }
            let bounds = self.lattice_bounds(p, params)?;
            let values = self.lattice_values(p, params)?;
            let model = &self.phases[p];
            let cell = model.lattice.to_cell(&values)?;
            let corners = bounds.corners().map(|values| {
                let cell = model.lattice.to_cell(&values)?;
                Ok(cell_array(&cell))
            });
            let corners = corners.collect::<Result<Vec<_>, EngineError>>()?;
            let group = model.lattice.space_group();
            let cell = cell_array(&cell);
            let (mut hkl, mut multiplicity) = match &model.waves {
                Some(waves) if !waves.nuclear() => (Vec::new(), Vec::new()),
                _ => reflections(group, cell, &corners, shortest, high)?,
            };
            let mut satellites = Vec::new();
            if let Some(now) = self.waves(p, params)? {
                let order = model.waves.as_ref().map_or(0, Waves::highest_order);
                let reach = self.wave_reach(p, params, &corners)?;
                let reach = f64::from(order) * reach.into_iter().fold(0.0, f64::max);
                let least = smallest_spacing(cell, &corners, shortest, high)?;
                satellites = now.reflections((least.recip() + reach).recip())?;
                let own = self.own(p, params)?;
                let waves = self.phases[p].waves.as_ref();
                satellites.retain(|satellite| {
                    satellite.spacing < LONGEST
                        && waves.is_none_or(|waves| waves.is_of_lattice(satellite, &own))
                });
                multiplicity.extend(satellites.iter().map(|s| s.multiplicity as usize));
            }
            let model = &mut self.phases[p];
            model.hkl = std::mem::take(&mut hkl);
            model.satellites = satellites;
            model.multiplicity = multiplicity;
            if let Some(fixed) = &model.fixed {
                let listed = model.hkl.iter().map(|&hkl| fixed.get(hkl));
                model.listed = listed.collect::<Result<_, _>>()?;
            }
            self.phases[p].arms = self.arms(p, params)?;
        }
        let limits = (0..self.phases.len()).map(|p| self.least_spacings(p));
        if limits.flatten().any(|limit| limit.is_some()) {
            let keep: Vec<_> = (0..self.phases.len()).map(|p| self.wanted(p)).collect();
            self.retain(&keep);
        }
        Ok(())
    }

    /// Of the main reflections, of what the moments scatter, which are satellites even at a main
    /// reflection, and of the satellites of a modulated phase.
    fn least_spacings(&self, p: usize) -> [Option<f64>; 3] {
        let all = SmallestSpacing::of(self.setup, p);
        let magnetic = SmallestMagneticSpacing::of(self.setup, p);
        let modulated = SmallestSatelliteSpacing::of(self.setup, p);
        [None, magnetic, modulated].map(|own| all.into_iter().chain(own).reduce(f64::max))
    }

    /// The reflections that the smallest spacings leave in. The cell and the waves are those
    /// given, for with refined ones a reflection near the limit could come and go.
    fn wanted(&self, p: usize) -> Vec<bool> {
        let phase = &self.phases[p];
        let most =
            (self.least_spacings(p)).map(|d| d.map_or(f64::INFINITY, |d| (1.0 + 1.0e-9) / (d * d)));
        let metric = Metric::new(self.setup.phases[p].cell());
        let own = phase.waves.iter().flat_map(|waves| waves.own());
        let own: Vec<f64> = own.map(|own| own.default).collect();
        let indices = phase.indices(&own).into_iter().enumerate();
        let is_modulated = matches!(phase.waves, Some(Waves::Modulated(_)));
        let kind = |r: usize| match r.checked_sub(phase.hkl.len()) {
            Some(own) if is_modulated && phase.satellites[own].order == 0 => 0,
            Some(_) if is_modulated => 2,
            Some(_) => 1,
            None => 0,
        };
        indices
            .map(|(r, hkl)| metric.q_squared(hkl).0 <= most[kind(r)])
            .collect()
    }

    fn arms(&self, p: usize, params: &Params) -> Result<Vec<Vec<Arm>>, EngineError> {
        let phase = &self.phases[p];
        let Some(Waves::Magnetic(waves)) = &phase.waves else {
            return Ok(Vec::new());
        };
        let indices = phase.indices(&self.own(p, params)?);
        let whole = |q: [f64; 3]| {
            let near = q.map(f64::round);
            let is_whole = (0..3).all(|i| (q[i] - near[i]).abs() < 1.0e-6);
            is_whole.then(|| near.map(|v| v as i32))
        };
        let equivalents = |hkl: [i32; 3], rotations: &[[[i32; 3]; 3]]| -> HashSet<[i32; 3]> {
            let turned = rotations.iter().flat_map(|r| {
                let one: [i32; 3] = std::array::from_fn(|j| (0..3).map(|i| hkl[i] * r[i][j]).sum());
                [one, one.map(|v| -v)]
            });
            turned.collect()
        };
        let own = phase.lattice.space_group().rotations();
        let mut nuclear = HashMap::new();
        for (n, &hkl) in phase.hkl.iter().enumerate() {
            nuclear.extend(equivalents(hkl, own).into_iter().map(|hkl| (hkl, n)));
        }
        let mut arms = vec![Vec::new(); phase.count()];
        for i in phase.hkl.len()..phase.count() {
            let Some(hkl) = whole(indices[i]) else {
                continue;
            };
            let mut both: BTreeMap<usize, f64> = BTreeMap::new();
            for hkl in equivalents(hkl, &waves.rotations) {
                if let Some(&n) = nuclear.get(&hkl) {
                    *both.entry(n).or_default() += 1.0;
                }
            }
            for (n, count) in both {
                let [of_n, of_i] = [n, i].map(|r| phase.multiplicity[r] as f64);
                let hkl = indices[if of_n < of_i { n } else { i }];
                for (r, other, of) in [(n, i, of_n), (i, n, of_i)] {
                    arms[r].push(Arm {
                        share: count / of,
                        other: Some(other),
                        hkl,
                        domain: None,
                    });
                }
            }
        }
        for (arms, hkl) in arms.iter_mut().zip(indices) {
            Arm::complete(arms, hkl);
        }
        Ok(arms)
    }

    /// Keep the marked reflections, one list per phase.
    fn retain(&mut self, keep: &[Vec<bool>]) {
        for (phase, keep) in self.phases.iter_mut().zip(keep) {
            fn only<T>(values: &mut Vec<T>, keep: &[bool]) {
                let mut flags = keep.iter();
                values.retain(|_| *flags.next().expect("same length"));
            }
            let (nuclear, satellites) = keep.split_at(phase.hkl.len());
            only(&mut phase.hkl, nuclear);
            only(&mut phase.satellites, satellites);
            only(&mut phase.multiplicity, keep);
            if !phase.arms.is_empty() {
                only(&mut phase.arms, keep);
                let places = keep.iter().scan(0, |next, &kept| {
                    let place = *next;
                    *next += usize::from(kept);
                    Some(kept.then_some(place))
                });
                let places: Vec<_> = places.collect();
                for arm in phase.arms.iter_mut().flatten() {
                    arm.other = arm.other.and_then(|r| places[r]);
                }
            }
            if phase.fixed.is_some() {
                only(&mut phase.listed, keep);
            }
        }
    }

    /// `slopes` gives the derivatives of a parameter by the free ones.
    pub fn with_steps(mut self, slopes: impl Fn(&str) -> Vec<f64>) -> Self {
        for (phase, given) in self.phases.iter_mut().zip(&self.setup.phases) {
            let own = phase.waves.iter().flat_map(|waves| waves.own());
            let slopes: Vec<_> = own
                .map(|own| slopes(&format!("{}/{}", given.name, own.name)))
                .collect();
            let count = slopes.first().map_or(0, Vec::len);
            let moving = (0..count).filter(|&free| slopes.iter().any(|by| by[free] != 0.0));
            let moving: Vec<_> = moving.collect();
            // Incommensurate with each other, so that no two free parameters make up for another.
            let step = |by: &Vec<f64>| {
                let parts = moving.iter().enumerate();
                let parts = parts.map(|(n, &free)| by[free] * 1.0e-3 / (1.0 + n as f64).sqrt());
                parts.sum()
            };
            phase.steps = slopes.iter().map(step).collect();
        }
        self
    }

    /// The reflections the structures put into the data, tails from outside included; of an
    /// extracted phase the ones whose reference line lies inside the data and whose intensity the
    /// data can determine. And the nodes for the peak widths at `params`.
    pub fn with_reflections(self, params: &Params) -> Result<Self, EngineError> {
        self.with_tails_to(TAIL, params)
    }

    /// The same to calculate with intensities that were extracted before.
    pub fn with_known_reflections(
        mut self,
        params: &Params,
        extracted: &[Extracted],
    ) -> Result<Self, EngineError> {
        for one in extracted {
            let own = self.known.entry(one.phase.clone()).or_default();
            own.insert(extracted::key(one.hkl));
            let beyond = self.beyond_short_end(one.position);
            self.known_beyond = self.known_beyond.max(beyond);
        }
        self.with_reflections(params)
    }

    /// Tells the peak shapes where the data end.
    fn hold_shapes(&mut self, params: &Params) -> Result<(), EngineError> {
        if self.shapes.is_empty() {
            return Ok(());
        }
        let ends = match self.terms.bank() {
            None => {
                let zero = value(params, "pattern/zero")?;
                self.ends = data_ends(self.setup).map(|end| end - zero);
                self.ends
            }
            Some(_) if !self.has_shape() => return Ok(()),
            Some(bank) => {
                let values = self.values(params)?;
                let own = self.terms.of_bank(&values.terms);
                bank.places(data_ends(self.setup), own)?
            }
        };
        for shape in &mut self.shapes {
            shape.hold_beyond(ends);
        }
        Ok(())
    }

    /// `limit` is what [`TAIL`] is.
    fn with_tails_to(mut self, limit: f64, params: &Params) -> Result<Self, EngineError> {
        // The rules are checked at the ends.
        self.hold_shapes(params)?;
        self.check_conditions(params)?;
        let structural = self.phases.iter().any(|phase| !phase.extracted);
        if self.terms.list().is_some() {
            if self.phases.iter().any(|phase| phase.extracted) {
                return Err(unsupported(
                    "a list of intensities has none left to extract".into(),
                ));
            }
            return self.with_observations(params);
        }
        if self.terms.paired().is_some() {
            return match self.phases.iter().any(|phase| phase.extracted) {
                true => Err(unsupported("G(r) has no intensities to extract".into())),
                false => Ok(self),
            };
        }
        let x = &self.setup.data.two_theta;
        // The first margin, which the shift between a line's Bragg angle and its place stays below,
        // and the last.
        let (least, most) = match self.terms.bank() {
            None => (1.0, HIGHEST - x[x.len() - 1]),
            Some(bank) => {
                let edge = short_end(bank, x);
                (0.02 * edge, 0.5 * edge)
            }
        };
        // Steps of two, with every reflection inside, so that the set seldom follows the
        // intensities at `params`.
        let step = |distance: f64| (distance / least).log2().ceil().max(0.0) as usize;
        let groups = Groups::of(self.setup, limit);
        let mut margin = (least + self.known_beyond).min(most);
        if self.terms.bank().is_some() {
            let (lines, angle) = self.edge(params, 0.0)?;
            self.farthest = ((0.5 * angle).to_radians().sin() / lines[0].wavelength).powi(2);
        }
        for p in 0..self.phases.len() {
            self.phases[p].growth = self.growth(p, params)?;
        }
        let mut beside: Vec<_> = self
            .phases
            .iter()
            .map(|_| (Vec::new(), Vec::new()))
            .collect();
        let mut keep: Vec<Vec<bool>> = loop {
            let (lines, high) = self.edge(params, margin)?;
            self.generate(params, (&lines, high))?;
            // Twice, as lines get wider towards 180°.
            let reach = 2.0 * self.extracted_reach(params)?;
            if margin < reach.min(most) {
                margin = reach.min(most);
                continue;
            }
            if !structural {
                break vec![Vec::new(); self.phases.len()];
            }
            for (p, own) in beside.iter_mut().enumerate() {
                self.add_beside(p, params, own)?;
            }
            let outside = Outside::of(beside.iter().map(|(_, own)| &own[..]), &groups, step);
            let last = step(margin);
            let beyond = |from: usize| groups.size(outside.tails.iter().skip(from), outside.top);
            // What lies beyond the margin brings, over the data, about twice what its outer half
            // does; lines get wider towards 180°.
            let unlisted = match margin < most {
                true if outside.counts.iter().skip(last).sum::<usize>() < 10 => f64::INFINITY,
                true => 4.0 * beyond(last),
                false => 0.0,
            };
            let enough = (0..=last).find(|&k| beyond(k + 1) + unlisted <= 1.0);
            if let Some(kept) = enough.or((margin >= most).then_some(last + 1)) {
                let within = |of: &Vec<f64>| of.iter().map(|&far| step(far) <= kept).collect();
                break outside.distances.iter().map(within).collect();
            }
            margin = (2.0 * margin).min(most);
        };
        for (p, keep) in keep.iter_mut().enumerate() {
            let phase = &self.phases[p];
            if phase.extracted {
                let distances = self.widths_beside(p, params)?;
                // Of a Gaussian this far outside the data has 1 % of its area.
                let determined = distances.iter().map(|[reference, _]| *reference <= 1.0);
                let determined: Vec<bool> = determined.collect();
                let indices = self.indices(p, params)?;
                let taken = match self.known.get(&self.setup.phases[p].name) {
                    Some(known) => {
                        let known = |hkl: &[f64; 3]| known.contains(&extracted::key(*hkl));
                        indices.iter().map(known).collect()
                    }
                    None => determined.clone(),
                };
                let beside = indices.into_iter().zip(distances).zip(&determined);
                let beside = beside.filter(|((_, [_, any]), kept)| *any <= 2.0 && !**kept);
                let beside = beside.map(|((hkl, _), _)| hkl).collect();
                let first = self.first_there(p, params)?;
                let own = taken.into_iter().zip(first.iter().enumerate());
                *keep = own
                    .map(|(taken, (r, &first))| taken && first == r)
                    .collect();
                let phase = &mut self.phases[p];
                phase.beside = beside;
                phase.joined.clear();
                for (r, first) in first
                    .into_iter()
                    .enumerate()
                    .filter(|(r, first)| r != first)
                {
                    match phase.hkl.get(first) {
                        Some(&hkl) => _ = phase.joined.insert(hkl),
                        None => phase.multiplicity[first] += phase.multiplicity[r],
                    }
                }
                continue;
            }
            let kept = keep.clone();
            for (arms, _) in phase.arms.iter().zip(kept).filter(|(_, kept)| *kept) {
                let others = arms.iter().filter_map(|arm| arm.other);
                others.for_each(|other| keep[other] = true);
            }
        }
        self.retain(&keep);
        for p in 0..self.phases.len() {
            if self.phases[p].fixed.is_none() || self.phases[p].extracted {
                continue;
            }
            let inside = self.inside(p, params)?;
            let phase = &mut self.phases[p];
            let reflections = phase.hkl.iter().zip(&phase.listed).zip(inside);
            phase.lacking = reflections
                .filter(|((_, listed), inside)| *inside && listed.is_none())
                .map(|((hkl, _), _)| *hkl)
                .collect();
        }
        self.with_nodes(params)
    }

    /// The same with every phase extracted.
    pub fn with_observed_reflections(mut self, params: &Params) -> Result<Self, EngineError> {
        for (phase, own) in self.phases.iter_mut().zip(&self.setup.phases) {
            if phase.stack.is_some() {
                return Err(unsupported(format!(
                    "{}: a phase with stacking faults has no reflections to extract",
                    own.name
                )));
            }
            phase.extracted = true;
        }
        self.with_reflections(params)
    }

    /// By reflection, the first one of the phase that the Laue class puts at its place, which can be
    /// another for a magnetic one: the data have the sum of the two alone.
    fn first_there(&self, p: usize, params: &Params) -> Result<Vec<usize>, EngineError> {
        let phase = &self.phases[p];
        let own = self.own(p, params)?;
        // A refined propagation vector must not take them apart either.
        let mut moved = own.clone();
        for (value, step) in moved.iter_mut().zip(&phase.steps) {
            *value += step;
        }
        let rotations = phase.lattice.space_group().rotations();
        let key = |q: [f64; 3]| {
            let images = rotations.iter().flat_map(|r| {
                let turned: [f64; 3] =
                    std::array::from_fn(|j| (0..3).map(|i| q[i] * f64::from(r[i][j])).sum());
                [1.0, -1.0].map(|sign| turned.map(|v| (sign * v * 1.0e6).round() as i64))
            });
            images.max()
        };
        let mut seen = HashMap::new();
        let both = phase.indices(&own).into_iter().zip(phase.indices(&moved));
        let first = both.enumerate();
        let first = first.map(|(r, (now, then))| *seen.entry((key(now), key(then))).or_insert(r));
        Ok(first.collect())
    }

    /// Refuses a table of a form factor that ends before a magnetic reflection inside the data.
    fn check_magnetic_tables(
        &self,
        p: usize,
        d: &[f64],
        params: &Params,
    ) -> Result<(), EngineError> {
        let phase = &self.setup.phases[p];
        if phase.magnetic_tables().is_empty() {
            return Ok(());
        }
        let list = self.terms.list().is_some();
        let mut seen = vec![list; d.len()];
        if !list {
            for l in 0..self.setup.lines.len() {
                let inside = self.inside_by(p, l, params)?;
                seen.iter_mut().zip(inside).for_each(|(a, b)| *a |= b);
            }
        }
        let magnetic = d.iter().zip(seen).skip(self.phases[p].hkl.len());
        let s = magnetic.filter(|(_, seen)| *seen).map(|(d, _)| 0.5 / d);
        phase.check_magnetic_tables(&s.collect::<Vec<_>>())
    }

    /// By reflection, whether its reference line lies inside the data.
    fn inside(&self, p: usize, params: &Params) -> Result<Vec<bool>, EngineError> {
        self.inside_by(p, 0, params)
    }

    /// The same for line `l` of the radiation.
    fn inside_by(&self, p: usize, l: usize, params: &Params) -> Result<Vec<bool>, EngineError> {
        let line = self.lines(params)?[l];
        let x = &self.setup.data.two_theta;
        let inside = x[0]..=x[x.len() - 1];
        let values = self.values(params)?;
        let indices = self.indices(p, params)?;
        let (d, _) = spacing(&self.phases[p], &self.lattice_values(p, params)?, &indices)?;
        let cell = self.cell(p, params)?;
        let observed = |(r, &d): (usize, &f64)| {
            self.ray(p, (indices[r], self.kind(p, r)), cell, (l, line), d)
                .and_then(|ray| self.place(ray, &values))
                .is_some_and(|t| inside.contains(&t.position))
        };
        Ok(d.iter().enumerate().map(observed).collect())
    }

    fn beyond_short_end(&self, position: f64) -> f64 {
        let x = &self.setup.data.two_theta;
        match self.terms.bank() {
            Some(bank) if bank.grows_with_spacing() => x[0] - position,
            _ => position - x[x.len() - 1],
        }
    }

    /// How far beyond the end of the data an extracted reflection may lie and still take part.
    fn extracted_reach(&self, params: &Params) -> Result<f64, EngineError> {
        let bank = self.terms.bank();
        let x = &self.setup.data.two_theta;
        let values = self.values(params)?;
        let line = self.lines(params)?[0];
        let mut reach = 0.0f64;
        let phases = self.phases.iter().enumerate();
        for (p, phase) in phases.filter(|(_, phase)| phase.extracted) {
            let indices = self.indices(p, params)?;
            let (d, _) = spacing(phase, &self.lattice_values(p, params)?, &indices)?;
            let cell = self.cell(p, params)?;
            for (r, &hkl) in indices.iter().enumerate() {
                let placed = self
                    .ray(p, (hkl, self.kind(p, r)), cell, (0, line), d[r])
                    .and_then(|ray| self.place(ray, &values));
                let arc = placed.map(|placed| self.arc(placed, &values)).transpose()?;
                let Some(arc) = arc.flatten() else { continue };
                let [low, high] = arc.body(bank.is_some());
                reach = reach.max(match bank {
                    // Widths go about with the time.
                    Some(bank) if bank.grows_with_spacing() => {
                        (high - arc.position + arc.wide()) * x[0] / arc.position
                    }
                    _ => arc.position - low + arc.wide(),
                });
            }
        }
        Ok(reach)
    }

    /// By reflection, how many of its widths [`Arc::body`] of the reference line and of the nearest
    /// of all lines lies outside the data.
    fn widths_beside(&self, p: usize, params: &Params) -> Result<Vec<[f64; 2]>, EngineError> {
        let x = &self.setup.data.two_theta;
        let (start, last) = (x[0], x[x.len() - 1]);
        let values = self.values(params)?;
        let indices = self.indices(p, params)?;
        let (d, _) = spacing(&self.phases[p], &self.lattice_values(p, params)?, &indices)?;
        let cell = self.cell(p, params)?;
        let pulsed = self.terms.bank().is_some();
        let mut all = vec![[f64::INFINITY; 2]; d.len()];
        for (l, &line) in self.lines(params)?.iter().enumerate() {
            for (r, distances) in all.iter_mut().enumerate() {
                let placed = self
                    .ray(p, (indices[r], self.kind(p, r)), cell, (l, line), d[r])
                    .and_then(|ray| self.place(ray, &values));
                let arc = placed.map(|placed| self.arc(placed, &values)).transpose()?;
                if let Some(arc) = arc.flatten() {
                    let [low, high] = arc.body(pulsed);
                    let outside = (low - last).max(start - high).max(0.0);
                    let widths = outside / arc.wide();
                    if l == 0 {
                        distances[0] = widths;
                    }
                    distances[1] = distances[1].min(widths);
                }
            }
        }
        Ok(all)
    }

    fn with_nodes(mut self, params: &Params) -> Result<Self, EngineError> {
        self.dense = self.dense(params, 1.0)?;
        self.nodes = Nodes::new(
            &self.setup.data.two_theta,
            Bins::of(self.setup),
            self.dense.count,
            &self.dense.points,
            sampling::unit_of(self.setup),
        )?;
        self.polynomials = OnceLock::new();
        let (x, w) = sampling::gauss_legendre(self.dense.layers);
        let layers = x.iter().zip(w).map(|(x, &w)| (0.5 * (1.0 + x), w));
        self.layers = layers.collect();
        Ok(self)
    }

    /// Shortest and longest d-spacing of every reflection over the corners of the lattice bounds.
    /// A longer wavelength counts as a shorter spacing.
    fn spacing_ranges(&self, p: usize, params: &Params) -> Result<Vec<[f64; 2]>, EngineError> {
        let bounds = self.lattice_bounds(p, params)?;
        let phase = &self.phases[p];
        let indices = self.indices(p, params)?;
        let (d, _) = spacing(phase, &self.lattice_values(p, params)?, &indices)?;
        let mut ranges: Vec<[f64; 2]> = d.into_iter().map(|d| [d, d]).collect();
        let mut corners = Vec::new();
        for values in bounds.corners() {
            let (d, _) = spacing(phase, &values, &indices)?;
            corners.push(cell_array(&phase.lattice.to_cell(&values)?));
            for (range, d) in ranges.iter_mut().zip(d) {
                *range = [range[0].min(d), range[1].max(d)];
            }
        }
        let reach = self.wave_reach(p, params, &corners)?;
        for (range, satellite) in ranges[phase.hkl.len()..].iter_mut().zip(&phase.satellites) {
            let orders = phase.waves.iter().flat_map(|waves| waves.orders(satellite));
            let reach: f64 = orders.map(|(wave, order)| order.abs() * reach[wave]).sum();
            *range = [
                (range[0].recip() + reach).recip(),
                (range[1].recip() - reach).max(LONGEST.recip()).recip(),
            ];
        }
        let [low, high] = self.wavelength_reach(params)?;
        for range in &mut ranges {
            *range = [range[0] / high, range[1] / low];
        }
        Ok(ranges)
    }

    /// Brings what is known of the phase's reflections, and of which, up to those it has now.
    fn add_beside(
        &mut self,
        p: usize,
        params: &Params,
        (of, known): &mut (Vec<[i32; 3]>, Vec<Beside>),
    ) -> Result<(), EngineError> {
        let phase = &mut self.phases[p];
        if phase.extracted {
            return Ok(());
        }
        // What satellites and layers give can change with the others there are.
        let is_alone = phase.waves.is_none() && phase.stack.is_none();
        if !is_alone || !phase.hkl.starts_with(of) {
            known.clear();
        }
        let first = known.len();
        let whole = (
            phase.hkl.clone(),
            phase.multiplicity.clone(),
            phase.listed.clone(),
        );
        phase.hkl.drain(..first);
        phase.multiplicity.drain(..first);
        phase.listed.drain(..first.min(whole.2.len()));
        known.extend(self.beside(p, params)?);
        let phase = &mut self.phases[p];
        (phase.hkl, phase.multiplicity, phase.listed) = whole;
        of.clone_from(&phase.hkl);
        Ok(())
    }

    fn beside(&self, p: usize, params: &Params) -> Result<Vec<Beside>, EngineError> {
        let x = &self.setup.data.two_theta;
        let (start, last) = (x[0], x[x.len() - 1]);
        let at = self.values(params)?;
        let lines = self.lines(params)?;
        let given = lines[0].weight;
        let shares = self.shares(params)?;
        let scales = (self.setup.phases.iter().zip(&self.phases))
            .map(|(phase, own)| match own.extracted {
                true => Ok(0.0),
                false => value(params, &format!("{}/scale", phase.name)),
            })
            .collect::<Result<Vec<_>, _>>()?;
        let blank = scales.iter().all(|&scale| scale == 0.0);
        let scale = if blank { 1.0 } else { scales[p].abs() };
        let cell = self.cell(p, params)?;
        let indices = self.indices(p, params)?;
        let (d, _) = spacing(&self.phases[p], &self.lattice_values(p, params)?, &indices)?;
        let structures = self.structures(p, &d, params, &[])?;
        let strength = |l: usize| &structures[self.phases[p].set[l]].intensity;
        let areas = self.phases[p].has_areas();
        let ranges = self.spacing_ranges(p, params)?;
        let one = |r: usize| -> Result<_, EngineError> {
            let [short, long] = ranges[r];
            let (mut distance, mut top) = (f64::INFINITY, 0.0f64);
            let mut tails = Vec::new();
            for (l, &line) in lines.iter().enumerate() {
                let ray_at = |d| self.ray(p, (indices[r], self.kind(p, r)), cell, (l, line), d);
                let place = |d| ray_at(d).map(|ray| self.unshifted(&ray, &at));
                // Where the bounds of the cell let the line go. Beyond 180° it does not exist.
                let (first, second) = match self.terms.bank() {
                    Some(bank) if bank.grows_with_spacing() => (short, long),
                    _ => (long, short),
                };
                let Some(lowest) = place(first) else {
                    continue;
                };
                if lowest <= last && place(second).is_none_or(|top| top >= start) {
                    distance = 0.0;
                }
                let Some(ray) = ray_at(d[r]) else {
                    continue;
                };
                let factor = match areas {
                    true => self.terms.unit().scaled(shares[l]),
                    false => {
                        let factor = self.held(self.terms.intensity(&ray, &at.terms), &ray);
                        let factor = factor.scaled(line.weight / given);
                        let arms = self.phases[p].arms.get(r).map_or(&[][..], Vec::as_slice);
                        (self.extinguish(factor, &ray, (r, arms), strength(l), &at)).factor
                    }
                };
                let area = scale * strength(l)[r].abs() * self.faded(factor, &ray).value;
                let Some(placed) = self.place(ray.clone(), &at) else {
                    continue;
                };
                let Some(arc) = self.arc(placed, &at)? else {
                    continue;
                };
                if start <= arc.low() && arc.high() <= last {
                    // No mixture of a Gaussian and a Lorentzian is lower.
                    let width = arc.mean() + arc.lowered;
                    let height = 2.0 * area / (std::f64::consts::PI * width);
                    top = top.max(height * self.excess(&ray, 0.0, &at)?);
                }
                let away = (arc.low() - last).max(start - arc.high()).max(0.0);
                distance = distance.min(away);
                if away > 0.0 {
                    // A Lorentzian this far from its centre.
                    let square = area * arc.mean() / (2.0 * std::f64::consts::PI)
                        * self.excess(&ray, away, &at)?;
                    tails.push((square, [arc.low(), arc.high()]));
                }
            }
            Ok(Beside {
                distance,
                top,
                tails,
            })
        };
        let all = execution().map_ordered(d.len(), 2 * RUN, one);
        all.into_iter().collect()
    }

    pub fn same_reflections(&self, other: &Self) -> bool {
        let mut pairs = self.phases.iter().zip(&other.phases);
        pairs.all(|(own, other)| {
            let grows_alike = (own.growth - other.growth).abs() <= 0.01 * own.growth;
            let step = |phase: &PhaseModel| phase.stack.as_ref().map(|stack| stack.step);
            grows_alike && step(own) == step(other) && own.labels().eq(other.labels())
        })
    }

    pub fn reflection_count(&self) -> usize {
        self.phases.iter().map(PhaseModel::count).sum()
    }

    /// Of the extracted phases.
    pub fn extracted_count(&self) -> usize {
        let extracted = self.phases.iter().filter(|phase| phase.extracted);
        extracted.map(PhaseModel::count).sum()
    }

    /// Whether every phase is.
    pub fn is_extraction(&self) -> bool {
        self.phases.iter().all(|phase| phase.extracted)
    }

    /// The names of the extracted phases.
    pub fn extracted_phases(&self) -> impl Iterator<Item = &str> {
        let own = self.setup.phases.iter().zip(&self.phases);
        own.filter(|(_, own)| own.extracted)
            .map(|(phase, _)| &*phase.name)
    }

    /// The intensities that are given, by phase; `None` for one that has those of its structure.
    fn given<'b>(&self, intensities: &Intensities<'b>) -> Vec<Option<Cow<'b, [f64]>>> {
        let (mut rest, all) = match *intensities {
            Intensities::Structure => (None, false),
            Intensities::Extracted(values) => (Some(values), false),
            Intensities::All(values) => (Some(values), true),
        };
        let of = self.phases.iter().map(|phase| {
            let count = phase.count();
            (all || phase.extracted).then(|| match &mut rest {
                None => Cow::Owned(vec![0.0; count]),
                Some(values) => {
                    let (own, others) = values.split_at(count);
                    *values = others;
                    Cow::Borrowed(own)
                }
            })
        });
        of.collect()
    }

    /// a, b, c (Å) and α, β, γ (degrees).
    pub(crate) fn cell(&self, phase: usize, params: &Params) -> Result<[f64; 6], EngineError> {
        let values = self.lattice_values(phase, params)?;
        let cell = self.phases[phase].lattice.to_cell(&values);
        Ok(cell_array(&cell.map_err(upstream)?))
    }

    /// Of reflection `r` of phase `p`.
    fn kind(&self, p: usize, r: usize) -> RayKind {
        let phase = &self.phases[p];
        match (&phase.waves, r.checked_sub(phase.hkl.len())) {
            (Some(waves), Some(own)) => waves.kind(&phase.satellites[own]),
            _ => RayKind::default(),
        }
    }

    /// A reflection of phase `p` at its Bragg angle; `None` when Bragg's law has no solution.
    fn ray(
        &self,
        p: usize,
        (hkl, kind): ([f64; 3], RayKind),
        cell: [f64; 6],
        (source, line): (usize, Line),
        d: f64,
    ) -> Option<Ray> {
        if let Some(bank) = self.terms.bank() {
            return Some(Ray {
                phase: p,
                hkl,
                kind,
                cell,
                line: Line {
                    wavelength: bank.wavelength(d),
                    ..line
                },
                source,
                two_theta: bank.two_theta(),
            });
        }
        let sine = line.wavelength / (2.0 * d);
        (sine < 1.0).then(|| Ray {
            phase: p,
            hkl,
            kind,
            cell,
            line,
            source,
            two_theta: (2.0 * sine.asin()).to_degrees(),
        })
    }

    fn growth(&self, p: usize, params: &Params) -> Result<f64, EngineError> {
        if self.phases[p].extracted || self.phases[p].has_areas() {
            return Ok(0.0);
        }
        let geometry = self.unit_cell(p, params)?.geometry().map_err(upstream)?;
        let own = self.displacements(p, params)?.into_iter();
        let least = own.map(|own| match own {
            Displacement::Isotropic(u) => u,
            Displacement::Anisotropic(tensor) => displacement::smallest(tensor, &geometry),
        });
        let least = least.reduce(f64::min).unwrap_or(0.0);
        let all = self.terms.displacement(p, &self.values(params)?.terms);
        Ok(2.0 * EIGHT_PI_SQUARED * (-least - all).max(0.0))
    }

    /// `factor` of a line that would be stronger than those in the data for no other reason than a
    /// displacement below zero. That stands for what the model lacks, as far as the data show it;
    /// going on, it could put millions of times the intensity beside them.
    fn held(&self, factor: Effect, ray: &Ray) -> Effect {
        let growth = self.phases[ray.phase].growth;
        let square =
            |two_theta: f64| ((0.5 * two_theta).to_radians().sin() / ray.line.wavelength).powi(2);
        let here = square(ray.two_theta);
        let is_bank = self.terms.bank().is_some();
        let end = if is_bank {
            self.farthest
        } else {
            square(self.ends[1])
        };
        if growth == 0.0 || here <= end {
            return factor;
        }
        let mut held = factor.scaled((growth * (end - here)).exp());
        if is_bank {
            held.by_wavelength += 2.0 * growth * here * held.value;
        } else {
            held.by_wavelength += 2.0 * growth * (here - end) * held.value;
            let slope = 0.5 * ray.two_theta.to_radians().sin().to_radians();
            held.by_two_theta -= growth * slope / ray.line.wavelength.powi(2) * held.value;
        }
        held
    }

    /// `factor` of a line that ends at [`HIGHEST`].
    fn faded(&self, mut factor: Effect, ray: &Ray) -> Effect {
        let x = &self.setup.data.two_theta;
        let left = (HIGHEST - ray.two_theta) / FADING;
        if self.terms.bank().is_some() || left >= 1.0 || x[x.len() - 1] > HIGHEST - FADING {
            return factor;
        }
        let left = left.max(0.0);
        let share = left * left * (3.0 - 2.0 * left);
        let slope = -6.0 * left * (1.0 - left) / FADING * factor.value;
        factor = factor.scaled(share);
        factor.by_two_theta += slope;
        factor
    }

    /// `None` where the profile shape is not defined.
    fn place(&self, ray: Ray, values: &Values) -> Option<Placed> {
        let shift = self.terms.shift(&ray, &values.terms);
        let position = self.base(&ray) + shift.value;
        let tails = self.terms.tails(&ray, &values.terms);
        let span = self.span(&ray, position, tails.as_ref(), values)?;
        Some(Placed {
            ray,
            shift,
            position,
            span,
            tails,
        })
    }

    /// What a line's place is counted from: its Bragg angle; for a bank the shift is all.
    fn base(&self, ray: &Ray) -> f64 {
        match self.terms.bank() {
            None => ray.two_theta,
            Some(_) => 0.0,
        }
    }

    /// Place of a line without what the specimen shifts.
    fn unshifted(&self, ray: &Ray, values: &Values) -> f64 {
        match self.terms.bank() {
            None => ray.two_theta,
            Some(_) => self.terms.shift(ray, &values.terms).value,
        }
    }

    /// Whether a peak shape is given, which has rules along the axis.
    fn has_shape(&self) -> bool {
        self.setup.shape.is_some() || self.setup.phases.iter().any(|phase| phase.shape.is_some())
    }

    /// What the rules of the peak shapes go by.
    fn along(&self, ray: &Ray) -> f64 {
        match self.terms.bank() {
            None => ray.two_theta,
            Some(bank) => bank.place(ray)[0],
        }
    }

    /// Over which the profile shape spreads a line at `position`; `None` where it is not defined.
    fn span(
        &self,
        ray: &Ray,
        position: f64,
        tails: Option<&Tails>,
        values: &Values,
    ) -> Option<[f64; 2]> {
        if let Some(bank) = self.terms.bank() {
            let around = match bank.pulse() {
                Some(pulse) => pulse.span(tails?)?,
                None => [0.0; 2],
            };
            return (position > 0.0).then(|| around.map(|part| position + part));
        }
        let inside = position > 0.0 && position < 180.0;
        let k = self.shape_of[ray.phase];
        let end = inside.then(|| self.shapes[k].end(ray.two_theta, &values.shapes[k]));
        (end.flatten()).map(|end| {
            let end = position + (end - ray.two_theta);
            [position.min(end), position.max(end)]
        })
    }

    /// Whether a line reaches the data with no more than its tail.
    fn is_beside(&self, ray: &Ray, values: &Values) -> bool {
        let x = &self.setup.data.two_theta;
        !(x[0]..=x[x.len() - 1]).contains(&self.unshifted(ray, values))
    }

    /// From all terms together: one alone may be negative. Those of the instrument are known for
    /// the range of the data; the powers of tan θ in them can go below zero far beyond it, which
    /// must not keep a parameter from its value.
    fn summed(&self, ray: &Ray, values: &Values) -> Widths {
        let mut widths = self.terms.widths(ray, &values.terms);
        let is_negative = widths.variance.value < 0.0 || widths.lorentzian.value < 0.0;
        if is_negative && self.is_beside(ray, values) {
            widths.variance = widths.variance.not_negative(0.0);
            widths.lorentzian = widths.lorentzian.not_negative(0.0);
        } else if is_negative {
            let narrowing = self.terms.narrowing(ray, &values.terms);
            let [variance, lorentzian, ..] = narrowing.map(|part| slack(&part));
            if widths.variance.value >= -variance {
                widths.variance = widths.variance.not_negative(variance);
            }
            if widths.lorentzian.value >= -lorentzian {
                widths.lorentzian = widths.lorentzian.not_negative(lorentzian);
            }
        }
        widths
    }

    fn not_positive(&self, ray: &Ray, what: &str, value: f64) -> EngineError {
        EngineError::Unsupported(format!("{}: {value:.3e}", self.in_total_below(ray, what)))
    }

    fn in_total_below(&self, ray: &Ray, what: &str) -> String {
        let phase = &self.setup.phases[ray.phase].name;
        let [h, k, l] = ray.hkl;
        format!("{phase}: the {what} of {h} {k} {l} and its equivalents is not positive in total")
    }

    /// Of a line without a place. Without this one in the data would only be left out.
    fn check_rates(&self, ray: &Ray, values: &Values) -> Result<(), EngineError> {
        let Some(tails) = self.terms.tails(ray, &values.terms) else {
            return Ok(());
        };
        let rates = [("rise", tails.rise.value), ("fall", tails.fall.value)];
        match rates.into_iter().find(|(_, rate)| *rate <= 0.0) {
            Some((what, rate)) if !self.is_beside(ray, values) => {
                Err(self.not_positive(ray, &format!("rate of {what}"), rate))
            }
            _ => Ok(()),
        }
    }

    /// Of a line at the angle of `ray`; `None` for one beside the data whose shape has no width.
    fn widths(&self, ray: &Ray, values: &Values) -> Result<Option<Widths>, EngineError> {
        let widths = self.summed(ray, values);
        let refuse = |what: &str, value: f64| Err(self.not_positive(ray, what, value));
        match (widths.variance.value, widths.lorentzian.value) {
            (variance, _) if variance < 0.0 => refuse("Gaussian variance", variance),
            (_, fwhm) if fwhm < 0.0 => refuse("Lorentzian width", fwhm),
            _ if self.is_beside(ray, values) => {
                let k = self.shape_of[ray.phase];
                let fwhm = self.shapes[k].fwhm(self.along(ray), &widths, &values.shapes[k]);
                Ok(fwhm.is_ok().then_some(widths))
            }
            _ => Ok(Some(widths)),
        }
    }

    /// [`Shape::excess`] of a line that is at the angle of `ray`.
    fn excess(&self, ray: &Ray, distance: f64, values: &Values) -> Result<f64, EngineError> {
        let k = self.shape_of[ray.phase];
        let widths = self.summed(ray, values);
        self.shapes[k].excess(distance, self.along(ray), &widths, &values.shapes[k])
    }

    /// `None` also as in [`Self::widths`].
    fn voigt(&self, ray: &Ray, values: &Values) -> Result<Option<Voigt>, EngineError> {
        let k = self.shape_of[ray.phase];
        match self.widths(ray, values)? {
            Some(widths) => self.shapes[k].voigt(self.along(ray), &widths, &values.shapes[k]),
            None => Ok(None),
        }
    }

    /// `None` as in [`Self::widths`].
    fn arc(&self, placed: Placed, values: &Values) -> Result<Option<Arc>, EngineError> {
        let Placed {
            ray,
            position,
            span,
            ..
        } = placed;
        let depth = self.terms.depth(&ray, &values.terms);
        let k = self.shape_of[ray.phase];
        let Some(widths) = self.widths(&ray, values)? else {
            return Ok(None);
        };
        let fwhm = self.shapes[k].fwhm(self.along(&ray), &widths, &values.shapes[k])?;
        let narrow = fwhm[0].min(fwhm[1]);
        Ok(Some(Arc {
            position,
            span,
            lowered: match self.terms.bank() {
                None => span[1] - span[0] + depth.as_ref().map_or(0.0, |(d, _)| d.reach().abs()),
                // The exponentials alone are at least as high as 1 over their decay times.
                Some(_) => 0.5 * std::f64::consts::PI * (span[1] - span[0]) / FALL,
            },
            fwhm,
            depth: depth.as_ref().map_or(0.0, |(depth, _)| depth.reach()),
            layers: depth.map_or(0.0, |(depth, _)| depth.layers(narrow)),
        }))
    }

    fn coordinates(&self, phase: usize, params: &Params) -> Result<Vec<[f64; 3]>, EngineError> {
        let name = &self.setup.phases[phase].name;
        self.phases[phase]
            .sites
            .iter()
            .zip(self.setup.phases[phase].atoms())
            .map(|(site, record)| {
                let mut xyz = site.reference;
                for (axis, direction) in &site.directions {
                    let label = record.site_id.replace('/', "_");
                    let shift = value(params, &format!("{name}/{label}/{}", AXES[*axis]))?
                        - site.reference[*axis];
                    for (x, d) in xyz.iter_mut().zip(direction) {
                        *x += shift * d;
                    }
                }
                Ok(xyz)
            })
            .collect()
    }

    fn site_values(
        &self,
        phase: usize,
        params: &Params,
        field: &str,
    ) -> Result<Vec<f64>, EngineError> {
        let phase = &self.setup.phases[phase];
        phase
            .atoms()
            .iter()
            .map(|site| {
                let label = site.site_id.replace('/', "_");
                value(params, &format!("{}/{label}/{field}", phase.name))
            })
            .collect()
    }

    fn displacements(
        &self,
        phase: usize,
        params: &Params,
    ) -> Result<Vec<Displacement>, EngineError> {
        let own = &self.setup.phases[phase];
        let name = &own.name;
        let sites = self.phases[phase].sites.iter().zip(own.atoms());
        sites
            .map(|(site, record)| {
                let prefix = format!("{name}/{}", record.site_id.replace('/', "_"));
                let Some(tensors) = &site.tensors else {
                    let u = value(params, &format!("{prefix}/uiso"))?;
                    return Ok(Displacement::Isotropic(u));
                };
                let mut total = [0.0; 6];
                for (component, tensor) in tensors {
                    let u = value(params, &format!("{prefix}/{}", COMPONENTS[*component]))?;
                    for (total, part) in total.iter_mut().zip(tensor) {
                        *total += u * part;
                    }
                }
                Ok(Displacement::Anisotropic(total))
            })
            .collect()
    }

    pub fn contents(&self, params: &Params) -> Result<Vec<Contents>, EngineError> {
        let phases = self.setup.phases.iter().enumerate();
        phases
            .map(|(p, phase)| {
                let group = &phase.structure.space_group;
                let mut atoms = match self.seen(p, params)? {
                    Some(seen) => seen.into_iter().map(|(filling, _)| filling).collect(),
                    None => self.site_values(p, params, "occ")?,
                };
                let own = self.stacked(p, params)?;
                if let (Some(own), Some(stack)) = (own, &self.phases[p].stack) {
                    let layer = stack.model.atoms(&own, atoms.len());
                    for (count, images) in atoms.iter_mut().zip(layer) {
                        *count *= images;
                    }
                    let geometry = self.unit_cell(p, params)?.geometry().map_err(upstream)?;
                    return Ok(Contents {
                        scale: value(params, &format!("{}/scale", phase.name))?,
                        volume: geometry.volume_angstrom3,
                        atoms,
                    });
                }
                for (count, xyz) in atoms.iter_mut().zip(self.coordinates(p, params)?) {
                    let images = group.expand_sites(&[xyz], COORDINATE_TOLERANCE);
                    *count *= images.map_err(upstream)?.fractional_xyz.len() as f64;
                }
                let geometry = self.unit_cell(p, params)?.geometry().map_err(upstream)?;
                Ok(Contents {
                    scale: value(params, &format!("{}/scale", phase.name))?,
                    volume: geometry.volume_angstrom3,
                    atoms,
                })
            })
            .collect()
    }

    /// Atoms whose displacement or occupancy no real atom has.
    pub fn atom_warnings(&self, params: &Params) -> Result<Vec<String>, EngineError> {
        let mut warnings = Vec::new();
        for (p, phase) in self.setup.phases.iter().enumerate() {
            if self.phases[p].extracted {
                continue;
            }
            let geometry = self.unit_cell(p, params)?.geometry().map_err(upstream)?;
            let mean = self.displacements(p, params)?;
            let along: Vec<Vec<Displacement>> = match self.seen(p, params)? {
                Some(seen) => {
                    let all = seen
                        .into_iter()
                        .map(|(_, all)| all.into_iter().map(from_crate));
                    all.map(Iterator::collect).collect()
                }
                None => vec![Vec::new(); mean.len()],
            };
            let occupancy = self.site_values(p, params, "occ")?;
            for (site, value) in phase.atoms().iter().zip(occupancy) {
                if value < -1.0e-9 {
                    warnings.push(format!(
                        "{}/{}: the occupancy is {value:.5}, and one below zero is not physical",
                        phase.name, site.site_id
                    ));
                }
            }
            for ((site, mean), along) in phase.atoms().iter().zip(mean).zip(along) {
                let least = |displacement: &Displacement| match *displacement {
                    Displacement::Isotropic(u) => u,
                    Displacement::Anisotropic(tensor) => displacement::smallest(tensor, &geometry),
                };
                let what = match mean {
                    Displacement::Isotropic(_) => "the mean-square displacement",
                    Displacement::Anisotropic(_) => {
                        "the displacement tensor is not positive definite, its smallest principal \
                         value"
                    }
                };
                let lowest = along.iter().map(least).fold(f64::INFINITY, f64::min);
                let (least, place) = match least(&mean) {
                    least if least < -1.0e-9 || along.is_empty() => (least, ""),
                    _ => (lowest, " in places along the wave"),
                };
                if least < -1.0e-9 {
                    warnings.push(format!(
                        "{}/{}: {what} is {least:.5} Å²{place}, and one below zero is not physical",
                        phase.name, site.site_id
                    ));
                }
            }
            let stacked = self.stacked(p, params)?;
            for (i, own) in stacked
                .iter()
                .flat_map(|own| own.transitions.iter().enumerate())
            {
                let Spread::Tensor(tensor) = own.spread else {
                    continue;
                };
                let least = displacement::smallest(tensor, &geometry);
                if least < -1.0e-9 {
                    warnings.push(format!(
                        "{}/stacking_{}: the spread of the shift is {least:.5} Å² along a \
                         direction, which is not physical and counts as 0",
                        phase.name,
                        i + 1
                    ));
                }
            }
            let shells = self.phases[p].shells.iter();
            for (shell, values) in shells.zip(self.shell_values(p, params)?) {
                let lowest = shell.lowest(&values);
                if lowest < -1.0e-9 {
                    let label = &phase.atoms()[shell.site].site_id;
                    warnings.push(format!(
                        "{}/{label}: the density on the shell is negative in places, down to \
                         {lowest:.3} times the mean, and that is not physical",
                        phase.name
                    ));
                }
            }
        }
        Ok(warnings)
    }

    fn unit_cell(&self, phase: usize, params: &Params) -> Result<UnitCell, EngineError> {
        let values = self.lattice_values(phase, params)?;
        self.phases[phase]
            .lattice
            .to_cell(&values)
            .map_err(upstream)
    }

    /// The phases with the refined cell and atoms.
    pub fn phases(&self, params: &Params) -> Result<Vec<Phase>, EngineError> {
        let mut phases = self.setup.phases.clone();
        for (p, phase) in phases.iter_mut().enumerate() {
            phase.structure.cell = self.phases[p]
                .lattice
                .to_cell(&self.lattice_values(p, params)?)
                .map_err(upstream)?;
            let xyz = self.coordinates(p, params)?;
            let occupancy = self.site_values(p, params, "occ")?;
            let displacements = self.displacements(p, params)?;
            let own = self.own(p, params)?;
            match &self.phases[p].waves {
                None => {}
                Some(Waves::Magnetic(magnetic)) => {
                    if let Some(spec) = &mut phase.magnetic {
                        *spec = magnetic.refined(spec, self.cell(p, params)?, &own)?;
                    }
                }
                Some(Waves::Modulated(modulated)) => {
                    if let Some(spec) = &mut phase.modulated {
                        let sites = phase.structure.sites.iter();
                        let labels: Vec<&str> = sites.map(|site| site.site_id.as_str()).collect();
                        *spec = modulated.refined(spec, &labels, &own);
                    }
                }
            }
            phase.faults = self.stacked(p, params)?;
            let shells = self.phases[p].shells.iter();
            for (shell, values) in shells.zip(self.shell_values(p, params)?) {
                let label = &phase.structure.sites[shell.site].site_id;
                if let Some(own) = phase.shells.get_mut(label) {
                    own.set_sizes(&values);
                }
            }
            let cell = phase.structure.cell;
            let atoms = xyz.len();
            for (s, site) in (phase.structure.sites.iter_mut().enumerate()).take(atoms) {
                site.fractional_xyz = xyz[s];
                site.occupancy = occupancy[s];
                match (displacements[s], &mut site.anisotropic_displacement) {
                    (Displacement::Anisotropic(tensor), Some(known)) => {
                        known.u_cif_angstrom2 = tensor;
                        site.u_iso_angstrom2 = Some(displacement::equivalent(tensor, cell)?);
                    }
                    (Displacement::Isotropic(u), _) => site.u_iso_angstrom2 = Some(u),
                    (Displacement::Anisotropic(_), None) => {}
                }
            }
        }
        Ok(phases)
    }

    /// The largest sin θ/λ (Å⁻¹) with a peak of some line. The lists go beyond it, by the ranges
    /// of the cell, the wavelength and the waves, fixed ones too.
    fn last_peak(&self, params: &Params) -> Result<f64, EngineError> {
        if self.terms.bank().is_some() || self.terms.list().is_some() {
            return Ok(f64::INFINITY);
        }
        let lines = self.lines(params)?.into_iter().map(|l| l.wavelength);
        let shortest = lines.fold(f64::INFINITY, f64::min);
        Ok((0.5 * HIGHEST).to_radians().sin() / shortest)
    }

    /// The same as [`Self::structures`], from `memory` where nothing they follow has changed.
    fn remembered(
        &self,
        p: usize,
        d: &[f64],
        params: &Params,
        (asked, memory): (&[Slot], &Memory),
    ) -> Result<Shared<Vec<Structure>>, EngineError> {
        let phase = &self.phases[p];
        let list = self.terms.list().is_some();
        if phase.fixed.is_some() || phase.stack.is_some() || phase.sites.is_empty() || list {
            return self.structures(p, d, params, asked).map(Shared::new);
        }
        // Without the others, one that they followed all the same would be an error there.
        let own = (self.entries.iter()).filter(|(_, entry)| entry.slot.is_structural_of(p));
        let own = own.filter_map(|(name, _)| params.get_key_value(name));
        let own: Params = own
            .map(|(name, param)| (name.clone(), param.clone()))
            .collect();
        let seen = self.last_peak(params)?;
        let of = [
            own.values().map(|param| param.value.to_bits()).collect(),
            d.iter().map(|d| d.to_bits()).collect(),
            // Of a table alone, so that a refined wavelength keeps the others.
            match self.setup.phases[p].form_factors.is_empty() {
                true => Vec::new(),
                false => vec![seen.to_bits()],
            },
        ];
        // Only whole results are ever in it, whatever another thread did.
        let known = || memory.0.lock().unwrap_or_else(PoisonError::into_inner);
        self.check_tables_of_moments(p, d, params)?;
        if let Some(last) = known().get(&p)
            && last.of == of
        {
            return Ok(last.structures.clone());
        }
        let structures = Shared::new(self.calculated(p, (d, seen), &own)?);
        let last = Remembered {
            of,
            structures: structures.clone(),
        };
        known().insert(p, last);
        Ok(structures)
    }

    fn check_tables_of_moments(
        &self,
        p: usize,
        d: &[f64],
        params: &Params,
    ) -> Result<(), EngineError> {
        match self.phases[p].waves.is_some() && self.setup.radiation == Radiation::Neutron {
            true => self.check_magnetic_tables(p, d, params),
            false => Ok(()),
        }
    }

    /// One per set of f′ and f″. The rest of |F|² belongs to the reflection, not to the emission
    /// line: f₀ and the displacement factor are taken at 1/(2d).
    fn structures(
        &self,
        p: usize,
        d: &[f64],
        params: &Params,
        asked: &[Slot],
    ) -> Result<Vec<Structure>, EngineError> {
        if self.phases[p].fixed.is_some() {
            let listed = self.phases[p].listed.iter();
            return Ok(vec![Structure {
                intensity: listed.map(|value| value.unwrap_or(0.0)).collect(),
                derivatives: vec![0.0; 6 * d.len()],
                ..Structure::default()
            }]);
        }
        if self.phases[p].sites.is_empty() {
            return Err(EngineError::Unsupported(format!(
                "{} has no atoms to calculate intensities from; it serves a Le Bail fit alone",
                self.setup.phases[p].name
            )));
        }
        if let (Some(own), Some(stack)) = (self.stacked(p, params)?, &self.phases[p].stack) {
            let sets = self.phases[p].anomalous.iter();
            return sets
                .map(|set| self.faulted(p, (&own, stack), params, asked, set))
                .collect();
        }
        if let Some(flipping) = self.terms.list().and_then(|list| list.flipping.as_ref())
            && self.phases[p].waves.is_some()
        {
            let structures = self.polarized(p, d, params, flipping)?;
            return Ok(structures.into_iter().map(Structure::settled).collect());
        }
        self.check_tables_of_moments(p, d, params)?;
        self.calculated(p, (d, self.last_peak(params)?), params)
    }

    /// From the atoms and the moments, by the structural parameters of the phase alone.
    fn calculated(
        &self,
        p: usize,
        (d, seen): (&[f64], f64),
        params: &Params,
    ) -> Result<Vec<Structure>, EngineError> {
        let nuclear = &d[..self.phases[p].hkl.len()];
        let sets = self.phases[p].anomalous.iter();
        let sets = sets.map(|set| self.structure(p, (nuclear, seen), params, set));
        let mut structures = sets.collect::<Result<Vec<_>, _>>()?;
        if let Some(now) = self.waves(p, params)? {
            let phase = &self.phases[p];
            let satellites = &phase.satellites;
            let s: Vec<f64> = d[phase.hkl.len()..].iter().map(|d| 0.5 / d).collect();
            let shells = self.shell_values(p, params)?;
            let counts = phase.shell_counts();
            let cell = self.cell(p, params)?;
            let metric = Metric::new(cell);
            let domains = self.terms.domains(p);
            for (structure, set) in structures.iter_mut().zip(&phase.anomalous) {
                let lengths = phase.amplitudes((&s, seen), set)?;
                let strengths = execution().map_ordered(satellites.len(), 16, |r| {
                    let length = |site, _| {
                        let at = r * lengths.site_count + site;
                        let by = Complex64::new(lengths.d_real_d_s[at], lengths.d_imag_d_s[at]);
                        (
                            Complex64::new(lengths.real[at], lengths.imag[at]),
                            by / (2.0 * s[r]),
                        )
                    };
                    let spread = |site, q| {
                        let k = phase.shells.iter().position(|shell| shell.site == site)?;
                        Some(phase.shells[k].aspherical(q, (cell, &metric), &shells[k]))
                    };
                    let strength = now.evaluate(&satellites[r], &domains, length, &counts, spread);
                    let by: Vec<_> = now.derivatives(&strength).collect();
                    ([strength.intensity, strength.rounding], by)
                });
                self.add_satellites(p, structure, &strengths);
            }
        }
        Ok(structures.into_iter().map(Structure::settled).collect())
    }

    /// Goes on with the satellites in every column.
    fn add_satellites(&self, p: usize, structure: &mut Structure, strengths: &[OfSatellite]) {
        let phase = &self.phases[p];
        let (nuclear, count) = (phase.hkl.len(), phase.count());
        let layout = P1ParameterLayout {
            site_count: phase.sites.len(),
        };
        // Three coordinates, the occupancy and the displacement of every site after the cell.
        let columns = 6 + 5 * phase.sites.len();
        let wider = |values: &[f64], columns: usize| {
            let mut all = vec![0.0; columns * count];
            for (all, own) in all
                .chunks_mut(count.max(1))
                .zip(values.chunks(nuclear.max(1)))
            {
                all[..own.len()].copy_from_slice(own);
            }
            all
        };
        structure.derivatives = wider(&structure.derivatives, columns);
        if phase.sites.iter().any(|site| site.tensors.is_some()) {
            structure.by_tensor = wider(&structure.by_tensor, 6 * phase.sites.len());
        }
        let own = phase.waves.as_ref().map_or(0, |w| w.own().len());
        structure.by_own = vec![0.0; own * count];
        let shells = phase.shells.iter().map(ShellModel::count).sum::<usize>();
        structure.by_shell = wider(&structure.by_shell, shells);
        for (r, ([intensity, rounding], slopes)) in (nuclear..).zip(strengths) {
            structure.intensity.push(*intensity);
            structure.rounding.push(*rounding);
            for &(by, slope) in slopes {
                let (values, column) = match by {
                    By::Cell(i) => (&mut structure.derivatives, i),
                    By::Coordinate(s, axis) => {
                        (&mut structure.derivatives, layout.coordinate(s, axis))
                    }
                    By::Occupancy(s) => (&mut structure.derivatives, layout.occupancy(s)),
                    By::Isotropic(s) => (&mut structure.derivatives, layout.u_iso(s)),
                    By::Tensor(s, c) => (&mut structure.by_tensor, 6 * s + c),
                    By::Own(i) => (&mut structure.by_own, i),
                    By::Shell(i) => (&mut structure.by_shell, i),
                };
                values[column * count + r] += slope;
            }
        }
    }

    fn structure(
        &self,
        p: usize,
        (d, seen): (&[f64], f64),
        params: &Params,
        anomalous: &[[f64; 2]],
    ) -> Result<Structure, EngineError> {
        let phase = &self.phases[p];
        if phase.hkl.is_empty() {
            return Ok(Structure::default());
        }
        let cell = self.unit_cell(p, params)?;
        let geometry = cell.geometry().map_err(upstream)?;
        let s: Vec<f64> = d.iter().map(|d| 0.5 / d).collect();
        let mates_apart =
            (self.terms.list()).is_some_and(|list| list.kind == crate::engine::ListKind::Crystal);
        let mut scattering = phase.amplitudes((&s, seen), anomalous)?;
        let xyz = self.coordinates(p, params)?;
        let occupancy = self.site_values(p, params, "occ")?;
        let displacements = self.displacements(p, params)?;
        let atoms = Atoms {
            xyz: &xyz,
            occupancy: &occupancy,
            displacements: &displacements,
        };
        if !phase.shells.is_empty() {
            return self.shelled(p, &s, params, &atoms, &scattering, mates_apart);
        }
        let by_tensor = match displacements
            .iter()
            .any(|u| matches!(u, Displacement::Anisotropic(_)))
        {
            true => by_tensor(
                phase,
                &geometry,
                &s,
                &atoms,
                [&scattering.real, &scattering.imag],
                mates_apart,
            )?,
            false => Vec::new(),
        };
        let terms = terms_of_atoms(phase, &geometry, &s, &atoms, &scattering)?;
        // PhaseSmith takes no negative displacement and no tensor that is not positive definite.
        // An isotropic part makes them so, and the scattering factor takes it out again.
        let lifts: Vec<f64> = (displacements.iter())
            .map(|u| match u {
                Displacement::Isotropic(u) => (-u).max(0.0),
                Displacement::Anisotropic(tensor) => displacement::lift(*tensor, &geometry),
            })
            .collect();
        let sites = phase.sites.len();
        for (site, &lift) in lifts.iter().enumerate().filter(|(_, lift)| **lift > 0.0) {
            for (r, s) in s.iter().enumerate() {
                let i = r * sites + site;
                let rate = EIGHT_PI_SQUARED * lift;
                let factor = (rate * s * s).exp();
                for (f, slope) in [
                    (&mut scattering.real[i], &mut scattering.d_real_d_s[i]),
                    (&mut scattering.imag[i], &mut scattering.d_imag_d_s[i]),
                ] {
                    *slope = (*slope + 2.0 * rate * s * *f) * factor;
                    *f *= factor;
                }
            }
        }
        // It takes no negative occupancy either: the scattering factor has the sign instead.
        let negative: Vec<usize> = (0..sites).filter(|&site| occupancy[site] < 0.0).collect();
        for &site in &negative {
            for of in [
                &mut scattering.real,
                &mut scattering.imag,
                &mut scattering.d_real_d_s,
                &mut scattering.d_imag_d_s,
            ] {
                let own = of.iter_mut().skip(site).step_by(sites);
                own.for_each(|value| *value = -*value);
            }
        }
        let filling: Vec<f64> = occupancy.iter().map(|value| value.abs()).collect();
        let unit = displacement::unit(&geometry);
        let tensors: Vec<[f64; 6]> = (displacements.iter().zip(&lifts))
            .map(|(u, lift)| match u {
                Displacement::Isotropic(_) => [0.0; 6],
                Displacement::Anisotropic(tensor) => {
                    std::array::from_fn(|c| tensor[c] + lift * unit[c])
                }
            })
            .collect();
        let mask: Vec<bool> = (displacements.iter())
            .map(|u| matches!(u, Displacement::Anisotropic(_)))
            .collect();
        let isotropic: Vec<f64> = (displacements.iter())
            .map(|u| match u {
                Displacement::Isotropic(u) => u.max(0.0),
                Displacement::Anisotropic(_) => 0.0,
            })
            .collect();
        let calculate = match mates_apart {
            true => calculate_structure_factor_selected_with_context,
            false => calculate_powder_structure_factor_selected_with_context,
        };
        let mut result = calculate(
            cell,
            phase.lattice.space_group(),
            StructureFactorBatchView {
                hkl: &phase.hkl,
                multiplicity: &phase.multiplicity[..d.len()],
                fractional_xyz: &xyz,
                occupancy: &filling,
                u_iso_angstrom2: &isotropic,
                anisotropic_mask: &mask,
                u_aniso_cif_angstrom2: &tensors,
                scattering_real: &scattering.real,
                scattering_imag: &scattering.imag,
                d_scattering_real_d_s: &scattering.d_real_d_s,
                d_scattering_imag_d_s: &scattering.d_imag_d_s,
                correction: &vec![1.0; d.len()],
                d_correction_d_q_squared: &vec![0.0; d.len()],
                scale: 1.0,
                coordinate_tolerance: COORDINATE_TOLERANCE,
            },
            execution(),
            None,
        )
        .map_err(upstream)?;
        let layout = P1ParameterLayout { site_count: sites };
        for &site in &negative {
            let from = layout.occupancy(site) * d.len();
            for of in [
                &mut result.d_intensity,
                &mut result.d_f_real,
                &mut result.d_f_imag,
            ] {
                let own = of[from..].iter_mut().take(d.len());
                own.for_each(|slope| *slope = -*slope);
            }
        }
        let rounding = terms.iter().enumerate().map(|(r, terms)| {
            let partial = phase.partial.get(r).map_or(0.0, |[a, b]| a.hypot(*b));
            // With P the squares are what is added up.
            let whole = match partial == 0.0 {
                true => terms.rounding(),
                false => 2.0 * (terms.size() + partial),
            };
            phase.multiplicity[r] as f64 * terms.rounding() * whole
        });
        let rounding = rounding.collect();
        // |F + P|² = |F|² + 2 Re(F P*) + |P|².
        let partial = phase.partial.iter().enumerate();
        for (r, &[a, b]) in partial.filter(|(_, own)| **own != [0.0; 2]) {
            let multiplicity = phase.multiplicity[r] as f64;
            let f = 2.0 * (a * result.values.f_real[r] + b * result.values.f_imag[r]);
            result.values.intensity[r] += multiplicity * (f + a * a + b * b);
            let by_f = (result.d_f_real.iter().zip(&result.d_f_imag)).skip(r);
            let slopes = result.d_intensity.iter_mut().skip(r).step_by(d.len());
            for (slope, (re, im)) in slopes.zip(by_f.step_by(d.len())) {
                *slope += 2.0 * multiplicity * (a * re + b * im);
            }
        }
        // The part added to a tensor follows the angles of the cell, which PhaseSmith does not
        // know.
        let count = s.len();
        for angle in 3..6 {
            let slopes = unit_slopes(&cell_array(&cell), angle)?;
            let lifted = lifts.iter().enumerate();
            for (site, lift) in lifted.filter(|(site, lift)| mask[*site] && **lift > 0.0) {
                for (c, slope) in slopes.iter().enumerate().filter(|(_, s)| **s != 0.0) {
                    let row = &by_tensor[(6 * site + c) * count..][..count];
                    let target = &mut result.d_intensity[angle * count..][..count];
                    for (t, d) in target.iter_mut().zip(row) {
                        *t += lift * slope * d;
                    }
                }
            }
        }
        Ok(Structure {
            intensity: result.values.intensity,
            rounding,
            derivatives: result.d_intensity,
            by_tensor,
            ..Structure::default()
        })
    }

    /// `strengths` are multiplicity × |F|² of the reflections of the phase, of which this is `r`.
    fn extinguish(
        &self,
        factor: Effect,
        ray: &Ray,
        (r, arms): (usize, &[Arm]),
        strengths: &[f64],
        at: &Values,
    ) -> Weakened {
        let beam = Beam::of(self.setup.radiation);
        let multiplicity = |r: usize| self.phases[ray.phase].multiplicity[r] as f64;
        let square = strengths[r] / multiplicity(r);
        if arms.is_empty() || !self.terms.extinguishes(ray, &at.terms) {
            let (factor, slope) = (self.terms).extinguish(factor, ray, square, beam, &at.terms);
            return Weakened {
                factor,
                gain: 1.0 + square * slope,
                others: Vec::new(),
            };
        }
        let mut total = Effect::constant(0.0, at.terms.len());
        let mut slopes = Vec::new();
        for arm in arms {
            let ray = Ray {
                hkl: arm.hkl,
                ..ray.clone()
            };
            let with = arm.other.map_or(0.0, |r| strengths[r] / multiplicity(r));
            let (own, slope) =
                (self.terms).extinguish(factor.clone(), &ray, square + with, beam, &at.terms);
            let own = match arm.domain {
                Some(domain) => (self.terms).of_domain(own, (ray.phase, domain), &at.terms),
                None => own,
            };
            slopes.push((arm.other, arm.share * own.value * slope));
            total.add(&own.scaled(arm.share), &(0..at.terms.len()));
        }
        let relative = |slope: f64| match total.value == 0.0 {
            true => 0.0,
            false => slope / total.value,
        };
        let all: f64 = slopes.iter().map(|(_, slope)| slope).sum();
        let others = slopes.iter().filter_map(|&(other, slope)| {
            let other = other?;
            Some((other, strengths[r] * relative(slope) / multiplicity(other)))
        });
        Weakened {
            gain: 1.0 + square * relative(all),
            others: others.collect(),
            factor: total,
        }
    }

    fn peaks(
        &self,
        params: &Params,
        d: &[Vec<f64>],
        structures: &[Shared<Vec<Structure>>],
        given: &[Option<Cow<[f64]>>],
    ) -> Result<Peaks, EngineError> {
        if self.terms.list().is_some() {
            return self.contributions(params, d, structures);
        }
        let mut peaks = Peaks::default();
        let at = self.values(params)?;
        let lines = self.lines(params)?;
        let reference = lines[0];
        peaks.scale = vec![1.0; d.len()];
        let phases = (0..self.shapes.len())
            .flat_map(|k| (0..d.len()).filter(move |&p| self.shape_of[p] == k));
        peaks.ends = vec![0; self.shapes.len()];
        for p in phases {
            let spacings = &d[p];
            let indices = self.indices(p, params)?;
            let name = &self.setup.phases[p].name;
            let cell = self.cell(p, params)?;
            let given = given[p].as_deref();
            let scale = match given {
                None => value(params, &format!("{name}/scale"))?,
                Some(_) => 1.0,
            };
            peaks.scale[p] = scale;
            let areas = given.is_some() || self.phases[p].has_areas();
            for (l, &line) in lines.iter().enumerate() {
                let weight = line.weight / reference.weight;
                let some = |run: usize| -> Result<Peaks, EngineError> {
                    let mut peaks = Peaks::default();
                    let run = spacings.iter().enumerate().skip(run * RUN).take(RUN);
                    for (r, &d) in run {
                        let Some(ray) =
                            self.ray(p, (indices[r], self.kind(p, r)), cell, (l, line), d)
                        else {
                            continue;
                        };
                        let Some(placed) = self.place(ray.clone(), &at) else {
                            self.check_rates(&ray, &at)?;
                            continue;
                        };
                        let Placed {
                            ray, shift, tails, ..
                        } = placed;
                        let Some(widths) = self.widths(&ray, &at)? else {
                            continue;
                        };
                        let tan = |two_theta: f64| (0.5 * two_theta).to_radians().tan();
                        let mut by_first = 0.0;
                        let factor = match areas {
                            false => self.held(self.terms.intensity(&ray, &at.terms), &ray),
                            // What is given is the reference line's own area, whatever the terms are.
                            true if l == 0 => self.terms.unit(),
                            true => {
                                let Some(own) = self.ray(
                                    p,
                                    (indices[r], self.kind(p, r)),
                                    cell,
                                    (0, reference),
                                    d,
                                ) else {
                                    continue;
                                };
                                let slope = tan(own.two_theta) / tan(ray.two_theta);
                                let first = self.terms.intensity(&own, &at.terms);
                                let d_bragg = (2.0 * tan(own.two_theta)).to_degrees();
                                by_first = -(first.by_wavelength + first.by_two_theta * d_bragg)
                                    / first.value;
                                self.terms
                                    .intensity(&ray, &at.terms)
                                    .relative_to(first, slope)
                            }
                        }
                        .scaled(weight);
                        let factor = self.faded(factor, &ray);
                        let strength = match given {
                            None => structures[p][self.phases[p].set[l]].intensity[r],
                            Some(values) => values[r],
                        };
                        let Weakened {
                            factor,
                            gain,
                            others,
                        } = match areas {
                            false => {
                                let phase = &self.phases[p];
                                let arms = phase.arms.get(r).map_or(&[][..], Vec::as_slice);
                                let strengths = &structures[p][phase.set[l]].intensity;
                                self.extinguish(factor, &ray, (r, arms), strengths, &at)
                            }
                            true => Weakened {
                                factor,
                                gain: 1.0,
                                others: Vec::new(),
                            },
                        };
                        let layers = match self.terms.depth(&ray, &at.terms) {
                            None => vec![(factor, shift)],
                            Some((depth, own)) => (self.layers.iter())
                                .map(|&(x, w)| {
                                    Terms::in_layer(&factor, &shift, &depth.layer(x, w), &own)
                                })
                                .collect(),
                        };
                        for (factor, shift) in layers {
                            let position = self.base(&ray) + shift.value;
                            if self.span(&ray, position, tails.as_ref(), &at).is_none() {
                                continue;
                            }
                            let (d_bragg, d_wave) = match self.terms.bank() {
                                None => ((-2.0 * tan(ray.two_theta) / d).to_degrees(), 0.0),
                                Some(_) => (0.0, 1.0 / d),
                            };
                            peaks.d_bragg_d_spacing.push(d_bragg);
                            peaks.d_wave_d_spacing.push(d_wave);
                            peaks.widths.push(widths.clone());
                            peaks.tails.extend(tails.clone());
                            peaks.position.push(position);
                            peaks.shift.push(shift);
                            peaks.intensity.push(scale * factor.value * strength);
                            peaks.strength.push(strength);
                            peaks.gain.push(gain);
                            peaks.others.push(others.clone());
                            peaks.set.push(self.phases[p].set[l]);
                            peaks.owner.push((p, r));
                            peaks.ray.push(ray.clone());
                            peaks.factor.push(factor);
                            peaks.by_first.push(by_first);
                        }
                    }
                    Ok(peaks)
                };
                for run in execution().map_ordered(spacings.len().div_ceil(RUN), 2, some) {
                    peaks.append(run?);
                }
            }
            peaks.ends[self.shape_of[p]] = peaks.position.len();
        }
        Ok(peaks)
    }

    /// What a component of a propagation vector does to every line but through |F|².
    fn turning(
        &self,
        p: usize,
        i: usize,
        peaks: &Peaks,
        params: &Params,
        areas: bool,
    ) -> Result<Vec<Turn>, EngineError> {
        // In reciprocal lattice units; the error goes with its fourth power.
        const STEP: f64 = 1.0e-3;
        let phase = &self.phases[p];
        let Some(waves) = &phase.waves else {
            return Ok(Vec::new());
        };
        let at = self.values(params)?;
        let reference = self.lines(params)?[0];
        let turns = execution().map_ordered(peaks.owner.len(), 64, |peak| {
            let (owner, r) = peaks.owner[peak];
            if owner != p || r < phase.hkl.len() {
                return Turn::default();
            }
            let satellite = &phase.satellites[r - phase.hkl.len()];
            let direction = waves.along_by(satellite, i);
            if direction == [0.0; 3] {
                return Turn::default();
            }
            let ray = &peaks.ray[peak];
            let index = |step: f64| std::array::from_fn(|c| ray.hkl[c] + step * direction[c]);
            let metric = Metric::new(ray.cell);
            let square = |step: f64| metric.q_squared(index(step)).0;
            // Exact for a quadratic form.
            let by_square = 0.5 * (square(1.0) - square(-1.0));
            // An area that is given is the reference line's own; the others go with their ratio.
            let given = areas && ray.source == 0;
            let own = match areas && !given {
                true => {
                    let d = square(0.0).sqrt().recip();
                    self.ray(p, (ray.hkl, ray.kind), ray.cell, (0, reference), d)
                }
                false => None,
            };
            let values = |steps: f64| {
                let hkl = index(steps * STEP);
                let ray = Ray { hkl, ..ray.clone() };
                let relative = match &own {
                    None => 1.0,
                    Some(own) => {
                        let own = Ray { hkl, ..own.clone() };
                        self.terms.intensity(&own, &at.terms).value
                    }
                };
                let widths = self.summed(&ray, &at);
                [
                    match given {
                        true => 1.0,
                        false => self.terms.intensity(&ray, &at.terms).value / relative,
                    },
                    self.terms.shift(&ray, &at.terms).value,
                    widths.variance.value,
                    widths.lorentzian.value,
                ]
            };
            let [a, b, c, d] = [-2.0, -1.0, 1.0, 2.0].map(values);
            let slopes: [f64; 4] =
                std::array::from_fn(|n| (a[n] - d[n] + 8.0 * (c[n] - b[n])) / (12.0 * STEP));
            let [intensity, ..] = values(0.0);
            Turn {
                d_spacing: -0.5 * by_square / square(0.0).powf(1.5),
                factor: if intensity == 0.0 {
                    0.0
                } else {
                    slopes[0] / intensity
                },
                shift: slopes[1],
                // The pulse and the form of one reflection know no indices.
                broadening: std::array::from_fn(|i| slopes[2..].get(i).copied().unwrap_or(0.0)),
            }
        });
        Ok(turns)
    }

    pub fn conditions(&self, params: &Params) -> Result<Vec<Condition>, EngineError> {
        let by_term = self.conditions_by_term(params)?.into_iter();
        let binding = by_term.filter(|(is_binding, _)| *is_binding);
        let mut all: Vec<Condition> = binding.flat_map(|(_, conditions)| conditions).collect();
        for phase in &self.setup.phases {
            let faults = phase.faults.iter();
            all.extend(faults.flat_map(|faults| faults.conditions(&phase.name)));
        }
        all.extend(self.shapes.iter().flat_map(|shape| shape.conditions()));
        all.extend(self.conditions_in_total(params)?);
        Ok(all)
    }

    /// Of the lines in the data that a term without limits may narrow. Of the lines of one
    /// reflection only the narrowest has some, for the refinement needs independent conditions.
    fn conditions_in_total(&self, params: &Params) -> Result<Vec<Condition>, EngineError> {
        let mut all = Vec::new();
        if !self.terms.has_peaks() {
            return Ok(all);
        }
        let values = self.values(params)?;
        let lines = self.lines(params)?;
        for (p, phase) in self.phases.iter().enumerate() {
            let indices = self.indices(p, params)?;
            let lattice = self.lattice_values(p, params)?;
            let (d, by_lattice) = spacing(phase, &lattice, &indices)?;
            let by_cell = phase.lattice.cell_jacobian(&lattice).map_err(upstream)?;
            let cell = self.cell(p, params)?;
            for (r, (&d, &hkl)) in d.iter().zip(&indices).enumerate() {
                let rays = lines.iter().enumerate().filter_map(|(l, &line)| {
                    let ray = self.ray(p, (hkl, self.kind(p, r)), cell, (l, line), d)?;
                    let is_kept = self.terms.may_narrow(&ray) && !self.is_beside(&ray, &values);
                    is_kept.then_some(ray)
                });
                let mut least: [Option<Condition>; 4] = [const { None }; 4];
                for ray in rays {
                    let tan_theta = (0.5 * ray.two_theta).to_radians().tan();
                    let d_bragg = match self.terms.bank() {
                        None => (-2.0 * tan_theta / d).to_degrees(),
                        Some(_) => 0.0,
                    };
                    let d_wave = f64::from(u8::from(self.terms.bank().is_some())) / d;
                    let mut moves = Vec::new();
                    for (j, name) in phase.lattice_names.iter().enumerate() {
                        let slope = by_lattice[r * lattice.len() + j];
                        moves.push(Move {
                            name: name.clone(),
                            two_theta: d_bragg * slope,
                            wavelength: d_wave * slope,
                            cell: std::array::from_fn(|c| by_cell[c * lattice.len() + j]),
                        });
                    }
                    let name = wavelength_name(self.mover(ray.source));
                    if self.entries.contains_key(&name) {
                        let relative = value(params, &name)?.recip();
                        moves.push(Move {
                            name,
                            two_theta: (2.0 * tan_theta).to_degrees() * relative,
                            wavelength: relative,
                            cell: [0.0; 6],
                        });
                    }
                    for (own, least) in self
                        .in_total(&ray, &values, params, &moves)?
                        .zip(&mut least)
                    {
                        let Some(own) = own else { continue };
                        let now = excess(&own, params)?;
                        let before = least.as_ref().map(|least| excess(least, params));
                        if before.transpose()?.is_none_or(|before| now < before) {
                            *least = Some(own);
                        }
                    }
                }
                all.extend(least.into_iter().flatten());
            }
        }
        Ok(all)
    }

    /// The widths of a line and the rates of its pulse, linearized; `None` for what no term narrows.
    fn in_total(
        &self,
        ray: &Ray,
        values: &Values,
        params: &Params,
        moves: &[Move],
    ) -> Result<impl Iterator<Item = Option<Condition>>, EngineError> {
        let widths = self.terms.widths(ray, &values.terms);
        let tails = self.terms.tails(ray, &values.terms);
        let [rise, fall] = match tails {
            Some(tails) => [Some(tails.rise), Some(tails.fall)],
            None => [None, None],
        };
        let whole = [Some(widths.variance), Some(widths.lorentzian), rise, fall];
        let narrowing = self.terms.narrowing(ray, &values.terms);
        let own = &self.terms.parameters;
        let is_held = |name: &str| params[name].state == State::Fixed && params[name].value == 0.0;
        let named = [
            "Gaussian variance",
            "Lorentzian width",
            "rate of rise",
            "rate of fall",
        ];
        let mut found = [const { None }; 4];
        for (k, (whole, part)) in whole.into_iter().zip(narrowing).enumerate() {
            let mut slopes = part.by_parameters.iter().zip(own);
            let narrows = slopes.any(|(slope, own)| *slope != 0.0 && !is_held(&own.name));
            let Some(whole) = whole.filter(|_| narrows) else {
                continue;
            };
            // There is no pulse with a rate of 0.
            let (least, slack) = match k {
                0 | 1 => (0.0, slack(&part)),
                _ => (1.0e-3 * whole.value.abs(), 1.0e-3 * whole.value.abs()),
            };
            let slopes = whole.by_parameters.iter().zip(own);
            let slopes = slopes.map(|(slope, own)| (own.name.clone(), *slope));
            let moved = moves.iter().map(|by| (by.name.clone(), by.slope(&whole)));
            let mut terms: Vec<(String, f64)> = slopes.chain(moved).collect();
            terms.retain(|(_, slope)| *slope != 0.0);
            let mut offset = whole.value - least;
            for (name, slope) in &terms {
                offset -= slope * value(params, name)?;
            }
            let beside = moves.iter().map(|by| by.name.clone()).collect();
            found[k] = Some(Condition {
                offset,
                terms,
                beside,
                slack,
                broken: self.in_total_below(ray, named[k]),
            });
        }
        Ok(found.into_iter())
    }

    /// See [`Shape::shares`].
    pub fn mixtures(&self) -> Vec<Condition> {
        self.shapes.iter().flat_map(|s| s.shares()).collect()
    }

    pub fn share_warnings(&self, params: &Params) -> Result<Vec<String>, EngineError> {
        let mut warnings = Vec::new();
        for condition in self.mixtures() {
            let beyond = -excess(&condition, params)?;
            if beyond > SHARE_BEYOND {
                warnings.push(format!(
                    "{} by {beyond:.2}: no mixture of a Gaussian and a Lorentzian is like that, and a \
                     fit can converge there on peaks unlike those of the data, so compare them",
                    condition.broken
                ));
            }
        }
        Ok(warnings)
    }

    /// Where a formula of the extinction is used for what it is not made for.
    pub fn extinction_warnings(&self, params: &Params) -> Result<Vec<String>, EngineError> {
        let mut found = Vec::new();
        let is_mixed =
            matches!(self.setup.radiation, Radiation::XRay { polarization } if polarization < 1.0);
        for spec in self.setup.terms.iter().filter_map(|term| term.spec()) {
            if let TermSpec::Extinction {
                phase,
                model: crate::engine::ExtinctionModel::Sabine,
                ..
            } = spec
                && is_mixed
            {
                found.push(format!(
                    "{}: the extinction of Sabine is for neutrons, or X-rays polarised perpendicular \
                     to the plane of diffraction; the rest of this beam is extinguished less",
                    self.setup.phases[phase].name
                ));
            }
        }
        if self.terms.paired().is_some() {
            return Ok(found);
        }
        let at = self.values(params)?;
        let line = self.lines(params)?[0];
        let beam = Beam::of(self.setup.radiation);
        for (p, phase) in self.phases.iter().enumerate() {
            let is_known = phase.extracted || phase.has_areas() || phase.stack.is_some();
            let mut specs = self.setup.terms.iter().filter_map(|term| term.spec());
            let is_of_phase =
                |spec| matches!(spec, TermSpec::BeckerCoppens { phase, .. } if phase == p);
            if is_known || !specs.any(is_of_phase) {
                continue;
            }
            let cell = self.cell(p, params)?;
            let indices = self.indices(p, params)?;
            let (d, _) = spacing(phase, &self.lattice_values(p, params)?, &indices)?;
            let structures = self.structures(p, &d, params, &[])?;
            let strengths = &structures[phase.set[0]].intensity;
            let mut off = Vec::new();
            for (r, &hkl) in indices.iter().enumerate() {
                let Some(ray) = self.ray(p, (hkl, self.kind(p, r)), cell, (0, line), d[r]) else {
                    continue;
                };
                let square = strengths[r] / phase.multiplicity[r] as f64;
                let error = self.terms.extinction_error(&ray, square, beam, &at.terms);
                if error.abs() > EXTINCTION_BEYOND {
                    off.push((error, hkl));
                }
            }
            let Some(most) = off.iter().map(|(error, _)| error.abs()).reduce(f64::max) else {
                continue;
            };
            off.sort_by(|a, b| b.0.abs().total_cmp(&a.0.abs()));
            let worst: Vec<[f64; 3]> = off.iter().map(|&(_, hkl)| hkl).collect();
            found.push(format!(
                "{}: the form of 1974 of the extinction of Becker and Coppens is off its own theory \
                 by up to {:.0} % for {} of the reflections, most for the first of these; the form \
                 of 2026 is not: {}",
                self.setup.phases[p].name,
                100.0 * most,
                off.len(),
                listed(&worst)
            ));
        }
        Ok(found)
    }

    fn conditions_by_term(
        &self,
        params: &Params,
    ) -> Result<Vec<(bool, Vec<Condition>)>, EngineError> {
        let own = self.terms.parameters.iter();
        let values = own.map(|parameter| value(params, &parameter.name));
        let is_held_at_zero =
            |name: &str| params[name].state == State::Fixed && params[name].value == 0.0;
        let values = values.collect::<Result<Vec<_>, _>>()?;
        Ok(self.terms.conditions(&values, is_held_at_zero).collect())
    }

    /// What the parameters say that no crystal can have, but the calculation can.
    pub fn lifted_warnings(&self, params: &Params) -> Result<Vec<String>, EngineError> {
        let mut warnings = Vec::new();
        for (is_binding, conditions) in self.conditions_by_term(params)? {
            for condition in conditions.into_iter().filter(|_| !is_binding) {
                if !is_met(&condition, params)? {
                    warnings.push(format!(
                        "{}: it only corrects the widths of the other terms",
                        condition.broken
                    ));
                    break;
                }
            }
        }
        Ok(warnings)
    }

    /// Several nodes for the points near a line, `margin` FWHM included.
    fn dense(&self, params: &Params, margin: f64) -> Result<Dense, EngineError> {
        let bins = Bins::of(self.setup);
        let x = &self.setup.data.two_theta;
        // A tail is smooth, however narrow its line.
        let mut arcs = self.arcs(params)?;
        arcs.retain(|arc| {
            let wide = arc.wide();
            x[0] <= arc.high() + wide && arc.low() - wide <= x[x.len() - 1]
        });
        // A bank has the narrowest lines and bins together, but not in proportion.
        let counts = match self.terms.bank() {
            None => {
                let narrowest = arcs.iter().map(Arc::narrow).fold(f64::INFINITY, f64::min);
                sampling::count(bins, x[0], narrowest)?
            }
            Some(_) => (arcs.iter())
                .map(|arc| sampling::count(bins, arc.position, arc.narrow()))
                .try_fold(1, |most, count| Ok::<_, EngineError>(most.max(count?)))?,
        };
        let layers = arcs.iter().map(|arc| arc.layers).fold(0.0, f64::max);
        let layers = (layers * (1.0 + 0.25 * margin)).ceil() as usize;
        if layers > MOST_LAYERS {
            return Err(EngineError::Unsupported(format!(
                "the lines come from depths that spread them over many times their width, which \
                 takes {layers} layers: check pattern/mu, or give the thickness of the specimen"
            )));
        }
        let mut dense = Dense {
            count: counts,
            points: vec![false; x.len()],
            layers,
        };
        if dense.count > 1 {
            for line in arcs {
                let reach =
                    sampling::reach(bins, line.position, line.wide()) + margin * line.wide();
                let first = x.partition_point(|&x| x < line.low() - reach);
                let end = x.partition_point(|&x| x <= line.high() + reach);
                dense.points[first..end].fill(true);
            }
        }
        Ok(dense)
    }

    /// Whether the nodes chosen for earlier parameters still serve at these.
    pub fn nodes_serve(&self, params: &Params) -> Result<bool, EngineError> {
        if !self.terms.has_peaks() {
            return Ok(true);
        }
        let needed = self.dense(params, 0.0)?;
        let mut pairs = needed.points.iter().zip(&self.dense.points);
        Ok(needed.count <= self.dense.count
            && needed.layers <= self.dense.layers
            && pairs.all(|(needed, have)| *have || !needed))
    }

    /// Every line of every reflection.
    fn arcs(&self, params: &Params) -> Result<Vec<Arc>, EngineError> {
        let values = self.values(params)?;
        let lines = self.lines(params)?;
        let mut arcs = Vec::new();
        for (p, phase) in self.phases.iter().enumerate() {
            let indices = self.indices(p, params)?;
            let (d, _) = spacing(phase, &self.lattice_values(p, params)?, &indices)?;
            let cell = self.cell(p, params)?;
            for (l, &line) in lines.iter().enumerate() {
                let one = |r: usize| {
                    let ray = self.ray(p, (indices[r], self.kind(p, r)), cell, (l, line), d[r]);
                    let placed = ray.and_then(|ray| self.place(ray, &values));
                    placed.map_or(Ok(None), |placed| self.arc(placed, &values))
                };
                for arc in execution().map_ordered(d.len(), 2 * RUN, one) {
                    arcs.extend(arc?);
                }
            }
        }
        Ok(arcs)
    }

    /// Whether the atoms have no intensities before someone gives their scattering lengths.
    pub fn lacks_lengths(&self) -> bool {
        let mut phases = self.phases.iter();
        phases.any(|phase| matches!(phase.scattering, Scattering::Unknown(_)))
    }

    /// What to say about the scattering factors, the atoms of the CIFs and the given intensities.
    pub fn structure_warnings(&self) -> Vec<String> {
        let phases = self.phases.iter().filter(|phase| !phase.extracted);
        let mut warnings: Vec<_> = phases.flat_map(|phase| phase.warnings.clone()).collect();
        for (phase, model) in self.setup.phases.iter().zip(&self.phases) {
            let read = phase.read.iter();
            warnings.extend(read.map(|note| format!("{}: {note}", phase.name)));
            warnings.extend(model.stack.iter().filter_map(|stack| stack.slow.clone()));
            if !model.lacking.is_empty() {
                let lacking = model.lacking.iter().map(|hkl| hkl.map(f64::from));
                warnings.push(format!(
                    "{}: the list of intensities lacks {} of the reflections in the range, which \
                     count as zero: {}",
                    phase.name,
                    model.lacking.len(),
                    listed(&lacking.collect::<Vec<_>>()),
                ));
            }
        }
        warnings
    }

    /// The reflections that the calculated pattern is without, though they have a Bragg angle, and
    /// those without a factor that others have.
    pub fn left_out(&self, params: &Params) -> Result<Vec<String>, EngineError> {
        if self.terms.paired().is_some() {
            return Ok(Vec::new());
        }
        if self.terms.list().is_some() {
            let mut found = Vec::new();
            for p in 0..self.phases.len() {
                let mut own = self.indices(p, params)?;
                own.retain(|&hkl| self.terms.unlisted(p, hkl));
                found.extend(self.without_factor(p, &own));
            }
            return Ok(found);
        }
        let at = self.values(params)?;
        let lines = self.lines(params)?;
        let x = &self.setup.data.two_theta;
        let inside = x[0]..=x[x.len() - 1];
        let mut found = Vec::new();
        let phases = self.phases.iter().enumerate();
        for (p, phase) in phases.filter(|(_, phase)| phase.stack.is_none()) {
            let cell = self.cell(p, params)?;
            let indices = self.indices(p, params)?;
            let (d, _) = spacing(phase, &self.lattice_values(p, params)?, &indices)?;
            let areas = phase.extracted || phase.has_areas();
            let (mut lost, mut without, mut unlisted) = (Vec::new(), Vec::new(), Vec::new());
            for (r, &hkl) in indices.iter().enumerate() {
                let ray = |l: usize| self.ray(p, (hkl, self.kind(p, r)), cell, (l, lines[l]), d[r]);
                let rays: Vec<Ray> = (0..lines.len()).filter_map(ray).collect();
                if rays.iter().any(|ray| !self.has_place(ray, &at)) {
                    lost.push(hkl);
                }
                if areas && !rays.is_empty() && ray(0).is_none() {
                    without.push(hkl);
                }
                if (rays.first()).is_some_and(|ray| inside.contains(&self.base(ray)))
                    && self.terms.unlisted(p, hkl)
                {
                    unlisted.push(hkl);
                }
            }
            let name = &self.setup.phases[p].name;
            for (hkl, why) in [
                (
                    &lost,
                    "the shifts take them off the scale, or their profile is not defined there",
                ),
                (
                    &without,
                    "their areas belong to the first wavelength, which has no angle for them",
                ),
                (
                    &phase.beside,
                    "they reach into the data, but their lines of the first wavelength are more than a width outside",
                ),
            ] {
                if !hkl.is_empty() {
                    let (count, some) = (hkl.len(), listed(hkl));
                    found.push(format!(
                        "{name}: left out, whole or in part, {count} of the reflections, as {why}: \
                         {some}"
                    ));
                }
            }
            found.extend(self.without_factor(p, &unlisted));
        }
        Ok(found)
    }

    fn without_factor(&self, p: usize, unlisted: &[[f64; 3]]) -> Option<String> {
        (!unlisted.is_empty()).then(|| {
            format!(
                "{}: {} of the reflections have no factor in the list for them and keep their \
                 intensity: {}",
                self.setup.phases[p].name,
                unlisted.len(),
                listed(unlisted)
            )
        })
    }

    fn has_place(&self, ray: &Ray, at: &Values) -> bool {
        let shift = self.terms.shift(ray, &at.terms);
        let tails = self.terms.tails(ray, &at.terms);
        let inside = |shift: &Effect| {
            let position = self.base(ray) + shift.value;
            self.span(ray, position, tails.as_ref(), at).is_some()
        };
        let layered = self.terms.depth(ray, &at.terms).is_none_or(|(depth, own)| {
            let factor = self.terms.unit();
            (self.layers.iter()).all(|&(x, w)| {
                inside(&Terms::in_layer(&factor, &shift, &depth.layer(x, w), &own).1)
            })
        });
        inside(&shift) && layered
    }

    /// What the shapes have to say about the line in the data that they spread the most.
    pub fn shape_warning(&self, params: &Params) -> Result<Option<String>, EngineError> {
        if !self.terms.has_peaks() {
            return Ok(None);
        }
        let x = &self.setup.data.two_theta;
        let inside = x[0]..=x[x.len() - 1];
        let widest = self
            .arcs(params)?
            .into_iter()
            .filter(|arc| inside.contains(&arc.position))
            .map(|arc| {
                let span = (arc.span[1] - arc.span[0]) / arc.narrow();
                (span, arc.position)
            })
            .max_by(|a, b| a.0.total_cmp(&b.0));
        Ok(widest.and_then(|(span, position)| {
            let mut shapes = self.shapes.iter();
            shapes.find_map(|shape| shape.warning(span, position))
        }))
    }

    /// Reject parameters that a term or a shape does not allow.
    pub fn check_conditions(&self, params: &Params) -> Result<(), EngineError> {
        let shapes = self.shapes.iter().flat_map(|shape| shape.parameters());
        let parts = self.setup.background_parts.iter();
        let parts = parts.flat_map(|part| part.parameters());
        let own = self.terms.parameters.iter().cloned();
        for Parameter { name, limits, .. } in own.chain(shapes).chain(parts) {
            let value = value(params, &name)?;
            // The fit keeps the others within them, up to rounding.
            if params[&name].state == State::Fixed && !(limits[0]..=limits[1]).contains(&value) {
                let fault = beyond(value, limits);
                return Err(EngineError::Unsupported(format!(
                    "{name} = {value} is {fault}"
                )));
            }
        }
        for condition in self.conditions(params)? {
            if !is_met(&condition, params)? {
                return Err(EngineError::Unsupported(condition.broken));
            }
        }
        Ok(())
    }

    /// The Chebyshev polynomials of the first kind of the background over the measured range.
    fn chebyshev(&self) -> &[Vec<f64>] {
        self.polynomials.get_or_init(|| {
            let [low, high] = self.nodes.range;
            let angles = self.nodes.x.iter().map(|x| {
                let t: f64 = (2.0 * x - low - high) / (high - low);
                t.clamp(-1.0, 1.0).acos()
            });
            let angles: Vec<f64> = angles.collect();
            execution().map_ordered(self.setup.background_terms, 2, |order| {
                let values = angles.iter().map(|angle| (order as f64 * angle).cos());
                self.nodes.mean(values.collect())
            })
        })
    }

    fn background_parts(&self, params: &Params) -> Result<BackgroundParts, EngineError> {
        let BackgroundParts { curves, by_place } =
            self.background_parts_at(&self.nodes.x, params)?;
        let mean = |fine: Curve| Curve {
            value: self.nodes.mean(fine.value),
            by_parameters: (fine.by_parameters.into_iter())
                .map(|row| self.nodes.mean(row))
                .collect(),
        };
        Ok(BackgroundParts {
            curves: curves.into_iter().map(mean).collect(),
            by_place: (by_place.into_iter())
                .map(|(name, row)| (name, self.nodes.mean(row)))
                .collect(),
        })
    }

    fn background_parts_at(
        &self,
        x: &[f64],
        params: &Params,
    ) -> Result<BackgroundParts, EngineError> {
        let parts = &self.setup.background_parts;
        let bank = match self.terms.bank() {
            Some(bank) if parts.iter().any(|part| part.debye().is_some()) => {
                let values = self.values(params)?;
                Some(bank.momenta(x, self.terms.of_bank(&values.terms))?)
            }
            _ => None,
        };
        let [zero, wavelength] = Debye::PLACES;
        let given = |name: &str| {
            let is_there = self.entries.contains_key(name);
            is_there.then(|| value(params, name)).transpose()
        };
        let (zero, wavelength) = (given(zero)?.unwrap_or(0.0), given(wavelength)?);
        let first = self.terms.place_of_bank().start;
        let name_of = |i: usize| match bank {
            Some(_) => self.terms.parameters[first + i].name.clone(),
            None => Debye::PLACES[i].to_owned(),
        };
        let mut by_place: Vec<(String, Vec<f64>)> = Vec::new();
        let curves = parts.iter().map(|part| {
            let values = (part.parameters().iter())
                .map(|parameter| value(params, &parameter.name))
                .collect::<Result<Vec<_>, _>>()?;
            let Some(debye) = part.debye() else {
                return Ok(part.evaluate(x, &values));
            };
            let angles;
            let momenta = match &bank {
                Some(own) => own,
                None => {
                    angles = debye.momenta(x, zero, wavelength)?;
                    &angles
                }
            };
            let (curve, by_momentum) = debye.at(&momenta.q, &values);
            for (i, slopes) in &momenta.slopes {
                let name = name_of(*i);
                let known = by_place.iter().position(|(other, _)| *other == name);
                let known = known.unwrap_or_else(|| {
                    by_place.push((name, vec![0.0; x.len()]));
                    by_place.len() - 1
                });
                let sum = &mut by_place[known].1;
                for ((sum, by), slope) in sum.iter_mut().zip(&by_momentum).zip(slopes) {
                    *sum += by * slope;
                }
            }
            Ok(curve)
        });
        let curves = curves.collect::<Result<_, EngineError>>()?;
        Ok(BackgroundParts { curves, by_place })
    }

    /// The background at each point of the data, and its slopes by its parameters.
    fn background(&self, params: &Params) -> Result<(Vec<f64>, ByName), EngineError> {
        let polynomials = self.chebyshev().iter().enumerate();
        let mut slopes: Vec<(String, Vec<f64>)> = polynomials
            .map(|(i, column)| (format!("pattern/background/{i}"), column.clone()))
            .collect();
        let mut whole = vec![0.0; self.setup.data.two_theta.len()];
        for (name, column) in &slopes {
            let coefficient = value(params, name)?;
            (whole.iter_mut().zip(column)).for_each(|(b, t)| *b += coefficient * t);
        }
        let BackgroundParts { curves, by_place } = self.background_parts(params)?;
        slopes.extend(by_place);
        for (part, curve) in self.setup.background_parts.iter().zip(curves) {
            whole
                .iter_mut()
                .zip(&curve.value)
                .for_each(|(b, v)| *b += v);
            let names = part.parameters().into_iter().map(|own| own.name);
            slopes.extend(names.zip(curve.by_parameters));
        }
        Ok((whole, slopes))
    }

    /// [`Setup::background_least`] for the parameters. With a filter none of them can keep it:
    /// [`Self::filtered`] does.
    fn least(&self) -> Option<f64> {
        let has_filter = self.setup.background_filter.is_some();
        self.setup.background_least.filter(|_| !has_filter)
    }

    /// How far the background is below [`Self::least`] where it is lowest against it.
    pub fn shortfall(&self, params: &Params) -> Result<f64, EngineError> {
        let Some(least) = self.least() else {
            return Ok(0.0);
        };
        let (background, _) = self.background(params)?;
        Ok(background.iter().fold(0.0, |most, b| (least - b).max(most)))
    }

    /// The background above [`Self::least`] at each point; refused where it is below.
    pub fn floor(&self, params: &Params) -> Result<Option<Floor>, EngineError> {
        let Some(least) = self.least() else {
            return Ok(None);
        };
        let (mut above, slopes) = self.background(params)?;
        // Of the size of the background: a step ends at a condition within 10⁻⁶ of an uncertainty.
        let slack = 1.0e-6 * above.iter().fold(least.abs(), |most, b| b.abs().max(most));
        for (b, x) in above.iter_mut().zip(&self.setup.data.two_theta) {
            if *b < least - slack {
                return Err(EngineError::Unsupported(format!(
                    "the background at {x:.4} is below {least}, its least value: it is {b:.6}"
                )));
            }
            *b -= least;
        }
        Ok(Some(Floor { above, slopes }))
    }

    /// Where the `background` of a fit rests on its least value.
    pub fn floor_warning(&self, background: &[f64]) -> Option<String> {
        const NEAR: f64 = 1.0e-5;
        let least = self.setup.background_least?;
        let size = background
            .iter()
            .fold(least.abs(), |most, b| b.abs().max(most));
        let rests: Vec<bool> = (background.iter())
            .map(|b| b - least <= NEAR * size)
            .collect();
        let runs = rests.chunk_by(|a, b| a == b);
        let mut first = 0;
        let mut at = Vec::new();
        for run in runs {
            if run[0] {
                at.push(self.setup.data.two_theta[first + run.len() / 2]);
            }
            first += run.len();
        }
        let shown: Vec<String> = at.iter().take(5).map(|x| format!("{x:.2}")).collect();
        let more = if at.len() > shown.len() { ", …" } else { "" };
        (!at.is_empty()).then(|| {
            format!(
                "the background rests on its least value {least} at {}{more}: the data ask for \
                 less there",
                shown.join(", ")
            )
        })
    }

    /// The data without the parts of the background that are not the polynomial.
    pub fn above_parts(&self, params: &Params) -> Result<Vec<f64>, EngineError> {
        let mut rest = self.setup.data.intensity.clone();
        for curve in (self.background_parts_at(&self.setup.data.two_theta, params)?).curves {
            rest.iter_mut().zip(curve.value).for_each(|(y, b)| *y -= b);
        }
        Ok(rest)
    }

    /// What was given for a part of the data only.
    pub fn range_warnings(&self) -> Vec<String> {
        let x = &self.setup.data.two_theta;
        let (first, last) = (x[0], x[x.len() - 1]);
        let parts = self.setup.background_parts.iter();
        parts
            .filter_map(|part| part.range())
            .filter(|[low, high]| first < *low || *high < last)
            .map(|[low, high]| {
                format!(
                    "the background is given from {low:.2} to {high:.2} and the data go from \
                     {first:.2} to {last:.2}: it is a guess beyond"
                )
            })
            .chain(self.terms.warnings([first, last]))
            .chain(sampling::bin_warning(self.setup).ok().flatten())
            .collect()
    }

    /// With the slow waves F(y - c) of what the calculated pattern c leaves of the data y in the
    /// background. The sum c + F(y - c) follows from the parameters alone, so the fit sees its
    /// exact derivatives (1 - F) ∂c and nothing has to be kept from cycle to cycle. Where that
    /// background would be below [`Setup::background_least`] it is this value, and only the
    /// peaks have slopes. `own` has the columns `wanted`.
    pub fn filtered(
        &self,
        mut own: Evaluation,
        params: &Params,
        wanted: &[String],
    ) -> Result<Evaluation, EngineError> {
        let Some(window) = self.setup.background_filter else {
            return Ok(own);
        };
        let rest: Vec<f64> = (self.setup.data.intensity.iter())
            .zip(&own.y)
            .map(|(y, c)| y - c)
            .collect();
        for (i, slow) in fourier_filter(&rest, window).into_iter().enumerate() {
            own.y[i] += slow;
            own.background[i] += slow;
        }
        let mut rests = Vec::new();
        if let Some(least) = self.setup.background_least {
            for (i, (y, b)) in own.y.iter_mut().zip(&mut own.background).enumerate() {
                if *b < least {
                    *y += least - *b;
                    *b = least;
                    rests.push(i);
                }
            }
        }
        let slopes = match rests.is_empty() || wanted.is_empty() {
            true => Vec::new(),
            false => self.background(params)?.1,
        };
        let points = own.y.len();
        let without = |columns: Vec<Column>, names: &[String]| {
            execution().map_ordered(columns.len(), 2, |i| {
                let Column { start, values } = &columns[i];
                let mut whole = vec![0.0; points];
                whole[*start..start + values.len()].copy_from_slice(values);
                let slow = fourier_filter(&whole, window);
                let largest = |values: &[f64]| values.iter().fold(0.0f64, |m, v| m.max(v.abs()));
                let before = largest(&whole);
                let own = names.get(i);
                let own = own.and_then(|own| slopes.iter().find(|(name, _)| name == own));
                let peaks: Vec<f64> = (rests.iter())
                    .map(|&at| whole[at] - own.map_or(0.0, |(_, slopes)| slopes[at]))
                    .collect();
                whole.iter_mut().zip(slow).for_each(|(v, slow)| *v -= slow);
                rests.iter().zip(peaks).for_each(|(&at, v)| whole[at] = v);
                // A constant or a line goes into the background whole. Its rounding would pass
                // for a derivative.
                if largest(&whole) < 1.0e-9 * before {
                    whole.fill(0.0);
                }
                Column {
                    start: 0,
                    values: whole,
                }
            })
        };
        own.columns = without(own.columns, wanted);
        own.reflections = without(own.reflections, &[]);
        Ok(own)
    }

    /// The pattern at `params` and its derivatives by `wanted`.
    pub fn evaluate(
        &self,
        params: &Params,
        intensities: &Intensities,
        wanted: &[String],
    ) -> Result<Evaluation, EngineError> {
        self.evaluate_with(&Memory::default(), params, intensities, wanted)
    }

    /// `memory` is of this model alone.
    pub fn evaluate_with(
        &self,
        memory: &Memory,
        params: &Params,
        intensities: &Intensities,
        wanted: &[String],
    ) -> Result<Evaluation, EngineError> {
        // Not when the model is made: a crystal can be simulated from one without its list.
        nothing_of_a_list(self.setup)?;
        let is_ratio = self
            .terms
            .list()
            .is_some_and(|list| list.flipping.is_some());
        let points = self.setup.data.two_theta.len() * if is_ratio { 2 } else { 1 };
        let mut spacings = Vec::new();
        let mut d_spacings = Vec::new();
        let mut structures = Vec::new();
        let entries = wanted
            .iter()
            .map(|name| {
                self.entries
                    .get(name)
                    .map(|e| e.slot)
                    .ok_or_else(|| EngineError::UnknownParameter(name.clone()))
            })
            .collect::<Result<Vec<_>, _>>()?;
        if self.terms.paired().is_some() {
            return self.paired(params, &entries);
        }
        let given = self.given(intensities);
        for (p, phase) in self.phases.iter().enumerate() {
            let lattice = self.lattice_values(p, params)?;
            let (d, derivatives) = spacing(phase, &lattice, &self.indices(p, params)?)?;
            structures.push(match given[p] {
                None => self.remembered(p, &d, params, (&entries, memory))?,
                Some(_) => Shared::default(),
            });
            spacings.push(d);
            d_spacings.push(derivatives);
        }
        let peaks = self.peaks(params, &spacings, &structures, &given)?;
        let lattice_jacobians = self
            .phases
            .iter()
            .enumerate()
            .map(|(p, phase)| {
                phase
                    .lattice
                    .cell_jacobian(&self.lattice_values(p, params)?)
                    .map_err(upstream)
            })
            .collect::<Result<Vec<_>, _>>()?;
        let by_lattice = |by_cell: &[f64; 6], p: usize, j: usize| -> f64 {
            let count = self.phases[p].lattice_names.len();
            let slopes = by_cell.iter().enumerate();
            slopes
                .map(|(c, by)| lattice_jacobians[p][c * count + j] * by)
                .sum()
        };
        let wavelengths: Vec<f64> = (self.lines(params)?.iter())
            .map(|line| line.wavelength)
            .collect();
        let movers: Vec<usize> = (0..wavelengths.len()).map(|l| self.mover(l)).collect();
        // Relative change of the wavelength of a peak by that of a line.
        let by_line = |line: usize, peak: usize| match movers[peaks.ray[peak].source] == line {
            true => 1.0 / wavelengths[line],
            false => 0.0,
        };
        let angles: Vec<f64> = peaks.ray.iter().map(|ray| self.along(ray)).collect();
        let alike = Alike::new(&peaks, &angles);
        let turning = entries.iter().map(|&slot| match slot {
            Slot::Wave(p, i) => self.turning(p, i, &peaks, params, given[p].is_some()),
            _ => Ok(Vec::new()),
        });
        let turning = turning.collect::<Result<Vec<_>, _>>()?;
        let broadened = execution().map_ordered(entries.len(), 2, |w| {
            let (slot, turning) = (entries[w], &turning[w]);
            let widens = matches!(
                slot,
                Slot::Term(_) | Slot::Lattice(..) | Slot::Wavelength(_) | Slot::Wave(..)
            );
            if !widens {
                return None;
            }
            let slope = |effect: &Effect, peak: usize| match slot {
                Slot::Term(i) => effect.by_parameters[i],
                Slot::Lattice(p, j) if p == peaks.owner[peak].0 => {
                    let independent = self.phases[p].lattice_names.len();
                    let d_spacing = d_spacings[p][peaks.owner[peak].1 * independent + j];
                    by_lattice(&effect.by_cell, p, j)
                        + effect.by_wavelength * peaks.d_wave_d_spacing[peak] * d_spacing
                }
                Slot::Wavelength(line) => effect.by_wavelength * by_line(line, peak),
                Slot::Wave(..) => {
                    effect.by_wavelength * peaks.d_wave_d_spacing[peak] * turning[peak].d_spacing
                }
                _ => 0.0,
            };
            let slopes = alike.sums((0..peaks.owner.len()).map(|peak| {
                let widths = &peaks.widths[peak];
                let [variance, lorentzian] =
                    [&widths.variance, &widths.lorentzian].map(|part| slope(part, peak));
                let [rise, fall, share] = peaks.tails.get(peak).map_or([0.0; 3], |tails| {
                    [&tails.rise, &tails.fall, &tails.share].map(|part| slope(part, peak))
                });
                let mut all = Broadening::default();
                all[..FORM].copy_from_slice(&[variance, lorentzian, rise, fall, share]);
                let form = widths.form.iter().flat_map(|own| &**own);
                for (own, part) in all[FORM..].iter_mut().zip(form) {
                    *own = slope(part, peak);
                }
                if let Some(turn) = turning.get(peak) {
                    all.iter_mut()
                        .zip(turn.broadening)
                        .for_each(|(a, b)| *a += b);
                }
                (peak, all.map(|slope: f64| peaks.intensity[peak] * slope))
            }));
            let any = slopes.iter().any(|s| *s != Broadening::default());
            any.then_some(slopes)
        });
        let mut broadening = Vec::new();
        let rows: Vec<Option<usize>> = (broadened.into_iter())
            .map(|slopes| {
                broadening.push(slopes?);
                Some(broadening.len() - 1)
            })
            .collect();
        // Derivatives of |F|² (times multiplicity) by one structural parameter.
        let structural = |peak: usize, p: usize, r: usize, slot: Slot| -> f64 {
            let phase = &self.phases[p];
            let count = phase.count();
            let layout = P1ParameterLayout {
                site_count: phase.sites.len(),
            };
            let own = given[p].is_none().then(|| &structures[p][peaks.set[peak]]);
            let row =
                |parameter: usize| own.map_or(0.0, |own| own.derivatives[parameter * count + r]);
            match slot {
                Slot::Coordinate(_, s, k) => (0..3)
                    .map(|axis| {
                        phase.sites[s].directions[k].1[axis] * row(layout.coordinate(s, axis))
                    })
                    .sum(),
                Slot::Occupancy(_, s) => row(layout.occupancy(s)),
                Slot::UIso(_, s) => row(layout.u_iso(s)),
                Slot::UAniso(_, s, k) => {
                    let tensors = phase.sites[s].tensors.iter().flatten();
                    let of = |c: usize| own.map_or(0.0, |o| o.by_tensor[(6 * s + c) * count + r]);
                    tensors
                        .skip(k)
                        .take(1)
                        .map(|(_, tensor)| {
                            tensor
                                .iter()
                                .enumerate()
                                .map(|(c, t)| if *t == 0.0 { 0.0 } else { t * of(c) })
                                .sum::<f64>()
                        })
                        .sum()
                }
                Slot::Wave(_, i) | Slot::Moment(_, i) => {
                    own.map_or(0.0, |own| own.by_own[i * count + r])
                }
                Slot::Radius(_, i) | Slot::Shell(_, i) => {
                    own.map_or(0.0, |own| own.by_shell[i * count + r])
                }
                Slot::Fault(_, i) => own.map_or(0.0, |own| own.by_fault[i * count + r]),
                _ => 0.0,
            }
        };
        // Of the intensity at constant factor, relative to it, from those of |F|² (times
        // multiplicity).
        let answer = |peak: usize, r: usize, by: &dyn Fn(usize) -> f64| -> f64 {
            let others = peaks.others[peak].iter();
            others.fold(peaks.gain[peak] * by(r), |sum, &(other, slope)| {
                sum + slope * by(other)
            })
        };
        let by_structure = |peak: usize, (p, r): (usize, usize), slot: Slot| -> f64 {
            let structure = |r: usize| structural(peak, p, r, slot);
            peaks.scale_of(peak) * peaks.factor[peak].value * answer(peak, r, &structure)
        };
        let gather = |of: usize, chain: &dyn Fn(usize, usize, usize) -> [f64; LOCAL]| {
            let owners = peaks.owner.iter().enumerate();
            let owners = owners.filter(|(_, (p, _))| of == usize::MAX || of == *p);
            let slopes = alike.sums(owners.map(|(peak, &(p, r))| {
                let [by_intensity, by_position, by_angle] = chain(peak, p, r);
                let moved = |by: f64| match by == 0.0 {
                    true => 0.0,
                    false => peaks.intensity[peak] * by,
                };
                (peak, [by_intensity, moved(by_position), moved(by_angle)])
            }));
            (slopes.into_iter().enumerate())
                .filter(|(_, by)| *by != [0.0; LOCAL])
                .collect::<Vec<_>>()
        };
        // Of what the rules of the shapes go by.
        let by_spacing: Vec<f64> = match self.terms.bank() {
            None => peaks.d_bragg_d_spacing.clone(),
            Some(bank) if self.has_shape() => {
                peaks.ray.iter().map(|ray| bank.place(ray)[1]).collect()
            }
            Some(_) => vec![0.0; peaks.ray.len()],
        };
        let by_lines = execution().map_ordered(entries.len(), 2, |w| {
            let slot = entries[w];
            match slot {
                Slot::Term(i) => gather(usize::MAX, &|peak, _, _| {
                    let factor = peaks.factor[peak].by_parameters[i];
                    [
                        peaks.scale_of(peak) * peaks.strength[peak] * factor,
                        peaks.shift[peak].by_parameters[i],
                        0.0,
                    ]
                }),
                // |F|² stays: it belongs to the reflection.
                Slot::Wavelength(line) => gather(usize::MAX, &|peak, p, r| {
                    let own = by_line(line, peak);
                    let (factor, shift) = (&peaks.factor[peak], &peaks.shift[peak]);
                    let d_bragg = -peaks.d_bragg_d_spacing[peak] * spacings[p][r];
                    let by_first = factor.value * peaks.by_first[peak];
                    let d_factor = factor.by_wavelength + factor.by_two_theta * d_bragg - by_first;
                    let through_first = match line {
                        0 => by_first / wavelengths[0],
                        _ => 0.0,
                    };
                    [
                        peaks.scale_of(peak)
                            * peaks.strength[peak]
                            * (d_factor * own + through_first),
                        (d_bragg * (1.0 + shift.by_two_theta) + shift.by_wavelength) * own,
                        d_bragg * own,
                    ]
                }),
                Slot::Shape(_) | Slot::Background(_) | Slot::BackgroundPart(..) => Vec::new(),
                Slot::Scale(p) => gather(p, &|peak, _, _| match peaks.is_apart.get(peak) {
                    Some(true) => [0.0; LOCAL],
                    _ => [peaks.factor[peak].value * peaks.strength[peak], 0.0, 0.0],
                }),
                Slot::Lattice(p, j) => {
                    let independent = self.phases[p].lattice_names.len();
                    let count = self.phases[p].count();
                    gather(p, &|peak, p, r| {
                        let d_spacing = d_spacings[p][r * independent + j];
                        // The cell enters |F|² only through sin θ/λ = 1/(2d), via f and the
                        // displacement factor.
                        let structure = |r: usize| match given[p] {
                            None => (0..6)
                                .map(|c| {
                                    lattice_jacobians[p][c * independent + j]
                                        * structures[p][peaks.set[peak]].derivatives[c * count + r]
                                })
                                .sum(),
                            Some(_) => 0.0,
                        };
                        let factor = &peaks.factor[peak];
                        let d_bragg = peaks.d_bragg_d_spacing[peak] * d_spacing;
                        let d_wave = peaks.d_wave_d_spacing[peak] * d_spacing;
                        let shift = &peaks.shift[peak];
                        let d_factor = by_lattice(&factor.by_cell, p, j)
                            + factor.by_two_theta * d_bragg
                            + factor.by_wavelength * d_wave;
                        [
                            peaks.scale_of(peak)
                                * (d_factor * peaks.strength[peak]
                                    + factor.value * answer(peak, r, &structure)),
                            d_bragg * (1.0 + shift.by_two_theta)
                                + shift.by_wavelength * d_wave
                                + by_lattice(&shift.by_cell, p, j),
                            by_spacing[peak] * d_spacing,
                        ]
                    })
                }
                Slot::Wave(p, _) => gather(p, &|peak, p, r| {
                    let turn = &turning[w][peak];
                    let (factor, shift) = (&peaks.factor[peak], &peaks.shift[peak]);
                    let d_bragg = peaks.d_bragg_d_spacing[peak] * turn.d_spacing;
                    let d_wave = peaks.d_wave_d_spacing[peak] * turn.d_spacing;
                    let d_factor = factor.value * turn.factor
                        + factor.by_two_theta * d_bragg
                        + factor.by_wavelength * d_wave;
                    let structure = |r: usize| structural(peak, p, r, slot);
                    [
                        peaks.scale_of(peak)
                            * (d_factor * peaks.strength[peak]
                                + factor.value * answer(peak, r, &structure)),
                        d_bragg * (1.0 + shift.by_two_theta)
                            + shift.by_wavelength * d_wave
                            + turn.shift,
                        by_spacing[peak] * turn.d_spacing,
                    ]
                }),
                Slot::Coordinate(p, ..)
                | Slot::Occupancy(p, _)
                | Slot::UIso(p, _)
                | Slot::UAniso(p, ..)
                | Slot::Radius(p, _)
                | Slot::Shell(p, _)
                | Slot::Fault(p, _)
                | Slot::Moment(p, _) => gather(p, &|peak, p, r| {
                    [by_structure(peak, (p, r), slot), 0.0, 0.0]
                }),
                Slot::Amplitude(p) => gather(p, &|_, _, _| [0.0; LOCAL]),
            }
        });
        let moments = (0..entries.len()).filter_map(|w| match entries[w] {
            Slot::Moment(p, _) => Some((w, p)),
            _ => None,
        });
        let moments: Vec<_> = moments.collect();
        let sizes = execution().map_ordered(moments.len(), 2, |m| {
            let (w, p) = moments[m];
            gather(p, &|peak, p, r| {
                let whole = peaks.scale_of(peak) * peaks.factor[peak].value * peaks.strength[peak];
                let own = by_structure(peak, (p, r), entries[w]);
                [own.abs() + whole.abs(), 0.0, 0.0]
            })
        });
        let moving = by_lines.len() + sizes.len();
        let mut moves = vec![Vec::new(); alike.first.len()];
        for (row, own) in by_lines.iter().chain(&sizes).enumerate() {
            for &(line, by) in own {
                moves[line].push((row, by));
            }
        }
        let heights = given.iter().any(Option::is_some);
        let values = self.values(params)?;
        let whole = alike.sums(peaks.intensity.iter().map(|own| [*own]).enumerate());
        let whole: Vec<f64> = whole.into_iter().map(|[own]| own).collect();
        let first = alike.first.iter();
        let position: Vec<f64> = first.clone().map(|&line| peaks.position[line]).collect();
        let angles: Vec<f64> = first.clone().map(|&line| angles[line]).collect();
        let widths: Vec<&Widths> = first.clone().map(|&line| &peaks.widths[line]).collect();
        let tails: Vec<&Tails> = first.filter_map(|&line| peaks.tails.get(line)).collect();
        let mut profiles = Vec::new();
        let mut start = 0;
        for ((shape, values), &end) in self.shapes.iter().zip(&values.shapes).zip(&alike.ends) {
            let broadening: Vec<_> = (broadening.iter())
                .map(|slopes| slopes[start..end].to_vec())
                .collect();
            let Profile {
                accumulation,
                broadening: first_broadening,
                own,
            } = shape.profile(
                &self.nodes,
                &ShapePeaks {
                    position: &position[start..end],
                    angle: &angles[start..end],
                    intensity: &whole[start..end],
                    widths: &widths[start..end],
                    tails: match tails.as_slice() {
                        [] => &[],
                        tails => &tails[start..end],
                    },
                    broadening: &broadening,
                    moves: &moves[start..end],
                    rows: moving,
                    heights,
                },
                values,
            )?;
            profiles.push((accumulation, first_broadening, own, start..end));
            start = end;
        }
        let global = |k: usize, row: usize| &profiles[k].0.global[row];
        let height = |number: usize| -> (usize, &[f64]) {
            if let Some(&point) = peaks.point.get(number) {
                return (point, &[1.0]);
            }
            let mut profiles = profiles.iter();
            let found = profiles.find(|(.., run)| run.contains(&number));
            let (profile, .., run) = found.expect("every peak has a shape");
            let own = &profile.heights[number - run.start];
            (own.start, &own.values)
        };

        let mut background = vec![0.0; points];
        for (i, column) in self.chebyshev().iter().enumerate() {
            let coefficient = value(params, &format!("pattern/background/{i}"))?;
            for (b, t) in background.iter_mut().zip(column) {
                *b += coefficient * t;
            }
        }
        let parts = self.background_parts(params)?;
        for part in &parts.curves {
            background
                .iter_mut()
                .zip(&part.value)
                .for_each(|(b, v)| *b += v);
        }
        let mut y = background.clone();
        for (profile, ..) in &profiles {
            y.iter_mut()
                .zip(&profile.y)
                .for_each(|(y, other)| *y += other);
        }
        for (&point, intensity) in peaks.point.iter().zip(&peaks.intensity) {
            y[point] += intensity;
        }

        let widen = |values: &mut [f64], w: usize| {
            let Some(row) = rows[w] else { return };
            for (k, (_, first, ..)) in profiles.iter().enumerate() {
                for (v, width) in values.iter_mut().zip(global(k, first + row)) {
                    *v += width;
                }
            }
        };
        let mut sums = vec![vec![0.0; points]; moving];
        for (profile, ..) in &profiles {
            for (sum, moved) in sums.iter_mut().zip(&profile.moved) {
                (sum.iter_mut().zip(moved)).for_each(|(sum, moved)| *sum += moved);
            }
        }
        for (&point, moves) in peaks.point.iter().zip(&moves) {
            for (row, [by_intensity, ..]) in moves {
                sums[*row][point] += by_intensity;
            }
        }
        let sizes = sums.split_off(entries.len());
        // An angle that a powder does not tell leaves the rounding of what cancels, and the
        // refinement would follow it.
        let largest = |values: &[f64]| values.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
        for ((w, _), size) in moments.iter().zip(&sizes) {
            if largest(&sums[*w]) <= ROUNDED * largest(size) {
                sums[*w].fill(0.0);
            }
        }
        let columns = entries.iter().zip(sums).enumerate();
        let columns = columns.map(|(w, (&slot, mut values))| {
            match slot {
                Slot::Shape(n) => {
                    for &(k, i) in &self.of_shapes[n] {
                        let row = global(k, profiles[k].2 + i);
                        values
                            .iter_mut()
                            .zip(row)
                            .for_each(|(sum, own)| *sum += own);
                    }
                }
                Slot::Background(i) => values.clone_from(&self.chebyshev()[i]),
                Slot::BackgroundPart(k, i) => {
                    values.clone_from(&parts.curves[k].by_parameters[i]);
                }
                _ => widen(&mut values, w),
            }
            for (_, slopes) in (parts.by_place.iter()).filter(|(name, _)| *name == wanted[w]) {
                (values.iter_mut().zip(slopes)).for_each(|(sum, by)| *sum += by);
            }
            Column { start: 0, values }
        });
        let columns = columns.collect();

        let mut reflections = Vec::new();
        if !matches!(intensities, Intensities::Structure) {
            let mut count = 0;
            let mut firsts = Vec::new();
            for (phase, given) in self.phases.iter().zip(&given) {
                firsts.push(given.as_ref().map(|_| count));
                count += given.as_ref().map_or(0, |_| phase.count());
            }
            let mut owned = vec![Vec::new(); count];
            for (peak, &(p, r)) in peaks.owner.iter().enumerate() {
                if let Some(first) = firsts[p] {
                    owned[first + r].push(peak);
                }
            }
            reflections = execution().map_ordered(count, 2, |k| {
                let spans = owned[k].iter().map(|&peak| {
                    let (start, heights) = height(alike.of[peak]);
                    (start, start + heights.len())
                });
                let start = spans.clone().map(|s| s.0).min().unwrap_or(0);
                let end = spans.map(|s| s.1).max().unwrap_or(0).max(start);
                let mut values = vec![0.0; end - start];
                for &peak in &owned[k] {
                    let (first, heights) = height(alike.of[peak]);
                    for (v, height) in values[first - start..].iter_mut().zip(heights) {
                        *v += peaks.factor[peak].value * height;
                    }
                }
                Column { start, values }
            });
        }
        let own = Evaluation {
            y,
            background,
            columns,
            reflections,
        };
        if is_ratio {
            return polarized::ratio(own);
        }
        Ok(own)
    }
}

/// Whether a filter with this window can serve these data.
fn evenly_spaced(two_theta: &[f64], window: usize) -> Result<(), EngineError> {
    let last = two_theta.len() - 1;
    let step = (two_theta[last] - two_theta[0]) / last as f64;
    let off = |(i, x): (usize, &f64)| (x - two_theta[0] - step * i as f64).abs() > 0.1 * step;
    let refuse = |reason: String| Err(EngineError::Unsupported(reason));
    if let Some((_, x)) = two_theta.iter().enumerate().find(|&point| off(point)) {
        return refuse(format!(
            "the background filter needs evenly spaced data, which these are not at {x:.4}"
        ));
    }
    // A wave has two points or more; a shorter window would leave nothing to fit.
    if !(3..=last).contains(&window) {
        return refuse(format!(
            "the background filter needs a window from 3 to {last} points, not {window}"
        ));
    }
    Ok(())
}

/// What symmetry leaves of a value that is not a parameter.
fn governed(name: &str, value: f64, sources: &[String]) -> String {
    match sources.is_empty() {
        true => format!("{name} is fixed at {value}"),
        false => format!("{name} follows {}", sources.join(" and ")),
    }
}

/// Of a line by a parameter of the cell or a wavelength.
struct Move {
    name: String,
    two_theta: f64,
    /// Relative.
    wavelength: f64,
    cell: [f64; 6],
}

impl Move {
    fn slope(&self, effect: &Effect) -> f64 {
        let by_cell = effect.by_cell.iter().zip(self.cell);
        effect.by_two_theta * self.two_theta
            + effect.by_wavelength * self.wavelength
            + by_cell.map(|(slope, by)| slope * by).sum::<f64>()
    }
}

/// How far below 0 a width in total may be found, by what narrows it: its condition is linear.
fn slack(narrowing: &Effect) -> f64 {
    1.0e-5 * narrowing.value.abs()
}

fn is_met(condition: &Condition, params: &Params) -> Result<bool, EngineError> {
    Ok(excess(condition, params)? + condition.slack >= 0.0)
}

pub(crate) fn excess(condition: &Condition, params: &Params) -> Result<f64, EngineError> {
    let mut total = condition.offset;
    for (name, c) in &condition.terms {
        total += c * value(params, name)?;
    }
    Ok(total)
}

fn value(params: &Params, name: &str) -> Result<f64, EngineError> {
    params
        .get(name)
        .map(|p| p.value)
        .ok_or_else(|| EngineError::UnknownParameter(name.to_owned()))
}

#[cfg(test)]
mod tests {
    use std::path::Path;
    use std::sync::atomic::{AtomicUsize, Ordering};
    use std::sync::{Arc, Mutex};

    use super::*;
    use crate::engine::PulseShape;
    use crate::engine::made::Made;
    use crate::engine::shapes::{Asymmetry, Split};
    use crate::engine::{
        Amount, Extinction, ExtinctionModel, Line, Listed, Listing, Sampling, Weighting, calculate,
        initial_parameters,
    };

    pub(super) fn setup(sampling: Sampling) -> Setup {
        let points = if sampling == Sampling::Point {
            900
        } else {
            300
        };
        let two_theta: Vec<f64> = (0..points).map(|i| 12.0 + 0.04 * f64::from(i)).collect();
        let cif = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/engine/data/general.cif");
        let line = |wavelength, weight, width| Line {
            wavelength,
            weight,
            width,
        };
        Setup {
            data: Arc::new(crate::io::Pattern {
                intensity: vec![100.0; two_theta.len()],
                two_theta,
                sigma: None,
            }),
            sampling,
            weighting: Some(Weighting::Sqrt),
            lines: vec![line(1.5406, 1.0, 5.0e-4), line(1.5444, 0.5, 6.0e-4)],
            radiation: Radiation::XRay { polarization: 0.55 },
            axial: Some([0.02, 0.03]),
            radius_mm: Some(217.5),
            shape: None,
            phases: vec![Phase::from_cif("g", &cif).unwrap()],
            background_terms: 3,
            background_parts: Vec::new(),
            background_filter: None,
            background_least: None,
            max_iterations: 1,
            terms: vec![Arc::new(Made)],
        }
    }

    fn check(sampling: Sampling, intensities: &Intensities, structural: bool) {
        check_setup(&setup(sampling), intensities, structural);
    }

    fn check_setup(setup: &Setup, intensities: &Intensities, structural: bool) {
        let mut params = initial_parameters(setup).unwrap();
        for phase in &setup.phases {
            params
                .get_mut(&format!("{}/scale", phase.name))
                .unwrap()
                .value = 1.0;
        }
        params.get_mut("pattern/zero").unwrap().value = 0.25;
        params.get_mut("pattern/displacement").unwrap().value = 0.1;
        params.get_mut("pattern/W").unwrap().value = 0.01;
        params.get_mut("g/made/k").unwrap().value = 0.3;
        params.get_mut("g/made/shift").unwrap().value = 0.02;
        params.get_mut("g/made/s").unwrap().value = 0.01;
        // Those that start at zero, where they would hide the slope by the cell.
        for (i, (_, param)) in (params.iter_mut())
            .filter(|(name, _)| name.contains("/shift_") || name.contains("/texture_"))
            .enumerate()
        {
            param.value = 0.02 + 0.003 * i as f64;
        }
        for (name, param) in &mut params {
            if name.contains("/satellite_size") {
                param.value = 2.0;
            }
        }
        if let Some(debye) = params.get_mut("pattern/background/debye1") {
            debye.value = 40.0;
        }
        check_params(setup, params, intensities, structural, 1.0e-3);
    }

    pub(super) fn check_params(
        setup: &Setup,
        params: Params,
        intensities: &Intensities,
        structural: bool,
        limit: f64,
    ) {
        let mut model = Model::new(setup)
            .unwrap()
            .with_tails_to(1.0e-4, &params)
            .unwrap();
        for phase in &mut model.phases {
            phase.extracted |= !structural;
        }
        let ones = vec![100.0; model.reflection_count()];
        let intensities = match intensities {
            Intensities::Structure => Intensities::Structure,
            Intensities::Extracted(_) => Intensities::Extracted(&ones[..model.extracted_count()]),
            Intensities::All(_) => Intensities::All(&ones),
        };
        let memory = Memory::default();
        // Of the largest slope by the parameter, and whether that is too much.
        let error = |name: &String| -> (f64, bool) {
            let wanted = [name.clone()];
            let again = model
                .evaluate_with(&memory, &params, &intensities, &wanted)
                .unwrap();
            let analytic = model.evaluate(&params, &intensities, &wanted).unwrap();
            assert_eq!(again.y, analytic.y, "{name}");
            assert_eq!(
                again.columns[0].values, analytic.columns[0].values,
                "{name}"
            );
            let analytic = model.filtered(analytic, &params, &wanted).unwrap();
            // The pattern is linear in the background, and small steps are lost in rounding.
            let linear = name.strip_prefix("pattern/background/");
            let linear = linear.is_some_and(|order| order.parse::<usize>().is_ok());
            let step = match linear {
                true => 1.0,
                false => 1.0e-5 * params[name].value.abs().max(0.1),
            };
            let at = |sign: f64| {
                let mut moved = params.clone();
                moved.get_mut(name).unwrap().value += sign * step;
                let own = model.evaluate_with(&memory, &moved, &intensities, &[]);
                model.filtered(own.unwrap(), &moved, &[]).unwrap().y
            };
            let difference = |sign: f64| -> Vec<f64> {
                let (up, down) = (at(sign), at(-sign));
                let pairs = up.iter().zip(&down);
                pairs.map(|(u, d)| (u - d) / (2.0 * sign * step)).collect()
            };
            let up = at(1.0);
            let analytic = &analytic.columns[0].values;
            // The error of the plain difference grows with the square of the step.
            let numeric: Vec<f64> = match limit < 1.0e-3 {
                false => difference(1.0),
                true => (difference(1.0).iter().zip(difference(2.0)))
                    .map(|(once, twice)| (4.0 * once - twice) / 3.0)
                    .collect(),
            };
            let largest = analytic.iter().fold(0.0f64, |m, v| m.max(v.abs()));
            let worst = (numeric.iter())
                .zip(analytic)
                .map(|(n, a)| (n - a).abs())
                .fold(0.0, f64::max);
            let rounding = 1.0e-13 * up.iter().fold(0.0f64, |m, v| m.max(v.abs())) / step;
            let is_wrong = worst.is_nan() || worst > limit * largest + rounding;
            (worst / largest, is_wrong)
        };
        let names = params.keys();
        let names: Vec<_> = names
            .filter(|name| structural || model.no_lebail(name).is_none())
            .collect();
        let next = AtomicUsize::new(0);
        let found = Mutex::new(BTreeMap::new());
        std::thread::scope(|scope| {
            for _ in 0..6 {
                scope.spawn(|| {
                    while let Some(&name) = names.get(next.fetch_add(1, Ordering::Relaxed)) {
                        let error = error(name);
                        found.lock().unwrap().insert(name, error);
                    }
                });
            }
        });
        let mut failed = Vec::new();
        for (name, (error, is_wrong)) in found.into_inner().unwrap() {
            println!("{name:<24} {error:.1e}");
            if is_wrong {
                failed.push(name);
            }
        }
        assert!(failed.is_empty(), "{failed:?}");
    }

    /// A bank whose phases have broadening, texture, extinction and shifts of their own.
    fn bank(bins: Option<f64>, pulse: PulseShape) -> (Setup, Params) {
        let mut setup = scattering(setup(Sampling::Point));
        setup.radiation = Radiation::Neutron;
        let time: Vec<f64> = (0..900).map(|i| 11000.0 * 1.0007f64.powi(i)).collect();
        setup.data = Arc::new(crate::io::Pattern {
            intensity: vec![100.0; time.len()],
            two_theta: time,
            sigma: None,
        });
        setup.lines.truncate(1);
        (setup.axial, setup.radius_mm) = (None, None);
        let spec = TimeOfFlight {
            relative_bins: bins,
            spectrum: Some(crate::engine::IncidentSpectrum::Table(vec![
                [9000.0, 700.0],
                [13000.0, 1000.0],
                [23000.0, 400.0],
            ])),
            absorption: Some(crate::engine::BeamAbsorption::Cylinder {
                mu_r: 0.2,
                per_angstrom: 0.3,
                smallest: None,
            }),
            ..TimeOfFlight::new(90.0, 5000.0, pulse)
        };
        setup.background_parts = vec![Arc::new(
            crate::engine::Debye::over_times(4000.0, &[1.6]).unwrap(),
        )];
        let mut params = at_one_angle(&mut setup, TermSpec::TimeOfFlight(spec));
        let mut set = |name: &str, value: f64| params.get_mut(name).unwrap().value = value;
        for (name, value) in [
            ("background/debye1", 60.0),
            ("zero", -4.0),
            ("difA", 3.0),
            ("difB", 2.0),
            ("sigma0", 50.0),
            ("sigma1", 25.0),
            ("sigma2", 1.0),
            ("sigma_over_d2", 30.0),
            ("sigma_times_d", 7.0),
            ("gamma0", 1.0),
            ("gamma1", 2.0),
            ("gamma2", 0.3),
        ] {
            set(&format!("pattern/{name}"), value);
        }
        if pulse == PulseShape::BackToBack {
            set("pattern/alphaQ", 0.2);
            set("pattern/betaQ", 0.02);
        }
        if pulse == PulseShape::Crossover {
            set("pattern/zero_e", 7.0);
            set("pattern/difC_e", 4990.0);
            set("pattern/crossover", 0.4);
        }
        (setup, params)
    }

    fn at_one_angle(setup: &mut Setup, spec: TermSpec) -> Params {
        let phase = 0;
        let specs = [
            spec,
            TermSpec::March {
                phase,
                direction: [0, 0, 1],
                axis: crate::engine::TextureAxis::ScatteringVector,
                r: 0.8,
            },
            TermSpec::Strain {
                phase,
                strain: 1.0e-3,
                mixing: 0.4,
            },
            TermSpec::Size {
                phase,
                diameter: 2000.0,
                mixing: 0.6,
                shape: crate::engine::SizeShape::Quadratic,
                extra: Vec::new(),
            },
            TermSpec::HklShifts {
                phase,
                shifts: vec![
                    crate::engine::HklShift::Form(2),
                    crate::engine::HklShift::Cosine([1, 0, 2]),
                    crate::engine::HklShift::Sine([0, 1, 0]),
                ],
            },
            TermSpec::PhaseZero { phase },
            TermSpec::ModeAmplitudes {
                phase,
                names: vec!["Q1".into()],
            },
            TermSpec::Extinction {
                phase,
                model: ExtinctionModel::Sabine,
                start: 1.0,
            },
            TermSpec::IntensityCurve {
                curve: crate::engine::AngleCurve::Polynomial(vec![
                    1.0,
                    0.5 / setup.data.two_theta[0],
                ]),
            },
        ];
        setup.terms = (specs.iter())
            .map(|spec| spec.build(&setup.phases).unwrap())
            .collect();
        let mut params = initial_parameters(&*setup).unwrap();
        params.get_mut("g/scale").unwrap().value = 1.0;
        for (i, (_, param)) in (params.iter_mut())
            .filter(|(name, _)| name.contains("/shift_"))
            .enumerate()
        {
            param.value = 0.02 + 0.003 * i as f64;
        }
        params
    }

    /// The L edges of lead, 13 to 15.9 keV, are among the data.
    fn energies(sampling: Sampling, shape: crate::engine::SpecimenShape) -> (Setup, Params) {
        let mut setup = setup(sampling);
        setup.phases[0].anomalous = crate::engine::Anomalous {
            table: true,
            sites: [("O1".into(), vec![[1.5, 6.0]])].into(),
        };
        let energy: Vec<f64> = (0..700).map(|i| 12.0 + 0.02 * f64::from(i)).collect();
        setup.data = Arc::new(crate::io::Pattern {
            intensity: vec![100.0; energy.len()],
            two_theta: energy,
            sigma: None,
        });
        setup.lines.truncate(1);
        (setup.axial, setup.radius_mm) = (None, None);
        let spec = EnergyDispersive {
            spectrum: Some(vec![[8.0, 300.0], [16.0, 1000.0], [40.0, 200.0]]),
            absorption: Some(crate::engine::EnergyAbsorption {
                shape,
                size_mm: 0.4,
                coefficients: vec![[8.0, 9.0], [15.2, 1.6], [15.2, 3.0], [40.0, 0.2]],
            }),
            ..EnergyDispersive::new(14.0)
        };
        setup.background_parts = vec![Arc::new(
            crate::engine::Debye::over_energies(20.0, &[1.6]).unwrap(),
        )];
        let mut params = at_one_angle(&mut setup, TermSpec::EnergyDispersive(spec));
        for (name, value) in [
            ("background/debye1", 60.0),
            ("zero", 0.03),
            ("gain", 1.002),
            ("gain2", 1.0e-5),
            ("sigma0", 2.0e-3),
            ("sigma1", 1.0e-4),
            ("sigma2", 3.0e-5),
            ("gamma0", 0.01),
            ("gamma1", 1.0e-3),
        ] {
            params.get_mut(&format!("pattern/{name}")).unwrap().value = value;
        }
        (setup, params)
    }

    #[test]
    fn a_debye_background_goes_by_the_calibration_of_the_bank() {
        const R: f64 = 1.6;
        let sin = 7.0_f64.to_radians().sin();
        let times = bank(None, PulseShape::Symmetric);
        let of_energy = energies(Sampling::Point, crate::engine::SpecimenShape::Plate);
        let time = |d: f64| -4.0 + 5000.0 * d + 3.0 * d * d + 2.0 / d;
        let channel = |d: f64| {
            let energy = 12.398_419_843 / (2.0 * d * sin);
            0.03 + 1.002 * energy + 1.0e-5 * energy * energy
        };
        let places: [&dyn Fn(f64) -> f64; 2] = [&time, &channel];
        for ((mut setup, params), place) in [times, of_energy].into_iter().zip(places) {
            let ends = data_ends(&setup);
            let mut d: Vec<f64> = (0..4000).map(|i| 0.5 + 1.0e-3 * f64::from(i)).collect();
            d.retain(|&d| (ends[0]..ends[1]).contains(&place(d)));
            assert!(d.len() > 100);
            d.sort_by(|a, b| place(*a).total_cmp(&place(*b)));
            setup.data = Arc::new(crate::io::Pattern {
                two_theta: d.iter().map(|&d| place(d)).collect(),
                intensity: vec![100.0; d.len()],
                sigma: None,
            });
            let own = |amplitude: f64| {
                let mut params = params.clone();
                let debye = params.get_mut("pattern/background/debye1").unwrap();
                debye.value = amplitude;
                calculate(&setup, &params).unwrap().background
            };
            for (i, (with, without)) in own(60.0).iter().zip(own(0.0)).enumerate() {
                let x = 2.0 * std::f64::consts::PI * R / d[i];
                let expected = 60.0 * x.sin() / x;
                assert!((with - without - expected).abs() < 1.0e-6, "{}", d[i]);
                let part = |name: &str| Ok(params[name].value);
                let at = setup.data.two_theta[i];
                let alone = crate::engine::background_part_at(&setup, 0, at, part).unwrap();
                assert!((alone - expected).abs() < 1.0e-6, "{}", d[i]);
            }
        }
    }

    #[test]
    fn derivatives_by_energy_match_finite_differences() {
        for (sampling, shape) in [
            (Sampling::Point, crate::engine::SpecimenShape::Cylinder),
            (
                Sampling::Bins { width: 0.02 },
                crate::engine::SpecimenShape::Plate,
            ),
        ] {
            let (mut setup, mut params) = energies(sampling, shape);
            let mut detector = EnergyDispersive::of(&setup).unwrap();
            detector.curve = Some(crate::engine::SpectrumCurve {
                range: [11.0, 27.0],
                terms: 3,
            });
            let spec = TermSpec::EnergyDispersive(detector);
            let of_energy =
                |term: &Arc<dyn Term>| matches!(term.spec(), Some(TermSpec::EnergyDispersive(_)));
            let place = setup.terms.iter().position(of_energy).unwrap();
            setup.terms[place] = spec.build(&setup.phases).unwrap();
            for (i, value) in [(1, 0.5), (2, -0.3), (3, 0.1)] {
                let name = format!("pattern/spectrum/{i}");
                params.insert(
                    name,
                    crate::engine::Param {
                        value,
                        state: State::Free {
                            min: None,
                            max: None,
                        },
                    },
                );
            }
            check_params(&setup, params, &Intensities::Structure, true, 1.0e-6);
        }
        let (setup, params) = energies(Sampling::Point, crate::engine::SpecimenShape::Plate);
        check_params(&setup, params, &Intensities::All(&[]), false, 1.0e-6);
    }

    /// Everything but |F|², which has its own test, written out here; the bins as means over 400
    /// points.
    #[test]
    fn a_pattern_of_energies_matches_a_direct_sum() {
        const WIDTH: f64 = 0.1;
        let (mut setup, _) = energies(Sampling::Point, crate::engine::SpecimenShape::Plate);
        setup.sampling = Sampling::Bins { width: WIDTH };
        let energy: Vec<f64> = (0..140).map(|i| 12.0 + WIDTH * f64::from(i)).collect();
        setup.data = Arc::new(crate::io::Pattern {
            intensity: vec![100.0; energy.len()],
            two_theta: energy,
            sigma: None,
        });
        setup.terms.truncate(1);
        setup.background_parts.clear();
        let mut params = initial_parameters(&setup).unwrap();
        let [scale, zero, gain, bend] = [2.0, 0.03, 1.002, 1.0e-4];
        let (sigma, gamma) = ([2.0e-3, 1.0e-4, 3.0e-6], [0.01, 1.0e-3]);
        for (name, value) in [
            ("g/scale", scale),
            ("pattern/zero", zero),
            ("pattern/gain", gain),
            ("pattern/gain2", bend),
            ("pattern/sigma0", sigma[0]),
            ("pattern/sigma1", sigma[1]),
            ("pattern/sigma2", sigma[2]),
            ("pattern/gamma0", gamma[0]),
            ("pattern/gamma1", gamma[1]),
        ] {
            params.get_mut(name).unwrap().value = value;
        }
        for (name, param) in &mut params {
            if name.starts_with("pattern/background") {
                param.value = 0.0;
            }
        }
        let model = (Model::new(&setup).unwrap())
            .with_reflections(&params)
            .unwrap();
        let phase = &model.phases[0];
        let lattice = model.lattice_values(0, &params).unwrap();
        let (d, _) = spacing(phase, &lattice, &phase.indices(&[])).unwrap();
        let strengths = &model.structures(0, &d, &params, &[]).unwrap()[0].intensity;
        let ln = f64::ln;
        // A straight line of ln μ by ln E, and the natural cubic spline through three points.
        let mu = |e: f64| {
            let [[e0, m0], [e1, m1]]: [[f64; 2]; 2] = match e < 15.2 {
                true => [[8.0, 9.0], [15.2, 1.6]],
                false => [[15.2, 3.0], [40.0, 0.2]],
            };
            m0 * (m1 / m0).powf(ln(e / e0) / ln(e1 / e0))
        };
        let spectrum = |e: f64| {
            let (h, y) = ([8.0, 24.0], [300.0, 1000.0, 200.0].map(ln));
            let bend = 3.0 * ((y[2] - y[1]) / h[1] - (y[1] - y[0]) / h[0]) / (h[0] + h[1]);
            let (i, from_knot) = if e < 16.0 {
                (0, e - 8.0)
            } else {
                (1, 40.0 - e)
            };
            let (end, t) = ([y[0], y[2]][i], from_knot / h[i]);
            (end + t * (y[1] - end) - bend * h[i].powi(2) / 6.0 * (t - t.powi(3))).exp()
        };
        let secant = 1.0 / 14.0f64.to_radians().cos();
        let peaks: Vec<[f64; 4]> = (d.iter().zip(strengths))
            .map(|(d, strength)| {
                let e = 12.398_419_84 / (2.0 * d * 7.0f64.to_radians().sin());
                let depths = (0..2000).map(|i| (f64::from(i) + 0.5) / 2000.0);
                let absorbed: f64 = depths
                    .map(|x| (-mu(e) * 0.4 * (x + (1.0 - x) * secant)).exp())
                    .sum::<f64>()
                    / 2000.0;
                let area = scale * strength * d * d * spectrum(e) * absorbed;
                let g = (8.0 * std::f64::consts::LN_2)
                    * (sigma[0] + sigma[1] * e + sigma[2] * e * e + variance_floor(&setup));
                let (g, l) = (g.sqrt(), gamma[0] + gamma[1] * e);
                // Thompson, Cox & Hastings, J. Appl. Cryst. 20 (1987) 79.
                let sum = g.powi(5)
                    + 2.69269 * g.powi(4) * l
                    + 2.42843 * g.powi(3) * l * l
                    + 4.47163 * g * g * l.powi(3)
                    + 0.07842 * g * l.powi(4)
                    + l.powi(5);
                let fwhm = sum.powf(0.2);
                let q = l / fwhm;
                let eta = 1.36603 * q - 0.47719 * q * q + 0.11116 * q.powi(3);
                [zero + gain * e + bend * e * e, area, fwhm, eta]
            })
            .collect();
        let at = |x: f64| -> f64 {
            let one = |&[position, area, fwhm, eta]: &[f64; 4]| {
                let u = 2.0 * (x - position) / fwhm;
                let gauss = (std::f64::consts::LN_2 / std::f64::consts::PI).sqrt()
                    * (-std::f64::consts::LN_2 * u * u).exp();
                let lorentz = 1.0 / (std::f64::consts::PI * (1.0 + u * u));
                area * 2.0 / fwhm * (eta * lorentz + (1.0 - eta) * gauss)
            };
            peaks.iter().map(one).sum()
        };
        let found = calculate(&setup, &params).unwrap().calculated;
        let expected: Vec<f64> = (setup.data.two_theta.iter())
            .map(|x| {
                let offsets = (0..400).map(|i| ((f64::from(i) + 0.5) / 400.0 - 0.5) * WIDTH);
                offsets.map(|offset| at(x + offset)).sum::<f64>() / 400.0
            })
            .collect();
        let highest = expected.iter().copied().fold(0.0, f64::max);
        let worst = (found.iter().zip(&expected))
            .map(|(a, b)| (a - b).abs() / highest)
            .fold(0.0, f64::max);
        println!("{} lines, {worst:.1e} of the highest", peaks.len());
        assert!(worst < 1.0e-4, "{worst}");
    }

    #[test]
    fn energy_dispersive_intensities_match_a_direct_sum() {
        let (setup, _) = energies(Sampling::Point, crate::engine::SpecimenShape::Plate);
        matches_a_direct_sum(&setup, &[0]);
    }

    fn check_bank(pulse: PulseShape) {
        for bins in [None, Some(7.0e-4)] {
            let (setup, params) = bank(bins, pulse);
            check_params(&setup, params, &Intensities::Structure, true, 1.0e-6);
        }
        let (setup, params) = bank(None, pulse);
        check_params(&setup, params, &Intensities::All(&[]), false, 1.0e-6);
        let (mut setup, mut params) = two_in_a_bank(pulse);
        let mut curved = TimeOfFlight::of(&setup).unwrap();
        curved.curve = Some(crate::engine::SpectrumCurve {
            range: [10000.0, 24000.0],
            terms: 3,
        });
        let is_bank = |term: &Arc<dyn Term>| matches!(term.spec(), Some(TermSpec::TimeOfFlight(_)));
        let place = setup.terms.iter().position(is_bank).unwrap();
        setup.terms[place] = (TermSpec::TimeOfFlight(curved))
            .build(&setup.phases)
            .unwrap();
        for (i, value) in [(1, 0.5), (2, -0.3), (3, 0.1)] {
            let state = State::Free {
                min: None,
                max: None,
            };
            let own = crate::engine::Param { value, state };
            params.insert(format!("pattern/spectrum/{i}"), own);
        }
        let all = Intensities::All(&[]);
        check_params(
            &setup,
            params.clone(),
            &Intensities::Structure,
            true,
            1.0e-6,
        );
        check_params(&setup, params, &all, false, 1.0e-6);
    }

    /// Of the phases of [`bank`], the second has parameters of its own besides.
    fn two_in_a_bank(pulse: PulseShape) -> (Setup, Params) {
        let (mut setup, mut params) = bank(None, pulse);
        let mut second = setup.phases[0].clone();
        (second.name, second.own_widths) = ("h".into(), true);
        setup.phases.push(second);
        let mut all = initial_parameters(&setup).unwrap();
        for (name, param) in &mut all {
            if let Some(known) = params.get(name) {
                *param = known.clone();
            }
        }
        params = all;
        params.get_mut("h/scale").unwrap().value = 0.7;
        params.get_mut("h/a").unwrap().value *= 1.003;
        for (name, value) in [
            ("sigma0", 9.0),
            ("sigma1", -4.0),
            ("sigma2", 0.7),
            ("sigma_over_d2", 6.0),
            ("sigma_times_d", -1.5),
            ("gamma0", 0.6),
            ("gamma1", -0.5),
            ("gamma2", 0.1),
            ("alpha0", 0.04),
            ("alpha1", -0.03),
            ("alphaQ", 0.05),
            ("beta0", 0.004),
            ("beta1", -0.002),
            ("betaQ", 0.003),
            ("kappa", 2.0),
            ("alpha0_e", 0.1),
            ("alpha1_e", -0.2),
            ("alpha0_t", 0.3),
            ("alpha1_t", 0.1),
            ("beta0_e", 0.5),
            ("beta1_e", -0.4),
            ("beta0_t", 1.5),
            ("beta1_t", 0.7),
            ("muR", 0.1),
            ("muR_per_A", -0.05),
        ] {
            if let Some(param) = params.get_mut(&format!("h/{name}")) {
                param.value = value;
            }
        }
        (setup, params)
    }

    /// What a phase has of its own does what the same added to the pattern does to it.
    #[test]
    fn a_phase_of_a_bank_adds_its_own_to_the_pattern() {
        for pulse in [
            PulseShape::BackToBack,
            PulseShape::IkedaCarpenter,
            PulseShape::Crossover,
            PulseShape::Symmetric,
        ] {
            let (setup, mut params) = two_in_a_bank(pulse);
            params.get_mut("g/scale").unwrap().value = 0.0;
            let mut moved = params.clone();
            let own: Vec<_> = (params.keys())
                .filter_map(|name| {
                    let of_pattern = format!("pattern/{}", name.strip_prefix("h/")?);
                    params
                        .contains_key(&of_pattern)
                        .then_some((name, of_pattern))
                })
                .collect();
            let of_time = ["zero", "difC", "difA", "difB", "crossover"];
            let shared = params
                .keys()
                .filter_map(|name| name.strip_prefix("pattern/"));
            let shared = shared.filter(|name| {
                !of_time.iter().any(|start| name.starts_with(start)) && !name.contains('/')
            });
            assert_eq!(own.len(), shared.count());
            for (name, of_pattern) in own {
                let value = std::mem::take(&mut moved.get_mut(name).unwrap().value);
                assert!(value != 0.0, "{name}");
                moved.get_mut(&of_pattern).unwrap().value += value;
            }
            let of = |params: &Params| calculate(&setup, params).unwrap().calculated;
            let (split, whole) = (of(&params), of(&moved));
            let highest = whole.iter().fold(0.0, |most: f64, y| most.max(*y));
            for (a, b) in split.iter().zip(&whole) {
                assert!((a - b).abs() < 1.0e-9 * highest, "{pulse:?}: {a} {b}");
            }
        }
    }

    #[test]
    fn what_a_phase_adds_leaves_every_sum_positive() {
        for (pulse, name, value, message) in [
            (
                PulseShape::BackToBack,
                "sigma0",
                -500.0,
                "Gaussian variance",
            ),
            (PulseShape::BackToBack, "gamma0", -90.0, "Lorentzian width"),
            (PulseShape::BackToBack, "alpha0", -9.0, "rate of rise"),
            (PulseShape::BackToBack, "beta0", -9.0, "rate of fall"),
            (PulseShape::IkedaCarpenter, "beta0", -30.0, "below 0.001"),
            (PulseShape::IkedaCarpenter, "kappa", -50.0, "below 0.001"),
            (PulseShape::Crossover, "alpha0_e", -90.0, "time of rise"),
            (PulseShape::Crossover, "muR", -2.0, "absorption"),
        ] {
            let (setup, mut params) = two_in_a_bank(pulse);
            calculate(&setup, &params).unwrap();
            params.get_mut(&format!("h/{name}")).unwrap().value = value;
            let error = calculate(&setup, &params).err().unwrap().to_string();
            assert!(error.contains(message), "{name}: {error}");
            assert!(error.contains("of the pattern and h together"), "{error}");
        }
    }

    #[test]
    fn epithermal_neutrons_without_a_share_may_have_a_negative_time() {
        let (setup, mut params) = two_in_a_bank(PulseShape::Crossover);
        let bank = |params: &mut Params, constants: [f64; 4]| {
            let names = ["alpha0_e", "alpha1_e", "alpha0_t", "alpha1_t"];
            for (name, value) in names.iter().zip(constants) {
                params.get_mut(&format!("pattern/{name}")).unwrap().value = value;
                params.get_mut(&format!("h/{name}")).unwrap().value = 0.0;
            }
            params.get_mut("pattern/crossover_width").unwrap().value = 4.0;
        };
        // All thermal, then all epithermal.
        for (place, constants) in [
            (9.0, [-60.0, 1.0, 5.0, 0.1]),
            (-9.0, [5.0, 0.1, -60.0, 1.0]),
        ] {
            bank(&mut params, constants);
            params.get_mut("pattern/crossover").unwrap().value = place;
            calculate(&setup, &params).unwrap();
            params.get_mut("pattern/crossover").unwrap().value = -place;
            let error = calculate(&setup, &params).err().unwrap().to_string();
            assert!(error.contains("time of rise"), "{error}");
        }
    }

    /// Values of a single reflection do what those of the whole axis do to a pattern that has no
    /// other line, but for the `tails` of the lines beside it, which broaden with the axis only.
    fn check_single(
        mut setup: Setup,
        spec: TermSpec,
        x: [f64; 2],
        widths: &[(&str, f64)],
        own: &[f64],
        tails: f64,
    ) {
        const POINTS: usize = 400;
        let step = (x[1] - x[0]) / POINTS as f64;
        setup.data = Arc::new(crate::io::Pattern {
            two_theta: (0..POINTS).map(|i| x[0] + step * i as f64).collect(),
            intensity: vec![100.0; POINTS],
            sigma: None,
        });
        let single = crate::engine::Single::new(0, &setup.phases[0], &[[1, 1, 0]]).unwrap();
        setup.terms = vec![
            spec.build(&setup.phases).unwrap(),
            Arc::new(match own.len() {
                3 => single.of_axis(),
                _ => single.of_axis().with_pulse(),
            }),
        ];
        let mut params = initial_parameters(&setup).unwrap();
        for &(name, value) in widths {
            params.get_mut(name).unwrap().value = value;
        }
        let names = [
            ("pattern/zero", "g/shift_1_1_0"),
            ("pattern/sigma0", "g/variance_1_1_0"),
            ("pattern/gamma0", "g/lorentzian_1_1_0"),
            ("pattern/alpha0", "g/rise_1_1_0"),
            ("pattern/beta0", "g/fall_1_1_0"),
        ];
        for ((all, alone), value) in names.into_iter().zip(own) {
            let with = |name: &str| {
                let mut params = params.clone();
                params.get_mut(name).unwrap().value += value;
                calculate(&setup, &params).unwrap().calculated
            };
            let (all, alone) = (with(all), with(alone));
            let before = calculate(&setup, &params).unwrap().calculated;
            let largest = before.iter().fold(0.0, |most: f64, y| most.max(*y));
            let apart = |other: &[f64]| {
                let pairs = alone.iter().zip(other);
                pairs.map(|(a, b)| (a - b).abs()).fold(0.0, f64::max) / largest
            };
            assert!(apart(&before) > 0.05, "{value}: {}", apart(&before));
            assert!(apart(&all) < tails, "{value}: {}", apart(&all));
        }
        for ((_, name), value) in names.into_iter().zip(own) {
            params.get_mut(name).unwrap().value = 0.4 * value;
        }
        check_params(&setup, params, &Intensities::Structure, true, 1.0e-6);
    }

    #[test]
    fn a_single_reflection_moves_in_the_unit_of_the_axis() {
        let widths = [
            ("pattern/sigma0", 200.0),
            ("pattern/gamma0", 2.0),
            ("pattern/beta0", 0.05),
        ];
        let (setup, _) = bank(None, PulseShape::BackToBack);
        let spec = TermSpec::TimeOfFlight(TimeOfFlight::new(90.0, 5000.0, PulseShape::BackToBack));
        check_single(
            setup,
            spec,
            [22200.0, 23000.0],
            &widths,
            &[12.0, 150.0, 9.0, -0.1, -0.02],
            1.0e-3,
        );
        let widths = [("pattern/sigma0", 4.0e-4), ("pattern/gamma0", 2.0e-3)];
        let (setup, _) = energies(Sampling::Point, crate::engine::SpecimenShape::Plate);
        let spec = TermSpec::EnergyDispersive(EnergyDispersive::new(14.0));
        let mut angles = setup.clone();
        let single = crate::engine::Single::new(0, &setup.phases[0], &[[1, 1, 0]]).unwrap();
        angles.terms = vec![Arc::new(single.of_axis())];
        angles.background_parts.clear();
        let error = Model::new(&angles).err().unwrap().to_string();
        assert!(error.contains("µs or keV need"), "{error}");
        check_single(
            setup,
            spec,
            [11.0, 11.35],
            &widths,
            &[0.01, 6.0e-4, 0.01],
            0.02,
        );
    }

    #[test]
    fn a_pulse_without_a_positive_rate_in_total_is_refused() {
        let (mut setup, _) = bank(None, PulseShape::BackToBack);
        setup.data = Arc::new(crate::io::Pattern {
            two_theta: (0..400).map(|i| 22200.0 + 2.0 * f64::from(i)).collect(),
            intensity: vec![100.0; 400],
            sigma: None,
        });
        let bank = TimeOfFlight::new(90.0, 5000.0, PulseShape::BackToBack);
        let single = crate::engine::Single::new(0, &setup.phases[0], &[[1, 1, 0]]).unwrap();
        let single = Arc::new(single.of_axis().with_pulse());
        setup.terms = vec![
            (TermSpec::TimeOfFlight(bank).build(&setup.phases)).unwrap(),
            Arc::clone(&single) as _,
        ];
        let mut params = initial_parameters(&setup).unwrap();
        params.get_mut("pattern/sigma0").unwrap().value = 200.0;
        assert!(calculate(&setup, &params).is_ok());
        for what in ["rise", "fall"] {
            let mut params = params.clone();
            params.get_mut(&format!("g/{what}_1_1_0")).unwrap().value = -5.0;
            let error = calculate(&setup, &params).err().unwrap().to_string();
            assert!(
                error.contains(&format!("the rate of {what} of 1 -1 0")),
                "{error}"
            );
        }
        let (mut energies, _) = energies(Sampling::Point, crate::engine::SpecimenShape::Plate);
        let detector = TermSpec::EnergyDispersive(EnergyDispersive::new(14.0));
        energies.terms = vec![detector.build(&setup.phases).unwrap(), single];
        let error = Model::new(&energies).err().unwrap().to_string();
        assert!(error.contains("need a time-of-flight pattern"), "{error}");
    }

    #[test]
    fn back_to_back_derivatives_match_finite_differences() {
        check_bank(PulseShape::BackToBack);
    }

    #[test]
    fn ikeda_carpenter_derivatives_match_finite_differences() {
        check_bank(PulseShape::IkedaCarpenter);
    }

    #[test]
    fn derivatives_without_a_pulse_match_finite_differences() {
        check_bank(PulseShape::Symmetric);
    }

    /// Of the reflections before a time one factor, of those after it another.
    #[test]
    fn a_curve_of_the_intensities_follows_the_axis() {
        for (mut setup, mut params) in [
            bank(None, PulseShape::BackToBack),
            energies(Sampling::Point, crate::engine::SpecimenShape::Plate),
        ] {
            setup.background_parts.clear();
            for (name, param) in params.iter_mut() {
                if name.starts_with("pattern/background/") {
                    param.value = 0.0;
                }
            }
            let x = &setup.data.two_theta;
            let middle = 0.5 * (x[0] + x[x.len() - 1]);
            let with = |[before, after]: [f64; 2]| {
                let mut setup = setup.clone();
                setup.terms.pop();
                let points = vec![[middle, before], [1.0001 * middle, after]];
                let curve = crate::engine::AngleCurve::Points(points);
                setup
                    .terms
                    .push(Arc::new(crate::engine::IntensityCurve::new(curve).unwrap()));
                calculate(&setup, &params).unwrap().calculated
            };
            let [both, first, second] = [[1.0, 1.0], [2.0, 1.0], [1.0, 3.0]].map(with);
            let highest = both.iter().copied().fold(0.0, f64::max);
            let (n, near) = (x.len(), 1.0e-9 * highest);
            // The tails of the peaks on the other side reach here.
            let is_near = |found: f64, expected: f64| (found / expected - 1.0).abs() < 0.1;
            assert!(is_near(first[0], 2.0 * both[0]));
            assert!(is_near(second[n - 1], 3.0 * both[n - 1]));
            for i in 0..n {
                let [a, b] = [first[i] - both[i], 0.5 * (second[i] - both[i])];
                assert!((a + b - both[i]).abs() < near, "{}", x[i]);
            }
            let sum = |y: &[f64]| y.iter().sum::<f64>();
            assert!(sum(&first) > 1.05 * sum(&both) && sum(&second) > 1.05 * sum(&both));
        }
    }

    #[test]
    fn a_pulse_that_ends_at_once_is_none() {
        let (without, params) = bank(None, PulseShape::Symmetric);
        let (with, mut fast) = bank(None, PulseShape::BackToBack);
        for (name, param) in &params {
            fast.get_mut(name).unwrap().value = param.value;
        }
        for name in ["alpha1", "alphaQ", "beta1", "betaQ"] {
            fast.get_mut(&format!("pattern/{name}")).unwrap().value = 0.0;
        }
        for name in ["alpha0", "beta0"] {
            fast.get_mut(&format!("pattern/{name}")).unwrap().value = 200.0;
        }
        let plain = calculate(&without, &params).unwrap().calculated;
        let pulsed = calculate(&with, &fast).unwrap().calculated;
        let highest = plain.iter().copied().fold(0.0, f64::max);
        for (a, b) in plain.iter().zip(&pulsed) {
            assert!((a - b).abs() < 1.0e-5 * highest, "{a} {b}");
        }
    }

    #[test]
    fn crossover_derivatives_match_finite_differences() {
        check_bank(PulseShape::Crossover);
    }

    #[test]
    fn derivatives_of_a_magnetic_wave_in_a_bank_match_finite_differences() {
        let (mut setup, mut params) = bank(None, PulseShape::BackToBack);
        setup.phases[0].magnetic = Some(magnetic(&[[0.21, 0.13, 0.32]], true));
        for (name, param) in initial_parameters(&setup).unwrap() {
            params.entry(name).or_insert(param);
        }
        check_params(&setup, params, &Intensities::Structure, true, 1.0e-6);
    }

    /// Bins as wide as the data step, which is about half the FWHM.
    const BINS: Sampling = Sampling::Bins { width: 0.04 };

    #[test]
    fn structure_derivatives_match_finite_differences() {
        check(Sampling::Point, &Intensities::Structure, true);
    }

    #[test]
    fn extracted_derivatives_match_finite_differences() {
        check(Sampling::Point, &Intensities::All(&[]), false);
    }

    #[test]
    fn binned_structure_derivatives_match_finite_differences() {
        check(BINS, &Intensities::Structure, true);
    }

    #[test]
    fn binned_extracted_derivatives_match_finite_differences() {
        check(BINS, &Intensities::All(&[]), false);
    }

    fn tensors_of(cif: &str) -> Setup {
        let mut setup = scattering(setup(Sampling::Point));
        let cif = Path::new(env!("CARGO_MANIFEST_DIR")).join(cif);
        let anomalous = setup.phases[0].anomalous.clone();
        setup.phases = vec![Phase::from_cif("g", &cif).unwrap()];
        setup.phases[0].anomalous = anomalous;
        setup
    }

    /// Its longest axis is forty times the shortest.
    #[test]
    fn a_long_cell_can_be_calculated() {
        let mut setup = setup(Sampling::Point);
        setup.phases[0].structure.cell.c_angstrom = 200.0;
        let params = initial_parameters(&setup).unwrap();
        calculate(&setup, &params).unwrap();
    }

    #[test]
    fn tensor_derivatives_match_finite_differences() {
        for cif in [
            "tests/engine/data/oblique.cif",
            "tests/engine/data/wurtzite.cif",
        ] {
            check_setup(&tensors_of(cif), &Intensities::Structure, true);
        }
        let mut general = scattering(setup(Sampling::Point));
        general.phases[0]
            .set_anisotropic(|label| label != "S1")
            .unwrap();
        check_setup(&general, &Intensities::Structure, true);
    }

    /// The factor exp(−8π²Us²) is smooth through zero, and nothing in it is special there.
    #[test]
    fn a_displacement_below_zero_goes_on_from_the_ones_above() {
        let mut setup = scattering(setup(Sampling::Point));
        let strength = |setup: &Setup, u: f64| {
            let mut params = initial_parameters(setup).unwrap();
            for (name, param) in &mut params {
                if name.ends_with("/uiso") {
                    param.value += u;
                }
            }
            let model = (Model::new(setup).unwrap())
                .with_reflections(&params)
                .unwrap();
            let lattice = model.lattice_values(0, &params).unwrap();
            let indices = model.phases[0].indices(&[]);
            let (d, _) = spacing(&model.phases[0], &lattice, &indices).unwrap();
            let made = model.structures(0, &d, &params, &[]).unwrap();
            (d, made[0].intensity.clone())
        };
        // The same for every atom, it is a factor of the whole |F|².
        let ((d, above), (_, below)) = (strength(&setup, 0.0), strength(&setup, -0.05));
        let top = above.iter().copied().fold(0.0, f64::max);
        for ((d, above), below) in d.iter().zip(&above).zip(&below) {
            let expected = above * (4.0 * std::f64::consts::PI.powi(2) * 0.05 / (d * d)).exp();
            assert!((below - expected).abs() < 1.0e-9 * expected.max(1.0e-6 * top));
        }
        for site in &mut setup.phases[0].structure.sites {
            site.u_iso_angstrom2 = Some(-0.004);
        }
        check_setup(&setup, &Intensities::Structure, true);
    }

    /// Two atoms each with a direction of negative mean-square displacement.
    #[test]
    fn derivatives_hold_without_a_positive_definite_tensor() {
        let mut setup = tensors_of("tests/engine/data/oblique.cif");
        for (site, tensor) in (setup.phases[0].structure.sites.iter_mut()).zip([
            [0.010, -0.004, 0.018, 0.003, 0.002, 0.004],
            [0.001, 0.002, 0.001, 0.0, 0.0, 0.006],
        ]) {
            let known = site.anisotropic_displacement.as_mut().unwrap();
            known.u_cif_angstrom2 = tensor;
        }
        check_setup(&setup, &Intensities::Structure, true);
    }

    /// Whether PhaseSmith gets the tensor whole or with a part moved to the scattering factor.
    #[test]
    fn a_tensor_evaluates_alike_on_both_sides_of_definiteness() {
        let setup = tensors_of("tests/engine/data/oblique.cif");
        let mut params = initial_parameters(&setup).unwrap();
        for name in ["g/S1/u12", "g/S1/u13", "g/S1/u23"] {
            params.get_mut(name).unwrap().value = 0.0;
        }
        params.get_mut("g/S1/u22").unwrap().value = 0.0;
        params.get_mut("g/S1/u33").unwrap().value = 0.0;
        params.get_mut("g/S1/u11").unwrap().value = 0.0;
        let model = (Model::new(&setup).unwrap())
            .with_reflections(&params)
            .unwrap();
        let intensity = |u11: f64| {
            let mut params = params.clone();
            params.get_mut("g/S1/u11").unwrap().value = u11;
            let lattice = model.lattice_values(0, &params).unwrap();
            let (d, _) =
                spacing(&model.phases[0], &lattice, &model.phases[0].indices(&[])).unwrap();
            // The curvature by u grows as 1/d^4.
            let structures = model.structures(0, &d, &params, &[]).unwrap();
            let pairs = structures[0].intensity.iter().zip(&d);
            pairs
                .map(|(&i, &d)| if d > 1.0 { i } else { 0.0 })
                .collect::<Vec<_>>()
        };
        let (below, at, above) = (intensity(-2.0e-4), intensity(0.0), intensity(2.0e-4));
        let top = at.iter().copied().fold(0.0, f64::max);
        for ((below, at), above) in below.iter().zip(&at).zip(&above) {
            assert!((0.5 * (below + above) - at).abs() < 1.0e-6 * top);
        }
    }

    #[test]
    fn an_isotropic_tensor_is_the_isotropic_atom() {
        let mut isotropic = tensors_of("tests/engine/data/oblique.cif");
        isotropic.phases[0].set_anisotropic(|_| false).unwrap();
        let mut tensors = isotropic.clone();
        tensors.phases[0].set_anisotropic(|_| true).unwrap();
        let y = |setup: &Setup| {
            let params = initial_parameters(setup).unwrap();
            calculate(setup, &params).unwrap().calculated
        };
        for (a, b) in y(&isotropic).iter().zip(y(&tensors)) {
            assert!((a - b).abs() < 1.0e-9 * a.abs().max(1.0), "{a} {b}");
        }
    }

    pub(super) fn scattering(mut setup: Setup) -> Setup {
        // Far from the real values, so that nothing hides in a small f″.
        setup.phases[0].anomalous = crate::engine::Anomalous {
            table: true,
            sites: [("O1".into(), vec![[1.5, 6.0], [-2.0, 3.0]])].into(),
        };
        setup
    }

    /// Against 200 layers. A line at the mean depth instead is wrong below about 200 cm⁻¹.
    #[test]
    fn the_layers_of_a_plate_suffice() {
        for (mu, thickness) in [
            (400.0, None),
            (100.0, None),
            (20.0, None),
            (20.0, Some(0.1)),
            (5.0, Some(1.0)),
        ] {
            let mut setup = setup(Sampling::Point);
            Arc::make_mut(&mut setup.data).two_theta =
                (0..1000).map(|i| 25.0 + 0.01 * f64::from(i)).collect();
            Arc::make_mut(&mut setup.data).intensity = vec![100.0; 1000];
            setup.axial = None;
            setup.lines.truncate(1);
            let plate = crate::engine::Plate::new(mu, thickness, setup.radius_mm).unwrap();
            setup.terms = vec![Arc::new(plate)];
            let mut params = initial_parameters(&setup).unwrap();
            params.get_mut("pattern/W").unwrap().value = 0.002;
            let mut model = Model::new(&setup)
                .unwrap()
                .with_reflections(&params)
                .unwrap();
            let y = |model: &Model| {
                let made = model.evaluate(&params, &Intensities::Structure, &[]);
                made.unwrap().y
            };
            let found = y(&model);
            let count = model.layers.len();
            let (x, w) = sampling::gauss_legendre(200);
            model.layers = x
                .iter()
                .zip(w)
                .map(|(x, &w)| (0.5 * (1.0 + x), w))
                .collect();
            let exact = y(&model);
            let top = exact.iter().copied().fold(0.0, f64::max);
            let error = |y: Vec<f64>| {
                let pairs = y.iter().zip(&exact);
                pairs.map(|(a, b)| (a - b).abs()).fold(0.0, f64::max) / top
            };
            let error_found = error(found);
            println!("{mu} {thickness:?}: {count} layers, error {error_found:.1e}");
            assert!(error_found < 5.0e-4);
            if thickness.is_none() {
                let left = (-1.0f64 / 3.0).exp();
                model.layers = vec![(1.0 - left, 1.0 / (3.0 * left * left))];
                let error = error(y(&model));
                println!("at the mean depth, error {error:.1e}");
                assert!(mu > 100.0 || error > 1.0e-2);
            }
        }
    }

    fn check_plate(thickness: Option<f64>) {
        let mut setup = setup(Sampling::Point);
        let plate = crate::engine::Plate::new(200.0, thickness, setup.radius_mm).unwrap();
        setup.terms.push(Arc::new(plate));
        check_setup(&setup, &Intensities::Structure, true);
    }

    #[test]
    fn opaque_plate_derivatives_match_finite_differences() {
        check_plate(None);
    }

    #[test]
    fn thin_plate_derivatives_match_finite_differences() {
        check_plate(Some(0.01));
    }

    /// One phase with the widths of the pattern and one with its own besides.
    #[test]
    fn own_widths_derivatives_match_finite_differences() {
        for (intensities, structural) in [
            (Intensities::Structure, true),
            (Intensities::All(&[]), false),
        ] {
            let mut setup = setup(Sampling::Point);
            let mut second = setup.phases[0].clone();
            second.name = "h".into();
            second.own_widths = true;
            setup.phases.push(second);
            check_setup(&setup, &intensities, structural);
        }
    }

    const INSTRUMENT: &str = "Two lines\n0.02 -0.01 0.01 0.01 0.02 0\n\
                              0.03 -0.01 0.02 0.02 0.03 0\n";

    fn check_every_term(
        sampling: Sampling,
        shape: crate::engine::SizeShape,
        intensities: &Intensities,
        structural: bool,
        filter: Option<usize>,
        own_line: bool,
    ) {
        let axis = crate::engine::TextureAxis::Spindle;
        let rule = crate::engine::HklRule::new([1, 1, 0], 2, 1).unwrap();
        let extra = [
            crate::engine::ExtraSize::Platelet([1, 0, 2]),
            crate::engine::ExtraSize::Needle([0, 1, 1]),
            crate::engine::ExtraSize::Rule(rule),
        ];
        let shifts = [
            crate::engine::HklShift::Cosine([1, 0, 2]),
            crate::engine::HklShift::Sine([0, 1, 1]),
            crate::engine::HklShift::Rule(rule),
            crate::engine::HklShift::Form(2),
            crate::engine::HklShift::Form(4),
        ];
        let mut setup = scattering(setup(sampling));
        let data = Arc::make_mut(&mut setup.data);
        data.two_theta.truncate(300);
        data.intensity.truncate(300);
        let phase = &setup.phases[0];
        let terms: [Arc<dyn crate::engine::Term>; 12] = [
            Arc::new(crate::engine::OverallDisplacement::new(0, phase, 0.8)),
            Arc::new(crate::engine::Extinction::new(
                0,
                phase,
                ExtinctionModel::Empirical,
                0.4,
            )),
            Arc::new(crate::engine::Strain::new(0, phase, 2.0e-3, 0.4).unwrap()),
            Arc::new(crate::engine::Size::new(0, phase, 600.0, 0.6, shape, &extra).unwrap()),
            Arc::new(crate::engine::HklShifts::new(0, phase, &shifts).unwrap()),
            Arc::new(crate::engine::Single::new(0, phase, &[[1, 1, 1]]).unwrap()),
            Arc::new(crate::engine::Harmonics::new(0, phase, 4, axis).unwrap()),
            Arc::new(crate::engine::March::new(0, phase, [1, 0, 2], axis, 0.6).unwrap()),
            Arc::new(crate::engine::Plate::new(60.0, Some(0.1), setup.radius_mm).unwrap()),
            Arc::new(crate::engine::Roughness { p: 0.1, q: 0.2 }),
            Arc::new(crate::engine::Pitschke { c: 0.8, tau: 0.02 }),
            Arc::new(
                crate::engine::ResolutionFile::new(INSTRUMENT, 1, 0, Some([1.0, 1.1])).unwrap(),
            ),
        ];
        setup.terms.extend(terms);
        setup.terms.push(Arc::new(crate::engine::Wavelength));
        setup
            .terms
            .push(Arc::new(crate::engine::LineWidths { line: 1 }));
        if own_line {
            setup
                .terms
                .push(Arc::new(crate::engine::LineWavelength { line: 1 }));
            setup
                .terms
                .push(Arc::new(crate::engine::LineRatio { line: 1 }));
        }
        let x = &setup.data.two_theta;
        let (first, last) = (x[0], x[x.len() - 1]);
        let at = |i: usize| first + (last - first) * i as f64 / 4.0;
        let file = crate::io::Pattern {
            two_theta: x.iter().map(|x| x - 0.013).collect(),
            intensity: x.iter().map(|x| 50.0 + 20.0 * (3.0 * x).sin()).collect(),
            sigma: None,
        };
        let points: Vec<_> = (0..=4)
            .map(|i| [at(i), 30.0 + 5.0 * (i * i) as f64])
            .collect();
        setup.background_parts = vec![
            Arc::new(
                crate::engine::Points::new(&points, crate::engine::Interpolation::Spline).unwrap(),
            ),
            Arc::new(crate::engine::Debye::new(1.0, &[2.5]).unwrap()),
            Arc::new(crate::engine::Measured::new(file).unwrap()),
        ];
        setup.background_filter = filter;
        if filter.is_some() {
            // The background rests on it at half of the points.
            let start = initial_parameters(&setup).unwrap();
            let mut background = calculate(&setup, &start).unwrap().background;
            background.sort_by(f64::total_cmp);
            setup.background_least = Some(background[background.len() / 2]);
        }
        let mut second = setup.phases[0].clone();
        second.name = "h".into();
        second.own_widths = true;
        second.shape = Some(PEARSON);
        setup.phases.push(second);
        setup.terms.push(Arc::new(crate::engine::PhaseLineWidths {
            phase: 1,
            line: 1,
        }));
        check_setup(&setup, intensities, structural);
    }

    #[test]
    fn derivatives_with_every_term_match_finite_differences() {
        let shape = crate::engine::SizeShape::Harmonics(4);
        let intensities = Intensities::Structure;
        check_every_term(Sampling::Point, shape, &intensities, true, Some(80), false);
    }

    #[test]
    fn derivatives_with_a_line_of_its_own_match_finite_differences() {
        let shape = crate::engine::SizeShape::Quadratic;
        let intensities = Intensities::Structure;
        check_every_term(Sampling::Point, shape, &intensities, true, None, true);
    }

    #[test]
    fn extracted_derivatives_with_a_line_of_its_own_match_finite_differences() {
        let shape = crate::engine::SizeShape::Quadratic;
        let intensities = Intensities::All(&[]);
        check_every_term(Sampling::Point, shape, &intensities, false, None, true);
    }

    #[test]
    fn extracted_derivatives_with_every_term_match_finite_differences() {
        let shape = crate::engine::SizeShape::Quadratic;
        check_every_term(BINS, shape, &Intensities::All(&[]), false, None, false);
    }

    const SKEWED: Option<Asymmetry> = Some(Asymmetry {
        p: [-0.05, 0.01, -0.04, 0.02],
        below: 40.0,
    });
    const PEARSON: PeakShape = PeakShape::Symmetric(
        Symmetric::PearsonVii {
            m: [1.1, 8.0, 90.0],
        },
        SKEWED,
    );
    const SPLIT: PeakShape = PeakShape::Split(Split {
        eta: [0.2, 0.003],
        eta_right: [0.6, -0.002],
        wider: [0.02, -0.01, 0.01],
    });

    /// The same crystal under each name, with the shape given.
    fn shaped(sampling: Sampling, shape: Option<PeakShape>, own: &[Option<PeakShape>]) -> Setup {
        let mut setup = setup(sampling);
        setup.axial = None;
        setup.shape = shape;
        let phase = setup.phases.remove(0);
        for (own, name) in own.iter().zip(["g", "h", "i"]) {
            let mut phase = phase.clone();
            phase.name = name.into();
            phase.shape.clone_from(own);
            setup.phases.push(phase);
        }
        setup
    }

    #[test]
    fn shape_derivatives_match_finite_differences() {
        let mixed = PeakShape::Symmetric(Symmetric::PseudoVoigt { eta: [0.3, 0.004] }, SKEWED);
        for (sampling, intensities, structural) in [
            (Sampling::Point, Intensities::Structure, true),
            (Sampling::Point, Intensities::All(&[]), false),
            (BINS, Intensities::Structure, true),
        ] {
            let own = [Some(SPLIT), None, Some(PEARSON)];
            let of_three = shaped(sampling, Some(mixed.clone()), &own);
            check_setup(&of_three, &intensities, structural);
        }
        let mut beside_the_default = shaped(Sampling::Point, None, &[None, Some(PEARSON)]);
        beside_the_default.axial = Some([0.02, 0.03]);
        check_setup(&beside_the_default, &Intensities::Structure, true);
        beside_the_default.shape =
            Some(PeakShape::Symmetric(Symmetric::ThompsonCoxHastings, SKEWED));
        check_setup(&beside_the_default, &Intensities::Structure, true);
        for asymmetry in [None, SKEWED] {
            let ruled = Symmetric::PseudoVoigt { eta: [0.3, 0.004] };
            beside_the_default.shape = Some(PeakShape::Symmetric(ruled, asymmetry));
            check_setup(&beside_the_default, &Intensities::Structure, true);
        }
    }

    fn started(setup: &Setup) -> Params {
        let mut params = initial_parameters(setup).unwrap();
        for (name, param) in &mut params {
            match name.split_once('/').unwrap().1 {
                "scale" => param.value = 1.0,
                "W" => param.value = 0.01,
                _ => {}
            }
        }
        params
    }

    #[test]
    fn every_phase_has_the_shape_it_names() {
        let y = |shape, own: &[Option<PeakShape>]| {
            let setup = shaped(Sampling::Point, shape, own);
            calculate(&setup, &started(&setup)).unwrap().calculated
        };
        let near = |a: &[f64], b: &[f64], limit: f64| {
            let top = b.iter().copied().fold(0.0, f64::max);
            let pairs = a.iter().zip(b).map(|(a, b)| (a - b).abs());
            let worst = pairs.fold(0.0, f64::max) / top;
            assert!(worst < limit, "{worst:.1e}");
        };
        let alone = [None, Some(PEARSON), Some(SPLIT)].map(|shape| y(shape, &[None]));
        let sum: Vec<f64> = (0..alone[0].len())
            .map(|i| alone.iter().map(|y| y[i]).sum())
            .collect();
        // The sampled shapes agree to 2e-6.
        near(&y(None, &[Some(PEARSON), None, Some(SPLIT)]), &sum, 4.0e-6);
        near(
            &y(Some(SPLIT), &[None, None]),
            &y(None, &[Some(SPLIT), Some(SPLIT)]),
            1.0e-12,
        );
    }

    /// The line alone is as wide, and as Lorentzian, as with the sums written into the shape;
    /// U and V are 0, so that W is the square of the FWHM.
    #[test]
    fn a_single_reflection_adds_to_the_fwhm_and_the_eta_of_its_shape() {
        const BELL: Symmetric = Symmetric::PseudoVoigt { eta: [0.3, 0.0] };
        let split = PeakShape::Split(Split {
            eta: [0.3, 0.0],
            eta_right: [0.5, 0.0],
            wider: [0.0, 0.0, 0.01],
        });
        let [low, high] = [("eta", 0.2), ("eta_right", -0.1)];
        for (shape, axial, sums, own) in [
            (
                PeakShape::Symmetric(BELL, None),
                None,
                vec![low],
                vec![0.04, 0.2],
            ),
            (
                PeakShape::Diverging(BELL, None, Some([0.01, 0.01])),
                None,
                vec![low],
                vec![0.04, 0.2],
            ),
            (split, None, vec![low, high], vec![0.04, 0.2, 0.0, -0.1]),
        ] {
            let is_of_phase = matches!(shape, PeakShape::Diverging(..));
            let (of_all, of_phase) = if is_of_phase {
                (None, Some(shape))
            } else {
                (Some(shape), None)
            };
            let owner = if is_of_phase { "g" } else { "pattern" };
            let mut setup = shaped(Sampling::Point, of_all, &[of_phase]);
            setup.axial = axial;
            setup.lines.truncate(1);
            let single = crate::engine::Single::new(0, &setup.phases[0], &[[0, 1, 1]]).unwrap();
            let single = single.with_sides(own.len() / 2).unwrap();
            // The longest spacing, 5.27 Å, stays alone.
            let limit = crate::engine::SmallestSpacing::new(0, &setup.phases[0], 5.0).unwrap();
            setup.terms = vec![Arc::new(single), Arc::new(limit)];
            let mut params = started(&setup);
            for name in ["U", "V", "X", "Y"].map(|name| format!("pattern/{name}")) {
                params.get_mut(&name).unwrap().value = 0.0;
            }
            let variance = |fwhm: f64| fwhm * fwhm / (8.0 * std::f64::consts::LN_2);
            params.get_mut("pattern/W").unwrap().value = variance(0.2);
            // Of the cell 6 × 7 × 8 Å.
            let inverse = 0.5 * setup.lines[0].wavelength * (1.0f64 / 49.0 + 1.0 / 64.0).sqrt();
            let place = 2.0 * inverse.asin().to_degrees();
            setup.data = Arc::new(crate::io::Pattern {
                two_theta: (0..400)
                    .map(|i| place + 0.002 * f64::from(i - 200))
                    .collect(),
                intensity: vec![100.0; 400],
                sigma: None,
            });
            let names = ["fwhm", "eta", "fwhm_right", "eta_right"].map(|w| format!("g/{w}_0_1_1"));
            for (name, value) in names.iter().zip(&own) {
                params.get_mut(name).unwrap().value = *value;
            }
            let alone = calculate(&setup, &params).unwrap().calculated;
            let mut inside = params.clone();
            for name in ["U", "X", "Y"].map(|name| format!("pattern/{name}")) {
                inside.get_mut(&name).unwrap().value = 0.02;
            }
            check_params(&setup, inside, &Intensities::Structure, true, 1.0e-3);

            let mut all = params.clone();
            for name in &names[..own.len()] {
                all.get_mut(name).unwrap().value = 0.0;
            }
            let before = calculate(&setup, &all).unwrap().calculated;
            all.get_mut("pattern/W").unwrap().value = variance(0.24);
            if own.len() == 4 {
                all.get_mut("pattern/wider_W").unwrap().value += variance(0.2) - variance(0.24);
            }
            for (name, by) in sums {
                all.get_mut(&format!("{owner}/{name}")).unwrap().value += by;
            }
            let all = calculate(&setup, &all).unwrap().calculated;
            let largest = before.iter().fold(0.0, |most: f64, y| most.max(*y));
            let apart = |other: &[f64]| {
                let pairs = alone.iter().zip(other);
                pairs.map(|(a, b)| (a - b).abs()).fold(0.0, f64::max) / largest
            };
            assert!(apart(&before) > 0.02, "{}", apart(&before));
            assert!(apart(&all) < 1.0e-4, "{}", apart(&all));

            // η stays at 1, and says nothing there.
            params.get_mut("g/eta_0_1_1").unwrap().value = 3.0;
            let one = calculate(&setup, &params).unwrap().calculated;
            params.get_mut("g/eta_0_1_1").unwrap().value = 0.7;
            let sum = calculate(&setup, &params).unwrap().calculated;
            assert!(
                one.iter()
                    .zip(&sum)
                    .all(|(a, b)| (a - b).abs() < 1.0e-9 * largest)
            );
            params.get_mut("g/fwhm_0_1_1").unwrap().value = -0.3;
            let error = calculate(&setup, &params).err().unwrap().to_string();
            assert!(error.contains("with a FWHM of -"), "{error}");
        }
    }

    #[test]
    fn a_width_of_one_reflection_needs_a_shape_that_has_it() {
        for (shape, sides) in [(None, 1), (Some(PEARSON), 1), (Some(SPLIT), 1)] {
            let mut setup = shaped(Sampling::Point, shape, &[None]);
            let single = crate::engine::Single::new(0, &setup.phases[0], &[[1, 1, 0]]).unwrap();
            setup.terms = vec![Arc::new(single.with_sides(sides).unwrap())];
            let error = Model::new(&setup).err().unwrap().to_string();
            assert!(
                error.contains("a pseudo-Voigt shape with a rule"),
                "{error}"
            );
        }
    }

    /// One phase at 0.5 Å, whose lines go on far beyond the data. `kind` is the way its
    /// displacement gets below zero: overall, isotropic or anisotropic.
    fn grown(shape: &PeakShape, kind: usize, u: f64) -> (Setup, Params) {
        let mut setup = shaped(Sampling::Point, Some(shape.clone()), &[None]);
        setup.lines = vec![Line {
            wavelength: 0.5,
            weight: 1.0,
            width: 0.0,
        }];
        if kind == 0 {
            let b = EIGHT_PI_SQUARED * u;
            let all = crate::engine::OverallDisplacement::new(0, &setup.phases[0], b);
            setup.terms.push(Arc::new(all));
        }
        for site in &mut setup.phases[0].structure.sites {
            site.anisotropic_displacement = None;
            site.u_iso_angstrom2 = Some(if kind == 0 { 0.0 } else { u });
        }
        if kind == 2 {
            setup.phases[0].set_anisotropic(|_| true).unwrap();
        }
        let mut params = started(&setup);
        for (name, param) in &mut params {
            if name.starts_with("pattern/background") {
                param.value = 0.0;
            }
            if name.ends_with("/u33") {
                param.value *= 1.1;
            }
        }
        (setup, params)
    }

    /// η = 1 - 0.02·2θ is 0.04 at the end of the data and -2.6 at 180°, where a displacement
    /// below zero makes the lines the strongest of all.
    #[test]
    fn lines_beside_the_data_do_not_grow_out_of_them() {
        let falling = Symmetric::PseudoVoigt { eta: [1.0, -0.02] };
        let even = Symmetric::PseudoVoigt { eta: [0.5, 0.0] };
        let split = Split {
            eta: [1.0, -0.02],
            eta_right: [1.0, -0.02],
            wider: [0.0; 3],
        };
        let shapes = [
            PeakShape::Symmetric(falling, None),
            PeakShape::Symmetric(even, None),
            PeakShape::Split(split),
        ];
        for (i, shape) in shapes.iter().enumerate() {
            let floor = |kind: usize, u: f64| {
                let (setup, params) = grown(shape, kind, u);
                let y = calculate(&setup, &params).unwrap().calculated;
                let [low, high] = [f64::min, f64::max].map(|f| y.iter().copied().fold(y[0], f));
                low / high
            };
            let plain = floor(0, 0.0);
            for kind in 0..3 {
                let own = floor(kind, -0.025);
                assert!(
                    own > 0.0 && own < 2.0 * plain,
                    "{i} {kind}: {own}, not {plain}"
                );
            }
        }
    }

    #[test]
    fn derivatives_beside_the_data_with_a_displacement_below_zero() {
        let even = PeakShape::Symmetric(Symmetric::PseudoVoigt { eta: [0.5, 0.0] }, None);
        for kind in 0..3 {
            let (mut setup, params) = grown(&even, kind, -0.025);
            let data = &setup.data;
            let last = data.two_theta.len() - 300..;
            setup.data = Arc::new(crate::io::Pattern {
                two_theta: data.two_theta[last.clone()].to_vec(),
                intensity: data.intensity[last].to_vec(),
                sigma: None,
            });
            check_params(&setup, params, &Intensities::Structure, true, 1.0e-3);
        }
        let (mut setup, mut params) = bank(None, PulseShape::BackToBack);
        let time: Vec<f64> = (0..200).map(|i| 11000.0 * 1.0007f64.powi(i)).collect();
        setup.data = Arc::new(crate::io::Pattern {
            intensity: vec![100.0; time.len()],
            two_theta: time,
            sigma: None,
        });
        for site in &mut setup.phases[0].structure.sites {
            site.anisotropic_displacement = None;
            site.u_iso_angstrom2 = Some(-0.05);
        }
        params.retain(|name, _| !name.contains("/u"));
        for (name, value) in initial_parameters(&setup).unwrap() {
            params.entry(name).or_insert(value);
        }
        params.get_mut("pattern/gamma1").unwrap().value = 30.0;
        check_params(&setup, params, &Intensities::Structure, true, 1.0e-6);
    }

    #[test]
    fn axial_divergence_needs_a_phase_with_a_pseudo_voigt_shape_of_the_pattern() {
        for (shape, own) in [
            (Some(SPLIT), None),
            (Some(PEARSON), None),
            (None, Some(SPLIT)),
        ] {
            let mut setup = shaped(Sampling::Point, shape, &[own]);
            setup.axial = Some([0.02, 0.03]);
            let error = Model::new(&setup).err().unwrap().to_string();
            assert!(error.contains("axial divergence"), "{error}");
        }
    }

    /// Phases with an η of their own and one divergence: the sum of the phases alone, with all
    /// slopes.
    #[test]
    fn one_axial_divergence_acts_on_phases_of_differing_eta() {
        let forms = [[0.2, 0.0], [0.9, -0.002]].map(|eta| Symmetric::PseudoVoigt { eta });
        let of = |shape, own: &[Option<PeakShape>], axial| {
            let mut setup = shaped(Sampling::Point, shape, own);
            setup.axial = axial;
            setup
        };
        let axial = Some([0.02, 0.03]);
        let y = |setup: &Setup| calculate(setup, &started(setup)).unwrap().calculated;
        let [mild, heavy] = forms.map(|form| PeakShape::Diverging(form, None, None));
        let skewed = PeakShape::Diverging(Symmetric::ThompsonCoxHastings, SKEWED, None);
        let alone =
            forms.map(|form| y(&of(Some(PeakShape::Symmetric(form, None)), &[None], axial)));
        let both = of(
            Some(PEARSON),
            &[Some(mild.clone()), Some(heavy.clone())],
            axial,
        );
        let top = alone[0].iter().copied().fold(0.0, f64::max);
        let apart = |a: &[f64], b: &[f64]| {
            let pairs = a.iter().zip(b).map(|(a, b)| (a - b).abs());
            pairs.fold(0.0, f64::max) / top
        };
        let sum: Vec<f64> = alone[0].iter().zip(&alone[1]).map(|(a, b)| a + b).collect();
        // The sampled shapes agree to 2e-6.
        let worst = apart(&y(&both), &sum);
        assert!(worst < 4.0e-6, "{worst:.1e}");
        for (shape, own) in [
            (None, [Some(mild.clone()), None, Some(heavy.clone())]),
            (Some(PEARSON), [Some(heavy), None, Some(skewed)]),
        ] {
            check_setup(&of(shape, &own, axial), &Intensities::Structure, true);
        }
        // Without a divergence it is any pseudo-Voigt function.
        let plain = of(None, &[Some(PeakShape::Symmetric(forms[0], None))], None);
        let worst = apart(&y(&of(None, &[Some(mild.clone())], None)), &y(&plain));
        assert!(worst < 4.0e-6, "{worst:.1e}");
        let error = Model::new(&of(Some(mild), &[None], axial)).err().unwrap();
        assert!(
            error.to_string().contains("belongs to that of a phase"),
            "{error}"
        );
    }

    /// Two divergences in one pattern: the sum of the phases alone, with all slopes.
    #[test]
    fn a_phase_has_a_divergence_of_its_own() {
        let [narrow, wide] = [[0.02, 0.03], [0.04, 0.01]];
        let tch = Symmetric::ThompsonCoxHastings;
        let of = |own: &[Option<PeakShape>], axial| {
            let mut setup = shaped(Sampling::Point, None, own);
            setup.axial = axial;
            setup
        };
        let own = |axial| Some(PeakShape::Diverging(tch, None, Some(axial)));
        let y = |setup: &Setup| calculate(setup, &started(setup)).unwrap().calculated;
        let alone = [narrow, wide].map(|axial| y(&of(&[None], Some(axial))));
        let sum: Vec<f64> = alone[0].iter().zip(&alone[1]).map(|(a, b)| a + b).collect();
        let top = sum.iter().copied().fold(0.0, f64::max);
        let shared = Some(PeakShape::Diverging(tch, None, None));
        for both in [
            of(&[None, own(wide)], Some(narrow)),
            of(&[shared, own(wide)], Some(narrow)),
            of(&[own(narrow), own(wide)], None),
        ] {
            let both_y = y(&both);
            let apart = both_y.iter().zip(&sum).map(|(a, b)| (a - b).abs());
            let worst = apart.fold(0.0, f64::max) / top;
            // As in the test above.
            assert!(worst < 4.0e-6, "{worst:.1e}");
            check_setup(&both, &Intensities::Structure, true);
        }
        let error = Model::new(&of(&[own(wide)], Some(narrow))).err().unwrap();
        assert!(
            error.to_string().contains("no phase of this one has it"),
            "{error}"
        );
    }

    #[test]
    fn a_fixed_shape_parameter_outside_its_limits_is_refused() {
        let setup = shaped(Sampling::Point, Some(PEARSON), &[None]);
        let mut params = started(&setup);
        params.get_mut("pattern/m").unwrap().value = 200.0;
        let error = calculate(&setup, &params).unwrap_err().to_string();
        assert_eq!(error, "pattern/m = 200 is above the upper limit 100");
    }

    /// A window of a pattern holds what the lines beside it put there, also with tails far
    /// heavier than those of a Lorentzian.
    #[test]
    fn a_window_holds_the_tails_from_outside() {
        for m in [0.6, 0.8, 1.0, 5.0] {
            let shape = PeakShape::Symmetric(Symmetric::PearsonVii { m: [m, 0.0, 0.0] }, None);
            let worst = window(shaped(Sampling::Point, Some(shape), &[None]), &[]);
            assert!(worst < UNSEEN, "{worst:e}");
        }
    }

    /// The data end at 48°, where tan² θ is 0.2; at 179.7° it is 1.5·10⁵.
    #[test]
    fn a_width_below_zero_beyond_the_data_refuses_nothing() {
        for shape in [None, Some(SPLIT)] {
            let name = "g/magnetic_U";
            let mut setup = directional(&[[0.0; 3]], true);
            (setup.axial, setup.shape) = (None, shape);
            let own = crate::engine::MagneticLines::new(0, &setup.phases[0]).unwrap();
            setup.terms.push(Arc::new(own));
            let mut params = started(&setup);
            let model = Model::new(&setup).unwrap();
            let model = model.with_reflections(&params).unwrap();
            let at = |value: f64, params: &mut Params| {
                params.get_mut(name).unwrap().value = value;
                let wanted = [name.to_string()];
                model.evaluate(params, &Intensities::Structure, &wanted)
            };
            for u in [-0.001, 0.0] {
                let step = 1.0e-6;
                let own = at(u, &mut params).unwrap();
                let slopes = &own.columns[0];
                let most = slopes.values.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
                let [low, high] = [u - step, u + step].map(|u| at(u, &mut params).unwrap().y);
                for (i, slope) in slopes.values.iter().enumerate() {
                    let i = slopes.start + i;
                    let numeric = (high[i] - low[i]) / (2.0 * step);
                    assert!((slope - numeric).abs() < 1.0e-3 * most, "{u} {i}");
                }
            }
            assert!(at(-0.2, &mut params).is_err());
        }
    }

    #[test]
    fn a_window_holds_the_tails_of_broad_satellites() {
        let mut setup = modulated(Radiation::Neutron);
        setup.lines = vec![Line::sharp(3.0)];
        let term = crate::engine::SatelliteSize::new(0, &setup.phases[0]).unwrap();
        setup.terms.push(Arc::new(term));
        // Without the kinds of their own, half of the reflections are left out and 1e-3 is missing.
        let worst = window(setup, &[("g/satellite_size1", 40.0)]);
        assert!(worst < UNSEEN, "{worst:e}");
    }

    /// The most, in esds, that a parameter could shift because a window lacks something of the same
    /// part of a whole pattern.
    fn window(mut wide: Setup, values: &[(&str, f64)]) -> f64 {
        let data = Arc::make_mut(&mut wide.data);
        data.two_theta = (0..3500).map(|i| 5.0 + 0.04 * f64::from(i)).collect();
        data.intensity = vec![100.0; 3500];
        let mut params = started(&wide);
        for &(name, value) in values {
            params.get_mut(name).unwrap().value = value;
        }
        let model = |setup| {
            (Model::new(setup).unwrap())
                .with_reflections(&params)
                .unwrap()
        };
        let y = |model: &Model| {
            let made = model.evaluate(&params, &Intensities::Structure, &[]);
            made.unwrap().y
        };
        let all = model(&wide);
        let whole = y(&all);
        let mut narrow = wide.clone();
        let inside = 675..775;
        let data = Arc::make_mut(&mut narrow.data);
        data.two_theta = data.two_theta[inside.clone()].to_vec();
        data.intensity = whole[inside].to_vec();
        let top = data.intensity.iter().copied().fold(0.0, f64::max);
        let sigma = data.intensity.iter().map(|y| 0.3 * y + 0.03 * top);
        let sigma = data.sigma.insert(sigma.collect());
        let sigma = sigma.clone();
        let some = model(&narrow);
        let off = narrow.data.intensity.iter().zip(y(&some)).zip(&sigma);
        let off: f64 = off.map(|((a, b), sigma)| ((a - b) / sigma).powi(2)).sum();
        let [have, of] = [&some, &all].map(Model::reflection_count);
        println!("{have} of {of} reflections, {:.1e} esd", off.sqrt());
        off.sqrt()
    }

    /// A cell that takes a line across 180° must not make a step in the pattern.
    #[test]
    fn a_line_fades_out_before_it_ends() {
        let setup = shaped(Sampling::Point, None, &[None]);
        let params = started(&setup);
        let model = Model::new(&setup).unwrap();
        let mut model = model.with_reflections(&params).unwrap();
        let line = setup.lines[0];
        model.generate(&params, (&[line], HIGHEST)).unwrap();
        let y = |factor: f64, wanted: &[String]| {
            let mut params = params.clone();
            for axis in ["g/a", "g/b", "g/c"] {
                params.get_mut(axis).unwrap().value *= factor;
            }
            let made = model.evaluate(&params, &Intensities::Structure, wanted);
            made.unwrap()
        };
        let indices = model.indices(0, &params).unwrap();
        let lattice = model.lattice_values(0, &params).unwrap();
        let (d, _) = spacing(&model.phases[0], &lattice, &indices).unwrap();
        let shortest = d.into_iter().fold(f64::INFINITY, f64::min);
        let apart = |a: &[f64], b: &[f64]| {
            let pairs = a.iter().zip(b).map(|(a, b)| (a - b).abs());
            pairs.fold(0.0, f64::max)
        };
        let at = |two_theta: f64| {
            0.5 * line.wavelength / (0.5 * two_theta).to_radians().sin() / shortest
        };
        let (before, after) = (
            y(at(180.0) * (1.0 + 1e-9), &[]),
            y(at(180.0) * (1.0 - 1e-9), &[]),
        );
        let top = before.y.iter().copied().fold(0.0, f64::max);
        assert!(apart(&before.y, &after.y) < 1.0e-6 * top);

        // The slope while it fades, by the three axes together.
        let names = ["g/a", "g/b", "g/c"].map(String::from);
        let (here, step) = (at(HIGHEST - 0.6 * FADING), 1.0e-7);
        let columns = y(here, &names).columns;
        let mut slope = vec![0.0; setup.data.two_theta.len()];
        for (column, name) in columns.iter().zip(&names) {
            for (y, v) in slope[column.start..].iter_mut().zip(&column.values) {
                *y += v * params[name].value;
            }
        }
        let (above, below) = (y(here + step, &[]).y, y(here - step, &[]).y);
        let measured: Vec<f64> = (above.iter().zip(&below))
            .map(|(a, b)| (a - b) / (2.0 * step))
            .collect();
        let largest = apart(&measured, &vec![0.0; measured.len()]);
        assert!(apart(&slope, &measured) < 1.0e-4 * largest);
    }

    /// Which reflections beside the data count must not follow from where the numbers start.
    #[test]
    fn the_reflections_do_not_depend_on_the_intensities_at_the_start() {
        let mut setup = directional(&[[0.13, 0.21, 0.0]], true);
        let data = Arc::make_mut(&mut setup.data);
        data.two_theta = (0..200).map(|i| 32.0 + 0.04 * f64::from(i)).collect();
        data.intensity = (0..200).map(|i| 100.0 + 10.0 * f64::from(i % 20)).collect();
        data.sigma = Some(vec![10.0; 200]);
        let model = |factor: f64| {
            let mut params = started(&setup);
            let moments = ["mx", "my", "mz", "mxi", "myi", "mzi"];
            for (name, param) in &mut params {
                if moments
                    .iter()
                    .any(|m| name.starts_with("g/one/") && name.ends_with(m))
                {
                    param.value *= factor;
                }
            }
            let model = Model::new(&setup).unwrap();
            model.with_reflections(&params).unwrap()
        };
        let one = model(1.0);
        for factor in [0.5, 0.8, 1.2, 1.7] {
            assert!(one.same_reflections(&model(factor)), "{factor}");
        }
    }

    #[test]
    fn texture_derivatives_match_finite_differences() {
        for axis in [
            crate::engine::TextureAxis::ScatteringVector,
            crate::engine::TextureAxis::Spindle,
        ] {
            let mut setup = setup(Sampling::Point);
            let march =
                crate::engine::March::new(0, &setup.phases[0], [1, 0, 2], axis, 0.6).unwrap();
            setup.terms.push(Arc::new(march));
            check_setup(&setup, &Intensities::Structure, true);
        }
    }

    #[test]
    fn extinction_derivatives_match_finite_differences() {
        for (model, radiation, start) in [
            (ExtinctionModel::Sabine, Radiation::Neutron, 1.0e4),
            (ExtinctionModel::Sabine, setup(BINS).radiation, 4.0),
            (ExtinctionModel::Empirical, setup(BINS).radiation, 0.02),
        ] {
            let mut setup = setup(BINS);
            setup.radiation = radiation;
            let phase = &setup.phases[0];
            let plain = started(&setup);
            let without = calculate(&setup, &plain).unwrap().calculated;
            setup
                .terms
                .push(Arc::new(Extinction::new(0, phase, model, start)));
            let mut params = started(&setup);
            params.get_mut("g/scale").unwrap().value = plain["g/scale"].value;
            let with = calculate(&setup, &params).unwrap().calculated;
            let top = |y: &[f64]| y.iter().fold(0.0f64, |m, v| m.max(*v));
            let left = top(&with) / top(&without);
            assert!((0.2..0.95).contains(&left), "{model:?} {start}: {left}");
            let told = Model::new(&setup).unwrap().extinction_warnings(&params);
            let is_mixed = model == ExtinctionModel::Sabine && radiation != Radiation::Neutron;
            assert_eq!(told.unwrap().len(), usize::from(is_mixed), "{model:?}");
            check_setup(&setup, &Intensities::Structure, true);
        }
    }

    #[test]
    fn phases_with_the_same_lines_are_worth_one_of_both_scales() {
        let mut one = setup(BINS);
        one.terms.clear();
        let mut two = one.clone();
        let mut again = one.phases[0].clone();
        again.name = "h".into();
        two.phases.push(again);
        let with = |setup: &Setup, scales: &[(&str, f64)]| {
            let mut params = initial_parameters(setup).unwrap();
            for (name, scale) in scales {
                params.get_mut(*name).unwrap().value = *scale;
            }
            params.get_mut("pattern/W").unwrap().value = 0.01;
            params
        };
        let whole = with(&one, &[("g/scale", 3.0)]);
        let halves = with(&two, &[("g/scale", 1.0), ("h/scale", 2.0)]);
        let y = |setup, params| calculate(setup, params).unwrap().calculated;
        let (whole, sum) = (y(&one, &whole), y(&two, &halves));
        let top = whole.iter().fold(0.0f64, |m, v| m.max(*v));
        for (a, b) in whole.iter().zip(&sum) {
            assert!((a - b).abs() < 1.0e-12 * top, "{a} {b}");
        }
        check_params(&two, halves, &Intensities::Structure, true, 1.0e-3);
    }

    #[test]
    fn extinction_of_coinciding_lines_of_their_own_widths_has_its_derivatives() {
        for (model, start) in [
            (ExtinctionModel::Sabine, 1.0e4),
            (ExtinctionModel::Empirical, 0.02),
        ] {
            let mut setup = directional(&[[0.0; 3]], true);
            let phase = &setup.phases[0];
            let widths = crate::engine::MagneticLines::new(0, phase).unwrap();
            let extinction = Extinction::new(0, phase, model, start);
            setup.terms.push(Arc::new(widths));
            setup.terms.push(Arc::new(extinction));
            let params = started(&setup);
            let phase = &(Model::new(&setup).unwrap())
                .with_reflections(&params)
                .unwrap()
                .phases[0];
            assert!(phase.arms.iter().any(|arms| arms.len() > 1));
            check_setup(&setup, &Intensities::Structure, true);
        }
    }

    /// `hkl`, multiplicity and value by reflection of the first phase.
    fn listing(model: &Model, amount: Amount, values: &[f64]) -> Option<Listing> {
        let phase = &model.phases[0];
        let reflections = phase.hkl.iter().zip(&phase.multiplicity).zip(values);
        let listed = reflections.map(|((&hkl, &multiplicity), &value)| Listed {
            hkl,
            multiplicity: multiplicity as u32,
            value,
        });
        Some(Listing {
            amount,
            reflections: listed.collect(),
        })
    }

    #[test]
    fn given_intensities_stand_for_the_atoms_or_the_extracted_areas() {
        let same = |setup: &Setup, params: &Params, wanted: &[f64]| {
            let names: Vec<_> = initial_parameters(setup).unwrap().into_keys().collect();
            assert!(!names.iter().any(|name| name.starts_with("g/Pb1")));
            let params = names.into_iter().map(|name| {
                let param = params[&name].clone();
                (name, param)
            });
            let found = calculate(setup, &params.collect()).unwrap();
            let top = wanted.iter().fold(0.0f64, |m, v| m.max(*v));
            for (a, b) in found.calculated.iter().zip(wanted) {
                assert!((a - b).abs() < 1.0e-9 * top, "{a} {b}");
            }
            found.warnings
        };
        let mut setup = setup(BINS);
        let phase = &setup.phases[0];
        let extinction = Extinction::new(0, phase, ExtinctionModel::Empirical, 0.02);
        setup.terms.push(Arc::new(extinction));
        let mut params = started(&setup);
        params.get_mut("g/scale").unwrap().value = 1.0;

        let model = Model::new(&setup)
            .unwrap()
            .with_reflections(&params)
            .unwrap();
        let (d, _) = spacing(
            &model.phases[0],
            &model.lattice_values(0, &params).unwrap(),
            &model.phases[0].indices(&[]),
        )
        .unwrap();
        let strengths = model
            .structures(0, &d, &params, &[])
            .unwrap()
            .remove(0)
            .intensity;
        let mut given = setup.clone();
        given.phases[0].intensities = listing(&model, Amount::Strength, &strengths);
        let wanted = calculate(&setup, &params).unwrap().calculated;
        assert_eq!(same(&given, &params, &wanted), [""; 0]);

        let model = Model::new(&setup).unwrap();
        let model = model.with_observed_reflections(&params).unwrap();
        let areas: Vec<_> = (0..model.reflection_count())
            .map(|r| 50.0 + (r % 7) as f64)
            .collect();
        let extracted = Intensities::All(&areas);
        let wanted = model.evaluate(&params, &extracted, &[]).unwrap().y;
        given.phases[0].intensities = listing(&model, Amount::Area, &areas);
        assert_eq!(same(&given, &params, &wanted), [""; 0]);

        let listed = &mut given.phases[0].intensities.as_mut().unwrap().reflections;
        listed.remove(3);
        let lacking = calculate(&given, &started(&given)).unwrap().warnings;
        assert!(lacking[0].contains("lacks 1 of"), "{lacking:?}");
    }

    #[test]
    fn derivatives_beside_an_extracted_phase_match_finite_differences() {
        let mut setup = setup(Sampling::Point);
        let mut other = setup.phases[0].clone();
        other.name = "h".into();
        setup.phases.push(other);
        for extracted in [0, 1] {
            for (p, phase) in setup.phases.iter_mut().enumerate() {
                phase.lebail = p == extracted;
            }
            check_setup(&setup, &Intensities::Extracted(&[]), false);
        }
    }

    #[test]
    fn derivatives_with_given_intensities_match_finite_differences() {
        for amount in [Amount::Area, Amount::Strength] {
            let mut setup = setup(BINS);
            let params = started(&setup);
            let model = Model::new(&setup).unwrap();
            let model = model.with_reflections(&params).unwrap();
            let values = vec![100.0; model.reflection_count()];
            let given = listing(&model, amount, &values);
            setup.phases[0].intensities = given;
            check_setup(&setup, &Intensities::Structure, true);
        }
    }

    #[test]
    fn neutron_derivatives_match_finite_differences() {
        let mut setup = setup(Sampling::Point);
        setup.radiation = Radiation::Neutron;
        check_setup(&setup, &Intensities::Structure, true);
    }

    pub(super) fn magnetic(waves: &[[f64; 3]], nuclear: bool) -> crate::engine::Magnetic {
        let factor = crate::engine::MagneticFormFactor::from(vec![crate::engine::RadialTerm {
            weight: 1.0,
            order: 0,
            gaussians: [[0.4, 12.0], [0.35, 5.0], [0.27, 0.8]],
            constant: -0.02,
        }]);
        let atom = |name: &str, site: &str, along: f64| crate::engine::MagneticAtom {
            name: name.into(),
            site: site.into(),
            image: "x,y,z".into(),
            form_factor: factor.clone(),
            multipoles: Vec::new(),
            moments: (0..waves.len())
                .map(|w| crate::engine::FourierMoment {
                    real: [2.1 * along, 1.0 + 0.3 * w as f64, 0.7],
                    imaginary: match waves[w].iter().all(|k| (2.0 * k).fract() == 0.0) {
                        true => [0.0; 3],
                        false => [0.6, -1.4 * along, 0.5],
                    },
                })
                .collect(),
            form: crate::engine::MomentForm::Components,
        };
        crate::engine::Magnetic {
            nuclear,
            waves: waves.to_vec(),
            operations: Vec::new(),
            moments: crate::engine::Moments::Atoms(vec![
                atom("one", "Pb1", 1.0),
                atom("two", "O1", -0.8),
            ]),
        }
    }

    /// Everything that depends on the direction of a reflection.
    pub(super) fn directional(waves: &[[f64; 3]], nuclear: bool) -> Setup {
        let mut setup = setup(Sampling::Point);
        setup.radiation = Radiation::Neutron;
        setup.phases[0]
            .set_anisotropic(|label| label == "Pb1")
            .unwrap();
        setup.phases[0].magnetic = Some(magnetic(waves, nuclear));
        setup
    }

    #[test]
    fn magnetic_derivatives_match_finite_differences() {
        for (waves, nuclear) in [
            (&[[0.0; 3]][..], true),
            (&[[0.5, 0.0, 0.5]], true),
            (&[[0.13, 0.21, 0.0], [0.0, 0.0, 0.32]], true),
            (&[[0.13, 0.21, 0.37]], false),
        ] {
            let mut setup = directional(waves, nuclear);
            let second = Line {
                wavelength: 1.004 * setup.lines[0].wavelength,
                weight: 0.5,
                ..setup.lines[0]
            };
            setup.lines.push(second);
            check_setup(&setup, &Intensities::Structure, true);
            check_setup(&setup, &Intensities::All(&[]), false);
            let own = crate::engine::MagneticLines::new(0, &setup.phases[0]).unwrap();
            setup.terms.push(Arc::new(own));
            let satellites = crate::engine::SatelliteSize::new(0, &setup.phases[0]).unwrap();
            setup.terms.push(Arc::new(satellites));
            check_setup(&setup, &Intensities::Structure, true);
        }
    }

    fn by_angles(setup: &mut Setup) {
        let magnetic = setup.phases[0].magnetic.as_mut().unwrap();
        let crate::engine::Moments::Atoms(atoms) = &mut magnetic.moments else {
            unreachable!()
        };
        atoms
            .iter_mut()
            .for_each(|atom| atom.form = crate::engine::MomentForm::Spherical);
    }

    #[test]
    fn derivatives_by_the_size_and_angles_of_a_moment_match_finite_differences() {
        let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/engine/data/oblique.cif");
        for (oblique, waves) in [
            (false, &[[0.0; 3]][..]),
            (true, &[[0.0; 3]]),
            (true, &[[0.13, 0.21, 0.0], [0.0, 0.5, 0.0]]),
        ] {
            let mut setup = directional(waves, true);
            if oblique {
                let magnetic = setup.phases[0].magnetic.take();
                setup.phases[0] = Phase::from_cif("g", &path).unwrap();
                setup.phases[0].magnetic = magnetic;
            }
            let of = |setup: &Setup| {
                let params = initial_parameters(setup).unwrap();
                let model = Model::new(setup).unwrap();
                let model = model.with_reflections(&params).unwrap();
                let made = model.evaluate(&params, &Intensities::Structure, &[]);
                (made.unwrap().y, params)
            };
            let (components, _) = of(&setup);
            by_angles(&mut setup);
            let (angles, params) = of(&setup);
            assert!(params.contains_key("g/one/phi") && !params.contains_key("g/one/mx"));
            assert_eq!(params.contains_key("g/one/itheta"), waves.len() > 1);
            let largest = components.iter().fold(0.0_f64, |m, v| m.max(*v));
            for (a, b) in components.iter().zip(&angles) {
                assert!((a - b).abs() < 1.0e-9 * largest, "{a} {b}");
            }
            check_setup(&setup, &Intensities::Structure, true);
        }
    }

    pub(super) fn modulated(radiation: Radiation) -> Setup {
        use crate::engine::{Harmonic, ModulatedAtom, ModulatedMoment};
        let crate::engine::Moments::Atoms(atoms) = magnetic(&[[0.0; 3]], true).moments else {
            unreachable!()
        };
        let mut setup = directional(&[[0.0; 3]], true);
        setup.radiation = radiation;
        setup.phases[0].magnetic = None;
        let position = vec![
            Harmonic {
                cosine: [0.020, -0.011, 0.008],
                sine: [0.006, 0.013, -0.015],
            },
            Harmonic {
                cosine: [0.002, 0.004, -0.003],
                sine: [0.003, -0.005, 0.005],
            },
        ];
        let one = ModulatedAtom {
            site: "Pb1".into(),
            occupancy: vec![[-0.12, 0.05]],
            position: position.clone(),
            displacement: vec![crate::engine::DisplacementWave {
                cosine: vec![0.002, -0.001, 0.003, 0.001, -0.002, 0.0005],
                sine: vec![-0.001, 0.002, 0.001, -0.0015, 0.001, 0.002],
            }],
            crenel: None,
            moment: Some(ModulatedMoment {
                form_factor: atoms[0].form_factor.clone(),
                multipoles: Vec::new(),
                mean: [0.5, 0.3, -1.1],
                waves: vec![Harmonic {
                    cosine: [1.2, -0.7, 2.1],
                    sine: [0.4, 1.5, -0.3],
                }],
            }),
        };
        let two = ModulatedAtom {
            site: "O1".into(),
            occupancy: Vec::new(),
            position: position[..1].to_vec(),
            displacement: vec![crate::engine::DisplacementWave {
                cosine: vec![0.003],
                sine: vec![-0.002],
            }],
            crenel: Some(crate::engine::Crenel {
                along: Vec::new(),
                centre: 0.23,
                width: 0.6,
                position: vec![[0.010, -0.004, 0.006], [0.002, 0.005, -0.003]],
                displacement: vec![vec![0.002]],
            }),
            moment: None,
        };
        setup.phases[0].modulated = Some(crate::engine::Modulated {
            operations: (["-x+1/2,-y,z+1/2,x4+1/2", "-x,y+1/2,-z+1/2,-x4"])
                .map(String::from)
                .into(),
            wave: [0.0, 0.0, 0.29],
            further_waves: Vec::new(),
            harmonics: Vec::new(),
            satellites: Vec::new(),
            period: crate::engine::Period::Incommensurate { order: 2 },
            atoms: vec![one, two],
        });
        setup
    }

    /// Along two vectors, so that what was the second harmonic goes with the other one.
    pub(super) fn modulated_twice(radiation: Radiation) -> Setup {
        let mut setup = modulated(radiation);
        let own = setup.phases[0].modulated.as_mut().unwrap();
        own.operations = ["-x+1/2,-y,z+1/2,x4+1/2,-x5", "-x,y+1/2,-z+1/2,-x4,x5+1/2"]
            .map(String::from)
            .into();
        own.further_waves = vec![[0.0, 0.21, 0.0]];
        own.atoms[1].crenel = None;
        let moment = own.atoms[0].moment.as_mut().unwrap();
        moment.waves.push(crate::engine::Harmonic {
            cosine: [-0.4, 0.9, 0.7],
            sine: [0.8, -0.2, 0.5],
        });
        setup
    }

    /// Orbitals, a multipole of odd order and an isotropic part for the moment of Pb1.
    fn dense(mut setup: Setup) -> Setup {
        let modulated = setup.phases[0].modulated.as_mut().unwrap();
        let moment = modulated.atoms[0].moment.as_mut().unwrap();
        let coefficient =
            |m, real, imaginary| crate::engine::OrbitalCoefficient { m, real, imaginary };
        moment.form_factor.curve =
            crate::engine::MagneticCurve::Orbitals(Box::new(crate::engine::Orbitals {
                degree: 2,
                radial: crate::engine::OrbitalRadial::Hydrogen {
                    shell: 3,
                    zeta: 3.0,
                },
                coefficients: vec![coefficient(0, 1.0, None), coefficient(2, 0.3, Some(0.3))],
                s: None,
                axes: None,
            }));
        moment.multipoles = vec![
            crate::engine::Multipole::Slater {
                slater: crate::engine::SlaterMultipole {
                    order: 3,
                    power: 4,
                    zeta: 5.0,
                },
            },
            crate::engine::Multipole::Isotropic {
                isotropic: crate::engine::RadialTerm {
                    weight: 1.0,
                    order: 2,
                    gaussians: [[1.1, 18.0], [1.4, 7.0], [0.4, 2.6]],
                    constant: 0.002,
                },
            },
        ];
        setup
    }

    const X_RAYS: Radiation = Radiation::XRay { polarization: 0.5 };

    #[test]
    fn a_crenel_counts_for_what_it_fills() {
        let setup = modulated(X_RAYS);
        let of = |setup: &Setup| {
            let model = Model::new(setup).unwrap();
            let contents = model.contents(&initial_parameters(setup).unwrap()).unwrap();
            contents[0].atoms.clone()
        };
        let mut still = setup.clone();
        still.phases[0].modulated = None;
        let (found, whole) = (of(&setup), of(&still));
        for (site, part) in [1.0, 1.0, 0.6].into_iter().enumerate() {
            assert!((found[site] - part * whole[site]).abs() < 1e-9, "{found:?}");
        }
    }

    #[test]
    fn displacements_below_zero_within_a_wave_are_told() {
        let warned = |sine: f64| {
            let mut setup = modulated(X_RAYS);
            let own = &mut setup.phases[0].modulated.as_mut().unwrap().atoms[1];
            own.displacement[0].sine[0] = sine;
            let params = initial_parameters(&setup).unwrap();
            let model = Model::new(&setup).unwrap();
            model.atom_warnings(&params).unwrap().join("; ")
        };
        assert_eq!(warned(-0.002), "");
        let warning = warned(-0.03);
        assert!(
            warning.contains("g/O1: the mean-square displacement"),
            "{warning}"
        );
        assert!(warning.contains("in places along the wave"), "{warning}");
    }

    #[test]
    fn modulated_derivatives_match_finite_differences() {
        modulated_derivatives(modulated(Radiation::Neutron));
    }

    #[test]
    fn modulated_derivatives_for_x_rays_match_finite_differences() {
        modulated_derivatives(modulated(X_RAYS));
    }

    #[test]
    fn derivatives_of_two_wave_vectors_match_finite_differences() {
        // The lowest orders suffice, and the size of satellites has its test with one vector.
        let mut setup = modulated_twice(Radiation::Neutron);
        setup.phases[0].modulated.as_mut().unwrap().period =
            crate::engine::Period::Incommensurate { order: 1 };
        check_setup(&setup, &Intensities::Structure, true);
    }

    fn modulated_derivatives(mut setup: Setup) {
        let second = Line {
            wavelength: 1.004 * setup.lines[0].wavelength,
            weight: 0.5,
            ..setup.lines[0]
        };
        setup.lines.push(second);
        let satellites = crate::engine::SatelliteSize::new(0, &setup.phases[0]).unwrap();
        let mut wide = setup.clone();
        wide.terms.push(Arc::new(satellites));
        std::thread::scope(|scope| {
            for setup in [&setup, &wide] {
                scope.spawn(|| check_setup(setup, &Intensities::Structure, true));
                scope.spawn(|| check_setup(setup, &Intensities::All(&[]), false));
            }
        });
    }

    /// Every form factor of the phase as a table with these s.
    fn with_tables(mut setup: Setup, knots: &[f64]) -> Setup {
        let table = |factor: &mut crate::engine::MagneticFormFactor| {
            let points = knots.iter().map(|s| [*s, (-6.0 * s * s).exp()]);
            factor.curve = crate::engine::MagneticCurve::Table(points.collect());
        };
        let phase = &mut setup.phases[0];
        if let Some(magnetic) = &mut phase.magnetic {
            let crate::engine::Moments::Atoms(atoms) = &mut magnetic.moments else {
                unreachable!()
            };
            atoms.iter_mut().for_each(|a| table(&mut a.form_factor));
        }
        for atom in phase.modulated.iter_mut().flat_map(|m| &mut m.atoms) {
            let moment = atom.moment.iter_mut();
            moment.for_each(|moment| table(&mut moment.form_factor));
        }
        setup
    }

    #[test]
    fn a_table_of_a_magnetic_form_factor_has_its_derivatives_and_its_range() {
        let magnetic = directional(&[[0.13, 0.21, 0.37]], true);
        let knots: Vec<f64> = (0..20).map(|i| 0.1 * f64::from(i)).collect();
        for setup in [&magnetic, &modulated(Radiation::Neutron)] {
            let given = with_tables(setup.clone(), &knots);
            check_setup(&given, &Intensities::Structure, true);
            for short in [&knots[..3], &knots[3..]] {
                let given = with_tables(setup.clone(), short);
                let made = initial_parameters(&given)
                    .and_then(|params| crate::engine::calculate(&given, &params));
                let error = made.unwrap_err().to_string();
                assert!(error.contains("magnetic form factor of g/"), "{error}");
                assert!(
                    error.contains("does not reach the reflection at"),
                    "{error}"
                );
            }
        }
        // Lines outside the data send tails into them, but need no table of their own.
        let x = &magnetic.data.two_theta;
        let s = |angle: f64| (0.5 * angle).to_radians().sin() / magnetic.lines[0].wavelength;
        let given = with_tables(
            magnetic.clone(),
            &[s(x[0]), s(0.5 * (x[0] + x[x.len() - 1])), s(x[x.len() - 1])],
        );
        check_setup(&given, &Intensities::Structure, true);
        // X-rays see no moments.
        let given = with_tables(modulated(X_RAYS), &knots[..3]);
        assert!(crate::engine::calculate(&given, &initial_parameters(&given).unwrap()).is_ok());
    }

    /// Of multiplicity × |F|² and of the d-spacings, by every parameter.
    #[test]
    fn strengths_and_spacings_of_satellites_have_their_derivatives() {
        // A wave on the zone boundary stays there.
        let magnetic = directional(&[[0.13, 0.21, 0.0], [0.0, 0.5, 0.0]], true);
        let displacements = 12 + 2;
        let crenel = 2 + 6 + 1;
        let nuclear = 3 + 9 + 3 + 2 + 6 + 1 + 2 + 12 + 6 + displacements + crenel;
        let cases = [
            (magnetic, 3 + 9 + 3 + 2 + 6 + 3 + 18),
            (modulated(Radiation::Neutron), nuclear + 3 + 6),
            (modulated(X_RAYS), nuclear),
            (
                dense(modulated(Radiation::Neutron)),
                nuclear + 3 + 6 + 3 + 7 + 1 + 1,
            ),
            (dense(modulated(X_RAYS)), nuclear),
        ];
        std::thread::scope(|scope| {
            for (setup, parameters) in &cases {
                scope.spawn(|| satellites_have_their_derivatives(setup, *parameters));
            }
        });
    }

    /// Shells and multipoles start from a density where nothing depends on a direction.
    pub(super) fn uneven(setup: &Setup) -> Params {
        let mut params = initial_parameters(setup).unwrap();
        let coefficients = params.iter_mut().filter(|(name, _)| {
            ["/shell_", "/multipole_"]
                .iter()
                .any(|own| name.contains(own))
                && !name.contains("_zeta_")
        });
        for (i, (_, coefficient)) in coefficients.enumerate() {
            coefficient.value = 0.3 * (1.7 * i as f64 + 0.4).sin();
        }
        params
    }

    pub(super) fn satellites_have_their_derivatives(setup: &Setup, parameters: usize) {
        let params = uneven(setup);
        let model = Model::new(setup).unwrap();
        let model = model.with_reflections(&params).unwrap();
        let phase = &model.phases[0];
        let count = phase.count();
        let values = |params: &Params| {
            let lattice = model.lattice_values(0, params).unwrap();
            let indices = model.indices(0, params).unwrap();
            let (d, _) = spacing(phase, &lattice, &indices).unwrap();
            let strength = model
                .structures(0, &d, params, &[])
                .unwrap()
                .remove(0)
                .intensity;
            (strength, d)
        };
        let (_, d) = values(&params);
        let own = model.structures(0, &d, &params, &[]).unwrap().remove(0);
        let jacobian = {
            let values = model.lattice_values(0, &params).unwrap();
            phase.lattice.cell_jacobian(&values).unwrap()
        };
        let layout = P1ParameterLayout {
            site_count: phase.sites.len(),
        };
        let mut seen = 0;
        for (name, entry) in &model.entries {
            let at = |r: usize, column: usize| own.derivatives[column * count + r];
            let analytic: Vec<f64> = match entry.slot {
                Slot::Lattice(_, j) => (0..count)
                    .map(|r| (0..6).map(|c| jacobian[c * 3 + j] * at(r, c)).sum())
                    .collect(),
                Slot::Coordinate(_, s, k) => (0..count)
                    .map(|r| at(r, layout.coordinate(s, phase.sites[s].directions[k].0)))
                    .collect(),
                Slot::Occupancy(_, s) => (0..count).map(|r| at(r, layout.occupancy(s))).collect(),
                Slot::UIso(_, s) => (0..count).map(|r| at(r, layout.u_iso(s))).collect(),
                Slot::UAniso(_, s, k) => {
                    own.by_tensor[(6 * s + k) * count..(6 * s + k + 1) * count].to_vec()
                }
                Slot::Wave(_, i) | Slot::Moment(_, i) => {
                    own.by_own[i * count..(i + 1) * count].to_vec()
                }
                Slot::Radius(_, i) | Slot::Shell(_, i) => {
                    own.by_shell[i * count..(i + 1) * count].to_vec()
                }
                _ => continue,
            };
            seen += 1;
            let step = 1.0e-3 * params[name].value.abs().max(0.1);
            let at = |steps: f64| {
                let mut moved = params.clone();
                moved.get_mut(name).unwrap().value += steps * step;
                values(&moved)
            };
            let around = [-3.0, -2.0, -1.0, 1.0, 2.0, 3.0].map(at);
            let slope = |of: &dyn Fn(usize) -> f64| {
                let [a, b, c, d, e, f] = std::array::from_fn(of);
                (f - a + 9.0 * (b - e) + 45.0 * (d - c)) / (60.0 * step)
            };
            let largest = analytic.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
            let worst = (0..count)
                .map(|r| (slope(&|n: usize| around[n].0[r]) - analytic[r]).abs())
                .fold(0.0, f64::max);
            println!("{name:<16} {:.1e}", worst / largest);
            assert!(largest > 0.0 && worst < 1.0e-6 * largest, "{name}");
            let peaks = Peaks {
                owner: (0..count).map(|r| (0, r)).collect(),
                position: vec![30.0; count],
                ray: (model.indices(0, &params).unwrap().iter())
                    .map(|&hkl| Ray {
                        phase: 0,
                        hkl,
                        kind: RayKind {
                            magnetic: true,
                            satellite: None,
                            main: None,
                        },
                        cell: model.cell(0, &params).unwrap(),
                        line: setup.lines[0],
                        source: 0,
                        two_theta: 30.0,
                    })
                    .collect(),
                ..Peaks::default()
            };
            if let Slot::Wave(p, i) = entry.slot {
                let turns = model.turning(p, i, &peaks, &params, false).unwrap();
                for (r, turn) in turns.iter().enumerate() {
                    let numeric = slope(&|n: usize| around[n].1[r]);
                    let scale = d[r].powi(2);
                    assert!(
                        (numeric - turn.d_spacing).abs() < 1.0e-6 * scale,
                        "{name} {r}"
                    );
                }
            }
        }
        assert_eq!(seen, parameters);
    }

    #[test]
    fn anomalous_derivatives_match_finite_differences() {
        let setup = scattering(setup(Sampling::Point));
        check_setup(&setup, &Intensities::Structure, true);
    }

    /// As large an imaginary part as that of natural gadolinium, on two of the four atoms.
    pub(super) fn absorbing(imaginary: [f64; 2]) -> Setup {
        let mut setup = setup(Sampling::Point);
        setup.radiation = Radiation::Neutron;
        setup.phases[0].anomalous = crate::engine::Anomalous::default();
        setup.phases[0].lengths = [
            ("Pb1".into(), [6.5, imaginary[0]].into()),
            ("O1".into(), [-3.0, imaginary[1]].into()),
        ]
        .into();
        setup
    }

    #[test]
    fn complex_length_derivatives_match_finite_differences() {
        check_setup(&absorbing([13.82, 5.0]), &Intensities::Structure, true);
        let mut tensors = absorbing([13.82, 5.0]);
        tensors.phases[0]
            .set_anisotropic(|label| label != "S1")
            .unwrap();
        check_setup(&tensors, &Intensities::Structure, true);
    }

    #[test]
    fn anomalous_intensities_match_a_direct_sum() {
        matches_a_direct_sum(&scattering(setup(Sampling::Point)), &[0, 1]);
    }

    #[test]
    fn complex_length_intensities_match_a_direct_sum() {
        matches_a_direct_sum(&absorbing([13.82, 5.0]), &[0, 0]);
    }

    /// Both ways to print an absorber may stand in one list.
    #[test]
    fn the_sign_of_an_imaginary_part_does_not_matter() {
        let y = |setup: &Setup| {
            let params = initial_parameters(setup).unwrap();
            calculate(setup, &params).unwrap().calculated
        };
        let expected = y(&absorbing([13.82, 5.0]));
        assert_eq!(y(&absorbing([-13.82, 5.0])), expected);
        assert_ne!(y(&absorbing([0.0, 0.0])), expected);
    }

    /// Half the sum of |F|² of the Friedel mates, atom by atom, for each emission line.
    fn matches_a_direct_sum(setup: &Setup, sets: &[usize]) {
        let params = initial_parameters(setup).unwrap();
        let model = (Model::new(setup).unwrap())
            .with_reflections(&params)
            .unwrap();
        let phase = &model.phases[0];
        let (d, _) = spacing(
            phase,
            &model.lattice_values(0, &params).unwrap(),
            &phase.indices(&[]),
        )
        .unwrap();
        let structures = model.structures(0, &d, &params, &[]).unwrap();
        assert_eq!(phase.set, sets);
        let sites = setup.phases[0].sites();
        // P 2₁2₁2₁: x,y,z; ½−x,−y,½+z; −x,½+y,½−z; ½+x,½−y,−z.
        let images = |[x, y, z]: [f64; 3]| {
            [
                [x, y, z],
                [0.5 - x, -y, 0.5 + z],
                [-x, 0.5 + y, 0.5 - z],
                [0.5 + x, 0.5 - y, -z],
            ]
        };
        let (mut differing, mut at_an_edge) = (0, 0);
        for (r, hkl) in phase.hkl.iter().enumerate() {
            let s = 0.5 / d[r];
            let (normal, dispersion) = match &phase.scattering {
                Scattering::EnergyDispersive(factors, _) => {
                    let line = Line::sharp(2.0 * d[r] * 7.0f64.to_radians().sin());
                    // No tabulated value right at an edge.
                    let Ok(known) = anomalous::resolve(&setup.phases[0], &[line]) else {
                        at_an_edge += 1;
                        continue;
                    };
                    (factors.evaluate(&[s], s).unwrap().real, known.values)
                }
                other => (
                    other.evaluate(&[s], s).unwrap().real,
                    phase.anomalous.clone(),
                ),
            };
            for (l, structure) in structures.iter().enumerate() {
                let square = |sign: f64| {
                    let (mut a, mut b) = (0.0, 0.0);
                    for (i, site) in sites.iter().enumerate() {
                        let [f1, f2] = dispersion[l][i];
                        let u = params[&format!("g/{}/uiso", site.label)].value;
                        let debye = (-8.0 * std::f64::consts::PI.powi(2) * u * s * s).exp();
                        let weight = site.occupancy * debye;
                        for image in images(site.xyz) {
                            let turns: f64 = (hkl.iter().zip(image))
                                .map(|(&h, x)| f64::from(h) * x)
                                .sum();
                            let (sin, cos) = (sign * std::f64::consts::TAU * turns).sin_cos();
                            let f = normal[i] + f1;
                            a += weight * (f * cos - f2 * sin);
                            b += weight * (f * sin + f2 * cos);
                        }
                    }
                    a * a + b * b
                };
                let (own, mate) = (square(1.0), square(-1.0));
                differing += usize::from((own - mate).abs() > 0.01 * own);
                let expected = phase.multiplicity[r] as f64 * 0.5 * (own + mate);
                let found = structure.intensity[r];
                assert!(
                    (found - expected).abs() < 1e-9 * expected.max(1.0),
                    "{hkl:?} {found} {expected}"
                );
            }
        }
        assert!(differing > 10 && 10 * at_an_edge < phase.hkl.len());
    }

    /// One LaB6 line at a time against the mean of 500 points per bin.
    #[test]
    fn binned_profile_is_the_mean_over_the_bin() {
        const FINE: usize = 500;
        const FWHM: f64 = 0.01;
        let cif = Path::new(env!("CARGO_MANIFEST_DIR")).join("examples/LaB6.cif");
        let phase = Phase::from_cif("g", &cif).unwrap();
        let on_grid = |two_theta: Vec<f64>, sampling, axial| Setup {
            data: Arc::new(crate::io::Pattern {
                intensity: vec![1.0; two_theta.len()],
                two_theta,
                sigma: None,
            }),
            lines: vec![Line::sharp(0.62)],
            radius_mm: None,
            shape: None,
            axial,
            phases: vec![phase.clone()],
            background_terms: 2,
            ..setup(sampling)
        };
        for (center, axial) in [(8.56, None), (8.56, Some([0.002, 0.004])), (50.0, None)] {
            for lorentzian in [false, true] {
                for width in [0.3 * FWHM, FWHM, 3.0 * FWHM] {
                    let bins: Vec<f64> = (-30..30).map(|i| center + width * f64::from(i)).collect();
                    let fine = bins
                        .iter()
                        .flat_map(|x| {
                            (0..FINE)
                                .map(move |i| x + width * ((i as f64 + 0.5) / FINE as f64 - 0.5))
                        })
                        .collect();
                    let binned = on_grid(bins, Sampling::Bins { width }, axial);
                    let fine = on_grid(fine, Sampling::Point, axial);
                    let mut params: Params = Model::new(&binned)
                        .unwrap()
                        .defaults()
                        .map(|(name, value)| {
                            let state = State::Fixed;
                            (name.clone(), crate::engine::Param { value, state })
                        })
                        .collect();
                    // The Gaussian part cannot be below a tenth of the step.
                    let gaussian = if lorentzian { 0.11 * width } else { FWHM };
                    let half: f64 = 0.5 * center;
                    params.get_mut("pattern/W").unwrap().value =
                        gaussian * gaussian / (8.0 * std::f64::consts::LN_2);
                    params.get_mut("pattern/X").unwrap().value = if lorentzian {
                        FWHM * half.to_radians().cos()
                    } else {
                        0.0
                    };
                    let dense = calculate(&fine, &params).unwrap().calculated;
                    let height = dense.iter().copied().fold(0.0, f64::max);
                    let binned = calculate(&binned, &params).unwrap().calculated;
                    let worst = dense
                        .as_chunks::<FINE>()
                        .0
                        .iter()
                        .map(|chunk| chunk.iter().sum::<f64>() / FINE as f64)
                        .zip(&binned)
                        .map(|(mean, b)| (mean - b).abs() / height)
                        .fold(0.0, f64::max);
                    println!("{center} {axial:?} {lorentzian} {width} {worst:.1e}");
                    assert!(height > 0.0 && worst < 1e-4, "{worst:e}");
                }
            }
        }
    }
}
