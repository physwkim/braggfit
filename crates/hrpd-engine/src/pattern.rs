//! The calculated pattern and its derivatives, shared by Rietveld and Le Bail refinement.

use std::collections::BTreeMap;
use std::sync::OnceLock;

use phasesmith_core::cw::ConstantWavelengthInstrument;
use phasesmith_core::fcj::FcjGeometry;
use phasesmith_core::{
    Accumulation, GridView, OwnedCwContributionArrays, OwnedCwContributions, ProfileAccuracy,
    SupportPolicy, TchShape, TchWidths, accumulate_cw_contributions_with_accuracy,
};
use phasesmith_crystallography::{
    IntegratedIntensityCorrectionModel, P1ParameterLayout, PreparedXrayScattering,
    StructureFactorBatchView, calculate_powder_structure_factor_selected_with_context,
};
use phasesmith_execution::ExecutionContext;
use phasesmith_workflows::{
    LatticeBounds, LatticeParameterization, LatticeReflectionDomain, SiteCoordinateModel,
    cw_lattice_geometry,
};

use crate::model::{Line, Params, Phase, Setup, State};
use crate::sampling::{self, Nodes};
use crate::{EngineError, upstream};

/// Largest axial span, in FWHM, that PhaseSmith's fixed 48-point quadrature of the
/// Finger-Cox-Jephcoat profile integrates to 0.1 % of the peak height.
const AXIAL_SPAN: f64 = 14.0;

/// Truncating the Lorentzian tails biases weak high-angle lines, so nothing is cut off.
const SUPPORT_FWHM: f64 = 1.0e4;
/// Free cell lengths stay within this fraction of their value, angles within one degree.
const LATTICE_RANGE: f64 = 0.01;
const COORDINATE_TOLERANCE: f64 = 1.0e-4;
const DEFAULT_U_ISO: f64 = 0.005;
/// Reflections this far outside the data (degrees) still contribute their tails.
const MARGIN: f64 = 1.0;

pub(crate) fn execution() -> &'static ExecutionContext {
    static CONTEXT: OnceLock<ExecutionContext> = OnceLock::new();
    CONTEXT.get_or_init(|| {
        let threads = std::thread::available_parallelism().map_or(1, |n| n.get().min(8));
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
    /// Index in [`PROFILE`].
    Profile(usize),
    Zero,
    Displacement,
    Background(usize),
    Lattice(usize, usize),
    Scale(usize),
    /// Phase, site and allowed direction.
    Coordinate(usize, usize, usize),
    Occupancy(usize, usize),
    UIso(usize, usize),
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
}

struct PhaseModel {
    lattice: LatticeParameterization,
    lattice_names: Vec<String>,
    sites: Vec<SiteModel>,
    scattering: PreparedXrayScattering,
    hkl: Vec<[i32; 3]>,
    multiplicity: Vec<usize>,
    /// Position of this phase's first reflection among those of all phases.
    first: usize,
}

pub(crate) enum Intensities<'a> {
    /// From the structure model.
    Structure,
    /// Integrated intensity of the reference line of every reflection.
    Extracted(&'a [f64]),
}

pub(crate) struct Evaluation {
    pub y: Vec<f64>,
    pub background: Vec<f64>,
    /// One per requested parameter.
    pub columns: Vec<Column>,
    /// One per reflection; empty for a structure model.
    pub reflections: Vec<Column>,
}

/// `offset + Σ coefficient × parameter ≥ 0`.
pub(crate) struct Condition {
    pub offset: f64,
    pub terms: Vec<(String, f64)>,
}

/// How the bins are sampled.
#[derive(Default)]
struct Dense {
    /// Nodes in each marked point; the others have one.
    count: usize,
    points: Vec<bool>,
}

pub(crate) struct Model<'a> {
    setup: &'a Setup,
    phases: Vec<PhaseModel>,
    entries: BTreeMap<String, Entry>,
    nodes: Nodes,
    dense: Dense,
}

const PROFILE: [(&str, f64); 7] = [
    ("pattern/U", 0.0),
    ("pattern/V", 0.0),
    ("pattern/W", 1.0e-3),
    ("pattern/X", 0.01),
    ("pattern/Y", 0.0),
    ("pattern/S_L", 0.0),
    ("pattern/H_L", 0.0),
];
/// Leading entries of [`PROFILE`] that describe the peak width.
const WIDTHS: usize = 5;
const AXES: [&str; 3] = ["x", "y", "z"];

fn half_sine(two_theta: f64) -> f64 {
    (0.5 * two_theta).to_radians().sin()
}

/// Reduced echelon form of PhaseSmith's row-major `3 × n` basis.
fn directions(basis: &[f64]) -> Vec<(usize, [f64; 3])> {
    let count = basis.len() / 3;
    let mut columns: Vec<[f64; 3]> = (0..count)
        .map(|k| std::array::from_fn(|axis| basis[axis * count + k]))
        .collect();
    let mut axes = Vec::new();
    for axis in 0..3 {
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

/// d-spacings (Å) and their row-major derivatives by the independent lattice parameters.
fn spacing(phase: &PhaseModel, values: &[f64]) -> Result<(Vec<f64>, Vec<f64>), EngineError> {
    let cell = phase.lattice.to_cell(values).map_err(upstream)?;
    // Only the spacings are used; the short wavelength keeps every reflection accessible.
    let geometry =
        cw_lattice_geometry(&phase.lattice, cell, &phase.hkl, 1.0e-3).map_err(upstream)?;
    Ok((
        geometry.d_spacing_angstrom,
        geometry.d_d_spacing_d_parameters,
    ))
}

/// Instrument and sample width of one peak: Gaussian variance (deg²)
/// U tan² θ + V tan θ + W, Caglioti, Paoletti & Ricci, Nucl. Instrum. 3 (1958) 223, and
/// Lorentzian FWHM (deg) X / cos θ + Y tan θ, Thompson, Cox & Hastings, J. Appl. Cryst. 20
/// (1987) 79. Held at the floor between the angles of [`Model::width_limits`].
struct Widths {
    /// Above `Model::variance_floor`.
    variance: f64,
    lorentzian: f64,
    /// By 2θ in degrees.
    d_variance: f64,
    d_lorentzian: f64,
    /// By U, V, W and by X, Y.
    variance_row: [f64; 3],
    lorentzian_row: [f64; 2],
}

impl Widths {
    fn new([u, v, w, x, y]: [f64; 5], two_theta: f64, floor: f64) -> Self {
        let theta = (0.5 * two_theta).to_radians();
        let (tan, secant) = (theta.tan(), 1.0 / theta.cos());
        let per_degree = 0.5 * 1.0f64.to_radians();
        let variance = u * tan * tan + v * tan + w - floor;
        let lorentzian = x * secant + y * tan;
        // At the limit itself the slope must stay, or the fit could not leave it again.
        let slope = |inside: bool| f64::from(u8::from(inside));
        let (gauss, lorentz) = (slope(variance >= -floor), slope(lorentzian >= -1.0e-9));
        Self {
            variance: variance.max(0.0),
            lorentzian: lorentzian.max(0.0),
            d_variance: gauss * (2.0 * u * tan + v) * secant * secant * per_degree,
            d_lorentzian: lorentz * (x * tan + y * secant) * secant * per_degree,
            variance_row: [gauss * tan * tan, gauss * tan, gauss],
            lorentzian_row: [lorentz * secant, lorentz * tan],
        }
    }

    /// Of the whole peak, with the emission line's own width.
    fn fwhm(&self, floor: f64, line: f64) -> Result<f64, EngineError> {
        let gaussian = (8.0 * std::f64::consts::LN_2 * (self.variance + floor)).sqrt();
        TchShape::from_component_fwhm(TchWidths {
            gaussian_fwhm: gaussian,
            lorentzian_fwhm: self.lorentzian + line,
        })
        .map(|shape| shape.total_fwhm)
        .map_err(upstream)
    }
}

struct Peaks {
    position: Vec<f64>,
    intensity: Vec<f64>,
    /// Lorentzian FWHM of the emission line and its position derivative (degrees).
    width: Vec<f64>,
    d_width: Vec<f64>,
    /// Phase and reflection within it.
    owner: Vec<(usize, usize)>,
    /// The peak area is phase scale × factor × strength, where strength is multiplicity
    /// times |F|², or the extracted intensity at unit scale.
    factor: Vec<f64>,
    strength: Vec<f64>,
    /// One per phase.
    scale: Vec<f64>,
    d_factor_d_spacing: Vec<f64>,
    d_position_d_spacing: Vec<f64>,
    d_position_d_displacement: Vec<f64>,
}

/// One line over the angles its axial divergence spreads it.
struct Arc {
    position: f64,
    end: f64,
    fwhm: f64,
}

/// Bragg's law differentiated: Δ(2θ) = 2 tan θ Δλ/λ (degrees).
fn line_width(line: &Line, position: f64) -> f64 {
    (2.0 * (0.5 * position).to_radians().tan() * line.width / line.wavelength).to_degrees()
}

struct Structure {
    /// Multiplicity times mean |F|², at unit scale.
    intensity: Vec<f64>,
    /// Parameter-major.
    derivatives: Vec<f64>,
}

impl PhaseModel {
    fn new(phase: &Phase) -> Result<Self, EngineError> {
        let structure = &phase.structure;
        let lattice = LatticeParameterization::new(structure.space_group.clone(), structure.cell)
            .map_err(upstream)?;
        let sites = structure
            .sites
            .iter()
            .map(|site| {
                SiteCoordinateModel::new(
                    &structure.space_group,
                    site.fractional_xyz,
                    COORDINATE_TOLERANCE,
                )
                .map(|model| SiteModel {
                    directions: directions(model.basis()),
                    reference: site.fractional_xyz,
                })
                .map_err(upstream)
            })
            .collect::<Result<_, _>>()?;
        let lattice_names = lattice
            .parameter_names()
            .iter()
            .map(|n| n.trim_end_matches("_angstrom").trim_end_matches("_deg"))
            .map(|n| format!("{}/{n}", phase.name))
            .collect();
        let species = structure.sites.iter().map(|s| &s.element_symbol);
        Ok(Self {
            lattice,
            lattice_names,
            sites,
            scattering: PreparedXrayScattering::new(species).map_err(upstream)?,
            hkl: Vec::new(),
            multiplicity: Vec::new(),
            first: 0,
        })
    }
}

impl<'a> Model<'a> {
    /// The parameter list alone; [`Model::with_reflections`] makes it calculable.
    pub fn new(setup: &'a Setup) -> Result<Self, EngineError> {
        let mut entries = BTreeMap::new();
        let mut add = |name: String, slot, default| {
            entries.insert(name, Entry { slot, default });
        };
        for (i, (name, default)) in PROFILE.into_iter().enumerate() {
            match (i, setup.axial) {
                (0..5, _) => add(name.into(), Slot::Profile(i), default),
                (_, Some(axial)) => add(name.into(), Slot::Profile(i), axial[i - 5]),
                (_, None) => {}
            }
        }
        add("pattern/zero".into(), Slot::Zero, 0.0);
        if setup.radius_mm.is_some() {
            add("pattern/displacement".into(), Slot::Displacement, 0.0);
        }
        for i in 0..setup.background_terms {
            add(format!("pattern/background/{i}"), Slot::Background(i), 0.0);
        }
        let mut phases = Vec::new();
        for (p, phase) in setup.phases.iter().enumerate() {
            let model = PhaseModel::new(phase)?;
            let values = model
                .lattice
                .values_from_cell(phase.structure.cell)
                .map_err(upstream)?;
            for (j, (name, value)) in model.lattice_names.iter().zip(values).enumerate() {
                add(name.clone(), Slot::Lattice(p, j), value);
            }
            add(format!("{}/scale", phase.name), Slot::Scale(p), 1.0);
            for (s, site) in phase.structure.sites.iter().enumerate() {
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
                add(
                    format!("{prefix}/uiso"),
                    Slot::UIso(p, s),
                    site.u_iso_angstrom2.unwrap_or(DEFAULT_U_ISO),
                );
            }
            phases.push(model);
        }
        Ok(Self {
            setup,
            phases,
            entries,
            nodes: Nodes::default(),
            dense: Dense::default(),
        })
    }

    pub fn defaults(&self) -> impl Iterator<Item = (&String, f64)> {
        self.entries.iter().map(|(name, e)| (name, e.default))
    }

    pub fn is_structural(&self, name: &str) -> bool {
        matches!(
            self.entries.get(name).map(|e| e.slot),
            Some(Slot::Scale(_) | Slot::Coordinate(..) | Slot::Occupancy(..) | Slot::UIso(..))
        )
    }

    pub fn contains(&self, name: &str) -> bool {
        self.entries.contains_key(name)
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
        let (value, sources): (f64, Vec<String>) = if let Some((label, axis)) = rest.split_once('/')
        {
            let axis = AXES.iter().position(|other| *other == axis)?;
            let mut sites = structure.sites.iter();
            let s = sites.position(|site| site.site_id.replace('/', "_") == label)?;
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
        Some(match sources.is_empty() {
            true => format!("{name} is fixed at {value}"),
            false => format!("{name} follows {}", sources.join(" and ")),
        })
    }

    fn lattice_values(&self, phase: usize, params: &Params) -> Result<Vec<f64>, EngineError> {
        self.phases[phase]
            .lattice_names
            .iter()
            .map(|name| value(params, name))
            .collect()
    }

    /// Limits the fit must respect: the lattice range the reflections were generated for,
    /// and the sign of the axial apertures.
    pub fn limits(&self, name: &str, params: &Params) -> Result<[f64; 2], EngineError> {
        Ok(match self.entries.get(name).map(|e| e.slot) {
            Some(Slot::Lattice(p, j)) => {
                let bounds = self.lattice_bounds(p, params)?;
                [bounds.lower()[j], bounds.upper()[j]]
            }
            Some(Slot::Profile(5 | 6)) => [0.0, f64::INFINITY],
            _ => [f64::NEG_INFINITY, f64::INFINITY],
        })
    }

    fn lattice_bounds(&self, phase: usize, params: &Params) -> Result<LatticeBounds, EngineError> {
        let model = &self.phases[phase];
        let values = self.lattice_values(phase, params)?;
        let cell = model.lattice.to_cell(&values).map_err(upstream)?;
        let current = LatticeParameterization::new(model.lattice.space_group().clone(), cell)
            .map_err(upstream)?;
        let around = LatticeBounds::around(&current, LATTICE_RANGE, 1.0).map_err(upstream)?;
        let (mut lower, mut upper) = (around.lower().to_vec(), around.upper().to_vec());
        for (j, name) in model.lattice_names.iter().enumerate() {
            if let State::Free { min, max } = params[name].state {
                lower[j] = min.unwrap_or(lower[j]);
                upper[j] = max.unwrap_or(upper[j]);
            }
        }
        LatticeBounds::new(&current, lower, upper).map_err(upstream)
    }

    /// Generate every reflection any emission line can bring near the data within the
    /// lattice bounds, and place the nodes for the peak widths at `params`.
    pub fn with_reflections(mut self, params: &Params) -> Result<Self, EngineError> {
        let x = &self.setup.data.two_theta;
        let low = (x[0] - MARGIN).max(0.5 * x[0]);
        let high = (x[x.len() - 1] + MARGIN).min(179.0);
        let wavelengths = self.setup.lines.iter().map(|l| l.wavelength);
        let shortest = wavelengths.clone().fold(f64::INFINITY, f64::min);
        let longest = wavelengths.fold(0.0, f64::max);
        let low = 2.0 * (half_sine(low) * shortest / longest).asin().to_degrees();
        let mut first = 0;
        for p in 0..self.phases.len() {
            let bounds = self.lattice_bounds(p, params)?;
            let values = self.lattice_values(p, params)?;
            let model = &mut self.phases[p];
            let cell = model.lattice.to_cell(&values).map_err(upstream)?;
            let current = LatticeParameterization::new(model.lattice.space_group().clone(), cell)
                .map_err(upstream)?;
            let generated = LatticeReflectionDomain::new(
                current,
                bounds,
                shortest,
                [low, high],
                1.0,
                true,
                2_000_000,
                1.0,
            )
            .and_then(|domain| domain.generate(cell, None))
            .map_err(upstream)?;
            model.hkl = generated.hkl;
            model.multiplicity = generated.multiplicity;
            model.first = first;
            first += model.hkl.len();
        }
        self.check_widths(params)?;
        self.dense = self.dense(params, 1.0)?;
        self.nodes = Nodes::new(
            &self.setup.data.two_theta,
            self.setup.sampling,
            self.dense.count,
            &self.dense.points,
        )?;
        Ok(self)
    }

    /// Keep only the reflections whose reference line lies inside the data, the ones whose
    /// intensity the data can determine.
    pub fn retain_observed(&mut self, params: &Params) -> Result<(), EngineError> {
        let x = &self.setup.data.two_theta;
        let mut first = 0;
        for p in 0..self.phases.len() {
            let (d, _) = spacing(&self.phases[p], &self.lattice_values(p, params)?)?;
            let keep: Vec<bool> = d
                .iter()
                .map(|&d| {
                    self.position(self.setup.wavelength(), d, params)
                        .is_some_and(|t| t >= x[0] && t <= x[x.len() - 1])
                })
                .collect();
            let model = &mut self.phases[p];
            let mut flags = keep.iter();
            model.hkl.retain(|_| *flags.next().expect("same length"));
            let mut flags = keep.iter();
            model
                .multiplicity
                .retain(|_| *flags.next().expect("same length"));
            model.first = first;
            first += model.hkl.len();
        }
        Ok(())
    }

    /// Miller indices per phase.
    pub fn reflections(&self) -> Vec<&[[i32; 3]]> {
        self.phases.iter().map(|p| p.hkl.as_slice()).collect()
    }

    pub fn reflection_count(&self) -> usize {
        self.phases.iter().map(|phase| phase.hkl.len()).sum()
    }

    /// Finger, Cox & Jephcoat, J. Appl. Cryst. 27 (1994) 892, eq. (4) at h = S + H: the axial arc
    /// of a line at 2θ ends where cos 2φ is this factor times cos 2θ.
    fn axial_stretch(&self, params: &Params) -> f64 {
        self.setup.axial.map_or(1.0, |_| {
            1.0f64.hypot(params["pattern/S_L"].value + params["pattern/H_L"].value)
        })
    }

    /// Observed 2θ (degrees) of spacing `d`; `None` when Bragg's law has no solution.
    ///
    /// Displacement shifts Bragg-Brentano lines by -2 s cos θ / R: Cline et al., J. Res.
    /// NIST 120 (2015) 173, Table 1.
    fn position(&self, wavelength: f64, d: f64, params: &Params) -> Option<f64> {
        let sine = wavelength / (2.0 * d);
        let displacement = self.setup.radius_mm.map_or(0.0, |radius| {
            params["pattern/displacement"].value / radius * (1.0 - sine * sine).sqrt()
        });
        let position =
            (2.0 * sine.asin() - 2.0 * displacement).to_degrees() + params["pattern/zero"].value;
        // The Finger-Cox-Jephcoat profile needs the whole axial arc on one side of 0 and 180°.
        let arc = self.axial_stretch(params);
        let inside = position > 0.0 && position < 180.0;
        (sine < 1.0 && inside && position.to_radians().cos().abs() * arc < 1.0).then_some(position)
    }

    fn coordinates(&self, phase: usize, params: &Params) -> Result<Vec<[f64; 3]>, EngineError> {
        let name = &self.setup.phases[phase].name;
        let structure = &self.setup.phases[phase].structure;
        self.phases[phase]
            .sites
            .iter()
            .zip(&structure.sites)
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
            .structure
            .sites
            .iter()
            .map(|site| {
                let label = site.site_id.replace('/', "_");
                value(params, &format!("{}/{label}/{field}", phase.name))
            })
            .collect()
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
            let u_iso = self.site_values(p, params, "uiso")?;
            for (s, site) in phase.structure.sites.iter_mut().enumerate() {
                site.fractional_xyz = xyz[s];
                site.occupancy = occupancy[s];
                site.u_iso_angstrom2 = Some(u_iso[s]);
            }
        }
        Ok(phases)
    }

    /// |F|² belongs to the reflection, not to the emission line: it is taken once, at 1/(2d).
    fn structure(&self, p: usize, d: &[f64], params: &Params) -> Result<Structure, EngineError> {
        let phase = &self.phases[p];
        let cell = phase
            .lattice
            .to_cell(&self.lattice_values(p, params)?)
            .map_err(upstream)?;
        let s: Vec<f64> = d.iter().map(|d| 0.5 / d).collect();
        let scattering = phase.scattering.evaluate(&s).map_err(upstream)?;
        let sites = phase.sites.len();
        let result = calculate_powder_structure_factor_selected_with_context(
            cell,
            phase.lattice.space_group(),
            StructureFactorBatchView {
                hkl: &phase.hkl,
                multiplicity: &phase.multiplicity,
                fractional_xyz: &self.coordinates(p, params)?,
                occupancy: &self.site_values(p, params, "occ")?,
                u_iso_angstrom2: &self.site_values(p, params, "uiso")?,
                anisotropic_mask: &vec![false; sites],
                u_aniso_cif_angstrom2: &vec![[0.0; 6]; sites],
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
        Ok(Structure {
            intensity: result.values.intensity,
            derivatives: result.d_intensity,
        })
    }

    fn peaks(
        &self,
        params: &Params,
        d: &[Vec<f64>],
        structures: &[Structure],
        intensities: &Intensities,
    ) -> Result<Peaks, EngineError> {
        let mut peaks = Peaks {
            position: Vec::new(),
            intensity: Vec::new(),
            width: Vec::new(),
            d_width: Vec::new(),
            owner: Vec::new(),
            factor: Vec::new(),
            strength: Vec::new(),
            scale: Vec::new(),
            d_factor_d_spacing: Vec::new(),
            d_position_d_spacing: Vec::new(),
            d_position_d_displacement: Vec::new(),
        };
        let correction = |wavelength| {
            // Polarization p + (1-p) cos² 2θ with p = 1/(1 + cos² 2θm) for a diffracted-beam
            // monochromator: Cline et al., J. Res. NIST 120 (2015) 173, eq. (6), normalized.
            IntegratedIntensityCorrectionModel::BraggBrentanoPolarizedLp {
                wavelength_angstrom: wavelength,
                polarization: self.setup.polarization,
            }
        };
        let reference = self.setup.lines[0];
        for (p, spacings) in d.iter().enumerate() {
            let name = &self.setup.phases[p].name;
            let scale = match intensities {
                Intensities::Structure => value(params, &format!("{name}/scale"))?,
                Intensities::Extracted(_) => 1.0,
            };
            peaks.scale.push(scale);
            for line in &self.setup.lines {
                let weight = line.weight / reference.weight;
                for (r, &d) in spacings.iter().enumerate() {
                    let Some(position) = self.position(line.wavelength, d, params) else {
                        continue;
                    };
                    let q_squared = [1.0 / (d * d)];
                    let lp = correction(line.wavelength)
                        .evaluate(&q_squared)
                        .map_err(upstream)?;
                    let d_q_squared = -2.0 / (d * d * d);
                    let (mut factor, mut d_factor) = (
                        weight * lp.values[0],
                        weight * lp.d_values_d_q_squared[0] * d_q_squared,
                    );
                    if matches!(intensities, Intensities::Extracted(_)) {
                        let Ok(own) = correction(reference.wavelength).evaluate(&q_squared) else {
                            continue;
                        };
                        d_factor = (d_factor
                            - factor * own.d_values_d_q_squared[0] * d_q_squared / own.values[0])
                            / own.values[0];
                        factor /= own.values[0];
                    }
                    let strength = match intensities {
                        Intensities::Structure => structures[p].intensity[r],
                        Intensities::Extracted(values) => values[self.phases[p].first + r],
                    };
                    let sine = line.wavelength / (2.0 * d);
                    let cosine = (1.0 - sine * sine).sqrt();
                    let d_theta = -sine / (cosine * d);
                    let shift = self.setup.radius_mm.map_or(0.0, |radius| {
                        params["pattern/displacement"].value / radius * sine
                    });
                    let theta = (0.5 * position).to_radians();
                    let relative = line.width / line.wavelength;
                    peaks.position.push(position);
                    peaks.intensity.push(scale * factor * strength);
                    peaks.strength.push(strength);
                    peaks.width.push(line_width(line, position));
                    peaks.d_width.push(relative / (theta.cos() * theta.cos()));
                    peaks.owner.push((p, r));
                    peaks.factor.push(factor);
                    peaks.d_factor_d_spacing.push(d_factor);
                    peaks
                        .d_position_d_spacing
                        .push((2.0 * d_theta * (1.0 + shift)).to_degrees());
                    peaks.d_position_d_displacement.push(
                        self.setup
                            .radius_mm
                            .map_or(0.0, |radius| (-2.0 * cosine / radius).to_degrees()),
                    );
                }
            }
        }
        Ok(peaks)
    }

    /// What U, V, W, X, Y must satisfy for positive widths over the data, by 2θ. X / cos θ + Y tan θ has the
    /// sign of X + Y sin θ, so its two ends suffice.
    pub fn width_limits(&self) -> Vec<(f64, Condition)> {
        const ANGLES: usize = 32;
        let x = &self.setup.data.two_theta;
        let (low, high) = (x[0], x[x.len() - 1]);
        let floor = self.variance_floor();
        let gaussian = (0..ANGLES).map(|i| {
            let two_theta = low + (high - low) * i as f64 / (ANGLES - 1) as f64;
            let tan = (0.5 * two_theta).to_radians().tan();
            (two_theta, -floor, [tan * tan, tan, 1.0, 0.0, 0.0])
        });
        let lorentzian = [low, high].map(|t| (t, 0.0, [0.0, 0.0, 0.0, 1.0, half_sine(t)]));
        gaussian
            .chain(lorentzian)
            .map(|(two_theta, offset, coefficients)| {
                let terms = PROFILE.iter().zip(coefficients);
                let terms = terms
                    .map(|((name, _), c)| ((*name).to_owned(), c))
                    .collect();
                (two_theta, Condition { offset, terms })
            })
            .collect()
    }

    /// Smallest FWHM (degrees) over the data, without emission-line width.
    fn narrowest(&self, params: &Params) -> Result<f64, EngineError> {
        let (coefficients, floor) = (width_coefficients(params)?, self.variance_floor());
        let mut narrowest = f64::INFINITY;
        for (two_theta, _) in self.width_limits() {
            let widths = Widths::new(coefficients, two_theta, floor);
            narrowest = narrowest.min(widths.fwhm(floor, 0.0)?);
        }
        Ok(narrowest)
    }

    /// Several nodes for the points near a line, `margin` FWHM included.
    fn dense(&self, params: &Params, margin: f64) -> Result<Dense, EngineError> {
        let sampling = self.setup.sampling;
        let x = &self.setup.data.two_theta;
        let mut dense = Dense {
            count: sampling::count(sampling, self.narrowest(params)?)?,
            points: vec![false; x.len()],
        };
        if dense.count > 1 {
            for line in self.arcs(params)? {
                let reach = sampling::reach(sampling, line.fwhm) + margin * line.fwhm;
                let first = x.partition_point(|&x| x < line.position.min(line.end) - reach);
                let end = x.partition_point(|&x| x <= line.position.max(line.end) + reach);
                dense.points[first..end].fill(true);
            }
        }
        Ok(dense)
    }

    /// Whether the nodes chosen for earlier parameters still serve at these.
    pub fn nodes_serve(&self, params: &Params) -> Result<bool, EngineError> {
        let needed = self.dense(params, 0.0)?;
        let mut pairs = needed.points.iter().zip(&self.dense.points);
        Ok(needed.count <= self.dense.count && pairs.all(|(needed, have)| *have || !needed))
    }

    /// Every line of every reflection.
    fn arcs(&self, params: &Params) -> Result<Vec<Arc>, EngineError> {
        let (coefficients, floor) = (width_coefficients(params)?, self.variance_floor());
        let stretch = self.axial_stretch(params);
        let mut arcs = Vec::new();
        for (p, phase) in self.phases.iter().enumerate() {
            let (d, _) = spacing(phase, &self.lattice_values(p, params)?)?;
            for line in &self.setup.lines {
                for &d in &d {
                    let Some(position) = self.position(line.wavelength, d, params) else {
                        continue;
                    };
                    let end = (position.to_radians().cos() * stretch).acos().to_degrees();
                    let widths = Widths::new(coefficients, position, floor);
                    arcs.push(Arc {
                        position,
                        end,
                        fwhm: widths.fwhm(floor, line_width(line, position))?,
                    });
                }
            }
        }
        Ok(arcs)
    }

    /// Says so when a line in the data has a longer axial span than PhaseSmith integrates well.
    pub fn axial_warning(&self, params: &Params) -> Result<Option<String>, EngineError> {
        let x = &self.setup.data.two_theta;
        let inside = x[0]..=x[x.len() - 1];
        let widest = self
            .arcs(params)?
            .into_iter()
            .filter(|arc| inside.contains(&arc.position))
            .map(|arc| ((arc.end - arc.position).abs() / arc.fwhm, arc.position))
            .max_by(|a, b| a.0.total_cmp(&b.0));
        Ok(widest.filter(|(span, _)| *span > AXIAL_SPAN).map(|(span, position)| {
            format!(
                "the axial divergence spreads the line at {position:.3}° over {span:.1} FWHM; above \
                 {AXIAL_SPAN} its calculated profile is off by more than 0.1 % of the peak height"
            )
        }))
    }

    /// Reject parameters without a positive width; `slack` absorbs rounding at the limit.
    pub fn check_widths(&self, params: &Params) -> Result<(), EngineError> {
        let slack = self.variance_floor();
        for (two_theta, Condition { offset, terms }) in self.width_limits() {
            let mut total = offset + slack;
            for (name, c) in terms {
                total += c * value(params, &name)?;
            }
            if total < 0.0 {
                return Err(EngineError::Unsupported(format!(
                    "U, V, W, X, Y give no positive peak width at 2θ = {two_theta:.2}°"
                )));
            }
        }
        Ok(())
    }

    /// Variance (deg²) of a Gaussian a tenth of the mean step wide, far below what the data
    /// can show.
    fn variance_floor(&self) -> f64 {
        let x = &self.setup.data.two_theta;
        let step = (x[x.len() - 1] - x[0]) / (x.len() - 1) as f64;
        (0.1 * step).powi(2) / (8.0 * std::f64::consts::LN_2)
    }

    fn profile(&self, params: &Params, peaks: &Peaks) -> Result<Accumulation, EngineError> {
        let at = |i: usize| value(params, PROFILE[i].0);
        let coefficients = width_coefficients(params)?;
        let floor = self.variance_floor();
        let widths: Vec<Widths> = peaks
            .position
            .iter()
            .map(|&p| Widths::new(coefficients, p, floor))
            .collect();
        let count = peaks.position.len();
        let zeros = vec![0.0; count];
        let mut by_variance = Vec::with_capacity(WIDTHS * count);
        let mut by_lorentzian = Vec::with_capacity(WIDTHS * count);
        for i in 0..WIDTHS {
            by_variance.extend(
                widths
                    .iter()
                    .map(|w| w.variance_row.get(i).copied().unwrap_or(0.0)),
            );
            by_lorentzian.extend(
                widths
                    .iter()
                    .map(|w| i.checked_sub(3).map_or(0.0, |i| w.lorentzian_row[i])),
            );
        }
        let contributions = OwnedCwContributions::new(
            count,
            WIDTHS,
            OwnedCwContributionArrays {
                gaussian_variance_deg2: widths.iter().map(|w| w.variance).collect(),
                lorentzian_fwhm_deg: widths
                    .iter()
                    .zip(&peaks.width)
                    .map(|(w, line)| w.lorentzian + line)
                    .collect(),
                intensity_multiplier: vec![1.0; count],
                d_gaussian_variance_d_position: widths.iter().map(|w| w.d_variance).collect(),
                d_lorentzian_fwhm_d_position: widths
                    .iter()
                    .zip(&peaks.d_width)
                    .map(|(w, line)| w.d_lorentzian + line)
                    .collect(),
                d_intensity_multiplier_d_position: zeros,
                d_gaussian_variance_d_parameters: by_variance,
                d_lorentzian_fwhm_d_parameters: by_lorentzian,
                d_intensity_multiplier_d_parameters: vec![0.0; WIDTHS * count],
            },
        )
        .map_err(upstream)?;
        let geometry = match self.setup.axial {
            Some(_) => Some(FcjGeometry {
                sample_over_radius: at(5)?,
                detector_over_radius: at(6)?,
            }),
            None => None,
        };
        accumulate_cw_contributions_with_accuracy(
            GridView::new(&self.nodes.x).map_err(upstream)?,
            &peaks.position,
            &peaks.intensity,
            ConstantWavelengthInstrument {
                wavelength_angstrom: self.setup.wavelength(),
                u_deg2: 0.0,
                v_deg2: 0.0,
                w_deg2: floor,
                x_deg: 0.0,
                y_deg: 0.0,
            },
            contributions.as_view(),
            geometry,
            SupportPolicy::FwhmMultiple(SUPPORT_FWHM),
            ProfileAccuracy::default(),
            geometry.is_some(),
            execution(),
        )
        .map(|fine| self.nodes.mean_profile(fine))
        .map_err(upstream)
    }

    /// Chebyshev polynomials of the first kind over the measured range.
    fn chebyshev(&self, order: usize) -> Vec<f64> {
        let [low, high] = self.nodes.range;
        let values = self.nodes.x.iter().map(|x| {
            let t: f64 = (2.0 * x - low - high) / (high - low);
            (order as f64 * t.clamp(-1.0, 1.0).acos()).cos()
        });
        self.nodes.mean(values.collect())
    }

    /// The pattern at `params` and its derivatives by `wanted`.
    pub fn evaluate(
        &self,
        params: &Params,
        intensities: &Intensities,
        wanted: &[String],
    ) -> Result<Evaluation, EngineError> {
        let points = self.setup.data.two_theta.len();
        let mut spacings = Vec::new();
        let mut d_spacings = Vec::new();
        let mut structures = Vec::new();
        for (p, phase) in self.phases.iter().enumerate() {
            let (d, derivatives) = spacing(phase, &self.lattice_values(p, params)?)?;
            if matches!(intensities, Intensities::Structure) {
                structures.push(self.structure(p, &d, params)?);
            }
            spacings.push(d);
            d_spacings.push(derivatives);
        }
        let peaks = self.peaks(params, &spacings, &structures, intensities)?;
        let profile = self.profile(params, &peaks)?;
        let local = &profile.derivatives.local;
        let samples = |peak: usize| {
            let active = local.offsets[peak]..local.offsets[peak + 1];
            (
                local.starts[peak],
                &local.values[2 * active.start..2 * active.end],
            )
        };

        let mut background = vec![0.0; points];
        for i in 0..self.setup.background_terms {
            let coefficient = value(params, &format!("pattern/background/{i}"))?;
            for (b, t) in background.iter_mut().zip(self.chebyshev(i)) {
                *b += coefficient * t;
            }
        }
        let y = profile
            .y
            .iter()
            .zip(&background)
            .map(|(p, b)| p + b)
            .collect();

        // Derivatives of |F|² (times multiplicity) by one structural parameter.
        let structural = |p: usize, r: usize, slot: Slot| -> f64 {
            let phase = &self.phases[p];
            let count = phase.hkl.len();
            let layout = P1ParameterLayout {
                site_count: phase.sites.len(),
            };
            let row = |parameter: usize| structures[p].derivatives[parameter * count + r];
            match slot {
                Slot::Coordinate(_, s, k) => (0..3)
                    .map(|axis| {
                        phase.sites[s].directions[k].1[axis] * row(layout.coordinate(s, axis))
                    })
                    .sum(),
                Slot::Occupancy(_, s) => row(layout.occupancy(s)),
                Slot::UIso(_, s) => row(layout.u_iso(s)),
                _ => 0.0,
            }
        };
        // The cell enters |F|² only through sin θ/λ = 1/(2d), via f and the displacement factor.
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
        let accumulate = |of: usize, chain: &dyn Fn(usize, usize, usize) -> (f64, f64)| {
            let mut values = vec![0.0; points];
            for (peak, &(p, r)) in peaks.owner.iter().enumerate() {
                if of != usize::MAX && of != p {
                    continue;
                }
                let (d_intensity, d_position) = chain(peak, p, r);
                if d_intensity == 0.0 && d_position == 0.0 {
                    continue;
                }
                let (start, samples) = samples(peak);
                for (v, s) in values[start..].iter_mut().zip(samples.as_chunks::<2>().0) {
                    *v += d_intensity * s[0] + d_position * s[1];
                }
            }
            values
        };
        let entries = wanted
            .iter()
            .map(|name| {
                self.entries
                    .get(name)
                    .map(|e| e.slot)
                    .ok_or_else(|| EngineError::UnknownParameter(name.clone()))
            })
            .collect::<Result<Vec<_>, _>>()?;
        let columns = execution().map_ordered(entries.len(), 2, |w| {
            let slot = entries[w];
            let values = match slot {
                Slot::Profile(i) => {
                    let global = profile
                        .derivatives
                        .global
                        .as_ref()
                        .expect("instrument rows");
                    // PhaseSmith's own five widths, the axial pair if any, then ours.
                    let row = match (i < WIDTHS, self.setup.axial) {
                        (true, Some(_)) => i + WIDTHS + 2,
                        (true, None) => i + WIDTHS,
                        (false, _) => i,
                    };
                    global.values[row * points..(row + 1) * points].to_vec()
                }
                Slot::Zero => accumulate(usize::MAX, &|_, _, _| (0.0, 1.0)),
                Slot::Displacement => accumulate(usize::MAX, &|peak, _, _| {
                    (0.0, peaks.d_position_d_displacement[peak])
                }),
                Slot::Background(i) => self.chebyshev(i),
                Slot::Scale(p) => accumulate(p, &|peak, _, _| {
                    (peaks.factor[peak] * peaks.strength[peak], 0.0)
                }),
                Slot::Lattice(p, j) => {
                    let independent = self.phases[p].lattice_names.len();
                    let count = self.phases[p].hkl.len();
                    accumulate(p, &|peak, p, r| {
                        let d_spacing = d_spacings[p][r * independent + j];
                        let structure = match intensities {
                            Intensities::Structure => (0..6)
                                .map(|c| {
                                    lattice_jacobians[p][c * independent + j]
                                        * structures[p].derivatives[c * count + r]
                                })
                                .sum(),
                            Intensities::Extracted(_) => 0.0,
                        };
                        (
                            peaks.scale[p]
                                * (peaks.d_factor_d_spacing[peak]
                                    * d_spacing
                                    * peaks.strength[peak]
                                    + peaks.factor[peak] * structure),
                            peaks.d_position_d_spacing[peak] * d_spacing,
                        )
                    })
                }
                Slot::Coordinate(p, ..) | Slot::Occupancy(p, _) | Slot::UIso(p, _) => {
                    accumulate(p, &|peak, p, r| {
                        (
                            peaks.scale[p] * peaks.factor[peak] * structural(p, r, slot),
                            0.0,
                        )
                    })
                }
            };
            Column { start: 0, values }
        });

        let mut reflections = Vec::new();
        if matches!(intensities, Intensities::Extracted(_)) {
            let count = self.reflection_count();
            let mut owned = vec![Vec::new(); count];
            for (peak, &(p, r)) in peaks.owner.iter().enumerate() {
                owned[self.phases[p].first + r].push(peak);
            }
            reflections = execution().map_ordered(count, 2, |k| {
                let spans = owned[k].iter().map(|&peak| {
                    let (start, samples) = samples(peak);
                    (start, start + samples.len() / 2)
                });
                let start = spans.clone().map(|s| s.0).min().unwrap_or(0);
                let end = spans.map(|s| s.1).max().unwrap_or(0).max(start);
                let mut values = vec![0.0; end - start];
                for &peak in &owned[k] {
                    let (first, samples) = samples(peak);
                    for (v, s) in values[first - start..]
                        .iter_mut()
                        .zip(samples.as_chunks::<2>().0)
                    {
                        *v += peaks.factor[peak] * s[0];
                    }
                }
                Column { start, values }
            });
        }
        Ok(Evaluation {
            y,
            background,
            columns,
            reflections,
        })
    }
}

fn width_coefficients(params: &Params) -> Result<[f64; WIDTHS], EngineError> {
    let mut coefficients = [0.0; WIDTHS];
    for (coefficient, (name, _)) in coefficients.iter_mut().zip(PROFILE) {
        *coefficient = value(params, name)?;
    }
    Ok(coefficients)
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

    use super::*;
    use crate::{Line, Sampling, Weighting, calculate, initial_parameters};

    fn setup(sampling: Sampling) -> Setup {
        let points = if sampling == Sampling::Point {
            900
        } else {
            300
        };
        let two_theta: Vec<f64> = (0..points).map(|i| 12.0 + 0.04 * f64::from(i)).collect();
        let cif = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/general.cif");
        let line = |wavelength, weight, width| Line {
            wavelength,
            weight,
            width,
        };
        Setup {
            data: hrpd_io::Pattern {
                intensity: vec![100.0; two_theta.len()],
                two_theta,
                sigma: None,
            },
            sampling,
            weighting: Some(Weighting::Sqrt),
            lines: vec![line(1.5406, 1.0, 5.0e-4), line(1.5444, 0.5, 6.0e-4)],
            polarization: 0.55,
            axial: Some([0.02, 0.03]),
            radius_mm: Some(217.5),
            phases: vec![Phase::from_cif("g", &cif).unwrap()],
            background_terms: 3,
            max_iterations: 1,
        }
    }

    fn check(sampling: Sampling, intensities: &Intensities, structural: bool) {
        let setup = setup(sampling);
        let mut params = initial_parameters(&setup).unwrap();
        params.get_mut("g/scale").unwrap().value = 1.0;
        params.get_mut("pattern/displacement").unwrap().value = 0.1;
        params.get_mut("pattern/W").unwrap().value = 0.01;
        let model = Model::new(&setup)
            .unwrap()
            .with_reflections(&params)
            .unwrap();
        let ones = vec![100.0; model.reflection_count()];
        let intensities = match intensities {
            Intensities::Structure => Intensities::Structure,
            Intensities::Extracted(_) => Intensities::Extracted(&ones),
        };
        let mut failed = Vec::new();
        for name in params.keys() {
            if !structural && model.is_structural(name) {
                continue;
            }
            let wanted = [name.clone()];
            let analytic = model.evaluate(&params, &intensities, &wanted).unwrap();
            // The pattern is linear in the background, and small steps are lost in rounding.
            let step = match name.starts_with("pattern/background/") {
                true => 1.0,
                false => 1.0e-5 * params[name].value.abs().max(0.1),
            };
            let at = |sign: f64| {
                let mut moved = params.clone();
                moved.get_mut(name).unwrap().value += sign * step;
                model.evaluate(&moved, &intensities, &[]).unwrap().y
            };
            let (up, down) = (at(1.0), at(-1.0));
            let analytic = &analytic.columns[0].values;
            let numeric = up.iter().zip(&down).map(|(u, d)| (u - d) / (2.0 * step));
            let largest = analytic.iter().fold(0.0f64, |m, v| m.max(v.abs()));
            let worst = numeric
                .zip(analytic)
                .map(|(n, a)| (n - a).abs())
                .fold(0.0, f64::max);
            println!("{name:<24} {:.1e}", worst / largest);
            if worst.is_nan() || worst > 1.0e-3 * largest {
                failed.push(name.clone());
            }
        }
        assert!(failed.is_empty(), "{failed:?}");
    }

    /// Bins as wide as the data step, which is about half the FWHM.
    const BINS: Sampling = Sampling::Bins { width: 0.04 };

    #[test]
    fn structure_derivatives_match_finite_differences() {
        check(Sampling::Point, &Intensities::Structure, true);
    }

    #[test]
    fn extracted_derivatives_match_finite_differences() {
        check(Sampling::Point, &Intensities::Extracted(&[]), false);
    }

    #[test]
    fn binned_structure_derivatives_match_finite_differences() {
        check(BINS, &Intensities::Structure, true);
    }

    #[test]
    fn binned_extracted_derivatives_match_finite_differences() {
        check(BINS, &Intensities::Extracted(&[]), false);
    }

    /// One LaB6 line at a time against the mean of 500 points per bin.
    #[test]
    fn binned_profile_is_the_mean_over_the_bin() {
        const FINE: usize = 500;
        const FWHM: f64 = 0.01;
        let cif = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/LaB6.cif");
        let phase = Phase::from_cif("g", &cif).unwrap();
        let on_grid = |two_theta: Vec<f64>, sampling, axial| Setup {
            data: hrpd_io::Pattern {
                intensity: vec![1.0; two_theta.len()],
                two_theta,
                sigma: None,
            },
            lines: vec![Line::sharp(0.62)],
            radius_mm: None,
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
                            (name.clone(), crate::Param { value, state })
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
