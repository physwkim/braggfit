//! The calculated pattern and its derivatives, shared by Rietveld and Le Bail refinement.

use std::collections::BTreeMap;
use std::sync::OnceLock;

use phasesmith_crystallography::{
    P1ParameterLayout, PreparedXrayScattering, StructureFactorBatchView,
    calculate_powder_structure_factor_selected_with_context,
};
use phasesmith_execution::ExecutionContext;
use phasesmith_workflows::{
    LatticeBounds, LatticeParameterization, LatticeReflectionDomain, SiteCoordinateModel,
    cw_lattice_geometry,
};

use crate::model::{Line, Params, Phase, Setup, State, cell_array};
use crate::sampling::{self, Nodes};
use crate::terms::{
    Condition, Effect, Factor, Parameter, Peaks as ShapePeaks, Profile, PseudoVoigt, Ray, Shape,
    Terms, Widths,
};
use crate::{EngineError, upstream};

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
    /// Index in [`Terms::parameters`].
    Term(usize),
    /// Index in [`Shape::parameters`].
    Shape(usize),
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
    terms: Terms,
    shape: Box<dyn Shape>,
    entries: BTreeMap<String, Entry>,
    nodes: Nodes,
    dense: Dense,
}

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

/// The values of the parameters of [`Terms`] and [`Shape`], in their order.
struct Values {
    terms: Vec<f64>,
    shape: Vec<f64>,
}

/// One line at its observed place.
struct Placed {
    /// At the Bragg angle.
    ray: Ray,
    shift: Effect,
    position: f64,
}

/// Variance (deg²) of a Gaussian a tenth of the mean step wide, far below what the data can show.
fn variance_floor(setup: &Setup) -> f64 {
    let x = &setup.data.two_theta;
    let step = (x[x.len() - 1] - x[0]) / (x.len() - 1) as f64;
    (0.1 * step).powi(2) / (8.0 * std::f64::consts::LN_2)
}

#[derive(Default)]
struct Peaks {
    position: Vec<f64>,
    intensity: Vec<f64>,
    widths: Vec<Widths>,
    shift: Vec<Effect>,
    /// Phase and reflection within it.
    owner: Vec<(usize, usize)>,
    /// The peak area is phase scale × factor × strength, where strength is multiplicity
    /// times |F|², or the extracted intensity at unit scale.
    factor: Vec<Factor>,
    strength: Vec<f64>,
    /// One per phase.
    scale: Vec<f64>,
    /// Of the Bragg angle 2θ (degrees).
    d_bragg_d_spacing: Vec<f64>,
}

/// One line over the angles the profile shape spreads it.
struct Arc {
    position: f64,
    end: f64,
    fwhm: f64,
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
        let floor = variance_floor(setup);
        let terms = Terms::new(setup, floor);
        let shape: Box<dyn Shape> = Box::new(PseudoVoigt {
            floor,
            wavelength: setup.wavelength(),
            axial: setup.axial,
        });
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
            add(parameter.name.clone(), Slot::Term(i), parameter.default);
        }
        for (i, parameter) in shape.parameters().into_iter().enumerate() {
            add(parameter.name, Slot::Shape(i), parameter.default);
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
        if let Some(name) = twice {
            return Err(EngineError::Unsupported(format!(
                "two parameters are named {name}"
            )));
        }
        Ok(Self {
            setup,
            phases,
            terms,
            shape,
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

    fn values(&self, params: &Params) -> Result<Values, EngineError> {
        let all = |parameters: &[Parameter]| {
            let names = parameters.iter().map(|p| value(params, &p.name));
            names.collect::<Result<Vec<_>, _>>()
        };
        Ok(Values {
            terms: all(&self.terms.parameters)?,
            shape: all(&self.shape.parameters())?,
        })
    }

    /// Limits the fit must respect: the lattice range the reflections were generated for, and
    /// what the terms and the shape declare.
    pub fn limits(&self, name: &str, params: &Params) -> Result<[f64; 2], EngineError> {
        Ok(match self.entries.get(name).map(|e| e.slot) {
            Some(Slot::Lattice(p, j)) => {
                let bounds = self.lattice_bounds(p, params)?;
                [bounds.lower()[j], bounds.upper()[j]]
            }
            Some(Slot::Term(i)) => self.terms.parameters[i].limits,
            Some(Slot::Shape(i)) => self.shape.parameters()[i].limits,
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
        self.check_conditions(params)?;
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
        let values = self.values(params)?;
        let mut first = 0;
        for p in 0..self.phases.len() {
            let (d, _) = spacing(&self.phases[p], &self.lattice_values(p, params)?)?;
            let cell = self.cell(p, params)?;
            let keep: Vec<bool> = (0..d.len())
                .map(|r| {
                    self.ray(p, r, cell, self.setup.lines[0], d[r])
                        .and_then(|ray| self.place(ray, &values))
                        .is_some_and(|t| t.position >= x[0] && t.position <= x[x.len() - 1])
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

    /// a, b, c (Å) and α, β, γ (degrees).
    fn cell(&self, phase: usize, params: &Params) -> Result<[f64; 6], EngineError> {
        let values = self.lattice_values(phase, params)?;
        let cell = self.phases[phase].lattice.to_cell(&values);
        Ok(cell_array(&cell.map_err(upstream)?))
    }

    /// Reflection `r` of phase `p` at its Bragg angle; `None` when Bragg's law has no solution.
    fn ray(&self, p: usize, r: usize, cell: [f64; 6], line: Line, d: f64) -> Option<Ray> {
        let sine = line.wavelength / (2.0 * d);
        (sine < 1.0).then(|| Ray {
            phase: p,
            hkl: self.phases[p].hkl[r],
            cell,
            line,
            two_theta: (2.0 * sine.asin()).to_degrees(),
        })
    }

    /// `None` where the profile shape is not defined.
    fn place(&self, ray: Ray, values: &Values) -> Option<Placed> {
        let shift = self.terms.shift(&ray, &values.terms);
        let position = ray.two_theta + shift.value;
        let inside = position > 0.0 && position < 180.0;
        (inside && self.shape.end(position, &values.shape).is_some()).then_some(Placed {
            ray,
            shift,
            position,
        })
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
        let mut peaks = Peaks::default();
        let at = self.values(params)?;
        let reference = self.setup.lines[0];
        for (p, spacings) in d.iter().enumerate() {
            let name = &self.setup.phases[p].name;
            let cell = self.cell(p, params)?;
            let scale = match intensities {
                Intensities::Structure => value(params, &format!("{name}/scale"))?,
                Intensities::Extracted(_) => 1.0,
            };
            peaks.scale.push(scale);
            for (l, &line) in self.setup.lines.iter().enumerate() {
                let weight = line.weight / reference.weight;
                for (r, &d) in spacings.iter().enumerate() {
                    let placed = self
                        .ray(p, r, cell, line, d)
                        .and_then(|ray| self.place(ray, &at));
                    let Some(placed) = placed else {
                        continue;
                    };
                    let Placed {
                        ray,
                        shift,
                        position,
                    } = placed;
                    let tan = |two_theta: f64| (0.5 * two_theta).to_radians().tan();
                    let factor = match intensities {
                        Intensities::Structure => self.terms.intensity(&ray, &at.terms),
                        // The unknown is the reference line's own area, whatever the terms are.
                        Intensities::Extracted(_) if l == 0 => self.terms.unit(),
                        Intensities::Extracted(_) => {
                            let Some(own) = self.ray(p, r, cell, reference, d) else {
                                continue;
                            };
                            let slope = tan(own.two_theta) / tan(ray.two_theta);
                            self.terms
                                .intensity(&ray, &at.terms)
                                .relative_to(self.terms.intensity(&own, &at.terms), slope)
                        }
                    }
                    .scaled(weight);
                    let strength = match intensities {
                        Intensities::Structure => structures[p].intensity[r],
                        Intensities::Extracted(values) => values[self.phases[p].first + r],
                    };
                    peaks
                        .d_bragg_d_spacing
                        .push((-2.0 * tan(ray.two_theta) / d).to_degrees());
                    let shifted = Ray {
                        two_theta: position,
                        ..ray
                    };
                    peaks.widths.push(self.terms.widths(&shifted, &at.terms));
                    peaks.position.push(position);
                    peaks.shift.push(shift);
                    peaks.intensity.push(scale * factor.effect.value * strength);
                    peaks.strength.push(strength);
                    peaks.owner.push((p, r));
                    peaks.factor.push(factor);
                }
            }
        }
        Ok(peaks)
    }

    pub fn conditions(&self) -> Vec<Condition> {
        self.terms.conditions()
    }

    /// Several nodes for the points near a line, `margin` FWHM included.
    fn dense(&self, params: &Params, margin: f64) -> Result<Dense, EngineError> {
        let sampling = self.setup.sampling;
        let x = &self.setup.data.two_theta;
        let arcs = self.arcs(params)?;
        let narrowest = arcs
            .iter()
            .map(|arc| arc.fwhm)
            .fold(f64::INFINITY, f64::min);
        let mut dense = Dense {
            count: sampling::count(sampling, narrowest)?,
            points: vec![false; x.len()],
        };
        if dense.count > 1 {
            for line in arcs {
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
        let values = self.values(params)?;
        let mut arcs = Vec::new();
        for (p, phase) in self.phases.iter().enumerate() {
            let (d, _) = spacing(phase, &self.lattice_values(p, params)?)?;
            let cell = self.cell(p, params)?;
            for &line in &self.setup.lines {
                for (r, &d) in d.iter().enumerate() {
                    let placed = self
                        .ray(p, r, cell, line, d)
                        .and_then(|ray| self.place(ray, &values));
                    let Some(Placed { ray, position, .. }) = placed else {
                        continue;
                    };
                    let shifted = Ray {
                        two_theta: position,
                        ..ray
                    };
                    let widths = self.terms.widths(&shifted, &values.terms);
                    arcs.push(Arc {
                        position,
                        end: self
                            .shape
                            .end(position, &values.shape)
                            .expect("placed where the shape is defined"),
                        fwhm: self.shape.fwhm(&widths)?,
                    });
                }
            }
        }
        Ok(arcs)
    }

    /// What the shape has to say about the line in the data that it spreads the most.
    pub fn shape_warning(&self, params: &Params) -> Result<Option<String>, EngineError> {
        let x = &self.setup.data.two_theta;
        let inside = x[0]..=x[x.len() - 1];
        let widest = self
            .arcs(params)?
            .into_iter()
            .filter(|arc| inside.contains(&arc.position))
            .map(|arc| ((arc.end - arc.position).abs() / arc.fwhm, arc.position))
            .max_by(|a, b| a.0.total_cmp(&b.0));
        Ok(widest.and_then(|(span, position)| self.shape.warning(span, position)))
    }

    /// Reject parameters that break a condition of a term.
    pub fn check_conditions(&self, params: &Params) -> Result<(), EngineError> {
        for condition in self.conditions() {
            let mut total = condition.offset + condition.slack;
            for (name, c) in &condition.terms {
                total += c * value(params, name)?;
            }
            if total < 0.0 {
                return Err(EngineError::Unsupported(condition.broken));
            }
        }
        Ok(())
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
        let broadening: Vec<usize> = (0..self.terms.parameters.len())
            .filter(|&i| {
                peaks.widths.iter().any(|w| {
                    w.variance.by_parameters[i] != 0.0 || w.lorentzian.by_parameters[i] != 0.0
                })
            })
            .collect();
        let Profile {
            accumulation,
            broadening: first_broadening,
            own: first_own,
        } = self.shape.profile(
            &self.nodes.x,
            &ShapePeaks {
                position: &peaks.position,
                intensity: &peaks.intensity,
                widths: &peaks.widths,
                broadening: &broadening,
            },
            &self.values(params)?.shape,
        )?;
        let profile = self.nodes.mean_profile(accumulation);
        let global = |row: usize| {
            let rows = &profile.derivatives.global;
            let values = &rows.as_ref().expect("instrument rows").values;
            &values[row * points..(row + 1) * points]
        };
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
                Slot::Term(i) => {
                    let mut values = accumulate(usize::MAX, &|peak, p, _| {
                        let factor = peaks.factor[peak].effect.by_parameters[i];
                        (
                            peaks.scale[p] * peaks.strength[peak] * factor,
                            peaks.shift[peak].by_parameters[i],
                        )
                    });
                    if let Some(row) = broadening.iter().position(|&b| b == i) {
                        for (v, width) in values.iter_mut().zip(global(first_broadening + row)) {
                            *v += width;
                        }
                    }
                    values
                }
                Slot::Shape(i) => global(first_own + i).to_vec(),
                Slot::Background(i) => self.chebyshev(i),
                Slot::Scale(p) => accumulate(p, &|peak, _, _| {
                    (peaks.factor[peak].effect.value * peaks.strength[peak], 0.0)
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
                        let factor = &peaks.factor[peak];
                        let d_bragg = peaks.d_bragg_d_spacing[peak] * d_spacing;
                        let d_factor = (0..6)
                            .map(|c| lattice_jacobians[p][c * independent + j] * factor.by_cell[c])
                            .sum::<f64>()
                            + factor.effect.by_two_theta * d_bragg;
                        (
                            peaks.scale[p]
                                * (d_factor * peaks.strength[peak]
                                    + factor.effect.value * structure),
                            d_bragg * (1.0 + peaks.shift[peak].by_two_theta),
                        )
                    })
                }
                Slot::Coordinate(p, ..) | Slot::Occupancy(p, _) | Slot::UIso(p, _) => {
                    accumulate(p, &|peak, p, r| {
                        (
                            peaks.scale[p]
                                * peaks.factor[peak].effect.value
                                * structural(p, r, slot),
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
                        *v += peaks.factor[peak].effect.value * s[0];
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

fn value(params: &Params, name: &str) -> Result<f64, EngineError> {
    params
        .get(name)
        .map(|p| p.value)
        .ok_or_else(|| EngineError::UnknownParameter(name.to_owned()))
}

#[cfg(test)]
mod tests {
    use std::path::Path;
    use std::sync::Arc;

    use super::*;
    use crate::made::Made;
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
            terms: vec![Arc::new(Made)],
        }
    }

    fn check(sampling: Sampling, intensities: &Intensities, structural: bool) {
        let setup = setup(sampling);
        let mut params = initial_parameters(&setup).unwrap();
        params.get_mut("g/scale").unwrap().value = 1.0;
        params.get_mut("pattern/displacement").unwrap().value = 0.1;
        params.get_mut("pattern/W").unwrap().value = 0.01;
        params.get_mut("g/made/k").unwrap().value = 0.3;
        params.get_mut("g/made/shift").unwrap().value = 0.02;
        params.get_mut("g/made/s").unwrap().value = 0.01;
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
