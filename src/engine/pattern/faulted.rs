//! A phase whose layers follow each other with faults. It has no reflections: the points of a grid
//! of 1/d take their place, each a line of its own, with the index 0 0 k for 1/d = k steps.

use std::f64::consts::PI;

use super::*;
use crate::engine::SizeShape;
use crate::engine::extinction::volume;
use crate::engine::faults::{FACTOR_STEP, Factor, Factors, Grid, Powder, Rods, Stacking, Which};
use crate::engine::stacked::{Column, Sites, StackCount, StackModel, StackTexture, Stacked};

/// Grid steps over the narrowest line (FWHM). [`crate::engine::faults::Powder`] needs five.
const FINENESS: f64 = 8.0;
const MOST_POINTS: f64 = 200_000.0;
/// Points along all rods at which a fixed number of layers is summed: of a hundred thousand a
/// second and thread, and so of a second or two a step of a fit, and of the better part of a minute.
const SLOW_ROD_POINTS: f64 = 1.0e6;
const MOST_ROD_POINTS: f64 = 2.0e7;
/// A point of a stack in a given order goes through all its layers: so many of those take a few
/// seconds and a minute.
const SLOW_ROD_LAYERS: f64 = 4.0e8;
const MOST_ROD_LAYERS: f64 = 7.0e9;
/// Where the width of a line is looked at.
const PROBES: usize = 64;
/// sin θ/λ (Å⁻¹): that of an ion for electrons has no value at zero.
const LEAST_S: f64 = 1.0e-3;

/// Of a phase with faults.
pub(super) struct StackedModel {
    pub(super) model: StackModel,
    /// Å⁻¹, once the reflections are chosen.
    pub(super) step: f64,
    /// Of a number of layers that takes long.
    pub(super) slow: Option<String>,
}

/// The phase and the name of a correction that acts on a reflection by its indices or its direction.
fn by_reflection(term: &TermSpec) -> Option<(usize, &'static str)> {
    match term {
        TermSpec::Size {
            shape: SizeShape::Harmonics(0),
            extra,
            ..
        } if extra.is_empty() => None,
        TermSpec::Size { phase, .. } => Some((*phase, "a size by direction")),
        TermSpec::March { phase, .. }
        | TermSpec::TextureMixture { phase, .. }
        | TermSpec::Harmonics { phase, .. } => Some((
            *phase,
            "a texture by direction; the normals of the layers have theirs as `texture` of the stack",
        )),
        TermSpec::Oriented { phase, .. } => Some((*phase, "an orientation")),
        TermSpec::Extinction { phase, .. } | TermSpec::BeckerCoppens { phase, .. } => {
            Some((*phase, "extinction"))
        }
        TermSpec::HklFactors { phase, .. } => Some((*phase, "factors by reflection")),
        TermSpec::HklShifts { phase, .. } => Some((*phase, "shifts by reflection")),
        TermSpec::Turbostratic { phase, .. } => Some((*phase, "a turbostratic stack beside it")),
        TermSpec::Single { phase, .. } | TermSpec::MagneticLines { phase } => {
            Some((*phase, "widths of single reflections"))
        }
        TermSpec::SmallestSpacing { phase, .. }
        | TermSpec::SmallestMagneticSpacing { phase, .. }
        | TermSpec::SmallestSatelliteSpacing { phase, .. } => {
            Some((*phase, "a smallest spacing of its own"))
        }
        TermSpec::SatelliteSize { phase } => Some((*phase, "a size of satellites")),
        TermSpec::CorrelatedStrain { phase, .. }
        | TermSpec::DirectedStrain { phase, .. }
        | TermSpec::HarmonicStrain { phase, .. } => Some((*phase, "a strain by direction")),
        TermSpec::OverallDisplacement { phase, .. } => {
            Some((*phase, "an overall displacement parameter"))
        }
        // By name, so that a new correction does not compile until it is decided here.
        TermSpec::Capillary { .. }
        | TermSpec::LineAbsorption { .. }
        | TermSpec::LineThickness { .. }
        | TermSpec::Plate { .. }
        | TermSpec::FixedIncidence { .. }
        | TermSpec::Transmission { .. }
        | TermSpec::Film { .. }
        | TermSpec::VariableSlit
        | TermSpec::Overflow { .. }
        | TermSpec::Lorentz { .. }
        | TermSpec::LeastMeasured { .. }
        | TermSpec::HeldBackground { .. }
        | TermSpec::IntensityCurve { .. }
        | TermSpec::PhaseShift { .. }
        | TermSpec::PhaseZero { .. }
        | TermSpec::ModeAmplitudes { .. }
        | TermSpec::MagneticDomains { .. }
        | TermSpec::Roughness { .. }
        | TermSpec::Pitschke { .. }
        | TermSpec::Wavelength
        | TermSpec::LineWavelength { .. }
        | TermSpec::LineRatio { .. }
        | TermSpec::LineWidths { .. }
        | TermSpec::PhaseLineWidths { .. }
        | TermSpec::Offset { .. }
        | TermSpec::Strain { .. }
        | TermSpec::ResolutionFile { .. }
        | TermSpec::TimeOfFlight(_)
        | TermSpec::EnergyDispersive(_)
        | TermSpec::Intensities(_)
        | TermSpec::PairDistribution(_) => None,
    }
}

/// The factors of the atoms of the layers at sin θ/λ.
trait FactorsAt: Fn(&[f64]) -> Result<Factors, String> {}
impl<F: Fn(&[f64]) -> Result<Factors, String>> FactorsAt for F {}

impl StackedModel {
    pub(super) fn new(
        phase: &Phase,
        lattice: &Lattice,
        setup: &Setup,
    ) -> Result<Option<Self>, EngineError> {
        let Some(own) = &phase.faults else {
            return Ok(None);
        };
        let is_list =
            |term: &Shared<dyn Term>| matches!(term.spec(), Some(TermSpec::Intensities(_)));
        let has = [
            (phase.lebail, "intensities that are extracted"),
            (phase.intensities.is_some(), "given intensities"),
            (phase.magnetic.is_some(), "a magnetic structure"),
            (phase.modulated.is_some(), "a modulated structure"),
            (!phase.shells.is_empty(), "atoms spread over a shell"),
            (setup.terms.iter().any(is_list), "a list of intensities"),
        ];
        let what = has.iter().find(|(has, _)| *has).map(|(_, what)| *what);
        let place = setup
            .phases
            .iter()
            .position(|other| other.name == phase.name);
        let mut terms = setup.terms.iter().filter_map(|term| term.spec());
        let what = what.or_else(|| {
            terms.find_map(|term| {
                let (of, what) = by_reflection(&term)?;
                (Some(of) == place).then_some(what)
            })
        });
        if let Some(what) = what {
            return Err(unsupported(format!(
                "{}: a phase with stacking faults has no reflections, and so cannot have {what}",
                phase.name
            )));
        }
        let model = StackModel::new(own, phase, lattice.space_group())?;
        // Of the layers alone, so that a stack that cannot be is refused before it is calculated.
        let count = phase.atoms().len();
        let sites = Sites {
            xyz: &vec![[0.0; 3]; count],
            occupancy: &vec![1.0; count],
            displacements: &vec![Displacement::Isotropic(0.0); count],
        };
        let stacking = model.stacking(own, [5.0, 5.0, 5.0, 90.0, 90.0, 90.0], &sites);
        let grid = Grid {
            start: 0.1,
            step: 1.0e-3,
            count: 2,
            factors: FACTOR_STEP,
        };
        let atoms = model.sites().concat().len();
        let nothing = Factor {
            value: [0.0; 2],
            slope: [0.0; 2],
        };
        let factors = |s: &[f64]| Ok(vec![vec![nothing; atoms]; s.len()]);
        Rods::new(&stacking, grid, &factors, &[])
            .map(|_| ())
            .and_then(|()| own.average_crystal(phase.cell()).map(|_| ()))
            .map_err(|why| unsupported(format!("{}: {why}", phase.name)))?;
        Ok(Some(Self {
            model,
            step: 0.0,
            slow: None,
        }))
    }
}

/// Gives every point of a rod the density of the normals of the layers that it needs, and returns
/// the slopes by the coefficient of March. A rod that has a width is taken at its middle.
fn lean(
    part: &mut Powder,
    (aside, by_wanted): (f64, Vec<f64>),
    grid: Grid,
    texture: StackTexture,
) -> Vec<f64> {
    let mut by_march = vec![0.0; part.strength.len()];
    for (at, by_march) in by_march.iter_mut().enumerate() {
        let own = (grid.start + grid.step * at as f64).powi(2);
        let square = 1.0 - aside / own;
        let Some([value, by_square, by_r]) = texture.axis.march(square.max(0.0), texture.march)
        else {
            continue;
        };
        let strength = part.strength[at];
        let by_aside = if square > 0.0 { -by_square / own } else { 0.0 };
        for (slopes, moved) in part.slopes.iter_mut().zip(&by_wanted) {
            slopes[at] = value * slopes[at] + strength * by_aside * moved;
        }
        *by_march = strength * by_r;
        part.strength[at] = value * strength;
    }
    by_march
}

/// Label and element of the atoms of each content.
pub(crate) type Labels = Vec<Vec<[String; 2]>>;

impl Model<'_> {
    pub(crate) fn stack_of(
        &self,
        phase: &str,
        params: &Params,
    ) -> Result<(usize, Stacked), EngineError> {
        let p = self.setup.phases.iter().position(|own| own.name == phase);
        let p = p.ok_or_else(|| unsupported(format!("no phase {phase}")))?;
        let own = self.stacked(p, params)?;
        let own = own.ok_or_else(|| unsupported(format!("{phase} has no layers with faults")))?;
        Ok((p, own))
    }

    /// With the values of `params`, and the cell.
    pub(crate) fn stack_at(
        &self,
        phase: &str,
        params: &Params,
    ) -> Result<(Stacked, [f64; 6]), EngineError> {
        let (p, own) = self.stack_of(phase, params)?;
        Ok((own, self.cell(p, params)?))
    }

    pub(crate) fn stack_intensities(
        &self,
        phase: &str,
        params: &Params,
        count: Option<&StackCount>,
        points: &[[f64; 3]],
    ) -> Result<Vec<f64>, EngineError> {
        let (p, mut own) = self.stack_of(phase, params)?;
        if let Some(count) = count {
            own.count = count.clone();
        }
        // The strongest line stands for all.
        let (stacking, factors) = self.scattering(p, &own, params, &self.phases[p].anomalous[0])?;
        let refuse = |why: String| unsupported(format!("{phase}: {why}"));
        let geometry = unit_cell(stacking.cell).geometry().map_err(upstream)?;
        let lengths = crate::engine::displacement::reciprocal_lengths(&geometry);
        let far = |hkl: &[f64; 3]| {
            let parts = hkl.iter().zip(lengths);
            parts.map(|(h, own)| h.abs() * own).sum::<f64>()
        };
        let top = points.iter().map(far).fold(0.0, f64::max);
        if !top.is_finite() {
            return Err(refuse("the points must be numbers".into()));
        }
        let grid = Grid {
            start: LEAST_S,
            step: top.max(LEAST_S),
            count: 2,
            factors: self.factor_step(p),
        };
        let rods = Rods::new(&stacking, grid, &factors, &[]).map_err(refuse)?;
        let parts: Vec<&[[f64; 3]]> = points.chunks(256).collect();
        let found = execution().map_ordered(parts.len(), 2, |i| {
            let all = parts[i].iter();
            all.map(|hkl| rods.at(*hkl)[0]).collect::<Vec<_>>()
        });
        Ok(found.concat())
    }
}

impl Model<'_> {
    pub(super) fn stacked(
        &self,
        p: usize,
        params: &Params,
    ) -> Result<Option<Stacked>, EngineError> {
        let phase = &self.setup.phases[p];
        let Some(own) = &phase.faults else {
            return Ok(None);
        };
        let mut own = own.clone();
        let names = own.parameters().into_iter();
        let values: Vec<f64> = names
            .map(|(name, ..)| value(params, &format!("{}/{name}", phase.name)))
            .collect::<Result<_, _>>()?;
        own.set(&values);
        Ok(Some(own))
    }

    /// The step and the points of a phase with faults up to the angle `high`, from halfway below
    /// the first one in the data.
    pub(super) fn grid(
        &self,
        params: &Params,
        p: usize,
        (lines, high, shortest): (&[Line], f64, f64),
    ) -> Result<(f64, Vec<[i32; 3]>), EngineError> {
        let name = &self.setup.phases[p].name;
        let values = self.values(params)?;
        let cell = self.cell(p, params)?;
        let top = 2.0 * (0.5 * high).to_radians().sin() / shortest;
        let x = &self.setup.data.two_theta;
        let data = x[0]..=x[x.len() - 1];
        let place = |l: usize, line: Line, q: f64| {
            let kind = RayKind::default();
            self.ray(p, ([0.0; 3], kind), cell, (l, line), q.recip())
                .and_then(|ray| self.place(ray, &values))
        };
        let (mut first, mut narrowest) = (top, f64::INFINITY);
        let lines = match self.terms.bank() {
            Some(_) => self.lines(params)?,
            None => lines.to_vec(),
        };
        for (l, &line) in lines.iter().enumerate() {
            for n in 1..=PROBES * 8 {
                let q = top * n as f64 / (PROBES * 8) as f64;
                let Some(placed) = place(l, line, q) else {
                    continue;
                };
                let position = placed.position;
                if !data.contains(&position) {
                    continue;
                }
                first = first.min(q);
                if n % 8 != 0 {
                    continue;
                }
                let next = 1.0e-4 * q;
                let Some(moved) = place(l, line, q + next).map(|placed| placed.position) else {
                    continue;
                };
                if let Some(arc) = self.arc(placed, &values)? {
                    let width = arc.fwhm[0] + arc.fwhm[1];
                    narrowest = narrowest.min(0.5 * width * next / (moved - position).abs());
                }
            }
        }
        if narrowest.is_infinite() {
            return Ok((top, Vec::new()));
        }
        // Whatever the widths, one of a few steps, so that a small change of them leaves the grid.
        let step = (2.0 * (narrowest / FINENESS).log2()).floor();
        let step = (0.5 * step).exp2();
        let count = top / step;
        if count.is_nan() || count > MOST_POINTS {
            return Err(unsupported(format!(
                "{name}: the lines of a phase with stacking faults are {narrowest:.1e} Å⁻¹ wide in \
                 1/d, too narrow for a curve up to {top:.2} Å⁻¹; give the pattern the widths of the \
                 instrument"
            )));
        }
        let from = (0.5 * first / step).ceil().max(1.0) as i32;
        Ok((step, (from..=count as i32).map(|k| [0, 0, k]).collect()))
    }

    /// The curve of n layers along a rod has fringes n times finer than a layer, each of which is
    /// summed; one of a mean length has none.
    pub(super) fn slow_layers(
        &self,
        params: &Params,
        p: usize,
        (high, shortest): (f64, f64),
    ) -> Result<Option<String>, EngineError> {
        /// By half a fringe.
        const POINTS: f64 = 8.0;
        let Some(own) = self.stacked(p, params)? else {
            return Ok(None);
        };
        let count = match &own.count {
            StackCount::Exactly(count) => *count,
            StackCount::Layers(names) => names.len() as u32,
            StackCount::Transitions(steps) => steps.len() as u32 + 1,
            _ => return Ok(None),
        };
        let top = 2.0 * (0.5 * high).to_radians().sin() / shortest;
        let (volume, _) = volume(self.cell(p, params)?);
        let shifts = own.transitions.iter().map(|next| next.shift[2].abs());
        let cells = 2.0 / 3.0 * PI * top.powi(3) * volume;
        let points = 2.0 * POINTS * cells * f64::from(count) * shifts.fold(0.0, f64::max);
        let (work, slow, most) = match own.count {
            StackCount::Exactly(_) => (points, SLOW_ROD_POINTS, MOST_ROD_POINTS),
            _ => (points * f64::from(count), SLOW_ROD_LAYERS, MOST_ROD_LAYERS),
        };
        if work <= slow {
            return Ok(None);
        }
        let name = &self.setup.phases[p].name;
        let (why, instead) = match own.count {
            StackCount::Exactly(_) => (
                format!("{name}: stacks of exactly {count} layers"),
                format!(
                    "give {count} as the mean number of layers, which costs no more than a few"
                ),
            ),
            _ => (
                format!("{name}: {count} layers in a given order"),
                "take fewer of them".into(),
            ),
        };
        if work > most {
            return Err(unsupported(format!(
                "{why} would take a minute or more at every step of a fit; {instead}"
            )));
        }
        Ok(Some(format!(
            "{why} make a fit slow; if that is a bother, {instead}"
        )))
    }

    /// The layers as they are now.
    pub(crate) fn stack_content(
        &self,
        p: usize,
        own: &Stacked,
        params: &Params,
    ) -> Result<(Stacking, Labels), EngineError> {
        let (stacking, sites) = self.stacking(p, own, params)?;
        let atoms = self.setup.phases[p].atoms();
        let label = |site: &usize| {
            let own = &atoms[*site];
            [own.site_id.clone(), own.element_symbol.clone()]
        };
        let labels = sites.iter().map(|own| own.iter().map(label).collect());
        Ok((stacking, labels.collect()))
    }

    /// The layers as they are now, and by content the sites of their atoms.
    fn stacking(
        &self,
        p: usize,
        own: &Stacked,
        params: &Params,
    ) -> Result<(Stacking, Vec<Vec<usize>>), EngineError> {
        let stack = &self.phases[p].stack;
        let stack = stack
            .as_ref()
            .ok_or_else(|| unsupported("no layers".into()))?;
        let sites = Sites {
            xyz: &self.coordinates(p, params)?,
            occupancy: &self.site_values(p, params, "occ")?,
            displacements: &self.displacements(p, params)?,
        };
        let stacking = stack.model.stacking(own, self.cell(p, params)?, &sites);
        Ok((stacking, stack.model.sites()))
    }

    /// Over energies f′ and f″ jump at an edge, which must not be drawn out over more than a line.
    fn factor_step(&self, p: usize) -> f64 {
        let phase = &self.phases[p];
        let step = phase.stack.as_ref().map_or(0.0, |stack| stack.step);
        match phase.scattering {
            Scattering::EnergyDispersive(..) if step > 0.0 => step.min(FACTOR_STEP),
            _ => FACTOR_STEP,
        }
    }

    /// The layers as they are now, and the scattering factors of their atoms.
    fn scattering<'m>(
        &'m self,
        p: usize,
        own: &Stacked,
        params: &Params,
        anomalous: &'m [[f64; 2]],
    ) -> Result<(Stacking, impl FactorsAt + use<'m>), EngineError> {
        let phase = &self.phases[p];
        let (stacking, of_atoms) = self.stacking(p, own, params)?;
        let of_atoms: Vec<usize> = of_atoms.concat();
        let seen = self.last_peak(params)?;
        let factors = move |s: &[f64]| -> Result<Factors, String> {
            let s: Vec<f64> = s.iter().map(|s| s.max(LEAST_S)).collect();
            let all =
                (phase.amplitudes((&s, seen), anomalous)).map_err(|error| error.to_string())?;
            let at = |r: usize, site: usize| {
                let i = r * all.site_count + site;
                Factor {
                    value: [all.real[i], all.imag[i]],
                    slope: [all.d_real_d_s[i], all.d_imag_d_s[i]],
                }
            };
            Ok((0..s.len())
                .map(|r| of_atoms.iter().map(|&site| at(r, site)).collect())
                .collect())
        };
        Ok((stacking, factors))
    }

    /// The strengths at the points of the grid, with the slopes by the `asked` parameters alone.
    pub(super) fn faulted(
        &self,
        p: usize,
        (own, stack): (&Stacked, &StackedModel),
        params: &Params,
        asked: &[Slot],
        anomalous: &[[f64; 2]],
    ) -> Result<Structure, EngineError> {
        let phase = &self.phases[p];
        let points = phase.hkl.len();
        let sites = phase.sites.len();
        let layout = P1ParameterLayout { site_count: sites };
        let is_tensor = phase.sites.iter().any(|site| site.tensors.is_some());
        let mut structure = Structure {
            intensity: vec![0.0; points],
            derivatives: vec![0.0; (6 + 5 * sites) * points],
            by_tensor: vec![0.0; if is_tensor { 6 * sites * points } else { 0 }],
            by_fault: vec![0.0; own.parameters().len() * points],
            ..Structure::default()
        };
        let (Some([_, _, first]), Some([_, _, last])) = (phase.hkl.first(), phase.hkl.last())
        else {
            return Ok(structure);
        };
        let mut columns: Vec<Column> = Vec::new();
        for slot in asked {
            let of: Vec<Column> = match *slot {
                Slot::Lattice(of, _) if of == p => (0..6).map(Column::Cell).collect(),
                Slot::Coordinate(of, s, _) if of == p => {
                    (0..3).map(|axis| Column::Coordinate(s, axis)).collect()
                }
                Slot::Occupancy(of, s) if of == p => vec![Column::Occupancy(s)],
                Slot::UIso(of, s) if of == p => vec![Column::Isotropic(s)],
                Slot::UAniso(of, s, _) if of == p => (0..6).map(|c| Column::Tensor(s, c)).collect(),
                Slot::Fault(of, i) if of == p => vec![Column::Own(i)],
                _ => Vec::new(),
            };
            for column in of {
                if !columns.contains(&column) {
                    columns.push(column);
                }
            }
        }
        let (stacking, factors) = self.scattering(p, own, params, anomalous)?;
        let wanted = stack.model.wanted(own, &columns);
        let which: Vec<Which> = wanted.iter().map(|(which, _)| *which).collect();
        // Points between those that are kept are calculated too.
        let grid = Grid {
            start: f64::from(*first) * stack.step,
            step: stack.step,
            count: (last - first) as usize + 2,
            factors: self.factor_step(p),
        };
        let refuse = |why: String| unsupported(format!("{}: {why}", self.setup.phases[p].name));
        let rods = Rods::new(&stacking, grid, &factors, &which).map_err(refuse)?;
        let place: Vec<usize> = (phase.hkl.iter())
            .map(|[_, _, k]| (k - first) as usize)
            .collect();
        let parts = execution().map_ordered(rods.len(), 2, |i| {
            let mut part = rods.rod(i);
            let by_march = own
                .texture
                .map(|own| lean(&mut part, rods.aside(i), grid, own));
            (part, by_march)
        });
        let march = (own.march()).filter(|&i| columns.contains(&Column::Own(i)));
        for (part, by_march) in &parts {
            if let (Some(i), Some(slopes)) = (march, by_march) {
                let values = &mut structure.by_fault[i * points..][..points];
                for (sum, &at) in values.iter_mut().zip(&place) {
                    *sum += slopes[at];
                }
            }
            for (sum, &at) in structure.intensity.iter_mut().zip(&place) {
                *sum += part.strength[at];
            }
            for ((_, targets), slopes) in wanted.iter().zip(&part.slopes) {
                for &(column, factor) in targets {
                    let (values, column) = match columns[column] {
                        Column::Cell(i) => (&mut structure.derivatives, i),
                        Column::Coordinate(s, axis) => {
                            (&mut structure.derivatives, layout.coordinate(s, axis))
                        }
                        Column::Occupancy(s) => (&mut structure.derivatives, layout.occupancy(s)),
                        Column::Isotropic(s) => (&mut structure.derivatives, layout.u_iso(s)),
                        Column::Tensor(s, c) => (&mut structure.by_tensor, 6 * s + c),
                        Column::Own(i) => (&mut structure.by_fault, i),
                    };
                    let values = &mut values[column * points..][..points];
                    for (sum, &at) in values.iter_mut().zip(&place) {
                        *sum += factor * slopes[at];
                    }
                }
            }
        }
        Ok(structure)
    }

    /// The area of a phase with faults on the data, of which `on_points` says the share of a line
    /// of unit strength.
    pub(super) fn on_grid(
        &self,
        p: usize,
        params: &Params,
        on_points: impl Fn(usize) -> f64,
    ) -> Result<f64, EngineError> {
        let phase = &self.phases[p];
        let at = self.values(params)?;
        let line = self.lines(params)?[0];
        let scale = value(params, &format!("{}/scale", self.setup.phases[p].name))?;
        let cell = self.cell(p, params)?;
        let indices = self.indices(p, params)?;
        let (d, _) = spacing(phase, &self.lattice_values(p, params)?, &indices)?;
        let structures = self.structures(p, &d, params, &[])?;
        let mut total = 0.0;
        for (r, (&hkl, d)) in indices.iter().zip(d).enumerate() {
            let ray = self.ray(p, (hkl, RayKind::default()), cell, (0, line), d);
            let Some(placed) = ray.and_then(|ray| self.place(ray, &at)) else {
                continue;
            };
            let factor = self.terms.intensity(&placed.ray, &at.terms).value;
            total += scale * factor * structures[phase.set[0]].intensity[r] * on_points(r);
        }
        Ok(total)
    }
}

#[cfg(test)]
mod tests {
    use std::sync::Arc;

    use phasesmith_io::{CifAnisotropicDisplacement, DisplacementConvention};

    use super::super::tests::check_params;
    use super::*;
    use crate::engine::faults::Spread;
    use crate::engine::{
        Control, Experiment, ExtinctionModel, Line, March, PulseShape, Sampling, StackCount,
        StackLayer, StackOrder, StackTexture, StackTransition, State, Status, TextureAxis,
        TimeOfFlight, Weighting, calculate, initial_parameters, rietveld,
    };

    fn phase(cell: [f64; 6], group: &str, sites: &[(&str, &str, [f64; 3], f64)]) -> Phase {
        let [a, b, c, alpha, beta, gamma] = cell;
        let mut text = format!(
            "data_g\n_cell_length_a {a}\n_cell_length_b {b}\n_cell_length_c {c}\n\
             _cell_angle_alpha {alpha}\n_cell_angle_beta {beta}\n_cell_angle_gamma {gamma}\n\
             _symmetry_space_group_name_H-M '{group}'\nloop_\n_atom_site_label\n\
             _atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n\
             _atom_site_U_iso_or_equiv\n"
        );
        for (label, element, [x, y, z], u) in sites {
            text += &format!("{label} {element} {x} {y} {z} {u}\n");
        }
        Phase::from_cif_text("g", text.into()).unwrap()
    }

    fn layer(name: &str, atoms: &[&str]) -> StackLayer {
        StackLayer {
            name: name.into(),
            atoms: atoms.iter().map(|&label| label.into()).collect(),
        }
    }

    fn next(from: &str, to: &str, probability: Option<f64>, shift: [f64; 3]) -> StackTransition {
        StackTransition {
            from: from.into(),
            to: to.into(),
            probability,
            shift,
            spread: Spread::default(),
        }
    }

    fn setup(phase: Phase) -> Setup {
        let two_theta: Vec<f64> = (0..1100).map(|i| 14.0 + 0.1 * f64::from(i)).collect();
        let line = |wavelength, weight| Line {
            wavelength,
            weight,
            width: 5.0e-4,
        };
        Setup {
            data: Arc::new(crate::io::Pattern {
                intensity: vec![100.0; two_theta.len()],
                two_theta,
                sigma: None,
            }),
            sampling: Sampling::Point,
            weighting: Some(Weighting::Sqrt),
            lines: vec![line(1.5406, 1.0), line(1.5444, 0.5)],
            radiation: Radiation::XRay { polarization: 0.55 },
            axial: Some([0.02, 0.03]),
            radius_mm: Some(217.5),
            shape: None,
            phases: vec![phase],
            background_terms: 0,
            background_parts: Vec::new(),
            background_filter: None,
            background_least: None,
            max_iterations: 60,
            terms: Vec::new(),
        }
    }

    fn start(setup: &Setup, scale: f64) -> Params {
        let mut params = initial_parameters(setup).unwrap();
        for (name, value) in [
            ("g/scale", scale),
            ("pattern/U", 0.0),
            ("pattern/V", 0.0),
            ("pattern/W", 0.02),
            ("pattern/X", 0.02),
            ("pattern/Y", 0.05),
        ] {
            if let Some(own) = params.get_mut(name) {
                own.value = value;
            }
        }
        params
    }

    fn curve(setup: &Setup, scale: f64) -> Vec<f64> {
        calculate(setup, &start(setup, scale)).unwrap().calculated
    }

    fn apart(one: &[f64], other: &[f64]) -> f64 {
        let largest = one.iter().copied().fold(0.0, f64::max);
        let each = one.iter().zip(other).map(|(a, b)| (a - b).abs());
        each.fold(0.0, f64::max) / largest
    }

    const OBLIQUE: [f64; 6] = [5.1, 4.2, 6.3, 90.0, 90.0, 104.0];

    /// One layer of the group P 1 1 2/m, and one of a single atom.
    fn oblique() -> Phase {
        let mut phase = phase(
            OBLIQUE,
            "P 1 1 2/m",
            &[
                ("Fe1", "Fe", [0.0, 0.0, 0.0], 0.008),
                ("O1", "O", [0.31, 0.22, 0.17], 0.012),
                ("S1", "S", [0.4, 0.7, 0.0], 0.010),
            ],
        );
        phase.set_anisotropic(|label| label == "O1").unwrap();
        phase
    }

    fn oblique_faults() -> Stacked {
        let mut faults = Stacked {
            layers: vec![layer("one", &["Fe1", "O1"]), layer("two", &["S1", "Fe1"])],
            transitions: vec![
                next("one", "one", None, [0.0, 0.0, 1.0]),
                next("one", "two", Some(0.3), [0.31, 0.13, 1.02]),
                next("two", "one", Some(0.6), [0.05, 0.4, 0.9]),
                next("two", "two", None, [0.2, 0.0, 1.0]),
            ],
            count: StackCount::Mean(12.0),
            average: None,
            width: None,
            texture: None,
        };
        for transition in &mut faults.transitions {
            transition.spread = Spread::Plane([0.02, 0.01]);
        }
        faults
    }

    #[test]
    fn a_stack_without_a_fault_is_the_ordinary_phase() {
        for neutron in [false, true] {
            let mut ordinary = setup(oblique());
            if neutron {
                ordinary.radiation = Radiation::Neutron;
            }
            let mut stacked = ordinary.clone();
            stacked.phases[0].faults = Some(Stacked {
                layers: vec![layer("all", &["Fe1", "O1", "S1"])],
                transitions: vec![next("all", "all", None, [0.0, 0.0, 1.0])],
                count: StackCount::Infinite,
                average: None,
                width: None,
                texture: None,
            });
            let off = apart(&curve(&ordinary, 1.0), &curve(&stacked, 1.0));
            assert!(off < 2.0e-3, "{off}");
        }
    }

    #[test]
    fn a_texture_of_the_layers_is_that_of_their_planes() {
        let half = phase(
            [2.5, 2.5, 4.1, 90.0, 90.0, 120.0],
            "P 1",
            &[("Co1", "Co", [0.0; 3], 0.006)],
        );
        for axis in [TextureAxis::ScatteringVector, TextureAxis::Spindle] {
            for march in [0.6, 1.0, 1.5] {
                let mut ordinary = setup(half.clone());
                let plain = curve(&ordinary, 1.0);
                let term = March::new(0, &ordinary.phases[0], [0, 0, 1], axis, march);
                let mut stacked = ordinary.clone();
                ordinary.terms.push(Arc::new(term.unwrap()));
                stacked.phases[0].faults = Some(Stacked {
                    layers: vec![layer("A", &["Co1"])],
                    transitions: vec![next("A", "A", None, [0.0, 0.0, 1.0])],
                    count: StackCount::Infinite,
                    average: None,
                    width: None,
                    texture: Some(StackTexture { axis, march }),
                });
                let found = curve(&stacked, 1.0);
                let off = apart(&curve(&ordinary, 1.0), &found);
                assert!(off < 2.0e-3, "{axis:?} {march}: {off}");
                let moved = apart(&plain, &found);
                assert!(
                    (march == 1.0) == (moved < 0.02),
                    "{axis:?} {march}: {moved}"
                );
            }
        }
    }

    #[test]
    fn two_layers_in_turn_are_a_phase_of_twice_the_cell() {
        let third = 1.0 / 3.0;
        let single = [2.5, 2.5, 2.05, 90.0, 90.0, 120.0];
        let double = [2.5, 2.5, 4.1, 90.0, 90.0, 120.0];
        let pair = [
            ("Co1", "Co", [0.0; 3], 0.006),
            ("Co2", "Co", [third, 2.0 * third, 0.5], 0.006),
        ];
        let ordinary = setup(phase(double, "P 1", &pair));
        let mut stacked = setup(phase(single, "P 1", &pair[..1]));
        stacked.phases[0].faults = Some(Stacked {
            layers: vec![layer("A", &["Co1"]), layer("B", &["Co1"])],
            transitions: vec![
                next("A", "B", None, [third, 2.0 * third, 1.0]),
                next("B", "A", None, [-third, -2.0 * third, 1.0]),
            ],
            count: StackCount::Infinite,
            average: None,
            width: None,
            texture: None,
        });
        let off = apart(&curve(&ordinary, 0.25), &curve(&stacked, 1.0));
        assert!(off < 2.0e-3, "{off}");
    }

    #[test]
    fn derivatives_match_finite_differences() {
        for count in [
            StackCount::Mean(12.0),
            StackCount::Layers(["one", "one", "two", "two", "one"].map(String::from).into()),
        ] {
            derivatives_match(count, None, None);
        }
    }

    #[test]
    fn derivatives_of_layers_of_finite_width_match_finite_differences() {
        derivatives_match(StackCount::Mean(12.0), Some([70.0, 110.0]), None);
    }

    #[test]
    fn derivatives_of_layers_that_lie_flat_match_finite_differences() {
        for axis in [TextureAxis::ScatteringVector, TextureAxis::Spindle] {
            let texture = StackTexture { axis, march: 0.7 };
            derivatives_match(StackCount::Mean(12.0), None, Some(texture));
        }
    }

    fn derivatives_match(
        count: StackCount,
        width: Option<[f64; 2]>,
        texture: Option<StackTexture>,
    ) {
        let mut own = setup(oblique());
        own.phases[0].faults = Some(Stacked {
            count,
            width,
            texture,
            ..oblique_faults()
        });
        shorten(&mut own, 400);
        let params = start(&own, 1.0);
        check_params(&own, params, &Intensities::Structure, true, 1.0e-3);
    }

    fn shorten(own: &mut Setup, count: usize) {
        let points = 0..count;
        own.data = Arc::new(crate::io::Pattern {
            intensity: own.data.intensity[points.clone()].to_vec(),
            two_theta: own.data.two_theta[points].to_vec(),
            sigma: None,
        });
    }

    /// Close-packed layers with an oxygen at `x` 0 0.4, on the threefold axis only at zero.
    fn close_packed(x: f64) -> Setup {
        let third = 1.0 / 3.0;
        let cell = [2.5, 2.5, 2.05, 90.0, 90.0, 120.0];
        let sites = [
            ("Co1", "Co", [0.0; 3], 0.006),
            ("O1", "O", [x, 0.0, 0.4], 0.006),
        ];
        let mut own = setup(phase(cell, "P 1", &sites));
        let turns = [("A", "B"), ("B", "C"), ("C", "A")].map(|(a, b)| {
            [
                next(a, b, None, [third, 2.0 * third, 1.0]),
                next(b, a, Some(0.1), [-third, -2.0 * third, 1.0]),
            ]
        });
        own.phases[0].faults = Some(Stacked {
            layers: ["A", "B", "C"]
                .map(|name| layer(name, &["Co1", "O1"]))
                .into(),
            transitions: turns.concat(),
            count: StackCount::Layers("ABCB".chars().map(String::from).collect()),
            average: None,
            width: None,
            texture: None,
        });
        shorten(&mut own, 250);
        own
    }

    #[test]
    fn derivatives_in_a_hexagonal_cell_match_finite_differences() {
        let own = close_packed(0.1);
        let params = start(&own, 12.0);
        check_params(&own, params, &Intensities::Structure, true, 1.0e-3);
    }

    /// A tilt of the stacking axis is a vector in the layer, which a threefold axis leaves no slope.
    #[test]
    fn a_threefold_stack_does_not_change_with_a_small_tilt() {
        let own = close_packed(0.0);
        let params = start(&own, 12.0);
        let model = Model::new(&own).unwrap();
        let model = model.with_tails_to(1.0e-4, &params).unwrap();
        let largest = |values: &[f64]| values.iter().fold(0.0f64, |m, v| m.max(v.abs()));
        for name in ["g/alpha", "g/beta"] {
            let at = |by: f64| {
                let mut moved = params.clone();
                moved.get_mut(name).unwrap().value += by;
                let own = model.evaluate(&moved, &Intensities::Structure, &[]);
                own.unwrap().y
            };
            let [by_ten, by_one] = [1.0e-1, 1.0e-2].map(|step| {
                let (up, down) = (at(step), at(-step));
                let pairs = up.iter().zip(&down);
                let slopes: Vec<f64> = pairs.map(|(u, d)| (u - d) / (2.0 * step)).collect();
                largest(&slopes)
            });
            assert!((by_ten / by_one / 100.0 - 1.0).abs() < 0.01);
            let wanted = [name.to_string()];
            let own = model.evaluate(&params, &Intensities::Structure, &wanted);
            let own = own.unwrap();
            assert!(largest(&own.columns[0].values) < 1.0e-12 * largest(&own.y));
        }
    }

    #[test]
    fn intensities_between_reflections_are_the_sum_over_the_layers() {
        let third = 1.0 / 3.0;
        let cell = [2.5, 2.5, 2.05, 90.0, 90.0, 120.0];
        let mut own = setup(phase(cell, "P 1", &[("Co1", "Co", [0.0; 3], 0.0)]));
        own.radiation = Radiation::Neutron;
        own.phases[0].faults = Some(Stacked {
            layers: vec![layer("A", &["Co1"]), layer("B", &["Co1"])],
            transitions: vec![
                next("A", "A", Some(0.1), [0.0, 0.0, 1.0]),
                next("A", "B", None, [third, 2.0 * third, 1.0]),
                next("B", "A", None, [-third, -2.0 * third, 1.0]),
            ],
            count: StackCount::Infinite,
            average: None,
            width: None,
            texture: None,
        });
        let params = start(&own, 1.0);
        let points = [
            [0.0, 0.0, 0.0],
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 0.37],
            [-1.0, 2.0, 1.52],
            [3.0, -1.0, -4.9],
        ];
        let at = |count: StackCount| {
            crate::engine::stack_intensities(
                &own,
                &params,
                ["pattern", &own.phases[0].name],
                Some(&count),
                &points,
            )
            .unwrap()
        };
        let order = StackCount::Layers(["A", "A", "B", "A", "B"].map(String::from).into());
        let along = [0.0, 0.0, third, 0.0, third];
        // 2.49 fm of cobalt
        let one = 2.49_f64.powi(2);
        let near = |found: f64, truth: f64| {
            assert!((found - truth).abs() < 1.0e-3 * one, "{found} for {truth}");
        };
        let (single, many) = (at(StackCount::Exactly(1)), at(order));
        for (i, [h, k, l]) in points.into_iter().enumerate() {
            let (mut re, mut im) = (0.0, 0.0);
            for (n, x) in along.iter().enumerate() {
                let turn = 2.0 * PI * (h * x + k * 2.0 * x + l * n as f64);
                re += turn.cos();
                im += turn.sin();
            }
            near(single[i], one);
            near(many[i], one * (re * re + im * im) / 5.0);
        }
    }

    #[test]
    fn a_stack_written_as_a_structure_scatters_as_the_stack() {
        let cell = [4.0, 5.0, 6.0, 80.0, 95.0, 105.0];
        let atoms = [
            ("Co1", "Co", [0.1, 0.2, 0.05], 0.4),
            ("Ni1", "Ni", [0.6, 0.3, 0.45], 0.9),
        ];
        let mut own = setup(phase(cell, "P 1", &atoms));
        own.radiation = Radiation::Neutron;
        own.phases[0].structure.sites[1].occupancy = 0.7;
        own.phases[0].structure.sites[0].anisotropic_displacement =
            Some(CifAnisotropicDisplacement {
                u_cif_angstrom2: [0.02, 0.03, 0.05, 0.01, -0.006, 0.004],
                source_convention: DisplacementConvention::CifU,
                standard_uncertainty: [None; 6],
            });
        own.phases[0].faults = Some(Stacked {
            layers: vec![layer("A", &["Co1", "Ni1"]), layer("B", &["Ni1"])],
            transitions: vec![
                next("A", "A", Some(0.1), [0.8, 0.1, 1.0]),
                next("A", "B", None, [0.3, 0.6, 1.1]),
                next("B", "A", None, [0.2, -0.4, 0.9]),
            ],
            count: StackCount::Infinite,
            average: None,
            width: None,
            texture: None,
        });
        let params = start(&own, 1.0);
        let name = own.phases[0].name.clone();
        let of = ["pattern", name.as_str()];
        let steps = vec![1, 2, 3];
        for order in [StackOrder::Once(steps.clone()), StackOrder::Repeated(steps)] {
            let made = crate::engine::stack_structure(&own, &params, of, &order).unwrap();
            let whole = made.cell();
            let [layers, atoms] = match order {
                StackOrder::Repeated(_) => [3, 5],
                _ => [4, 7],
            };
            assert_eq!(made.sites().len(), atoms);
            let axis = match order {
                StackOrder::Repeated(_) => {
                    let (cell, axis) = (own.phases[0].faults.as_ref().unwrap())
                        .repeated(cell, &[1, 2, 3])
                        .unwrap();
                    assert!((cell.iter().zip(whole)).all(|(one, two)| (one - two).abs() < 1.0e-9));
                    assert!((axis[0] - 0.3).abs() + (axis[1] - 0.3).abs() < 1.0e-9);
                    axis
                }
                _ => {
                    assert!((whole[3] - 90.0).abs() + (whole[4] - 90.0).abs() < 1.0e-6);
                    let metric = unit_cell(cell).geometry().unwrap().reciprocal_metric[2];
                    let edge = whole[2] * metric[2].sqrt();
                    metric.map(|own| edge * own / metric[2])
                }
            };
            let points = [[0, 0, 1], [1, 0, 2], [-1, 2, 5], [2, -1, -7]];
            let points = points.map(|own| own.map(f64::from));
            // The phase h r of a point of a layer is that of its place in the new cell.
            let layered = points.map(|[h, k, l]| [h, k, (l - h * axis[0] - k * axis[1]) / axis[2]]);
            let count = StackCount::Layers(
                ["A", "A", "B", "A"][..layers]
                    .iter()
                    .map(|&own| own.into())
                    .collect(),
            );
            let truth = crate::engine::stack_intensities(&own, &params, of, Some(&count), &layered)
                .unwrap();
            let mut single = own.clone();
            single.phases[0] = made;
            let all: Vec<String> = single.phases[0]
                .sites()
                .into_iter()
                .map(|own| own.label)
                .collect();
            let all: Vec<&str> = all.iter().map(String::as_str).collect();
            single.phases[0].faults = Some(Stacked {
                layers: vec![layer("S", &all)],
                transitions: vec![next("S", "S", None, [0.0, 0.0, 1.0])],
                count: StackCount::Exactly(1),
                average: None,
                width: None,
                texture: None,
            });
            let params = start(&single, 1.0);
            let found =
                crate::engine::stack_intensities(&single, &params, of, None, &points).unwrap();
            for (found, truth) in found.iter().zip(&truth) {
                let truth = truth * layers as f64;
                assert!(
                    (found - truth).abs() < 1.0e-5 * truth.max(1.0),
                    "{found} for {truth}"
                );
            }
        }
        let refused =
            crate::engine::stack_structure(&own, &params, of, &StackOrder::Repeated(vec![1, 2]));
        assert!(
            refused
                .unwrap_err()
                .to_string()
                .contains("ends where it began")
        );
        let refused = crate::engine::stack_structure(&own, &params, of, &StackOrder::OfThePhase);
        assert!(refused.unwrap_err().to_string().contains("no given order"));
    }

    #[test]
    fn the_cell_of_a_cycle_is_that_of_the_close_packing() {
        let cell = [2.5, 2.5, 2.05, 90.0, 90.0, 120.0];
        let own = Stacked {
            layers: vec![layer("A", &[]), layer("B", &[])],
            transitions: vec![
                next("A", "A", None, [1.0 / 3.0, 2.0 / 3.0, 1.0]),
                next("A", "B", None, [1.0 / 3.0, 2.0 / 3.0, 1.0]),
                next("B", "A", None, [-1.0 / 3.0, -2.0 / 3.0, 1.0]),
            ],
            count: StackCount::Infinite,
            average: None,
            width: None,
            texture: None,
        };
        let near = |steps: &[usize], truth: [f64; 6]| {
            let found = own.repeated(cell, steps).unwrap().0;
            assert!(
                found
                    .iter()
                    .zip(truth)
                    .all(|(one, two)| (one - two).abs() < 1.0e-9),
                "{found:?}"
            );
        };
        near(&[2, 3], [2.5, 2.5, 4.1, 90.0, 90.0, 120.0]);
        near(&[1, 1, 1], [2.5, 2.5, 6.15, 90.0, 90.0, 120.0]);
        // a/3 - b/3 is a/√3 long, at 30° to a and at 150° to b.
        let edge = (2.5_f64.powi(2) / 3.0 + 2.05_f64.powi(2)).sqrt();
        let side = (0.5 * 2.5 / edge).acos().to_degrees();
        near(&[1], [2.5, 2.5, edge, 180.0 - side, side, 120.0]);
    }

    fn bank(setup: &mut Setup) {
        let time: Vec<f64> = (0..500).map(|i| 11000.0 * 1.0015_f64.powi(i)).collect();
        setup.data = Arc::new(crate::io::Pattern {
            intensity: vec![100.0; time.len()],
            two_theta: time,
            sigma: None,
        });
        setup.radiation = Radiation::Neutron;
        setup.axial = None;
        setup.lines = vec![Line::sharp(1.0)];
        setup.radius_mm = None;
        let bank = TimeOfFlight::new(90.0, 5000.0, PulseShape::BackToBack);
        setup.terms = vec![TermSpec::TimeOfFlight(bank).build(&setup.phases).unwrap()];
    }

    fn start_of_bank(setup: &Setup) -> Params {
        let mut params = start(setup, 1.0);
        for (name, value) in [
            ("pattern/sigma1", 900.0),
            ("pattern/alpha1", 0.2),
            ("pattern/beta0", 0.05),
            ("pattern/gamma0", 1.0),
            ("pattern/gamma1", 1.0),
            ("pattern/gamma2", 1.0),
        ] {
            params.get_mut(name).unwrap().value = value;
        }
        params
    }

    #[test]
    fn a_stack_is_calculated_by_time_of_flight() {
        let mut ordinary = setup(oblique());
        bank(&mut ordinary);
        let mut stacked = ordinary.clone();
        stacked.phases[0].faults = Some(Stacked {
            layers: vec![layer("all", &["Fe1", "O1", "S1"])],
            transitions: vec![next("all", "all", None, [0.0, 0.0, 1.0])],
            count: StackCount::Infinite,
            average: None,
            width: None,
            texture: None,
        });
        let own = |setup: &Setup| calculate(setup, &start_of_bank(setup)).unwrap().calculated;
        let off = apart(&own(&ordinary), &own(&stacked));
        assert!(off < 2.0e-3, "{off}");
        stacked.phases[0].faults = Some(oblique_faults());
        let params = start_of_bank(&stacked);
        check_params(&stacked, params, &Intensities::Structure, true, 1.0e-3);
    }

    #[test]
    fn a_stack_is_calculated_over_energies() {
        // Among them the K edge of iron, 7.112 keV.
        let energy: Vec<f64> = (0..500).map(|i| 5.0 + 0.02 * f64::from(i)).collect();
        let mut ordinary = setup(oblique());
        ordinary.data = Arc::new(crate::io::Pattern {
            intensity: vec![100.0; energy.len()],
            two_theta: energy,
            sigma: None,
        });
        ordinary.lines = vec![Line::sharp(1.0)];
        (ordinary.axial, ordinary.radius_mm) = (None, None);
        ordinary.phases[0].anomalous.table = true;
        let detector = TermSpec::EnergyDispersive(EnergyDispersive::new(30.0));
        ordinary.terms = vec![detector.build(&ordinary.phases).unwrap()];
        let mut stacked = ordinary.clone();
        stacked.phases[0].faults = Some(Stacked {
            layers: vec![layer("all", &["Fe1", "O1", "S1"])],
            transitions: vec![next("all", "all", None, [0.0, 0.0, 1.0])],
            count: StackCount::Infinite,
            average: None,
            width: None,
            texture: None,
        });
        let start = |setup: &Setup| {
            let mut params = start(setup, 1.0);
            params.get_mut("pattern/sigma0").unwrap().value = 1.0e-3;
            params.get_mut("pattern/gamma0").unwrap().value = 0.01;
            params
        };
        let own = |setup: &Setup| calculate(setup, &start(setup)).unwrap().calculated;
        let off = apart(&own(&ordinary), &own(&stacked));
        assert!(off < 2.0e-3, "{off}");
        stacked.phases[0].faults = Some(oblique_faults());
        let params = start(&stacked);
        check_params(&stacked, params, &Intensities::Structure, true, 1.0e-3);
    }

    #[test]
    fn faults_are_refined() {
        let mut own = setup(oblique());
        let texture = StackTexture {
            axis: TextureAxis::ScatteringVector,
            march: 0.75,
        };
        let mut faults = oblique_faults();
        faults.transitions[2].spread = Spread::Tensor([0.05, 0.02, 0.015, 0.004, -0.006, 0.02]);
        faults.texture = Some(texture);
        own.phases[0].faults = Some(faults);
        let truth = start(&own, 0.02);
        own.data = Arc::new(crate::io::Pattern {
            intensity: calculate(&own, &truth).unwrap().calculated,
            two_theta: own.data.two_theta.clone(),
            sigma: None,
        });
        let mut params = truth.clone();
        let moved = [
            ("g/scale", 1.1),
            ("g/a", 1.0004),
            ("g/stacking_2_probability", 0.7),
            ("g/stacking_3_probability", 1.2),
            ("g/stacking_2_x", 0.95),
            ("g/stacking_3_spread_11", 0.7),
            ("g/stacking_3_spread_22", 1.6),
            ("g/stacking_3_spread_12", 0.5),
            ("g/O1/x", 1.01),
            ("g/layers", 1.3),
            ("g/layer_march", 1.25),
        ];
        for param in params.values_mut() {
            param.state = State::Fixed;
        }
        for (name, factor) in moved {
            let own = params.get_mut(name).unwrap();
            own.value *= factor;
            own.state = State::Free {
                min: None,
                max: None,
            };
        }
        let outcome = rietveld(&Experiment::from(own), &params, &Control::default()).unwrap();
        assert_eq!(outcome.status, Status::Converged);
        for (name, _) in moved {
            let (own, truth) = (outcome.params[name].value, truth[name].value);
            assert!((own / truth - 1.0).abs() < 2.0e-3, "{name}: {own} {truth}");
        }
    }

    #[test]
    fn a_spread_below_zero_is_told() {
        let warned = |u12: f64| {
            let mut own = setup(oblique());
            let mut faults = oblique_faults();
            faults.transitions[2].spread = Spread::Tensor([0.05, 0.02, 0.015, 0.004, -0.006, u12]);
            own.phases[0].faults = Some(faults);
            let params = start(&own, 0.02);
            let model = Model::new(&own).unwrap();
            model.atom_warnings(&params).unwrap().join("; ")
        };
        assert_eq!(warned(0.02), "");
        let warning = warned(0.05);
        assert!(warning.starts_with("g/stacking_3: the spread"), "{warning}");
    }

    #[test]
    fn what_goes_by_reflection_is_refused() {
        let with = |change: &dyn Fn(&mut Setup)| {
            let mut own = setup(oblique());
            own.phases[0].faults = Some(oblique_faults());
            change(&mut own);
            Model::new(&own).err().map(|error| error.to_string())
        };
        assert_eq!(with(&|_| {}), None);
        let march = with(&|own| {
            let term = March::new(
                0,
                &own.phases[0],
                [0, 0, 1],
                TextureAxis::ScatteringVector,
                1.0,
            );
            own.terms.push(Arc::new(term.unwrap()));
        });
        assert!(march.unwrap().contains("g: a phase with stacking faults"));
        let lebail = with(&|own| own.phases[0].lebail = true);
        assert!(lebail.unwrap().contains("extracted"));
        let faults = |change: &dyn Fn(&mut Stacked)| {
            with(&|own| change(own.phases[0].faults.as_mut().unwrap())).unwrap()
        };
        let lost = faults(&|own| own.layers[1].atoms = vec!["Fe1".into()]);
        assert!(lost.contains("S1"), "{lost}");
        let sum = faults(&|own| own.transitions[0].probability = Some(0.7));
        assert!(sum.starts_with("g: ") && sum.contains("rest"), "{sum}");
        let lying = |axis, march| faults(&|own| own.texture = Some(StackTexture { axis, march }));
        assert!(lying(TextureAxis::Beam, 0.8).contains("spindle"));
        assert!(lying(TextureAxis::Spindle, 0.05).contains("march = 0.05"));
        let much = faults(&|own| own.transitions[1].probability = Some(1.4));
        assert!(much.starts_with("g: "), "{much}");
    }

    #[test]
    fn the_grid_has_five_steps_over_the_narrowest_line() {
        for widths in [1.0, 0.25] {
            let mut own = setup(oblique());
            own.phases[0].faults = Some(oblique_faults());
            let mut params = start(&own, 1.0);
            for name in ["pattern/U", "pattern/V", "pattern/W"] {
                params.get_mut(name).unwrap().value *= widths * widths;
            }
            for name in ["pattern/X", "pattern/Y"] {
                params.get_mut(name).unwrap().value *= widths;
            }
            let model = Model::new(&own).unwrap();
            let model = model.with_reflections(&params).unwrap();
            let at = model.values(&params).unwrap();
            let cell = model.cell(0, &params).unwrap();
            let step = model.phases[0].stack.as_ref().unwrap().step;
            let place = |q: f64| {
                let hkl = ([0.0; 3], RayKind::default());
                let ray = model.ray(0, hkl, cell, (0, own.lines[0]), q.recip());
                model.place(ray.unwrap(), &at).unwrap()
            };
            for q in (20..=110).map(|i| 0.01 * f64::from(i)) {
                let placed = place(q);
                let apart = place(q + step).position - placed.position;
                let arc = model.arc(placed, &at).unwrap().unwrap();
                let width = 0.5 * (arc.fwhm[0] + arc.fwhm[1]);
                assert!(5.0 * apart <= width, "{q}: {apart} {width}");
            }
        }
    }

    #[test]
    fn a_number_of_layers_that_takes_long_is_told_of_or_refused() {
        let with = |count| {
            let mut own = setup(oblique());
            own.phases[0].faults = Some(oblique_faults());
            let params = start(&own, 1.0);
            own.phases[0].faults.as_mut().unwrap().count = count;
            let model = Model::new(&own).unwrap().with_reflections(&params);
            model.map(|model| model.structure_warnings().join("; "))
        };
        for quick in [StackCount::Exactly(100), StackCount::Infinite] {
            assert!(!with(quick).unwrap().contains("layers"));
        }
        let slow = with(StackCount::Exactly(400)).unwrap();
        assert!(
            slow.contains("g: stacks of exactly 400 layers make a fit slow"),
            "{slow}"
        );
        assert!(slow.contains("give 400 as the mean"), "{slow}");
        let refused = with(StackCount::Exactly(100_000))
            .err()
            .unwrap()
            .to_string();
        assert!(refused.contains("give 100000 as the mean"), "{refused}");
    }

    #[test]
    fn the_time_of_a_given_order_grows_as_the_square_of_its_length() {
        let given = |count: usize| {
            let mut own = setup(oblique());
            own.phases[0].faults = Some(oblique_faults());
            let params = start(&own, 1.0);
            own.phases[0].faults.as_mut().unwrap().count =
                StackCount::Transitions(vec![1; count - 1]);
            let model = Model::new(&own).unwrap();
            model.slow_layers(&params, 0, (60.0, 1.5))
        };
        assert!(given(200).unwrap().is_none());
        let slow = given(1000).unwrap().unwrap();
        assert!(
            slow.contains("1000 layers in a given order make a fit slow"),
            "{slow}"
        );
        let refused = given(8000).err().unwrap().to_string();
        assert!(refused.contains("take fewer of them"), "{refused}");
    }

    #[test]
    fn layers_in_a_given_order_are_the_phase_of_all_of_them() {
        let third = 1.0 / 3.0;
        let single = [2.5, 2.5, 2.05, 90.0, 90.0, 120.0];
        let atoms = ["A", "B", "C"].map(|name| layer(name, &["Co1"]));
        let turns = [("A", "B"), ("B", "C"), ("C", "A")].map(|(a, b)| {
            [
                next(a, b, None, [third, 2.0 * third, 1.0]),
                next(b, a, Some(0.1), [-third, -2.0 * third, 1.0]),
            ]
        });
        let order = "ABCABACABCBA";
        let mut stacked = setup(phase(single, "P 1", &[("Co1", "Co", [0.0; 3], 0.006)]));
        stacked.phases[0].faults = Some(Stacked {
            layers: atoms.into(),
            transitions: turns.concat(),
            count: StackCount::Layers(order.chars().map(String::from).collect()),
            average: None,
            width: None,
            texture: None,
        });
        let params = start(&stacked, 12.0);
        assert!(!params.contains_key("g/stacking_2_probability"));
        assert!(!params.contains_key("g/layers"));

        // The same stack as one layer of twelve atoms, of which there is a single one.
        let place = |(i, name): (usize, char)| {
            let x = third * f64::from(name as u8 - b'A');
            [x, 2.0 * x, i as f64]
        };
        let places: Vec<[f64; 3]> = order.chars().enumerate().map(place).collect();
        let labels: Vec<String> = (0..places.len()).map(|i| format!("Co{i}")).collect();
        let sites: Vec<_> = (labels.iter().zip(&places))
            .map(|(label, place)| (label.as_str(), "Co", *place, 0.006))
            .collect();
        let labels: Vec<&str> = labels.iter().map(String::as_str).collect();
        let mut whole = setup(phase(single, "P 1", &sites));
        whole.phases[0].faults = Some(Stacked {
            layers: vec![layer("all", &labels)],
            transitions: vec![next("all", "all", None, [0.0, 0.0, 12.0])],
            count: StackCount::Exactly(1),
            average: None,
            width: None,
            texture: None,
        });
        let off = apart(&curve(&stacked, 12.0), &curve(&whole, 1.0));
        assert!(off < 2.0e-3, "{off}");
    }

    #[test]
    fn a_correction_by_reflection_is_refused_by_name() {
        let phase = 0;
        let mixing = 0.5;
        let size = |shape, extra| TermSpec::Size {
            phase,
            diameter: 500.0,
            mixing,
            shape,
            extra,
        };
        let axis = TextureAxis::ScatteringVector;
        let refused = [
            (
                TermSpec::Harmonics {
                    phase,
                    order: 4,
                    axis,
                },
                "a texture",
            ),
            (
                TermSpec::Oriented {
                    phase,
                    direction: [0, 0, 1],
                },
                "an orientation",
            ),
            (
                TermSpec::Extinction {
                    phase,
                    model: ExtinctionModel::Sabine,
                    start: 1.0,
                },
                "extinction",
            ),
            (
                size(SizeShape::Harmonics(2), Vec::new()),
                "a size by direction",
            ),
            (
                size(SizeShape::Quadratic, Vec::new()),
                "a size by direction",
            ),
            (
                TermSpec::OverallDisplacement { phase, b: 0.1 },
                "an overall displacement parameter",
            ),
            (
                TermSpec::SmallestSpacing { phase, d: 1.2 },
                "a smallest spacing",
            ),
        ];
        let with = |term: TermSpec| {
            let mut own = setup(oblique());
            own.phases[0].faults = Some(oblique_faults());
            own.terms.push(term.build(&own.phases).unwrap());
            Model::new(&own).err().map(|error| error.to_string())
        };
        for (term, what) in refused {
            let why = with(term.clone()).unwrap();
            let both = why.contains("g: a phase with stacking faults") && why.contains(what);
            assert!(both, "{term:?}: {why}");
        }
        let strain = TermSpec::Strain {
            phase,
            strain: 1.0e-3,
            mixing,
        };
        for even in [size(SizeShape::Harmonics(0), Vec::new()), strain] {
            assert_eq!(with(even), None);
        }
    }
}
