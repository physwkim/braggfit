use hrpd_io::Pattern;
use phasesmith_core::cw::ConstantWavelengthInstrument;
use phasesmith_crystallography::{IntegratedIntensityCorrectionModel, UnitCell};
use phasesmith_engine::{
    BuiltInScatteringModel, MonochromaticPositionCorrection, StructuralPhaseDefinition,
};
use phasesmith_execution::ExecutionPolicy;
use phasesmith_model::{PatternRecord, RecordId};
use phasesmith_workflows::*;

use crate::model::{Cancel, Line, Outcome, Param, Params, Phase, Setup, State, Status, Value};
use crate::{EngineError, RFactors, upstream};

/// Separates a phase name from the number of the emission line it is calculated for;
/// phase names cannot contain it, and the reference line carries no suffix.
const LINE: char = '.';
/// Profiles are not truncated: samples entering and leaving a finite support make the
/// objective discontinuous and stall the refinement on measured data.
pub(crate) const SUPPORT_FWHM: f64 = 1.0e4;
const LATTICE_RANGE: f64 = 0.01;

fn site_id(label: &str) -> String {
    let valid = |c: char| c.is_ascii_alphanumeric() || "_-".contains(c);
    label
        .chars()
        .map(|c| if valid(c) { c } else { '_' })
        .collect()
}

pub(crate) fn lattice_name(name: &str) -> &str {
    name.split('_').next().unwrap_or(name)
}

pub(crate) fn value_or(params: &Params, name: &str, default: f64) -> f64 {
    params.get(name).map_or(default, |param| param.value)
}

fn is_reference(phase_id: &str) -> bool {
    !phase_id.contains(LINE)
}

fn parameterization(phase: &Phase) -> Result<LatticeParameterization, EngineError> {
    LatticeParameterization::new(phase.structure.space_group.clone(), phase.structure.cell)
        .map_err(upstream)
}

pub(crate) fn current(
    phase: &Phase,
    cell: UnitCell,
) -> Result<LatticeParameterization, EngineError> {
    LatticeParameterization::new(phase.structure.space_group.clone(), cell).map_err(upstream)
}

/// Cell taken from the parameter table, falling back to the CIF.
pub(crate) fn cell(phase: &Phase, params: &Params) -> Result<UnitCell, EngineError> {
    let parameterization = parameterization(phase)?;
    let mut values = parameterization
        .values_from_cell(phase.structure.cell)
        .map_err(upstream)?;
    for (value, name) in values.iter_mut().zip(parameterization.parameter_names()) {
        *value = value_or(
            params,
            &format!("{}/{}", phase.name, lattice_name(name)),
            *value,
        );
    }
    parameterization.to_cell(&values).map_err(upstream)
}

fn scaled(cell: UnitCell, factor: f64) -> UnitCell {
    UnitCell {
        a_angstrom: cell.a_angstrom * factor,
        b_angstrom: cell.b_angstrom * factor,
        c_angstrom: cell.c_angstrom * factor,
        ..cell
    }
}

/// Lattice bounds: ±1 % about the current cell unless the parameter is free with bounds.
pub(crate) fn lattice_bounds(phase: &Phase, params: &Params) -> Result<LatticeBounds, EngineError> {
    let parameterization = current(phase, cell(phase, params)?)?;
    let around = LatticeBounds::around(&parameterization, LATTICE_RANGE, 1.0).map_err(upstream)?;
    let mut lower = around.lower().to_vec();
    let mut upper = around.upper().to_vec();
    for (index, name) in parameterization.parameter_names().iter().enumerate() {
        let name = format!("{}/{}", phase.name, lattice_name(name));
        if let Some(Param {
            state: State::Free { min, max },
            ..
        }) = params.get(&name)
        {
            lower[index] = min.unwrap_or(lower[index]);
            upper[index] = max.unwrap_or(upper[index]);
        }
    }
    LatticeBounds::new(&parameterization, lower, upper).map_err(upstream)
}

fn definition(
    setup: &Setup,
    phase: &Phase,
    params: &Params,
    cell: UnitCell,
    scale_factor: f64,
) -> StructuralPhaseDefinition {
    let sites = &phase.structure.sites;
    let key = |site: &str, field: &str| format!("{}/{}/{field}", phase.name, site_id(site));
    let xyz = sites
        .iter()
        .map(|site| {
            std::array::from_fn(|axis| {
                value_or(
                    params,
                    &key(&site.site_id, ["x", "y", "z"][axis]),
                    site.fractional_xyz[axis],
                )
            })
        })
        .collect();
    StructuralPhaseDefinition {
        cell,
        space_group: phase.structure.space_group.clone(),
        hkl: Vec::new(),
        multiplicity: Vec::new(),
        fractional_xyz: xyz,
        occupancy: sites
            .iter()
            .map(|s| value_or(params, &key(&s.site_id, "occ"), s.occupancy))
            .collect(),
        u_iso_angstrom2: sites
            .iter()
            .map(|s| {
                let default = s.u_iso_angstrom2.unwrap_or(0.005);
                value_or(params, &key(&s.site_id, "uiso"), default)
            })
            .collect(),
        anisotropic_mask: vec![false; sites.len()],
        u_aniso_cif_angstrom2: vec![[0.0; 6]; sites.len()],
        scattering_species: sites.iter().map(|s| s.element_symbol.clone()).collect(),
        scattering_real_offset: vec![0.0; sites.len()],
        scattering_imag_offset: vec![0.0; sites.len()],
        scale: scale_factor * value_or(params, &format!("{}/scale", phase.name), 1.0),
        coordinate_tolerance: 1.0e-4,
        scattering_model: BuiltInScatteringModel::XrayNonResonant,
        correction_model: IntegratedIntensityCorrectionModel::BraggBrentanoPolarizedLp {
            wavelength_angstrom: setup.wavelength(),
            polarization: setup.polarization,
        },
    }
}

pub(crate) fn range(data: &Pattern) -> [f64; 2] {
    [data.two_theta[0], data.two_theta[data.two_theta.len() - 1]]
}

/// Cell-length and scale factors that place a phase of the reference wavelength at `line`.
fn relative(setup: &Setup, line: &Line) -> (f64, f64) {
    let reference = &setup.lines[0];
    (
        reference.wavelength / line.wavelength,
        line.weight / reference.weight,
    )
}

struct Built {
    input: RietveldInput,
    lattice_bounds: Vec<Option<LatticeBounds>>,
}

fn build(setup: &Setup, params: &Params) -> Result<Built, EngineError> {
    let data = &setup.data;
    let points = data.two_theta.len();
    let mut pattern = PatternRecord::new(
        data.two_theta.clone(),
        Some(data.intensity.clone()),
        data.sigma.clone().or_else(|| setup.sigma()),
        None,
        Some(vec![0.0; points]),
    )
    .map_err(upstream)?;
    if data.sigma.is_none() && setup.weighting == Some(crate::Weighting::Unit) {
        pattern.uncertainty = None;
    }
    let instrument = ConstantWavelengthInstrument {
        wavelength_angstrom: setup.wavelength(),
        u_deg2: value_or(params, "pattern/U", 0.0),
        v_deg2: value_or(params, "pattern/V", 0.0),
        w_deg2: value_or(params, "pattern/W", 1.0e-3),
        x_deg: value_or(params, "pattern/X", 0.01),
        y_deg: value_or(params, "pattern/Y", 0.0),
    };
    let correction = MonochromaticPositionCorrection {
        zero_shift_deg: value_or(params, "pattern/zero", 0.0),
        bragg_brentano_mm: setup
            .radius_mm
            .map(|radius| (value_or(params, "pattern/displacement", 0.0), radius)),
        debye_scherrer_micrometre: None,
    };
    let axial = setup
        .axial
        .map(|[sample, detector]| phasesmith_core::fcj::FcjGeometry {
            sample_over_radius: sample,
            detector_over_radius: detector,
        });
    let mut phases = Vec::new();
    let mut bounds = Vec::new();
    for phase in &setup.phases {
        let primary_cell = cell(phase, params)?;
        let primary_bounds = lattice_bounds(phase, params)?;
        for (number, line) in setup.lines.iter().enumerate() {
            let suffix = match number {
                0 => String::new(),
                _ => format!("{LINE}{number}"),
            };
            let (length, intensity) = relative(setup, line);
            let shifted = current(phase, scaled(primary_cell, length))?;
            let lengths = |values: &[f64]| {
                values
                    .iter()
                    .zip(shifted.parameter_names())
                    .map(|(v, n)| {
                        if n.ends_with("_angstrom") {
                            v * length
                        } else {
                            *v
                        }
                    })
                    .collect::<Vec<_>>()
            };
            let limit = LatticeBounds::new(
                &shifted,
                lengths(primary_bounds.lower()),
                lengths(primary_bounds.upper()),
            )
            .map_err(upstream)?;
            let domain = LatticeReflectionDomain::new(
                shifted,
                limit.clone(),
                setup.wavelength(),
                range(data),
                1.0,
                true,
                2_000_000,
                1.0,
            )
            .map_err(upstream)?;
            let ids = phase
                .structure
                .sites
                .iter()
                .map(|s| RecordId::new(site_id(&s.site_id)))
                .collect::<Result<Vec<_>, _>>()
                .map_err(upstream)?;
            let id = format!("{}{suffix}", phase.name);
            let mut built = RietveldPhase::from_lattice_domain(
                RecordId::new(&id).map_err(upstream)?,
                id,
                ids,
                definition(
                    setup,
                    phase,
                    params,
                    scaled(primary_cell, length),
                    intensity,
                ),
                domain,
            )
            .map_err(upstream)?;
            if line.width > 0.0 {
                // Bragg's law differentiated: Δ(2θ) = 2 tan θ Δλ/λ, a Lorentzian width in tan θ.
                built = built.with_sample_physics(
                    RietveldSamplePhysicsModel::IsotropicLorentzianMicrostrain {
                        microstrain: 2.0 * line.width / line.wavelength,
                    },
                );
            }
            phases.push(built);
            bounds.push(Some(limit));
        }
    }
    let coefficients: Vec<f64> = (0..setup.background_terms)
        .map(|i| value_or(params, &format!("pattern/background/{i}"), 0.0))
        .collect();
    let input = if coefficients.is_empty() {
        RietveldInput::new(pattern, instrument, axial, correction, phases)
    } else {
        let background =
            ChebyshevBackground::new("bg", coefficients, range(data)).map_err(upstream)?;
        RietveldInput::new_with_background(
            pattern,
            instrument,
            axial,
            correction,
            BackgroundModel::Chebyshev(background),
            phases,
        )
    }
    .map_err(upstream)?;
    Ok(Built {
        input,
        lattice_bounds: bounds,
    })
}

fn options(setup: &Setup) -> Result<RietveldRefinementOptions, EngineError> {
    let use_uncertainty =
        setup.data.sigma.is_some() || setup.weighting == Some(crate::Weighting::Sqrt);
    let calculation = RietveldCalculationOptions::new(
        SUPPORT_FWHM,
        use_uncertainty,
        ExecutionPolicy::new(None, 8).map_err(upstream)?,
    )
    .map_err(upstream)?;
    let limits = RefinementLimits::new(setup.max_iterations, 50 * setup.max_iterations, None, 20)
        .map_err(upstream)?;
    RietveldRefinementOptions::new(
        calculation,
        limits,
        1,
        1.0e-9,
        1.0e-8,
        1.0e-3,
        10.0,
        0.3,
        1.0e-10,
        500,
        10.0,
        8,
    )
    .map_err(upstream)
}

const INSTRUMENT: [(&str, RietveldInstrumentParameter); 7] = [
    ("pattern/U", RietveldInstrumentParameter::UDeg2),
    ("pattern/V", RietveldInstrumentParameter::VDeg2),
    ("pattern/W", RietveldInstrumentParameter::WDeg2),
    ("pattern/X", RietveldInstrumentParameter::XDeg),
    ("pattern/Y", RietveldInstrumentParameter::YDeg),
    ("pattern/zero", RietveldInstrumentParameter::ZeroShiftDeg),
    (
        "pattern/displacement",
        RietveldInstrumentParameter::SampleDisplacementMm,
    ),
];

/// Our parameter name for a PhaseSmith key, and the phase id it belongs to.
fn name_of(key: &ParameterKey, background: &mut usize) -> Result<(String, String), EngineError> {
    let owner = key.owner_id();
    let name = key.name();
    let split = |phase: &str| phase.split(LINE).next().unwrap_or(phase).to_owned();
    Ok(match key.module() {
        "instrument" => {
            let parameter = INSTRUMENT
                .iter()
                .find(|(_, p)| name == p.as_str())
                .ok_or_else(|| EngineError::UnknownParameter(key.label()))?;
            (parameter.0.to_owned(), String::new())
        }
        "background" => {
            let index = *background;
            *background += 1;
            (format!("pattern/background/{index}"), String::new())
        }
        "lattice" => (
            format!("{}/{}", split(owner), lattice_name(name)),
            owner.to_owned(),
        ),
        "phase" => (format!("{}/{name}", split(owner)), owner.to_owned()),
        "site" => {
            let (phase, site) = owner
                .split_once('/')
                .ok_or_else(|| EngineError::UnknownParameter(key.label()))?;
            let field = match name {
                "occupancy" => "occ",
                "u_iso_angstrom2" => "uiso",
                other => other,
            };
            (format!("{}/{site}/{field}", split(phase)), phase.to_owned())
        }
        _ => return Err(EngineError::UnknownParameter(key.label())),
    })
}

fn layout(
    built: &Built,
    selected: &dyn Fn(&str) -> bool,
    families: [bool; 5],
    background: bool,
) -> Result<(RietveldParameterSelection, RietveldParameterLayout), EngineError> {
    let [lattice, coordinates, occupancy, u_iso, phase_scale] = families;
    let instrument = INSTRUMENT
        .iter()
        .filter(|(name, _)| selected(name))
        .map(|(_, parameter)| *parameter)
        .collect();
    let selection = RietveldParameterSelection::new(
        RietveldStructuralSelection {
            lattice,
            coordinates,
            occupancy,
            u_iso,
            phase_scale,
        },
        instrument,
        background,
        false,
    )
    .map_err(upstream)?;
    let bounds: Vec<_> = built
        .lattice_bounds
        .iter()
        .map(|b| lattice.then(|| b.clone()).flatten())
        .collect();
    let layout =
        RietveldParameterLayout::new(&built.input, &selection, &bounds).map_err(upstream)?;
    Ok((selection, layout))
}

fn percentile(values: &[f64], fraction: f64) -> f64 {
    let mut sorted = values.to_vec();
    sorted.sort_by(f64::total_cmp);
    sorted[((sorted.len() - 1) as f64 * fraction) as usize]
}

/// Every parameter of this setup, all fixed, with CIF values and an estimated scale.
pub fn initial_parameters(setup: &Setup) -> Result<Params, EngineError> {
    // The scale estimate only needs some weighting; the caller's choice is not changed.
    let mut unweighted = setup.clone();
    if unweighted.sigma().is_none() {
        unweighted.weighting = Some(crate::Weighting::Unit);
    }
    let setup = &unweighted;
    let mut start = Params::new();
    let mut fixed = |name: String, value: f64| {
        start.insert(
            name,
            Param {
                value,
                state: State::Fixed,
            },
        )
    };
    if setup.background_terms > 0 {
        fixed(
            "pattern/background/0".into(),
            percentile(&setup.data.intensity, 0.1),
        );
    }
    let built = build(setup, &start)?;
    let selected = |name: &str| name != "pattern/displacement" || setup.radius_mm.is_some();
    let (_, layout) = layout(&built, &selected, [true; 5], setup.background_terms > 0)?;
    let mut params = Params::new();
    let mut background = 0;
    for spec in layout.parameters().specs() {
        let (name, phase) = name_of(spec.key(), &mut background)?;
        if is_reference(&phase) {
            params.insert(
                name,
                Param {
                    value: spec.value(),
                    state: State::Fixed,
                },
            );
        }
    }
    for phase in &setup.phases {
        for site in &phase.structure.sites {
            for (axis, field) in ["x", "y", "z"].into_iter().enumerate() {
                let name = format!("{}/{}/{field}", phase.name, site_id(&site.site_id));
                if params.contains_key(&name) {
                    params.get_mut(&name).expect("present").value = site.fractional_xyz[axis];
                }
            }
        }
    }
    estimate_scales(setup, &mut params)?;
    Ok(params)
}

/// One common phase scale from linear least squares against the starting background.
fn estimate_scales(setup: &Setup, params: &mut Params) -> Result<(), EngineError> {
    let calculation = calculate(setup, params)?;
    let sigma = setup.sigma().ok_or(EngineError::NoWeighting)?;
    let (mut top, mut bottom) = (0.0, 0.0);
    for (i, sigma) in sigma.iter().enumerate() {
        let peak = calculation.calculated[i] - calculation.background[i];
        let weight = 1.0 / (sigma * sigma);
        top += weight * peak * (setup.data.intensity[i] - calculation.background[i]);
        bottom += weight * peak * peak;
    }
    let factor = top / bottom;
    if factor.is_finite() && factor > 0.0 {
        for phase in &setup.phases {
            if let Some(param) = params.get_mut(&format!("{}/scale", phase.name)) {
                param.value *= factor;
            }
        }
    }
    Ok(())
}

#[derive(Clone, Debug)]
pub struct Calculation {
    pub calculated: Vec<f64>,
    pub background: Vec<f64>,
}

/// The calculated pattern at the given parameter values, without refinement.
pub fn calculate(setup: &Setup, params: &Params) -> Result<Calculation, EngineError> {
    let params = apply_ties(params)?;
    let built = build(setup, &params)?;
    let result =
        calculate_rietveld_pattern(&built.input, &options(setup)?.calculation).map_err(upstream)?;
    Ok(Calculation {
        calculated: result.y,
        background: result.background_y,
    })
}

pub(crate) fn apply_ties(params: &Params) -> Result<Params, EngineError> {
    let mut applied = params.clone();
    for (name, param) in params {
        if let State::Tied {
            source,
            factor,
            offset,
        } = &param.state
        {
            let origin = params
                .get(source)
                .ok_or_else(|| EngineError::UnknownParameter(source.clone()))?;
            if matches!(origin.state, State::Tied { .. }) {
                return Err(EngineError::Unsupported(format!(
                    "{name} is tied to {source}, which is itself tied"
                )));
            }
            applied.get_mut(name).expect("same keys").value = factor * origin.value + offset;
        }
    }
    Ok(applied)
}

fn linear(
    target: &ParameterKey,
    source: &ParameterKey,
    factor: f64,
    offset: f64,
) -> Result<Constraint, EngineError> {
    Ok(Constraint::Linear(
        LinearConstraint::new(
            target.clone(),
            vec![LinearTerm::new(source.clone(), factor).map_err(upstream)?],
            offset,
        )
        .map_err(upstream)?,
    ))
}

/// Refine the free parameters. The inputs are not modified.
pub fn rietveld(setup: &Setup, params: &Params, cancel: &Cancel) -> Result<Outcome, EngineError> {
    let sigma = setup.sigma().ok_or(EngineError::NoWeighting)?;
    let params = apply_ties(params)?;
    let built = build(setup, &params)?;

    let used = |name: &str| {
        params
            .get(name)
            .is_some_and(|p| !matches!(p.state, State::Fixed))
    };
    let any =
        |pick: &dyn Fn(&str) -> bool| params.keys().any(|name| used(name) && pick(name.as_str()));
    let field = |name: &str| name.rsplit('/').next().unwrap_or_default().to_owned();
    let of_phase = |name: &str| !name.starts_with("pattern/");
    let families = [
        any(&|n| of_phase(n) && ["a", "b", "c", "alpha", "beta", "gamma"].contains(&&*field(n))),
        any(&|n| of_phase(n) && ["x", "y", "z", "q0", "q1", "q2"].contains(&&*field(n))),
        any(&|n| field(n) == "occ"),
        any(&|n| field(n) == "uiso"),
        any(&|n| field(n) == "scale"),
    ];
    let background = any(&|n| n.starts_with("pattern/background/"));
    let (selection, layout) = layout(&built, &used, families, background)?;

    let specs = layout.parameters().specs();
    let mut background_index = 0;
    let names = specs
        .iter()
        .map(|spec| name_of(spec.key(), &mut background_index))
        .collect::<Result<Vec<_>, _>>()?;
    let primary = |name: &str| {
        names
            .iter()
            .position(|(n, phase)| n == name && is_reference(phase))
    };
    for name in params.keys().filter(|name| used(name)) {
        if primary(name).is_none() {
            return Err(EngineError::Unsupported(format!(
                "{name} cannot be refined"
            )));
        }
    }
    let mut constraints = Vec::new();
    let mut free = 0;
    for (spec, (name, phase)) in specs.iter().zip(&names) {
        let param = params
            .get(name)
            .ok_or_else(|| EngineError::UnknownParameter(name.clone()))?;
        let companion = !is_reference(phase);
        let number = phase
            .split_once(LINE)
            .map_or(Ok(0), |(_, number)| number.parse::<usize>())
            .map_err(upstream)?;
        let (length, intensity) = relative(setup, &setup.lines[number]);
        let factor = match &*field(name) {
            "a" | "b" | "c" => length,
            "scale" => intensity,
            _ => 1.0,
        };
        let fixed = || -> Result<Constraint, EngineError> {
            Ok(Constraint::Fixed(
                FixedConstraint::new(spec.key().clone(), spec.value()).map_err(upstream)?,
            ))
        };
        let source_key = |source: &str| primary(source).map(|i| specs[i].key());
        match &param.state {
            State::Fixed => constraints.push(fixed()?),
            State::Free { .. } if companion => {
                let source = source_key(name).expect("primary checked above");
                constraints.push(linear(spec.key(), source, factor, 0.0)?);
            }
            State::Free { .. } => free += 1,
            State::Tied {
                source,
                factor: tie,
                offset,
            } => {
                let free_source = matches!(params[source].state, State::Free { .. });
                match source_key(source).filter(|_| free_source) {
                    Some(key) => {
                        constraints.push(linear(spec.key(), key, factor * tie, factor * offset)?)
                    }
                    None => constraints.push(fixed()?),
                }
            }
        }
    }
    if free == 0 {
        return Err(EngineError::Unsupported("no free parameter".into()));
    }
    let bounds: Vec<_> = built
        .lattice_bounds
        .iter()
        .map(|b| families[0].then(|| b.clone()).flatten())
        .collect();
    let result = refine_general_rietveld(
        &built.input,
        &selection,
        &bounds,
        &constraints,
        &options(setup)?,
        RietveldCovarianceOptions::new(true, 4096, 0.98).map_err(upstream)?,
        None,
        Some(cancel.0.clone()),
    )
    .map_err(upstream)?;

    let final_specs = result.parameters.specs();
    let position = |name: &str| {
        final_specs
            .iter()
            .position(|s| primary(name).is_some_and(|i| s.key() == specs[i].key()))
    };
    let esd = |index: usize| {
        result
            .covariance
            .as_ref()
            .map(|c| c.values[index * c.size + index].max(0.0).sqrt())
    };
    let mut refined = params.clone();
    let mut phases = setup.phases.clone();
    for (number, phase) in phases.iter_mut().enumerate() {
        let definition = &result.input.phases[number * setup.lines.len()].definition();
        phase.structure.cell = definition.cell;
        for (index, site) in phase.structure.sites.iter_mut().enumerate() {
            site.fractional_xyz = definition.fractional_xyz[index];
            site.occupancy = definition.occupancy[index];
            site.u_iso_angstrom2 = Some(definition.u_iso_angstrom2[index]);
            for (axis, field) in ["x", "y", "z"].into_iter().enumerate() {
                let name = format!("{}/{}/{field}", phase.name, site_id(&site.site_id));
                if let Some(param) = refined.get_mut(&name) {
                    param.value = site.fractional_xyz[axis];
                }
            }
        }
    }
    let mut values = Vec::new();
    let mut outside = Vec::new();
    for (name, param) in &params {
        if matches!(param.state, State::Fixed) {
            continue;
        }
        let Some(index) = position(name) else {
            continue;
        };
        let spec = &final_specs[index];
        let value = spec.value();
        let sigma = match &param.state {
            State::Tied { source, factor, .. } => {
                position(source).and_then(&esd).map(|s| s * factor.abs())
            }
            _ => esd(index),
        };
        let shift = field(name).starts_with('q');
        refined.get_mut(name).expect("same keys").value = if shift { 0.0 } else { value };
        if let State::Free { min, max } = param.state
            && (min.is_some_and(|m| value < m) || max.is_some_and(|m| value > m))
        {
            outside.push(name.clone());
        }
        values.push(Value {
            name: name.clone(),
            value,
            esd: sigma,
            at_bound: value <= spec.bounds().lower() || value >= spec.bounds().upper(),
        });
    }
    let label = |key: &ParameterKey| {
        let index = specs.iter().position(|s| s.key() == key);
        index.map_or_else(|| key.label(), |i| names[i].0.clone())
    };
    let status = match result.termination_reason {
        TerminationReason::Converged if outside.is_empty() => Status::Converged,
        TerminationReason::Converged => Status::OutOfBounds(outside),
        TerminationReason::Cancelled => Status::Cancelled,
        other => Status::NotConverged(other.as_str().to_owned()),
    };
    Ok(Outcome {
        status,
        iterations: result.history.len(),
        factors: RFactors::new(&setup.data.intensity, &result.calculation.y, &sigma, free),
        values,
        unresolved: result
            .unresolved_correlations
            .iter()
            .map(|c| (label(&c.left), label(&c.right)))
            .collect(),
        params: refined,
        phases,
        calculated: result.calculation.y,
        background: result.calculation.background_y,
    })
}
