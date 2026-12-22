use phasesmith_core::cw::ConstantWavelengthInstrument;
use phasesmith_execution::ExecutionPolicy;
use phasesmith_model::PatternRecord;
use phasesmith_workflows::*;

use crate::model::{Cancel, Outcome, Params, Setup, State, Status, Value};
use crate::rietveld::{
    SUPPORT_FWHM, apply_ties, cell, current, lattice_bounds, lattice_name, range, value_or,
};
use crate::{EngineError, RFactors, upstream};

const PROFILE: [(&str, &str); 5] = [
    ("pattern/U", "u_deg2"),
    ("pattern/V", "v_deg2"),
    ("pattern/W", "w_deg2"),
    ("pattern/X", "x_deg"),
    ("pattern/Y", "y_deg"),
];

fn unsupported(reason: impl Into<String>) -> EngineError {
    EngineError::Unsupported(reason.into())
}

/// Le Bail extraction at a single wavelength. The zero shift is applied to the data and
/// cannot be refined; atom and scale parameters take no part.
pub fn lebail(setup: &Setup, params: &Params, cancel: &Cancel) -> Result<Outcome, EngineError> {
    let sigma = setup.sigma().ok_or(EngineError::NoWeighting)?;
    let params = apply_ties(params)?;
    if setup.lines.len() != 1 || setup.lines[0].width > 0.0 {
        return Err(unsupported("Le Bail takes a single wavelength"));
    }
    if setup.axial.is_some() || value_or(&params, "pattern/displacement", 0.0) != 0.0 {
        return Err(unsupported(
            "Le Bail has no axial-divergence or displacement correction",
        ));
    }
    let background_name = |i: usize| format!("pattern/background/{i}");
    let free_background = (0..setup.background_terms)
        .filter(|&i| !matches!(params[&background_name(i)].state, State::Fixed))
        .count();
    if free_background != 0 && free_background != setup.background_terms {
        return Err(unsupported(
            "Le Bail refines all background terms or none of them",
        ));
    }
    for (name, param) in &params {
        let field = name.rsplit('/').next().unwrap_or_default();
        let supported = PROFILE.iter().any(|(n, _)| n == name)
            || name.starts_with("pattern/background/")
            || ["a", "b", "c", "alpha", "beta", "gamma"].contains(&field);
        if !supported && !matches!(param.state, State::Fixed) {
            return Err(unsupported(format!("{name} is not a Le Bail parameter")));
        }
    }

    let zero = value_or(&params, "pattern/zero", 0.0);
    let x: Vec<f64> = setup.data.two_theta.iter().map(|t| t - zero).collect();
    let points = x.len();
    let coefficients: Vec<f64> = (0..setup.background_terms)
        .map(|i| params[&background_name(i)].value)
        .collect();
    let mut shifted = setup.data.clone();
    shifted.two_theta.clone_from(&x);
    let background = if coefficients.is_empty() {
        None
    } else {
        Some(BackgroundModel::Chebyshev(
            ChebyshevBackground::new("bg", coefficients, range(&shifted)).map_err(upstream)?,
        ))
    };
    let fixed_background = match &background {
        Some(model) if free_background == 0 => model.calculate(&x).map_err(upstream)?,
        _ => vec![0.0; points],
    };
    let pattern = PatternRecord::new(
        x.clone(),
        Some(setup.data.intensity.clone()),
        Some(sigma.clone()),
        None,
        Some(fixed_background),
    )
    .map_err(upstream)?;
    let instrument = ConstantWavelengthInstrument {
        wavelength_angstrom: setup.wavelength(),
        u_deg2: value_or(&params, "pattern/U", 0.0),
        v_deg2: value_or(&params, "pattern/V", 0.0),
        w_deg2: value_or(&params, "pattern/W", 1.0e-3),
        x_deg: value_or(&params, "pattern/X", 0.01),
        y_deg: value_or(&params, "pattern/Y", 0.0),
    };
    let mut phases = Vec::new();
    for phase in &setup.phases {
        let cell = cell(phase, &params)?;
        let domain = LatticeReflectionDomain::new(
            current(phase, cell)?,
            lattice_bounds(phase, &params)?,
            setup.wavelength(),
            range(&shifted),
            1.0,
            true,
            2_000_000,
            1.0,
        )
        .map_err(upstream)?;
        phases.push(
            LeBailPhase::from_lattice_domain(&phase.name, &phase.name, cell, 1.0, domain)
                .map_err(upstream)?,
        );
    }

    let free = |name: &str| {
        params
            .get(name)
            .is_some_and(|p| !matches!(p.state, State::Fixed))
    };
    let profile: Vec<&str> = PROFILE
        .iter()
        .filter(|(n, _)| free(n))
        .map(|(_, k)| *k)
        .collect();
    let lattice = params.keys().any(|name| {
        let field = name.rsplit('/').next().unwrap_or_default();
        !name.starts_with("pattern/")
            && ["a", "b", "c", "alpha", "beta", "gamma"].contains(&field)
            && free(name)
    });
    let parameters = build_lebail_parameter_set_with_lattice(
        instrument, &phases, &profile, false, false, lattice,
    )
    .map_err(upstream)?;
    let name_of = |key: &ParameterKey| match key.module() {
        "instrument" => PROFILE
            .iter()
            .find(|(_, k)| *k == key.name())
            .map_or_else(|| key.label(), |(n, _)| (*n).to_owned()),
        "lattice" => format!("{}/{}", key.owner_id(), lattice_name(key.name())),
        _ => key.label(),
    };
    let names: Vec<String> = parameters
        .specs()
        .iter()
        .map(|s| name_of(s.key()))
        .collect();
    let keys: Vec<ParameterKey> = parameters.specs().iter().map(|s| s.key().clone()).collect();
    let key_of = |name: &str| names.iter().position(|n| n == name).map(|i| &keys[i]);
    let mut constraints = Vec::new();
    for (spec, name) in parameters.specs().iter().zip(&names) {
        let fixed = || -> Result<Constraint, EngineError> {
            Ok(Constraint::Fixed(
                FixedConstraint::new(spec.key().clone(), spec.value()).map_err(upstream)?,
            ))
        };
        match &params[name].state {
            State::Fixed => constraints.push(fixed()?),
            State::Free { .. } => {}
            State::Tied {
                source,
                factor,
                offset,
            } => {
                let free_source = matches!(params[source].state, State::Free { .. });
                match key_of(source).filter(|_| free_source) {
                    Some(key) => constraints.push(Constraint::Linear(
                        LinearConstraint::new(
                            spec.key().clone(),
                            vec![LinearTerm::new(key.clone(), *factor).map_err(upstream)?],
                            *offset,
                        )
                        .map_err(upstream)?,
                    )),
                    None => constraints.push(fixed()?),
                }
            }
        }
    }
    let mut input = if parameters.specs().is_empty() {
        LeBailInput::new(pattern, instrument, phases)
    } else {
        LeBailInput::new_with_parameters(pattern, instrument, phases, parameters, constraints)
    }
    .map_err(upstream)?;
    if free_background > 0 {
        input = input
            .with_refinable_background(background.expect("free terms exist"))
            .map_err(upstream)?;
    }

    let mut options =
        LeBailOptions::scripting_defaults(ExecutionPolicy::new(None, 8).map_err(upstream)?)
            .map_err(upstream)?;
    options.max_iterations = setup.max_iterations;
    options.support_fwhm = SUPPORT_FWHM;
    // Upstream would weight the intensity partition by 1/σ² as well, which lets the
    // low-count tails set every intensity and diverges with a refined background.
    options.use_uncertainty = false;
    let limits = RefinementLimits::new(setup.max_iterations, 50 * setup.max_iterations, None, 20)
        .map_err(upstream)?;
    let mut runtime = RefinementRuntime::new(limits, Some(cancel.0.clone())).map_err(upstream)?;
    let result =
        refine_lebail_with_runtime(&input, &options, None, &mut runtime).map_err(upstream)?;

    let mut refined = params.clone();
    let mut values = Vec::new();
    let mut outside = Vec::new();
    let mut free_count = result.intensities.len() + free_background;
    if let Some(set) = &result.parameters {
        for spec in set.specs() {
            let name = name_of(spec.key());
            let Some(param) = params.get(&name) else {
                continue;
            };
            match &param.state {
                State::Fixed => continue,
                State::Free { min, max } => {
                    let value = spec.value();
                    if min.is_some_and(|m| value < m) || max.is_some_and(|m| value > m) {
                        outside.push(name.clone());
                    }
                    free_count += 1;
                }
                State::Tied { .. } => {}
            }
            refined.get_mut(&name).expect("same keys").value = spec.value();
            values.push(Value {
                value: spec.value(),
                // An unweighted fit has no statistical covariance.
                esd: None,
                at_bound: spec.value() <= spec.bounds().lower()
                    || spec.value() >= spec.bounds().upper(),
                name,
            });
        }
    }
    if let Some(BackgroundModel::Chebyshev(model)) = &result.background
        && free_background > 0
    {
        for (i, &value) in model.coefficients().iter().enumerate() {
            let name = background_name(i);
            refined.get_mut(&name).expect("same keys").value = value;
            values.push(Value {
                name,
                value,
                esd: None,
                at_bound: false,
            });
        }
    }
    let mut phases = setup.phases.clone();
    for (phase, fitted) in phases.iter_mut().zip(&result.phases) {
        if let Some(cell) = fitted.cell() {
            phase.structure.cell = cell;
        }
    }
    let status = match result.termination_reason {
        TerminationReason::Converged if outside.is_empty() => Status::Converged,
        TerminationReason::Converged => Status::OutOfBounds(outside),
        TerminationReason::Cancelled => Status::Cancelled,
        other => Status::NotConverged(other.as_str().to_owned()),
    };
    Ok(Outcome {
        status,
        iterations: result.history.len(),
        factors: RFactors::new(
            &setup.data.intensity,
            &result.calculation.y,
            &sigma,
            free_count,
        ),
        values,
        unresolved: Vec::new(),
        params: refined,
        phases,
        calculated: result.calculation.y,
        background: result.calculation.background_y,
    })
}
