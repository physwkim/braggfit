//! Rietveld and Le Bail refinement: one least-squares problem over one calculated pattern.

use crate::fit::{Constraint, End, Point, Problem, Unknown};
use crate::model::{Cancel, Outcome, Param, Params, Setup, State, Status, Value};
use crate::pattern::{Column, Evaluation, Intensities, Model};
use crate::quantity::Quantities;
use crate::tie::Resolved;
use crate::{EngineError, RFactors, Weighting};

/// Le Bail cycles that turn equal intensities into a starting set for the joint fit.
const PARTITION_CYCLES: usize = 10;
/// Correlation above which a pair of parameters is reported as not separated.
const CORRELATION: f64 = 0.98;

fn percentile(values: &[f64], fraction: f64) -> f64 {
    let mut sorted = values.to_vec();
    sorted.sort_by(f64::total_cmp);
    sorted[((sorted.len() - 1) as f64 * fraction) as usize]
}

/// Every parameter of this setup, all fixed, with CIF values and an estimated scale.
pub fn initial_parameters(setup: &Setup) -> Result<Params, EngineError> {
    let mut params: Params = Model::new(setup)?
        .defaults()
        .map(|(name, value)| {
            let state = State::Fixed;
            (name.clone(), Param { value, state })
        })
        .collect();
    if let Some(background) = params.get_mut("pattern/background/0") {
        background.value = percentile(&setup.data.intensity, 0.1);
    }
    estimate_scales(setup, &mut params)?;
    Ok(params)
}

/// One common phase scale from linear least squares against the starting background.
fn estimate_scales(setup: &Setup, params: &mut Params) -> Result<(), EngineError> {
    let calculation = calculate(setup, params)?;
    // Any weighting serves for an estimate; the caller's choice is not changed.
    let sigma = setup.sigma();
    let (mut top, mut bottom) = (0.0, 0.0);
    for i in 0..setup.data.intensity.len() {
        let peak = calculation.calculated[i] - calculation.background[i];
        let weight = sigma.as_ref().map_or(1.0, |s| 1.0 / (s[i] * s[i]));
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
    /// Reasons the pattern can be off.
    pub warnings: Vec<String>,
}

/// The calculated pattern at the given parameter values, without refinement.
pub fn calculate(setup: &Setup, params: &Params) -> Result<Calculation, EngineError> {
    let params = Resolved::new(params)?.params;
    let model = Model::new(setup)?.with_reflections(&params)?;
    let result = model.evaluate(&params, &Intensities::Structure, &[])?;
    let mut warnings = model.structure_warnings();
    warnings.extend(model.displacement_warnings(&params)?);
    Ok(Calculation {
        calculated: result.y,
        background: result.background,
        warnings,
    })
}

/// Says why a parameter is missing when symmetry is the reason.
#[must_use]
pub fn explain(setup: &Setup, error: EngineError) -> EngineError {
    match (error, Model::new(setup)) {
        (EngineError::UnknownParameter(name), Ok(model)) => model.missing(&name),
        (error, _) => error,
    }
}

/// Refine the free parameters. The inputs are not modified.
pub fn rietveld(setup: &Setup, params: &Params, cancel: &Cancel) -> Result<Outcome, EngineError> {
    check_bounds(params)?;
    settle(
        &Resolved::new(params)?.params,
        |params| Model::new(setup)?.with_reflections(params),
        |model, params| refine(setup, model, params, None, cancel),
        |old, new| old.covers(new),
    )
}

fn check_bounds(params: &Params) -> Result<(), EngineError> {
    for (name, Param { value, state }) in params {
        if let State::Free { min, max } = *state {
            let (low, high) = (min.unwrap_or(f64::MIN), max.unwrap_or(f64::MAX));
            if !(low < high && low <= *value && *value <= high) {
                return Err(EngineError::Unsupported(format!(
                    "{name} starts at {value}, which is not within its bounds {low} to {high}"
                )));
            }
        }
    }
    Ok(())
}

/// The reflections and the nodes in each bin stay fixed during a fit, so that χ² is smooth. Fit
/// once more when the result calls for others.
fn settle<'a>(
    params: &Params,
    build: impl Fn(&Params) -> Result<Model<'a>, EngineError>,
    fit: impl Fn(&Model, &Params) -> Result<Outcome, EngineError>,
    same: impl Fn(&Model, &Model) -> bool,
) -> Result<Outcome, EngineError> {
    let model = build(params)?;
    let outcome = fit(&model, params)?;
    if outcome.status != Status::Converged {
        return Ok(outcome);
    }
    let again = build(&outcome.params)?;
    if same(&model, &again) && model.nodes_serve(&outcome.params)? {
        return Ok(outcome);
    }
    fit(&again, &outcome.params)
}

/// Le Bail extraction: the intensity of every reflection inside the data is an unknown
/// ≥ 0 and the structure takes no part. The minimum is the fixed point of the iterated
/// partition of Le Bail, Duroy & Fourquet, Mater. Res. Bull. 23 (1988) 447, with weighted
/// residuals, and is solved jointly with the free parameters so that their uncertainties
/// include the intensities.
pub fn lebail(setup: &Setup, params: &Params, cancel: &Cancel) -> Result<Outcome, EngineError> {
    if setup.sigma().is_none() {
        return Err(EngineError::NoWeighting);
    }
    check_bounds(params)?;
    let params = Resolved::new(params)?.params;
    let model = Model::new(setup)?;
    for (name, param) in &params {
        if param.state != State::Fixed
            && let Some(reason) = model.no_lebail(name)
        {
            return Err(EngineError::Unsupported(reason));
        }
    }
    settle(
        &params,
        |params| Model::new(setup)?.with_observed_reflections(params),
        |model, params| {
            let start = partition(setup, model, params)?;
            refine(setup, model, params, Some(start), cancel)
        },
        // A cell that moved can bring other reflections into the data.
        |old, new| new.reflections() == old.reflections(),
    )
}

/// I_k ← Σ_i (y_i - b_i) I_k φ_ki / Σ_j I_j φ_ji, from equal intensities: exactly overlapped
/// reflections stay equal.
fn partition(setup: &Setup, model: &Model, params: &Params) -> Result<Vec<f64>, EngineError> {
    let count = model.reflection_count();
    let shapes = model.evaluate(params, &Intensities::Extracted(&vec![1.0; count]), &[])?;
    let net: Vec<f64> = setup
        .data
        .intensity
        .iter()
        .zip(&shapes.background)
        .map(|(y, b)| (y - b).max(0.0))
        .collect();
    let mut intensities = vec![1.0; count];
    for _ in 0..PARTITION_CYCLES {
        let mut calculated = vec![0.0; net.len()];
        for (column, intensity) in shapes.reflections.iter().zip(&intensities) {
            for (y, v) in calculated[column.start..].iter_mut().zip(&column.values) {
                *y += intensity * v;
            }
        }
        for (column, intensity) in shapes.reflections.iter().zip(&mut intensities) {
            let (mut shared, mut area) = (0.0, 0.0);
            for (i, v) in column.values.iter().enumerate() {
                let sample = column.start + i;
                if calculated[sample] > 0.0 {
                    shared += v * net[sample] / calculated[sample];
                }
                area += v;
            }
            *intensity *= if area > 0.0 { shared / area } else { 0.0 };
        }
    }
    Ok(intensities)
}

fn refine(
    setup: &Setup,
    model: &Model,
    params: &Params,
    extracted: Option<Vec<f64>>,
    cancel: &Cancel,
) -> Result<Outcome, EngineError> {
    let sigma = setup.sigma().ok_or(EngineError::NoWeighting)?;
    let quantities = match extracted {
        Some(_) => None,
        None => Quantities::new(setup)?,
    };
    let mut unknowns = Vec::new();
    let mut tied_limits = Vec::new();
    for (name, param) in params {
        if !model.contains(name) {
            return Err(model.missing(name));
        }
        let [mut low, mut high] = model.limits(name, params)?;
        match param.state {
            State::Fixed => {}
            State::Free { min, max } => {
                low = min.map_or(low, |min| min.max(low));
                high = max.map_or(high, |max| max.min(high));
                if !(low < high && (low..=high).contains(&param.value)) {
                    return Err(EngineError::Unsupported(format!(
                        "{name} starts at {}, outside the {low} to {high} the model allows",
                        param.value
                    )));
                }
                unknowns.push(Unknown {
                    value: param.value,
                    limits: [low, high],
                    degenerate: false,
                });
            }
            State::Tied(_) => tied_limits.push((name, [low, high])),
        }
    }
    let Resolved { free, .. } = Resolved::new(params)?;
    if free.is_empty() && extracted.is_none() {
        return Err(EngineError::Unsupported("no free parameter".into()));
    }
    let named = free.len();
    unknowns.extend(extracted.iter().flatten().map(|&value| Unknown {
        value,
        limits: [0.0, f64::INFINITY],
        degenerate: true,
    }));
    let ties: Vec<String> = params
        .iter()
        .filter(|(_, param)| matches!(param.state, State::Tied(_)))
        .map(|(name, _)| name.clone())
        .collect();
    let wanted: Vec<String> = free.iter().chain(&ties).cloned().collect();
    let at = |values: &[f64]| {
        let mut moved = params.clone();
        for (name, value) in free.iter().zip(values) {
            moved.get_mut(name).expect("same keys").value = *value;
        }
        let mut now = Resolved::new(&moved)?;
        for (name, [low, high]) in &tied_limits {
            let value = &mut now.params.get_mut(*name).expect("same keys").value;
            let within = value.clamp(*low, *high);
            // Rounding of a step that ends at the limit.
            if (*value - within).abs() > 1.0e-9 * (1.0 + within.abs()) {
                return Err(EngineError::Unsupported(format!(
                    "{name} = {value} is outside the {low} to {high} the model allows"
                )));
            }
            *value = within;
        }
        model.check_conditions(&now.params)?;
        Ok(now)
    };
    let tied_conditions = tied_limits.iter().flat_map(|(name, [low, high])| {
        [(-low, 1.0), (*high, -1.0)].map(|(offset, sign)| (offset, vec![((*name).clone(), sign)]))
    });
    let conditions: Vec<(f64, Vec<(String, f64)>)> = (model.conditions().into_iter())
        .map(|condition| (condition.offset, condition.terms))
        .chain(tied_conditions.filter(|(offset, _)| offset.is_finite()))
        .collect();
    let constraints = |now: &Resolved| -> Vec<Constraint> {
        conditions
            .iter()
            .filter_map(|(offset, terms)| {
                let mut offset = *offset;
                let mut coefficients = vec![0.0; named];
                for (name, c) in terms {
                    offset += c * now.params[name].value;
                    for (total, slope) in coefficients.iter_mut().zip(now.slopes(name)) {
                        *total += c * slope;
                    }
                }
                let terms: Vec<(usize, f64)> = coefficients
                    .into_iter()
                    .enumerate()
                    .filter(|(_, c)| *c != 0.0)
                    .collect();
                for &(i, c) in &terms {
                    offset -= c * now.params[&free[i]].value;
                }
                (!terms.is_empty()).then_some(Constraint { offset, terms })
            })
            .collect()
    };
    let evaluate = |values: &[f64]| {
        let now = at(values)?;
        let intensities = match &extracted {
            Some(_) => Intensities::Extracted(&values[named..]),
            None => Intensities::Structure,
        };
        let Evaluation {
            y,
            background,
            mut columns,
            reflections,
        } = model.evaluate(&now.params, &intensities, &wanted)?;
        for (name, column) in ties.iter().zip(columns.split_off(named)) {
            for (target, slope) in columns.iter_mut().zip(now.slopes(name)) {
                if slope != 0.0 {
                    add(target, &column, slope);
                }
            }
        }
        columns.extend(reflections);
        Ok(Point {
            y,
            columns,
            constraints: constraints(&now),
            detail: background,
        })
    };
    let relative = setup.data.sigma.is_none() && setup.weighting == Some(Weighting::Unit);
    let problem = Problem {
        observed: &setup.data.intensity,
        sigma: &sigma,
        relative,
        max_iterations: setup.max_iterations,
        cancel,
    };
    let fit = problem.minimize(&unknowns, evaluate)?;

    let now = at(&fit.values)?;
    let refined = &now.params;
    let factors = RFactors::new(
        &setup.data.intensity,
        &fit.point.y,
        &fit.point.detail,
        &sigma,
        relative,
        fit.active.len(),
    );
    let size = fit.active.len();
    let position = |unknown: usize| {
        let position = fit.active.iter().position(|&i| i == unknown);
        position.filter(|_| !fit.covariance.is_empty())
    };
    let variance = |row: usize| fit.covariance[row * size + row];
    let unit = if relative { factors.chi2 } else { 1.0 };
    let esd = |sources: &[(usize, f64)]| {
        let known: Vec<(usize, f64)> = (sources.iter())
            .filter_map(|&(unknown, slope)| Some((position(unknown)?, slope)))
            .collect();
        let pairs = known.iter().flat_map(|a| known.iter().map(move |b| (a, b)));
        let total: f64 = pairs
            .map(|(&(i, a), &(j, b))| a * b * fit.covariance[i * size + j])
            .sum();
        (!known.is_empty()).then(|| (unit * total.max(0.0)).sqrt())
    };
    let at_limit = |unknown: usize| {
        let [low, high] = unknowns[unknown].limits;
        fit.held.contains(&unknown) || fit.values[unknown] <= low || fit.values[unknown] >= high
    };
    let mut values = Vec::new();
    for (name, param) in params {
        if param.state == State::Fixed {
            continue;
        }
        let sources: Vec<(usize, f64)> = (now.slopes(name).into_iter().enumerate())
            .filter(|(_, slope)| *slope != 0.0)
            .collect();
        values.push(Value {
            name: name.clone(),
            value: refined[name].value,
            esd: esd(&sources),
            at_bound: !sources.is_empty() && sources.iter().all(|&(i, _)| at_limit(i)),
        });
    }
    let mut unresolved = Vec::new();
    for a in 0..named {
        for b in a + 1..named {
            if let (Some(i), Some(j)) = (position(a), position(b))
                && fit.covariance[i * size + j].abs()
                    > CORRELATION * (variance(i) * variance(j)).sqrt()
            {
                unresolved.push((free[a].clone(), free[b].clone()));
            }
        }
    }
    let mut warnings: Vec<String> = model.shape_warning(refined)?.into_iter().collect();
    warnings.extend(model.cautions(params));
    if extracted.is_none() {
        warnings.extend(model.structure_warnings());
        warnings.extend(model.displacement_warnings(refined)?);
    }
    let mut fractions = Vec::new();
    if let Some(quantities) = quantities {
        let at = |params: &Params| Ok::<_, EngineError>(quantities.at(&model.contents(params)?));
        let (found, cautions) = at(refined)?;
        fractions = found;
        warnings.extend(cautions);
        let mut sources = vec![Vec::new(); fractions.len()];
        for (unknown, name) in free.iter().enumerate() {
            let Some(row) = position(unknown) else {
                continue;
            };
            let step = 0.01 * variance(row).sqrt();
            let side = |sign: f64| {
                let mut moved = params.clone();
                for (name, value) in free.iter().zip(&fit.values) {
                    moved.get_mut(name).expect("same keys").value = *value;
                }
                moved.get_mut(name).expect("same keys").value += sign * step;
                Ok::<_, EngineError>(at(&Resolved::new(&moved)?.params)?.0)
            };
            let (up, down) = (side(1.0)?, side(-1.0)?);
            for ((sources, up), down) in sources.iter_mut().zip(&up).zip(&down) {
                sources.push((unknown, (up.value - down.value) / (2.0 * step)));
            }
        }
        for (fraction, sources) in fractions.iter_mut().zip(&sources) {
            fraction.esd = esd(sources);
        }
    }
    let extracted = &fit.values[named..];
    let zeros = extracted.iter().filter(|&&value| value <= 0.0).count();
    if zeros > 0 {
        warnings.push(format!(
            "{zeros} of {} Le Bail intensities are held at zero, which can bias the cell and the \
             widths by up to 0.5 esd",
            extracted.len()
        ));
    }
    let status = match fit.end {
        End::Converged => Status::Converged,
        End::Cancelled => Status::Cancelled,
        End::Iterations => Status::NotConverged("max_iterations".into()),
        End::Stalled(distance) => Status::NotConverged(format!(
            "no step lowers χ², predicted minimum {distance:.2} esd away"
        )),
        End::Undetermined(unknowns) => {
            let names: Vec<&str> = unknowns
                .iter()
                .filter_map(|&i| free.get(i).map(String::as_str))
                .collect();
            Status::NotConverged(format!("not determined by the data: {}", names.join(", ")))
        }
    };
    Ok(Outcome {
        status,
        iterations: fit.iterations,
        factors,
        values,
        fractions,
        unresolved,
        warnings,
        phases: model.phases(refined)?,
        params: now.params,
        calculated: fit.point.y,
        background: fit.point.detail,
    })
}

fn add(target: &mut Column, source: &Column, factor: f64) {
    debug_assert_eq!(
        (target.start, target.values.len()),
        (source.start, source.values.len())
    );
    for (t, s) in target.values.iter_mut().zip(&source.values) {
        *t += factor * s;
    }
}
