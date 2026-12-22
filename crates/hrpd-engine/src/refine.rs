//! Rietveld and Le Bail refinement: one least-squares problem over one calculated pattern.

use crate::fit::{Constraint, End, Point, Problem, Unknown};
use crate::model::{Cancel, Outcome, Param, Params, Setup, State, Status, Value};
use crate::pattern::{Column, Evaluation, Intensities, Model, PROFILE};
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
}

/// The calculated pattern at the given parameter values, without refinement.
pub fn calculate(setup: &Setup, params: &Params) -> Result<Calculation, EngineError> {
    let params = apply_ties(params)?;
    let model = Model::new(setup)?.with_reflections(&params)?;
    let result = model.evaluate(&params, &Intensities::Structure, &[])?;
    Ok(Calculation {
        calculated: result.y,
        background: result.background,
    })
}

fn apply_ties(params: &Params) -> Result<Params, EngineError> {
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

/// Refine the free parameters. The inputs are not modified.
pub fn rietveld(setup: &Setup, params: &Params, cancel: &Cancel) -> Result<Outcome, EngineError> {
    check_bounds(params)?;
    settle(
        &apply_ties(params)?,
        |params| Model::new(setup)?.with_reflections(params),
        |model, params| refine(setup, model, params, None, cancel),
        |_, _| true,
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
    let params = apply_ties(params)?;
    let model = Model::new(setup)?;
    for (name, param) in &params {
        if model.is_structural(name) && !matches!(param.state, State::Fixed) {
            return Err(EngineError::Unsupported(format!(
                "{name} is not a Le Bail parameter"
            )));
        }
    }
    settle(
        &params,
        |params| {
            let mut model = Model::new(setup)?.with_reflections(params)?;
            model.retain_observed(params)?;
            Ok(model)
        },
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
    let mut free = Vec::new();
    let mut ties = Vec::new();
    let mut unknowns = Vec::new();
    for (name, param) in params {
        if !model.contains(name) {
            return Err(EngineError::UnknownParameter(name.clone()));
        }
        if let State::Free { min, max } = param.state {
            let [mut low, mut high] = model.limits(name, params)?;
            low = min.map_or(low, |min| min.max(low));
            high = max.map_or(high, |max| max.min(high));
            if !(low < high && (low..=high).contains(&param.value)) {
                return Err(EngineError::Unsupported(format!(
                    "{name} starts at {}, outside the {low} to {high} the model allows",
                    param.value
                )));
            }
            free.push(name.clone());
            unknowns.push(Unknown {
                value: param.value,
                limits: [low, high],
                degenerate: false,
            });
        }
    }
    for (name, param) in params {
        if let State::Tied { source, factor, .. } = &param.state
            && let Some(index) = free.iter().position(|n| n == source)
        {
            ties.push((name.clone(), index, *factor));
        }
    }
    if free.is_empty() && extracted.is_none() {
        return Err(EngineError::Unsupported("no free parameter".into()));
    }
    let constraints = model
        .width_limits()
        .into_iter()
        .filter_map(|(_, mut offset, coefficients)| {
            let mut terms = Vec::new();
            for ((name, _), c) in PROFILE.iter().zip(coefficients) {
                let (source, factor) = match &params[*name].state {
                    State::Tied { source, factor, .. } => (source.as_str(), *factor),
                    _ => (*name, 1.0),
                };
                offset += c * params[*name].value;
                if let Some(index) = free.iter().position(|n| n == source)
                    && c * factor != 0.0
                {
                    offset -= c * factor * params[source].value;
                    terms.push((index, c * factor));
                }
            }
            (!terms.is_empty()).then_some(Constraint { offset, terms })
        })
        .collect::<Vec<_>>();
    let named = free.len();
    unknowns.extend(extracted.iter().flatten().map(|&value| Unknown {
        value,
        limits: [0.0, f64::INFINITY],
        degenerate: true,
    }));
    let wanted: Vec<String> = free
        .iter()
        .cloned()
        .chain(ties.iter().map(|(name, ..)| name.clone()))
        .collect();
    let at = |values: &[f64]| {
        let mut moved = params.clone();
        for (name, value) in free.iter().zip(values) {
            moved.get_mut(name).expect("same keys").value = *value;
        }
        apply_ties(&moved)
    };
    let evaluate = |values: &[f64]| {
        let moved = at(values)?;
        let intensities = match &extracted {
            Some(_) => Intensities::Extracted(&values[named..]),
            None => Intensities::Structure,
        };
        let Evaluation {
            y,
            background,
            mut columns,
            reflections,
        } = model.evaluate(&moved, &intensities, &wanted)?;
        for (tied, (_, source, factor)) in columns.split_off(named).iter().zip(&ties) {
            add(&mut columns[*source], tied, *factor);
        }
        columns.extend(reflections);
        Ok(Point {
            y,
            columns,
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
    let fit = problem.minimize(&unknowns, &constraints, evaluate)?;

    let refined = at(&fit.values)?;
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
    let esd = |unknown: usize| position(unknown).map(|row| (unit * variance(row)).sqrt());
    let at_limit = |unknown: usize| {
        let [low, high] = unknowns[unknown].limits;
        fit.held.contains(&unknown) || fit.values[unknown] <= low || fit.values[unknown] >= high
    };
    let mut values = Vec::new();
    for (name, param) in params {
        let value = refined[name].value;
        let (source, factor) = match &param.state {
            State::Fixed => continue,
            State::Free { .. } => (free.iter().position(|n| n == name), 1.0),
            State::Tied { source, factor, .. } => {
                (free.iter().position(|n| n == source), factor.abs())
            }
        };
        values.push(Value {
            name: name.clone(),
            value,
            esd: source.and_then(esd).map(|e| e * factor),
            at_bound: source.is_some_and(at_limit),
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
    let mut warnings: Vec<String> = model.axial_warning(&refined)?.into_iter().collect();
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
        unresolved,
        warnings,
        phases: model.phases(&refined)?,
        params: refined,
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
