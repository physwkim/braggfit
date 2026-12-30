//! Rietveld and Le Bail refinement: one least-squares problem over all patterns.

use std::cell::RefCell;
use std::collections::BTreeMap;
use std::ops::Range;
use std::sync::Arc;

use crate::engine::experiment::{Patterns, Reflections, Stack, add};
use crate::engine::extraction::Tie;
use crate::engine::fit::{
    Calculated, Constraint, End, Hold, Loose, Point, Problem, Unknown, nearest,
};
use crate::engine::known::resolve;
use crate::engine::likelihood::{Counts, following};
use crate::engine::model::{
    Control, Fitted, Measured, Outcome, Param, Params, Setup, State, Status, Texture, Value,
    Watched,
};
use crate::engine::pattern::{
    Areas, Column, Division, Extracted, Floor, Intensities, Model, Pair, excess,
};
use crate::engine::quantity::Quantities;
use crate::engine::restraints::Covariance;
use crate::engine::terms::{Condition, HeldBackground, beyond};
use crate::engine::tie::Resolved;
use crate::engine::tof::Bank;
use crate::engine::{EngineError, IntensityList, Phase, RFactors, Weighting};

/// A share of a mixture this near to 0 or 1 is held there.
const AT_THE_EDGE: f64 = 1.0e-5;
/// Le Bail cycles that turn equal intensities into a starting set for the joint fit.
const PARTITION_CYCLES: usize = 10;
/// Correlation above which a pair of parameters is reported as not separated.
const CORRELATION: f64 = 0.98;

fn percentile(values: &[f64], fraction: f64) -> f64 {
    let mut sorted = values.to_vec();
    sorted.sort_by(f64::total_cmp);
    sorted[((sorted.len() - 1) as f64 * fraction) as usize]
}

/// Every parameter, all fixed, with CIF values; no pattern is calculated for it, so that scales and
/// background say nothing of the data.
pub fn parameters<'a>(patterns: impl Into<Patterns<'a>>) -> Result<Params, EngineError> {
    unscaled(&Stack::new(&patterns.into(), &Reflections::None)?)
}

fn unscaled(stack: &Stack) -> Result<Params, EngineError> {
    Ok(stack.known.resolve(&stack.defaults())?.params)
}

/// The phases of every pattern with the values of `params`, and with all that symmetry ties to them,
/// as [`Outcome`] has them; no pattern is calculated.
pub fn phases_at<'a>(
    patterns: impl Into<Patterns<'a>>,
    params: &Params,
) -> Result<Vec<Vec<Phase>>, EngineError> {
    let stack = Stack::new(&patterns.into(), &Reflections::Placed(params))?;
    let params = stack.known.resolve(params)?.params;
    (stack.parts.iter())
        .map(|part| {
            let phases = part.model.phases(&part.local(&params)?);
            phases.map_err(|error| part.explain(error))
        })
        .collect()
}

/// [`parameters`] with scales and a background estimated from the data.
pub fn initial_parameters<'a>(patterns: impl Into<Patterns<'a>>) -> Result<Params, EngineError> {
    let stack = Stack::new(&patterns.into(), &Reflections::None)?;
    let mut params = unscaled(&stack)?;
    for part in &stack.parts {
        let mut local = part.local(&params)?;
        let start = local.clone();
        if let Some(background) = local.get_mut("pattern/background/0") {
            let above = part.model.above_parts(&start);
            background.value = percentile(&above.map_err(|error| part.explain(error))?, 0.1);
        }
        estimate_scales(part.setup, &mut local).map_err(|error| part.explain(error))?;
        for (name, param) in part.global(local) {
            params.insert(name, param);
        }
    }
    Ok(params)
}

/// `params` with the scales estimated again, at the values that they have now: those of
/// [`initial_parameters`] are of its own peak widths. A pattern with a scale that `keep` names, or
/// a tied one, stays as it is.
pub fn estimated_scales<'a>(
    patterns: impl Into<Patterns<'a>>,
    params: &Params,
    keep: impl Fn(&str) -> bool,
) -> Result<Params, EngineError> {
    let stack = Stack::new(&patterns.into(), &Reflections::None)?;
    let known = stack.known.resolve(params)?.params;
    let mut params = params.clone();
    for part in &stack.parts {
        let mut local = part.local(&known)?;
        let start = local.clone();
        estimate_scales(part.setup, &mut local).map_err(|error| part.explain(error))?;
        let before: Params = part.global(start).collect();
        let changed = part.global(local);
        let changed = changed.filter(|(name, param)| before[name].value != param.value);
        let scales: Vec<(String, Param)> = changed.collect();
        let is_kept = |name: &str| keep(name) || matches!(params[name].state, State::Tied(_));
        if !scales.iter().any(|(name, _)| is_kept(name)) {
            for (name, scale) in scales {
                params.get_mut(&name).expect("one of them").value = scale.value;
            }
        }
    }
    Ok(params)
}

/// Whether a parameter of a phase is its scale or that of one of its domains
/// ([`crate::engine::IntensityList::domain_scales`]).
#[must_use]
pub fn is_scale(name: &str) -> bool {
    name.strip_prefix("scale")
        .is_some_and(|number| number.bytes().all(|b| b.is_ascii_digit()))
}

/// One common phase scale from linear least squares against the starting background. A pattern
/// with a phase without atoms has none: it serves a Le Bail fit alone. Nor has one that waits for
/// scattering lengths.
fn estimate_scales(setup: &Setup, params: &mut Params) -> Result<(), EngineError> {
    let mut phases = setup.phases.iter();
    if phases.any(|p| p.atoms().is_empty() && p.intensities.is_none() && !p.lebail) {
        return Ok(());
    }
    // The flat stand-in of a project without data, too.
    let flat = setup.data.intensity.windows(2).all(|two| two[0] == two[1]);
    if flat && IntensityList::of(setup).is_none() {
        return Ok(());
    }
    let model = Model::new(setup)?;
    if model.lacks_lengths() {
        return Ok(());
    }
    let model = model.with_reflections(params)?;
    let calculation = model.evaluate(params, &Intensities::Structure, &[])?;
    // Any weighting serves for an estimate; the caller's choice is not changed.
    let sigma = setup.sigma();
    let (mut top, mut bottom) = (0.0, 0.0);
    for i in 0..setup.data.intensity.len() {
        let peak = calculation.y[i] - calculation.background[i];
        let weight = sigma.as_ref().map_or(1.0, |s| 1.0 / (s[i] * s[i]));
        top += weight * peak * (setup.data.intensity[i] - calculation.background[i]);
        bottom += weight * peak * peak;
    }
    let factor = top / bottom;
    if factor.is_finite() && factor > 0.0 {
        for phase in setup.phases.iter().filter(|phase| !phase.lebail) {
            let start = format!("{}/", phase.name);
            let own = (params.iter_mut())
                .filter(|(name, _)| name.strip_prefix(&start).is_some_and(is_scale));
            own.for_each(|(_, param)| param.value *= factor);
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

fn texture_warnings(textures: &[Texture]) -> impl Iterator<Item = String> {
    let negative = textures.iter().filter(|t| t.distribution.is_negative());
    negative.map(
        |Texture {
             phase,
             distribution,
         }| {
            format!(
                "{phase}: the orientation distribution goes down to {:.2}, and no specimen has a \
             negative one: use a lower order, or look for another cause of the intensities",
                distribution.lowest
            )
        },
    )
}

/// The calculated pattern at the given parameter values, without refinement.
pub fn calculate(setup: &Setup, params: &Params) -> Result<Calculation, EngineError> {
    calculated(setup, &Resolved::new(params)?.params, &[])
}

/// `params` with the tied ones calculated: the formulas know them by their names in the whole
/// experiment, not in one pattern.
fn calculated(
    setup: &Setup,
    params: &Params,
    extracted: &[Extracted],
) -> Result<Calculation, EngineError> {
    let model = Model::new(setup)?.with_known_reflections(params, extracted)?;
    let areas = model.areas(extracted, params)?;
    let result = model.evaluate(params, &Intensities::Extracted(&areas), &[])?;
    let result = model.filtered(result, params, &[])?;
    let mut warnings = model.structure_warnings();
    warnings.extend(model.atom_warnings(params)?);
    warnings.extend(model.range_warnings());
    warnings.extend(model.lifted_warnings(params)?);
    warnings.extend(model.left_out(params)?);
    let missing = model.extracted_phases();
    let missing = missing.filter(|name| extracted.iter().all(|own| own.phase != **name));
    warnings.extend(missing.map(|name| {
        format!(
            "{name}: its intensities are extracted by a fit alone, and it is not in the \
             calculated pattern"
        )
    }));
    warnings.extend(texture_warnings(&model.textures(params)?));
    Ok(Calculation {
        calculated: result.y,
        background: result.background,
        warnings,
    })
}

/// [`calculate`] for every pattern.
pub fn calculate_all<'a>(
    patterns: impl Into<Patterns<'a>>,
    params: &Params,
) -> Result<Vec<Calculation>, EngineError> {
    calculate_extracted(patterns, params, &[])
}

/// [`calculate_all`] with the intensities that a [fit](crate::engine::Fitted::extracted) took from the
/// data, by pattern. A reflection that is not among them has none.
pub fn calculate_extracted<'a>(
    patterns: impl Into<Patterns<'a>>,
    params: &Params,
    extracted: &[Vec<Extracted>],
) -> Result<Vec<Calculation>, EngineError> {
    let patterns = patterns.into();
    let params = resolve(patterns.clone(), params)?;
    let stack = Stack::new(&patterns, &Reflections::Calculated(&params))?;
    let parts = stack.parts.iter().enumerate();
    parts
        .map(|(i, part)| {
            let own = extracted.get(i).map_or(&[][..], Vec::as_slice);
            calculated(part.setup, &part.local(&params)?, own)
        })
        .collect()
}

/// Says why a parameter is missing when symmetry is the reason.
#[must_use]
pub fn explain<'a>(patterns: impl Into<Patterns<'a>>, error: EngineError) -> EngineError {
    match (error, Stack::new(&patterns.into(), &Reflections::None)) {
        (EngineError::UnknownParameter(name), Ok(stack)) => stack.missing(&name),
        (error, _) => error,
    }
}

/// The parameter all patterns share that `name`, `<pattern>/<phase>/…`, takes the place of in its
/// pattern once it is among the parameters.
pub fn shared<'a>(
    patterns: impl Into<Patterns<'a>>,
    name: &str,
) -> Result<Option<String>, EngineError> {
    let stack = Stack::new(&patterns.into(), &Reflections::None)?;
    Ok(stack.shared(name).map(str::to_owned))
}

/// σ of one pattern from its calculated values.
enum Weigher<'a> {
    Counts(Counts),
    Shelx {
        intensity: &'a [f64],
        sigma: Vec<f64>,
        /// sin θ/λ
        place: Vec<f64>,
        weighting: Weighting,
    },
    Chi2 {
        intensity: &'a [f64],
        sigma: &'a [f64],
    },
}

/// Share of Σ (I/σ)² under which a misfit is rounding, and no χ² to weigh by.
const EXACT: f64 = 1.0e-14;

impl<'a> Weigher<'a> {
    /// `place` is asked for where the weights go by it.
    fn new(
        setup: &'a Setup,
        place: impl FnOnce() -> Result<Vec<f64>, EngineError>,
    ) -> Result<Option<Self>, EngineError> {
        let data = &setup.data;
        Ok(match (setup.weighting, data.sigma.as_deref()) {
            (Some(Weighting::Likelihood), sigma) => {
                Some(Self::Counts(Counts::new(&data.intensity, sigma)?))
            }
            (Some(weighting @ Weighting::Shelx { .. }), _) => setup
                .errors()
                .map(|sigma| -> Result<Self, EngineError> {
                    Ok(Self::Shelx {
                        intensity: &data.intensity,
                        place: match weighting.is_of_list() {
                            true => place()?,
                            false => vec![0.0; sigma.len()],
                        },
                        sigma,
                        weighting,
                    })
                })
                .transpose()?,
            (Some(Weighting::Chi2), Some(sigma)) => Some(Self::Chi2 {
                intensity: &data.intensity,
                sigma,
            }),
            _ => None,
        })
    }

    /// `free` parameters have a say in the pattern.
    fn sigma(&self, calculated: &[f64], free: usize) -> Result<Vec<f64>, EngineError> {
        let (intensity, sigma, place, weighting) = match self {
            Self::Counts(counts) => return counts.sigma(calculated),
            Self::Chi2 { intensity, sigma } => {
                let root = chi2(intensity, sigma, calculated, free)?.sqrt();
                return Ok(sigma.iter().map(|sigma| root * sigma).collect());
            }
            Self::Shelx {
                intensity,
                sigma,
                place,
                weighting,
            } => (intensity, sigma, place, *weighting),
        };
        let Weighting::Shelx { a, b, c, d, e, f } = weighting else {
            unreachable!("it is made for these alone");
        };
        let points = intensity.iter().zip(sigma).zip(calculated).zip(place);
        (1..)
            .zip(points)
            .map(|(n, (((intensity, sigma), calculated), s))| {
                let p = f * intensity.max(0.0) + (1.0 - f) * calculated;
                let variance = sigma * sigma + (a * p).powi(2) + b * p + d + e * s;
                let q = match c * s * s {
                    0.0 => 1.0,
                    exponent if exponent > 0.0 => exponent.exp(),
                    exponent => -exponent.exp_m1(),
                };
                if variance > 0.0 && (variance / q).is_normal() {
                    return Ok((variance / q).sqrt());
                }
                Err(EngineError::Unsupported(format!(
                    "the SHELX weights leave intensity {n} of the data without a positive \
                     variance: {variance}"
                )))
            })
            .collect()
    }
}

/// The reduced χ² of a list with the σ it carries.
fn chi2(
    intensity: &[f64],
    sigma: &[f64],
    calculated: &[f64],
    free: usize,
) -> Result<f64, EngineError> {
    let sum = |of: &dyn Fn(usize) -> f64| -> f64 {
        (0..sigma.len()).map(|i| (of(i) / sigma[i]).powi(2)).sum()
    };
    let misfit = sum(&|i| intensity[i] - calculated[i]);
    if free < sigma.len() && misfit > EXACT * sum(&|i| intensity[i]) {
        return Ok(misfit / (sigma.len() - free) as f64);
    }
    Err(EngineError::Unsupported(format!(
        "weights that follow χ² need a misfit: {free} parameters reproduce the {} intensities of \
         the list",
        sigma.len()
    )))
}

/// The σ that a fit of `free` parameters with this calculated pattern was weighted by: those that
/// [follow](Weighting::follows) it, or [`Setup::sigma`].
pub fn sigma_of(
    setup: &Setup,
    calculated: &[f64],
    free: usize,
) -> Result<Option<Vec<f64>>, EngineError> {
    let place = || {
        let params = Resolved::new(&initial_parameters(setup)?)?.params;
        let model = Model::new(setup)?.with_reflections(&params)?;
        model.sines_over_lambda(&params)
    };
    match Weigher::new(setup, place)? {
        Some(weigher) => Ok(Some(setup.weighed(weigher.sigma(calculated, free)?))),
        None => Ok(setup.sigma()),
    }
}

const PLAIN: &str = "the weights that follow the calculated pattern were not used: the fit ended \
                     before them, and its values and R factors are those with the σ of the data";

/// Repeats a fit until the σ of the patterns whose weights [follow](Weighting::follows) are those
/// of their calculated patterns. The σ stay fixed within a fit: see [`Counts::maximize`].
///
/// The first fit has the σ of the data, which a model can fail to converge with that converges
/// with its own weights: it is only the start, and it need not converge.
fn weighted(
    patterns: &Patterns,
    params: &Params,
    control: &Control,
    fit: impl Fn(&Patterns, &Params, &Control) -> Result<Outcome, EngineError>,
) -> Result<Outcome, EngineError> {
    let given: Vec<&Setup> = patterns.setups().collect();
    let place = |i: usize| {
        let start = resolve(patterns.clone(), params)?;
        let stack = Stack::new(patterns, &Reflections::Calculated(&start))?;
        let part = &stack.parts[i];
        let sines = part.model.sines_over_lambda(&part.local(&start)?);
        sines.map_err(|error| part.explain(error))
    };
    let mut chosen: Vec<(usize, Weigher)> = Vec::new();
    for (i, setup) in given.iter().enumerate() {
        chosen.extend(Weigher::new(setup, || place(i))?.map(|weigher| (i, weigher)));
    }
    if chosen.is_empty() {
        return fit(patterns, params, control);
    }
    let mut setups: Vec<Setup> = given.iter().map(|&setup| setup.clone()).collect();
    // Where the values of each chosen pattern are among those of all of them.
    let mut end = 0;
    let places: Vec<Range<usize>> = (chosen.iter())
        .map(|(i, _)| {
            let start = end;
            end += given[*i].data.intensity.len();
            start..end
        })
        .collect();
    let parts = || chosen.iter().zip(&places);
    let start: Vec<f64> = (chosen.iter())
        .flat_map(|(i, _)| given[*i].errors().expect("a weighting is chosen"))
        .collect();
    let mut params = params.clone();
    let mut control = control.clone();
    let mut of_data = true;
    let mut unfinished = None;
    let free = RefCell::new(vec![0; chosen.len()]);
    let weigh = |calculated: &[f64]| {
        let free = free.borrow();
        let own = (parts().zip(&*free))
            .map(|(((_, weigher), own), free)| weigher.sigma(&calculated[own.clone()], *free));
        Ok(own.collect::<Result<Vec<_>, _>>()?.concat())
    };
    let found = following(&start, weigh, |sigma| {
        for ((i, _), own) in parts() {
            Arc::make_mut(&mut setups[*i].data).sigma = Some(sigma[own.clone()].to_vec());
        }
        unfinished = None;
        let start = std::mem::take(&mut of_data);
        let outcome = fit(&patterns.with_setups(&setups), &params, &control)?;
        control = control.following(&outcome);
        if outcome.status != Status::Converged {
            let last = !start || outcome.status == Status::Cancelled;
            let mut kept = outcome.clone();
            if start {
                kept.warnings.push(PLAIN.into());
            }
            unfinished = Some(kept);
            if last {
                return Err(EngineError::Unsupported("the fit has not converged".into()));
            }
        }
        params.clone_from(&outcome.params);
        *free.borrow_mut() = (chosen.iter())
            .map(|(i, _)| outcome.patterns[*i].factors.free)
            .collect();
        let calculated = (chosen.iter()).map(|(i, _)| &outcome.patterns[*i].calculated[..]);
        let calculated = calculated.collect::<Vec<_>>().concat();
        Ok((outcome, calculated))
    });
    if let Some(outcome) = unfinished {
        return Ok(outcome);
    }
    let found = found?;
    let deviances = parts().filter_map(|((_, weigher), own)| match weigher {
        Weigher::Counts(counts) => Some(counts.deviance(&found.calculated[own.clone()])),
        Weigher::Shelx { .. } | Weigher::Chi2 { .. } => None,
    });
    let deviance = deviances.reduce(|sum, own| sum + own);
    let mut outcome = found.fit;
    outcome.deviance = deviance;
    for ((i, weigher), own) in parts() {
        if let Weigher::Chi2 { intensity, sigma } = weigher {
            let Fitted { name, factors, .. } = &outcome.patterns[*i];
            let chi2 = chi2(
                intensity,
                sigma,
                &found.calculated[own.clone()],
                factors.free,
            )?;
            let of = match given.len() {
                1 => String::new(),
                _ => format!("{name}: "),
            };
            outcome.warnings.push(format!(
                "{of}the σ of the list are {:.3} times those of the data, whose reduced χ² is \
                 {chi2:.3}",
                chi2.sqrt()
            ));
        }
    }
    if !found.settled {
        let reason = "the weights from the calculated pattern do not settle";
        outcome.status = Status::NotConverged(reason.into());
    }
    Ok(outcome)
}

/// The least χ² that restraints are weighted by: data without noise would leave them no weight.
const LEAST_PULL: f64 = 1.0e-6;
const PULLS: usize = 30;

/// Repeats a fit until the restraints that go by the reduced χ² of the patterns have its weight.
fn pulled(
    patterns: &Patterns,
    params: &Params,
    control: &Control,
    fit: impl Fn(&Patterns, &Params, &Control) -> Result<Outcome, EngineError>,
) -> Result<Outcome, EngineError> {
    let mut outcome = weighted(patterns, params, control, &fit)?;
    let Some(mut pull) = patterns.pull else {
        return Ok(outcome);
    };
    if outcome.restraints.is_empty() {
        return Ok(outcome);
    }
    for _ in 0..PULLS {
        if outcome.status != Status::Converged {
            return Ok(outcome);
        }
        let chi2 = outcome.factors.chi2.max(LEAST_PULL);
        if !chi2.is_finite() || (chi2 / pull - 1.0).abs() < 1.0e-3 {
            outcome.warnings.push(format!(
                "the restraints count {pull:.4} times, the reduced χ² of the patterns"
            ));
            return Ok(outcome);
        }
        pull = chi2;
        let control = control.following(&outcome);
        outcome = weighted(&patterns.pulled(pull), &outcome.params, &control, &fit)?;
    }
    let reason = "the weight of the restraints by χ² does not settle";
    outcome.status = Status::NotConverged(reason.into());
    Ok(outcome)
}

/// Refine the free parameters. The inputs are not modified.
pub fn rietveld<'a>(
    patterns: impl Into<Patterns<'a>>,
    params: &Params,
    control: &Control,
) -> Result<Outcome, EngineError> {
    check_bounds(params)?;
    let patterns = patterns.into();
    let (params, control) = match with_held_backgrounds(&patterns, params, control, rietveld_once)?
    {
        Held::Released(params, control) => (params, control),
        Held::Cancelled(outcome) => return Ok(*outcome),
    };
    pulled(&patterns, &params, &control, rietveld_once)
}

fn rietveld_once(
    patterns: &Patterns,
    params: &Params,
    control: &Control,
) -> Result<Outcome, EngineError> {
    settle(
        &resolve(patterns.clone(), params)?,
        |params| Stack::new(patterns, &Reflections::Calculated(params)),
        control,
        refine,
    )
}

enum Held {
    Released(Params, Control),
    Cancelled(Box<Outcome>),
}

/// The fits that [`HeldBackground`] asks for before the one of all parameters, and where they lead.
fn with_held_backgrounds(
    patterns: &Patterns,
    params: &Params,
    control: &Control,
    fit: impl Fn(&Patterns, &Params, &Control) -> Result<Outcome, EngineError>,
) -> Result<Held, EngineError> {
    let alone = patterns.names().count() == 1;
    let held: Vec<(String, usize)> = (patterns.names().zip(patterns.setups()))
        .map(|(name, setup)| {
            let name = if alone { "pattern" } else { name };
            (format!("{name}/background/"), HeldBackground::of(setup))
        })
        .collect();
    let mut at = params.clone();
    let mut control = control.clone();
    let mut done = 0;
    loop {
        let holds = |name: &str, own: &(String, usize)| own.1 > done && name.starts_with(&own.0);
        let is_free = |own: &Param| matches!(own.state, State::Free { .. });
        let now = held
            .iter()
            .filter(|own| (at.iter()).any(|(name, param)| is_free(param) && holds(name, own)));
        let Some(until) = now.map(|own| own.1).min() else {
            break;
        };
        let mut start = at.clone();
        for (name, param) in &mut start {
            if is_free(param) && held.iter().any(|own| holds(name, own)) {
                param.state = State::Fixed;
            }
        }
        if !start.values().any(is_free) {
            break;
        }
        let setups: Vec<Setup> = (patterns.setups())
            .map(|setup| Setup {
                max_iterations: until - done,
                ..setup.clone()
            })
            .collect();
        let mut outcome = fit(&patterns.with_setups(&setups), &start, &control)?;
        for (name, param) in &mut at {
            param.value = outcome.params[name].value;
        }
        if outcome.status == Status::Cancelled {
            outcome.params = at;
            return Ok(Held::Cancelled(Box::new(outcome)));
        }
        control = control.following(&outcome);
        done = match outcome.status {
            Status::Converged => usize::MAX,
            _ => until,
        };
    }
    Ok(Held::Released(at, control))
}

fn check_bounds(params: &Params) -> Result<(), EngineError> {
    for (name, Param { value, state }) in params {
        if let State::Free { min, max } = *state {
            let limits = [
                min.unwrap_or(f64::NEG_INFINITY),
                max.unwrap_or(f64::INFINITY),
            ];
            let [low, high] = limits;
            if !(value.is_finite() && low < high && low <= *value && *value <= high) {
                let fault = beyond(*value, limits);
                return Err(EngineError::Unsupported(format!(
                    "{name} starts at {value}, {fault}"
                )));
            }
        }
    }
    Ok(())
}

/// Fits after which what an extraction holds and ties no longer has to agree with the cell.
const DIVISIONS: usize = 8;

/// The reflections and the nodes in each bin stay fixed during a fit, so that χ² is smooth, as does
/// what an extraction holds and ties. Fit once more when the result calls for others, and until the
/// cell and the widths that come out are those that tell what is held and tied.
fn settle<'a>(
    params: &Params,
    build: impl Fn(&Params) -> Result<Stack<'a>, EngineError>,
    control: &Control,
    fit: impl Fn(&Stack, &Params, &Control) -> Result<Outcome, EngineError>,
) -> Result<Outcome, EngineError> {
    let model = build(params)?;
    let outcome = fit(&model, params, control)?;
    if outcome.status != Status::Converged {
        return Ok(outcome);
    }
    let again = build(&outcome.params)?;
    if model.same_reflections(&again)
        && model.nodes_serve(&outcome.params)?
        && model.division_serves(params, &outcome.params)?
    {
        return Ok(outcome);
    }
    let mut control = control.clone();
    let mut outcome = outcome;
    for _ in 1..DIVISIONS {
        control = control.following(&outcome);
        let start = outcome.params;
        outcome = fit(&again, &start, &control)?;
        if outcome.status != Status::Converged || again.division_serves(&start, &outcome.params)? {
            return Ok(outcome);
        }
    }
    outcome.warnings.push(
        "which reflections an extraction holds or ties still changes with the refined cell and \
         widths: change `region` or `within` a little"
            .into(),
    );
    Ok(outcome)
}

/// Le Bail extraction: the intensity of every reflection inside the data is an unknown
/// ≥ 0 and the structure takes no part. The minimum is the fixed point of the iterated
/// partition of Le Bail, Duroy & Fourquet, Mater. Res. Bull. 23 (1988) 447, with weighted
/// residuals, and is solved jointly with the free parameters so that their uncertainties
/// include the intensities.
pub fn lebail<'a>(
    patterns: impl Into<Patterns<'a>>,
    params: &Params,
    control: &Control,
) -> Result<Outcome, EngineError> {
    let patterns = patterns.into();
    if patterns.setups().any(|setup| setup.sigma().is_none()) {
        return Err(EngineError::NoWeighting);
    }
    check_bounds(params)?;
    let (params, control) = match with_held_backgrounds(&patterns, params, control, lebail_once)? {
        Held::Released(params, control) => (params, control),
        Held::Cancelled(outcome) => return Ok(*outcome),
    };
    pulled(&patterns, &params, &control, lebail_once)
}

fn lebail_once(
    patterns: &Patterns,
    params: &Params,
    control: &Control,
) -> Result<Outcome, EngineError> {
    let params = Resolved::new(params)?.params;
    settle(
        &params,
        |params| Stack::new(patterns, &Reflections::Observed(params)),
        control,
        refine,
    )
}

/// The parameters in `params` not fixed that a fit refuses, with the reason: those that only the
/// intensities would determine, of phases with [`crate::engine::Phase::lebail`], which takes these from the
/// data. [`lebail`] fits every phase so.
pub fn not_in_lebail<'a>(
    patterns: impl Into<Patterns<'a>>,
    params: &Params,
) -> Result<BTreeMap<String, String>, EngineError> {
    let now = Resolved::new(params)?.params;
    let stack = Stack::new(&patterns.into(), &Reflections::Calculated(&now))?;
    Ok(undetermined(&stack, &now)
        .map(|(name, reason)| (name.clone(), reason))
        .collect())
}

fn undetermined<'a>(
    stack: &'a Stack,
    params: &'a Params,
) -> impl Iterator<Item = (&'a String, String)> {
    let refined = params.iter().filter(|(_, own)| own.state != State::Fixed);
    refined.filter_map(|(name, _)| Some((name, stack.no_lebail(name)?)))
}

/// I_k ← Σ_i (y_i - b_i) I_k φ_ki / (r_i + Σ_j I_j φ_ji), from those of [`Division::start`],
/// whose ratio exactly overlapped reflections keep. r is what the phases that are not extracted calculate. Those
/// that are `held` stay so. With the derivatives by the intensities.
fn partition(
    (setup, model): (&Setup, &Model),
    params: &Params,
    Division { held, start, .. }: &Division,
) -> Result<(Vec<f64>, Vec<Column>), EngineError> {
    let count = held.len();
    if count == 0 {
        return Ok((Vec::new(), Vec::new()));
    }
    let shapes = model.evaluate(params, &Intensities::Extracted(&vec![1.0; count]), &[])?;
    let net: Vec<f64> = setup
        .data
        .intensity
        .iter()
        .zip(&shapes.background)
        .map(|(y, b)| (y - b).max(0.0))
        .collect();
    let rest = match model.is_extraction() {
        true => vec![0.0; net.len()],
        false => {
            let alone = model.evaluate(params, &Intensities::Structure, &[])?;
            let above = alone.y.iter().zip(&alone.background);
            above.map(|(y, b)| (y - b).max(0.0)).collect()
        }
    };
    let mut intensities: Vec<f64> = (held.iter().zip(start))
        .map(|(held, start)| held.unwrap_or(*start))
        .collect();
    for _ in 0..PARTITION_CYCLES {
        let mut calculated = rest.clone();
        for (column, intensity) in shapes.reflections.iter().zip(&intensities) {
            for (y, v) in calculated[column.start..].iter_mut().zip(&column.values) {
                *y += intensity * v;
            }
        }
        let open = (shapes.reflections.iter().zip(&mut intensities).zip(held))
            .filter(|(_, held)| held.is_none());
        for ((column, intensity), _) in open {
            *intensity *= Model::share(column, &net, &calculated).unwrap_or(0.0);
        }
    }
    Ok((intensities, shapes.reflections))
}

/// The minimum with the shares of every mixture between 0 and 1, and from there the one without
/// that condition: beyond, χ² has minima of its own, where the peaks are no longer like the data.
fn refine(stack: &Stack, params: &Params, control: &Control) -> Result<Outcome, EngineError> {
    let params = &stack.raised(params)?;
    let Some((start, shares)) = within_shares(stack, params)? else {
        return refine_with(stack, params, control, &[]);
    };
    let within = refine_with(stack, &start, control, &shares)?;
    let mut at_the_edge = false;
    for share in &shares {
        at_the_edge |= excess(share, &within.params)? < AT_THE_EDGE;
    }
    if within.status != Status::Converged || !at_the_edge {
        return Ok(within);
    }
    let control = control.following(&within);
    refine_with(stack, &within.params, &control, &[])
}

/// The nearest start with the shares of the mixtures between 0 and 1, and the conditions that keep
/// them there. `None` if nothing refined moves one, or if nothing is refined but only calculated.
fn within_shares(
    stack: &Stack,
    params: &Params,
) -> Result<Option<(Params, Vec<Condition>)>, EngineError> {
    let now = stack.known.resolve(params)?;
    let free = &now.free;
    let mut shares = stack.mixtures();
    shares.retain(|share| linear(share, &now, free).is_some());
    let calculated = stack.parts.iter().all(|p| p.setup.max_iterations == 0);
    if shares.is_empty() || calculated {
        return Ok(None);
    }
    let mut rows: Vec<Constraint> = (shares.iter())
        .filter_map(|share| linear(share, &now, free))
        .collect();
    for (i, name) in free.iter().enumerate() {
        if let State::Free { min, max } = params[name].state
            && rows.iter().any(|row| row.terms.iter().any(|t| t.0 == i))
        {
            let limits = [min.map(|min| (-min, 1.0)), max.map(|max| (max, -1.0))];
            rows.extend(
                limits
                    .into_iter()
                    .flatten()
                    .map(|(offset, sign)| Constraint {
                        offset,
                        terms: vec![(i, sign)],
                        held: vec![i],
                        broken: String::new(),
                    }),
            );
        }
    }
    let values: Vec<f64> = free.iter().map(|name| params[name].value).collect();
    let mut start = params.clone();
    for (name, value) in free.iter().zip(nearest(&values, &rows)) {
        let param = start.get_mut(name).expect("same keys");
        param.value = match param.state {
            State::Free { min, max } => value
                .max(min.unwrap_or(f64::NEG_INFINITY))
                .min(max.unwrap_or(f64::INFINITY)),
            _ => value,
        };
    }
    let moved = stack.known.resolve(&start)?.params;
    let mut kept = Vec::new();
    for share in shares {
        // What is fixed can leave no place.
        if excess(&share, &moved)? > -AT_THE_EDGE {
            kept.push(share);
        }
    }
    Ok((!kept.is_empty()).then_some((start, kept)))
}

/// The condition by the `free` parameters, linearized; `None` if none of them moves it.
fn linear(condition: &Condition, now: &Resolved, free: &[String]) -> Option<Constraint> {
    let mut offset = condition.offset;
    let mut coefficients = vec![0.0; free.len()];
    let mut held = vec![false; free.len()];
    for (name, c) in &condition.terms {
        offset += c * now.params[name].value;
        let slopes = now.slopes(name).into_iter().enumerate();
        for (i, slope) in slopes.filter(|(_, slope)| *slope != 0.0) {
            coefficients[i] += c * slope;
            held[i] |= !condition.beside.contains(name);
        }
    }
    let terms: Vec<(usize, f64)> = (coefficients.into_iter().enumerate())
        .filter(|(_, c)| *c != 0.0)
        .collect();
    for &(i, c) in &terms {
        offset -= c * now.params[&free[i]].value;
    }
    (!terms.is_empty()).then(|| Constraint {
        offset,
        held: (terms.iter().map(|t| t.0)).filter(|&i| held[i]).collect(),
        terms,
        broken: condition.broken.clone(),
    })
}

/// That the background stays above its floor, at every point that a `free` parameter moves. It
/// holds combinations of them, and none by itself.
fn above(floor: &Floor, now: &Resolved, free: &[String]) -> Vec<Constraint> {
    let mut columns: BTreeMap<usize, Vec<f64>> = BTreeMap::new();
    for (name, by_name) in &floor.slopes {
        let slopes = now.slopes(name).into_iter().enumerate();
        for (i, slope) in slopes.filter(|(_, slope)| *slope != 0.0) {
            let own = columns.entry(i);
            let own = own.or_insert_with(|| vec![0.0; by_name.len()]);
            (own.iter_mut().zip(by_name)).for_each(|(sum, by)| *sum += slope * by);
        }
    }
    let at = |i: usize| now.params[&free[i]].value;
    let points = floor.above.iter().enumerate();
    points
        .map(|(point, above)| {
            let own = columns.iter().map(|(&i, column)| (i, column[point]));
            let terms: Vec<(usize, f64)> = own.filter(|(_, c)| *c != 0.0).collect();
            Constraint {
                offset: above - terms.iter().map(|&(i, c)| c * at(i)).sum::<f64>(),
                terms,
                held: Vec::new(),
                broken: String::new(),
            }
        })
        .filter(|constraint| !constraint.terms.is_empty())
        .collect()
}

/// That two reflections have about the same |F|²: a row of the fit.
struct Alike {
    terms: [(usize, f64); 2],
    sigma: f64,
}

impl Alike {
    /// `start` are areas with their derivatives, the first of them number `first` of all; χ² has
    /// the pattern `share` times.
    fn new(
        pair: &Pair,
        start: &(Vec<f64>, Vec<Column>),
        (sigma, share): (&[f64], f64),
        first: usize,
    ) -> Self {
        // Of χ² by the area of each.
        let curvature = pair.members.map(|(i, _)| {
            let column = &start.1[i];
            let slopes = column.values.iter().zip(&sigma[column.start..]);
            slopes.map(|(slope, sigma)| (slope / sigma).powi(2)).sum()
        });
        let [(i, a), (j, b)] = pair.members;
        // In units of the first area, so that numbers of any scale serve.
        let sigma = match pair.tie {
            Tie::Spread(spread) => {
                let mean = 0.5 * (start.0[i] / a + start.0[j] / b);
                // What the data say of the two together, for a pair that starts without intensity.
                let [c, d]: [f64; 2] = curvature;
                let least = (1.0 / (c.sqrt() * a)).min(1.0 / (d.sqrt() * b));
                spread * mean.max(least) * a
            }
            Tie::Weight(weight) => {
                let [c, d] = curvature;
                (share * weight * pair.share * (c * d).sqrt() * b / a)
                    .sqrt()
                    .recip()
            }
        };
        Self {
            terms: [(first + i, 1.0), (first + j, -a / b)],
            sigma: match sigma.is_finite() {
                true => sigma,
                false => f64::MAX.sqrt(),
            },
        }
    }
}

/// The patterns with their slopes, and without them.
struct Slopes<P, Y> {
    point: P,
    y: Y,
}

impl<T, P, Y> Calculated<T> for Slopes<P, Y>
where
    P: FnMut(&[f64]) -> Result<Point<T>, EngineError>,
    Y: FnMut(&[f64]) -> Result<Vec<f64>, EngineError>,
{
    fn point(&mut self, values: &[f64]) -> Result<Point<T>, EngineError> {
        (self.point)(values)
    }

    fn y(&mut self, values: &[f64]) -> Result<Vec<f64>, EngineError> {
        (self.y)(values)
    }
}

fn refine_with(
    stack: &Stack,
    params: &Params,
    control: &Control,
    shares: &[Condition],
) -> Result<Outcome, EngineError> {
    if let Some((_, reason)) = undetermined(stack, params).next() {
        return Err(EngineError::Unsupported(reason));
    }
    // Of every extracted reflection, whether it is an unknown or held.
    let mut areas = Vec::new();
    let mut held = Vec::new();
    let mut alike = Vec::new();
    let mut said = Vec::new();
    for part in &stack.parts {
        let local = part.local(params)?;
        let explain = |error| part.explain(error);
        let division = part.model.division(&local).map_err(explain)?;
        let start = partition((part.setup, &part.model), &local, &division)?;
        let own = part.setup.sigma().ok_or(EngineError::NoWeighting)?;
        alike.extend(
            (division.pairs.iter())
                .map(|pair| Alike::new(pair, &start, (&own, part.weight), areas.len())),
        );
        said.extend(division.warnings.into_iter().map(|text| part.say(text)));
        areas.extend(start.0);
        held.extend(division.held);
    }
    let several = stack.parts.len() > 1;
    let mut observed = Vec::new();
    let mut sigma = Vec::new();
    let mut relative = false;
    for part in &stack.parts {
        let own = part.setup.sigma().ok_or(EngineError::NoWeighting)?;
        let unit = part.setup.data.sigma.is_none() && part.setup.weighting == Some(Weighting::Unit);
        if unit && several {
            return Err(EngineError::Unsupported(format!(
                "{}: unit weights do not say how much a pattern counts against the others; give \
                 it σ or another weighting",
                part.name
            )));
        }
        relative |= unit;
        observed.extend_from_slice(&part.setup.data.intensity);
        sigma.extend(own.iter().map(|sigma| sigma / part.weight.sqrt()));
    }
    let points = observed.len();
    let restraints = &stack.known.restraints;
    let is_scaled = restraints.is_empty() || stack.pull.is_some();
    if relative && !(is_scaled && alike.is_empty()) {
        return Err(EngineError::Unsupported(
            "unit weights do not say how much a restraint counts against the pattern: give it σ \
             or another weighting, or weight the restraints by χ²"
                .into(),
        ));
    }
    observed.extend(restraints.iter().map(|restraint| restraint.target));
    let pull = stack.pull.unwrap_or(1.0);
    sigma.extend((restraints.iter()).map(|restraint| restraint.sigma / pull.sqrt()));
    let restrained = points..sigma.len();
    observed.extend(alike.iter().map(|_| 0.0));
    sigma.extend(alike.iter().map(|alike| alike.sigma));
    let Resolved { free, slopes, .. } = stack.known.resolve(params)?;
    let now = stack.known.resolve(params)?;
    stack.check_wavelengths(&now)?;
    stack.check_cells(&now)?;
    // What is tied to one that may go below zero goes there with it.
    let below: Vec<bool> = (free.iter())
        .map(|name| {
            let asked =
                matches!(params[name].state, State::Free { min: Some(min), .. } if min < 0.0);
            asked && stack.may_go_below_zero(name)
        })
        .collect();
    let mut unknowns = Vec::new();
    let mut tied_limits = Vec::new();
    for (name, param) in params {
        let Some([mut low, mut high]) = stack.limits(name, params)? else {
            return Err(stack.missing(name));
        };
        match param.state {
            State::Fixed if !slopes.contains_key(name) => {}
            State::Free { min, max } => {
                low = min.map_or(low, |min| min.max(low));
                high = max.map_or(high, |max| max.min(high));
                if !(low < high && (low..=high).contains(&param.value)) {
                    let fault = beyond(param.value, [low, high]);
                    return Err(EngineError::Unsupported(format!(
                        "{name} starts at {}, {fault} of the model",
                        param.value
                    )));
                }
                unknowns.push(Unknown {
                    value: param.value,
                    limits: [low, high],
                    degenerate: false,
                });
            }
            State::Fixed | State::Tied(_) => {
                let (value, given) = match &param.state {
                    State::Tied(formula) => (now.params[name].value, formula.limits()),
                    _ => (param.value, [None; 2]),
                };
                let [least, most] = [
                    given[0].unwrap_or(f64::NEG_INFINITY),
                    given[1].unwrap_or(f64::INFINITY),
                ];
                if !(least..=most).contains(&value) {
                    let fault = beyond(value, [least, most]);
                    return Err(EngineError::Unsupported(format!(
                        "{name} starts at {value}, {fault} of its tie"
                    )));
                }
                // What follows no free one stays where the user put it.
                let held = slopes.get(name).is_some_and(|slopes| {
                    let mut by = slopes.iter().zip(&below);
                    !by.any(|(s, below)| *below && *s != 0.0)
                });
                if !held && stack.may_go_below_zero(name) {
                    low = f64::NEG_INFINITY;
                }
                tied_limits.push((name, [low.max(least), high.min(most)]));
            }
        }
    }
    let open: Vec<usize> = (0..held.len()).filter(|&i| held[i].is_none()).collect();
    if free.is_empty() && open.is_empty() {
        return Err(EngineError::Unsupported("no free parameter".into()));
    }
    let named = free.len();
    let mut unknown_of = vec![None; held.len()];
    for (unknown, &i) in (named..).zip(&open) {
        unknown_of[i] = Some(unknown);
    }
    let areas_at = |values: &[f64]| -> Vec<f64> {
        let own = unknown_of.iter().zip(&areas);
        own.map(|(unknown, &held)| unknown.map_or(held, |i| values[i]))
            .collect()
    };
    unknowns.extend(open.iter().map(|&i| Unknown {
        value: areas[i],
        limits: [0.0, f64::INFINITY],
        degenerate: true,
    }));
    let at = |values: &[f64]| {
        let mut moved = params.clone();
        for (name, value) in free.iter().zip(values) {
            moved.get_mut(name).expect("same keys").value = *value;
        }
        let mut now = stack.known.resolve(&moved)?;
        for (name, [low, high]) in &tied_limits {
            let value = &mut now.params.get_mut(*name).expect("same keys").value;
            let within = value.clamp(*low, *high);
            // Rounding of a step that ends at the limit.
            if (*value - within).abs() > 1.0e-9 * (1.0 + within.abs()) {
                let fault = beyond(*value, [*low, *high]);
                return Err(EngineError::Unsupported(format!(
                    "{name} = {value} is {fault} of the model"
                )));
            }
            *value = within;
        }
        stack.check_conditions(&now.params)?;
        Ok(now)
    };
    let tied_conditions = tied_limits.iter().flat_map(|(name, [low, high])| {
        let ends = [
            (-low, 1.0, format!("{name} is below {low}")),
            (*high, -1.0, format!("{name} is above {high}")),
        ];
        ends.map(|(offset, sign, broken)| Condition {
            offset,
            terms: vec![((*name).clone(), sign)],
            beside: Vec::new(),
            slack: 0.0,
            broken,
        })
    });
    let tied_conditions: Vec<Condition> = tied_conditions
        .filter(|condition| condition.offset.is_finite())
        .collect();
    let constraints = |now: &Resolved| -> Result<Vec<Constraint>, EngineError> {
        let conditions = stack.conditions(&now.params)?;
        let constraints = (conditions.iter().chain(&tied_conditions))
            .chain(shares)
            .filter_map(|condition| linear(condition, now, &free));
        let mut constraints: Vec<Constraint> = constraints.collect();
        for floor in stack.floors(&now.params)? {
            constraints.extend(above(&floor, now, &free));
        }
        Ok(constraints)
    };
    // The unknowns that move such parameters alone, with the first of these.
    let idle = |now: &Resolved| -> Result<Vec<(usize, String)>, EngineError> {
        let names = stack.idle(&now.params)?;
        if names.is_empty() {
            return Ok(Vec::new());
        }
        let mut found: Vec<Option<(usize, String)>> = vec![None; named];
        let mut moves = vec![false; named];
        for name in now.params.keys() {
            for (unknown, slope) in now.slopes(name).into_iter().enumerate() {
                if slope != 0.0 {
                    match names.contains(name) {
                        true => found[unknown] = Some((unknown, name.clone())),
                        false => moves[unknown] = true,
                    }
                }
            }
        }
        let alone = found.into_iter().zip(moves).filter(|(_, moves)| !moves);
        Ok(alone.filter_map(|(found, _)| found).collect())
    };
    let evaluate = |values: &[f64], with_slopes: bool| {
        let now = at(values)?;
        let count = if with_slopes { named } else { 0 };
        let mut all = stack.evaluate(&now, count, &areas_at(values))?;
        let mut columns = all.columns;
        if !restraints.is_empty() {
            for (restrained, slopes) in stack.known.restrain(&now)? {
                for (column, slope) in columns.iter_mut().zip(slopes) {
                    if slope != 0.0 {
                        let own = Column {
                            start: 0,
                            values: vec![slope],
                        };
                        add(column, all.y.len(), &own, 1.0);
                    }
                }
                all.y.push(restrained.value);
            }
        }
        let slopes = all.reflections.into_iter().zip(&unknown_of);
        columns.extend(slopes.filter_map(|(column, unknown)| unknown.map(|_| column)));
        for Alike { terms, .. } in &alike {
            let mut value = 0.0;
            for &(i, factor) in terms {
                let unknown = unknown_of[i].expect("neither is held");
                value += factor * values[unknown];
                let own = Column {
                    start: 0,
                    values: vec![factor],
                };
                if with_slopes {
                    add(&mut columns[unknown], all.y.len(), &own, 1.0);
                }
            }
            all.y.push(value);
        }
        Ok((now, all.y, columns, all.background))
    };
    let point = |values: &[f64]| {
        let (now, y, columns, background) = evaluate(values, true)?;
        Ok(Point {
            y,
            columns,
            constraints: constraints(&now)?,
            idle: idle(&now)?
                .into_iter()
                .map(|(unknown, _)| unknown)
                .collect(),
            detail: background,
        })
    };
    let model = Slopes {
        point,
        y: |values: &[f64]| Ok(evaluate(values, false)?.1),
    };
    let watched = |values: &[f64]| -> Result<Watched, EngineError> {
        let (params, areas) = (at(values)?.params, areas_at(values));
        let mut first = 0;
        let extracted = stack.parts.iter().map(|part| {
            let own = first..first + part.model.extracted_count();
            first = own.end;
            let (areas, unknowns) = (&areas[own.clone()], &unknown_of[own]);
            let held = |i: usize| unknowns[i].is_none();
            let placed = part.model.placed(&part.local(&params)?, areas, held)?;
            Ok(placed.into_iter().map(|(_, one)| one).collect())
        });
        let extracted = extracted.collect::<Result<_, EngineError>>()?;
        Ok(Watched { params, extracted })
    };
    let setups = stack.parts.iter().map(|part| part.setup);
    let problem = Problem {
        observed: &observed,
        sigma: &sigma,
        relative,
        max_iterations: setups.map(|s| s.max_iterations).max().unwrap_or(0),
        control,
        model: &|values| watched(values).ok(),
    };
    let numbered = |name: &String| free.iter().position(|own| own == name);
    let loose = control.undetermined().iter().filter_map(|(name, others)| {
        Some(Loose {
            unknown: numbered(name)?,
            apart_from: others.iter().filter_map(numbered).collect(),
        })
    });
    let known = match unknowns.len() == named {
        true => control.measured(&free),
        false => None,
    };
    let mut fit = problem.minimize(&unknowns, loose.collect(), known, model)?;
    let uneven = stack.parts.iter().any(|part| part.weight != 1.0) || pull != 1.0 && !relative;
    if uneven && !fit.covariance.is_empty() {
        let parts = stack.parts.iter();
        let scale: Vec<f64> = parts
            .flat_map(|part| part.range().map(|i| sigma[i] / part.weight.sqrt()))
            .chain(
                sigma[restrained.clone()]
                    .iter()
                    .map(|own| own / pull.sqrt()),
            )
            .chain(sigma[restrained.end..].iter().copied())
            .collect();
        fit.covariance = problem.sandwich(&fit, &unknowns, &scale);
    }

    let now = at(&fit.values)?;
    let refined = &now.params;
    let factors = RFactors::new(
        &observed[..points],
        &fit.point.y[..points],
        &fit.point.detail,
        &sigma[..points],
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
    let holds = |unknown: usize| {
        let ([low, high], value) = (unknowns[unknown].limits, fit.values[unknown]);
        let mut holds: Vec<Hold> = (fit.held.iter())
            .filter(|(held, _)| *held == unknown)
            .map(|(_, hold)| *hold)
            .collect();
        for (there, end) in [(value <= low, Hold::Low), (value >= high, Hold::High)] {
            if there && !holds.contains(&end) {
                holds.push(end);
            }
        }
        holds
    };
    let told = |unknown: usize, hold: Hold| {
        let ([low, high], name) = (unknowns[unknown].limits, &free[unknown]);
        match hold {
            Hold::Low => format!("the lower limit {low} of {name}"),
            Hold::High => format!("the upper limit {high} of {name}"),
            Hold::Constraint(k) => {
                let Constraint { held, broken, .. } = &fit.point.constraints[k];
                let names: Vec<&str> = held.iter().map(|&i| free[i].as_str()).collect();
                format!(
                    "the condition on {}: a step further, {broken}",
                    names.join(" and ")
                )
            }
        }
    };
    let mut values = Vec::new();
    for (name, param) in params {
        if param.state == State::Fixed && !now.slopes.contains_key(name) {
            continue;
        }
        let sources: Vec<(usize, f64)> = (now.slopes(name).into_iter().enumerate())
            .filter(|(_, slope)| *slope != 0.0)
            .collect();
        let bounds: Vec<(usize, Vec<Hold>)> = sources.iter().map(|&(i, _)| (i, holds(i))).collect();
        let at_bound = !bounds.is_empty() && bounds.iter().all(|(_, holds)| !holds.is_empty());
        let mut held_by: Vec<String> = Vec::new();
        for (unknown, holds) in bounds.into_iter().filter(|_| at_bound) {
            for text in holds.into_iter().map(|hold| told(unknown, hold)) {
                if !held_by.contains(&text) {
                    held_by.push(text);
                }
            }
        }
        values.push(Value {
            name: name.clone(),
            value: refined[name].value,
            esd: esd(&sources),
            at_bound,
            held_by,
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
    // An extracted intensity has no name.
    let named_of = |unknowns: &[usize]| -> Vec<&str> {
        let names = unknowns.iter().filter_map(|&i| free.get(i));
        names.map(String::as_str).collect()
    };
    for own in &fit.loose {
        let others = named_of(&own.apart_from).into_iter();
        unresolved.extend(others.map(|other| (free[own.unknown].clone(), other.to_owned())));
    }
    let mut warnings = said;
    let mut patterns = Vec::new();
    let areas = areas_at(&fit.values);
    let mut first = 0;
    for part in &stack.parts {
        let (model, local) = (&part.model, part.local(refined)?);
        let own = first..first + model.extracted_count();
        first = own.end;
        let own = (&areas[own.clone()], &unknown_of[own]);
        let extracted = model.extracted(&local, &Areas::new(&fit, own, &sigma, unit))?;
        let mut found: Vec<String> = model.shape_warning(&local)?.into_iter().collect();
        found.extend(model.cautions(&local));
        found.extend(model.range_warnings());
        if let Some(bank) = Bank::of(part.setup)? {
            found.extend(bank.calibration_warnings(&local));
        }
        found.extend(model.share_warnings(&local)?);
        found.extend(model.extinction_warnings(&local)?);
        found.extend(model.lifted_warnings(&local)?);
        found.extend(model.left_out(&local)?);
        let mut fractions = Vec::new();
        let mut textures = Vec::new();
        if !model.is_extraction() {
            found.extend(model.structure_warnings());
            found.extend(model.atom_warnings(&local)?);
            textures = model.textures(&local)?;
            found.extend(texture_warnings(&textures));
            let quantities = match model.has_peaks() {
                true => Quantities::new(part.setup)?,
                false => None,
            };
            if let Some(quantities) = quantities {
                let at = |params: &Params| {
                    let contents = model.contents(&part.local(params)?)?;
                    Ok::<_, EngineError>(quantities.at(&contents))
                };
                let (values, cautions) = at(refined)?;
                fractions = values;
                found.extend(cautions);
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
                        Ok::<_, EngineError>(at(&stack.known.resolve(&moved)?.params)?.0)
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
        }
        warnings.extend(found.into_iter().map(|text| part.say(text)));
        let range = part.range();
        let concerned = |&&i: &&usize| {
            let column = &fit.point.columns[i];
            let mut values = column.values.iter().enumerate();
            values.any(|(k, v)| *v != 0.0 && range.contains(&(column.start + k)))
        };
        let (calculated, background) = (
            &fit.point.y[range.clone()],
            &fit.point.detail[range.clone()],
        );
        warnings.extend(model.floor_warning(background).map(|text| part.say(text)));
        let own = part.setup.sigma().ok_or(EngineError::NoWeighting)?;
        let factors = RFactors::new(
            &part.setup.data.intensity,
            calculated,
            background,
            &own,
            relative,
            fit.active.iter().filter(concerned).count(),
        );
        if factors.unexplained > MISFIT {
            warnings.extend(stopped_widths(&values, params, &part.names));
        }
        patterns.push(Fitted {
            name: part.name.to_owned(),
            factors,
            fractions,
            textures,
            phases: model.phases(&local)?,
            extracted,
            calculated: calculated.to_vec(),
            background: background.to_vec(),
        });
    }
    warnings.extend(idle(&now)?.into_iter().map(|(_, name)| {
        format!(
            "{name} stays at {}, without an esd: a moment of size 0 has no angles, and one along \
             the axis that theta is from has no phi",
            readable(refined[&name].value)
        )
    }));
    warnings.extend(fit.still.iter().map(|&unknown| {
        format!(
            "{} stays at {}, without an esd: the calculated pattern has no slope in it there, as \
             where a symmetry makes a step up and a step down the same",
            free[unknown],
            readable(fit.values[unknown])
        )
    }));
    warnings.extend(fit.loose.iter().map(|own| {
        let (others, way) = match named_of(&own.apart_from) {
            others if others.is_empty() => (String::new(), "fix it"),
            others => (
                format!(" apart from {}", others.join(", ")),
                "fix one of them or tie them",
            ),
        };
        format!(
            "{} is held at {}, without an esd: the data do not determine it{others}; {way}",
            free[own.unknown],
            readable(fit.values[own.unknown])
        )
    }));
    warnings.extend(fit.better.map(|(unknown, value)| {
        format!(
            "{} fits better at {value:.4}, where a fit with more iterations goes on",
            free[unknown]
        )
    }));
    let extracted = &fit.values[named..];
    let zeros = extracted.iter().filter(|&&value| value <= 0.0).count();
    if zeros > 0 {
        warnings.push(format!(
            "{zeros} of {} Le Bail intensities are held at zero, which can bias the cell and the \
             widths by up to 0.5 esd",
            extracted.len()
        ));
    }
    let restrained = if restraints.is_empty() {
        Vec::new()
    } else {
        stack.known.restrain(&now)?
    };
    let rows: Vec<usize> = (0..size).filter(|&row| fit.active[row] < named).collect();
    let covariance = (!fit.covariance.is_empty()).then(|| {
        let names = rows.iter().map(|&row| free[fit.active[row]].clone());
        let pairs = rows.iter().flat_map(|a| rows.iter().map(move |b| (a, b)));
        let matrix = pairs.map(|(a, b)| unit * fit.covariance[a * size + b]);
        Covariance::new(names.collect(), matrix.collect())
    });
    let status = match fit.end {
        End::Converged => Status::Converged,
        End::Cancelled => Status::Cancelled,
        End::Iterations => Status::NotConverged("max_iterations".into()),
        End::Stalled(distance) => Status::NotConverged(format!(
            "no step lowers χ², predicted minimum {distance:.2} esd away"
        )),
        End::Undetermined(ref group) => {
            let names = named_of(group).join(", ");
            Status::NotConverged(format!("not determined by the data: {names}"))
        }
    };
    Ok(Outcome {
        status,
        iterations: control.total(fit.iterations),
        deviance: None,
        factors,
        values,
        unresolved,
        undetermined: (fit.loose.iter())
            .filter(|own| own.unknown < named)
            .map(|own| {
                let others = named_of(&own.apart_from).into_iter();
                let others = others.map(str::to_owned).collect();
                (free[own.unknown].clone(), others)
            })
            .collect(),
        warnings,
        restraints: (restrained.into_iter())
            .map(|(restrained, _)| restrained)
            .collect(),
        covariance: covariance.transpose()?,
        params: now.params,
        patterns,
        measured: (unknowns.len() == named).then(|| {
            Arc::new(Measured {
                free: free.clone(),
                curvature: fit.curvature,
            })
        }),
    })
}

/// Of a misfit of the peaks above this, a width at its bound is a sign that the fixed ones are
/// wrong. Fits with all widths free left up to 0.08 on measured data; W alone at its bound, 0.27 or more.
const MISFIT: f64 = 0.1;

/// Of each set of widths in `names` with one at its bound and others fixed: which to free.
fn stopped_widths(values: &[Value], params: &Params, names: &[(String, String)]) -> Vec<String> {
    let sets = names.iter().filter_map(|(_, name)| name.strip_suffix("/W"));
    let told = sets.filter_map(|set| {
        let own = ["W", "X", "Y", "U", "V"].map(|width| format!("{set}/{width}"));
        let stopped = |name: &&String| values.iter().any(|v| v.name == **name && v.at_bound);
        let stopped = own.iter().find(stopped)?;
        let fixed = |name: &&String| params.get(*name).is_some_and(|p| p.state == State::Fixed);
        let fixed: Vec<&str> = own.iter().filter(fixed).map(String::as_str).collect();
        (!fixed.is_empty()).then(|| {
            format!(
                "{stopped} is at its bound and the peaks do not fit: the widths that are fixed \
                 are wrong for these peaks; free {} next",
                fixed.join(", ")
            )
        })
    });
    told.collect()
}

/// `value` to six figures.
fn readable(value: f64) -> String {
    format!("{value:.5e}")
        .parse()
        .map_or_else(|_| value.to_string(), |short: f64| short.to_string())
}

#[cfg(test)]
mod tests {
    use crate::io::Pattern;

    use super::*;
    use crate::engine::{Experiment, Line, Member, Radiation, Sampling};

    #[test]
    fn a_value_in_a_warning_has_six_figures() {
        for (value, text) in [
            (0.9562814495089899, "0.956281"),
            (0.3, "0.3"),
            (-1234567.8, "-1234570"),
            (0.0, "0"),
        ] {
            assert_eq!(readable(value), text);
        }
    }

    #[test]
    fn each_background_is_held_for_its_own_iterations() {
        let held = |name: &str, iterations: usize| Member {
            name: name.into(),
            weight: 1.0,
            setup: Setup {
                data: Arc::new(Pattern {
                    two_theta: vec![10.0, 11.0, 12.0],
                    intensity: vec![1.0, 2.0, 1.0],
                    sigma: Some(vec![1.0; 3]),
                }),
                sampling: Sampling::Point,
                weighting: None,
                lines: vec![Line::sharp(1.5)],
                radiation: Radiation::Neutron,
                axial: None,
                radius_mm: None,
                shape: None,
                phases: Vec::new(),
                background_terms: 1,
                background_parts: Vec::new(),
                background_filter: None,
                background_least: None,
                max_iterations: 9,
                terms: vec![Arc::new(HeldBackground::new(iterations).unwrap())],
            },
        };
        let experiment = Experiment {
            patterns: vec![held("a", 2), held("b", 5)],
            restraints: Vec::new(),
            restraints_by_chi2: false,
            bodies: Vec::new(),
        };
        let patterns = Patterns::from(&experiment);
        let free = State::Free {
            min: None,
            max: None,
        };
        let mut params = crate::engine::parameters(&experiment).unwrap();
        params.insert(
            "other".into(),
            Param {
                value: 0.0,
                state: free.clone(),
            },
        );
        for name in ["a/background/0", "b/background/0"] {
            params.get_mut(name).unwrap().state = free.clone();
        }
        let some = rietveld(
            &held("a", 1).setup,
            &{
                let mut own = crate::engine::parameters(&held("a", 1).setup).unwrap();
                own.get_mut("pattern/background/0").unwrap().state = free.clone();
                own
            },
            &Control::default(),
        )
        .unwrap();
        let seen = RefCell::new(Vec::new());
        let fit = |converges: bool| {
            let (seen, some) = (&seen, &some);
            move |patterns: &Patterns, params: &Params, _: &Control| {
                let free = (params.iter()).filter(|(_, own)| own.state != State::Fixed);
                let most = patterns.setups().map(|setup| setup.max_iterations).max();
                seen.borrow_mut()
                    .push((free.map(|(name, _)| name.clone()).collect::<Vec<_>>(), most));
                let mut params = params.clone();
                params.get_mut("other").unwrap().value += 1.0;
                Ok(Outcome {
                    status: match converges {
                        true => Status::Converged,
                        false => Status::NotConverged("max_iterations".into()),
                    },
                    params,
                    ..some.clone()
                })
            }
        };
        let after = |converges| {
            let control = Control::default();
            match with_held_backgrounds(&patterns, &params, &control, fit(converges)).unwrap() {
                Held::Released(params, _) => params,
                Held::Cancelled(_) => panic!("cancelled"),
            }
        };
        let found = after(false);
        assert_eq!(found["other"].value, 2.0);
        assert_eq!(found["a/background/0"], params["a/background/0"]);
        let first = (vec!["other".to_owned()], Some(2));
        let second = (
            vec!["a/background/0".to_owned(), "other".to_owned()],
            Some(3),
        );
        assert_eq!(seen.take(), [first.clone(), second]);
        after(true);
        assert_eq!(seen.take(), [first]);
    }
}
