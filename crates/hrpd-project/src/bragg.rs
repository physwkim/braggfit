use std::sync::Arc;

use hrpd_engine::{Experiment, Extracted, Observed, Outcome, Params};

use crate::{Method, guarded};

/// Rietveld's partition of the data among the reflections, with the Bragg R of each phase, by
/// pattern. Empty where every phase took its intensities from the data, which makes them agree by
/// itself. `outcome` is that of the refinement; a phase beside others that took its own needs it.
pub fn partition(
    experiment: &Experiment,
    params: &Params,
    method: Method,
    outcome: Option<&Outcome>,
) -> Result<Vec<Observed>, String> {
    let mut phases = (experiment.patterns.iter()).flat_map(|member| &member.setup.phases);
    if method == Method::LeBail || phases.all(|phase| phase.lebail) {
        return Ok(Vec::new());
    }
    let areas = areas(outcome, |_| true);
    guarded(|| {
        hrpd_engine::observed_intensities(experiment, params, &areas)
            .map_err(|error| error.to_string())
    })
}

/// The experiment as a fit by `method` saw it: Le Bail's takes the intensities of every phase from
/// the data, which the experiment itself does not say.
pub(crate) fn as_fitted(experiment: &Arc<Experiment>, method: Method) -> Arc<Experiment> {
    let mut experiment = Arc::clone(experiment);
    if method == Method::LeBail {
        let patterns = &mut Arc::make_mut(&mut experiment).patterns;
        let phases = patterns.iter_mut().flat_map(|own| &mut own.setup.phases);
        phases.for_each(|phase| phase.lebail = true);
    }
    experiment
}

/// The intensities that a fit took from the data, by pattern.
pub(crate) fn areas(fit: Option<&Outcome>, of: impl Fn(&str) -> bool) -> Vec<Vec<Extracted>> {
    let patterns = fit.into_iter().flat_map(|fit| &fit.patterns);
    let own = patterns.map(|fitted| {
        let own = fitted.extracted.iter().filter(|r| of(&r.phase));
        own.cloned().collect()
    });
    own.collect()
}
