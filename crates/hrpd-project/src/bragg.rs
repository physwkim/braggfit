use std::sync::Arc;

use hrpd_engine::{EngineError, Experiment, Extracted, Observed, Outcome, Params};

use crate::{Method, Snapshot, guarded};

/// Rietveld's partition of the data among the reflections, with the Bragg R of each phase, by
/// pattern. Empty where every phase took its intensities from the data, which makes them agree by
/// itself. `extracted` are the intensities that a fit took from the data, by pattern.
pub fn partition(
    experiment: &Experiment,
    params: &Params,
    method: Method,
    extracted: &[Vec<Extracted>],
) -> Result<Vec<Observed>, String> {
    let mut phases = (experiment.patterns.iter()).flat_map(|member| &member.setup.phases);
    if method == Method::LeBail || phases.all(|phase| phase.lebail) {
        return Ok(Vec::new());
    }
    guarded(|| {
        hrpd_engine::observed_intensities(experiment, params, extracted)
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

/// The names of the refined parameters that a fit by `method` holds, because the intensities that
/// alone would determine them are taken from the data.
pub(crate) fn held(snapshot: &Snapshot, method: Method) -> Result<Vec<String>, EngineError> {
    let experiment = as_fitted(&snapshot.experiment, method);
    let mut phases = (experiment.patterns.iter()).flat_map(|member| &member.setup.phases);
    if method == Method::Rietveld && !phases.any(|phase| phase.lebail) {
        return Ok(Vec::new());
    }
    let refused = hrpd_engine::not_in_lebail(&*experiment, &snapshot.params)?;
    Ok(refused.into_keys().collect())
}

/// The intensities that a fit took from the data, by pattern. Empty when it took none. Without
/// their covariances, which would be most of a project file.
#[must_use]
pub fn extracted(fit: &Outcome) -> Vec<Vec<Extracted>> {
    match fit.patterns.iter().all(|own| own.extracted.is_empty()) {
        true => Vec::new(),
        false => (fit.patterns.iter())
            .map(|own| own.extracted.iter().map(alone).collect())
            .collect(),
    }
}

fn alone(own: &Extracted) -> Extracted {
    Extracted {
        phase: own.phase.clone(),
        covariances: Vec::new(),
        ..*own
    }
}

impl Snapshot {
    /// The intensities that the fit of this snapshot took from the data, by pattern. Empty when it
    /// took none, and for one from a file before version 29. An esd is that of one alone: how those
    /// that overlap go together is not kept.
    #[must_use]
    pub fn extracted(&self) -> &[Vec<Extracted>] {
        self.fit.as_ref().map_or(&[], |fit| &fit.extracted)
    }

    /// The experiment as the fit of this snapshot saw it, also after an undo has come back to it.
    pub(crate) fn as_fitted(&self) -> Arc<Experiment> {
        let method = self
            .refined()
            .map_or(Method::Rietveld, |(method, _)| method);
        let mut experiment = as_fitted(&self.experiment, method);
        if !self.extracted().is_empty() {
            let members = &mut Arc::make_mut(&mut experiment).patterns;
            for (member, own) in members.iter_mut().zip(self.extracted()) {
                for phase in &mut member.setup.phases {
                    phase.lebail |= own.iter().any(|r| r.phase == phase.name);
                }
            }
        }
        experiment
    }
}
