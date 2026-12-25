use std::sync::Arc;

use hrpd_engine::{EngineError, Experiment, Extracted, Observed, Outcome, Params, esd_of_sum};
use hrpd_search::{Overlap, clusters, sums, write_intensities};

use crate::axis::Axis;
use crate::{Joint, Method, Snapshot, guarded};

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

/// The sums over those of [`extracted`] that overlap as a search has it if nothing else is said.
pub(crate) fn overlapped(fit: &Outcome) -> Vec<Vec<Joint>> {
    let of = |list: &[Extracted]| -> Vec<Joint> {
        let found = clusters(list, Overlap::default().within).into_iter();
        let found = found.filter(|members| members.len() > 1);
        found
            .map(|members| Joint {
                esd: esd_of_sum(list, &members),
                members,
            })
            .collect()
    };
    let found: Vec<_> = fit.patterns.iter().map(|own| of(&own.extracted)).collect();
    match found.iter().all(Vec::is_empty) {
        true => Vec::new(),
        false => found,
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

    /// The areas that the fit of this snapshot took from the data for one phase, as the list that a
    /// search reads: reflections that overlap in one sum, and none that share theirs with another
    /// phase.
    pub fn overlap_list(&self, pattern: &str, phase: &str) -> Result<String, String> {
        let members = &self.experiment.patterns;
        let index = members.iter().position(|member| member.name == pattern);
        let index = index.ok_or_else(|| format!("no pattern is named {pattern}"))?;
        let list = self.extracted().get(index).map_or(&[][..], |own| own);
        if !list.iter().any(|own| own.phase == phase) {
            return Err(format!(
                "a list of overlapping intensities (.int) comes from a Le Bail fit, and this state \
                 has none of {phase} in {pattern}"
            ));
        }
        let joint = self.fit.as_ref().and_then(|fit| fit.overlapped.get(index));
        let esd = |members: &[usize]| match members {
            [one] => list[*one].esd.filter(|_| !list[*one].held),
            _ => joint?.iter().find(|own| own.members == members)?.esd,
        };
        let sums = sums(list, phase, Overlap::default().within, esd);
        let sums = sums.map_err(|error| match &joint {
            None => format!("{error}: fit again, an older hrpd kept none of the sums"),
            Some(_) => error.to_string(),
        })?;
        let setup = &members[index].setup;
        let own = setup.phases.iter().find(|own| own.name == phase);
        let own = own.ok_or_else(|| format!("no phase is named {phase}"))?;
        let line = setup.lines.first();
        let line = line.filter(|_| Axis::of(setup) == Axis::Angle);
        let wavelength = line.map(|line| line.wavelength);
        let title = format!("{pattern} {phase}: overlapping reflections of a Le Bail fit");
        write_intensities(&title, &sums, own, wavelength).map_err(|error| error.to_string())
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
