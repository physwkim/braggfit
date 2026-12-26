//! The phases as the present values place them.

use std::sync::Arc;

use hrpd_engine::{Control, Experiment, Params, Phase, State, lebail, rietveld};
use hrpd_io::Pattern;

use crate::axis::Axis;
use crate::{Snapshot, guarded};

/// The phases of every pattern as the parameters of a snapshot place them. After a value was set
/// its phases still hold the structure from before. Only the engine knows how a site or a lattice
/// follows its parameters, and it says so at the end of a fit: this is one cancelled before its
/// first step, over few points, on which the phases do not depend.
pub fn structures(snapshot: &Snapshot) -> Result<Vec<(String, Vec<Phase>)>, String> {
    let mut experiment = Experiment::clone(&snapshot.experiment);
    for member in &mut experiment.patterns {
        let data = &member.setup.data;
        let count = data.two_theta.len();
        // Every number of a list belongs to a line of it.
        let kept = match Axis::of(&member.setup) {
            Axis::Number => count,
            _ => count.min(100),
        };
        let thinned = |values: &[f64]| -> Vec<f64> {
            let at = |i| values[i * (count - 1) / (kept - 1).max(1)];
            (0..kept).map(at).collect()
        };
        member.setup.data = Arc::new(Pattern {
            two_theta: thinned(&data.two_theta),
            intensity: thinned(&data.intensity),
            sigma: Some(vec![1.0; kept]),
        });
        member.setup.background_filter = None;
        member.setup.background_least = None;
    }
    let mut params: Params = snapshot.params.clone();
    for param in params.values_mut() {
        if let State::Free { .. } = param.state {
            param.state = State::Fixed;
        }
    }
    let linear = |name: &&String| name.contains("/background/") || name.ends_with("/zero");
    let mut fixed = (params.iter())
        .filter(|(_, param)| param.state == State::Fixed)
        .map(|(name, _)| name);
    // Lists of intensities alone have neither a background nor a zero.
    let any = (fixed.clone().find(linear))
        .or_else(|| fixed.find(|name| name.ends_with("/scale")))
        .cloned();
    let any = any.ok_or("no parameter to start from")?;
    if let Some(param) = params.get_mut(&any) {
        param.state = State::Free {
            min: None,
            max: None,
        };
    }
    let control = Control::default();
    control.cancel();
    let phases = experiment.patterns.iter().flat_map(|m| &m.setup.phases);
    let atoms = phases.clone().all(|phase| !phase.sites().is_empty());
    let outcome = guarded(|| {
        let outcome = match atoms {
            true => rietveld(&experiment, &params, &control),
            false => lebail(&experiment, &params, &control),
        };
        outcome.map_err(|error| error.to_string())
    })?;
    let names = experiment.patterns.into_iter().map(|member| member.name);
    Ok(names
        .zip(outcome.patterns.into_iter().map(|fitted| fitted.phases))
        .collect())
}
