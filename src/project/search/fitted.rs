//! The Le Bail fit that gives the patterns of a search their intensities.

use std::collections::BTreeMap;

use crate::engine::{
    AreaSquares, EngineError, Fitted, Outcome, Params, Setup, State, Status, area_squares,
};

use super::{Part, moments, named, places_lines, refuse, words};
use crate::project::beside_lines::{Apart, with_lines};
use crate::project::{Snapshot, UNEXPLAINED};

pub(super) struct OfPattern {
    /// By position.
    member: usize,
    pub fitted: Fitted,
    /// Where the search takes the profile.
    pub squares: Option<AreaSquares>,
}

pub(super) struct LeBail {
    /// By the names of the project.
    pub params: Params,
    patterns: Vec<OfPattern>,
    /// Of the parameters that place the lines, those that were refined.
    pub lines: BTreeMap<String, f64>,
}

impl LeBail {
    pub fn of(&self, part: &Part<'_>) -> Option<&OfPattern> {
        let mut own = self.patterns.iter();
        own.find(|own| own.member == part.member && part.intensities.is_none())
    }

    /// Of `parts`, with the other patterns that a fit can have beside them. `None` if it was
    /// cancelled.
    pub fn of_parts(
        start: &Snapshot,
        parts: &[&Part<'_>],
        phase: &str,
        searched: &[String],
        fit: impl Fn(&Snapshot) -> Result<Outcome, EngineError>,
    ) -> Result<Option<Self>, String> {
        let members = with_lines(&start.experiment);
        let mut start = start.clone();
        // They have no say in a Le Bail fit, which refuses to refine them.
        let mut still = searched.to_vec();
        for part in parts {
            let setup = &start.experiment.patterns[part.member].setup;
            still.extend(moments::names(named(setup, phase)?));
        }
        for name in still {
            if let Some(param) = start.params.get_mut(&name)
                && matches!(param.state, State::Free { .. })
            {
                param.state = State::Fixed;
            }
        }
        let apart = Apart::new(&start, members).map_err(words)?;
        let outcome = fit(&apart.snapshot).map_err(words)?;
        match &outcome.status {
            Status::Cancelled => return Ok(None),
            Status::NotConverged(reason) => {
                return refuse(format!("the Le Bail fit did not converge: {reason}"));
            }
            Status::Converged => {}
        }
        let params = apart.params(&start, &outcome.params);
        let lines = (start.params.iter())
            .filter(|(name, own)| places_lines(name) && matches!(own.state, State::Free { .. }))
            .filter(|(name, _)| apart.has(name))
            .map(|(name, _)| (name.clone(), params[name].value))
            .collect();
        let mut patterns = Vec::new();
        for (at, (member, fitted)) in apart.members.iter().zip(&outcome.patterns).enumerate() {
            let part = parts.iter().find(|part| part.member == *member);
            if part.is_some() && fitted.factors.unexplained > UNEXPLAINED {
                let of = match parts.len() {
                    1 => String::new(),
                    _ => format!(" of {}", start.experiment.patterns[*member].name),
                };
                return refuse(format!(
                    "the Le Bail fit leaves {:.0}% of the peak misfit{of}; check the cell, the \
                     zero and the widths",
                    100.0 * fitted.factors.unexplained
                ));
            }
            let squares = match part.is_some_and(|part| part.profile) {
                true => Some(
                    area_squares(&*apart.snapshot.experiment, &outcome, at, phase)
                        .map_err(words)?,
                ),
                false => None,
            };
            patterns.push(OfPattern {
                member: *member,
                fitted: fitted.clone(),
                squares,
            });
        }
        Ok(Some(Self {
            params,
            patterns,
            lines,
        }))
    }
}

/// The pattern with what the fit made of its phases; one beside the fit gets the cell of it, as
/// the project does with the solution.
pub(super) fn setup(
    start: &Snapshot,
    part: &Part<'_>,
    phase: &str,
    fit: Option<&LeBail>,
) -> Result<Setup, String> {
    let member = &start.experiment.patterns[part.member];
    let mut setup = member.setup.clone();
    let Some(fit) = fit else {
        return Ok(setup);
    };
    let mut fitted = fit.patterns.iter();
    if let Some(own) = fitted.find(|own| own.member == part.member) {
        setup.phases.clone_from(&own.fitted.phases);
        return Ok(setup);
    }
    let shares = |member: usize| {
        let name = &start.experiment.patterns[member].name;
        let own = ["a", "b", "c", "alpha", "beta", "gamma"];
        !(own.iter()).any(|last| start.params.contains_key(&format!("{name}/{phase}/{last}")))
    };
    let fitted = fit.patterns.iter().filter(|own| shares(own.member));
    let mut phases = fitted.flat_map(|own| &own.fitted.phases);
    if shares(part.member)
        && let Some(fitted) = phases.find(|own| own.name == phase)
        && let Some(own) = setup.phases.iter_mut().find(|own| own.name == phase)
    {
        let sites = own.sites();
        own.restore(fitted.cell(), &sites).map_err(words)?;
    }
    Ok(setup)
}
