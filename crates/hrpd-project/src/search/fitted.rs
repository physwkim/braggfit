//! The Le Bail fit that gives the patterns of a search their intensities.

use std::collections::BTreeMap;
use std::sync::Arc;

use hrpd_engine::{
    AreaSquares, EngineError, Experiment, Fitted, Formula, IntensityList, Outcome, Params, Setup,
    State, Status, area_squares, parameters,
};

use super::moments::local_name;
use super::{Part, moments, named, places_lines, refuse, words};
use crate::axis::Axis;
use crate::{Snapshot, UNEXPLAINED};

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

/// The patterns that a Le Bail fit can have, by position: no lists and no G(r).
fn with_lines(start: &Snapshot) -> Vec<usize> {
    let patterns = start.experiment.patterns.iter().enumerate();
    let own = patterns.filter(|(_, own)| {
        IntensityList::of(&own.setup).is_none() && Axis::of(&own.setup) != Axis::Distance
    });
    own.map(|(i, _)| i).collect()
}

/// `start` with `members` alone, and by the names of `start` those that its parameters have then.
fn apart(
    start: &Snapshot,
    members: &[usize],
) -> Result<(Snapshot, Vec<(String, String)>), EngineError> {
    let all = |start: &Snapshot| {
        let names = start.params.keys();
        names.map(|name| (name.clone(), name.clone())).collect()
    };
    if members.len() == start.experiment.patterns.len() {
        return Ok((start.clone(), all(start)));
    }
    let experiment = Experiment {
        patterns: (members.iter())
            .map(|i| start.experiment.patterns[*i].clone())
            .collect(),
        // Neither has a say in a Le Bail fit.
        restraints: Vec::new(),
        bodies: Vec::new(),
    };
    let known = parameters(&experiment)?;
    let own = |name: &str, i: usize| {
        local_name(name, start, i).filter(|own| match *members {
            [_] => known.contains_key(own),
            // A cell of its own is none of the parameters that every pattern has.
            _ => known.contains_key(name) || known.contains_key(own),
        })
    };
    let mut names: BTreeMap<String, String> = (start.params.keys())
        .filter(|name| known.contains_key(*name))
        .map(|name| (name.clone(), name.clone()))
        .collect();
    for name in start.params.keys() {
        if let Some(own) = members.iter().find_map(|i| own(name, *i)) {
            let now = match members {
                [_] => own,
                _ => name.clone(),
            };
            names.retain(|_, taken| *taken != now);
            names.insert(name.clone(), now);
        }
    }
    let names: Vec<(String, String)> = names.into_iter().collect();
    let mut params = known;
    for (name, now) in &names {
        let mut own = start.params[name].clone();
        if let State::Tied(formula) = &own.state {
            own.state = tied(formula, &names)?.map_or(State::Fixed, State::Tied);
        }
        params.insert(now.clone(), own);
    }
    let mut apart = start.clone();
    apart.experiment = Arc::new(experiment);
    apart.params = params;
    Ok((apart, names))
}

/// `formula` by the new names, `None` where it needs a parameter that is not among them.
fn tied(formula: &Formula, names: &[(String, String)]) -> Result<Option<Formula>, EngineError> {
    let text = formula.to_string();
    let new = |name: &str| {
        names
            .iter()
            .find(|(old, _)| old == name)
            .map(|(_, now)| now)
    };
    if !text.contains('{') {
        return new(&text).map(|now| Formula::parse(now)).transpose();
    }
    let mut parts = text.split('{');
    let mut own = parts.next().unwrap_or_default().to_owned();
    for part in parts {
        let Some((name, rest)) = part.split_once('}') else {
            return Ok(None);
        };
        let Some(now) = new(name) else {
            return Ok(None);
        };
        own += &format!("{{{now}}}{rest}");
    }
    Formula::parse(&own).map(Some)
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
        let members = with_lines(start);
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
        let (apart, names) = apart(&start, &members).map_err(words)?;
        let outcome = fit(&apart).map_err(words)?;
        match &outcome.status {
            Status::Cancelled => return Ok(None),
            Status::NotConverged(reason) => {
                return refuse(format!("the Le Bail fit did not converge: {reason}"));
            }
            Status::Converged => {}
        }
        let mut params = start.params.clone();
        for (name, now) in &names {
            if let (Some(own), Some(fitted)) = (params.get_mut(name), outcome.params.get(now)) {
                own.value = fitted.value;
            }
        }
        let lines = (start.params.iter())
            .filter(|(name, own)| places_lines(name) && matches!(own.state, State::Free { .. }))
            .filter(|(name, _)| names.iter().any(|(own, _)| own == *name))
            .map(|(name, _)| (name.clone(), params[name].value))
            .collect();
        let mut patterns = Vec::new();
        for (at, (member, fitted)) in members.iter().zip(&outcome.patterns).enumerate() {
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
                true => Some(area_squares(&*apart.experiment, &outcome, at, phase).map_err(words)?),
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
