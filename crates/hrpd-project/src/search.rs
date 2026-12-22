//! The structure of a phase searched from its intensities, without a change of the project.

use std::collections::BTreeMap;
use std::path::PathBuf;

use hrpd_engine::{
    Body, Control, Outcome, Params, Phase, RFactors, Restraint, Setup, State, Status,
};
use hrpd_search::{
    Contact, Observed, Options, Overlap, Problem, Run, group, positions, read_intensities,
};
use serde::{Deserialize, Serialize};

use crate::{Change, Command, Content, ProjectError, Snapshot, UNEXPLAINED, changed};

/// Every position of the phase is searched, whatever its state in the project. Ties of the project
/// hold, and limits of free parameters bound them.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct Search {
    /// May be left out if there is only one, as the pattern.
    pub phase: Option<String>,
    /// Whose Le Bail fit gives the intensities, and whose radiation the listed ones have.
    pub pattern: Option<String>,
    /// A list in place of the Le Bail fit, see [`hrpd_search::read_intensities`].
    pub intensities: Option<PathBuf>,
    /// In place of the rigid bodies of the project.
    pub bodies: Option<Vec<Body>>,
    /// By name of a position parameter, in place of those of the project. A distance or angle
    /// within a body is only searched if it has limits.
    pub limits: BTreeMap<String, [f64; 2]>,
    /// Position parameters that stay.
    pub fixed: Vec<String>,
    pub contacts: Vec<Contact>,
    pub overlap: Overlap,
    pub options: Options,
}

/// A structure that a search found, for [`Command::TakeSolution`].
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Solved {
    pub values: BTreeMap<String, f64>,
    /// As in [`Command::SetBodies`]; `None` leaves them.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub bodies: Option<Vec<Body>>,
    /// As in [`Command::SetRestraints`]; `None` leaves them.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub restraints: Option<Vec<Restraint>>,
}

/// Runs that ended at one structure.
#[derive(Clone, Debug)]
pub struct Candidate {
    /// Positions in [`Found::runs`], the best first, whose structure this is.
    pub runs: Vec<usize>,
    pub cost: f64,
    /// Å between the atoms of the best run and those of the farthest of the others.
    pub spread: f64,
    /// Coordinates by label.
    pub atoms: BTreeMap<String, [f64; 3]>,
    pub solved: Solved,
}

#[derive(Clone, Debug, Default)]
pub struct Found {
    /// The finished ones, by number.
    pub runs: Vec<Run>,
    /// The best first.
    pub candidates: Vec<Candidate>,
    /// How many intensities, or sums of those that overlap, the structures have to explain.
    pub observed: usize,
    /// Of the Le Bail fit.
    pub factors: Option<RFactors>,
    pub warnings: Vec<String>,
}

fn refuse<T>(reason: String) -> Result<T, String> {
    Err(reason)
}

fn words(error: impl std::fmt::Display) -> String {
    error.to_string()
}

impl Search {
    fn member(&self, snapshot: &Snapshot) -> Result<usize, String> {
        let patterns = &snapshot.experiment.patterns;
        match (&self.pattern, &patterns[..]) {
            (None, [_]) => Ok(0),
            (None, _) => refuse("name the pattern that the search is for".into()),
            (Some(name), patterns) => match patterns.iter().position(|m| m.name == *name) {
                Some(position) => Ok(position),
                None => refuse(format!("no pattern is named {name}")),
            },
        }
    }

    fn phase<'a>(&self, setup: &'a Setup) -> Result<&'a Phase, String> {
        match (&self.phase, &setup.phases[..]) {
            (None, [phase]) => Ok(phase),
            (None, _) => refuse("name the phase that the search is for".into()),
            (Some(name), phases) => match phases.iter().find(|phase| phase.name == *name) {
                Some(phase) => Ok(phase),
                None => refuse(format!("no phase is named {name}")),
            },
        }
    }

    /// The snapshot with the bodies of the search.
    fn start(&self, snapshot: &Snapshot) -> Result<Snapshot, String> {
        let Some(bodies) = &self.bodies else {
            return Ok(snapshot.clone());
        };
        let change = Change {
            command: Command::SetBodies(bodies.clone()),
            content: Content::None,
        };
        changed(snapshot, &change).map_err(words)
    }

    /// The position parameters of the phase, as they are to be searched.
    fn params(&self, start: &Snapshot, phase: &Phase) -> Result<Params, String> {
        let mut params = positions(phase, &start.experiment.bodies).map_err(words)?;
        for (name, param) in &mut params {
            let Some(own) = start.params.get(name) else {
                continue;
            };
            param.value = own.value;
            let limited = |state: &State| {
                matches!(
                    state,
                    State::Free {
                        min: Some(_),
                        max: Some(_)
                    }
                )
            };
            match &own.state {
                State::Tied(_) => param.state = own.state.clone(),
                state if limited(state) => param.state = state.clone(),
                _ => {}
            }
        }
        let free = self.limits.iter().map(|(name, [low, high])| {
            let state = State::Free {
                min: Some(*low),
                max: Some(*high),
            };
            (name, state)
        });
        for (name, state) in free.chain(self.fixed.iter().map(|name| (name, State::Fixed))) {
            let Some(param) = params.get_mut(name) else {
                return refuse(format!("{name} is no position parameter of {}", phase.name));
            };
            if let State::Tied(formula) = &param.state {
                return refuse(format!("{name} is tied to {formula}"));
            }
            param.state = state;
        }
        Ok(params)
    }

    pub(crate) fn check(&self, snapshot: &Snapshot) -> Result<(), ProjectError> {
        let check = || {
            let start = self.start(snapshot)?;
            let member = &start.experiment.patterns[self.member(&start)?];
            self.params(&start, self.phase(&member.setup)?).map(|_| ())
        };
        check().map_err(ProjectError::Refused)
    }

    /// Whether it was cancelled, and what it had found by then.
    pub(crate) fn run(
        &self,
        snapshot: &Snapshot,
        control: &Control,
        fit: impl Fn(&Snapshot) -> Result<Outcome, hrpd_engine::EngineError>,
        finished: &(dyn Fn(&Run) + Sync),
    ) -> Result<(bool, Found), String> {
        let mut start = self.start(snapshot)?;
        let member = self.member(&start)?;
        let mut setup = start.experiment.patterns[member].setup.clone();
        let name = self.phase(&setup)?.name.clone();
        let params = self.params(&start, self.phase(&setup)?)?;
        let mut factors = None;
        let observed: Vec<Observed> = if let Some(path) = &self.intensities {
            let text = std::fs::read_to_string(path)
                .map_err(|error| format!("{}: {error}", path.display()))?;
            read_intensities(&text, self.phase(&setup)?)
                .map_err(|error| format!("{}: {error}", path.display()))?
        } else {
            // They have no say in a Le Bail fit, which refuses to refine them.
            for name in params.keys() {
                if let Some(param) = start.params.get_mut(name)
                    && matches!(param.state, State::Free { .. })
                {
                    param.state = State::Fixed;
                }
            }
            let mut outcome = fit(&start).map_err(words)?;
            match &outcome.status {
                Status::Cancelled => return Ok((true, Found::default())),
                Status::NotConverged(reason) => {
                    return refuse(format!("the Le Bail fit did not converge: {reason}"));
                }
                Status::Converged => {}
            }
            let fitted = outcome.patterns.swap_remove(member);
            if fitted.factors.unexplained > UNEXPLAINED {
                return refuse(format!(
                    "the Le Bail fit leaves {:.0}% of the peak misfit; check the cell, the zero \
                     and the widths",
                    100.0 * fitted.factors.unexplained
                ));
            }
            factors = Some(fitted.factors);
            setup.phases = fitted.phases;
            group(&fitted.extracted, &name, self.overlap).map_err(words)?
        };
        let bodies = &start.experiment.bodies;
        let problem = Problem::new(&setup, &name, bodies, &params, &observed, &self.contacts)
            .map_err(words)?;
        let report =
            hrpd_search::search(&problem, &self.options, control, finished).map_err(words)?;
        let candidates = (report.solutions.into_iter())
            .map(|solution| {
                let values = &report.runs[solution.runs[0]].values;
                let mut restraints = None;
                if !self.contacts.is_empty() {
                    let mut all = start.experiment.restraints.clone();
                    all.extend(problem.restraints(values)?);
                    restraints = Some(all);
                }
                Ok(Candidate {
                    atoms: problem.atoms(values)?,
                    solved: Solved {
                        values: values.clone(),
                        bodies: self.bodies.clone(),
                        restraints,
                    },
                    runs: solution.runs,
                    cost: solution.cost,
                    spread: solution.spread,
                })
            })
            .collect::<Result<_, hrpd_search::SearchError>>()
            .map_err(words)?;
        let found = Found {
            runs: report.runs,
            candidates,
            observed: observed.len(),
            factors,
            warnings: problem.warnings().to_vec(),
        };
        Ok((report.cancelled, found))
    }
}
