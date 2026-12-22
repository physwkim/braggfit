//! Sole owner of project state. State changes only through [`Project::apply`] and
//! [`Project::refine`], each of which replaces the immutable snapshot.

use std::sync::Arc;

use hrpd_engine::{
    Calculation, Cancel, EngineError, Experiment, Member, Outcome, Param, Params, State, Status,
    Weighting,
};

#[derive(Clone, Debug)]
pub struct Snapshot {
    pub revision: u64,
    pub experiment: Experiment,
    pub params: Params,
}

#[derive(Clone, Debug)]
pub enum Command {
    /// The name `<pattern>/<phase>/a` of a shared parameter `<phase>/a`, here and in
    /// [`Self::SetState`], gives that pattern its own one.
    Set {
        name: String,
        value: f64,
    },
    SetState {
        name: String,
        state: State,
    },
    /// Returns a pattern from its own parameter `<pattern>/<phase>/a` to the shared one.
    Share {
        name: String,
    },
    SetWeighting {
        pattern: String,
        weighting: Weighting,
    },
    /// Weight of a pattern among several.
    SetWeight {
        pattern: String,
        weight: f64,
    },
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Method {
    Rietveld,
    LeBail,
}

#[derive(Debug)]
pub struct Project {
    current: Arc<Snapshot>,
}

impl Project {
    pub fn new(experiment: impl Into<Experiment>) -> Result<Self, EngineError> {
        let experiment = experiment.into();
        let params = hrpd_engine::initial_parameters(&experiment)?;
        Ok(Self {
            current: Arc::new(Snapshot {
                revision: 0,
                experiment,
                params,
            }),
        })
    }

    #[must_use]
    pub fn snapshot(&self) -> Arc<Snapshot> {
        Arc::clone(&self.current)
    }

    fn commit(&mut self, mut next: Snapshot) {
        next.revision = self.current.revision + 1;
        self.current = Arc::new(next);
    }

    pub fn apply(&mut self, command: Command) -> Result<(), EngineError> {
        let explain = |error| hrpd_engine::explain(&self.current.experiment, error);
        let next = self.changed(command).map_err(explain)?;
        self.commit(next);
        Ok(())
    }

    fn changed(&self, command: Command) -> Result<Snapshot, EngineError> {
        let mut next = (*self.current).clone();
        match command {
            Command::Set { name, value } => {
                if !value.is_finite() {
                    return Err(EngineError::Unsupported(format!("{name}: {value}")));
                }
                parameter(&mut next, name)?.value = value;
            }
            Command::SetState { name, state } => {
                parameter(&mut next, name)?.state = state;
                hrpd_engine::check_ties(&next.params)?;
            }
            Command::Share { name } => {
                let shared = hrpd_engine::shared(&next.experiment, &name)?;
                if shared.is_none() || next.params.remove(&name).is_none() {
                    return Err(EngineError::Unsupported(format!(
                        "{name} is not a pattern's own value of a shared parameter"
                    )));
                }
                hrpd_engine::check_ties(&next.params)?;
            }
            Command::SetWeighting { pattern, weighting } => {
                let setup = &mut member(&mut next, &pattern)?.setup;
                if setup.data.sigma.is_some() {
                    return Err(EngineError::Unsupported(
                        "the data carry their own uncertainties".into(),
                    ));
                }
                setup.weighting = Some(weighting);
            }
            Command::SetWeight { pattern, weight } => {
                member(&mut next, &pattern)?.weight = weight;
                hrpd_engine::initial_parameters(&next.experiment)?;
            }
        }
        Ok(next)
    }

    /// The calculated patterns at the current values.
    pub fn calculate(&self) -> Result<Vec<Calculation>, EngineError> {
        hrpd_engine::calculate_all(&self.current.experiment, &self.current.params)
    }

    /// Only a converged refinement changes the project.
    pub fn refine(&mut self, method: Method, cancel: &Cancel) -> Result<Outcome, EngineError> {
        let snapshot = self.snapshot();
        let (experiment, params) = (&snapshot.experiment, &snapshot.params);
        let outcome = match method {
            Method::Rietveld => hrpd_engine::rietveld(experiment, params, cancel),
            Method::LeBail => hrpd_engine::lebail(experiment, params, cancel),
        }?;
        if outcome.status == Status::Converged {
            let mut next = (*snapshot).clone();
            next.params.clone_from(&outcome.params);
            for (member, fitted) in next.experiment.patterns.iter_mut().zip(&outcome.patterns) {
                member.setup.phases.clone_from(&fitted.phases);
            }
            self.commit(next);
        }
        Ok(outcome)
    }
}

fn parameter(snapshot: &mut Snapshot, name: String) -> Result<&mut Param, EngineError> {
    if !snapshot.params.contains_key(&name) {
        let shared = hrpd_engine::shared(&snapshot.experiment, &name)?;
        let value = shared.and_then(|shared| Some(snapshot.params.get(&shared)?.value));
        let value = value.ok_or_else(|| EngineError::UnknownParameter(name.clone()))?;
        let state = State::Fixed;
        (snapshot.params).insert(name.clone(), Param { value, state });
    }
    Ok(snapshot.params.get_mut(&name).expect("inserted above"))
}

fn member<'a>(snapshot: &'a mut Snapshot, name: &str) -> Result<&'a mut Member, EngineError> {
    let mut members = snapshot.experiment.patterns.iter_mut();
    let found = members.find(|member| member.name == name);
    found.ok_or_else(|| EngineError::Unsupported(format!("no pattern is named {name}")))
}
