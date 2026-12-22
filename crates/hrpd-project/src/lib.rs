//! Sole owner of project state. State changes only through [`Project::apply`] and
//! [`Project::refine`], each of which replaces the immutable snapshot.

use std::sync::Arc;

use hrpd_engine::{
    Calculation, Cancel, EngineError, Outcome, Params, Setup, State, Status, Weighting,
};

#[derive(Clone, Debug)]
pub struct Snapshot {
    pub revision: u64,
    pub setup: Setup,
    pub params: Params,
}

#[derive(Clone, Debug)]
pub enum Command {
    Set { name: String, value: f64 },
    SetState { name: String, state: State },
    SetWeighting(Weighting),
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
    pub fn new(setup: Setup) -> Result<Self, EngineError> {
        let params = hrpd_engine::initial_parameters(&setup)?;
        Ok(Self {
            current: Arc::new(Snapshot {
                revision: 0,
                setup,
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
        let explain = |error| hrpd_engine::explain(&self.current.setup, error);
        let next = self.changed(command).map_err(explain)?;
        self.commit(next);
        Ok(())
    }

    fn changed(&self, command: Command) -> Result<Snapshot, EngineError> {
        let mut next = (*self.current).clone();
        let unknown = |name: &str| EngineError::UnknownParameter(name.to_owned());
        match command {
            Command::Set { name, value } => {
                if !value.is_finite() {
                    return Err(EngineError::Unsupported(format!("{name}: {value}")));
                }
                next.params
                    .get_mut(&name)
                    .ok_or_else(|| unknown(&name))?
                    .value = value;
            }
            Command::SetState { name, state } => {
                next.params
                    .get_mut(&name)
                    .ok_or_else(|| unknown(&name))?
                    .state = state;
                hrpd_engine::check_ties(&next.params)?;
            }
            Command::SetWeighting(weighting) => {
                if next.setup.data.sigma.is_some() {
                    return Err(EngineError::Unsupported(
                        "the data carry their own uncertainties".into(),
                    ));
                }
                next.setup.weighting = Some(weighting);
            }
        }
        Ok(next)
    }

    /// The calculated pattern at the current values.
    pub fn calculate(&self) -> Result<Calculation, EngineError> {
        hrpd_engine::calculate(&self.current.setup, &self.current.params)
    }

    /// Only a converged refinement changes the project.
    pub fn refine(&mut self, method: Method, cancel: &Cancel) -> Result<Outcome, EngineError> {
        let snapshot = self.snapshot();
        let run = match method {
            Method::Rietveld => hrpd_engine::rietveld,
            Method::LeBail => hrpd_engine::lebail,
        };
        let outcome = run(&snapshot.setup, &snapshot.params, cancel)?;
        if outcome.status == Status::Converged {
            let mut next = (*snapshot).clone();
            next.params.clone_from(&outcome.params);
            next.setup.phases.clone_from(&outcome.phases);
            self.commit(next);
        }
        Ok(outcome)
    }
}
