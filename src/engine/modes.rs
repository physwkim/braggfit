//! Unknowns that only other parameters are tied to.

use std::collections::BTreeSet;

use crate::engine::terms::{Parameter, Term, TermSpec};
use crate::engine::{EngineError, Phase, unsupported};

/// Amplitudes of the modes of a distorted structure, `<phase>/amplitude_<name>`: the ties of
/// positions, occupancies, displacements and moments give each as its value in the parent plus the
/// sum of amplitude times component. Campbell et al., J. Appl. Cryst. 39 (2006) 607.
#[derive(Debug)]
pub struct ModeAmplitudes {
    phase: usize,
    names: Vec<String>,
    parameters: Vec<String>,
}

impl ModeAmplitudes {
    /// `index` is the position of `phase` in [`crate::engine::Setup::phases`].
    pub fn new(index: usize, phase: &Phase, names: &[String]) -> Result<Self, EngineError> {
        if names.is_empty() {
            return Err(unsupported("amplitudes need at least one name".into()));
        }
        let mut seen = BTreeSet::new();
        for name in names {
            if name.is_empty() || name.contains(['/', '{', '}', '*']) {
                return Err(unsupported(format!(
                    "an amplitude cannot be named \"{name}\": it needs a name without / {{ }} *"
                )));
            }
            if !seen.insert(name) {
                return Err(unsupported(format!("two amplitudes are named {name}")));
            }
        }
        let own = names.iter();
        Ok(Self {
            phase: index,
            names: names.to_vec(),
            parameters: own
                .map(|name| format!("{}/amplitude_{name}", phase.name))
                .collect(),
        })
    }
}

impl Term for ModeAmplitudes {
    fn spec(&self) -> Option<TermSpec> {
        Some(TermSpec::ModeAmplitudes {
            phase: self.phase,
            names: self.names.clone(),
        })
    }

    fn parameters(&self) -> Vec<Parameter> {
        let names = self.parameters.iter();
        names.map(|name| Parameter::new(name, 0.0)).collect()
    }

    fn of_structure(&self) -> Option<usize> {
        Some(self.phase)
    }
}
