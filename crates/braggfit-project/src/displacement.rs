//! A plate that the beam passes or meets at a fixed angle has no `pattern/displacement`. Projects
//! and inputs from when it had one are read without it, with a note.

use std::collections::{BTreeMap, BTreeSet};

use braggfit_engine::{
    EngineError, Experiment, Param, Params, Quantity, Resolved, Restraint, State,
};

use crate::{Command, Snapshot, parameter};

/// Those that `experiment` had.
pub(crate) fn no_more(experiment: &Experiment) -> BTreeSet<String> {
    let alone = experiment.patterns.len() == 1;
    let plates = experiment.patterns.iter().filter(|own| {
        let mut specs = own.setup.terms.iter().filter_map(|term| term.spec());
        own.setup.radius_mm.is_some() && specs.any(|spec| spec.is_plate_in_transmission_or_fixed())
    });
    let names = plates.map(|own| match alone {
        true => "pattern/displacement".to_owned(),
        false => format!("{}/displacement", own.name),
    });
    names.collect()
}

fn is_tied_to(state: &State, gone: &BTreeSet<String>) -> bool {
    match state {
        State::Tied(formula) => formula.names().into_iter().any(|own| gone.contains(own)),
        _ => false,
    }
}

/// Takes the parameters `gone` out. One that is tied to them stays at its value.
pub(crate) fn without(
    params: &mut Params,
    gone: &BTreeSet<String>,
) -> Result<Vec<(String, Param)>, EngineError> {
    if !gone.iter().any(|name| params.contains_key(name)) {
        return Ok(Vec::new());
    }
    let values = Resolved::new(params)?.params;
    for (name, param) in params.iter_mut() {
        if is_tied_to(&param.state, gone) {
            (param.value, param.state) = (values[name].value, State::Fixed);
        }
    }
    Ok((gone.iter())
        .filter_map(|name| {
            let own = params.remove(name)?;
            let value = values[name].value;
            Some((name.clone(), Param { value, ..own }))
        })
        .collect())
}

/// Those of `gone` that `restraint` names.
fn named<'a>(
    restraint: &'a Restraint,
    gone: &'a BTreeSet<String>,
) -> impl Iterator<Item = &'a String> {
    let terms = match &restraint.quantity {
        Quantity::Sum(terms) => &terms[..],
        _ => &[],
    };
    terms.iter().filter_map(|(_, name)| gone.get(name))
}

pub(crate) fn is_restrained(restraints: &[Restraint], gone: &BTreeSet<String>) -> bool {
    restraints
        .iter()
        .any(|own| named(own, gone).next().is_some())
}

pub(crate) fn unrestrain(restraints: &mut Vec<Restraint>, gone: &BTreeSet<String>) {
    restraints.retain(|own| named(own, gone).next().is_none());
}

pub(crate) fn notes<'a>(
    lost: impl IntoIterator<Item = (&'a String, f64)>,
    restrained: bool,
) -> Vec<String> {
    let mut notes: Vec<_> = lost.into_iter().map(|(name, v)| note(name, v)).collect();
    if restrained {
        notes.push("the restraints that named it are left out too".into());
    }
    notes
}

fn note(name: &str, value: f64) -> String {
    let moved = match value == 0.0 {
        true => String::new(),
        false => format!(
            "; it was {value} mm, so the lines are no more where they were until the zero, the \
             offset or the cell is refined again"
        ),
    };
    format!(
        "{name} is left out: it is the law of a plate in symmetric reflection, and this one the \
         beam passes or meets at a fixed angle. The offset of the specimen has the law for it{moved}"
    )
}

/// Takes what an input says of the parameters that are no more out of it.
pub struct LeftOut {
    /// With the values that the input gives.
    gone: BTreeMap<String, f64>,
    names: BTreeSet<String>,
    said: BTreeSet<String>,
    restrained: bool,
}

impl LeftOut {
    #[must_use]
    pub fn of(snapshot: &Snapshot) -> Self {
        let names = no_more(&snapshot.experiment);
        Self {
            gone: names.iter().map(|name| (name.clone(), 0.0)).collect(),
            names,
            said: BTreeSet::new(),
            restrained: false,
        }
    }

    #[must_use]
    pub fn names(&self) -> &BTreeSet<String> {
        &self.names
    }

    /// `commands`, which give values and states to the parameters of `snapshot`, without them.
    pub fn commands(
        &mut self,
        snapshot: &Snapshot,
        commands: Vec<Command>,
    ) -> Result<Vec<Command>, EngineError> {
        for command in &commands {
            let (Command::Set { name, .. } | Command::SetState { name, .. }) = command else {
                continue;
            };
            self.said.extend(self.names.get(name).cloned());
            if let Command::SetState {
                state: State::Tied(formula),
                ..
            } = command
            {
                let sources = formula.names();
                (self.said).extend(
                    sources
                        .iter()
                        .filter_map(|own| self.names.get(*own).cloned()),
                );
            }
        }
        if self.said.is_empty() {
            return Ok(commands);
        }
        let mut start = snapshot.successor();
        for name in &self.names {
            let (value, state) = (0.0, State::Fixed);
            start.params.insert(name.clone(), Param { value, state });
        }
        for command in &commands {
            match command {
                Command::Set { name, value } => parameter(&mut start, name)?.value = *value,
                Command::SetState { name, state } => {
                    parameter(&mut start, name)?.state = state.clone();
                }
                _ => {}
            }
        }
        let lost = without(&mut start.params, &self.names)
            .map_err(|error| braggfit_engine::explain(&*snapshot.experiment, error))?;
        (self.gone).extend(lost.into_iter().map(|(name, param)| (name, param.value)));
        let mut left = Vec::new();
        for command in commands {
            match command {
                Command::Set { name, .. } | Command::SetState { name, .. }
                    if self.names.contains(&name) => {}
                Command::SetState { name, state } if is_tied_to(&state, &self.names) => {
                    let value = start.params[&name].value;
                    left.push(Command::Set {
                        name: name.clone(),
                        value,
                    });
                    let state = State::Fixed;
                    left.push(Command::SetState { name, state });
                }
                other => left.push(other),
            }
        }
        Ok(left)
    }

    pub fn restraints(&mut self, restraints: &mut Vec<Restraint>) {
        let named = restraints.iter().flat_map(|own| named(own, &self.names));
        self.said.extend(named.cloned());
        self.restrained |= is_restrained(restraints, &self.names);
        unrestrain(restraints, &self.names);
    }

    /// Of the parameters that the input named.
    #[must_use]
    pub fn notes(&self) -> Vec<String> {
        let said = self.said.iter().map(|name| (name, self.gone[name]));
        notes(said, self.restrained)
    }

    /// Of those that only a stage frees, unless `snapshot` already has the note.
    #[must_use]
    pub fn notes_of_stages(
        &self,
        snapshot: &Snapshot,
        is_freed: impl Fn(&str) -> bool,
    ) -> Vec<String> {
        let freed = self.names.iter().filter(|name| is_freed(name));
        let notes = freed.map(|name| note(name, 0.0));
        let is_told = |note: &String| snapshot.notes().iter().any(|own| own.starts_with(note));
        notes.filter(|note| !is_told(note)).collect()
    }
}
