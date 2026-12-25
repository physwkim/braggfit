//! Zero, Dtt1, Dtt2, Dtt_1overd and angle of a bank in the resolution file of its pattern.

use hrpd_engine::{Bank, EngineError, State, TermSpec};

use serde::Serialize;

use crate::{Snapshot, member, parameter, set_terms, specs};

/// What a resolution file says otherwise than the pattern.
#[derive(Clone, Debug, Default, PartialEq, Serialize)]
pub struct Offer {
    /// That of the file and that of the pattern (degrees).
    pub two_theta: Option<[f64; 2]>,
    pub values: Vec<Offered>,
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Offered {
    pub name: String,
    pub in_file: f64,
    pub own: f64,
    /// It is free, or the last refinement found it.
    pub refined: bool,
}

/// None without such a file, or where the pattern has all that it says.
#[must_use]
pub fn offered(snapshot: &Snapshot, pattern: &str) -> Option<Offer> {
    let patterns = &snapshot.experiment.patterns;
    let setup = &patterns.iter().find(|own| own.name == pattern)?.setup;
    let bank = Bank::of(setup).ok()??;
    let own = match &patterns[..] {
        [_] => "pattern",
        _ => pattern,
    };
    let full = |name: &str| format!("{own}/{name}");
    let found = |name: &String| {
        let report = snapshot.refined().map(|(_, report)| report);
        let values = report.into_iter().flat_map(|report| &report.values);
        values.into_iter().any(|value| value.name == *name)
    };
    let given = bank.calibration();
    let others = given.others(|name| Some(snapshot.params.get(&full(name))?.value));
    let values = others.map(|(name, in_file, own)| {
        let name = full(name);
        let state = &snapshot.params[&name].state;
        Offered {
            refined: *state != State::Fixed || found(&name),
            name,
            in_file,
            own,
        }
    });
    let angle = hrpd_engine::TimeOfFlight::of(setup)?.two_theta;
    let offer = Offer {
        values: values.collect(),
        two_theta: given.other_angle(angle),
    };
    (offer != Offer::default()).then_some(offer)
}

pub(crate) fn take(
    next: &mut Snapshot,
    current: &Snapshot,
    pattern: &str,
    refined: bool,
) -> Result<(), EngineError> {
    let refuse = |reason: String| Err(EngineError::Unsupported(reason));
    let Some(offer) = offered(current, pattern) else {
        return refuse(format!(
            "no resolution file of {pattern} has another calibration than the pattern"
        ));
    };
    let bank = Bank::of(&member(next, pattern)?.setup)?;
    if let Some(name) = bank.and_then(|bank| bank.unknown_calibration()) {
        return refuse(format!(
            "the resolution file has a {name}, which the pulse of {pattern} has not"
        ));
    }
    let is_tied = |own: &&Offered| matches!(current.params[&own.name].state, State::Tied(_));
    if let Some(tied) = offer.values.iter().find(is_tied) {
        return refuse(format!("{} is tied to others", tied.name));
    }
    if !refined {
        let found = offer.values.iter().filter(|own| own.refined);
        let found: Vec<&str> = found.map(|own| own.name.as_str()).collect();
        if !found.is_empty() {
            return refuse(format!(
                "{} would lose a refined value: say that refined ones are to be replaced too",
                found.join(", ")
            ));
        }
    }
    let replaced = |what: &str, [in_file, own]: [f64; 2]| {
        format!("{what} is {in_file} now, from the resolution file, and was {own}")
    };
    let mut notes = Vec::new();
    if let Some(both @ [in_file, _]) = offer.two_theta {
        let mut terms = specs(&member(next, pattern)?.setup)?;
        for term in &mut terms {
            if let TermSpec::TimeOfFlight(bank) = term {
                bank.two_theta = in_file;
            }
        }
        set_terms(next, current, pattern, &terms)?;
        notes.push(replaced("the angle of the bank", both));
    }
    for value in &offer.values {
        parameter(next, &value.name)?.value = value.in_file;
        notes.push(replaced(&value.name, [value.in_file, value.own]));
    }
    next.notes = notes.into();
    Ok(())
}
