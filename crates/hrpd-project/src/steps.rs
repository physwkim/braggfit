//! The history as a person sees it: what one call made is one step, and undo and redo move along
//! the steps. Neither takes anything out of the history.

use std::borrow::Borrow;

use hrpd_engine::State;

use crate::{Command, Origin, Snapshot};

/// Where undo and redo lead to, by revision.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Steps {
    /// The last snapshot of the step that made the current state, which undo takes back.
    pub at: u64,
    pub undo: Option<u64>,
    pub redo: Option<u64>,
}

impl Origin {
    /// The snapshot whose state came back.
    #[must_use]
    pub fn back_to(&self) -> Option<u64> {
        match self {
            Self::Undone { revision }
            | Self::Redone { revision }
            | Self::Changed(Command::Restore { revision }) => Some(*revision),
            _ => None,
        }
    }

    pub(crate) fn back_to_mut(&mut self) -> Option<&mut u64> {
        match self {
            Self::Undone { revision }
            | Self::Redone { revision }
            | Self::Changed(Command::Restore { revision }) => Some(revision),
            _ => None,
        }
    }
}

/// The history in steps: the snapshots of each call, the oldest first.
pub fn grouped<S: Borrow<Snapshot>>(history: &[S]) -> impl Iterator<Item = &[S]> {
    history.chunk_by(|_, next| next.borrow().same_step)
}

/// # Panics
/// If the history is empty, which that of a project never is.
#[must_use]
pub fn steps<S: Borrow<Snapshot>>(history: &[S]) -> Steps {
    let (mut undo, mut redo) = (Vec::new(), Vec::new());
    let mut ends = grouped(history).map(|step| step.last().expect("never empty").borrow());
    let mut at = ends.next().expect("never empty").revision;
    for end in ends {
        // A file says how each snapshot was made: one undo too many in it is a step of its own.
        let (from, to) = match end.origin {
            Origin::Undone { .. } if !undo.is_empty() => (&mut undo, &mut redo),
            Origin::Redone { .. } if !redo.is_empty() => (&mut redo, &mut undo),
            _ => {
                undo.push(at);
                redo.clear();
                at = end.revision;
                continue;
            }
        };
        to.push(at);
        at = from.pop().expect("not empty");
    }
    Steps {
        at,
        undo: undo.last().copied(),
        redo: redo.last().copied(),
    }
}

/// The snapshots that led to the state of the last one, that one first. In place of one that only
/// brought an earlier state back stands the earlier one.
#[must_use]
pub fn lineage<S: Borrow<Snapshot>>(history: &[S]) -> Vec<&Snapshot> {
    let mut line = Vec::new();
    let mut left = history;
    while let Some((last, before)) = left.split_last() {
        let last = last.borrow();
        let back = last.origin.back_to();
        match back.and_then(|to| before.iter().position(|s| s.borrow().revision == to)) {
            Some(at) => left = &before[..=at],
            None => {
                line.push(last);
                left = before;
            }
        }
    }
    line
}

/// The parameters that the last step to free any of those free now has freed.
#[must_use]
pub fn last_freed<S: Borrow<Snapshot>>(history: &[S]) -> Vec<String> {
    let line = lineage(history);
    let Some(now) = line.first() else {
        return Vec::new();
    };
    let free = |snapshot: &Snapshot, name: &str| {
        let param = snapshot.params.get(name);
        param.is_some_and(|param| matches!(param.state, State::Free { .. }))
    };
    let mut names: Vec<&String> = now.params.keys().filter(|name| free(now, name)).collect();
    // `line` is the newest first, so that a step ends where its first snapshot is.
    let starts = line.iter().zip(&line[1..]).filter(|(s, _)| !s.same_step);
    for (_, before) in starts {
        if names.iter().any(|name| !free(before, name)) {
            names.retain(|name| !free(before, name));
            return names.into_iter().cloned().collect();
        }
    }
    Vec::new()
}
