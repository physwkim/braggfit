//! What a person at a window and an AI client tell each other. None of it is in the history or in
//! the file of a project.

use std::collections::VecDeque;
use std::sync::Arc;

use serde::{Deserialize, Serialize};

use crate::project::{Command, Origin, ProjectError, Snapshot};

/// How many calls are kept.
const CALLS: usize = 50;
/// The longest words that go with [`Pointed`], in characters.
const WORDS: usize = 200;

/// What the window shows.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Seen {
    /// The step, or what else is chosen beside the plot.
    pub step: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub pattern: Option<String>,
    /// Of the plot, on the axis of the data.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub range: Option<[f64; 2]>,
    /// Being edited.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub parameter: Option<String>,
    /// How the names of the parameters are written.
    pub notation: String,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Target {
    Parameter(String),
    /// On the axis of the data.
    Range {
        pattern: String,
        range: [f64; 2],
    },
}

#[derive(Clone, Debug, PartialEq)]
pub struct Pointed {
    /// Another one for each time.
    pub number: u64,
    pub target: Target,
    pub words: String,
}

/// A tool that an AI client called.
#[derive(Clone, Debug, PartialEq)]
pub struct Call {
    pub number: u64,
    pub tool: String,
    /// What it is about; empty where the call does not say.
    pub about: String,
    /// `None` while it runs, then the reason if it was refused.
    pub ended: Option<Result<(), String>>,
    /// The number of the job that it started.
    pub job: Option<u64>,
}

#[derive(Clone, Debug, Default)]
pub struct Beside {
    /// `None` without a window.
    pub seen: Option<Seen>,
    pub pointed: Option<Pointed>,
    /// An AI may look and point, and no more. What it started before goes on to its end.
    pub read_only: bool,
    /// The last ones, the oldest first, and the last that started a job however often a client
    /// asks for the state of it.
    pub calls: VecDeque<Call>,
    /// The revision that the last change by a person made, or with which the project came.
    pub touched: u64,
    count: u64,
}

/// Whether the last snapshot has anything that somebody set after `revision`, beside parameters.
/// The intensities that a Le Bail refinement leaves in the model do not count.
#[must_use]
pub fn model_set_since(history: &[Arc<Snapshot>], revision: u64) -> bool {
    let place = |revision: u64| history.iter().position(|s| s.revision == revision);
    let start = place(revision).unwrap_or(0);
    // The snapshot that made the model, which parameters are written into without making another.
    let made = |mut index: usize| {
        while let Some(before) = index.checked_sub(1) {
            index = match &history[index].origin {
                Origin::Changed(
                    Command::Set { .. }
                    | Command::SetState { .. }
                    | Command::Share { .. }
                    | Command::FindPeaks { .. }
                    | Command::EditPeaks { .. },
                ) => before,
                Origin::Undone { revision }
                | Origin::Redone { revision }
                | Origin::Changed(Command::Restore { revision }) => {
                    match place(*revision).filter(|place| *place < index) {
                        Some(place) => place,
                        None => break,
                    }
                }
                _ => break,
            };
        }
        index
    };
    let Some(last) = history.len().checked_sub(1) else {
        return false;
    };
    let set = |index: usize| {
        let refined = matches!(history[index].origin, Origin::Refined { .. });
        !refined && made(index) != made(index - 1)
    };
    made(start) != made(last) && (start + 1..=last).any(set)
}

impl Beside {
    pub(crate) fn new(touched: u64) -> Self {
        Self {
            touched,
            ..Self::default()
        }
    }

    fn number(&mut self) -> u64 {
        self.count += 1;
        self.count
    }

    pub(crate) fn point(
        &mut self,
        target: Target,
        words: String,
        current: &Snapshot,
    ) -> Result<(), ProjectError> {
        let refuse = |reason: String| Err(ProjectError::Refused(reason));
        if self.seen.is_none() {
            return refuse("no window is open on this project: nobody would see it".into());
        }
        let length = words.trim().chars().count();
        if length == 0 || length > WORDS || words.contains('\n') {
            return refuse(format!(
                "words: one line of 1 to {WORDS} characters, this has {length}"
            ));
        }
        match &target {
            Target::Parameter(name) if !current.params.contains_key(name) => {
                return refuse(format!("there is no parameter `{name}`"));
            }
            Target::Range { pattern, .. }
                if !(current.experiment.patterns.iter()).any(|known| known.name == *pattern) =>
            {
                return refuse(format!("there is no pattern `{pattern}`"));
            }
            Target::Range {
                range: [from, to], ..
            } if !(from.is_finite() && to.is_finite() && from < to) => {
                return refuse(format!("a range runs upwards: {from} to {to}"));
            }
            _ => (),
        }
        self.pointed = Some(Pointed {
            number: self.number(),
            target,
            words: words.trim().into(),
        });
        Ok(())
    }

    pub(crate) fn called(&mut self, tool: String, about: String) -> u64 {
        let number = self.number();
        self.calls.push_back(Call {
            number,
            tool,
            about,
            ended: None,
            job: None,
        });
        if self.calls.len() > CALLS {
            let started = self.calls.iter().rposition(|call| call.job.is_some());
            self.calls.remove(usize::from(started == Some(0)));
        }
        number
    }

    pub(crate) fn call_started(&mut self, number: u64, job: u64) {
        if let Some(call) = self.calls.iter_mut().find(|call| call.number == number) {
            call.job = Some(job);
        }
    }

    pub(crate) fn call_ended(&mut self, number: u64, end: Result<(), String>) {
        if let Some(call) = self.calls.iter_mut().find(|call| call.number == number) {
            call.ended = Some(end);
        }
    }
}
