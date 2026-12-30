//! Bond valences of many structures, each as its file has it.

use std::path::PathBuf;
use std::sync::Arc;

use crate::engine::{Answer, Control, Inquiry, Phase};
use serde::{Deserialize, Serialize};

use crate::project::guard::guarded;

/// What [`crate::project::Command::Survey`] looks at.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Survey {
    /// CIFs; one that cannot be used does not stop the others.
    pub files: Vec<PathBuf>,
    pub asked: Inquiry,
}

/// One of [`Survey::files`].
#[derive(Clone, Debug)]
pub struct Surveyed {
    pub file: PathBuf,
    pub answer: Result<Answer, String>,
}

impl Survey {
    pub(crate) fn check(&self) -> Result<(), String> {
        if self.files.is_empty() {
            return Err("no files of structures are named".into());
        }
        self.asked.check().map_err(|error| error.to_string())
    }

    /// Whether it was cancelled.
    pub(crate) fn run(&self, control: &Control, told: impl Fn(Arc<Surveyed>)) -> bool {
        for file in &self.files {
            if control.is_cancelled() {
                return true;
            }
            let answer = guarded(|| {
                let phase =
                    Phase::from_cif("structure", file).map_err(|error| error.to_string())?;
                self.asked.answer(&phase).map_err(|error| error.to_string())
            });
            told(Arc::new(Surveyed {
                file: file.clone(),
                answer,
            }));
        }
        false
    }

    /// Names with a charge that none of `rows` has: likely a slip.
    #[must_use]
    pub fn unused(&self, rows: &[Arc<Surveyed>]) -> Vec<String> {
        let charges = self.asked.valences.charges.keys();
        let used = |name: &String| {
            let answers = rows.iter().filter_map(|row| row.answer.as_ref().ok());
            answers.into_iter().any(|own| own.named.contains(name))
        };
        charges.filter(|name| !used(name)).cloned().collect()
    }
}
