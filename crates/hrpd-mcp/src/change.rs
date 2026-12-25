//! One pattern made into other data.

use std::path::PathBuf;

use hrpd_project::change::Change;
use rmcp::schemars::{self, JsonSchema};
use serde::Deserialize;

#[derive(Clone, Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ChangePattern {
    /// A data file. Without it a measured pattern of the project is meant.
    pub file: Option<PathBuf>,
    /// Of an NXazint1d file with several frames, from 1.
    pub frame: Option<usize>,
    /// Of a project with several patterns.
    pub pattern: Option<String>,
    pub change: AskedChange,
    /// The new data file, such as slope.xye.
    pub path: PathBuf,
}

#[derive(Clone, Debug, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case", deny_unknown_fields)]
pub enum AskedChange {
    Derivative {
        /// How many points the parabola is fitted to: an odd number from 3, which is taken if left
        /// out, to 501. More give less noise and flatter peaks.
        points: Option<usize>,
    },
}

impl AskedChange {
    pub fn of(&self) -> Change {
        match self {
            Self::Derivative { points } => Change::Derivative {
                points: points.unwrap_or(3),
            },
        }
    }
}

#[derive(Clone, Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct IntegratePattern {
    /// A data file. Without it a measured pattern of the project is meant.
    pub file: Option<PathBuf>,
    /// Of an NXazint1d file with several frames, from 1.
    pub frame: Option<usize>,
    /// Of a project with several patterns.
    pub pattern: Option<String>,
    /// On the x axis of the data; without it from the first point.
    pub from: Option<f64>,
    pub to: Option<f64>,
    /// The background is the straight line through the means of so many points at each limit: 3 if
    /// left out, 0 for none.
    pub ends: Option<usize>,
}
