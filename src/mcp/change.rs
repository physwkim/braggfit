//! One pattern made into other data.

use std::path::{Path, PathBuf};

use crate::project::change::{Adjust, Change, Ground, Scale};
use rmcp::schemars::{self, JsonSchema};
use serde::Deserialize;

use crate::mcp::peaks::Smooth;

#[derive(Clone, Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ChangePattern {
    /// A data file. Without it a measured pattern of the project is meant.
    pub file: Option<PathBuf>,
    /// Of an NXazint1d file with several frames, from 1.
    pub frame: Option<usize>,
    /// How a data file is laid out, if it does not say it: fullprof:INS[,BANK] with FullProf's number
    /// of the format, gsas-times:BANK, or columns:X,Y[,SIGMA] counted from 1.
    #[serde(rename = "as")]
    pub layout: Option<String>,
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
    /// The same points over another axis. An axis is angle:WAVELENGTH[,ZERO],
    /// time:DIFC[,ZERO[,DIFA[,DIFB]]], energy:2THETA (of the detector), d, Q, s (1/d) or stl
    /// (sin θ/λ), in Å, degrees, µs and keV, such as angle:1.5406.
    Convert {
        /// The axis of a data file that does not say it. A pattern of the project knows its own.
        from: Option<String>,
        to: String,
    },
    /// The efficiency of the detector at each point: the value by the smoothed one, of a sample
    /// that scatters evenly.
    Efficiency {
        /// Over more points than what is to stay in the efficiency, such as 101.
        smoothing: Smooth,
    },
    /// The points divided by efficiencies.
    Correct {
        /// A data file with the same x axis whose values are efficiencies.
        efficiency: PathBuf,
    },
    /// The points moved, cut to a range, smoothed, freed of a background, scaled and brought to
    /// equal steps: what is given, in this order.
    Adjust {
        /// Places times this.
        stretch: Option<f64>,
        /// z1, z2 and z3 of z1 + z2 cos θ + z3 sin θ, which is added to the places; [0.02, 0, 0]
        /// moves all alike.
        shift: Option<[f64; 3]>,
        /// The range that is kept, on the moved axis.
        from: Option<f64>,
        to: Option<f64>,
        smoothing: Option<Smooth>,
        /// Take off the background found in so many parts of the range, from 2 to 100.
        background: Option<usize>,
        /// Take off the lines between the points of this data file.
        background_file: Option<PathBuf>,
        /// Values times this.
        factor: Option<f64>,
        /// Added to the values.
        offset: Option<f64>,
        /// Between the points of the result, each the mean over its step.
        step: Option<f64>,
    },
}

impl AskedChange {
    /// `input`: where a file that is named is.
    pub fn of(&self, input: impl Fn(&Path) -> Result<PathBuf, String>) -> Result<Change, String> {
        Ok(match self {
            Self::Derivative { points } => Change::Derivative {
                points: points.unwrap_or(3),
            },
            Self::Efficiency { smoothing } => Change::Efficiency {
                smoothing: (*smoothing).into(),
            },
            Self::Correct { efficiency } => Change::Correct {
                by: input(efficiency)?,
            },
            Self::Adjust {
                stretch,
                shift,
                from,
                to,
                smoothing,
                background,
                background_file,
                factor,
                offset,
                step,
            } => Change::Adjust(Adjust {
                stretch: stretch.unwrap_or(1.0),
                shift: shift.unwrap_or_default(),
                from: *from,
                to: *to,
                smoothing: smoothing.map(Into::into),
                background: match (background, background_file) {
                    (Some(_), Some(_)) => return Err("give one background, not two".into()),
                    (Some(parts), None) => Some(Ground::Found(*parts)),
                    (None, Some(file)) => Some(Ground::File(input(file)?)),
                    (None, None) => None,
                },
                factor: factor.unwrap_or(1.0),
                offset: offset.unwrap_or(0.0),
                step: *step,
            }),
            Self::Convert { from, to } => Change::Convert {
                from: from.as_deref().map(str::parse::<Scale>).transpose()?,
                to: to.parse()?,
            },
        })
    }
}

#[derive(Clone, Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct IntegratePattern {
    /// A data file. Without it a measured pattern of the project is meant.
    pub file: Option<PathBuf>,
    /// Of an NXazint1d file with several frames, from 1.
    pub frame: Option<usize>,
    /// How a data file is laid out, if it does not say it: fullprof:INS[,BANK] with FullProf's number
    /// of the format, gsas-times:BANK, or columns:X,Y[,SIGMA] counted from 1.
    #[serde(rename = "as")]
    pub layout: Option<String>,
    /// Of a project with several patterns.
    pub pattern: Option<String>,
    /// On the x axis of the data; without it from the first point.
    pub from: Option<f64>,
    pub to: Option<f64>,
    /// The background is the straight line through the means of so many points at each limit: 3 if
    /// left out, 0 for none.
    pub ends: Option<usize>,
}
