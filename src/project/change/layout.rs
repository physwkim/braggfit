//! How a data file is read that does not say it itself.

use std::fmt;
use std::path::Path;
use std::str::FromStr;

use crate::io::{Distances, Loaded, Measurement, Pattern, PatternError};
use crate::pcr::Data;
use serde::{Deserialize, Serialize};

use super::Source;
use crate::project::{Axis, ProjectError};

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(try_from = "String", into = "String")]
pub enum Layout {
    /// As a control file of FullProf numbers it (`Ins`), and the bank, from 1.
    FullProf { ins: i32, bank: usize },
    /// Of GSAS by time of flight: the bank, from 1.
    Times { bank: usize },
    /// The columns of x, y and the uncertainties, from 1.
    Columns {
        x: usize,
        y: usize,
        sigma: Option<usize>,
    },
}

impl Layout {
    pub const FORMS: &'static str = "fullprof:INS[,BANK], gsas-times:BANK or columns:X,Y[,SIGMA]";
}

/// Such as `fullprof:3`, `fullprof:14,2`, `gsas-times:1` or `columns:1,3`.
impl FromStr for Layout {
    type Err = String;

    fn from_str(text: &str) -> Result<Self, String> {
        let wrong = || format!("{text}: a file is read as {}", Self::FORMS);
        let (word, numbers) = text.trim().split_once(':').ok_or_else(wrong)?;
        let numbers = numbers.split(',').map(|own| own.trim().parse());
        let numbers: Vec<i32> = numbers.collect::<Result<_, _>>().map_err(|_| wrong())?;
        let from_one = |own: i32| usize::try_from(own).ok().filter(|own| *own > 0);
        let read = match (word, &numbers[..]) {
            ("fullprof", [ins]) => Some(Self::FullProf { ins: *ins, bank: 1 }),
            ("fullprof", [ins, bank]) => from_one(*bank).map(|bank| {
                let ins = *ins;
                Self::FullProf { ins, bank }
            }),
            ("gsas-times", [bank]) => from_one(*bank).map(|bank| Self::Times { bank }),
            ("columns", [x, y, rest @ ..]) if rest.len() < 2 => {
                let sigma = rest.first().map(|own| from_one(*own));
                match (from_one(*x), from_one(*y), sigma) {
                    (Some(x), Some(y), None) => Some(Self::Columns { x, y, sigma: None }),
                    (Some(x), Some(y), Some(Some(sigma))) => {
                        let sigma = Some(sigma);
                        Some(Self::Columns { x, y, sigma })
                    }
                    _ => None,
                }
            }
            _ => None,
        };
        read.ok_or_else(wrong)
    }
}

impl TryFrom<String> for Layout {
    type Error = String;

    fn try_from(text: String) -> Result<Self, String> {
        text.parse()
    }
}

impl From<Layout> for String {
    fn from(layout: Layout) -> Self {
        layout.to_string()
    }
}

impl fmt::Display for Layout {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::FullProf { ins, bank: 1 } => write!(f, "fullprof:{ins}"),
            Self::FullProf { ins, bank } => write!(f, "fullprof:{ins},{bank}"),
            Self::Times { bank } => write!(f, "gsas-times:{bank}"),
            Self::Columns { x, y, sigma } => {
                write!(f, "columns:{x},{y}")?;
                sigma.map_or(Ok(()), |sigma| write!(f, ",{sigma}"))
            }
        }
    }
}

fn refused(path: &Path, reason: &dyn fmt::Display) -> ProjectError {
    ProjectError::File {
        path: path.display().to_string(),
        reason: reason.to_string(),
    }
}

pub(crate) fn unread(path: &Path, error: PatternError) -> ProjectError {
    match error {
        PatternError::Read { source, .. } => ProjectError::io(path)(source),
        other => refused(path, &other),
    }
}

/// The pattern of a data file, in this `layout` or in the one that the file shows. `frame`: as in
/// [`Loaded::read`].
pub fn load(
    path: &Path,
    frame: Option<usize>,
    layout: Option<Layout>,
) -> Result<Loaded, ProjectError> {
    match (frame, layout) {
        (frame, None) => Loaded::read(path, frame).map_err(|error| unread(path, error)),
        (Some(_), Some(_)) => {
            let reason = "a frame is of an NXazint1d file, which shows its layout itself";
            Err(refused(path, &reason))
        }
        (None, Some(layout)) => {
            let (_, pattern, remarks) = laid_out(path, layout)?;
            let columns = matches!(layout, Layout::Columns { .. });
            Ok(Loaded {
                pattern,
                azint: None,
                distances: columns.then(|| Distances::of(path)).flatten(),
                remark: (!remarks.is_empty()).then(|| remarks.join("; ")),
            })
        }
    }
}

fn laid_out(
    path: &Path,
    layout: Layout,
) -> Result<(Option<Axis>, Pattern, Vec<String>), ProjectError> {
    let text = crate::io::text(path).map_err(ProjectError::io(path))?;
    let bank = |ins, bank: usize, by_time| {
        let data = Data::of_file(&text, ins, bank - 1, by_time);
        let data = data.map_err(|error| refused(path, &error))?;
        let pattern = Pattern {
            two_theta: data.two_theta,
            intensity: data.intensity,
            sigma: data.sigma,
        };
        Ok::<_, ProjectError>((pattern, data.remarks))
    };
    let (axis, (pattern, remarks)) = match layout {
        Layout::FullProf { ins, bank: own } => (None, bank(ins, own, false)?),
        Layout::Times { bank: own } => (Some(Axis::Time), bank(12, own, true)?),
        Layout::Columns { x, y, sigma } => {
            let read = Measurement::of_columns(&text, x, y, sigma);
            let read = read.map_err(|error| refused(path, &error))?;
            (None, (read.pattern, read.remarks))
        }
    };
    Ok((axis, pattern, remarks))
}

impl Source {
    pub fn laid_out(path: &Path, layout: Layout) -> Result<Self, String> {
        let (axis, pattern, remarks) = laid_out(path, layout).map_err(|error| error.to_string())?;
        let name = path.file_name().unwrap_or(path.as_os_str());
        let name = format!("{} ({layout})", name.to_string_lossy());
        let mut source = Self::new(name, axis, pattern, true);
        source.notes.splice(0..0, remarks);
        Ok(source)
    }
}
