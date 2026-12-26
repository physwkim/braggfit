//! How a data file is read that does not say it itself.

use std::fmt;
use std::path::Path;
use std::str::FromStr;

use hrpd_io::{Measurement, Pattern};
use hrpd_pcr::Data;

use super::Source;
use crate::Axis;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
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

impl Source {
    pub fn laid_out(path: &Path, layout: Layout) -> Result<Self, String> {
        let failed = |error: &dyn fmt::Display| format!("{}: {error}", path.display());
        let text = hrpd_io::text(path).map_err(|error| failed(&error))?;
        let bank = |ins, bank: usize, by_time| {
            let data = Data::of_file(&text, ins, bank - 1, by_time);
            let data = data.map_err(|error| failed(&error))?;
            let pattern = Pattern {
                two_theta: data.two_theta,
                intensity: data.intensity,
                sigma: data.sigma,
            };
            Ok::<_, String>((pattern, data.remarks))
        };
        let (axis, (pattern, remarks)) = match layout {
            Layout::FullProf { ins, bank: own } => (None, bank(ins, own, false)?),
            Layout::Times { bank: own } => (Some(Axis::Time), bank(12, own, true)?),
            Layout::Columns { x, y, sigma } => {
                let read = Measurement::of_columns(&text, x, y, sigma);
                let read = read.map_err(|error| failed(&error))?;
                (None, (read.pattern, read.remarks))
            }
        };
        let name = path.file_name().unwrap_or(path.as_os_str());
        let name = format!("{} ({layout})", name.to_string_lossy());
        let mut source = Self::new(name, axis, pattern, true);
        source.notes.splice(0..0, remarks);
        Ok(source)
    }
}
