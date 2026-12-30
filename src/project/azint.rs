//! What the patterns of an area detector (NXazint1d files) say about themselves, against the setup
//! they are used in; and the frames of such files.

use std::fmt::{Display, Formatter};
use std::path::{Path, PathBuf};
use std::str::FromStr;

use crate::engine::{Radiation, Sampling, Setup, Weighting};
use crate::io::{Azint, Loaded};
use serde::{Deserialize, Serialize};

use crate::project::change::{Layout, load};

/// Wavelengths and bin widths that differ by less, relative to their size, are the same.
const SAME: f64 = 1e-4;

/// What a person has to know about the pattern in `frame` of the file at `path`, whose data
/// `setup` has.
#[must_use]
pub fn notes(
    path: &Path,
    frame: Option<usize>,
    layout: Option<Layout>,
    setup: &Setup,
) -> Vec<String> {
    load(path, frame, layout).map_or_else(|_| Vec::new(), |loaded| told(loaded, setup))
}

pub(crate) fn told(loaded: Loaded, setup: &Setup) -> Vec<String> {
    let mut notes = Vec::from_iter(loaded.remark);
    if let Some(azint) = &loaded.azint {
        notes.extend(all(azint, setup));
    }
    notes
}

fn all(azint: &Azint, setup: &Setup) -> Vec<String> {
    let mut notes = azint.notes.clone();
    let mut note = |text: &str| notes.push(text.to_owned());
    if setup.data.sigma.is_none() {
        match setup.weighting {
            None => note(
                "the file has no uncertainties (I_errors): choose the weights before a refinement",
            ),
            Some(Weighting::Sqrt | Weighting::Likelihood | Weighting::Shelx { .. })
                if azint.normalized =>
            {
                note(
                    "the file has no uncertainties (I_errors), and the chosen weights are those of \
                 counts, which normalised intensities are not: the uncertainties of the results \
                 have no true scale",
                )
            }
            Some(_) => {}
        }
    }
    let differ = |own: f64, other: f64| (own - other).abs() > SAME * other.abs();
    let own = setup.wavelength();
    if let Some(wavelength) = azint
        .wavelength
        .filter(|wavelength| differ(own, *wavelength))
    {
        note(&format!(
            "the wavelength of the file is {wavelength} Å, that of the pattern {own} Å"
        ));
    }
    match (azint.polarization_applied, setup.radiation) {
        (Some(true), Radiation::XRay { polarization }) if polarization != 1.0 => note(
            "the file says that its intensities are corrected for polarization, and the pattern \
             corrects them again",
        ),
        (Some(false), Radiation::XRay { polarization: 1.0 }) => note(
            "the file says that its intensities are not corrected for polarization, and the \
             pattern does not correct them either",
        ),
        _ => {}
    }
    let own = match setup.radiation {
        Radiation::XRay { .. } => "x-ray",
        Radiation::Neutron => "neutron",
        Radiation::Electron => "electron",
    };
    if (azint.probe.as_deref()).is_some_and(|probe| probe != own) {
        note("the file is of another radiation than the pattern");
    }
    if let Some(width) = azint.bin_width {
        match setup.sampling {
            Sampling::Point => note(&format!(
                "the data are means over bins of {width:.5}°, and the pattern takes them as points"
            )),
            Sampling::Bins { width: own } if differ(own, width) => note(&format!(
                "the bins of the file are {width:.5}° wide, those of the pattern {own}°"
            )),
            Sampling::Bins { .. } => {}
        }
    }
    notes
}

/// Which frames of each file with more than one, from 1. As text: `all`, `3`, `2 to 9` or
/// `1 to 500 by 10`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(try_from = "String", into = "String")]
pub struct Frames {
    first: usize,
    /// `None`: to the end of the file.
    last: Option<usize>,
    step: usize,
}

impl Frames {
    pub const ALL: Self = Self {
        first: 1,
        last: None,
        step: 1,
    };

    fn of(self, count: usize) -> impl Iterator<Item = usize> {
        let last = self.last.map_or(count, |last| last.min(count));
        (self.first..=last).step_by(self.step)
    }
}

impl FromStr for Frames {
    type Err = String;

    fn from_str(text: &str) -> Result<Self, String> {
        let words: Vec<&str> = text.split_whitespace().collect();
        let number = |word: &str| word.parse::<usize>().ok().filter(|number| *number > 0);
        let read = match words[..] {
            ["all"] => Some((1, None, 1)),
            [one] => number(one).map(|one| (one, Some(one), 1)),
            [first, "to", last] => number(first)
                .zip(number(last))
                .map(|(first, last)| (first, Some(last), 1)),
            [first, "to", last, "by", step] => (number(first).zip(number(last)).zip(number(step)))
                .map(|((first, last), step)| (first, Some(last), step)),
            _ => None,
        };
        let read = read.filter(|(first, last, _)| last.is_none_or(|last| *first <= last));
        let (first, last, step) = read.ok_or_else(|| {
            format!("\"{text}\" is no choice of frames: write all, 3, 2 to 9 or 1 to 500 by 10")
        })?;
        Ok(Self { first, last, step })
    }
}

impl TryFrom<String> for Frames {
    type Error = String;

    fn try_from(text: String) -> Result<Self, String> {
        text.parse()
    }
}

impl From<Frames> for String {
    fn from(frames: Frames) -> Self {
        frames.to_string()
    }
}

impl Display for Frames {
    fn fmt(&self, f: &mut Formatter<'_>) -> std::fmt::Result {
        match (self.last, self.step) {
            (None, _) => write!(f, "all"),
            (Some(last), 1) if last == self.first => write!(f, "{last}"),
            (Some(last), 1) => write!(f, "{} to {last}", self.first),
            (Some(last), step) => write!(f, "{} to {last} by {step}", self.first),
        }
    }
}

/// One pattern of a sequence.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Item {
    pub path: PathBuf,
    /// Only of a file with more than one.
    pub frame: Option<usize>,
}

impl Item {
    /// Without the folder.
    #[must_use]
    pub fn short(&self) -> String {
        let name = self.path.file_name().unwrap_or(self.path.as_os_str());
        let name = Path::new(name).to_owned();
        let frame = self.frame;
        Self { path: name, frame }.to_string()
    }
}

impl Display for Item {
    fn fmt(&self, f: &mut Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}", self.path.display())?;
        self.frame
            .map_or(Ok(()), |frame| write!(f, " frame {frame}"))
    }
}

/// A file that cannot be read stays one item, which then fails by itself.
pub(crate) fn items(files: &[PathBuf], frames: Option<Frames>) -> Vec<Item> {
    let frames = frames.unwrap_or(Frames::ALL);
    let of = |path: &PathBuf| match crate::io::frames(path) {
        Ok(count) if count > 1 => frames.of(count).map(Some).collect(),
        _ => vec![None],
    };
    let of = |path: &PathBuf| {
        let own = of(path).into_iter();
        own.map(|frame| Item {
            path: path.clone(),
            frame,
        })
        .collect::<Vec<_>>()
    };
    files.iter().flat_map(of).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn frames_are_chosen_in_words() {
        let chosen = |text: &str| -> Vec<usize> { text.parse::<Frames>().unwrap().of(7).collect() };
        assert_eq!(chosen("all"), [1, 2, 3, 4, 5, 6, 7]);
        assert_eq!(chosen("3"), [3]);
        assert_eq!(chosen("6 to 9"), [6, 7]);
        assert_eq!(chosen("1 to 500 by 3"), [1, 4, 7]);
        assert_eq!(chosen("8 to 9"), [0; 0]);
        for text in ["all", "3", "2 to 9", "1 to 500 by 10"] {
            assert_eq!(text.parse::<Frames>().unwrap().to_string(), text);
        }
        for text in ["", "0", "3 to 2", "1 to 5 by 0", "1-5", "x"] {
            assert!(text.parse::<Frames>().is_err(), "{text:?}");
        }
    }
}
