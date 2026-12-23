//! Which intensities of an extracted phase a fit takes from the data, and how it divides those of
//! reflections that overlap.

use serde::{Deserialize, Serialize};

use crate::{EngineError, unsupported};

/// Of a phase whose intensities are extracted; without effect on another. The default takes every
/// intensity from the data alone.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Extraction {
    /// On the axis of the pattern: the reflections whose reference line is there before the fit
    /// are extracted, and the others held.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub region: Option<[f64; 2]>,
    /// The others are held.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub only: Option<Part>,
    /// These are held wherever they are. What is held without being here has no intensity.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub held: Vec<Held>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub overlap: Option<Overlap>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Part {
    /// The reflections of the space group.
    Main,
    /// Those of a propagation vector or a wave; magnetic ones all are.
    Satellites,
}

/// An intensity that a fit leaves as it is.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Held {
    /// Any of the equivalents; not whole for a satellite.
    pub hkl: [f64; 3],
    /// [`crate::Extracted::area`], of all equivalents together.
    pub area: f64,
}

/// Neighbours of one phase nearer than `within` × FWHM have about the same |F|²: that is a
/// restraint on their difference whose σ is `spread` × their mean (Pawley, J. Appl. Cryst. 14
/// (1981) 357, restrains overlapped intensities so). By chance alone the spread is √2 without a
/// centre of symmetry (Wilson, Acta Cryst. 2 (1949) 318).
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Overlap {
    pub within: f64,
    pub spread: f64,
}

impl Extraction {
    /// Whether every intensity comes from the data alone.
    #[must_use]
    pub fn is_whole(&self) -> bool {
        *self == Self::default()
    }

    pub(crate) fn check(&self, phase: &str) -> Result<(), EngineError> {
        let refuse = |reason: String| Err(unsupported(format!("{phase}: extraction: {reason}")));
        if let Some([low, high]) = self.region
            && !(low.is_finite() && high.is_finite() && low < high)
        {
            return refuse(format!("no region goes from {low} to {high}"));
        }
        if let Some(Overlap { within, spread }) = self.overlap
            && !([within, spread].iter()).all(|v| v.is_finite() && *v > 0.0)
        {
            return refuse(format!("overlap needs {within} and {spread} above zero"));
        }
        for Held { hkl, area } in &self.held {
            let [h, k, l] = hkl;
            if !(area.is_finite() && *area >= 0.0) || hkl.iter().any(|v| !v.is_finite()) {
                return refuse(format!("{h} {k} {l} cannot have the intensity {area}"));
            }
        }
        Ok(())
    }
}

/// Reads h, k, l and the area on each line; what follows on a line is ignored, and so are lines
/// that start with # or !.
pub fn read_held(text: &str) -> Result<Vec<Held>, EngineError> {
    let lines = text.lines().enumerate().filter(|(_, line)| {
        let line = line.trim();
        !line.is_empty() && !line.starts_with(['#', '!'])
    });
    let read = lines.map(|(i, line)| {
        let mut numbers = (line.split(|c: char| c == ',' || c.is_whitespace()))
            .filter(|field| !field.is_empty())
            .map_while(|field| field.parse::<f64>().ok());
        let mut four = || {
            let hkl = [numbers.next()?, numbers.next()?, numbers.next()?];
            let area = numbers.next()?;
            Some(Held { hkl, area })
        };
        let line = || format!("line {} is not h k l area: {line}", i + 1);
        four().ok_or_else(|| unsupported(line()))
    });
    read.collect()
}
