//! Which intensities of an extracted phase a fit takes from the data, and how it divides those of
//! reflections that overlap.

use phasesmith_crystallography::SpaceGroup;
use serde::{Deserialize, Serialize};

use crate::engine::{EngineError, Phase, unsupported};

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
    /// Any of the equivalents of each; the reflections that are not here are held. Empty for all.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub listed: Vec<[f64; 3]>,
    /// These are held wherever they are. What is held without being here has no intensity.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub held: Vec<Held>,
    /// What the partition of the data starts from, in any one unit: reflections at the same place
    /// keep the ratio of their areas here. Those that are not here start from the mean of these.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub start: Vec<Held>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub overlap: Option<Overlap>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Part {
    /// The reflections of the space group.
    Main,
    /// The others: of a propagation vector, of a wave, and those that only moments give.
    Satellites,
    /// Those that a magnetic group gives, also where one of the space group is.
    Magnetic,
}

/// An intensity that a fit leaves as it is.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Held {
    /// Any of the equivalents; not whole for a satellite.
    pub hkl: [f64; 3],
    /// [`crate::engine::Extracted::area`], of all equivalents together.
    pub area: f64,
}

/// Neighbours of one phase nearer than `within` × FWHM have about the same |F|²: that is a
/// restraint on their difference (Pawley, J. Appl. Cryst. 14 (1981) 357, restrains overlapped
/// intensities so).
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(try_from = "Written", into = "Written")]
pub struct Overlap {
    pub within: f64,
    pub tie: Tie,
}

/// How strong the restraint is.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Tie {
    /// The σ of the difference over the mean of the two. By chance alone it is √2 without a centre
    /// of symmetry (Wilson, Acta Cryst. 2 (1949) 318).
    Spread(f64),
    /// Of (1 − D/(`within` × FWHM))² √(K₁K₂) for every two at a distance D, neighbours or not, where K is the curvature of
    /// χ² by the |F|² of each: the closer they are, the stiffer, and the same for data of any
    /// scale and precision. The FWHM is that without what the phase adds to it (size, strain and
    /// widths of its own) but with the widths of single reflections, and over times of flight with
    /// ln 2 (1/rise + 1/fall) of the pulse. The Pawley program of FullProf has `Restraint_Weight` so.
    Weight(f64),
}

/// With one of the two.
#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct Written {
    within: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    spread: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    weight: Option<f64>,
}

impl TryFrom<Written> for Overlap {
    type Error = &'static str;

    fn try_from(written: Written) -> Result<Self, Self::Error> {
        let tie = match (written.spread, written.weight) {
            (Some(spread), None) => Tie::Spread(spread),
            (None, Some(weight)) => Tie::Weight(weight),
            _ => return Err("overlap needs either `spread` or `weight` beside `within`"),
        };
        Ok(Self {
            within: written.within,
            tie,
        })
    }
}

impl From<Overlap> for Written {
    fn from(Overlap { within, tie }: Overlap) -> Self {
        let (spread, weight) = match tie {
            Tie::Spread(spread) => (Some(spread), None),
            Tie::Weight(weight) => (None, Some(weight)),
        };
        Self {
            within,
            spread,
            weight,
        }
    }
}

impl Extraction {
    /// Whether every intensity comes from the data alone.
    #[must_use]
    pub fn is_whole(&self) -> bool {
        *self == Self::default()
    }

    pub(crate) fn check(&self, phase: &Phase) -> Result<(), EngineError> {
        let name = &phase.name;
        let refuse = |reason: String| Err(unsupported(format!("{name}: extraction: {reason}")));
        let magnetic = phase.magnetic.as_ref();
        match self.only {
            Some(Part::Main) if magnetic.is_some_and(|own| !own.nuclear) => {
                return refuse("the phase has no main reflections without `nuclear`".into());
            }
            Some(Part::Satellites) if magnetic.is_none() && phase.modulated.is_none() => {
                return refuse("the phase has no satellites, as it has no wave".into());
            }
            Some(Part::Magnetic) if magnetic.is_none() => {
                return refuse(
                    "only a phase with a magnetic group or a propagation vector tells magnetic \
                     reflections apart; those of a modulated one are `satellites`"
                        .into(),
                );
            }
            _ => {}
        }
        if let Some([low, high]) = self.region
            && !(low.is_finite() && high.is_finite() && low < high)
        {
            return refuse(format!("no region goes from {low} to {high}"));
        }
        if let Some(Overlap { within, tie }) = self.overlap
            && let Tie::Spread(value) | Tie::Weight(value) = tie
            && !([within, value].iter()).all(|v| v.is_finite() && *v > 0.0)
        {
            return refuse(format!("overlap needs {within} and {value} above zero"));
        }
        for hkl in &self.listed {
            if hkl.iter().any(|v| !v.is_finite()) || *hkl == [0.0; 3] {
                let [h, k, l] = hkl;
                return refuse(format!("{h} {k} {l} is no reflection"));
            }
        }
        for Held { hkl, area } in self.held.iter().chain(&self.start) {
            let [h, k, l] = hkl;
            if !(area.is_finite() && *area >= 0.0) || hkl.iter().any(|v| !v.is_finite()) {
                return refuse(format!("{h} {k} {l} cannot have the intensity {area}"));
            }
        }
        if !self.start.is_empty() && self.start.iter().all(|own| own.area == 0.0) {
            return refuse("every starting area is zero".into());
        }
        Ok(())
    }
}

/// Difference of the indices of one reflection, written with few digits.
const SAME_INDEX: f64 = 2.0e-3;

/// One of each pair of opposite ones at least.
pub(crate) fn equivalents(group: &SpaceGroup, hkl: [f64; 3]) -> Vec<[f64; 3]> {
    let turned = |r: &[[i32; 3]; 3]| {
        std::array::from_fn(|j| (0..3).map(|i| hkl[i] * f64::from(r[i][j])).sum())
    };
    group.rotations().iter().map(turned).collect()
}

/// Whether `hkl` is one of [`equivalents`] or opposite to one.
pub(crate) fn is_same(images: &[[f64; 3]], hkl: [f64; 3]) -> bool {
    images.iter().any(|image| {
        let both = || hkl.iter().zip(image);
        both().all(|(a, b)| (a - b).abs() < SAME_INDEX)
            || both().all(|(a, b)| (a + b).abs() < SAME_INDEX)
    })
}

/// The first `N` numbers of each line; what follows on a line is ignored, and so are lines that
/// start with # or !.
fn read_numbers<const N: usize>(text: &str, wanted: &str) -> Result<Vec<[f64; N]>, EngineError> {
    let lines = text.lines().enumerate().filter(|(_, line)| {
        let line = line.trim();
        !line.is_empty() && !line.starts_with(['#', '!'])
    });
    let read = lines.map(|(i, line)| {
        let numbers = (line.split(|c: char| c == ',' || c.is_whitespace()))
            .filter(|field| !field.is_empty())
            .map_while(|field| field.parse::<f64>().ok());
        let numbers: Vec<f64> = numbers.take(N).collect();
        let line = |_| unsupported(format!("line {} is not {wanted}: {line}", i + 1));
        numbers.try_into().map_err(line)
    });
    read.collect()
}

/// Reads h, k, l and the area on each line; what follows on a line is ignored, and so are lines
/// that start with # or !.
pub fn read_held(text: &str) -> Result<Vec<Held>, EngineError> {
    let read = read_numbers(text, "h k l and a value")?.into_iter();
    let read = read.map(|[h, k, l, area]| Held {
        hkl: [h, k, l],
        area,
    });
    Ok(read.collect())
}

/// Reads h, k and l on each line, as [`read_held`] does.
pub fn read_indices(text: &str) -> Result<Vec<[f64; 3]>, EngineError> {
    read_numbers(text, "h k l")
}
