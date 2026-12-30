//! Smoothed counts, to look at and to find peaks in. No fit takes them for data.

use std::borrow::Cow;
use std::ops::Range;

use serde::{Deserialize, Serialize};

use crate::index::{IndexError, refuse};

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Filter {
    /// The parabola fitted to the points around each one (Savitzky & Golay, Anal. Chem. 36 (1964)
    /// 1627).
    Polynomial,
    /// The Fourier transform cut off by half a period of a cosine.
    Fourier,
}

impl Filter {
    pub const ALL: [Self; 2] = [Self::Polynomial, Self::Fourier];

    pub fn name(self) -> &'static str {
        match self {
            Self::Polynomial => "polynomial",
            Self::Fourier => "fourier",
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Smoothing {
    pub by: Filter,
    /// How many points a parabola goes through, or the shortest period that is left, in points.
    pub points: usize,
}

/// Where the kernel of the Fourier filter has fallen to a thousandth, in periods.
const REACH: usize = 3;

impl Smoothing {
    pub fn check(&self) -> Result<(), IndexError> {
        match self.by {
            Filter::Polynomial
                if !(5..=501).contains(&self.points) || self.points.is_multiple_of(2) =>
            {
                refuse("a parabola is fitted to an odd number of points, from 5 to 501")
            }
            Filter::Fourier if !(3..=501).contains(&self.points) => {
                refuse("the shortest period left is from 3 to 501 points")
            }
            _ => Ok(()),
        }
    }

    /// The weights of a point and of those after it, which are those of the points before it, with
    /// no more than `room` points on a side.
    fn weights(&self, room: usize) -> Vec<f64> {
        let mut weights: Vec<f64> = match self.by {
            Filter::Polynomial => {
                let half = (self.points / 2).min(room);
                let m = half as f64;
                let weight = |j: usize| 3.0 * m * (m + 1.0) - 1.0 - 5.0 * (j as f64).powi(2);
                (0..=half).map(weight).collect()
            }
            Filter::Fourier => {
                let weight = |j: usize| {
                    let t = 2.0 * j as f64 / self.points as f64;
                    let angle = std::f64::consts::PI * t;
                    match t {
                        0.0 => 1.0,
                        1.0 => 0.5,
                        _ => angle.sin() / (angle * (1.0 - t * t)),
                    }
                };
                (0..=(REACH * self.points).min(room)).map(weight).collect()
            }
        };
        let sum = weights[0] + 2.0 * weights[1..].iter().sum::<f64>();
        weights.iter_mut().for_each(|w| *w /= sum);
        weights
    }

    /// The smoothed counts at rising places. Nothing is carried over a gap.
    pub fn curve(&self, places: &[f64], counts: &[f64]) -> Result<Vec<f64>, IndexError> {
        self.sums(places, counts, |weight| weight)
    }

    /// The uncertainties of the smoothed counts, from those of independent counts.
    pub fn errors(&self, places: &[f64], sigma: &[f64]) -> Result<Vec<f64>, IndexError> {
        let squares: Vec<f64> = sigma.iter().map(|own| own * own).collect();
        let sums = self.sums(places, &squares, |weight| weight * weight)?;
        Ok(sums.into_iter().map(f64::sqrt).collect())
    }

    fn sums(
        &self,
        places: &[f64],
        counts: &[f64],
        by: impl Fn(f64) -> f64,
    ) -> Result<Vec<f64>, IndexError> {
        self.check()?;
        if places.len() != counts.len() {
            return refuse("there are not as many counts as places");
        }
        let kernel = Kernel::new(*self);
        let value = |(i, run): (usize, &Range<usize>)| {
            let weights = kernel.at(i, run);
            let pairs = weights.iter().enumerate().skip(1);
            let pairs = pairs.map(|(j, w)| by(*w) * (counts[i - j] + counts[i + j]));
            by(weights[0]) * counts[i] + pairs.sum::<f64>()
        };
        let runs = runs(places);
        let points = runs
            .iter()
            .flat_map(|run| run.clone().map(move |i| (i, run)));
        Ok(points.map(value).collect())
    }
}

pub(crate) struct Kernel {
    by: Smoothing,
    whole: Vec<f64>,
}

impl Kernel {
    pub fn new(by: Smoothing) -> Self {
        let whole = by.weights(usize::MAX);
        Self { by, whole }
    }

    /// The weights of a point and of those after it, as of those before it. Near the end of a run
    /// as many are taken on both sides as there are on the shorter one.
    pub fn at(&self, i: usize, run: &Range<usize>) -> Cow<'_, [f64]> {
        let room = (i - run.start).min(run.end - 1 - i);
        match room + 1 < self.whole.len() {
            true => self.by.weights(room).into(),
            false => (&*self.whole).into(),
        }
    }
}

/// Runs of points without a gap.
pub fn runs(x: &[f64]) -> Vec<Range<usize>> {
    let mut runs = Vec::new();
    let mut first = 0;
    for i in 1..x.len() {
        let before = if i >= 2 + first {
            x[i - 1] - x[i - 2]
        } else {
            x[i] - x[i - 1]
        };
        if x[i] - x[i - 1] > 3.0 * before {
            runs.push(first..i);
            first = i;
        }
    }
    runs.push(first..x.len());
    runs
}
