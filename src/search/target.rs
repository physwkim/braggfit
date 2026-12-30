use crate::engine::AreaSquares;
use serde::{Deserialize, Serialize};

use crate::search::{Observed, ProfilePoint, SearchError, input};

/// Below this part of its own element a pivot is rounding: the pattern says nothing of the
/// reflection that those before it do not say.
const ROUNDED: f64 = 1.0e-10;
/// A ratio is over no less than this part of what is above it.
const LEAST: f64 = 1.0e-6;

/// What a search makes small.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Cost {
    /// Σw(Iₒ − kI_c)² / ΣwIₒ², w = 1/σ², with the scale that makes it least.
    Squares,
    /// Σ|Iₒ − kI_c| / ΣIₒ, whatever the σ, with k = ΣIₒ/ΣI_c.
    Absolute,
}

/// What the calculated values c should be, up to a scale k ≥ 0 unless that is given: the misfit is
/// |o − k Lᵀc|² + `floor`, over what it is without a structure, or as [`Cost::Absolute`] says.
pub struct Target {
    /// By column of L, from the diagonal on.
    factor: Vec<Vec<f64>>,
    observed: Vec<f64>,
    floor: f64,
    scale: Option<f64>,
    size: f64,
    /// Of [`Cost::Absolute`]: what each deviation counts, to 1 in total for `observed`.
    counts: Option<Vec<f64>>,
    /// The calculated values are twice as many: these over those behind them are the ratios
    /// observed.
    ratios: bool,
}

impl Target {
    /// Of values that do not depend on each other.
    pub fn of_sums(list: &[Observed]) -> Self {
        let factor: Vec<Vec<f64>> = list.iter().map(|own| vec![1.0 / own.sigma]).collect();
        let pairs = list.iter().zip(&factor);
        let observed: Vec<f64> = pairs.map(|(own, root)| own.value * root[0]).collect();
        let total = observed.iter().map(|v| v * v).sum();
        Self::over(total, factor, observed, 0.0)
    }

    /// Of ratios, by their absolute deviations.
    pub fn of_ratios(list: &[Observed]) -> Result<Self, SearchError> {
        let own = Self {
            ratios: true,
            scale: None,
            ..Self::of_sums(list)
        };
        own.costing(Cost::Absolute).map(|own| own.scaled(1.0))
    }

    /// Of points that are sums over some of `count` values.
    pub fn of_points(points: &[ProfilePoint], count: usize) -> Result<Self, SearchError> {
        if (points.iter()).any(|own| own.first + own.factors.len() > count) {
            return Err(input("a point has reflections that the list does not have"));
        }
        let mut first: Vec<usize> = (0..count).collect();
        for own in points {
            for place in own.first..own.first + own.factors.len() {
                first[place] = first[place].min(own.first);
            }
        }
        let empty = |(i, first): (usize, &usize)| vec![0.0; i + 1 - first];
        let mut normal: Vec<Vec<f64>> = first.iter().enumerate().map(empty).collect();
        let mut right = vec![0.0; count];
        let mut rest = 0.0;
        for own in points {
            let weight = own.sigma.powi(-2);
            rest += weight * own.value * own.value;
            for (i, by) in own.factors.iter().enumerate() {
                let row = own.first + i;
                right[row] += weight * by * own.value;
                for (j, other) in own.factors[..=i].iter().enumerate() {
                    normal[row][own.first + j - first[row]] += weight * by * other;
                }
            }
        }
        Self::of_profile(&AreaSquares {
            reflections: Vec::new(),
            normal,
            right,
            rest,
        })
    }

    /// Of the areas of a phase in a pattern. L Lᵀ is the normal matrix, and L o the right side.
    pub fn of_profile(squares: &AreaSquares) -> Result<Self, SearchError> {
        let (normal, right) = (&squares.normal, &squares.right);
        let count = normal.len();
        let numbers = normal.iter().flatten().chain(right).chain([&squares.rest]);
        if !numbers.copied().all(f64::is_finite) || squares.rest <= 0.0 {
            return Err(input(
                "the pattern has nothing above the background and the other phases",
            ));
        }
        let mut rows: Vec<Vec<f64>> = Vec::with_capacity(count);
        let mut observed: Vec<f64> = Vec::with_capacity(count);
        for (i, own) in normal.iter().enumerate() {
            let first = i + 1 - own.len();
            let mut row = own.clone();
            for j in first..i {
                let other = &rows[j];
                let start = first.max(j + 1 - other.len());
                let (a, b) = (
                    &row[start - first..j - first],
                    &other[start + other.len() - 1 - j..],
                );
                let sum: f64 = a.iter().zip(b).map(|(a, b)| a * b).sum();
                let pivot = other[other.len() - 1];
                row[j - first] = match pivot > 0.0 {
                    true => (row[j - first] - sum) / pivot,
                    false => 0.0,
                };
            }
            let before = &row[..i - first];
            let square = own[i - first] - before.iter().map(|v| v * v).sum::<f64>();
            let side = right[i]
                - before
                    .iter()
                    .zip(&observed[first..])
                    .map(|(a, b)| a * b)
                    .sum::<f64>();
            let pivot = match square > ROUNDED * own[i - first] {
                true => square.sqrt(),
                false => 0.0,
            };
            observed.push(if pivot > 0.0 { side / pivot } else { 0.0 });
            row[i - first] = pivot;
            rows.push(row);
        }
        let mut factor: Vec<Vec<f64>> = vec![Vec::new(); count];
        for (i, row) in rows.iter().enumerate() {
            let first = i + 1 - row.len();
            for (j, v) in (first..).zip(row) {
                factor[j].resize(i - j, 0.0);
                factor[j].push(*v);
            }
        }
        let explained: f64 = observed.iter().map(|v| v * v).sum();
        let floor = (squares.rest - explained).max(0.0);
        Ok(Self::over(squares.rest, factor, observed, floor))
    }

    fn over(total: f64, factor: Vec<Vec<f64>>, observed: Vec<f64>, floor: f64) -> Self {
        let size = total.sqrt();
        Self {
            factor,
            observed: observed.into_iter().map(|v| v / size).collect(),
            floor: floor / total,
            scale: None,
            size,
            counts: None,
            ratios: false,
        }
    }

    /// The misfit with this scale in place of the best one.
    pub fn scaled(self, scale: f64) -> Self {
        Self {
            scale: Some(scale / self.size),
            ..self
        }
    }

    pub fn costing(mut self, cost: Cost) -> Result<Self, SearchError> {
        self.counts = match cost {
            Cost::Squares => None,
            Cost::Absolute => {
                if self.floor > 0.0 || self.factor.iter().any(|own| own.len() != 1) {
                    return Err(input(
                        "the points of a profile are compared by squares: absolute deviations are \
                         of intensities that stand alone",
                    ));
                }
                let counts = self.factor.iter().map(|own| 1.0 / own[0]);
                let counts: Vec<f64> = counts.collect();
                let pairs = counts.iter().zip(&self.observed);
                let total: f64 = pairs.map(|(count, o)| (count * o).abs()).sum();
                Some(counts.into_iter().map(|count| count / total).collect())
            }
        };
        Ok(self)
    }

    pub fn observed(&self) -> usize {
        self.observed.len()
    }

    /// How many values are to be calculated.
    pub fn count(&self) -> usize {
        self.observed.len() * if self.ratios { 2 } else { 1 }
    }

    /// Leaves o − k Lᵀc in the place of the calculated values.
    fn deviations(&self, calculated: &mut [f64]) {
        if self.ratios {
            let (above, below) = calculated.split_at_mut(self.observed.len());
            for (above, below) in above.iter_mut().zip(below) {
                let least = LEAST * *above;
                *above /= below.max(least).max(f64::MIN_POSITIVE);
            }
        }
        let counts = |j: usize| self.counts.as_ref().map(|counts| counts[j]);
        let (mut both, mut square) = (0.0, 0.0);
        for (j, (column, o)) in self.factor.iter().zip(&self.observed).enumerate() {
            let below = column.iter().zip(&calculated[j..]);
            let c: f64 = below.map(|(l, c)| l * c).sum();
            calculated[j] = c;
            let [o, c] = match counts(j) {
                None => [o * c, c * c],
                Some(count) => [o * count, c * count],
            };
            both += o;
            square += c;
        }
        let scale = match (self.scale, square > 0.0) {
            (Some(scale), _) => scale,
            (None, true) => (both / square).max(0.0),
            (None, false) => 0.0,
        };
        for (c, o) in calculated.iter_mut().zip(&self.observed) {
            *c = o - scale * *c;
        }
    }

    /// What [`Self::deviations`] leaves.
    fn own<'a>(&self, calculated: &'a [f64]) -> &'a [f64] {
        &calculated[..self.observed.len()]
    }

    /// Of the calculated values, whose place it uses.
    pub fn misfit(&self, calculated: &mut [f64]) -> f64 {
        self.deviations(calculated);
        match &self.counts {
            None => self.floor + self.own(calculated).iter().map(|v| v * v).sum::<f64>(),
            Some(counts) => {
                let own = self.own(calculated).iter().zip(counts);
                own.map(|(v, count)| v.abs() * count).sum()
            }
        }
    }

    /// The same as squares to add up.
    pub fn residuals(&self, calculated: &mut [f64]) -> Vec<f64> {
        self.deviations(calculated);
        if let Some(counts) = &self.counts {
            let own = self.own(calculated).iter().zip(counts);
            return own
                .map(|(v, count)| v.signum() * (v.abs() * count).sqrt())
                .collect();
        }
        let own = self.own(calculated).iter().copied();
        own.chain((self.floor > 0.0).then(|| self.floor.sqrt()))
            .collect()
    }
}
