use hrpd_engine::AreaSquares;

use crate::{Observed, ProfilePoint, SearchError, input};

/// Below this part of its own element a pivot is rounding: the pattern says nothing of the
/// reflection that those before it do not say.
const ROUNDED: f64 = 1.0e-10;

/// What the calculated values c should be, up to a scale k ≥ 0 unless that is given: the misfit is
/// |o − k Lᵀc|² + `floor`, over what it is without a structure.
pub struct Target {
    /// By column of L, from the diagonal on.
    factor: Vec<Vec<f64>>,
    observed: Vec<f64>,
    floor: f64,
    scale: Option<f64>,
    size: f64,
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
        }
    }

    /// The misfit with this scale in place of the best one.
    pub fn scaled(self, scale: f64) -> Self {
        Self {
            scale: Some(scale / self.size),
            ..self
        }
    }

    pub fn count(&self) -> usize {
        self.observed.len()
    }

    /// Leaves o − k Lᵀc in the place of the calculated values.
    fn deviations(&self, calculated: &mut [f64]) {
        let (mut both, mut square) = (0.0, 0.0);
        for (j, (column, o)) in self.factor.iter().zip(&self.observed).enumerate() {
            let below = column.iter().zip(&calculated[j..]);
            let c: f64 = below.map(|(l, c)| l * c).sum();
            calculated[j] = c;
            both += o * c;
            square += c * c;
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

    /// Of the calculated values, whose place it uses.
    pub fn misfit(&self, calculated: &mut [f64]) -> f64 {
        self.deviations(calculated);
        self.floor + calculated.iter().map(|v| v * v).sum::<f64>()
    }

    /// The same as squares to add up.
    pub fn residuals(&self, calculated: &mut [f64]) -> Vec<f64> {
        self.deviations(calculated);
        let own = calculated.iter().copied();
        own.chain((self.floor > 0.0).then(|| self.floor.sqrt()))
            .collect()
    }
}
