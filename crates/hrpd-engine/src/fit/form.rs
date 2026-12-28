//! The matrix of a quadratic form, with its factor for as long as it is not changed.

use std::cell::OnceCell;
use std::ops::{Deref, DerefMut};

use super::{RIDGE, cholesky, lines, solve};

#[derive(Clone)]
pub(super) struct Form {
    /// By rows.
    entries: Vec<f64>,
    /// With `RIDGE` on the diagonal; `None` where a pivot vanishes even so. Private, and gone with
    /// every change, so that it is of `entries` and made once for all that ask.
    factor: OnceCell<Option<Vec<f64>>>,
}

impl From<Vec<f64>> for Form {
    fn from(entries: Vec<f64>) -> Self {
        Self {
            entries,
            factor: OnceCell::new(),
        }
    }
}

impl Deref for Form {
    type Target = [f64];

    fn deref(&self) -> &[f64] {
        &self.entries
    }
}

impl DerefMut for Form {
    fn deref_mut(&mut self) -> &mut [f64] {
        self.factor.take();
        &mut self.entries
    }
}

impl Form {
    /// Curvature along unknown `a` with the others at their minimum for each of its values. Others
    /// that nothing tells apart, as the intensities of two reflections in one place, have a minimum
    /// all the same: hence the ridge for every one.
    pub fn left(&self, a: usize) -> f64 {
        let n = self.entries.len().isqrt();
        let factor = self.factor.get_or_init(|| {
            let mut matrix = self.entries.clone();
            (0..n).for_each(|i| matrix[i * n + i] += RIDGE);
            cholesky(matrix, n).ok()
        });
        let mut unit = vec![0.0; n];
        unit[a] = 1.0;
        let answer = |factor: &Vec<f64>| solve(&lines(factor, n), &unit)[a];
        factor.as_ref().map_or(RIDGE, |factor| 1.0 / answer(factor))
    }
}
