//! A background through points by a cubic spline, as the program draws it when the points are not
//! in order. By calculations with the program.

/// The natural spline whose equations are set up through the points as they are written, however
/// they are ordered.
pub struct Spline<'a> {
    at: &'a [f64],
    /// Second derivative at every point, by the height of each: `bends[height][point]`.
    bends: Vec<Vec<f64>>,
}

/// Straight lines between knots.
pub struct Corners {
    pub at: Vec<f64>,
    /// Height of every knot, by the height of each point: `shares[height][knot]`.
    pub shares: Vec<Vec<f64>>,
}

/// Distance of the straight lines from the curve, in parts of the largest height.
const CLOSE: f64 = 1.0e-3;
const STEP: f64 = 1.0e-9;
/// Lines between two points, beyond any curve that a background has.
const MOST_PARTS: f64 = 1.0e4;

impl<'a> Spline<'a> {
    /// Nothing where the equations have no solution, as with two points at one place.
    pub fn new(at: &'a [f64]) -> Option<Self> {
        let unit = |height| (0..at.len()).map(move |i| f64::from(u8::from(i == height)));
        let bends: Vec<Vec<f64>> = (0..at.len())
            .map(|height| bends(at, &unit(height).collect::<Vec<_>>()))
            .collect();
        let is_solved = bends.iter().flatten().all(|bend| bend.is_finite());
        is_solved.then_some(Self { at, bends })
    }

    /// The point whose curve to the next one is drawn at `x`, found by halving.
    fn before(&self, x: f64) -> usize {
        let (mut low, mut high) = (0, self.at.len() - 1);
        while high - low > 1 {
            let middle = usize::midpoint(low, high);
            if self.at[middle] > x {
                high = middle;
            } else {
                low = middle;
            }
        }
        low
    }

    /// Share of every height, and of its second derivative, on the curve from point `i`.
    fn shares(&self, i: usize, x: f64) -> Vec<[f64; 2]> {
        let step = self.at[i + 1] - self.at[i];
        let b = (x - self.at[i]) / step;
        let a = 1.0 - b;
        let cubic = |v: f64| (v * v * v - v) * step * step / 6.0;
        let share = |(height, bend): (usize, &Vec<f64>)| {
            let own = |point: usize| f64::from(u8::from(point == height));
            [
                a * own(i) + b * own(i + 1) + cubic(a) * bend[i] + cubic(b) * bend[i + 1],
                a * bend[i] + b * bend[i + 1],
            ]
        };
        self.bends.iter().enumerate().map(share).collect()
    }

    pub fn height(&self, heights: &[f64], x: f64) -> f64 {
        let shares = self.shares(self.before(x), x);
        shares.iter().zip(heights).map(|(s, y)| s[0] * y).sum()
    }

    /// The curve over `range`, level before the first written point. Nothing where it swings too
    /// far between two points to be drawn.
    pub fn corners(&self, heights: &[f64], range: [f64; 2]) -> Option<Corners> {
        let [low, high] = range;
        let first = self.at[0];
        let mut ends: Vec<f64> = (self.at.iter().copied())
            .filter(|x| *x > low && *x < high)
            .chain([low, high])
            .collect();
        ends.sort_by(f64::total_cmp);
        ends.dedup();
        let of = |shares: &[[f64; 2]], which: usize| -> f64 {
            shares.iter().zip(heights).map(|(s, y)| s[which] * y).sum()
        };
        let largest = heights.iter().fold(0.0, |m: f64, y| m.max(y.abs()));
        let mut corners = Corners {
            at: Vec::new(),
            shares: vec![Vec::new(); heights.len()],
        };
        for piece in ends.windows(2) {
            let (from, to) = (piece[0], piece[1]);
            let i = self.before(f64::midpoint(from, to));
            let is_level = to <= first;
            let shares = |x: f64| -> Vec<f64> {
                if is_level {
                    return (0..heights.len())
                        .map(|k| f64::from(u8::from(k == 0)))
                        .collect();
                }
                self.shares(i, x).iter().map(|s| s[0]).collect()
            };
            // The second derivative is largest at an end, and a chord is off by an eighth of it.
            let bend = [from, to].map(|x| of(&self.shares(i, x), 1).abs());
            let sag = bend[0].max(bend[1]) * (to - from).powi(2) / 8.0;
            let parts = if is_level || largest == 0.0 {
                1.0
            } else {
                (sag / (CLOSE * largest)).sqrt().ceil().max(1.0)
            };
            if parts > MOST_PARTS {
                return None;
            }
            let parts = parts as usize;
            for part in 0..=parts {
                let x = from + (to - from) * part as f64 / parts as f64;
                let now = shares(x);
                if part == 0
                    && let Some(last) = corners.at.last_mut()
                {
                    let is_same = (corners.shares.iter().zip(&now))
                        .all(|(row, now)| (row[row.len() - 1] - now).abs() < STEP);
                    if is_same {
                        continue;
                    }
                    *last -= STEP * x.abs();
                }
                corners.at.push(x);
                for (row, now) in corners.shares.iter_mut().zip(now) {
                    row.push(now);
                }
            }
        }
        Some(corners)
    }
}

/// Second derivatives of the natural spline through the points in the order given.
fn bends(x: &[f64], y: &[f64]) -> Vec<f64> {
    let last = x.len() - 1;
    let mut upper = vec![0.0; x.len()];
    let mut bends = vec![0.0; x.len()];
    for i in 1..last {
        let (before, after) = (x[i] - x[i - 1], x[i + 1] - x[i]);
        let turn = (y[i + 1] - y[i]) / after - (y[i] - y[i - 1]) / before;
        let pivot = 2.0 * (before + after) - before * upper[i - 1];
        upper[i] = after / pivot;
        bends[i] = (6.0 * turn - before * bends[i - 1]) / pivot;
    }
    for i in (1..last).rev() {
        bends[i] -= upper[i] * bends[i + 1];
    }
    bends
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn points_as_they_are_written_give_the_equations() {
        let at = [60.0, 20.0, 100.0];
        let y = [100.0, 50.0, 130.0];
        // h₁ = −40 and h₂ = 80 give the only bend, 2(h₁ + h₂)M = 6(80/80 − 50/40), at 20°.
        let bend = 6.0 * (80.0 / 80.0 - 50.0 / 40.0) / 80.0;
        let expected = |x: f64| {
            let b = (x - 20.0) / 80.0;
            let a = 1.0 - b;
            a * y[1] + b * y[2] + (a * a * a - a) * 6400.0 / 6.0 * bend
        };
        let corners = Spline::new(&at)
            .unwrap()
            .corners(&y, [20.0, 100.0])
            .unwrap();
        assert!(corners.at.windows(2).all(|w| w[0] < w[1]));
        let height = |k: usize| -> f64 { (0..3).map(|i| corners.shares[i][k] * y[i]).sum() };
        let first = corners.at.iter().position(|x| *x == 60.0).unwrap();
        for k in 0..first {
            assert_eq!(height(k), 100.0);
        }
        assert!(corners.at.len() > first + 3);
        for k in first..corners.at.len() {
            let x = corners.at[k];
            assert!((height(k) - expected(x)).abs() < 1.0e-9);
            if k > first {
                let middle = f64::midpoint(corners.at[k - 1], x);
                let chord = f64::midpoint(height(k - 1), height(k));
                assert!((chord - expected(middle)).abs() < CLOSE * 130.0);
            }
        }
    }
}
