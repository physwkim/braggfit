use std::collections::BTreeMap;
use std::sync::{Mutex, PoisonError};

/// Abramowitz & Stegun (1964), 8.5.3 and 8.5.4: P₀, P₁, … at t, `count` of them, each with its
/// derivative.
pub(crate) fn polynomials(t: f64, count: usize) -> Vec<(f64, f64)> {
    let mut list = vec![(1.0, 0.0), (t, 1.0)];
    for n in 2..count {
        let [(before, slope_before), (last, _)] = [list[n - 2], list[n - 1]];
        let n = n as f64;
        list.push((
            ((2.0 * n - 1.0) * t * last - (n - 1.0) * before) / n,
            slope_before + (2.0 * n - 1.0) * last,
        ));
    }
    list.truncate(count);
    list
}

/// Points in (−1, 1) and their weights.
type Rule = Vec<(f64, f64)>;

/// Abramowitz & Stegun (1964), 25.4.29.
pub(crate) fn gauss(count: usize) -> &'static Rule {
    // Few different numbers are ever asked for, some of them for every reflection.
    static RULES: Mutex<BTreeMap<usize, &'static Rule>> = Mutex::new(BTreeMap::new());
    let mut rules = RULES.lock().unwrap_or_else(PoisonError::into_inner);
    rules.entry(count).or_insert_with(|| {
        let nodes = (0..count).map(|i| {
            let mut t = -(std::f64::consts::PI * (i as f64 + 0.75) / (count as f64 + 0.5)).cos();
            let mut slope = 1.0;
            for _ in 0..10 {
                let (value, by_t) = polynomials(t, count + 1)[count];
                slope = by_t;
                t -= value / slope;
            }
            (t, 2.0 / ((1.0 - t * t) * slope * slope))
        });
        Box::leak(Box::new(nodes.collect()))
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn polynomials_are_orthogonal_under_the_rule() {
        for m in 0..7 {
            for n in 0..7 {
                let products = gauss(8).iter().map(|(t, weight)| {
                    let list = polynomials(*t, 7);
                    weight * list[m].0 * list[n].0
                });
                let expected = if m == n {
                    2.0 / (2 * n + 1) as f64
                } else {
                    0.0
                };
                assert!((products.sum::<f64>() - expected).abs() < 1.0e-14);
            }
        }
        let t = 0.3;
        let list = polynomials(t, 5);
        let fourth = (35.0 * t.powi(4) - 30.0 * t * t + 3.0) / 8.0;
        assert!((list[4].0 - fourth).abs() < 1.0e-15);
        assert!((list[4].1 - (140.0 * t.powi(3) - 60.0 * t) / 8.0).abs() < 1.0e-14);
    }
}
