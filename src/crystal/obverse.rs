//! Obverse and reverse reflections of a rhombohedral lattice on hexagonal axes.

use std::collections::BTreeMap;
use std::fmt::Write as _;

use serde::Serialize;

use crate::crystal::lattice::Matrix;

type Hkl = [i32; 3];
type Turn = [[i32; 3]; 3];

/// By the obverse setting's −h + k + l = 3n and the reverse one's h − k + l = 3n.
#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize)]
pub struct Kind {
    pub count: usize,
    /// Above 3σ.
    pub seen: usize,
    pub over_sigma: f64,
}

/// A second domain by one of the two laws, which differ in the Laue class -3 only.
#[derive(Clone, Copy, Debug, PartialEq, Serialize)]
pub struct Second {
    /// Turns h k l into the indices of the second domain.
    pub matrix: Matrix,
    /// Of the domain in the reverse setting, and its esd.
    pub reverse_share: [f64; 2],
    /// Pairs of reflections that are the same one in either domain.
    pub pairs: usize,
    /// Of the pairs with this share: near 1 for a law that holds.
    pub chi2: f64,
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Rhombohedral {
    pub obverse_only: Kind,
    pub reverse_only: Kind,
    pub both: Kind,
    pub neither: Kind,
    pub domains: Vec<Second>,
}

const ABOUT_C: Turn = [[-1, 0, 0], [0, -1, 0], [0, 0, 1]];
const ACROSS_C: Turn = [[0, -1, 0], [-1, 0, 0], [0, 0, -1]];
const SEEN: f64 = 3.0;
/// The share of the reflections that a lattice forbids and may be seen all the same.
const STRAY: f64 = 0.1;

fn is_hexagonal(metric: &Matrix) -> bool {
    let [a, b, c] = [0, 1, 2].map(|i| metric[i][i]);
    let near = |v: f64, to: f64, size: f64| (v - to).abs() <= 1.0e-3 * size;
    near(a, b, a)
        && near(metric[0][1], -0.5 * a, a)
        && near(metric[0][2], 0.0, (a * c).sqrt())
        && near(metric[1][2], 0.0, (b * c).sqrt())
}

/// The same for all six equivalents in the Laue class -3.
fn first([h, k, l]: Hkl) -> Hkl {
    let i = -h - k;
    let turned = [[h, k, l], [k, i, l], [i, h, l]];
    let all = turned.into_iter().flat_map(|q| [q, q.map(|v| -v)]);
    all.max().unwrap_or([h, k, l])
}

fn second(matrix: Turn, merged: &BTreeMap<Hkl, [f64; 2]>) -> Option<Second> {
    let pairs = merged.iter().filter(|(hkl, _)| kind(**hkl) == 0);
    let pairs = pairs.filter_map(|(hkl, own)| {
        let other = matrix.map(|row| (0..3).map(|i| row[i] * hkl[i]).sum());
        Some([*own, *merged.get(&first(other))?])
    });
    let pairs: Vec<[[f64; 2]; 2]> = pairs.collect();
    let sum = |of: &dyn Fn(&[[f64; 2]; 2]) -> f64| pairs.iter().map(of).sum::<f64>();
    let mut share = (sum(&|p| p[1][0]) / sum(&|p| p[0][0] + p[1][0])).clamp(0.0, 1.0);
    if pairs.len() < 2 || !share.is_finite() {
        return None;
    }
    let variance =
        |x: f64, p: &[[f64; 2]; 2]| (x * p[0][1]).powi(2) + ((1.0 - x) * p[1][1]).powi(2);
    let mut size = 0.0;
    for _ in 0..30 {
        let near = share.clamp(0.0, 1.0);
        // The squares of the errors add to products of one measurement with itself.
        let square =
            |p: &[[f64; 2]; 2]| (p[0][0] + p[1][0]).powi(2) - p[0][1].powi(2) - p[1][1].powi(2);
        size = sum(&|p| square(p) / variance(near, p));
        let product = |p: &[[f64; 2]; 2]| (p[0][0] + p[1][0]) * p[1][0] - p[1][1].powi(2);
        share = sum(&|p| product(p) / variance(near, p)) / size;
    }
    let off = |p: &[[f64; 2]; 2]| share * p[0][0] - (1.0 - share) * p[1][0];
    (size > 0.0).then(|| Second {
        matrix: matrix.map(|row| row.map(f64::from)),
        reverse_share: [share, size.sqrt().recip()],
        pairs: pairs.len(),
        chi2: sum(&|p| off(p).powi(2) / variance(share, p)) / (pairs.len() - 1) as f64,
    })
}

/// 0 for obverse alone, 1 for reverse alone, 2 for both and 3 for neither.
fn kind([h, k, l]: Hkl) -> usize {
    match ((k - h + l) % 3 == 0, (h - k + l) % 3 == 0) {
        (true, false) => 0,
        (false, true) => 1,
        (true, true) => 2,
        (false, false) => 3,
    }
}

/// Nothing where the axes are not hexagonal or the lattice is no rhombohedral one, twinned or
/// not.
pub fn rhombohedral(metric: &Matrix, seen: &[(Hkl, [f64; 2])]) -> Option<Rhombohedral> {
    if !is_hexagonal(metric) {
        return None;
    }
    let mut kinds = [Kind::default(); 4];
    let mut sums: BTreeMap<Hkl, [f64; 2]> = BTreeMap::new();
    for (hkl, [value, sigma]) in seen {
        let own = &mut kinds[kind(*hkl)];
        own.count += 1;
        own.seen += usize::from(value / sigma > SEEN);
        own.over_sigma += value / sigma;
        let weight = sigma.powi(-2);
        let sum = sums.entry(first(*hkl)).or_default();
        *sum = [sum[0] + weight * value, sum[1] + weight];
    }
    for own in &mut kinds {
        own.over_sigma /= own.count.max(1) as f64;
    }
    let [obverse_only, reverse_only, both, neither] = kinds;
    let strays = |all: &Kind| all.seen as f64 <= STRAY * all.count as f64;
    if neither.count == 0 || !strays(&neither) || strays(&obverse_only) && strays(&reverse_only) {
        return None;
    }
    let mean = |[sum, weight]: [f64; 2]| [sum / weight, weight.sqrt().recip()];
    let merged = sums.into_iter().map(|(hkl, sum)| (hkl, mean(sum)));
    let merged = merged.collect();
    let domains = [ABOUT_C, ACROSS_C].into_iter();
    Some(Rhombohedral {
        obverse_only,
        reverse_only,
        both,
        neither,
        domains: domains.filter_map(|law| second(law, &merged)).collect(),
    })
}

impl Rhombohedral {
    pub(crate) fn write(&self, text: &mut String) -> std::fmt::Result {
        writeln!(
            text,
            "\nrhombohedral on hexagonal axes  measured  >3σ    I/σ"
        )?;
        for (name, own) in [
            ("obverse alone, -h+k+l = 3n", &self.obverse_only),
            ("reverse alone, h-k+l = 3n", &self.reverse_only),
            ("both", &self.both),
            ("neither", &self.neither),
        ] {
            writeln!(
                text,
                "{name:<30}  {:8}  {:3}  {:5.1}",
                own.count, own.seen, own.over_sigma
            )?;
        }
        for own in &self.domains {
            let rows = own.matrix.map(|row| row.map(|v| format!("{v}")).join(" "));
            let [share, esd] = own.reverse_share;
            writeln!(
                text,
                "twin {}: reverse {share:.3} ± {esd:.3}, χ² {:.2} of {} pairs",
                rows.join("; "),
                own.chi2,
                own.pairs
            )?;
        }
        Ok(())
    }
}
