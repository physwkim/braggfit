//! Where the model is evaluated for each point, and the mean over a point's bin.

use std::collections::BTreeMap;
use std::ops::Range;
use std::sync::{Mutex, PoisonError};

use crate::EngineError;
use crate::TimeOfFlight;
use crate::model::{Sampling, Setup};

/// Largest quadrature error of a bin mean, as a fraction of the peak height.
const ACCURACY: f64 = 2.0e-5;
/// Bins this many times wider than the narrowest peak hold almost all of it in one point.
const WIDEST: f64 = 3.0;
/// Rounding of 2θ in data files, as a fraction of the bin.
const OVERLAP: f64 = 1.0e-3;

/// What a data point is the mean over.
#[derive(Clone, Copy, Debug)]
pub(crate) enum Bins {
    Point,
    Width(f64),
    /// As a fraction of the abscissa.
    Relative(f64),
}

impl Bins {
    pub fn of(setup: &Setup) -> Self {
        let relative = TimeOfFlight::of(setup).and_then(|bank| bank.relative_bins);
        match (setup.sampling, relative) {
            (_, Some(part)) => Self::Relative(part),
            (Sampling::Bins { width }, None) => Self::Width(width),
            (Sampling::Point, None) => Self::Point,
        }
    }

    fn at(self, x: f64) -> Option<f64> {
        match self {
            Self::Point => None,
            Self::Width(width) => Some(width),
            Self::Relative(part) => Some(part * x),
        }
    }
}

/// Gauss-Legendre nodes needed per bin for peaks of at least `fwhm`.
///
/// Both pseudo-Voigt components are analytic up to the Lorentzian's poles at ±i FWHM/2, so the
/// error falls as ρ^(-2n), with ρ the Bernstein ellipse through the poles: Trefethen, SIAM Rev.
/// 50 (2008) 67, Theorem 4.5. The factor 1.5 is the largest found numerically for either one.
pub(crate) fn count(bins: Bins, x: f64, fwhm: f64) -> Result<usize, EngineError> {
    let Some(width) = bins.at(x) else {
        return Ok(1);
    };
    if width > WIDEST * fwhm {
        return Err(EngineError::Unsupported(format!(
            "the narrowest peak (FWHM {fwhm:.5}, at {x:.3}) is below a third of the bin width \
             {width:.5}"
        )));
    }
    let ratio = fwhm / width;
    let rho = ratio + ratio.hypot(1.0);
    Ok(((1.5 / ACCURACY).ln() / (2.0 * rho.ln())).ceil().max(1.0) as usize)
}

/// Nodes and weights.
type Rule = (Vec<f64>, Vec<f64>);

/// Nodes on (-1, 1) in ascending order and weights that sum to 1.
pub(crate) fn gauss_legendre(n: usize) -> &'static Rule {
    // Few different numbers are ever asked for, some of them thousands of times in a refinement.
    static RULES: Mutex<BTreeMap<usize, &'static Rule>> = Mutex::new(BTreeMap::new());
    let mut rules = RULES.lock().unwrap_or_else(PoisonError::into_inner);
    rules
        .entry(n)
        .or_insert_with(|| Box::leak(Box::new(new_gauss_legendre(n))))
}

fn new_gauss_legendre(n: usize) -> (Vec<f64>, Vec<f64>) {
    let nodes = (0..n).map(|i| {
        let mut x = -(std::f64::consts::PI * (i as f64 + 0.75) / (n as f64 + 0.5)).cos();
        let mut slope = 1.0;
        for _ in 0..10 {
            let (mut previous, mut p) = (1.0, x);
            for k in 2..=n {
                let k = k as f64;
                (previous, p) = (p, ((2.0 * k - 1.0) * x * p - (k - 1.0) * previous) / k);
            }
            slope = n as f64 * (x * p - previous) / (x * x - 1.0);
            x -= p / slope;
        }
        (x, 1.0 / ((1.0 - x * x) * slope * slope))
    });
    nodes.unzip()
}

/// Distance from a line beyond which one node is enough: there the midpoint error of its
/// Lorentzian tail, FWHM² width² / (16 distance⁴) of the height, is below [`ACCURACY`] and the
/// Gaussian part is gone.
pub(crate) fn reach(bins: Bins, x: f64, fwhm: f64) -> f64 {
    match bins.at(x) {
        None => 0.0,
        Some(width) => {
            let tail = (fwhm * width).sqrt() / (16.0 * ACCURACY).powf(0.25);
            tail.max(2.0 * fwhm)
        }
    }
}

#[derive(Default)]
pub(crate) struct Nodes {
    /// 2θ of every node, ascending.
    pub x: Vec<f64>,
    /// Lower and upper end of the data, bins included.
    pub range: [f64; 2],
    /// Point each node belongs to, and its weight in that point's mean.
    owner: Vec<(usize, f64)>,
    points: usize,
}

impl Nodes {
    /// `count` nodes for the points marked in `dense`, one for the others.
    pub fn new(
        two_theta: &[f64],
        bins: Bins,
        count: usize,
        dense: &[bool],
    ) -> Result<Self, EngineError> {
        let points = two_theta.len();
        let ends = [two_theta[0], two_theta[points - 1]];
        let widths: Option<Vec<f64>> = two_theta.iter().map(|&x| bins.at(x)).collect();
        let Some(widths) = widths else {
            return Ok(Self {
                x: two_theta.to_vec(),
                range: ends,
                owner: (0..points).map(|i| (i, 1.0)).collect(),
                points,
            });
        };
        for (pair, width) in two_theta.windows(2).zip(widths.windows(2)) {
            let (step, width) = (pair[1] - pair[0], 0.5 * (width[0] + width[1]));
            if !(width > 0.0 && width <= step * (1.0 + OVERLAP)) {
                return Err(EngineError::Unsupported(format!(
                    "a bin width of {width} does not fit points {step:.6} apart at {}",
                    pair[0]
                )));
            }
        }
        let (one, several) = (gauss_legendre(1), gauss_legendre(count));
        let (mut x, mut owner) = (Vec::new(), Vec::new());
        for (i, center) in two_theta.iter().enumerate() {
            let (nodes, weights) = if dense[i] { several } else { one };
            x.extend(nodes.iter().map(|node| center + 0.5 * widths[i] * node));
            owner.extend(weights.iter().map(|&weight| (i, weight)));
        }
        Ok(Self {
            x,
            range: [
                ends[0] - 0.5 * widths[0],
                ends[1] + 0.5 * widths[points - 1],
            ],
            owner,
            points,
        })
    }

    fn one_each(&self) -> bool {
        self.x.len() == self.points
    }

    /// The bin means of one quantity given at every node.
    pub fn mean(&self, values: Vec<f64>) -> Vec<f64> {
        if self.one_each() {
            return values;
        }
        self.mean_from(0, &values)
    }

    /// All nodes in runs that hold all those of their points, each of no more than `count` unless
    /// one point has more.
    pub fn blocks(&self, count: usize) -> Vec<Range<usize>> {
        let mut blocks: Vec<Range<usize>> = Vec::new();
        for point in self.owner.chunk_by(|a, b| a.0 == b.0) {
            match blocks.last_mut() {
                Some(last) if last.len() + point.len() <= count => last.end += point.len(),
                last => {
                    let start = last.map_or(0, |last| last.end);
                    blocks.push(start..start + point.len());
                }
            }
        }
        blocks
    }

    /// The point that the node belongs to; with the number of nodes, that of points.
    pub fn point(&self, node: usize) -> usize {
        self.owner.get(node).map_or(self.points, |own| own.0)
    }

    /// The same for the nodes from `first` on, from the point of that one. Nodes outside `values`
    /// count as zero.
    pub fn mean_from(&self, first: usize, values: &[f64]) -> Vec<f64> {
        if self.one_each() {
            return values.to_vec();
        }
        let owner = &self.owner[first..first + values.len()];
        let (Some(&(start, _)), Some(&(last, _))) = (owner.first(), owner.last()) else {
            return Vec::new();
        };
        let mut means = vec![0.0; last + 1 - start];
        for (&(point, weight), value) in owner.iter().zip(values) {
            means[point - start] += weight * value;
        }
        means
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The means of the blocks one after another are those of the whole, where a point has fewer
    /// nodes than a block, as many and more.
    #[test]
    fn a_block_holds_all_nodes_of_its_points() {
        let x: Vec<f64> = (0..40).map(|i| 10.0 + 0.1 * f64::from(i)).collect();
        let dense: Vec<bool> = (0..40).map(|i| i % 7 < 3).collect();
        let nodes = Nodes::new(&x, Bins::Width(0.1), 5, &dense).unwrap();
        let values: Vec<f64> = nodes.x.iter().map(|x| x.sin()).collect();
        for count in [1, 4, 5, 6, 16, values.len()] {
            let blocks = nodes.blocks(count);
            assert!(blocks.iter().all(|own| own.len() <= count.max(5)));
            let means = blocks.iter();
            let means = means.map(|own| nodes.mean_from(own.start, &values[own.clone()]));
            assert_eq!(
                means.collect::<Vec<_>>().concat(),
                nodes.mean(values.clone())
            );
        }
    }
}
