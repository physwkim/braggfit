//! Where the model is evaluated for each point, and the mean over a point's bin.

use std::collections::BTreeMap;
use std::sync::{Mutex, PoisonError};

use phasesmith_core::{Accumulation, SupportJacobian};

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

/// Nodes on (-1, 1) in ascending order and weights that sum to 1.
pub(crate) fn gauss_legendre(n: usize) -> &'static (Vec<f64>, Vec<f64>) {
    // Few different numbers are ever asked for, some of them thousands of times in a refinement.
    static RULES: Mutex<BTreeMap<usize, &'static (Vec<f64>, Vec<f64>)>> =
        Mutex::new(BTreeMap::new());
    let mut rules = RULES.lock().unwrap_or_else(PoisonError::into_inner);
    let rule = rules
        .entry(n)
        .or_insert_with(|| Box::leak(Box::new(new_gauss_legendre(n))));
    rule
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
        self.mean_from(0, 1, &values).1
    }

    /// The same for `stride` interleaved quantities from node `first` on; also returns the first
    /// point. Nodes outside `values` count as zero.
    fn mean_from(&self, first: usize, stride: usize, values: &[f64]) -> (usize, Vec<f64>) {
        let owner = &self.owner[first..first + values.len() / stride];
        let (Some(&(start, _)), Some(&(last, _))) = (owner.first(), owner.last()) else {
            return (0, Vec::new());
        };
        let mut means = vec![0.0; (last + 1 - start) * stride];
        for (&(point, weight), value) in owner.iter().zip(values.chunks_exact(stride)) {
            let mean = &mut means[(point - start) * stride..];
            for (m, v) in mean.iter_mut().zip(value) {
                *m += weight * v;
            }
        }
        (start, means)
    }

    /// The peak profiles and all their derivatives.
    pub fn mean_profile(&self, mut fine: Accumulation) -> Accumulation {
        if self.one_each() {
            return fine;
        }
        fine.y = self.mean(fine.y);
        fine.sample_count = self.points;
        if let Some(global) = &mut fine.derivatives.global {
            global.values = global
                .values
                .chunks_exact(self.x.len())
                .flat_map(|row| self.mean_from(0, 1, row).1)
                .collect();
            global.sample_count = self.points;
        }
        let local = &fine.derivatives.local;
        let stride = local.parameter_count;
        let mut means = SupportJacobian {
            starts: Vec::with_capacity(local.starts.len()),
            offsets: vec![0],
            values: Vec::with_capacity(stride * local.starts.len() * self.points),
            parameter_count: stride,
        };
        for (peak, &first) in local.starts.iter().enumerate() {
            let active = stride * local.offsets[peak]..stride * local.offsets[peak + 1];
            let (start, values) = self.mean_from(first, stride, &local.values[active]);
            means.starts.push(start);
            means.values.extend(values);
            means.offsets.push(means.values.len() / stride);
        }
        fine.derivatives.local = means;
        fine
    }
}
