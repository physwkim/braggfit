//! Pseudo-Voigt functions spread along the arc of axial divergence: Finger, Cox & Jephcoat, J. Appl.
//! Cryst. 27 (1994) 892.

use std::f64::consts::{LN_2, PI};
use std::sync::OnceLock;

use crate::sampling::gauss_legendre;

/// Beyond this many FWHM a Gaussian is below 10⁻⁴³ of its height. It is left out there because
/// `exp` is many times slower where its result underflows.
const GAUSSIAN_REACH: f64 = 6.0;
const FEW: usize = 8;
const MANY: usize = 48;
/// Few nodes do for an arc shorter than this many FWHM.
const SHORT: f64 = 0.2;
/// They also do for the Lorentzian tail at this many lengths of the arc from it, unless S + H is
/// above this share of |tan 2θ|, where the density of the arc grows without limit.
const DISTANT: f64 = 8.0;
const STEEP: f64 = 0.3;
const LANES: usize = 4;

/// Value, and slopes by position, S/L, H/L, FWHM and η.
pub(crate) type Row = [f64; 6];

/// Where a peak appears along the arc, and the share of its area there. Slopes are by position, S/L
/// and H/L.
struct Nodes {
    at: Vec<f64>,
    share: Vec<f64>,
    share_by: [Vec<f64>; 3],
    /// share × slope of `at`
    moved_by: [Vec<f64>; 3],
}

pub(crate) struct Axial {
    nodes: Nodes,
    /// For points at least `clear` from `ends`.
    few: Option<Nodes>,
    ends: [f64; 2],
    clear: f64,
    fwhm: f64,
    eta: f64,
}

/// Nodes on (0, 1) with weights that sum to 1.
fn rule(n: usize) -> &'static (Vec<f64>, Vec<f64>) {
    static RULES: [OnceLock<(Vec<f64>, Vec<f64>)>; 2] = [OnceLock::new(), OnceLock::new()];
    RULES[usize::from(n == MANY)].get_or_init(|| {
        let (nodes, weights) = gauss_legendre(n);
        (nodes.iter().map(|t| 0.5 * (1.0 + t)).collect(), weights)
    })
}

impl Nodes {
    /// eqs. (4), (6) and (7) over the height z on the detector: the density W(z)/(z cos 2φ) times
    /// d2φ/dz, which is W/((1 + z²) sin 2φ). W is 2·min(S, H) up to |S − H| and falls to 0 at S + H.
    fn new(position: f64, [s, h]: [f64; 2], n: usize) -> Self {
        let (sin, cos) = position.to_radians().sin_cos();
        let (major, minor) = (s.max(h), s.min(h));
        let flat = major - minor;
        let (nodes, weights) = rule(n);
        // Height and weight, each with its slopes by the larger and the smaller of S and H.
        let mut parts: Vec<[[f64; 3]; 2]> = Vec::with_capacity(2 * n);
        for (&t, &w) in nodes.iter().zip(weights) {
            if flat > 0.0 {
                parts.push([[flat * t, t, -t], [flat * w, w, -w]]);
            }
            let w = 2.0 * w * (1.0 - t);
            parts.push([
                [flat + 2.0 * minor * t, 1.0, 2.0 * t - 1.0],
                [minor * w, 0.0, w],
            ]);
        }
        let mut at = Vec::with_capacity(parts.len());
        let mut share = Vec::with_capacity(parts.len());
        let mut share_by: [Vec<f64>; 3] = Default::default();
        let mut moved_by: [Vec<f64>; 3] = Default::default();
        for [[z, z_major, z_minor], [w, w_major, w_minor]] in parts {
            let square = 1.0 + z * z;
            let cosine = cos * square.sqrt();
            let sine = ((1.0 - cosine) * (1.0 + cosine)).sqrt();
            let density = 1.0 / (square * sine);
            // Radians along the arc by z, and by the position in radians.
            let by_z = -cos * z / (square.sqrt() * sine);
            let by_position = sin * square.sqrt() / sine;
            let cotangent = cosine / sine;
            let density_by_z = density * (-2.0 * z / square - cotangent * by_z);
            let density_by_position = -(density * cotangent * by_position).to_radians();
            // Where S = H the slope is that of the mean of both sides.
            let by_s_and_h = |major: f64, minor: f64| match (s - h).partial_cmp(&0.0) {
                Some(std::cmp::Ordering::Greater) => [major, minor],
                Some(std::cmp::Ordering::Less) => [minor, major],
                _ => [0.5 * (major + minor); 2],
            };
            at.push(cosine.acos().to_degrees());
            share.push(w * density);
            let [by_s, by_h] = by_s_and_h(
                w_major * density + w * density_by_z * z_major,
                w_minor * density + w * density_by_z * z_minor,
            );
            let [z_s, z_h] = by_s_and_h(z_major, z_minor);
            let slopes = [w * density_by_position, by_s, by_h];
            let moves = [
                by_position,
                (by_z * z_s).to_degrees(),
                (by_z * z_h).to_degrees(),
            ];
            for i in 0..3 {
                share_by[i].push(slopes[i]);
                moved_by[i].push(moves[i]);
            }
        }
        let area: f64 = share.iter().sum();
        share.iter_mut().for_each(|share| *share /= area);
        for by in &mut share_by {
            let total: f64 = by.iter().sum();
            for (by, share) in by.iter_mut().zip(&share) {
                *by = (*by - share * total) / area;
            }
        }
        for by in &mut moved_by {
            by.iter_mut().zip(&share).for_each(|(by, w)| *by *= w);
        }
        Self {
            at,
            share,
            share_by,
            moved_by,
        }
    }

    fn single(position: f64) -> Self {
        Self {
            at: vec![position],
            share: vec![1.0],
            share_by: std::array::from_fn(|_| vec![0.0]),
            moved_by: [vec![1.0], vec![0.0], vec![0.0]],
        }
    }

    fn len(&self) -> usize {
        self.at.len()
    }
}

impl Axial {
    /// `end` is where the arc of a peak at `position` ends; S/L and H/L are `heights`.
    pub fn new(position: f64, end: f64, heights: [f64; 2], fwhm: f64, eta: f64) -> Self {
        let span = (end - position).abs();
        let total = heights[0] + heights[1];
        let long = span > SHORT * fwhm;
        let (nodes, few) = if total == 0.0 {
            (Nodes::single(position), None)
        } else if long {
            let smooth = total < STEEP * position.to_radians().tan().abs();
            (
                Nodes::new(position, heights, MANY),
                smooth.then(|| Nodes::new(position, heights, FEW)),
            )
        } else {
            (Nodes::new(position, heights, FEW), None)
        };
        Self {
            nodes,
            few,
            ends: [position.min(end), position.max(end)],
            clear: (DISTANT * span).max(GAUSSIAN_REACH * fwhm),
            fwhm,
            eta,
        }
    }

    pub fn at(&self, x: &[f64]) -> Vec<Row> {
        let mut rows = Vec::with_capacity(x.len());
        for chunk in x.chunks(LANES) {
            let lanes = std::array::from_fn(|i| chunk[i.min(chunk.len() - 1)]);
            let least = |x: &f64| (self.ends[0] - x).max(x - self.ends[1]);
            let distance = lanes.iter().map(least).fold(f64::INFINITY, f64::min);
            let nodes = (self.few.as_ref())
                .filter(|_| distance > self.clear)
                .unwrap_or(&self.nodes);
            let mut sums = self.lorentzian(nodes, &lanes);
            if distance < GAUSSIAN_REACH * self.fwhm {
                for (sums, x) in sums.iter_mut().zip(&lanes) {
                    self.add_gaussian(*x, sums);
                }
            }
            rows.extend_from_slice(&sums[..chunk.len()]);
        }
        rows
    }

    fn lorentzian(&self, nodes: &Nodes, x: &[f64; LANES]) -> [Row; LANES] {
        let inverse = 1.0 / self.fwhm;
        let height = 2.0 * inverse / PI;
        let n = nodes.len();
        let (at, share) = (&nodes.at[..n], &nodes.share[..n]);
        let share_by = nodes.share_by.each_ref().map(|by| &by[..n]);
        let moved_by = nodes.moved_by.each_ref().map(|by| &by[..n]);
        let mut value = [0.0; LANES];
        let mut by = [[0.0; LANES]; 3];
        let mut squares = [0.0; LANES];
        for k in 0..n {
            for lane in 0..LANES {
                let u = 2.0 * (x[lane] - at[k]) * inverse;
                let fall = 1.0 / (1.0 + u * u);
                let slope = -4.0 * inverse * u * fall * fall;
                value[lane] += share[k] * fall;
                squares[lane] += share[k] * fall * fall;
                for i in 0..3 {
                    by[i][lane] += share_by[i][k] * fall - moved_by[i][k] * slope;
                }
            }
        }
        std::array::from_fn(|lane| {
            let part = self.eta * height;
            [
                part * value[lane],
                part * by[0][lane],
                part * by[1][lane],
                part * by[2][lane],
                // u²/(1 + u²) = 1 − 1/(1 + u²)
                part * inverse * (value[lane] - 2.0 * squares[lane]),
                height * value[lane],
            ]
        })
    }

    fn add_gaussian(&self, x: f64, sums: &mut Row) {
        let nodes = &self.nodes;
        let inverse = 1.0 / self.fwhm;
        let height = 2.0 * (LN_2 / PI).sqrt() * inverse;
        let (mut value, mut by, mut by_fwhm) = (0.0, [0.0; 3], 0.0);
        for k in 0..nodes.len() {
            let u = (x - nodes.at[k]) * inverse;
            if u.abs() >= GAUSSIAN_REACH {
                continue;
            }
            let g = height * (-4.0 * LN_2 * u * u).exp();
            let slope = -8.0 * LN_2 * u * inverse * g;
            value += nodes.share[k] * g;
            by_fwhm += nodes.share[k] * g * inverse * (8.0 * LN_2 * u * u - 1.0);
            for (i, by) in by.iter_mut().enumerate() {
                *by += nodes.share_by[i][k] * g - nodes.moved_by[i][k] * slope;
            }
        }
        let part = 1.0 - self.eta;
        for (sum, add) in sums.iter_mut().zip([value, by[0], by[1], by[2], by_fwhm]) {
            *sum += part * add;
        }
        sums[5] -= value;
    }
}

#[cfg(test)]
mod tests {
    use phasesmith_core::fcj::{FcjGeometry, FcjProfile};
    use phasesmith_core::{TchShape, TchWidths};

    use super::*;

    /// Tolerances set before the first run: 10⁻¹² of the largest, and 10⁻⁸ of the value itself in
    /// the tails.
    #[test]
    fn it_is_the_profile_that_phasesmith_sums_in_full() {
        let widths = TchWidths {
            gaussian_fwhm: 0.02,
            lorentzian_fwhm: 0.008,
        };
        let shape = TchShape::from_component_fwhm(widths).unwrap();
        for position in [4.0, 12.0, 60.0, 89.0, 91.0, 150.0] {
            for heights in [
                [0.0, 0.0],
                [0.02, 0.02],
                [0.013, 0.009],
                [0.009, 0.013],
                [0.01, 0.0],
                [0.001, 0.0012],
            ] {
                let geometry = FcjGeometry {
                    sample_over_radius: heights[0],
                    detector_over_radius: heights[1],
                };
                let full = FcjProfile::new(position, widths, geometry).unwrap();
                let end = (position.to_radians().cos() * 1.0f64.hypot(heights[0] + heights[1]))
                    .acos()
                    .to_degrees();
                let x: Vec<f64> = (-4000..4000)
                    .map(|i| f64::from(i) * 0.001)
                    .map(|u| position + if u.abs() < 1.0 { u } else { u.powi(3) })
                    .collect();
                let rows = Axial::new(position, end, heights, shape.total_fwhm, shape.eta).at(&x);
                let expected: Vec<Row> = x
                    .iter()
                    .map(|x| {
                        let p = full.evaluate(*x);
                        [
                            p.value,
                            p.d_position,
                            p.d_sample_over_radius,
                            p.d_detector_over_radius,
                            p.d_gaussian_fwhm,
                            p.d_lorentzian_fwhm,
                        ]
                    })
                    .collect();
                let found = rows.iter().map(|&[v, p, s, h, by_fwhm, by_eta]| {
                    let by = |a: f64, b: f64| by_fwhm * a + by_eta * b;
                    [
                        v,
                        p,
                        s,
                        h,
                        by(
                            shape.d_total_fwhm_d_gaussian_fwhm,
                            shape.d_eta_d_gaussian_fwhm,
                        ),
                        by(
                            shape.d_total_fwhm_d_lorentzian_fwhm,
                            shape.d_eta_d_lorentzian_fwhm,
                        ),
                    ]
                });
                let mut largest: Row = std::array::from_fn(|i| {
                    expected.iter().map(|row| row[i].abs()).fold(0.0, f64::max)
                });
                // The slopes by S and H are what is left of shares × 1/(S + H), and vanish at 90°.
                let rounding = 1.0e-2 * largest[0] / (heights[0] + heights[1]).max(1.0e-3);
                largest[2] = largest[2].max(largest[3]).max(rounding);
                largest[3] = largest[2];
                for ((x, found), expected) in x.iter().zip(found).zip(&expected) {
                    for i in 0..6 {
                        let off = (found[i] - expected[i]).abs();
                        assert!(
                            off <= 1.0e-12 * largest[i],
                            "{position}° {heights:?} {i} at {x}: {} is not {}",
                            found[i],
                            expected[i]
                        );
                    }
                    let off = (found[0] / expected[0] - 1.0).abs();
                    assert!(off < 1.0e-8, "{position}° {heights:?} at {x}: {off:e}");
                }
            }
        }
    }
}
