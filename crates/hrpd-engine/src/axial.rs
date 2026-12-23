//! Pseudo-Voigt functions spread along the arc of axial divergence: Finger, Cox & Jephcoat, J. Appl.
//! Cryst. 27 (1994) 892.

use std::f64::consts::{LN_2, PI};
use std::sync::OnceLock;

use fearless_simd::{Level, dispatch, f64x4, prelude::*};

use crate::sampling::gauss_legendre;

/// Beyond this many FWHM a Gaussian is below 10⁻⁴³ of its height. It is left out there because
/// `exp` is many times slower where its result underflows.
const GAUSSIAN_REACH: f64 = 6.0;
const FEW: usize = 8;
const MANY: usize = 48;
const MOST: usize = 96;
/// An arc longer than this many FWHM takes the most.
const LONG: f64 = 4.0;
/// Few nodes do for an arc shorter than this many FWHM.
const SHORT: f64 = 0.2;
/// They also do for the Lorentzian tail at this many lengths of the arc from it.
const DISTANT: f64 = 8.0;
const LANES: usize = 4;

/// Value, and slopes by position, by Bragg angle, S/L, H/L, FWHM and η. That by the angle is at
/// constant position.
pub(crate) type Row = [f64; 7];

/// Where a peak appears along the arc, and the share of its area there. Slopes are by the Bragg
/// angle, S/L and H/L.
struct Nodes {
    at: Vec<f64>,
    share: Vec<f64>,
    share_by: [Vec<f64>; 3],
    /// share × slope of `at` by the Bragg angle at constant position; S/L and H/L move no node.
    moved: Vec<f64>,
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
    static RULES: [OnceLock<(Vec<f64>, Vec<f64>)>; 3] =
        [OnceLock::new(), OnceLock::new(), OnceLock::new()];
    RULES[usize::from(n >= MANY) + usize::from(n >= MOST)].get_or_init(|| {
        let (nodes, weights) = gauss_legendre(n);
        (
            nodes.iter().map(|t| 0.5 * (1.0 + t)).collect(),
            weights.clone(),
        )
    })
}

/// Where the arc of a peak at its Bragg angle `position` ends, eq. (4) at h = S + H, and at 0 or
/// 180° where the slit is as high as the whole cone.
pub(crate) fn end(position: f64, [s, h]: [f64; 2]) -> f64 {
    let cosine = position.to_radians().cos() * 1.0f64.hypot(s + h);
    cosine.clamp(-1.0, 1.0).acos().to_degrees()
}

impl Nodes {
    /// eqs. (4), (6) and (7) over the height z on the detector: the density W(z)/(z cos 2φ) times
    /// d2φ/dz, which is W/((1 + z²) sin 2φ). W is 2·min(S, H) up to |S − H| and falls to 0 at S + H.
    ///
    /// The cone of a peak ends at the height T = |tan 2θ|, where sin 2φ = sin 2θ √(1 − z²/T²) takes
    /// the density to infinity. Even steps of Y = √(1 − z/T) leave it finite.
    fn new(position: f64, [s, h]: [f64; 2], n: usize) -> Self {
        let (sin, cos) = position.to_radians().sin_cos();
        let (major, minor) = (s.max(h), s.min(h));
        let flat = major - minor;
        // 1/T
        let low = cos.abs() / sin;
        let root = |z: f64| (1.0 - low * z).max(0.0).sqrt();
        let (nodes, weights) = rule(n);
        // Height, Y, W/(2·min(S, H)) dz over dY, and slopes of W dz by the larger and the smaller of
        // S and H and by z.
        let mut parts: Vec<[f64; 6]> = Vec::with_capacity(2 * n);
        let ends = [(0.0, flat), (flat, major + minor)];
        for (falls, (from, to)) in [false, true].into_iter().zip(ends) {
            let first = root(from);
            if first == 0.0 || (to == from && !falls) {
                continue;
            }
            let last = root(to);
            let length = match last > 0.0 {
                true => to - from,
                false => 1.0 / low - from,
            };
            // Of the part of the height that is inside the cone.
            let inside = match last > 0.0 {
                true => 1.0,
                false => length / (to - from),
            };
            for (&t, &w) in nodes.iter().zip(weights) {
                let y = first + t * (last - first);
                let along = t * (first + y) / (first + last);
                let z = from + length * along;
                let step = 2.0 * w / (first + last);
                parts.push(match falls {
                    false => [z, y, length * step, 0.0, 0.0, 0.0],
                    true => {
                        let (part, step) = (inside * along, inside * step);
                        let whole = 2.0 * minor * (1.0 - part) * step;
                        [z, y, whole, step, (2.0 * part - 1.0) * step, -step]
                    }
                });
            }
        }
        let mut at = Vec::with_capacity(parts.len());
        let mut share = Vec::with_capacity(parts.len());
        let mut share_by: [Vec<f64>; 3] = Default::default();
        let mut moved = Vec::with_capacity(parts.len());
        for [z, y, w, w_major, w_minor, w_z] in parts {
            let square = 1.0 + z * z;
            let rest = (1.0 + low * z).sqrt();
            let sine = sin * y * rest;
            // Without 1/(Y sin 2θ): Y went into the step, and a constant falls out of the shares.
            let density = 1.0 / (square * rest);
            // The slopes by S and H are at constant z. With the position z moves by z³ cos/sin³,
            // which keeps the end of the cone on itself and stays finite at 90°.
            let pace = z * z * cos / sin.powi(3);
            let by_position = density * (w * 2.0 * pace / square + w_z * z * pace);
            // Where S = H the slope is that of the mean of both sides.
            let [by_s, by_h] = match (s - h).partial_cmp(&0.0) {
                Some(std::cmp::Ordering::Greater) => [w_major, w_minor],
                Some(std::cmp::Ordering::Less) => [w_minor, w_major],
                _ => [0.5 * (w_major + w_minor); 2],
            };
            at.push(sine.atan2(cos * square.sqrt()).to_degrees());
            share.push(w * density);
            let slopes = [by_position.to_radians(), by_s * density, by_h * density];
            for (all, slope) in share_by.iter_mut().zip(slopes) {
                all.push(slope);
            }
            moved.push(y * rest * (1.0 + (z / sin).powi(2)) / square.sqrt());
        }
        let area: f64 = share.iter().sum();
        share.iter_mut().for_each(|share| *share /= area);
        for by in &mut share_by {
            let total: f64 = by.iter().sum();
            for (by, share) in by.iter_mut().zip(&share) {
                *by = (*by - share * total) / area;
            }
        }
        let along = moved.iter_mut().zip(&share);
        along.for_each(|(by, w)| *by = (*by - 1.0) * w);
        Self {
            at,
            share,
            share_by,
            moved,
        }
    }

    fn single(position: f64) -> Self {
        Self {
            at: vec![position],
            share: vec![1.0],
            share_by: std::array::from_fn(|_| vec![0.0]),
            moved: vec![0.0],
        }
    }

    fn len(&self) -> usize {
        self.at.len()
    }
}

impl Axial {
    /// The arc belongs to the Bragg `angle` and ends at `end` there; it is drawn from `position`
    /// on. S/L and H/L are `heights`.
    pub fn new(
        position: f64,
        [angle, end]: [f64; 2],
        heights: [f64; 2],
        fwhm: f64,
        eta: f64,
    ) -> Self {
        let span = (end - angle).abs();
        let shift = position - angle;
        let arc = |n: usize| {
            let mut nodes = Nodes::new(angle, heights, n);
            nodes.at.iter_mut().for_each(|at| *at += shift);
            nodes
        };
        let total = heights[0] + heights[1];
        let long = span > SHORT * fwhm;
        let (nodes, few) = if total == 0.0 {
            (Nodes::single(position), None)
        } else if long {
            let n = if span > LONG * fwhm { MOST } else { MANY };
            (arc(n), Some(arc(FEW)))
        } else {
            (arc(FEW), None)
        };
        Self {
            nodes,
            few,
            ends: [angle.min(end) + shift, angle.max(end) + shift],
            clear: (DISTANT * span).max(GAUSSIAN_REACH * fwhm),
            fwhm,
            eta,
        }
    }

    pub fn at(&self, x: &[f64]) -> Vec<Row> {
        dispatch!(Level::new(), simd => self.at_with(simd, x))
    }

    #[inline(always)]
    fn at_with<S: Simd>(&self, simd: S, x: &[f64]) -> Vec<Row> {
        let mut rows = Vec::with_capacity(x.len());
        for chunk in x.chunks(LANES) {
            let lanes = std::array::from_fn(|i| chunk[i.min(chunk.len() - 1)]);
            let least = |x: &f64| (self.ends[0] - x).max(x - self.ends[1]);
            let distance = lanes.iter().map(least).fold(f64::INFINITY, f64::min);
            let nodes = (self.few.as_ref())
                .filter(|_| distance > self.clear)
                .unwrap_or(&self.nodes);
            let mut sums = self.lorentzian(simd, nodes, &lanes);
            if distance < GAUSSIAN_REACH * self.fwhm {
                for (sums, x) in sums.iter_mut().zip(&lanes) {
                    self.add_gaussian(*x, sums);
                }
            }
            rows.extend_from_slice(&sums[..chunk.len()]);
        }
        rows
    }

    /// Without fused operations, so that every instruction set gives the same bits.
    #[inline(always)]
    fn lorentzian<S: Simd>(&self, simd: S, nodes: &Nodes, x: &[f64; LANES]) -> [Row; LANES] {
        let inverse = 1.0 / self.fwhm;
        let height = 2.0 * inverse / PI;
        let n = nodes.len();
        let (at, share) = (&nodes.at[..n], &nodes.share[..n]);
        let share_by = nodes.share_by.each_ref().map(|by| &by[..n]);
        let moved = &nodes.moved[..n];
        let x = f64x4::from_slice(simd, x);
        let zero = f64x4::splat(simd, 0.0);
        let mut value = zero;
        let mut by_position = zero;
        let mut by = [zero; 3];
        let mut squares = zero;
        for k in 0..n {
            let u = (x - at[k]) * 2.0 * inverse;
            let fall = f64x4::splat(simd, 1.0) / (u * u + 1.0);
            let slope = u * (-4.0 * inverse) * fall * fall;
            let part = fall * share[k];
            value += part;
            squares += part * fall;
            by_position -= slope * share[k];
            for i in 0..3 {
                by[i] += fall * share_by[i][k];
            }
            by[0] -= slope * moved[k];
        }
        let [value, by_position, squares]: [[f64; LANES]; 3] =
            [value, by_position, squares].map(f64x4::into);
        let by: [[f64; LANES]; 3] = by.map(f64x4::into);
        std::array::from_fn(|lane| {
            let part = self.eta * height;
            [
                part * value[lane],
                part * by_position[lane],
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
        let (mut value, mut by_position) = (0.0, 0.0);
        let (mut by, mut by_fwhm) = ([0.0; 3], 0.0);
        for k in 0..nodes.len() {
            let u = (x - nodes.at[k]) * inverse;
            if u.abs() >= GAUSSIAN_REACH {
                continue;
            }
            let g = height * (-4.0 * LN_2 * u * u).exp();
            let slope = -8.0 * LN_2 * u * inverse * g;
            value += nodes.share[k] * g;
            by_position -= nodes.share[k] * slope;
            by_fwhm += nodes.share[k] * g * inverse * (8.0 * LN_2 * u * u - 1.0);
            for (by, share_by) in by.iter_mut().zip(&nodes.share_by) {
                *by += share_by[k] * g;
            }
            by[0] -= nodes.moved[k] * slope;
        }
        let part = 1.0 - self.eta;
        let all = [value, by_position, by[0], by[1], by[2], by_fwhm];
        for (sum, add) in sums.iter_mut().zip(all) {
            *sum += part * add;
        }
        sums[6] -= value;
    }
}

#[cfg(test)]
mod tests {
    use phasesmith_core::fcj::{FcjGeometry, FcjProfile};
    use phasesmith_core::{TchShape, TchWidths};

    #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
    #[test]
    fn every_instruction_set_gives_the_same_bits() {
        let best = Level::new();
        let levels = [
            best.as_sse2().map(Level::Sse2),
            best.as_sse4_2().map(Level::Sse4_2),
            best.as_avx2().map(Level::Avx2),
            best.as_avx512().map(Level::Avx512),
        ];
        let x: Vec<f64> = (0..1999).map(|i| 19.0 + 1.0e-3 * f64::from(i)).collect();
        let heights = [0.02, 0.01];
        let axial = Axial::new(20.1, [20.0, end(20.0, heights)], heights, 0.03, 0.4);
        let bits = |level: Level| -> Vec<[u64; 7]> {
            let rows = dispatch!(level, simd => axial.at_with(simd, &x));
            rows.iter().map(|row| row.map(f64::to_bits)).collect()
        };
        let known = bits(levels[0].unwrap());
        assert!((levels.into_iter().flatten()).all(|level| bits(level) == known));
    }

    use super::*;

    /// Two rules over different variables, for arcs that both integrate to the last digits.
    #[test]
    fn it_is_the_profile_that_phasesmith_sums_in_full() {
        let widths = TchWidths {
            gaussian_fwhm: 0.5,
            lorentzian_fwhm: 0.2,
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
                let end = end(position, heights);
                let x: Vec<f64> = (-4000..4000)
                    .map(|i| f64::from(i) * 0.001)
                    .map(|u| position + if u.abs() < 1.0 { u } else { u.powi(3) })
                    .collect();
                let arc = [position, end];
                let rows = Axial::new(position, arc, heights, shape.total_fwhm, shape.eta).at(&x);
                let expected: Vec<[f64; 6]> = x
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
                let found = rows.iter().map(|&[v, p, angle, s, h, by_fwhm, by_eta]| {
                    let by = |a: f64, b: f64| by_fwhm * a + by_eta * b;
                    [
                        v,
                        p + angle,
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
                let mut largest: [f64; 6] = std::array::from_fn(|i| {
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
                            off <= 1.0e-10 * largest[i],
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

    /// eq. (6) by Simpson's rule in u, z = zmax sin u, on either side of the kink of W: where the
    /// peak appears, and the share of its area there.
    fn arc(position: f64, [s, h]: [f64; 2]) -> Vec<[f64; 2]> {
        const STEPS: i32 = 1000;
        let (sin, cos) = position.to_radians().sin_cos();
        let most = (s + h).min((sin / cos).abs());
        let kink = ((s - h).abs() / most).min(1.0).asin();
        let mut nodes = Vec::new();
        for [from, to] in [[0.0, kink], [kink, 0.5 * PI]] {
            for i in 0..=STEPS {
                let u = from + (to - from) * f64::from(i) / f64::from(STEPS);
                let z = most * u.sin();
                // cos u / sin 2φ keeps its limit at the end of the cone.
                let ratio = match most < s + h {
                    true => 1.0 / sin,
                    false => u.cos() / (sin * sin - (cos * z).powi(2)).sqrt(),
                };
                let simpson = match i {
                    0 | STEPS => 1.0,
                    _ => f64::from(2 + 2 * (i % 2)),
                };
                let height = match s.min(h) {
                    0.0 => 1.0,
                    least => ((s + h - z) / least).min(2.0),
                };
                let cosine = (cos * 1.0f64.hypot(z)).clamp(-1.0, 1.0);
                nodes.push([
                    cosine.acos().to_degrees(),
                    simpson * (to - from) * height * ratio / (1.0 + z * z),
                ]);
            }
        }
        let area: f64 = nodes.iter().map(|node| node[1]).sum();
        nodes.iter_mut().for_each(|node| node[1] /= area);
        nodes
    }

    fn in_full(
        x: &[f64],
        [position, angle]: [f64; 2],
        heights: [f64; 2],
        fwhm: f64,
        eta: f64,
    ) -> Vec<f64> {
        let shift = position - angle;
        let arc = arc(angle, heights);
        let at = |x: &f64| {
            let part = |[at, share]: &[f64; 2]| {
                let t = 2.0 * (x - at - shift) / fwhm;
                let gauss = (LN_2 * PI).sqrt() * (-LN_2 * t * t).exp();
                share * (eta / (1.0 + t * t) + (1.0 - eta) * gauss)
            };
            2.0 / (PI * fwhm) * arc.iter().map(part).sum::<f64>()
        };
        x.iter().map(at).collect()
    }

    /// The largest difference of the value and every slope, over the largest itself, of a peak that
    /// lies off its Bragg angle.
    fn off(angle: f64, heights: [f64; 2], fwhm: f64) -> Row {
        let eta = 0.4;
        let position = angle + 0.25;
        let x: Vec<f64> = (-40..=40)
            .map(|i| position + 0.3 * fwhm * f64::from(i))
            .collect();
        let rows = Axial::new(position, [angle, end(angle, heights)], heights, fwhm, eta).at(&x);
        // That by the angle with the place moving along.
        let rows = rows.into_iter().map(|mut row| {
            row[2] += row[1];
            row
        });
        let rows: Vec<Row> = rows.collect();
        let steps = [0.0, 1.0e-5, 1.0e-5, 1.0e-6, 1.0e-6, 1.0e-5, 1.0e-4];
        let value = in_full(&x, [position, angle], heights, fwhm, eta);
        let highest = value.iter().copied().fold(0.0, f64::max);
        std::array::from_fn(|i| {
            let side = |sign: f64| {
                let d = |of: usize| if i == of { sign * steps[i] } else { 0.0 };
                let heights = [heights[0] + d(3), heights[1] + d(4)];
                in_full(
                    &x,
                    [position + d(1) + d(2), angle + d(2)],
                    heights,
                    fwhm + d(5),
                    eta + d(6),
                )
            };
            let (expected, least) = match i {
                0 => (value.clone(), highest),
                // No slit has less than no height.
                3 | 4 if heights[i - 3] == 0.0 => {
                    let sides = value.iter().zip(side(1.0)).zip(side(2.0));
                    let slope = sides
                        .map(|((at, one), two)| (4.0 * one - 3.0 * at - two) / (2.0 * steps[i]));
                    (slope.collect(), highest / (heights[0] + heights[1]))
                }
                _ => {
                    let both = side(1.0).into_iter().zip(side(-1.0));
                    let slope = both.map(|(up, down)| (up - down) / (2.0 * steps[i]));
                    // A slit that reaches past the cone changes nothing.
                    let least = [3, 4]
                        .contains(&i)
                        .then(|| highest / (heights[0] + heights[1]));
                    (slope.collect(), least.unwrap_or(0.0))
                }
            };
            let largest = expected.iter().fold(least, |a, b| a.max(b.abs()));
            let off = expected
                .iter()
                .zip(&rows)
                .map(|(a, row)| (a - row[i]).abs());
            off.fold(0.0, f64::max) / largest
        })
    }

    /// Tolerance set before the first run: 10⁻⁴ of the largest, for the value and every slope.
    #[test]
    fn the_arc_ends_with_the_cone() {
        let slit = [0.02495f64, 0.03168];
        let border = (slit[0] + slit[1]).atan().to_degrees();
        let flat = (slit[1] - slit[0]).atan().to_degrees();
        let low = [0.3, 0.99 * flat, 1.01 * flat, 1.0, 1.972, 2.8];
        let near = [-0.1, -1.0e-3, -1.0e-9, 1.0e-9, 1.0e-3, 0.1, 1.0].map(|d| border + d);
        for position in low.into_iter().chain(near) {
            for heights in [
                slit,
                [slit[1], slit[0]],
                [0.02; 2],
                [0.05, 0.001],
                [0.05, 0.0],
            ] {
                for position in [position, 180.0 - position] {
                    for fwhm in [0.2, 0.5] {
                        let off = off(position, heights, fwhm);
                        // A difference across the border itself is no slope: there they turn
                        // vertically.
                        let border = (position.min(180.0 - position) - border).abs() < 1.0e-6;
                        let tested = if border { 2 } else { 7 };
                        assert!(
                            off[..tested].iter().all(|off| *off < 1.0e-4),
                            "{position}° {heights:?} {fwhm}: {off:?}"
                        );
                    }
                }
            }
        }
    }

    /// The border of the accuracy that `AXIAL_SPAN` promises; a Lorentzian is the hardest.
    #[test]
    fn an_arc_of_24_fwhm_is_within_a_thousandth_of_the_height() {
        for heights in [[0.02495, 0.03168], [0.05, 0.001], [0.05, 0.0], [0.03, 0.03]] {
            for position in [0.1, 1.0, 2.0, 3.0, 4.0, 10.0, 40.0, 178.0] {
                let end = end(position, heights);
                let fwhm = (end - position).abs() / 24.0;
                let x: Vec<f64> = (-10..=210)
                    .map(|i| position + (end - position) * 0.005 * f64::from(i))
                    .collect();
                let rows = Axial::new(position, [position, end], heights, fwhm, 1.0).at(&x);
                let full = in_full(&x, [position; 2], heights, fwhm, 1.0);
                let highest = full.iter().copied().fold(0.0, f64::max);
                for (full, row) in full.iter().zip(&rows) {
                    let off = (full - row[0]).abs() / highest;
                    assert!(off < 1.0e-3, "{position}° {heights:?}: {off:e}");
                }
            }
        }
    }

    #[test]
    fn few_nodes_do_far_from_the_arc() {
        for heights in [[0.02495, 0.03168], [0.05, 0.0], [0.03, 0.03]] {
            for position in [0.3, 1.972, 3.2, 4.0, 40.0, 178.0] {
                let end = end(position, heights);
                let span = (end - position).abs();
                let x = [-9.0, 9.0, 40.0].map(|far| position + far * span);
                let rows = Axial::new(position, [position, end], heights, span, 1.0).at(&x);
                let full = in_full(&x, [position; 2], heights, span, 1.0);
                for (full, row) in full.iter().zip(&rows) {
                    let off = (row[0] / full - 1.0).abs();
                    assert!(off < 1.0e-8, "{position}° {heights:?}: {off:e}");
                }
            }
        }
    }
}
