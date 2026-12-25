//! Layers of finite width: the rods h k become as wide in the plane of the layers as the transform
//! of an exponential correlation, a Lorentzian of two dimensions to the power 3/2.

use std::f64::consts::{PI, TAU};

/// Kernel of one rod on a line of 1/d² with steps of the same length, and its slopes.
pub(super) struct Smear {
    size: usize,
    turns: Vec<[f64; 2]>,
    value: Spectrum,
    by_distance: Spectrum,
    by_width: Spectrum,
}

type Spectrum = Vec<[f64; 2]>;

const NODES: [&[[f64; 2]]; 3] = [
    &[
        [-0.577_350_269_189_625_8, 1.0],
        [0.577_350_269_189_625_8, 1.0],
    ],
    &[
        [-0.861_136_311_594_052_6, 0.347_854_845_137_453_85],
        [-0.339_981_043_584_856_26, 0.652_145_154_862_546_1],
        [0.339_981_043_584_856_26, 0.652_145_154_862_546_1],
        [0.861_136_311_594_052_6, 0.347_854_845_137_453_85],
    ],
    &[
        [-0.960_289_856_497_536_3, 0.101_228_536_290_376_26],
        [-0.796_666_477_413_626_7, 0.222_381_034_453_374_48],
        [-0.525_532_409_916_329, 0.313_706_645_877_887_27],
        [-0.183_434_642_495_649_8, 0.362_683_783_378_361_96],
        [0.183_434_642_495_649_8, 0.362_683_783_378_361_96],
        [0.525_532_409_916_329, 0.313_706_645_877_887_27],
        [0.796_666_477_413_626_7, 0.222_381_034_453_374_48],
        [0.960_289_856_497_536_3, 0.101_228_536_290_376_26],
    ],
];

impl Smear {
    /// For a rod at `distance` from the origin (Å⁻¹), with the half width `width` at half the
    /// height of its projection on a line, and strengths at `count` points `step` apart.
    pub(super) fn new(distance: f64, width: f64, step: f64, count: usize) -> Self {
        let size = (2 * count).next_power_of_two();
        let turns: Vec<[f64; 2]> = (0..size / 2)
            .map(|i| (TAU * i as f64 / size as f64).sin_cos())
            .map(|(sin, cos)| [cos, -sin])
            .collect();
        let mut kernels = [(); 3].map(|()| vec![[0.0; 2]; size]);
        let square = distance * distance;
        let below = ((square / step + 0.5).floor() as usize).min(count - 1);
        let edge = |n: f64| (square + n * step).max(0.0).sqrt();
        for n in -(below as isize)..count as isize {
            let ends = [edge(n as f64 - 0.5), edge(n as f64 + 0.5)];
            let mut sum = [0.0; 3];
            let mut add = |from: f64, to: f64| {
                let part = piece(distance, width, [from, to]);
                sum.iter_mut().zip(part).for_each(|(sum, own)| *sum += own);
            };
            if ends[0] < distance && distance < ends[1] {
                add(ends[0], distance);
                add(distance, ends[1]);
            } else {
                add(ends[0], ends[1]);
            }
            if ends[0] == 0.0 {
                sum[1] += width * distance / (width * width + square).powf(1.5);
            }
            let at = n.rem_euclid(size as isize) as usize;
            for (kernel, sum) in kernels.iter_mut().zip(sum) {
                kernel[at][0] = sum;
            }
        }
        for kernel in &mut kernels {
            transform(kernel, &turns, false);
        }
        let [value, by_distance, by_width] = kernels;
        Self {
            size,
            turns,
            value,
            by_distance,
            by_width,
        }
    }

    /// Smears `strength`, and `slopes`, each with those of the distance and the width by its
    /// parameter.
    pub(super) fn act(&self, strength: &mut [f64], slopes: &mut [(Vec<f64>, [f64; 2])]) {
        let mut plain: Spectrum = strength.iter().map(|&own| [own, 0.0]).collect();
        plain.resize(self.size, [0.0; 2]);
        transform(&mut plain, &self.turns, false);
        for pair in slopes.chunks_mut(2) {
            let mut both = vec![[0.0; 2]; self.size];
            for (part, (own, _)) in pair.iter().enumerate() {
                (both.iter_mut().zip(own)).for_each(|(both, own)| both[part] = *own);
            }
            transform(&mut both, &self.turns, false);
            for (i, both) in both.iter_mut().enumerate() {
                let mut sum = times(*both, self.value[i]);
                for (part, (_, moved)) in pair.iter().enumerate() {
                    let by = |c: usize| {
                        moved[0] * self.by_distance[i][c] + moved[1] * self.by_width[i][c]
                    };
                    let [re, im] = times(plain[i], [by(0), by(1)]);
                    let own = if part == 0 { [re, im] } else { [-im, re] };
                    sum = [sum[0] + own[0], sum[1] + own[1]];
                }
                *both = sum;
            }
            transform(&mut both, &self.turns, true);
            for (part, (own, _)) in pair.iter_mut().enumerate() {
                (own.iter_mut().zip(&both)).for_each(|(own, both)| *own = both[part]);
            }
        }
        for (own, kernel) in plain.iter_mut().zip(&self.value) {
            *own = times(*own, *kernel);
        }
        transform(&mut plain, &self.turns, true);
        (strength.iter_mut().zip(&plain)).for_each(|(own, sum)| *own = sum[0]);
    }
}

/// The share of a rod between two distances from the origin, and its slopes by the distance of the
/// rod, with which the squares of the ends move by the same, and by its width.
fn piece(distance: f64, width: f64, ends: [f64; 2]) -> [f64; 3] {
    let [from, to] = ends.map(|end| ((end - distance) / width).atan());
    let half = 0.5 * (to - from);
    let nodes = match half {
        ..0.01 => NODES[0],
        ..0.15 => NODES[1],
        _ => NODES[2],
    };
    let mut sum = [0.0; 3];
    for [x, weight] in nodes {
        let tan = (0.5 * (from + to) + half * x).tan();
        let own = distance + width * tan;
        let near = width * width * (1.0 + tan * tan);
        let far = width * width + (own + distance).powi(2);
        let square = 4.0 * own * distance / far;
        let [first, second] = elliptic(near / far);
        let weight = weight * half * 2.0 * own / (PI * far.sqrt());
        let slope = if square < 1.0e-6 {
            -PI / 8.0
        } else {
            0.5 * (second - first) / square
        };
        sum[0] += weight * second;
        let [apart, across] = [own - distance, own + distance].map(|v| v * v / own);
        let by_square = (4.0 * (own + distance * distance / own) - 2.0 * square * across) / far;
        sum[1] += weight * (second * (2.0 * apart / near - across / far) + slope * by_square);
        sum[2] += weight
            * (second * (1.0 / width - 2.0 * width / near - width / far)
                - slope * 2.0 * square * width / far);
    }
    sum
}

/// The complete elliptic integrals K and E, of the complement of m.
fn elliptic(complement: f64) -> [f64; 2] {
    let (mut a, mut b) = (1.0, complement.sqrt());
    let mut sum = 0.5 * (1.0 - complement);
    let mut power = 0.5;
    while (a - b).abs() > 1.0e-9 * a {
        let c = 0.5 * (a - b);
        (a, b) = (0.5 * (a + b), (a * b).sqrt());
        power *= 2.0;
        sum += power * c * c;
    }
    let first = PI / (a + b);
    [first, first * (1.0 - sum)]
}

fn times(one: [f64; 2], other: [f64; 2]) -> [f64; 2] {
    [
        one[0] * other[0] - one[1] * other[1],
        one[0] * other[1] + one[1] * other[0],
    ]
}

/// The Fourier transform of 2ⁿ values, or back with the factor 1/2ⁿ.
fn transform(values: &mut [[f64; 2]], turns: &[[f64; 2]], back: bool) {
    let size = values.len();
    let shift = usize::BITS - size.trailing_zeros();
    for i in 1..size {
        let j = i.reverse_bits() >> shift;
        if i < j {
            values.swap(i, j);
        }
    }
    let mut half = 1;
    while half < size {
        let stride = size / (2 * half);
        for block in values.chunks_exact_mut(2 * half) {
            let (low, high) = block.split_at_mut(half);
            for (i, (low, high)) in low.iter_mut().zip(high).enumerate() {
                let [cos, sin] = turns[i * stride];
                let own = times(*high, [cos, if back { -sin } else { sin }]);
                *high = [low[0] - own[0], low[1] - own[1]];
                *low = [low[0] + own[0], low[1] + own[1]];
            }
        }
        half *= 2;
    }
    if back {
        let scale = (size as f64).recip();
        (values.iter_mut().flatten()).for_each(|own| *own *= scale);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Shares of rings from points of the plane, weighted by the Lorentzian itself.
    #[test]
    fn a_rod_is_as_wide_as_the_lorentzian_of_the_plane() {
        for (distance, width) in [(0.0, 0.004), (0.02, 0.01), (0.3, 0.004)] {
            for ends in [[0.0, 0.01], [0.012, 0.017], [0.29, 0.297], [0.31, 0.45]] {
                let steps = 4000;
                let mut truth = 0.0;
                for i in 0..steps {
                    let radius = ends[0] + (ends[1] - ends[0]) * (i as f64 + 0.5) / steps as f64;
                    let around: f64 = (0..steps)
                        .map(|j| {
                            let angle = TAU * (f64::from(j) + 0.5) / f64::from(steps);
                            let off = radius * radius + distance * distance
                                - 2.0 * radius * distance * angle.cos();
                            width / TAU * (width * width + off).powf(-1.5)
                        })
                        .sum();
                    truth += radius * around * TAU / f64::from(steps);
                }
                truth *= (ends[1] - ends[0]) / f64::from(steps);
                let parts = 40;
                let edge = |i: usize| ends[0] + (ends[1] - ends[0]) * i as f64 / parts as f64;
                let found: f64 = (0..parts)
                    .map(|i| piece(distance, width, [edge(i), edge(i + 1)])[0])
                    .sum();
                assert!((found - truth).abs() < 1.0e-6 * truth, "{found} {truth}");
            }
        }
    }

    #[test]
    fn slopes_of_a_smeared_rod_match_finite_differences() {
        let strength: Vec<f64> = (0..900).map(|i| f64::from(i % 97 == 5)).collect();
        for (distance, width, step) in [
            (0.2, 0.003, 4.0e-5),
            (0.2, 1.0e-6, 4.0e-5),
            (0.011, 0.02, 4.0e-5),
        ] {
            let at = |distance: f64, width: f64| {
                let mut own = strength.clone();
                Smear::new(distance, width, step, own.len()).act(&mut own, &mut []);
                own
            };
            let own = Smear::new(distance, width, step, strength.len());
            let nothing = || vec![0.0; strength.len()];
            let mut slopes = [
                (nothing(), [1.0, 0.0]),
                (nothing(), [0.0, 1.0]),
                (strength.clone(), [0.0, 0.0]),
            ];
            let mut value = strength.clone();
            own.act(&mut value, &mut slopes);
            let moved = [[1.0e-5 * distance, 0.0], [0.0, 1.0e-4 * width]];
            for ((slope, _), [by, wide]) in slopes.iter().zip(moved) {
                let ends = [1.0, -1.0].map(|s| at(distance + s * by, width + s * wide));
                let found = ends[0].iter().zip(&ends[1]);
                let found = found.map(|(a, b)| (a - b) / (2.0 * (by + wide)));
                let largest = slope.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
                for (found, slope) in found.zip(slope) {
                    assert!(
                        (found - slope).abs() < 1.0e-3 * largest + 1.0e-6,
                        "{found} {slope} {largest}"
                    );
                }
            }
            let same = value.iter().zip(&slopes[2].0);
            assert!(
                same.into_iter()
                    .all(|(one, two)| (one - two).abs() < 1.0e-12)
            );
        }
    }
}
