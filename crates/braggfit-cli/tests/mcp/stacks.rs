//! The pattern of a powder of faulted stacks as the mean over stacks that are drawn at random and
//! summed layer by layer: a truth that has nothing of the engine in it, neutron lengths included.

use std::f64::consts::{PI, TAU};

/// xorshift64*.
pub struct Random(pub u64);
impl Random {
    pub fn next(&mut self) -> f64 {
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        (self.0.wrapping_mul(0x2545_F491_4F6C_DD1D) >> 11) as f64 / (1u64 << 53) as f64
    }
    pub fn normal(&mut self) -> f64 {
        (-2.0 * (1.0 - self.next()).ln()).sqrt() * (TAU * self.next()).cos()
    }
}
/// Scattering length (fm), place and U (Å²).
type Atom = (f64, [f64; 3], f64);
const THIRD: f64 = 1.0 / 3.0;
/// Mo and two S.
const A: [Atom; 3] = [
    (6.715, [0.0; 3], 0.006),
    (2.847, [THIRD, 2.0 * THIRD, 0.25], 0.009),
    (2.847, [THIRD, 2.0 * THIRD, -0.25], 0.009),
];
/// Nb and two Se.
const B: [Atom; 3] = [
    (7.054, [THIRD, 2.0 * THIRD, 0.0], 0.007),
    (7.970, [0.0, 0.0, 0.27], 0.01),
    (7.970, [2.0 * THIRD, THIRD, -0.27], 0.01),
];
/// From a layer of the first index to one of the second.
const SHIFTS: [[[f64; 3]; 2]; 2] = [
    [[0.0, 0.0, 1.0], [0.31, 0.14, 1.03]],
    [[0.02, 0.33, 1.0], [0.0, 0.0, 1.06]],
];
const TO_B: [f64; 2] = [0.22, 0.35];
const MEAN: f64 = 18.0;
const WAVELENGTH: f64 = 1.8;
/// Of the Gaussian of the instrument (°²).
const VARIANCE: f64 = 0.02;

/// 2θ and the intensity per layer.
pub fn made(stacks: usize, random: &mut Random) -> Vec<[f64; 2]> {
    const STEP: f64 = 0.05;
    /// Of the strengths before the instrument spreads them (°).
    const FINE: f64 = 0.01;
    let mut lines = vec![0.0; (120.0 / FINE) as usize];
    let (first, step, count) = (8.0, 0.05, 1401);
    let x = |i: usize| first + step * i as f64;
    let mut y = vec![0.0; count];
    let top = 2.0 * (0.5 * (x(count - 1) + 3.0)).to_radians().sin() / WAVELENGTH;
    let (edge, height) = (3.2_f64, 6.3_f64);
    let mut rods = Vec::new();
    for h in -3..=3_i32 {
        for k in -3..=3_i32 {
            // 1/d² of h k 0; h k l and its opposite scatter alike, so half of the rods will do.
            let flat = 4.0 * THIRD * f64::from(h * h + h * k + k * k) / (edge * edge);
            if flat < top * top && (h, k) >= (0, 0) {
                let reach = (top * top - flat).sqrt() * height;
                let from = if (h, k) == (0, 0) { 0.0 } else { -reach };
                rods.push((f64::from(h), f64::from(k), flat, from, reach));
            }
        }
    }
    let share = TO_B[0] / (TO_B[0] + 1.0 - TO_B[1]);
    let mut layers = 0;
    for _ in 0..stacks {
        let mut stack = vec![usize::from(random.next() < share)];
        while random.next() > 1.0 / MEAN {
            let last = stack[stack.len() - 1];
            stack.push(usize::from(random.next() < TO_B[last]));
        }
        layers += stack.len();
        for &(h, k, flat, from, reach) in &rods {
            let mut l = from + STEP * random.next();
            while l < reach {
                let s = 0.5 * (flat + (l / height).powi(2)).sqrt();
                let theta = (s * WAVELENGTH).min(1.0).asin();
                let turned = |[x, y, z]: [f64; 3]| (TAU * (h * x + k * y + l * z)).sin_cos();
                let of = |atoms: &[Atom; 3]| {
                    let mut sum = [0.0; 2];
                    for (length, place, u) in atoms {
                        let (sine, cosine) = turned(*place);
                        let f = length * (-8.0 * PI * PI * u * s * s).exp();
                        sum = [sum[0] + f * cosine, sum[1] + f * sine];
                    }
                    sum
                };
                let layer = [of(&A), of(&B)];
                let turns = SHIFTS.map(|own| own.map(turned));
                let mut sum = layer[stack[stack.len() - 1]];
                for pair in stack.windows(2).rev() {
                    let (sine, cosine) = turns[pair[0]][pair[1]];
                    let own = layer[pair[0]];
                    sum = [
                        own[0] + cosine * sum[0] - sine * sum[1],
                        own[1] + cosine * sum[1] + sine * sum[0],
                    ];
                }
                let strength =
                    (sum[0] * sum[0] + sum[1] * sum[1]) / (theta.sin().powi(2) * theta.cos());
                let place = 2.0 * theta.to_degrees();
                let place = place / FINE;
                if place > 100.0 && place + 1.0 < lines.len() as f64 {
                    let part = place.fract();
                    lines[place as usize] += (1.0 - part) * strength;
                    lines[place as usize + 1] += part * strength;
                }
                l += STEP;
            }
        }
    }
    for (i, y) in y.iter_mut().enumerate() {
        let near = |x: f64| (x / FINE) as usize;
        let seen = lines.iter().enumerate().take(near(x(i) + 0.8));
        for (n, line) in seen.skip(near(x(i) - 0.8)) {
            *y += line * (-(x(i) - n as f64 * FINE).powi(2) / (2.0 * VARIANCE)).exp();
        }
    }
    y.iter()
        .enumerate()
        .map(|(i, y)| [x(i), STEP * y / layers as f64 / (TAU * VARIANCE).sqrt()])
        .collect()
}
