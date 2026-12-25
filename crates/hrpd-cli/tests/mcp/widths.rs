//! The pattern of stacks of eight layers of finite width by Debye's sum over the pairs of atoms,
//! whose number falls with the way between them in the plane.

use std::f64::consts::TAU;

/// Å, along a and normal to it.
pub const WIDTHS: [f64; 2] = [45.0, 80.0];
const LAYERS: i32 = 8;
const EDGE: f64 = 3.2;
const HEIGHT: f64 = 4.7;
const WAVELENGTH: f64 = 1.8;
/// Mean square displacement (Å²).
const U: f64 = 0.006;
/// Of the Gaussian of the instrument (°).
const SIGMA: f64 = 0.15;

/// 2θ and the intensity per atom for a scattering length of 1.
pub fn made() -> Vec<[f64; 2]> {
    const BIN: f64 = 0.01;
    let mut pairs = vec![0.0; 80_000];
    let rows = (12.0 * WIDTHS[1] / EDGE) as i32;
    for m in -rows..=rows {
        for n in -rows..=rows {
            let [m, n] = [m, n].map(f64::from);
            let [x, y] = [EDGE * (m - 0.5 * n), EDGE * 0.75_f64.sqrt() * n];
            let way = (x / WIDTHS[0]).hypot(y / WIDTHS[1]);
            if way > 6.0 {
                continue;
            }
            for l in 1 - LAYERS..LAYERS {
                let r = (x * x + y * y + (HEIGHT * f64::from(l)).powi(2)).sqrt();
                if r > 0.0 {
                    let share = 1.0 - f64::from(l.abs()) / f64::from(LAYERS);
                    let at = r / BIN;
                    let (below, part) = (at.floor(), at.fract());
                    let own = share * (-2.0 * way).exp();
                    pairs[below as usize] += own * (1.0 - part);
                    pairs[below as usize + 1] += own * part;
                }
            }
        }
    }
    let pairs: Vec<[f64; 2]> = (pairs.iter().enumerate())
        .filter(|(_, own)| **own > 0.0)
        .map(|(i, own)| [BIN * i as f64, *own])
        .collect();
    // The factor 1/(sin θ sin 2θ) of a powder and the points of reciprocal space by 2θ cancel.
    let sharp: Vec<f64> = (0..780)
        .map(|i| {
            let angle = 17.0 + 0.1 * f64::from(i);
            let q = 2.0 * (0.5 * angle).to_radians().sin() / WAVELENGTH;
            let sum = pairs.iter().map(|[r, own]| {
                let turn = TAU * q * r;
                own * turn.sin() / turn
            });
            let kept = (-TAU * TAU * U * q * q).exp();
            kept * (1.0 + sum.sum::<f64>())
        })
        .collect();
    let gauss: Vec<f64> = (-8..=8)
        .map(|i| (-0.5 * (0.1 * f64::from(i) / SIGMA).powi(2)).exp())
        .collect();
    let all: f64 = gauss.iter().sum();
    (30..750)
        .map(|i| {
            let near = gauss.iter().zip(&sharp[i - 8..]);
            let sum = near.map(|(share, own)| share * own).sum::<f64>();
            [17.0 + 0.1 * i as f64, sum / all]
        })
        .collect()
}
