//! G(r) of rutile from its pairs one by one, every one a cloud in space and not a peak over the
//! distance, taken to Q, cut there and taken back: a truth that has nothing of the engine in it,
//! neutron lengths included.

use std::f64::consts::PI;

pub const CELL: [f64; 2] = [4.594, 2.959];
pub const X: f64 = 0.3048;
/// U11 = U22, U33 and U12 of Ti in 0 0 0 and O in x x 0 (Å²).
pub const TI: [f64; 3] = [0.0065, 0.0045, -0.0005];
pub const O: [f64; 3] = [0.0070, 0.0042, -0.0022];
pub const DELTA2: f64 = 1.8;
pub const QDAMP: f64 = 0.05;
pub const QMAX: f64 = 22.3;
/// Farthest pair (Å), and the step of the curve before the cut.
const FAR: f64 = 85.0;
const STEP: f64 = 0.03;

/// G at the distances.
pub fn made(r: &[f64]) -> Vec<f64> {
    let turned = |[xx, zz, xy]: [f64; 3]| [xx, zz, -xy];
    let (ti, o) = (-3.37, 5.805);
    let atoms = [
        ([0.0, 0.0, 0.0], ti, TI),
        ([0.5, 0.5, 0.5], ti, turned(TI)),
        ([X, X, 0.0], o, O),
        ([-X, -X, 0.0], o, O),
        ([0.5 + X, 0.5 - X, 0.5], o, turned(O)),
        ([0.5 - X, 0.5 + X, 0.5], o, turned(O)),
    ];
    let [a, c] = CELL;
    let mut counted = vec![0.0; (FAR / STEP) as usize + 1];
    let reach = [a, a, c].map(|edge| (FAR / edge) as i32 + 1);
    // The atoms of an element have the same surroundings.
    for (first, copies) in [(0, 2.0), (2, 4.0)] {
        let (from, weight, u) = atoms[first];
        for (to, other, v) in atoms {
            let pair = copies * weight * other;
            let sum: [f64; 3] = std::array::from_fn(|i| u[i] + v[i]);
            for i in -reach[0]..=reach[0] {
                for j in -reach[1]..=reach[1] {
                    for k in -reach[2]..=reach[2] {
                        let d = [
                            a * (to[0] - from[0] + f64::from(i)),
                            a * (to[1] - from[1] + f64::from(j)),
                            c * (to[2] - from[2] + f64::from(k)),
                        ];
                        let distance = d.iter().map(|x| x * x).sum::<f64>().sqrt();
                        if distance > 0.1 && distance < FAR + 1.0 {
                            cloud(&mut counted, d, distance, sum, pair);
                        }
                    }
                }
            }
        }
    }
    let mean = (2.0 * ti + 4.0 * o) / 6.0;
    let density = 6.0 / (a * a * c);
    let curve: Vec<f64> = (counted.iter().enumerate().skip(1))
        .map(|(n, count)| {
            let r = STEP * n as f64;
            let own = count / (6.0 * mean * mean * r) - 4.0 * PI * r * density;
            own * (-0.5 * (r * QDAMP).powi(2)).exp()
        })
        .collect();

    let nodes = 2230;
    let width = QMAX / f64::from(nodes);
    let waves: Vec<f64> = (0..=nodes)
        .map(|m| {
            let q = width * f64::from(m);
            let part = curve.iter().enumerate();
            let sum: f64 = part
                .map(|(n, g)| g * (q * STEP * (n + 1) as f64).sin())
                .sum();
            sum * STEP * if m == nodes { 0.5 } else { 1.0 }
        })
        .collect();
    let back = |r: &f64| {
        let part = waves.iter().enumerate();
        let sum: f64 = part.map(|(m, f)| f * (width * m as f64 * r).sin()).sum();
        2.0 / PI * width * sum
    };
    r.iter().map(back).collect()
}

/// Counts a pair over the distances that its atoms have as they vibrate: the cloud along the pair,
/// moved outwards by what is across it.
fn cloud(counted: &mut [f64], d: [f64; 3], distance: f64, u: [f64; 3], pair: f64) {
    let near = 1.0 - DELTA2 / (distance * distance);
    let [xx, zz, xy] = u.map(|u| u * near);
    let times = |v: [f64; 3]| [xx * v[0] + xy * v[1], xy * v[0] + xx * v[1], zz * v[2]];
    let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    let along = d.map(|x| x / distance);
    let square = dot(times(along), along);
    let across = 2.0 * xx + zz - square;
    let center = distance + 0.5 * across / distance;
    let half = 5.0 * square.sqrt();
    let from = ((center - half) / STEP).ceil().max(1.0) as usize;
    let to = (((center + half) / STEP) as usize + 1).min(counted.len());
    let height = pair / (2.0 * PI * square).sqrt();
    for (n, y) in counted.iter_mut().enumerate().take(to).skip(from) {
        *y += height * (-0.5 * (STEP * n as f64 - center).powi(2) / square).exp();
    }
}
