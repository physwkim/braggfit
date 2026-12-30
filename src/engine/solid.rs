//! An atom that is spread evenly through a body, as a large molecule or a cluster seen from far.

use serde::{Deserialize, Serialize};

use crate::engine::harmonics::Metric;
use crate::engine::shell::spherical_bessel;
use crate::engine::strain::Rotation;

/// The atoms of a site in a body around it, evenly unless said otherwise, as many as its occupancy says. `z` and `x` are
/// lattice vectors: the last axis of the body is along `z`, and its first one in the plane of both.
/// Of a body that has not the symmetry of its site, all orientations the symmetry gives are there
/// in equal parts. Amplitudes: Pedersen, Adv. Colloid Interface Sci. 70 (1997) 171.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case", deny_unknown_fields)]
pub enum Solid {
    /// The parameter `<phase>/<site>/radius` starts from the radius (Å).
    Ball { radius: f64 },
    /// With a density that falls as (1 − r/`radius`)² from the centre.
    ThinningBall { radius: f64 },
    /// With the semi-axes `radius_1` to `radius_3`.
    Ellipsoid {
        radii: [f64; 3],
        z: [f64; 3],
        x: [f64; 3],
    },
    /// Of an elliptic section with the semi-axes `radius_1` and `radius_2`, and of a full `length`.
    Cylinder {
        radii: [f64; 2],
        length: f64,
        z: [f64; 3],
        x: [f64; 3],
    },
}

/// The amplitude for one atom and its derivatives.
pub(crate) struct Amplitude {
    pub value: f64,
    pub by_cell: [f64; 6],
    pub by_index: [f64; 3],
    pub by_own: Vec<f64>,
}

/// With its derivative by the argument.
type Slope = [f64; 2];

/// 3 j₁(u)/u of w = u².
fn ball(w: f64) -> Slope {
    if w < 1.0e-6 {
        return [1.0 - w / 10.0, -0.1 + w / 140.0];
    }
    let u = w.sqrt();
    let j = spherical_bessel(2, u);
    [3.0 * j[1][0] / u, -1.5 * j[2][0] / w]
}

/// 30 ∫₀¹ t² (1 − t)² sin(ut)/(ut) dt of w = u²; the closed form loses its digits near zero.
fn thinning(w: f64) -> Slope {
    if w < 4.0 {
        let mut sum = [1.0, 0.0];
        // ±wᵏ⁻¹/(2k + 1)!
        let mut term = -1.0 / 6.0;
        for k in (1..16).map(f64::from) {
            let part = 60.0 * term / ((2.0 * k + 3.0) * (2.0 * k + 4.0) * (2.0 * k + 5.0));
            sum[0] += part * w;
            sum[1] += part * k;
            term *= -w / ((2.0 * k + 2.0) * (2.0 * k + 3.0));
        }
        return sum;
    }
    let u = w.sqrt();
    let (sin, cos) = u.sin_cos();
    let value = 60.0 * (u * (2.0 + cos) - 3.0 * sin) / (w * w * u);
    let by_u = 60.0 * (2.0 - 2.0 * cos - u * sin) / (w * w * u) - 5.0 * value / u;
    [value, 0.5 * by_u / u]
}

/// 2 J₁(v)/v of w = v² by Poisson's integral: Abramowitz & Stegun (1964), 9.1.20.
fn disk(w: f64) -> Slope {
    let v = w.sqrt();
    let steps = 24 + (v as usize);
    let mut sum = [0.0; 2];
    for i in 0..steps {
        let (sin, cos) = (std::f64::consts::PI * i as f64 / steps as f64).sin_cos();
        let wave = (v * cos).cos();
        sum[0] += wave * sin * sin;
        sum[1] += wave * sin.powi(4);
    }
    [2.0 * sum[0] / steps as f64, -sum[1] / (3 * steps) as f64]
}

/// sin(u)/u of w = u².
fn rod(w: f64) -> Slope {
    if w < 1.0e-6 {
        return [1.0 - w / 6.0, -1.0 / 6.0 + w / 60.0];
    }
    let j = spherical_bessel(1, w.sqrt());
    [j[0][0], -0.5 * j[1][0] / w.sqrt()]
}

/// The squares of the components of a scattering vector (Å⁻²) along the axes of a body, with their
/// derivatives by the cell and by the indices.
fn squares(
    hkl: [f64; 3],
    (z, x): ([f64; 3], [f64; 3]),
    metric: &Metric,
) -> [(f64, [f64; 6], [f64; 3]); 3] {
    let along = |axis: [f64; 3]| hkl.iter().zip(axis).map(|(h, a)| h * a).sum::<f64>();
    let turn = (2.0 * std::f64::consts::PI).powi(2);
    let ((zz, by_zz), (xz, by_xz), (xx, by_xx)) = (
        metric.product(z, z),
        metric.product(x, z),
        metric.product(x, x),
    );
    let (hz, hx) = (along(z), along(x));
    let last = (
        turn * hz * hz / zz,
        by_zz.map(|by| -turn * hz * hz / (zz * zz) * by),
        z.map(|z| 2.0 * turn * hz / zz * z),
    );
    // What is left of x and of Q·x across z.
    let (part, across) = (hx - xz / zz * hz, xx - xz * xz / zz);
    let by_ratio = |i: usize| (by_xz[i] - xz / zz * by_zz[i]) / zz;
    let first = (
        turn * part * part / across,
        std::array::from_fn(|i| {
            let by_across = by_xx[i] - xz / zz * by_xz[i] - xz * by_ratio(i);
            turn * part / across * (-2.0 * hz * by_ratio(i) - part / across * by_across)
        }),
        std::array::from_fn(|i| 2.0 * turn * part / across * (x[i] - xz / zz * z[i])),
    );
    let (square, by_cell) = metric.q_squared(hkl);
    let by_index = metric.q_squared_by_index(hkl);
    let middle = (
        (turn * square - first.0 - last.0).max(0.0),
        std::array::from_fn(|i| turn * by_cell[i] - first.1[i] - last.1[i]),
        std::array::from_fn(|i| turn * by_index[i] - first.2[i] - last.2[i]),
    );
    [first, middle, last]
}

impl Solid {
    pub(crate) fn names(&self) -> Vec<String> {
        let numbered = |n: usize| (1..=n).map(|i| format!("radius_{i}"));
        match self {
            Self::Ball { .. } | Self::ThinningBall { .. } => vec!["radius".into()],
            Self::Ellipsoid { .. } => numbered(3).collect(),
            Self::Cylinder { .. } => numbered(2).chain(["length".into()]).collect(),
        }
    }

    pub(crate) fn sizes(&self) -> Vec<f64> {
        match self {
            Self::Ball { radius } | Self::ThinningBall { radius } => vec![*radius],
            Self::Ellipsoid { radii, .. } => radii.to_vec(),
            Self::Cylinder { radii, length, .. } => vec![radii[0], radii[1], *length],
        }
    }

    pub(crate) fn set_sizes(&mut self, values: &[f64]) {
        match self {
            Self::Ball { radius } | Self::ThinningBall { radius } => *radius = values[0],
            Self::Ellipsoid { radii, .. } => radii.copy_from_slice(values),
            Self::Cylinder { radii, length, .. } => {
                radii.copy_from_slice(&values[..2]);
                *length = values[2];
            }
        }
    }

    fn axes(&self) -> ([f64; 3], [f64; 3]) {
        match self {
            Self::Ball { .. } | Self::ThinningBall { .. } => ([0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
            Self::Ellipsoid { z, x, .. } | Self::Cylinder { z, x, .. } => (*z, *x),
        }
    }

    /// The same body, whatever its size.
    pub(crate) fn same_kind(&self, other: &Self) -> bool {
        std::mem::discriminant(self) == std::mem::discriminant(other) && self.axes() == other.axes()
    }

    pub(crate) fn check(&self, metric: &Metric) -> Result<(), String> {
        if self.sizes().iter().any(|v| !(*v >= 0.0 && v.is_finite())) {
            return Err("the sizes of a body in Å go from zero up".into());
        }
        let (z, x) = self.axes();
        let [zz, xx, xz] = [(z, z), (x, x), (x, z)].map(|(a, b)| metric.product(a, b).0);
        if zz.is_finite() && xx.is_finite() && zz * xx - xz * xz > 1.0e-12 * zz * xx {
            return Ok(());
        }
        Err("z and x of a body are two lattice vectors in different directions".into())
    }

    /// Of the body as it is, at the reflection `hkl`.
    fn single(&self, hkl: [f64; 3], metric: &Metric, sizes: &[f64]) -> Amplitude {
        let parts = squares(hkl, self.axes(), metric);
        let q = [parts[0].0, parts[1].0, parts[2].0];
        // The value and its derivatives by the squares and by the sizes.
        let (value, by_square, by_own) = match self {
            Self::Ball { .. } | Self::ThinningBall { .. } => {
                let (r, square) = (sizes[0], q.iter().sum::<f64>());
                let [value, slope] = match self {
                    Self::ThinningBall { .. } => thinning(square * r * r),
                    _ => ball(square * r * r),
                };
                (value, [slope * r * r; 3], vec![2.0 * slope * square * r])
            }
            Self::Ellipsoid { .. } => {
                let w = (0..3).map(|i| q[i] * sizes[i] * sizes[i]).sum();
                let [value, slope] = ball(w);
                let by_own = (0..3).map(|i| 2.0 * slope * q[i] * sizes[i]);
                let by_square = std::array::from_fn(|i| slope * sizes[i] * sizes[i]);
                (value, by_square, by_own.collect())
            }
            Self::Cylinder { .. } => {
                let [a, b, half] = [sizes[0], sizes[1], 0.5 * sizes[2]];
                let [across, across_slope] = disk(q[0] * a * a + q[1] * b * b);
                let [along, along_slope] = rod(q[2] * half * half);
                (
                    across * along,
                    [
                        across_slope * a * a * along,
                        across_slope * b * b * along,
                        across * along_slope * half * half,
                    ],
                    vec![
                        2.0 * across_slope * q[0] * a * along,
                        2.0 * across_slope * q[1] * b * along,
                        across * along_slope * q[2] * half,
                    ],
                )
            }
        };
        let sum = |of: &dyn Fn(usize) -> f64| (0..3).map(|k| by_square[k] * of(k)).sum::<f64>();
        Amplitude {
            value,
            by_cell: std::array::from_fn(|i| sum(&|k| parts[k].1[i])),
            by_index: std::array::from_fn(|i| sum(&|k| parts[k].2[i])),
            by_own,
        }
    }

    /// The mean over the orientations that the rotations of the site give.
    pub(crate) fn at(
        &self,
        hkl: [f64; 3],
        metric: &Metric,
        sizes: &[f64],
        rotations: &[Rotation],
    ) -> Amplitude {
        if matches!(self, Self::Ball { .. } | Self::ThinningBall { .. }) || rotations.len() < 2 {
            return self.single(hkl, metric, sizes);
        }
        let mut mean = Amplitude {
            value: 0.0,
            by_cell: [0.0; 6],
            by_index: [0.0; 3],
            by_own: vec![0.0; sizes.len()],
        };
        let part = 1.0 / rotations.len() as f64;
        for rotation in rotations {
            let r = rotation.map(|row| row.map(f64::from));
            let turned = std::array::from_fn(|i| (0..3).map(|k| hkl[k] * r[k][i]).sum());
            let one = self.single(turned, metric, sizes);
            mean.value += part * one.value;
            for (total, slope) in mean.by_cell.iter_mut().zip(one.by_cell) {
                *total += part * slope;
            }
            for (k, total) in mean.by_index.iter_mut().enumerate() {
                *total += part * (0..3).map(|i| r[k][i] * one.by_index[i]).sum::<f64>();
            }
            for (total, slope) in mean.by_own.iter_mut().zip(one.by_own) {
                *total += part * slope;
            }
        }
        mean
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn both_forms_of_a_thinning_ball_meet_and_have_their_slope() {
        let [below, above] = [4.0 - 1.0e-9, 4.0 + 1.0e-9].map(thinning);
        assert!((below[0] - above[0]).abs() < 1.0e-9 && (below[1] - above[1]).abs() < 1.0e-9);
        for w in [0.0, 0.3, 3.9, 4.1, 30.0, 900.0] {
            let step = 1.0e-4;
            let slope = (thinning(w + step)[0] - thinning(w - step)[0]) / (2.0 * step);
            assert!((thinning(w)[1] - slope).abs() < 1.0e-9, "{w}");
        }
    }
}
