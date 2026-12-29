use std::f64::consts::TAU;

use braggfit_engine::Image;
use phasesmith_crystallography::SymmetryOperation;

pub type Vector = [f64; 3];
pub type Matrix = [[f64; 3]; 3];

pub fn times(m: &Matrix, v: Vector) -> Vector {
    m.map(|row| row[0] * v[0] + row[1] * v[1] + row[2] * v[2])
}

pub fn product(a: &Matrix, b: &Matrix) -> Matrix {
    a.map(|row| std::array::from_fn(|k| (0..3).map(|j| row[j] * b[j][k]).sum()))
}

pub fn plus(a: Vector, b: Vector) -> Vector {
    std::array::from_fn(|i| a[i] + b[i])
}

pub fn minus(a: Vector, b: Vector) -> Vector {
    std::array::from_fn(|i| a[i] - b[i])
}

pub fn dot(a: Vector, b: Vector) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

pub fn cross(a: Vector, b: Vector) -> Vector {
    std::array::from_fn(|i| {
        let [j, k] = [(i + 1) % 3, (i + 2) % 3];
        a[j] * b[k] - a[k] * b[j]
    })
}

pub fn length(v: Vector) -> f64 {
    (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt()
}

pub fn inverse(m: &Matrix) -> Matrix {
    let minor = |i: usize, j: usize| {
        let [a, b] = [(i + 1) % 3, (i + 2) % 3];
        let [c, d] = [(j + 1) % 3, (j + 2) % 3];
        m[a][c] * m[b][d] - m[a][d] * m[b][c]
    };
    let determinant: f64 = (0..3).map(|j| m[0][j] * minor(0, j)).sum();
    std::array::from_fn(|i| std::array::from_fn(|j| minor(j, i) / determinant))
}

/// A quaternion with the scalar first, of length 1.
pub type Turn = [f64; 4];

/// First `b`, then `a`.
pub fn compose([a, b, c, d]: Turn, [e, f, g, h]: Turn) -> Turn {
    let both = [
        a * e - b * f - c * g - d * h,
        a * f + b * e + c * h - d * g,
        a * g - b * h + c * e + d * f,
        a * h + b * g - c * f + d * e,
    ];
    let length = both.iter().map(|v| v * v).sum::<f64>().sqrt();
    both.map(|v| v / length)
}

/// By an angle (degrees) about a direction of length 1.
pub fn about(axis: Vector, angle: f64) -> Turn {
    let (sine, cosine) = (0.5 * angle.to_radians()).sin_cos();
    [cosine, sine * axis[0], sine * axis[1], sine * axis[2]]
}

pub fn matrix([w, x, y, z]: Turn) -> Matrix {
    [
        [
            1.0 - 2.0 * (y * y + z * z),
            2.0 * (x * y - w * z),
            2.0 * (x * z + w * y),
        ],
        [
            2.0 * (x * y + w * z),
            1.0 - 2.0 * (x * x + z * z),
            2.0 * (y * z - w * x),
        ],
        [
            2.0 * (x * z - w * y),
            2.0 * (y * z + w * x),
            1.0 - 2.0 * (x * x + y * y),
        ],
    ]
}

/// Rz(φ) Ry(θ) Rz(χ), as the engine turns a body; degrees.
pub fn euler([theta, phi, chi]: Vector) -> Turn {
    let [y, z] = [[0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    compose(compose(about(z, phi), about(y, theta)), about(z, chi))
}

/// The inverse of [`euler`], with χ = 0 where only φ and χ together have a meaning.
pub fn angles(turn: Turn) -> Vector {
    let m = matrix(turn);
    let across = m[0][2].hypot(m[1][2]);
    let (phi, chi) = if across > 1.0e-9 {
        (m[1][2].atan2(m[0][2]), m[2][1].atan2(-m[2][0]))
    } else {
        (
            (m[1][0] * m[2][2].signum()).atan2(m[0][0] * m[2][2].signum()),
            0.0,
        )
    };
    [across.atan2(m[2][2]), phi, chi].map(f64::to_degrees)
}

/// The operations of a space group and the lengths in its cell.
#[derive(Clone, Debug)]
pub struct Cell {
    pub operations: Vec<Operation>,
    /// Columns are the cell edges in Å, along the axes of a rigid body.
    pub basis: Matrix,
    pub inverse: Matrix,
}

#[derive(Clone, Copy, Debug)]
pub struct Operation {
    pub exact: SymmetryOperation,
    pub rotation: Matrix,
    pub translation: Vector,
}

impl Operation {
    pub fn new(exact: SymmetryOperation) -> Self {
        Self {
            exact,
            rotation: exact.rotation().map(|row| row.map(f64::from)),
            translation: exact.translation().map(|t| t.as_f64()),
        }
    }

    pub fn apply(&self, xyz: Vector) -> Vector {
        plus(times(&self.rotation, xyz), self.translation)
    }
}

/// One of the shortest ways from an atom to an image of another.
#[derive(Clone, Copy, Debug)]
pub struct Way {
    pub distance: f64,
    pub operation: usize,
    pub cells: [i32; 3],
}

impl Cell {
    pub fn new(operations: Vec<Operation>, basis: Matrix) -> Self {
        Self {
            operations,
            basis,
            inverse: inverse(&basis),
        }
    }

    pub fn image(&self, label: &str, operation: usize, cells: [i32; 3]) -> Image {
        Image::moved(label, &self.operations[operation].exact, cells)
    }

    /// Calls `found` for the images of `to` by the `operations` that can be nearest to `from`.
    pub fn ways(&self, from: Vector, to: Vector, operations: &[usize], mut found: impl FnMut(Way)) {
        for &operation in operations {
            let off = minus(self.operations[operation].apply(to), from);
            let whole = off.map(f64::round);
            let near = minus(off, whole);
            for i in [0.0, -1.0, 1.0] {
                for j in [0.0, -1.0, 1.0] {
                    for k in [0.0, -1.0, 1.0] {
                        let step = [i, j, k];
                        found(Way {
                            distance: length(times(&self.basis, plus(near, step))),
                            operation,
                            cells: std::array::from_fn(|n| (step[n] - whole[n]) as i32),
                        });
                    }
                }
            }
        }
    }

    /// Å between an atom and the nearest image of another.
    pub fn nearest(&self, from: Vector, to: Vector) -> Way {
        let mut best = Way {
            distance: f64::INFINITY,
            operation: 0,
            cells: [0; 3],
        };
        for operation in 0..self.operations.len() {
            self.ways(from, to, &[operation], |way| {
                if way.distance < best.distance {
                    best = way;
                }
            });
        }
        best
    }

    /// The operations that give different images of an atom at `xyz`, one for each: the first is
    /// the identity.
    pub fn images(&self, xyz: Vector) -> Vec<usize> {
        let mut kept: Vec<(usize, Vector)> = Vec::new();
        let identity =
            (self.operations.iter()).position(|own| own.exact == SymmetryOperation::identity());
        for i in identity.into_iter().chain(0..self.operations.len()) {
            let place = self.operations[i].apply(xyz);
            let same = |other: &(usize, Vector)| {
                let off = minus(place, other.1);
                off.iter().all(|v| (v - v.round()).abs() < COINCIDENT)
            };
            if !kept.iter().any(same) {
                kept.push((i, place));
            }
        }
        kept.into_iter().map(|(i, _)| i).collect()
    }
}

/// Two images nearer than this fraction of each cell edge are one atom on a symmetry element.
const COINCIDENT: f64 = 1.0e-3;

/// e^(2πi n x) for n from 0.
pub fn waves(x: f64, table: &mut [[f64; 2]]) {
    let (sine, cosine) = (TAU * x).sin_cos();
    let mut now = [1.0, 0.0];
    for entry in table {
        *entry = now;
        now = [
            now[0] * cosine - now[1] * sine,
            now[0] * sine + now[1] * cosine,
        ];
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn off(a: &Matrix, b: &Matrix) -> f64 {
        let pairs = a.as_flattened().iter().zip(b.as_flattened());
        pairs.map(|(a, b)| (a - b).abs()).fold(0.0, f64::max)
    }

    #[test]
    fn the_angles_of_a_turn_give_it_back() {
        for own in [
            [40.0, 70.0, -130.0],
            [0.0, 25.0, 30.0],
            [180.0, 25.0, 30.0],
            [90.0, 0.0, 0.0],
        ] {
            let turn = euler(own);
            assert!(off(&matrix(euler(angles(turn))), &matrix(turn)) < 1.0e-9);
        }
    }
}
