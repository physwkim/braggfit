//! Functions of the direction in a crystal as spherical harmonics with its symmetry, and the
//! preferred orientation described by them.

use std::collections::BTreeSet;
use std::f64::consts::PI;

use serde::{Deserialize, Serialize};

use crate::engine::model::{Phase, unit_cell};
use crate::engine::sampling::gauss_legendre;
use crate::engine::strain::Rotation;
use crate::engine::terms::{Effect, Parameter, Ray, Term, TermSpec};
use crate::engine::texture::TextureAxis;
use crate::engine::{EngineError, upstream};

type Matrix = [[f64; 3]; 3];

fn times(a: &Matrix, b: &Matrix) -> Matrix {
    std::array::from_fn(|i| std::array::from_fn(|j| (0..3).map(|k| a[i][k] * b[k][j]).sum()))
}

fn transposed(a: &Matrix) -> Matrix {
    std::array::from_fn(|i| std::array::from_fn(|j| a[j][i]))
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a.iter().zip(b).map(|(a, b)| a * b).sum()
}

fn inverse(m: &Matrix) -> Matrix {
    let columns = [cross(m[1], m[2]), cross(m[2], m[0]), cross(m[0], m[1])];
    let determinant = dot(m[0], columns[0]);
    transposed(&columns.map(|c| c.map(|x| x / determinant)))
}

/// Metric of the direct cell and its derivatives by a, b, c, α, β, γ (degrees).
pub(crate) fn metric(cell: [f64; 6]) -> (Matrix, [Matrix; 6]) {
    let mut metric = [[0.0; 3]; 3];
    let mut by_cell = [[[0.0; 3]; 3]; 6];
    for i in 0..3 {
        for j in 0..3 {
            let angle = 6 - i - j;
            let (cos, by_angle) = match i == j {
                true => (1.0, 0.0),
                false => {
                    let (sin, cos) = cell[angle].to_radians().sin_cos();
                    (cos, -sin.to_radians())
                }
            };
            metric[i][j] = cell[i] * cell[j] * cos;
            by_cell[i][i][j] += cell[j] * cos;
            by_cell[j][i][j] += cell[i] * cos;
            if i != j {
                by_cell[angle][i][j] = cell[i] * cell[j] * by_angle;
            }
        }
    }
    (metric, by_cell)
}

/// Lengths in one cell, with their derivatives by a, b, c, α, β, γ.
pub(crate) struct Metric {
    pub direct: Matrix,
    by_cell: [Matrix; 6],
    reciprocal: Matrix,
}

impl Metric {
    pub fn new(cell: [f64; 6]) -> Self {
        let (direct, by_cell) = metric(cell);
        Self {
            direct,
            by_cell,
            reciprocal: inverse(&direct),
        }
    }

    /// The square of the length of a lattice vector (Å²).
    pub fn length_squared(&self, axis: [i32; 3]) -> (f64, [f64; 6]) {
        let axis = axis.map(f64::from);
        self.product(axis, axis)
    }

    /// The scalar product of two lattice vectors (Å²).
    pub fn product(&self, a: [f64; 3], b: [f64; 3]) -> (f64, [f64; 6]) {
        let product = |m: &Matrix| dot(a, m.map(|row| dot(row, b)));
        (product(&self.direct), self.by_cell.each_ref().map(product))
    }

    /// 1/d² (Å⁻²).
    pub fn q_squared(&self, hkl: [f64; 3]) -> (f64, [f64; 6]) {
        let vector = self.reciprocal.map(|row| dot(row, hkl));
        // d(G⁻¹) = -G⁻¹ dG G⁻¹
        let slope = |m: &Matrix| -dot(vector, m.map(|row| dot(row, vector)));
        (dot(hkl, vector), self.by_cell.each_ref().map(slope))
    }

    /// Å
    pub fn spacing(&self, hkl: [f64; 3]) -> f64 {
        let vector = self.reciprocal.map(|row| dot(row, hkl));
        dot(hkl, vector).sqrt().recip()
    }

    /// By the indices (Å⁻²).
    pub fn q_squared_by_index(&self, hkl: [f64; 3]) -> [f64; 3] {
        self.reciprocal.map(|row| 2.0 * dot(row, hkl))
    }

    /// cos² of the angle between a scattering vector and a lattice vector.
    pub fn cosine_squared(&self, axis: [i32; 3], hkl: [f64; 3]) -> (f64, [f64; 6]) {
        let along = dot(axis.map(f64::from), hkl);
        let (length, length_by_cell) = self.length_squared(axis);
        let (q, q_by_cell) = self.q_squared(hkl);
        let square = (along * along / (length * q)).min(1.0);
        let by_cell = |i: usize| -square * (length_by_cell[i] / length + q_by_cell[i] / q);
        (square, std::array::from_fn(by_cell))
    }
}

/// L of A = L Lᵀ, lower triangular.
fn cholesky(a: &Matrix) -> Matrix {
    let mut l = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..=i {
            let rest = a[i][j] - (0..j).map(|k| l[i][k] * l[j][k]).sum::<f64>();
            l[i][j] = if i == j { rest.sqrt() } else { rest / l[j][j] };
        }
    }
    l
}

/// x of L x = b.
fn solve(l: &Matrix, b: [f64; 3]) -> [f64; 3] {
    let mut x = [0.0; 3];
    for i in 0..3 {
        x[i] = (b[i] - (0..i).map(|k| l[i][k] * x[k]).sum::<f64>()) / l[i][i];
    }
    x
}

/// Unit vector and its derivatives by the cell.
pub(crate) struct Direction {
    pub unit: [f64; 3],
    pub by_cell: [[f64; 3]; 6],
    /// By the indices of the planes.
    pub by_index: [[f64; 3]; 3],
}

/// Cartesian axes tied to the symmetry, so that a change of the cell leaves the symmetrized
/// functions as they are: z along the rotation axis of the highest order, or along c where that is
/// not a single one, and x in the plane of z and a (b when a is along z).
#[derive(Clone, Debug)]
pub(crate) struct Frame {
    /// Lattice vectors along z, in the zx plane, and to the side of +y.
    vectors: Matrix,
}

impl Frame {
    pub fn new(rotations: &[Rotation]) -> Self {
        let mut axes = BTreeSet::new();
        let mut highest = 1;
        for rotation in rotations {
            let m = rotation.map(|row| row.map(f64::from));
            if dot(m[0], cross(m[1], m[2])) < 0.0 {
                continue;
            }
            let order = match rotation[0][0] + rotation[1][1] + rotation[2][2] {
                -1 => 2,
                0 => 3,
                1 => 4,
                2 => 6,
                _ => continue,
            };
            if order > highest {
                highest = order;
                axes.clear();
            }
            if order == highest {
                axes.insert(axis(rotation, order));
            }
        }
        let mut axes = axes.into_iter();
        let z = match (axes.next(), axes.next()) {
            (Some(only), None) => only.map(f64::from),
            _ => [0.0, 0.0, 1.0],
        };
        let units = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        let volume = |x, y| dot(z, cross(x, y));
        let zero = |v: &[f64; 3]| *v == [0.0; 3];
        let x = *units
            .iter()
            .find(|x| !zero(&cross(z, **x)))
            .expect("a or b");
        let y = *units
            .iter()
            .find(|y| volume(x, **y) != 0.0)
            .expect("one of three");
        let sign = volume(x, y).signum();
        Self {
            vectors: [z, x, y.map(|v| sign * v)],
        }
    }

    /// Of the normal of the planes `hkl`.
    pub fn direction(&self, hkl: [f64; 3], cell: [f64; 6]) -> Direction {
        let (metric, by_cell) = metric(cell);
        let ours = |m: &Matrix| times(&times(&self.vectors, m), &transposed(&self.vectors));
        let l = cholesky(&ours(&metric));
        let v = solve(&l, self.vectors.map(|x| dot(x, hkl)));
        let length = dot(v, v).sqrt();
        let unit = v.map(|x| x / length);
        let across = |dv: [f64; 3]| {
            let along = dot(dv, unit);
            zxy(std::array::from_fn(|i| dv[i] - along * unit[i]))
        };
        // With M = L⁻¹ dA L⁻ᵀ, dL = L Φ(M), where Φ keeps the lower triangle and half the
        // diagonal, and L v is constant.
        let by_cell = by_cell.map(|d| {
            let half = transposed(&transposed(&ours(&d)).map(|column| solve(&l, column)));
            let m = transposed(&transposed(&transposed(&half)).map(|column| solve(&l, column)));
            let dv: [f64; 3] = std::array::from_fn(|i| {
                -(0..i).map(|j| m[i][j] * unit[j]).sum::<f64>() - 0.5 * m[i][i] * unit[i]
            });
            across(dv)
        });
        let by_index =
            transposed(&self.vectors).map(|column| across(solve(&l, column).map(|x| x / length)));
        Direction {
            unit: zxy(unit),
            by_cell,
            by_index,
        }
    }

    /// Of the vector h a* + k b* + l c*.
    fn to_frame(&self, cell: [f64; 6]) -> Matrix {
        let l = cholesky(&times(
            &times(&self.vectors, &metric(cell).0),
            &transposed(&self.vectors),
        ));
        let units = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
        transposed(
            &units.map(|hkl: [i32; 3]| {
                zxy(solve(&l, self.vectors.map(|x| dot(x, hkl.map(f64::from)))))
            }),
        )
    }

    /// What the rotations do to a direction.
    fn matrices(&self, rotations: &[Rotation], cell: [f64; 6]) -> Vec<Matrix> {
        let from_index = self.to_frame(cell);
        let to_index = inverse(&from_index);
        let turned = |r: &Rotation| {
            let r = transposed(&r.map(|row| row.map(f64::from)));
            times(&times(&from_index, &r), &to_index)
        };
        rotations.iter().map(turned).collect()
    }
}

fn zxy([z, x, y]: [f64; 3]) -> [f64; 3] {
    [x, y, z]
}

/// Smallest lattice vector that a rotation of this order keeps, with its last index positive.
fn axis(rotation: &Rotation, order: usize) -> [i32; 3] {
    let turn = |v: [i32; 3]| -> [i32; 3] {
        std::array::from_fn(|i| (0..3).map(|j| rotation[i][j] * v[j]).sum())
    };
    let kept = [[1, 0, 0], [0, 1, 0], [0, 0, 1]].map(|mut v: [i32; 3]| {
        let mut sum = [0; 3];
        for _ in 0..order {
            sum = std::array::from_fn(|i| sum[i] + v[i]);
            v = turn(v);
        }
        sum
    });
    let vector = kept.into_iter().find(|v| *v != [0; 3]).expect("an axis");
    let common = (1..=vector.iter().map(|x| x.abs()).max().expect("three"))
        .rev()
        .find(|n| vector.iter().all(|x| x % n == 0))
        .expect("1 divides all");
    let last = vector.iter().rev().find(|x| **x != 0).expect("not zero");
    vector.map(|x| x / common * last.signum())
}

#[derive(Clone, Copy)]
pub(crate) struct Value {
    pub value: f64,
    /// By x, y, z, of the polynomial that continues the function off the sphere.
    gradient: [f64; 3],
}

/// The real spherical harmonics of degree `l` in the order m = 0, 1 cosine, 1 sine, 2 cosine …,
/// with a mean square of 1 over the sphere.
pub(crate) fn harmonics(l: usize, [x, y, z]: [f64; 3]) -> Vec<Value> {
    // d^m P_l / dz^m
    let legendre = |m: usize| {
        if m > l {
            return 0.0;
        }
        let mut p = (1..=m).map(|k| (2 * k - 1) as f64).product::<f64>();
        let mut previous = 0.0;
        for n in m + 1..=l {
            let next =
                ((2 * n - 1) as f64 * z * p - (n + m - 1) as f64 * previous) / (n - m) as f64;
            (previous, p) = (p, next);
        }
        p
    };
    let mut all = Vec::with_capacity(2 * l + 1);
    // (x + iy)^m and (x + iy)^(m - 1)
    let (mut power, mut lower) = ([1.0, 0.0], [0.0, 0.0]);
    let mut norm = (2 * l + 1) as f64;
    for m in 0..=l {
        let (p, dp) = (legendre(m), legendre(m + 1));
        let n = if m == 0 { norm } else { 2.0 * norm }.sqrt();
        let m_ = m as f64;
        let value = |part: f64, by_x: f64, by_y: f64| Value {
            value: n * p * part,
            gradient: [n * p * by_x, n * p * by_y, n * dp * part],
        };
        all.push(value(power[0], m_ * lower[0], -m_ * lower[1]));
        if m > 0 {
            all.push(value(power[1], m_ * lower[1], m_ * lower[0]));
        }
        if m < l {
            norm /= ((l - m) * (l + m + 1)) as f64;
        }
        lower = power;
        power = [x * power[0] - y * power[1], x * power[1] + y * power[0]];
    }
    all
}

/// One of an orthonormal set (mean square 1 over the sphere) of functions that have the symmetry
/// of a Laue class.
#[derive(Clone, Debug)]
struct Function {
    l: usize,
    /// `l_m+` or `l_m-` after the harmonic, cosine or sine, that it is the symmetrized form of.
    label: String,
    /// Of the harmonics of degree `l`.
    coefficients: Vec<f64>,
}

/// All of them with some degrees l.
#[derive(Clone, Debug)]
pub(crate) struct Basis {
    frame: Frame,
    functions: Vec<Function>,
}

/// Value and derivatives by the cell and the indices of one function.
#[derive(Clone, Copy)]
pub(crate) struct Component {
    pub value: f64,
    pub by_cell: [f64; 6],
    pub by_index: [f64; 3],
}

impl Basis {
    /// Even ones up to an order.
    pub fn new(rotations: &[Rotation], cell: [f64; 6], order: usize) -> Self {
        Self::of(rotations, cell, (0..=order).step_by(2))
    }

    pub fn of(
        rotations: &[Rotation],
        cell: [f64; 6],
        degrees: impl Iterator<Item = usize>,
    ) -> Self {
        let frame = Frame::new(rotations);
        let matrices = frame.matrices(rotations, cell);
        let functions = degrees.flat_map(|l| symmetrized(l, &matrices)).collect();
        Self { frame, functions }
    }

    pub fn labels(&self) -> impl Iterator<Item = &str> {
        self.functions.iter().map(|f| f.label.as_str())
    }

    /// Of every function.
    pub fn degrees(&self) -> impl Iterator<Item = usize> {
        self.functions.iter().map(|f| f.l)
    }

    /// The lowest value of 1 + Σ c y over the sphere.
    pub fn lowest(&self, values: &[f64]) -> f64 {
        // Eight points to the shortest wave.
        let steps = 4 * self.functions.last().map_or(2, |f| f.l);
        let odd = self.degrees().any(|l| l % 2 == 1);
        let mut lowest = f64::INFINITY;
        for i in 0..=if odd { steps } else { steps / 2 } {
            let (across, z) = (PI * i as f64 / steps as f64).sin_cos();
            for j in 0..2 * steps {
                let (sin, cos) = (PI * j as f64 / steps as f64).sin_cos();
                let here = self.evaluate([across * cos, across * sin, z], |_, y| y.value);
                let density = 1.0 + here.iter().zip(values).map(|(y, c)| y * c).sum::<f64>();
                lowest = lowest.min(density);
            }
        }
        lowest
    }

    /// Unit vectors x, y, z of a system with z along one lattice vector and x in the plane of both.
    pub fn axes(&self, z: [f64; 3], x: [f64; 3], cell: [f64; 6]) -> Option<[[f64; 3]; 3]> {
        let from_direct = transposed(&inverse(&self.frame.to_frame(cell)));
        let [z, x] = [z, x].map(|v| from_direct.map(|row| dot(row, v)));
        let unit = |v: [f64; 3], of: f64| {
            let length = dot(v, v).sqrt();
            (length > 1.0e-6 * of).then(|| v.map(|c| c / length))
        };
        let z = unit(z, 0.0)?;
        let y = unit(cross(z, x), dot(x, x).sqrt())?;
        Some([cross(y, z), y, z])
    }

    /// Of every function, the mean over the sphere of its product with polynomials of a degree.
    pub fn means(&self, degree: usize, of: impl Fn([f64; 3]) -> Vec<f64>) -> Vec<Vec<f64>> {
        let all = degree + self.degrees().max().unwrap_or(0);
        let (nodes, weights) = gauss_legendre(all / 2 + 1);
        let turns = all + 1;
        let mut means = vec![Vec::new(); self.functions.len()];
        for (z, weight) in nodes.iter().zip(weights) {
            let across = (1.0 - z * z).sqrt();
            for turn in 0..turns {
                let (sin, cos) = (2.0 * PI * turn as f64 / turns as f64).sin_cos();
                let n = [across * cos, across * sin, *z];
                let given = of(n);
                for (mean, y) in means.iter_mut().zip(self.evaluate(n, |_, y| y.value)) {
                    mean.resize(given.len(), 0.0);
                    for (total, value) in mean.iter_mut().zip(&given) {
                        *total += weight / turns as f64 * y * value;
                    }
                }
            }
        }
        means
    }

    /// The coefficients of a function of one degree, which `of` gives along the normal of the
    /// planes hkl; `None` where these do not make it.
    pub fn expand(
        &self,
        cell: [f64; 6],
        degree: usize,
        of: impl Fn([f64; 3]) -> f64,
    ) -> Option<Vec<f64>> {
        const APART: f64 = 0.02;
        let to_indices = inverse(&self.frame.to_frame(cell));
        let of = |n: [f64; 3]| of(to_indices.map(|row| dot(row, n)));
        let means = self.means(degree, |n| vec![of(n)]);
        let coefficients: Vec<f64> = means.into_iter().map(|mean| mean[0]).collect();
        let count = 8 * (2 * degree + 1);
        let mut along = (0..count).map(|i| {
            let z = 1.0 - (2 * i + 1) as f64 / count as f64;
            let across = (1.0 - z * z).sqrt();
            let (sin, cos) = (i as f64 * PI * (3.0 - 5.0_f64.sqrt())).sin_cos();
            [across * cos, across * sin, z]
        });
        let is_made = along.all(|n| {
            let own = self.evaluate(n, |_, y| y.value);
            let sum: f64 = own.iter().zip(&coefficients).map(|(y, c)| y * c).sum();
            (sum - of(n)).abs() < APART
        });
        is_made.then_some(coefficients)
    }

    /// Calls `each` with every function, its degree and its value and gradient.
    fn evaluate<T>(&self, unit: [f64; 3], each: impl Fn(usize, Value) -> T) -> Vec<T> {
        let mut degree = None;
        let mut single = Vec::new();
        let values = self.functions.iter().map(|function| {
            if degree != Some(function.l) {
                degree = Some(function.l);
                single = harmonics(function.l, unit);
            }
            let mut sum = Value {
                value: 0.0,
                gradient: [0.0; 3],
            };
            for (c, y) in function.coefficients.iter().zip(&single) {
                sum.value += c * y.value;
                for (total, slope) in sum.gradient.iter_mut().zip(y.gradient) {
                    *total += c * slope;
                }
            }
            each(function.l, sum)
        });
        values.collect()
    }

    pub fn at(&self, hkl: [f64; 3], cell: [f64; 6]) -> Vec<Component> {
        let direction = self.frame.direction(hkl, cell);
        self.evaluate(direction.unit, |_, sum| Component {
            value: sum.value,
            by_cell: direction.by_cell.map(|d| dot(d, sum.gradient)),
            by_index: direction.by_index.map(|d| dot(d, sum.gradient)),
        })
    }
}

/// The mean of every harmonic over the rotations, made orthonormal in the order of m.
fn symmetrized(l: usize, matrices: &[Matrix]) -> Vec<Function> {
    let count = 2 * l + 1;
    // The product of two harmonics is a polynomial of degree 2l, which this integrates exactly.
    let (nodes, weights) = gauss_legendre(l + 1);
    let turns = 2 * l + 2;
    let mut projector = vec![vec![0.0; count]; count];
    for (z, weight) in nodes.iter().zip(weights) {
        for turn in 0..turns {
            let (sin, cos) = (2.0 * PI * turn as f64 / turns as f64).sin_cos();
            let across = (1.0 - z * z).sqrt();
            let n = [across * cos, across * sin, *z];
            let mut mean = vec![0.0; count];
            for matrix in matrices {
                let image = matrix.map(|row| dot(row, n));
                for (total, y) in mean.iter_mut().zip(harmonics(l, image)) {
                    *total += y.value / matrices.len() as f64;
                }
            }
            for (row, y) in projector.iter_mut().zip(harmonics(l, n)) {
                for (total, mean) in row.iter_mut().zip(&mean) {
                    *total += weight / turns as f64 * y.value * mean;
                }
            }
        }
    }
    let mut functions: Vec<Function> = Vec::new();
    for column in 0..count {
        let mut vector: Vec<f64> = projector.iter().map(|row| row[column]).collect();
        let product = |a: &[f64], b: &[f64]| a.iter().zip(b).map(|(a, b)| a * b).sum::<f64>();
        for function in &functions {
            let along = product(&vector, &function.coefficients);
            for (v, c) in vector.iter_mut().zip(&function.coefficients) {
                *v -= along * c;
            }
        }
        let length = product(&vector, &vector).sqrt();
        if length < 1.0e-6 {
            continue;
        }
        let clean = |v: &f64| match v.abs() < 1.0e-10 * length {
            true => 0.0,
            false => v / length,
        };
        let m = column.div_ceil(2);
        let sign = match (m, column % 2) {
            (0, _) => "",
            (_, 1) => "+",
            _ => "-",
        };
        functions.push(Function {
            l,
            label: format!("{l}_{m}{sign}"),
            coefficients: vector.iter().map(clean).collect(),
        });
    }
    functions
}

/// Degree above which the coefficients cannot be told from noise in a powder pattern.
pub(crate) const HIGHEST: usize = 20;
/// Below this a distribution is negative by more than rounding.
const NEGATIVE: f64 = -1.0e-9;

/// The orientations of the crystallites of a specimen that is the same after any turn about its
/// texture axis.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct Distribution {
    /// Mean square of the density: 1 without texture. Bunge, Texture Analysis in Materials
    /// Science (1982).
    pub index: f64,
    /// Lowest density over all directions of the texture axis in the crystal, in multiples of the
    /// density without texture.
    pub lowest: f64,
}

impl Distribution {
    /// Then no specimen has it, and the coefficients describe something else.
    #[must_use]
    pub fn is_negative(&self) -> bool {
        self.lowest < NEGATIVE
    }
}

/// Preferred orientation about an axis as 1 + Σ C_lm k_lm P_l(cos α): k_lm are orthonormal
/// harmonics with the symmetry of the crystal along the scattering vector, and α is the angle from
/// there to the texture axis: Järvinen, J. Appl. Cryst. 26 (1993) 525; Von Dreele, J. Appl. Cryst.
/// 30 (1997) 517. `<phase>/texture_l_m+` and `…-` are the C_lm.
#[derive(Debug)]
pub struct Harmonics {
    spec: TermSpec,
    phase: usize,
    names: Vec<String>,
    basis: Basis,
    axis: TextureAxis,
}

impl Harmonics {
    /// All harmonics up to the even degree `order`. `index` is the position of `phase` in
    /// [`crate::engine::Setup::phases`].
    pub fn new(
        index: usize,
        phase: &Phase,
        order: usize,
        axis: TextureAxis,
    ) -> Result<Self, EngineError> {
        if order % 2 == 1 || !(2..=HIGHEST).contains(&order) {
            return Err(EngineError::Unsupported(format!(
                "{}: the texture needs an even order from 2 to {HIGHEST}, not {order}",
                phase.name
            )));
        }
        unit_cell(phase.cell()).geometry().map_err(upstream)?;
        let rotations = phase.structure.space_group.rotations();
        let mut basis = Basis::new(rotations, phase.cell(), order);
        basis.functions.retain(|f| f.l > 0);
        Ok(Self {
            phase: index,
            spec: TermSpec::Harmonics {
                phase: index,
                order,
                axis,
            },
            names: (basis.labels())
                .map(|label| format!("{}/texture_{label}", phase.name))
                .collect(),
            basis,
            axis,
        })
    }

    fn describe(&self, values: &[f64]) -> Distribution {
        Distribution {
            index: 1.0 + values.iter().map(|c| c * c).sum::<f64>(),
            lowest: self.basis.lowest(values),
        }
    }
}

/// P_l(cos δ) for even l by its recurrence, δ from the scattering vector to the axis, and its slope
/// by 2θ.
fn along(l: usize, [[cos, _], [slope, _]]: [[f64; 2]; 2]) -> [f64; 2] {
    let (mut last, mut now) = ([0.0; 2], [1.0, 0.0]);
    for k in 1..=l {
        let (a, b) = ((2 * k - 1) as f64 / k as f64, (k - 1) as f64 / k as f64);
        let next = [
            a * cos * now[0] - b * last[0],
            a * (now[0] + cos * now[1]) - b * last[1],
        ];
        (last, now) = (now, next);
    }
    [now[0], now[1] * slope]
}

impl Term for Harmonics {
    fn spec(&self) -> Option<TermSpec> {
        Some(self.spec.clone())
    }

    fn texture(&self, values: &[f64]) -> Option<(usize, Distribution)> {
        Some((self.phase, self.describe(values)))
    }

    fn parameters(&self) -> Vec<Parameter> {
        let parameter = |name: &String| Parameter {
            intensity_only: true,
            ..Parameter::new(name, 0.0)
        };
        self.names.iter().map(parameter).collect()
    }

    fn intensity(&self, ray: &Ray, values: &[f64]) -> Option<Effect> {
        if ray.phase != self.phase {
            return None;
        }
        let functions = self.basis.at(ray.hkl, ray.cell);
        let mut value = 1.0;
        let mut by_two_theta = 0.0;
        let mut by_cell = [0.0; 6];
        let mut by_parameters = Vec::with_capacity(values.len());
        let tilt = self.axis.tilt(ray.two_theta);
        for ((component, c), function) in functions.iter().zip(values).zip(&self.basis.functions) {
            let [reach, by_angle] = along(function.l, tilt);
            by_two_theta += c * by_angle * component.value;
            value += c * reach * component.value;
            by_parameters.push(reach * component.value);
            for (total, slope) in by_cell.iter_mut().zip(component.by_cell) {
                *total += c * reach * slope;
            }
        }
        Some(Effect {
            by_wavelength: 0.0,
            value,
            by_two_theta,
            by_cell,
            by_parameters,
        })
    }
}

#[cfg(test)]
mod tests {
    use std::path::Path;

    use super::*;
    use crate::engine::strain::image;
    use crate::engine::strain::tests::laue_classes;
    use crate::engine::terms::tests::RAY;

    const AXES: [TextureAxis; 2] = [TextureAxis::ScatteringVector, TextureAxis::Spindle];
    const INDICES: [[f64; 3]; 6] = [
        [1.0, 2.0, 3.0],
        [5.0, -2.0, 1.0],
        [0.0, 3.0, -4.0],
        [7.0, 7.0, 2.0],
        [0.0, 0.0, 1.0],
        [1.5, 0.27, -1.0],
    ];

    fn phase(file: &str) -> Phase {
        let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/engine/data");
        Phase::from_cif("g", &data.join(file)).unwrap()
    }

    /// Mean over the sphere, exact up to degree 47.
    fn mean(f: &dyn Fn([f64; 3]) -> f64) -> f64 {
        const TURNS: usize = 48;
        let (nodes, weights) = gauss_legendre(24);
        let mut sum = 0.0;
        for (z, w) in nodes.iter().zip(weights) {
            for i in 0..TURNS {
                let (sin, cos) = (2.0 * PI * i as f64 / TURNS as f64).sin_cos();
                let across = (1.0 - z * z).sqrt();
                sum += w / TURNS as f64 * f([across * cos, across * sin, *z]);
            }
        }
        sum
    }

    #[test]
    fn the_harmonics_are_the_usual_ones() {
        let n = [0.48, 0.6, 0.64];
        let [x, y, z] = n;
        let two = harmonics(2, n);
        let r = 5.0_f64.sqrt();
        let expected = [
            r * (1.5 * z * z - 0.5),
            r * 3.0_f64.sqrt() * x * z,
            r * 3.0_f64.sqrt() * y * z,
            r * 3.0_f64.sqrt() / 2.0 * (x * x - y * y),
            r * 3.0_f64.sqrt() * x * y,
        ];
        for (found, expected) in two.iter().zip(expected) {
            assert!((found.value - expected).abs() < 1e-14);
        }
        for l in [4, 9, 20] {
            let sum: f64 = harmonics(l, n).iter().map(|y| y.value * y.value).sum();
            assert!((sum / (2 * l + 1) as f64 - 1.0).abs() < 1e-12, "{l} {sum}");
        }
    }

    /// The number of functions of each degree is the mean over the rotations of the character
    /// 1 + 2 Σ cos kφ of a turn by φ.
    #[test]
    fn every_laue_class_has_its_number_of_functions() {
        for class in laue_classes() {
            let basis = Basis::new(&class.rotations, class.cell, 12);
            println!("{}: {:?}", class.name, basis.labels().collect::<Vec<_>>());
            let mut upto_four = 0;
            for l in (0..=12).step_by(2) {
                let found = basis.functions.iter().filter(|f| f.l == l).count();
                let character = |r: &Rotation| {
                    let m = r.map(|row| row.map(f64::from));
                    let sign = dot(m[0], cross(m[1], m[2]));
                    let cos = 0.5 * (sign * (m[0][0] + m[1][1] + m[2][2]) - 1.0);
                    let angle = cos.clamp(-1.0, 1.0).acos();
                    1.0 + (1..=l).map(|k| 2.0 * (k as f64 * angle).cos()).sum::<f64>()
                };
                let expected = class.rotations.iter().map(character).sum::<f64>()
                    / class.rotations.len() as f64;
                assert!((expected - found as f64).abs() < 1e-9, "{} {l}", class.name);
                if l <= 4 {
                    upto_four += found;
                }
            }
            // The quartic forms on the sphere are the harmonics of degree 0, 2 and 4.
            assert_eq!(upto_four, class.quartics);
        }
    }

    #[test]
    fn the_functions_are_orthonormal() {
        for class in laue_classes() {
            let basis = Basis::new(&class.rotations, class.cell, 8);
            for (i, a) in basis.functions.iter().enumerate() {
                for (j, b) in basis.functions.iter().enumerate() {
                    let product: f64 = match a.l == b.l {
                        true => (a.coefficients.iter().zip(&b.coefficients))
                            .map(|(a, b)| a * b)
                            .sum(),
                        false => 0.0,
                    };
                    let expected = f64::from(i == j);
                    assert!((product - expected).abs() < 1e-12, "{}", class.name);
                }
            }
        }
    }

    /// Also after the cell has changed as far as the symmetry lets it.
    #[test]
    fn the_functions_are_the_same_for_equivalent_reflections() {
        for class in laue_classes() {
            let basis = Basis::new(&class.rotations, class.cell, 12);
            let [a, b, c, alpha, beta, gamma] = class.cell;
            let wider = |angle: f64| match angle == 90.0 || angle == 120.0 {
                true => angle,
                false => angle + 3.0,
            };
            let uniform = a == c;
            let moved = [
                a * 1.1,
                if a == b { b * 1.1 } else { b * 0.95 },
                if uniform { c * 1.1 } else { c },
                wider(alpha),
                wider(beta),
                wider(gamma),
            ];
            for cell in [class.cell, moved] {
                for hkl in INDICES {
                    let own = basis.at(hkl, cell);
                    for rotation in &class.rotations {
                        let other = basis.at(image(hkl, rotation), cell);
                        for (x, y) in own.iter().zip(&other) {
                            assert!((x.value - y.value).abs() < 1e-12, "{} {hkl:?}", class.name);
                        }
                    }
                }
            }
        }
    }

    /// The cubic harmonic x⁴ + y⁴ + z⁴ - 3/5.
    #[test]
    fn the_cubic_function_of_degree_four() {
        let classes = laue_classes();
        let cubic = classes.iter().find(|c| c.name == "m-3m").unwrap();
        let basis = Basis::new(&cubic.rotations, cubic.cell, 4);
        assert_eq!(basis.labels().collect::<Vec<_>>(), ["0_0", "4_0"]);
        let ratio = |hkl: [f64; 3]| {
            let [x, y, z] = hkl;
            let q = x * x + y * y + z * z;
            let quartic = (x.powi(4) + y.powi(4) + z.powi(4)) / (q * q) - 0.6;
            basis.at(hkl, cubic.cell)[1].value / quartic
        };
        let first = ratio([1.0, 0.0, 0.0]);
        assert!(first > 0.0);
        for hkl in INDICES {
            assert!((ratio(hkl) / first - 1.0).abs() < 1e-12, "{hkl:?}");
        }
    }

    #[test]
    fn no_coefficients_leave_the_intensity_exactly() {
        for axis in AXES {
            let texture = Harmonics::new(0, &phase("general.cif"), 8, axis).unwrap();
            let values = vec![0.0; texture.parameters().len()];
            for hkl in INDICES {
                let factor = texture.intensity(&Ray { hkl, ..RAY }, &values).unwrap();
                assert_eq!(factor.value, 1.0);
                assert_eq!(factor.by_cell, [0.0; 6]);
            }
            let none = texture.describe(&values);
            assert_eq!([none.index, none.lowest], [1.0, 1.0]);
        }
    }

    fn some(count: usize) -> Vec<f64> {
        (0..count)
            .map(|i| 0.1 * (1.0 + i as f64 * 2.4).sin())
            .collect()
    }

    #[test]
    fn texture_moves_intensity_and_makes_none() {
        for file in ["general.cif", "corundum.cif", "fluorite.cif", "oblique.cif"] {
            let phase = phase(file);
            let texture = Harmonics::new(0, &phase, 8, TextureAxis::ScatteringVector).unwrap();
            let values = some(texture.names.len());
            let density = |n: [f64; 3]| {
                let functions = texture.basis.evaluate(n, |_, y| y.value);
                1.0 + functions
                    .iter()
                    .zip(&values)
                    .map(|(y, c)| y * c)
                    .sum::<f64>()
            };
            assert!((mean(&density) - 1.0).abs() < 1e-8, "{file}");
            let square = mean(&|n| density(n).powi(2));
            let found = texture.describe(&values);
            assert!((found.index - square).abs() < 1e-8, "{file}");
        }
    }

    /// The density at right angles to the scattering vector is the mean over the turns of the
    /// texture axis about it.
    #[test]
    fn a_capillary_sees_the_mean_around_the_normal() {
        const TURNS: usize = 64;
        let phase = phase("general.cif");
        let [plate, capillary] = AXES.map(|axis| Harmonics::new(0, &phase, 8, axis).unwrap());
        let values = some(plate.names.len());
        for hkl in INDICES {
            let n = plate.basis.frame.direction(hkl, RAY.cell).unit;
            let other = if n[2].abs() < 0.9 {
                [0.0, 0.0, 1.0]
            } else {
                [1.0, 0.0, 0.0]
            };
            let side = cross(n, other);
            let side = side.map(|x| x / dot(side, side).sqrt());
            let third = cross(n, side);
            let turns = (0..TURNS).map(|i| {
                let (sin, cos) = (2.0 * PI * i as f64 / TURNS as f64).sin_cos();
                let at = std::array::from_fn(|i| cos * side[i] + sin * third[i]);
                let functions = plate.basis.evaluate(at, |_, y| y.value);
                1.0 + functions
                    .iter()
                    .zip(&values)
                    .map(|(y, c)| y * c)
                    .sum::<f64>()
            });
            let expected = turns.sum::<f64>() / TURNS as f64;
            let ray = Ray { hkl, ..RAY };
            let found = capillary.intensity(&ray, &values).unwrap().value;
            assert!(
                (found - expected).abs() < 1e-12,
                "{hkl:?} {found} {expected}"
            );
        }
    }

    #[test]
    fn a_negative_distribution_is_found() {
        let texture =
            Harmonics::new(0, &phase("corundum.cif"), 2, TextureAxis::ScatteringVector).unwrap();
        assert_eq!(texture.names, ["g/texture_2_0"]);
        // 1 + C √5 (3 cos² χ - 1) / 2 reaches zero at χ = 90° for C = 2/√5.
        let limit = 2.0 / 5.0_f64.sqrt();
        for (c, negative) in [(limit * (1.0 - 1e-6), false), (limit * (1.0 + 1e-6), true)] {
            let found = texture.describe(&[c]);
            assert_eq!(found.is_negative(), negative, "{found:?}");
            assert!((found.index - 1.0 - c * c).abs() < 1e-12);
        }
    }

    #[test]
    fn texture_matches_finite_differences() {
        const STEP: f64 = 1.0e-4;
        for (file, cell) in [
            ("general.cif", RAY.cell),
            ("oblique.cif", [4.0, 5.0, 6.0, 80.0, 100.0, 95.0]),
            ("corundum.cif", [4.7, 4.7, 13.0, 90.0, 90.0, 120.0]),
        ] {
            for axis in AXES {
                let texture = Harmonics::new(0, &phase(file), 8, axis).unwrap();
                let values = some(texture.names.len());
                let at = |cell: [f64; 6], values: &[f64]| {
                    texture.intensity(&Ray { cell, ..RAY }, values).unwrap()
                };
                let here = at(cell, &values);
                let compare = |what: &str, analytic: f64, moved: &dyn Fn(f64) -> f64| {
                    let numeric = (8.0 * (moved(STEP) - moved(-STEP))
                        - (moved(2.0 * STEP) - moved(-2.0 * STEP)))
                        / (12.0 * STEP);
                    let limit = 1e-6 * analytic.abs().max(1e-3);
                    let off = analytic - numeric;
                    assert!(off.abs() < limit, "{file} {what} {analytic} {numeric}");
                };
                for i in 0..values.len() {
                    compare(&texture.names[i], here.by_parameters[i], &|step| {
                        let mut values = values.clone();
                        values[i] += step;
                        at(cell, &values).value
                    });
                }
                for i in 0..6 {
                    compare(&format!("cell {i}"), here.by_cell[i], &|step| {
                        let mut cell = cell;
                        cell[i] += step;
                        at(cell, &values).value
                    });
                }
            }
        }
    }

    #[test]
    fn an_odd_or_too_high_order_is_refused() {
        for order in [0, 1, 7, 22] {
            let axis = TextureAxis::ScatteringVector;
            assert!(Harmonics::new(0, &phase("general.cif"), order, axis).is_err());
        }
    }
}
