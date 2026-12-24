//! Three by three.

pub type Vector = [f64; 3];
pub type Matrix = [Vector; 3];

pub fn times(m: &Matrix, v: Vector) -> Vector {
    m.map(|row| (0..3).map(|i| row[i] * v[i]).sum())
}

pub fn product(a: &Matrix, b: &Matrix) -> Matrix {
    a.map(|row| std::array::from_fn(|k| (0..3).map(|j| row[j] * b[j][k]).sum()))
}

pub fn transposed(m: &Matrix) -> Matrix {
    std::array::from_fn(|i| std::array::from_fn(|j| m[j][i]))
}

pub fn determinant(m: &Matrix) -> f64 {
    let minor = |j: usize, k: usize| m[1][j] * m[2][k] - m[1][k] * m[2][j];
    m[0][0] * minor(1, 2) - m[0][1] * minor(0, 2) + m[0][2] * minor(0, 1)
}

/// Of a matrix that has one.
pub fn inverse(m: &Matrix) -> Matrix {
    let det = determinant(m);
    std::array::from_fn(|i| {
        std::array::from_fn(|j| {
            let [a, b] = [(j + 1) % 3, (j + 2) % 3];
            let [c, d] = [(i + 1) % 3, (i + 2) % 3];
            (m[a][c] * m[b][d] - m[a][d] * m[b][c]) / det
        })
    })
}

pub fn real(m: &[[i32; 3]; 3]) -> Matrix {
    m.map(|row| row.map(f64::from))
}

/// a·a, a·b and so on of the axes.
pub fn metric([a, b, c, alpha, beta, gamma]: [f64; 6]) -> Matrix {
    // Exact for right angles, where the cosine of a rounded π/2 is not.
    let cosine = |angle: f64| match angle {
        90.0 => 0.0,
        _ => angle.to_radians().cos(),
    };
    let [d, e, f] = [
        b * c * cosine(alpha),
        a * c * cosine(beta),
        a * b * cosine(gamma),
    ];
    [[a * a, f, e], [f, b * b, d], [e, d, c * c]]
}

pub fn cell(metric: &Matrix) -> [f64; 6] {
    let [a, b, c] = [0, 1, 2].map(|i| metric[i][i].sqrt());
    let angle = |cosine: f64| match cosine.abs() < 1.0e-14 {
        true => 90.0,
        false => cosine.acos().to_degrees(),
    };
    [
        a,
        b,
        c,
        angle(metric[1][2] / (b * c)),
        angle(metric[0][2] / (a * c)),
        angle(metric[0][1] / (a * b)),
    ]
}
