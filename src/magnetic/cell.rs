use crate::magnetic::Error;

pub(crate) type Matrix = [[f64; 3]; 3];

#[derive(Clone)]
pub(crate) struct Cell {
    pub lengths: [f64; 3],
    pub metric: Matrix,
    pub reciprocal: Matrix,
    /// By a, b, c (Å) and α, β, γ (degrees).
    pub metric_derivatives: [Matrix; 6],
    pub reciprocal_derivatives: [Matrix; 6],
}

impl Cell {
    pub fn new(parameters: [f64; 6]) -> Result<Self, Error> {
        let refuse = || Error::Cell(parameters);
        let lengths = [parameters[0], parameters[1], parameters[2]];
        let angles = [parameters[3], parameters[4], parameters[5]].map(f64::to_radians);
        if parameters.iter().any(|p| !p.is_finite() || *p <= 0.0) {
            return Err(refuse());
        }
        // cosines[i][j] is that of the angle between axes i and j.
        let opposite = |i: usize, j: usize| 3 - i - j;
        let cosine = |i: usize, j: usize| {
            if i == j {
                1.0
            } else {
                angles[opposite(i, j)].cos()
            }
        };
        let metric = matrix(|i, j| lengths[i] * lengths[j] * cosine(i, j));
        let determinant = determinant(&metric);
        let volume_of_box: f64 = lengths.iter().map(|l| l * l).product();
        if determinant <= 1.0e-9 * volume_of_box {
            return Err(refuse());
        }
        let reciprocal = matrix(|i, j| cofactor(&metric, j, i) / determinant);
        let metric_derivatives = std::array::from_fn(|p| {
            matrix(|i, j| {
                if p < 3 {
                    let count = f64::from(u8::from(i == p) + u8::from(j == p));
                    count * metric[i][j] / lengths[p]
                } else if i != j && opposite(i, j) == p - 3 {
                    -lengths[i] * lengths[j] * angles[p - 3].sin() * 1.0f64.to_radians()
                } else {
                    0.0
                }
            })
        });
        let reciprocal_derivatives = metric_derivatives.map(|d: Matrix| {
            let product = multiply(&multiply(&reciprocal, &d), &reciprocal);
            matrix(|i, j| -product[i][j])
        });
        Ok(Self {
            lengths,
            metric,
            reciprocal,
            metric_derivatives,
            reciprocal_derivatives,
        })
    }

    /// 1/d².
    pub fn inverse_square(&self, q: [f64; 3]) -> f64 {
        form(&self.reciprocal, q)
    }
}

pub(crate) fn matrix(entry: impl Fn(usize, usize) -> f64) -> Matrix {
    std::array::from_fn(|i| std::array::from_fn(|j| entry(i, j)))
}

pub(crate) fn multiply(a: &Matrix, b: &Matrix) -> Matrix {
    matrix(|i, j| (0..3).map(|m| a[i][m] * b[m][j]).sum())
}

/// v·M·v.
pub(crate) fn form(m: &Matrix, v: [f64; 3]) -> f64 {
    dot(v, apply(m, v))
}

pub(crate) fn apply(m: &Matrix, v: [f64; 3]) -> [f64; 3] {
    m.map(|row| dot(row, v))
}

pub(crate) fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cofactor(m: &Matrix, i: usize, j: usize) -> f64 {
    let at = |a: usize, b: usize| m[(i + a) % 3][(j + b) % 3];
    at(1, 1) * at(2, 2) - at(1, 2) * at(2, 1)
}

pub(crate) fn determinant(m: &Matrix) -> f64 {
    (0..3).map(|j| m[0][j] * cofactor(m, 0, j)).sum()
}
