//! Small dense linear systems.

/// The inverse of a symmetric positive matrix, by rows; `None` if it is not one.
pub fn invert(matrix: &[f64], n: usize) -> Option<Vec<f64>> {
    let scale: Vec<f64> = (0..n).map(|i| matrix[i * n + i].sqrt()).collect();
    if scale.iter().any(|s| !(*s > 0.0 && s.is_finite())) {
        return None;
    }
    let mut lower = vec![0.0; n * n];
    for i in 0..n {
        for j in 0..=i {
            let mut sum = matrix[i * n + j] / (scale[i] * scale[j]);
            for k in 0..j {
                sum -= lower[i * n + k] * lower[j * n + k];
            }
            if i == j {
                if sum < 1.0e-13 {
                    return None;
                }
                lower[i * n + i] = sum.sqrt();
            } else {
                lower[i * n + j] = sum / lower[j * n + j];
            }
        }
    }
    let mut inverse = vec![0.0; n * n];
    for column in 0..n {
        let mut x = vec![0.0; n];
        for i in column..n {
            let mut sum = if i == column { 1.0 } else { 0.0 };
            for k in column..i {
                sum -= lower[i * n + k] * x[k];
            }
            x[i] = sum / lower[i * n + i];
        }
        for i in (0..n).rev() {
            for k in i + 1..n {
                x[i] -= lower[k * n + i] * x[k];
            }
            x[i] /= lower[i * n + i];
        }
        for i in 0..n {
            inverse[i * n + column] = x[i] / (scale[i] * scale[column]);
        }
    }
    Some(inverse)
}

pub fn times(matrix: &[f64], vector: &[f64]) -> Vec<f64> {
    let rows = matrix.chunks_exact(vector.len());
    rows.map(|row| row.iter().zip(vector).map(|(a, b)| a * b).sum())
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_matrix_times_its_inverse_is_one() {
        let matrix = [4.0e6, 1.0e3, 2.0, 1.0e3, 3.0, 0.001, 2.0, 0.001, 5.0e-5];
        let inverse = invert(&matrix, 3).unwrap();
        for column in 0..3 {
            let unit: Vec<f64> = (0..3).map(|row| inverse[row * 3 + column]).collect();
            for (row, value) in times(&matrix, &unit).into_iter().enumerate() {
                let expected = if row == column { 1.0 } else { 0.0 };
                assert!((value - expected).abs() < 1.0e-6, "{row} {column} {value}");
            }
        }
        assert!(invert(&[1.0, 1.0, 1.0, 1.0], 2).is_none());
    }
}
