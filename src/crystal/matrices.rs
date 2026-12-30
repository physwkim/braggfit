//! Products, inverses and eigenvectors of matrices of three rows.

use std::fmt::{Result as Written, Write};

use nalgebra::Matrix3;
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};

use crate::crystal::input::{self, fraction, rows};
use crate::crystal::lattice::{Matrix, Vector, determinant, inverse, product, transposed};
use crate::crystal::{CrystalError, refuse};

#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct AskMatrices {
    /// Multiplied as they stand, the first on the left. Each row by row as "0 1 0; 1 0 0; 0 0 -1",
    /// or by a name: "I", "-I", axes as "b a -c" or "a+b -1/2a c", or two lattices of P A B C I F
    /// R_obv R_rev as "P F", which takes the axes of the first to a cell of the second.
    pub matrices: Vec<String>,
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Matrices {
    pub matrices: Vec<Matrix>,
    pub product: Matrix,
    pub determinant: f64,
    pub trace: f64,
    pub transposed: Matrix,
    /// `None` when the determinant is 0.
    pub inverse: Option<Matrix>,
    /// Real and imaginary part.
    pub eigenvalues: Vec<[f64; 2]>,
    /// Columns v with M v = λ v, each of length 1, for the real eigenvalues.
    pub eigenvectors: Vec<Eigenvector>,
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Eigenvector {
    pub eigenvalue: f64,
    pub vector: Vector,
}

/// A double root of a rounded matrix comes apart by about the root of its rounding.
const SAME: f64 = 1.0e-6;

pub fn matrices(asked: &AskMatrices) -> Result<Matrices, CrystalError> {
    let read = asked.matrices.iter().map(|own| input::matrix(own));
    let read = read.collect::<Result<Vec<_>, _>>();
    let read = read.map_err(CrystalError::Refused)?;
    let Some(all) = read.iter().copied().reduce(|a, b| product(&a, &b)) else {
        return refuse("no matrix");
    };
    let size = all.iter().flatten().fold(0.0_f64, |a, v| a.max(v.abs()));
    let det = determinant(&all);
    let own = Matrix3::from_fn(|i, j| all[i][j]);
    let near = SAME * size;
    let clean = |v: f64| if v.abs() < near { 0.0 } else { v };
    let roots = own.complex_eigenvalues();
    let mut eigenvalues: Vec<_> = roots.iter().map(|v| [clean(v.re), clean(v.im)]).collect();
    eigenvalues.sort_by(|a, b| a[0].total_cmp(&b[0]).then(a[1].total_cmp(&b[1])));
    let mut distinct: Vec<f64> = Vec::new();
    for [value, imaginary] in &eigenvalues {
        if *imaginary == 0.0 && distinct.iter().all(|own| (own - value).abs() > near) {
            distinct.push(*value);
        }
    }
    let mut eigenvectors = Vec::new();
    for eigenvalue in distinct {
        let parts = (own - Matrix3::identity() * eigenvalue).svd(false, true);
        let turned = parts.v_t.expect("it was asked for");
        for i in (0..3).filter(|&i| parts.singular_values[i] <= near) {
            let row: Vector = std::array::from_fn(|j| turned[(i, j)]);
            let largest = row.into_iter().max_by(|a, b| a.abs().total_cmp(&b.abs()));
            let sign = largest.map_or(1.0, f64::signum);
            eigenvectors.push(Eigenvector {
                eigenvalue,
                vector: row.map(|v| if v.abs() < 1.0e-9 { 0.0 } else { sign * v }),
            });
        }
    }
    Ok(Matrices {
        matrices: read,
        product: all,
        determinant: det,
        trace: all[0][0] + all[1][1] + all[2][2],
        transposed: transposed(&all),
        inverse: (det.abs() > 1.0e-12 * size.powi(3)).then(|| inverse(&all)),
        eigenvalues,
        eigenvectors,
    })
}

impl Matrices {
    pub(crate) fn write(&self, text: &mut String) -> Written {
        if self.matrices.len() > 1 {
            for own in &self.matrices {
                writeln!(text, "matrix      {}", rows(own))?;
            }
        }
        writeln!(text, "product     {}", rows(&self.product))?;
        writeln!(text, "determinant {}", fraction(self.determinant))?;
        writeln!(text, "trace       {}", fraction(self.trace))?;
        writeln!(text, "transposed  {}", rows(&self.transposed))?;
        match &self.inverse {
            Some(own) => writeln!(text, "inverse     {}", rows(own))?,
            None => writeln!(text, "inverse     none")?,
        }
        for [value, imaginary] in &self.eigenvalues {
            match *imaginary == 0.0 {
                true => writeln!(text, "eigenvalue  {value:.6}")?,
                false => writeln!(text, "eigenvalue  {value:.6} {imaginary:+.6} i")?,
            }
        }
        for own in &self.eigenvectors {
            let [x, y, z] = own.vector;
            let value = own.eigenvalue;
            writeln!(text, "eigenvector {x:.6} {y:.6} {z:.6} of {value:.6}")?;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn of(all: &[&str]) -> Matrices {
        let matrices = all.iter().map(|own| (*own).to_owned()).collect();
        matrices_of(matrices)
    }

    fn matrices_of(matrices: Vec<String>) -> Matrices {
        super::matrices(&AskMatrices { matrices }).unwrap()
    }

    #[test]
    fn the_first_matrix_stands_on_the_left() {
        let own = of(&["0 1 0; 1 0 0; 0 0 1", "1 2 3; 4 5 6; 7 8 10"]);
        assert_eq!(rows(&own.product), "4 5 6; 1 2 3; 7 8 10");
        assert!((own.determinant - 3.0).abs() < 1.0e-9 && own.trace == 16.0);
        let back = product(&own.product, &own.inverse.unwrap());
        assert_eq!(rows(&back), "1 0 0; 0 1 0; 0 0 1");
        assert_eq!(of(&["1 2 3; 2 4 6; 0 0 1"]).inverse, None);
    }

    #[test]
    fn eigenvectors_belong_to_their_eigenvalues() {
        let axis = of(&["0 0 1; 1 0 0; 0 1 0"]);
        let [first, _, last] = axis.eigenvalues[..] else {
            panic!("three")
        };
        assert!((first[0] + 0.5).abs() < 1.0e-9 && (last[0] - 1.0).abs() < 1.0e-9);
        assert!((first[1].abs() - 0.75_f64.sqrt()).abs() < 1.0e-9);
        let [only] = &axis.eigenvectors[..] else {
            panic!("one is real")
        };
        assert!(
            only.vector
                .iter()
                .all(|v| (v - 1.0 / 3.0_f64.sqrt()).abs() < 1.0e-9)
        );
        for (text, count) in [
            ("2 1 0; 1 2 0; 0 0 3", 3),
            ("-1 0 0; 0 -1 0; 0 0 1", 3),
            ("1 1 0; 0 1 0; 0 0 1", 2),
            ("0 0 0; 0 0 0; 0 0 0", 3),
        ] {
            let own = of(&[text]);
            assert_eq!(own.eigenvectors.len(), count, "{text}");
            for found in &own.eigenvectors {
                let image = crate::crystal::lattice::times(&own.product, found.vector);
                let off = (0..3).map(|i| image[i] - found.eigenvalue * found.vector[i]);
                assert!(off.into_iter().all(|v| v.abs() < 1.0e-6), "{text}");
            }
        }
    }

    #[test]
    fn what_is_no_matrix_is_refused() {
        for asked in [vec![], vec!["1 2 3".to_owned()], vec!["P X".to_owned()]] {
            assert!(super::matrices(&AskMatrices { matrices: asked }).is_err());
        }
    }
}
