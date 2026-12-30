//! The cell and its axes out of the orientation matrix of a diffractometer.

use std::fmt::{Result as Written, Write};

use schemars::JsonSchema;
use serde::{Deserialize, Serialize};

use crate::crystal::lattice::{Matrix, Vector, cell, determinant, inverse, product, transposed};
use crate::crystal::{CrystalError, refuse};

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct AskOrientation {
    /// By rows, so that a*, b* and c* are its columns.
    pub ub: Matrix,
    /// a*, b* and c* are the rows instead.
    #[serde(default)]
    pub transposed: bool,
    /// Lengths in it are multiplied by this: 1 for Å⁻¹ (the default), 2π where a* = 2π/a, and the
    /// wavelength in Å where it is in units of 1/λ.
    #[serde(default)]
    pub multiplied_by: Option<f64>,
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Orientation {
    /// a b c α β γ, Å and degrees.
    pub cell: [f64; 6],
    pub volume: f64,
    pub reciprocal_cell: [f64; 6],
    pub right_handed: bool,
    /// a, b and c along the axes of the diffractometer, Å.
    pub axes: Matrix,
    /// The turn alone: B from the cell, with x along a* and z along c, turned to the UB given.
    pub u: Matrix,
}

pub fn orientation(asked: &AskOrientation) -> Result<Orientation, CrystalError> {
    let by = asked.multiplied_by.unwrap_or(1.0);
    if !(by.is_finite() && by > 0.0) {
        return refuse(format!("a UB matrix is not multiplied by {by}"));
    }
    let ub = match asked.transposed {
        true => transposed(&asked.ub),
        false => asked.ub,
    }
    .map(|row| row.map(|v| v / by));
    let columns = transposed(&ub);
    let lengths: f64 = columns.iter().map(|own| length(*own)).product();
    let det = determinant(&ub);
    if !det.is_finite() || det.abs() <= 1.0e-6 * lengths {
        return refuse("the columns of the UB matrix lie in one plane");
    }
    let axes = inverse(&ub);
    let reciprocal_cell = cell(&product(&columns, &ub));
    let found = cell(&product(&axes, &transposed(&axes)));
    let [a, b, c, _, beta, gamma] = reciprocal_cell;
    let alpha = found[3].to_radians();
    let (beta, gamma) = (beta.to_radians(), gamma.to_radians());
    let standard = [
        [a, b * gamma.cos(), c * beta.cos()],
        [0.0, b * gamma.sin(), -c * beta.sin() * alpha.cos()],
        [0.0, 0.0, 1.0 / found[2]],
    ];
    Ok(Orientation {
        cell: found,
        volume: 1.0 / det.abs(),
        reciprocal_cell,
        right_handed: det > 0.0,
        axes,
        u: product(&ub, &inverse(&standard)),
    })
}

fn length(v: Vector) -> f64 {
    v.iter().map(|x| x * x).sum::<f64>().sqrt()
}

impl Orientation {
    pub(crate) fn write(&self, text: &mut String) -> Written {
        let [a, b, c, alpha, beta, gamma] = self.cell;
        writeln!(
            text,
            "cell   {a:.5} {b:.5} {c:.5} Å  {alpha:.4} {beta:.4} {gamma:.4}°"
        )?;
        writeln!(text, "volume {:.4} Å³", self.volume)?;
        let [a, b, c, alpha, beta, gamma] = self.reciprocal_cell;
        writeln!(
            text,
            "a* b* c*  {a:.6} {b:.6} {c:.6} Å⁻¹\nα* β* γ*  {alpha:.4} {beta:.4} {gamma:.4}°"
        )?;
        // No minus before a zero.
        let clean = |row: Vector| row.map(|v| if v.abs() < 5.0e-7 { 0.0 } else { v });
        for (name, [x, y, z]) in ["a", "b", "c"].iter().zip(self.axes.map(clean)) {
            writeln!(text, "{name}  {x:>11.5} {y:>11.5} {z:>11.5} Å")?;
        }
        for [x, y, z] in self.u.map(clean) {
            writeln!(text, "U  {x:>11.6} {y:>11.6} {z:>11.6}")?;
        }
        if !self.right_handed {
            writeln!(text, "the axes are left-handed")?;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::crystal::lattice::metric;

    fn near(a: &[f64], b: &[f64]) {
        assert!(
            a.iter().zip(b).all(|(a, b)| (a - b).abs() < 1.0e-8),
            "{a:?} {b:?}"
        );
    }

    #[test]
    fn a_turned_triclinic_cell_comes_back() {
        let own = [5.0, 7.0, 11.0, 80.0, 95.0, 105.0];
        let [a, b, c, alpha, beta, gamma] = own;
        let [alpha, beta, gamma] = [alpha, beta, gamma].map(f64::to_radians);
        let y = (alpha.cos() - beta.cos() * gamma.cos()) / gamma.sin();
        let rest = (1.0 - beta.cos().powi(2) - y * y).sqrt();
        let axes = [
            [a, 0.0, 0.0],
            [b * gamma.cos(), b * gamma.sin(), 0.0],
            [c * beta.cos(), c * y, c * rest],
        ];
        near(
            &product(&axes, &transposed(&axes)).concat(),
            &metric(own).unwrap().concat(),
        );
        let turn = [[0.0, -0.8, 0.6], [1.0, 0.0, 0.0], [0.0, 0.6, 0.8]];
        let ub = product(&turn, &inverse(&axes));
        let asked = AskOrientation {
            ub,
            transposed: false,
            multiplied_by: None,
        };
        let found = orientation(&asked).unwrap();
        near(&found.cell, &own);
        assert!(found.right_handed);
        near(
            &product(&found.u, &transposed(&found.u)).concat(),
            &[1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0],
        );
        near(&[determinant(&found.u)], &[1.0]);
        let scaled = AskOrientation {
            ub: transposed(&ub).map(|row| row.map(|v| -0.71 * v)),
            transposed: true,
            multiplied_by: Some(0.71),
        };
        let other = orientation(&scaled).unwrap();
        near(&other.cell, &own);
        assert!(!other.right_handed);
        let flat = AskOrientation {
            ub: [[1.0, 2.0, 3.0]; 3],
            ..asked
        };
        assert!(orientation(&flat).is_err());
    }
}
