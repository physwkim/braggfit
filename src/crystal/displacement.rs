//! Displacement parameters as U, B and β, with the axes of their ellipsoid.

use std::f64::consts::PI;
use std::fmt::{Result as Written, Write};

use nalgebra::{Matrix3, SymmetricEigen};
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};

use crate::crystal::calculate::Named;
use crate::crystal::geometry::refused;
use crate::crystal::lattice::{
    Matrix, Vector, inverse, metric, product, times, transposed, unit_cell,
};
use crate::crystal::{CrystalError, refuse};

#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
pub enum Displacement {
    /// Å²
    #[default]
    U,
    /// 8π² U, Å²
    B,
    /// exp(−(β11 h² + … + 2 β12 h k + …))
    Beta,
}

impl Named for Displacement {
    const ALL: &'static [(&'static str, Self)] =
        &[("u", Self::U), ("b", Self::B), ("beta", Self::Beta)];
}

#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct AskDisplacements {
    /// What the values are. A single β does not exist.
    #[serde(default)]
    pub kind: Displacement,
    /// Each one number, or six in the order 11 22 33 12 13 23.
    pub values: Vec<Vec<f64>>,
    /// The six are in the order 11 22 33 23 13 12, as SHELXL has them; the answer keeps to 12 13 23.
    #[serde(default)]
    pub shelx: bool,
    /// a b c α β γ, Å and degrees. Six values need it; one gives six with it.
    #[serde(default)]
    pub cell: Option<[f64; 6]>,
}

/// In the order 11 22 33 12 13 23.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Tensor {
    pub u: [f64; 6],
    pub b: [f64; 6],
    pub beta: [f64; 6],
    /// The mean square displacements along the axes of the ellipsoid, Å², the smallest first.
    pub mean_squares: Vector,
    /// The directions of these axes as u v w, each 1 Å long.
    pub axes: [Vector; 3],
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Displaced {
    /// A third of the sum of the three mean squares, Å².
    pub u_eq: f64,
    pub b_eq: f64,
    pub tensor: Option<Tensor>,
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Displacements {
    pub displacements: Vec<Displaced>,
}

const PLACES: [[usize; 2]; 6] = [[0, 0], [1, 1], [2, 2], [0, 1], [0, 2], [1, 2]];

fn six(own: impl Fn(usize, usize) -> f64) -> [f64; 6] {
    PLACES.map(|[i, j]| own(i, j))
}

struct Axes {
    /// Fractions to Å.
    direct: Matrix,
    /// The lengths of a*, b* and c*, Å⁻¹.
    lengths: Vector,
}

impl Axes {
    fn new(cell: [f64; 6]) -> Result<Self, CrystalError> {
        let back = inverse(&metric(cell)?);
        Ok(Self {
            direct: unit_cell(cell).geometry().map_err(refused)?.direct_basis,
            lengths: std::array::from_fn(|i| back[i][i].sqrt()),
        })
    }

    /// Mean squares in Å along axes at right angles, over fractions of the cell.
    fn of(&self, mean: &Matrix) -> Tensor {
        let long = &self.lengths;
        let u = six(|i, j| mean[i][j] / (long[i] * long[j]));
        let turned = product(&self.direct, &product(mean, &transposed(&self.direct)));
        let found = SymmetricEigen::new(Matrix3::from_fn(|i, j| turned[i][j]));
        let mut order = [0, 1, 2];
        order.sort_by(|&i, &j| found.eigenvalues[i].total_cmp(&found.eigenvalues[j]));
        let back = inverse(&self.direct);
        Tensor {
            u,
            b: u.map(|own| 8.0 * PI * PI * own),
            beta: six(|i, j| 2.0 * PI * PI * mean[i][j]),
            mean_squares: order.map(|n| found.eigenvalues[n]),
            axes: order.map(|n| times(&back, found.eigenvectors.column(n).into_owned().into())),
        }
    }
}

pub fn displacements(asked: &AskDisplacements) -> Result<Displacements, CrystalError> {
    if asked.values.is_empty() {
        return refuse("no values: give one number, or six in the order 11 22 33 12 13 23");
    }
    let axes = asked.cell.map(Axes::new).transpose()?;
    let of_one = |own: f64| -> Result<Displaced, CrystalError> {
        let u_eq = match asked.kind {
            Displacement::U => own,
            Displacement::B => own / (8.0 * PI * PI),
            Displacement::Beta => return refuse("β has six values: 11 22 33 12 13 23"),
        };
        let tensor = match (&axes, asked.cell) {
            (Some(axes), Some(cell)) => {
                let back = inverse(&metric(cell)?);
                Some(axes.of(&back.map(|row| row.map(|v| v * u_eq))))
            }
            _ => None,
        };
        Ok(Displaced {
            u_eq,
            b_eq: 8.0 * PI * PI * u_eq,
            tensor,
        })
    };
    let of_six = |mut own: [f64; 6]| -> Result<Displaced, CrystalError> {
        let Some(axes) = &axes else {
            return refuse("six values need the cell");
        };
        if asked.shelx {
            own.swap(3, 5);
        }
        let mut mean = Matrix::default();
        for ([i, j], v) in PLACES.into_iter().zip(own) {
            let long = axes.lengths[i] * axes.lengths[j];
            let v = match asked.kind {
                Displacement::U => v * long,
                Displacement::B => v * long / (8.0 * PI * PI),
                Displacement::Beta => v / (2.0 * PI * PI),
            };
            mean[i][j] = v;
            mean[j][i] = v;
        }
        let tensor = axes.of(&mean);
        let u_eq = tensor.mean_squares.iter().sum::<f64>() / 3.0;
        Ok(Displaced {
            u_eq,
            b_eq: 8.0 * PI * PI * u_eq,
            tensor: Some(tensor),
        })
    };
    let found = asked.values.iter().map(|own| match own[..] {
        [own] => of_one(own),
        [a, b, c, d, e, f] => of_six([a, b, c, d, e, f]),
        _ => refuse(format!("{} values are neither one nor six", own.len())),
    });
    Ok(Displacements {
        displacements: found.collect::<Result<_, _>>()?,
    })
}

impl Displacements {
    pub fn write(&self, text: &mut String) -> Written {
        for (n, own) in self.displacements.iter().enumerate() {
            if n > 0 {
                writeln!(text)?;
            }
            writeln!(text, "U {:.5} Å²   B {:.4} Å²", own.u_eq, own.b_eq)?;
            let Some(tensor) = &own.tensor else {
                continue;
            };
            let head = ["11", "22", "33", "12", "13", "23"].map(|own| format!("{own:>9}"));
            writeln!(text, "   {}", head.concat())?;
            for (name, own, places) in [
                ("U", &tensor.u, 5),
                ("B", &tensor.b, 4),
                ("β", &tensor.beta, 6),
            ] {
                let own = own.map(|v| format!("{v:9.places$}"));
                writeln!(text, "{name}  {}", own.concat())?;
            }
            writeln!(text, "along    u        v        w     r.m.s. (Å)")?;
            for (square, [u, v, w]) in tensor.mean_squares.iter().zip(tensor.axes) {
                let long = match *square >= 0.0 {
                    true => format!("{:.4}", square.sqrt()),
                    false => "–".into(),
                };
                writeln!(text, "   {u:8.4} {v:8.4} {w:8.4}   {long}")?;
            }
            if tensor.mean_squares[0] <= 0.0 {
                writeln!(text, "no ellipsoid: a mean square is not above zero")?;
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::crystal::lattice::length;

    const SKEW: [f64; 6] = [5.0, 6.0, 7.0, 80.0, 100.0, 95.0];

    fn found(kind: Displacement, values: &[f64], cell: Option<[f64; 6]>) -> Displaced {
        let asked = AskDisplacements {
            kind,
            values: vec![values.to_vec()],
            shelx: false,
            cell,
        };
        displacements(&asked).unwrap().displacements.remove(0)
    }

    fn close(a: &[f64], b: &[f64]) {
        assert_eq!(a.len(), b.len());
        for (a, b) in a.iter().zip(b) {
            assert!((a - b).abs() < 1.0e-10, "{a} is not {b}");
        }
    }

    #[test]
    fn the_three_kinds_come_back_to_each_other() {
        let given = [0.01, 0.02, 0.03, 0.002, -0.001, 0.004];
        let own = found(Displacement::U, &given, Some(SKEW));
        let tensor = own.tensor.clone().unwrap();
        close(&tensor.u, &given);
        for (kind, values) in [
            (Displacement::B, tensor.b),
            (Displacement::Beta, tensor.beta),
        ] {
            let back = found(kind, &values, Some(SKEW));
            close(&back.tensor.unwrap().u, &given);
            close(&[back.u_eq], &[own.u_eq]);
        }
        let shelx = AskDisplacements {
            values: vec![vec![0.01, 0.02, 0.03, 0.004, -0.001, 0.002]],
            shelx: true,
            cell: Some(SKEW),
            ..AskDisplacements::default()
        };
        let back = displacements(&shelx).unwrap().displacements.remove(0);
        close(&back.tensor.unwrap().u, &given);
    }

    /// The exponent of a reflection along an axis of the ellipsoid is −2π² q² of its mean square.
    #[test]
    fn beta_damps_along_an_axis_by_its_mean_square() {
        let given = [0.01, 0.02, 0.03, 0.002, -0.001, 0.004];
        let tensor = found(Displacement::U, &given, Some(SKEW)).tensor.unwrap();
        let metric = metric(SKEW).unwrap();
        for (square, axis) in tensor.mean_squares.iter().zip(tensor.axes) {
            close(&[length(&metric, axis)], &[1.0]);
            let hkl = times(&metric, axis);
            let terms = PLACES.iter().zip(tensor.beta).map(|(&[i, j], own)| {
                let times = if i == j { 1.0 } else { 2.0 };
                times * own * hkl[i] * hkl[j]
            });
            close(&[terms.sum()], &[2.0 * PI * PI * square]);
        }
    }

    #[test]
    fn one_value_is_a_sphere() {
        let own = found(Displacement::B, &[0.8], Some(SKEW));
        close(&[own.u_eq], &[0.8 / (8.0 * PI * PI)]);
        let tensor = own.tensor.unwrap();
        close(&tensor.mean_squares, &[own.u_eq; 3]);
        close(&tensor.b[..3], &[0.8; 3]);
        assert_eq!(found(Displacement::U, &[0.01], None).tensor, None);
        for (kind, values, cell) in [
            (Displacement::Beta, vec![0.1], Some(SKEW)),
            (Displacement::U, vec![0.1; 6], None),
            (Displacement::U, vec![0.1; 5], Some(SKEW)),
        ] {
            let asked = AskDisplacements {
                kind,
                values: vec![values],
                shelx: false,
                cell,
            };
            assert!(displacements(&asked).is_err());
        }
    }
}
