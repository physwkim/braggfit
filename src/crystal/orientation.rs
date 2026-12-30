//! Twin laws from how the domains of one crystal were found to lie on a diffractometer.

use std::fmt::Write as _;

use schemars::JsonSchema;
use serde::{Deserialize, Serialize};

use crate::crystal::input::rows;
use crate::crystal::lattice::{
    Matrix, Vector, cell, determinant, inverse, metric, product, times, transposed,
};
use crate::crystal::{CrystalError, refuse};

/// What the matrix of a domain is.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
pub enum Given {
    /// The UB matrix, which takes h k l as a column to a place in the frame of the diffractometer.
    Ub,
    /// a, b, c of the cell of the indices, each a row, in the axes of a smaller cell that all
    /// domains share.
    Supercell,
    /// The directions of a, b, c, each a row, in one frame of right angles; of any length.
    Axes,
}

/// The domains of a crystal, the one that the indices are of first.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Orientations {
    pub given: Given,
    /// Row by row.
    pub domains: Vec<Matrix>,
    /// Å and degrees: of the crystal for `axes`, which needs it, and of the smaller cell for
    /// `supercell`, where it tells the angles. A `ub` has its own.
    #[serde(default)]
    pub cell: Option<[f64; 6]>,
    /// Turns h k l of the matrices, as a column, into those that the laws are to act on.
    #[serde(default)]
    pub transform: Option<Matrix>,
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct DomainLaw {
    /// From 2.
    pub domain: usize,
    /// h k l of the first domain into those of this one.
    pub matrix: Matrix,
    /// Between the two, °.
    pub angle: Option<f64>,
    /// The other hand.
    pub is_improper: bool,
    /// How far a·a, a·b and so on of both are apart, as a part of the lengths of both axes.
    pub misfit: Option<f64>,
    /// The part of the reflections that fall on one of the domain within 0.05 of an index.
    pub shared: f64,
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct DomainLaws {
    /// Of the first domain in the axes of its matrix, Å where the UB is in 1/Å.
    pub cell: Option<[f64; 6]>,
    pub laws: Vec<DomainLaw>,
}

const LARGEST_MISFIT: f64 = 0.05;

/// The rows a, b, c of a cell, a along x.
fn axes_of(metric: &Matrix) -> Matrix {
    let mut own = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..=i {
            let rest = metric[i][j] - (0..j).map(|k| own[i][k] * own[j][k]).sum::<f64>();
            own[i][j] = if i == j {
                rest.sqrt()
            } else {
                rest / own[j][j]
            };
        }
    }
    own
}

fn difference(a: &Matrix, b: &Matrix) -> f64 {
    let all = (0..3).flat_map(|i| (0..3).map(move |j| (i, j)));
    all.map(|(i, j)| (a[i][j] - b[i][j]).abs() / (a[i][i] * a[j][j]).sqrt())
        .fold(0.0, f64::max)
}

fn shared(matrix: &Matrix) -> f64 {
    // As many of each remainder by 2, 3, 4, 6, 8 and 12.
    let range = || (-12..12).map(f64::from);
    let all = range().flat_map(|h| range().flat_map(move |k| range().map(move |l| [h, k, l])));
    let is_shared = |hkl: &Vector| {
        let own = times(matrix, *hkl);
        own.iter().all(|v| (v - v.round()).abs() < 0.05)
    };
    all.filter(is_shared).count() as f64 / 24.0_f64.powi(3)
}

/// The matrices that reductions and refinements take as `twins`.
pub fn domain_laws(asked: &Orientations) -> Result<DomainLaws, CrystalError> {
    if asked.domains.len() < 2 {
        return refuse("a law is between two domains: give the matrix of each");
    }
    let turn = asked.transform;
    let all = asked.domains.iter().chain(&turn);
    if !all.clone().flatten().flatten().all(|v| v.is_finite()) {
        return refuse("a matrix of a domain is nine numbers");
    }
    // Of the lengths of its rows, for a UB is small.
    let is_flat = |own: &Matrix| {
        let volume: f64 = (own.iter())
            .map(|row| row.iter().map(|v| v * v).sum::<f64>().sqrt())
            .product();
        determinant(own).abs() < 1.0e-4 * volume || volume == 0.0
    };
    if all.clone().any(is_flat) {
        return refuse("the rows of a matrix lie in one plane");
    }
    let known = asked.cell.map(metric).transpose()?;
    // Rows a, b, c of a domain: h = D q.
    let axes: Vec<Matrix> = match (asked.given, known) {
        (Given::Ub, None) => asked.domains.iter().map(inverse).collect(),
        (Given::Ub, Some(_)) => return refuse("a UB matrix has the cell in it"),
        (Given::Supercell, known) => {
            let small = known.map_or([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]], |own| {
                axes_of(&own)
            });
            asked.domains.iter().map(|m| product(m, &small)).collect()
        }
        (Given::Axes, None) => return refuse("directions of axes need the cell"),
        (Given::Axes, Some(own)) => {
            let long = |m: &Matrix| -> Matrix {
                std::array::from_fn(|i| {
                    let now = m[i].iter().map(|v| v * v).sum::<f64>().sqrt();
                    m[i].map(|v| v * own[i][i].sqrt() / now)
                })
            };
            let axes: Vec<Matrix> = asked.domains.iter().map(long).collect();
            for (n, d) in (1..).zip(&axes) {
                let off = difference(&own, &product(d, &transposed(d)));
                if off > LARGEST_MISFIT {
                    return refuse(format!(
                        "the angles between a, b and c of domain {n} are not those of the cell"
                    ));
                }
            }
            axes
        }
    };
    let has_lengths = asked.given != Given::Supercell || known.is_some();
    let metrics: Vec<Matrix> = (axes.iter()).map(|d| product(d, &transposed(d))).collect();
    let back = inverse(&axes[0]);
    let laws = (2..).zip(axes.iter().zip(&metrics).skip(1));
    let laws = laws.map(|(domain, (own, lattice))| {
        let between = product(own, &back);
        let matrix = turn.map_or(between, |t| product(&t, &product(&between, &inverse(&t))));
        let misfit = has_lengths.then(|| difference(&metrics[0], lattice));
        if misfit.is_some_and(|own| own > LARGEST_MISFIT) {
            return refuse(format!(
                "domain {domain} has another cell than the first: put its matrix on the same axes"
            ));
        }
        // What turns the first onto this one.
        let turned = product(&inverse(own), &axes[0]);
        let is_improper = determinant(&turned) < 0.0;
        let sign = if is_improper { -1.0 } else { 1.0 };
        let trace: f64 = (0..3).map(|i| sign * turned[i][i]).sum();
        // By rounding −0 would be printed.
        let matrix = matrix.map(|row| row.map(|v| if v.abs() < 1.0e-9 { 0.0 } else { v }));
        Ok(DomainLaw {
            domain,
            matrix,
            angle: has_lengths.then(|| {
                let cosine = (trace - 1.0) / 2.0;
                cosine.clamp(-1.0, 1.0).acos().to_degrees()
            }),
            is_improper,
            misfit,
            shared: shared(&matrix),
        })
    });
    Ok(DomainLaws {
        cell: has_lengths.then(|| cell(&metrics[0])),
        laws: laws.collect::<Result<_, _>>()?,
    })
}

impl DomainLaws {
    pub fn text(&self) -> String {
        let mut text = String::new();
        if let Some(cell) = self.cell {
            let cell = cell.map(|v| format!("{v:.5}")).join(" ");
            let _ = writeln!(text, "cell of the first domain {cell}");
        }
        for law in &self.laws {
            let _ = write!(text, "\ndomain {}", law.domain);
            if let Some(angle) = law.angle {
                let _ = write!(text, ", {angle:.2}° from the first");
            }
            if law.is_improper {
                text += ", of the other hand";
            }
            if let Some(misfit) = law.misfit {
                let _ = write!(text, ", misfit {misfit:.4}");
            }
            let _ = match law.shared > 0.0 {
                true => write!(
                    text,
                    ", one reflection in {:.1} falls on one of it",
                    law.shared.recip()
                ),
                false => write!(text, ", no reflection falls on one of it"),
            };
            let _ = writeln!(text, "\n   h k l to the twin: {}", rows(&law.matrix));
        }
        text
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const ONE: Matrix = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];

    fn asked(given: Given, domains: Vec<Matrix>) -> Orientations {
        Orientations {
            given,
            domains,
            cell: None,
            transform: None,
        }
    }

    fn near(found: &Matrix, wanted: &Matrix) {
        let all = found.iter().flatten().zip(wanted.iter().flatten());
        assert!(
            all.clone().all(|(a, b)| (a - b).abs() < 1.0e-9),
            "{found:?} {wanted:?}"
        );
    }

    /// About x by 25°, as any mounting of the crystal.
    fn mounted() -> Matrix {
        let (sin, cos) = 25.0_f64.to_radians().sin_cos();
        [[1.0, 0.0, 0.0], [0.0, cos, -sin], [0.0, sin, cos]]
    }

    #[test]
    fn a_law_from_two_ub_matrices() {
        // A cubic crystal of 5 Å and the same turned by 180° about [1 1 1]: spinel law.
        let b = ONE.map(|row| row.map(|v| v / 5.0));
        let [p, q] = [-1.0 / 3.0, 2.0 / 3.0];
        let spinel = [[p, q, q], [q, p, q], [q, q, p]];
        let ubs = vec![
            product(&mounted(), &b),
            product(&mounted(), &product(&spinel, &b)),
        ];
        let found = domain_laws(&asked(Given::Ub, ubs.clone())).unwrap();
        let law = &found.laws[0];
        near(&law.matrix, &spinel);
        assert!((law.angle.unwrap() - 180.0).abs() < 1.0e-5 && !law.is_improper);
        assert!((law.shared - 1.0 / 3.0).abs() < 1.0e-12 && law.misfit.unwrap() < 1.0e-12);
        assert!((found.cell.unwrap()[1] - 5.0).abs() < 1.0e-9);
        assert!(
            found.text().contains("-1/3 2/3 2/3; 2/3 -1/3 2/3"),
            "{}",
            found.text()
        );

        // On other axes: a' = b, b' = c, c' = 2 a, so h' = k, k' = l, l' = 2 h.
        let turn = [[0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [2.0, 0.0, 0.0]];
        let other = Orientations {
            transform: Some(turn),
            ..asked(Given::Ub, ubs.clone())
        };
        let hkl = [1.0, 2.0, 5.0];
        let twin = times(
            &domain_laws(&other).unwrap().laws[0].matrix,
            times(&turn, hkl),
        );
        let wanted = times(&turn, times(&spinel, hkl));
        assert!((0..3).all(|i| (twin[i] - wanted[i]).abs() < 1.0e-9));

        let longer = ubs[1].map(|row| row.map(|v| 1.1 * v));
        let error = domain_laws(&asked(Given::Ub, vec![ubs[0], longer])).unwrap_err();
        assert!(error.to_string().contains("another cell"));
        assert!(domain_laws(&asked(Given::Ub, vec![ONE])).is_err());
        assert!(domain_laws(&asked(Given::Ub, vec![ONE, [[1.0; 3]; 3]])).is_err());
    }

    #[test]
    fn domains_of_a_superstructure() {
        // a tripled along x or along y of a square lattice: 1 0 0 of the one is 0 1/3 0 of the other.
        let along = |n: usize| {
            let mut own = ONE;
            own[n][n] = 3.0;
            own
        };
        let found = domain_laws(&asked(Given::Supercell, vec![along(0), along(1)])).unwrap();
        near(
            &found.laws[0].matrix,
            &[[1.0 / 3.0, 0.0, 0.0], [0.0, 3.0, 0.0], [0.0, 0.0, 1.0]],
        );
        assert!(found.laws[0].angle.is_none() && found.cell.is_none());
        // Turned by 90° about z with a tripled along either.
        let turned = [[0.0, 3.0, 0.0], [-1.0, 0.0, 0.0], [0.0, 0.0, 1.0]];
        let square = Orientations {
            cell: Some([3.9, 3.9, 12.0, 90.0, 90.0, 90.0]),
            ..asked(Given::Supercell, vec![along(0), turned])
        };
        let found = domain_laws(&square).unwrap();
        assert!((found.laws[0].angle.unwrap() - 90.0).abs() < 1.0e-9);
        assert!((found.cell.unwrap()[0] - 11.7).abs() < 1.0e-9);
        let twin = times(&found.laws[0].matrix, [3.0, 0.0, 2.0]);
        assert!(
            (0..3).all(|i| (twin[i] - [0.0, -1.0, 2.0][i]).abs() < 1.0e-9),
            "{twin:?}"
        );
    }

    #[test]
    fn domains_by_the_directions_of_their_axes() {
        // Monoclinic, turned by 180° about a: b and c·sin β change sign.
        let beta = 100.0_f64.to_radians();
        let first = [
            [2.0, 0.0, 0.0],
            [0.0, 7.0, 0.0],
            [beta.cos(), 0.0, beta.sin()],
        ];
        let second = first.map(|[x, y, z]| [x, -y, -z]);
        let own = Orientations {
            cell: Some([5.0, 6.0, 7.0, 90.0, 100.0, 90.0]),
            ..asked(Given::Axes, vec![first, second])
        };
        let found = domain_laws(&own).unwrap();
        // c + c_twin = 2 c cos β a / |a|, so l goes to 2 (c/a) cos β h − l.
        let shift = 2.0 * 7.0 / 5.0 * beta.cos();
        near(
            &found.laws[0].matrix,
            &[[1.0, 0.0, 0.0], [0.0, -1.0, 0.0], [shift, 0.0, -1.0]],
        );
        let square = Orientations {
            cell: Some([5.0, 6.0, 7.0, 90.0, 90.0, 90.0]),
            ..own.clone()
        };
        assert!(
            domain_laws(&square)
                .unwrap_err()
                .to_string()
                .contains("angles")
        );
        assert!(domain_laws(&Orientations { cell: None, ..own }).is_err());
    }
}
