//! Anisotropic displacement of the atoms.
//!
//! Tensors are the U_ij of a CIF, exp(−2π² Σ h_i a*_i U_ij a*_j h_j), in the order 11, 22, 33,
//! 23, 13, 12. Trueblood et al. (1996), Acta Cryst. A52, 770, relate them to the mean-square
//! displacement in the axes of the cell, which is what the symmetry operations transform.

use phasesmith_crystallography::{CellGeometry, SpaceGroup, UnitCell};

use crate::engine::harmonics::Metric;
use crate::engine::model::Phase;
use crate::engine::pattern::EIGHT_PI_SQUARED;
use crate::engine::terms::{Effect, Parameter, Ray, Term, TermSpec};
use crate::engine::{EngineError, upstream};

pub(crate) const COMPONENTS: [&str; 6] = ["u11", "u22", "u33", "u23", "u13", "u12"];
pub(crate) const INDICES: [(usize, usize); 6] = [(0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1)];
/// PhaseSmith takes no tensor with a principal value below zero; it gets this much at least.
const LEAST: f64 = 1.0e-6;

type Matrix = [[f64; 3]; 3];

/// exp(−2B sin²θ/λ²) on |F|², on top of the displacements of the atoms: International Tables C
/// (2004), 6.1.1, with one B (Å²) for all of them. `<phase>/b_overall` is B, below zero where the
/// atoms were given too much.
#[derive(Debug)]
pub struct OverallDisplacement {
    phase: usize,
    name: String,
    b: f64,
}

impl OverallDisplacement {
    /// `index` is the position of `phase` in [`crate::engine::Setup::phases`].
    #[must_use]
    pub fn new(index: usize, phase: &Phase, b: f64) -> Self {
        Self {
            phase: index,
            name: format!("{}/b_overall", phase.name),
            b,
        }
    }
}

impl Term for OverallDisplacement {
    fn spec(&self) -> Option<TermSpec> {
        Some(TermSpec::OverallDisplacement {
            phase: self.phase,
            b: self.b,
        })
    }

    fn parameters(&self) -> Vec<Parameter> {
        vec![Parameter {
            intensity_only: true,
            ..Parameter::new(&self.name, self.b)
        }]
    }

    fn strength(&self, ray: &Ray, values: &[f64]) -> Option<Effect> {
        if ray.phase != self.phase {
            return None;
        }
        // 1/d² = 4 sin²θ/λ²
        let (q, by_cell) = Metric::new(ray.cell).q_squared(ray.hkl);
        let value = (-0.5 * values[0] * q).exp();
        Some(Effect {
            value,
            by_two_theta: 0.0,
            by_wavelength: 0.0,
            by_cell: by_cell.map(|by| -0.5 * values[0] * by * value),
            by_parameters: vec![-0.5 * q * value],
        })
    }

    fn displacement(&self, phase: usize, values: &[f64]) -> f64 {
        let is_own = phase == self.phase;
        if is_own {
            values[0] / EIGHT_PI_SQUARED
        } else {
            0.0
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub(crate) enum Displacement {
    Isotropic(f64),
    Anisotropic([f64; 6]),
}

pub(crate) fn matrix(tensor: [f64; 6]) -> Matrix {
    let [a, b, c, f, e, d] = tensor;
    [[a, d, e], [d, b, f], [e, f, c]]
}

fn product(a: &Matrix, b: &Matrix) -> Matrix {
    std::array::from_fn(|i| std::array::from_fn(|j| (0..3).map(|k| a[i][k] * b[k][j]).sum()))
}

fn trace(m: &Matrix) -> f64 {
    m[0][0] + m[1][1] + m[2][2]
}

/// Lengths a*, b*, c* (Å⁻¹).
pub(crate) fn reciprocal_lengths(geometry: &CellGeometry) -> [f64; 3] {
    std::array::from_fn(|i| geometry.reciprocal_metric[i][i].sqrt())
}

/// The metric of the cell for tensors: 1 Å² in every direction.
pub(crate) fn unit(geometry: &CellGeometry) -> [f64; 6] {
    let lengths = reciprocal_lengths(geometry);
    INDICES.map(|(i, j)| geometry.reciprocal_metric[i][j] / (lengths[i] * lengths[j]))
}

/// Mean-square displacement with one index lowered: its eigenvalues are the principal ones.
fn mixed(tensor: [f64; 6], geometry: &CellGeometry) -> Matrix {
    let lengths = reciprocal_lengths(geometry);
    let u = matrix(tensor);
    let displacement =
        std::array::from_fn(|i| std::array::from_fn(|j| lengths[i] * u[i][j] * lengths[j]));
    product(&displacement, &geometry.direct_metric)
}

/// A third of the trace of the orthogonalized tensor.
pub(crate) fn equivalent(tensor: [f64; 6], cell: UnitCell) -> Result<f64, EngineError> {
    let geometry = cell.geometry().map_err(upstream)?;
    Ok(trace(&mixed(tensor, &geometry)) / 3.0)
}

pub(crate) fn isotropic(u: f64, cell: UnitCell) -> Result<[f64; 6], EngineError> {
    let geometry = cell.geometry().map_err(upstream)?;
    Ok(unit(&geometry).map(|v| u * v))
}

/// Smallest mean-square displacement in any direction (Å²).
pub(crate) fn smallest(tensor: [f64; 6], geometry: &CellGeometry) -> f64 {
    let mut m = mixed(tensor, geometry);
    let mean = trace(&m) / 3.0;
    for (i, row) in m.iter_mut().enumerate() {
        row[i] -= mean;
    }
    let spread = (trace(&product(&m, &m)) / 6.0).max(0.0).sqrt();
    if spread <= f64::EPSILON * mean.abs() {
        return mean;
    }
    let determinant = m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
        - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
        + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]);
    let angle = (determinant / (2.0 * spread.powi(3)))
        .clamp(-1.0, 1.0)
        .acos()
        / 3.0;
    mean + 2.0 * spread * (angle + std::f64::consts::TAU / 3.0).cos()
}

/// Isotropic displacement that makes a tensor acceptable to PhaseSmith.
pub(crate) fn lift(tensor: [f64; 6], geometry: &CellGeometry) -> f64 {
    let least = smallest(tensor, geometry);
    if least < LEAST { LEAST - least } else { 0.0 }
}

/// Row-major 6 × 6 mean over the operations that leave the site in place.
pub(crate) fn projector(
    group: &SpaceGroup,
    xyz: [f64; 3],
    cell: UnitCell,
    tolerance: f64,
) -> Result<[[f64; 6]; 6], EngineError> {
    let lengths = reciprocal_lengths(&cell.geometry().map_err(upstream)?);
    let mut sum = [[0.0; 6]; 6];
    let mut count = 0.0;
    for operation in group.operations() {
        let image = operation.apply_fractional(xyz);
        let moved = image.iter().zip(xyz).any(|(a, b)| {
            let distance = (a - b).rem_euclid(1.0);
            distance.min(1.0 - distance) > tolerance
        });
        if moved {
            continue;
        }
        count += 1.0;
        let rotation = operation.rotation();
        // Of U itself: a*_j R_ij / a*_i takes the place of R_ij.
        let r: Matrix = std::array::from_fn(|i| {
            std::array::from_fn(|j| f64::from(rotation[i][j]) * lengths[j] / lengths[i])
        });
        for column in 0..6 {
            let mut one = [0.0; 6];
            one[column] = 1.0;
            let turned = product(&r, &matrix(one));
            for (row, (i, j)) in INDICES.into_iter().enumerate() {
                sum[row][column] += (0..3).map(|k| turned[i][k] * r[j][k]).sum::<f64>();
            }
        }
    }
    Ok(sum.map(|row| row.map(|v| v / count)))
}

pub(crate) fn apply(projector: &[[f64; 6]; 6], tensor: [f64; 6]) -> [f64; 6] {
    projector.map(|row| row.iter().zip(tensor).map(|(p, u)| p * u).sum())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn principal_values_of_an_oblique_cell() {
        let cell = crate::engine::model::unit_cell([5.0, 6.0, 7.0, 80.0, 95.0, 110.0]);
        let geometry = cell.geometry().unwrap();
        let tensor = isotropic(0.02, cell).unwrap();
        assert!((smallest(tensor, &geometry) - 0.02).abs() < 1e-9);
        assert!((equivalent(tensor, cell).unwrap() - 0.02).abs() < 1e-14);
        // Displacement along a alone: the two directions across it have none.
        let along = [0.03, 0.0, 0.0, 0.0, 0.0, 0.0];
        assert!(smallest(along, &geometry).abs() < 1e-9);
        let lowered: [f64; 6] = std::array::from_fn(|i| along[i] - 0.001 * unit(&geometry)[i]);
        assert!((smallest(lowered, &geometry) + 0.001).abs() < 1e-9);
        assert!((lift(lowered, &geometry) - 0.001 - LEAST).abs() < 1e-9);
    }
}
