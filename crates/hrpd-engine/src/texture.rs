//! Preferred orientation of the crystallites.

use std::f64::consts::{FRAC_2_PI, FRAC_PI_2, FRAC_PI_8};

use phasesmith_crystallography::UnitCell;
use serde::{Deserialize, Serialize};

use crate::model::Phase;
use crate::terms::{Effect, Factor, Parameter, Ray, Term, TermSpec};
use crate::{EngineError, upstream};

/// What the poles of the preferred planes are distributed about.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum TextureAxis {
    /// The scattering vector, as the normal of a flat plate in symmetric reflection is.
    ScatteringVector,
    /// An axis at right angles to the scattering vector, as a spinning capillary's is.
    Spindle,
}

/// Pole density (r² cos² α + sin² α / r)^(-3/2) of the planes `direction`, α from the texture
/// axis, averaged over the symmetry equivalents: Dollase, J. Appl. Cryst. 19 (1986) 267, eq. (3).
/// r < 1 gathers the plane normals at the axis: flat platelets have r < 1 on a plate, but r > 1 in
/// a capillary, whose axis lies in them. `<phase>/march` is r.
#[derive(Debug)]
pub struct March {
    phase: usize,
    name: String,
    direction: [i32; 3],
    /// One of each pair of opposite ones.
    equivalents: Vec<[i32; 3]>,
    axis: TextureAxis,
    r: f64,
}

impl March {
    /// `index` is the position of `phase` in [`crate::Setup::phases`].
    pub fn new(
        index: usize,
        phase: &Phase,
        direction: [i32; 3],
        axis: TextureAxis,
        r: f64,
    ) -> Result<Self, EngineError> {
        if direction == [0; 3] {
            return Err(EngineError::Unsupported(format!(
                "{}: the preferred orientation needs a direction other than 0 0 0",
                phase.name
            )));
        }
        let group = &phase.structure.space_group;
        Ok(Self {
            phase: index,
            name: format!("{}/march", phase.name),
            direction,
            equivalents: group.reflection_orbit(direction, true).map_err(upstream)?,
            axis,
            r,
        })
    }
}

impl Term for March {
    fn spec(&self) -> Option<TermSpec> {
        Some(TermSpec::March {
            phase: self.phase,
            direction: self.direction,
            axis: self.axis,
            r: self.r,
        })
    }

    fn parameters(&self) -> Vec<Parameter> {
        vec![Parameter {
            limits: [0.1, 10.0],
            intensity_only: true,
            ..Parameter::new(&self.name, self.r)
        }]
    }

    fn intensity(&self, ray: &Ray, values: &[f64]) -> Option<Factor> {
        if ray.phase != self.phase {
            return None;
        }
        let [a, b, c, alpha, beta, gamma] = ray.cell;
        let cell = UnitCell {
            a_angstrom: a,
            b_angstrom: b,
            c_angstrom: c,
            alpha_deg: alpha,
            beta_deg: beta,
            gamma_deg: gamma,
        };
        let geometry = cell.geometry().expect("the cell the peaks come from");
        let (own, d_own) = geometry.q_squared_and_derivatives(ray.hkl);
        let mut value = 0.0;
        let mut by_r = 0.0;
        let mut by_cell = [0.0; 6];
        for &pole in &self.equivalents {
            let (other, d_other) = geometry.q_squared_and_derivatives(pole);
            let sum = std::array::from_fn(|i| ray.hkl[i] + pole[i]);
            let (both, d_both) = geometry.q_squared_and_derivatives(sum);
            let product = 0.5 * (both - own - other);
            let square = (product * product / (own * other)).min(1.0);
            let density = match self.axis {
                TextureAxis::ScatteringVector => along(square, values[0]),
                TextureAxis::Spindle => around(square, values[0]),
            };
            value += density.value;
            by_r += density.by_r;
            for (i, total) in by_cell.iter_mut().enumerate() {
                let d_product = 0.5 * (d_both[i] - d_own[i] - d_other[i]);
                let d_square = 2.0 * product * d_product / (own * other)
                    - square * (d_own[i] / own + d_other[i] / other);
                *total += density.by_square * d_square;
            }
        }
        let share = 1.0 / self.equivalents.len() as f64;
        Some(
            Factor {
                effect: Effect {
                    value,
                    by_two_theta: 0.0,
                    by_parameters: vec![by_r],
                },
                by_cell,
            }
            .scaled(share),
        )
    }
}

struct Density {
    value: f64,
    /// By the squared cosine between scattering vector and pole.
    by_square: f64,
    by_r: f64,
}

fn along(square: f64, r: f64) -> Density {
    let base = r * r * square + (1.0 - square) / r;
    let slope = -1.5 * base.powf(-2.5);
    Density {
        value: base.powf(-1.5),
        by_square: slope * (r * r - 1.0 / r),
        by_r: slope * (2.0 * r * square - (1.0 - square) / (r * r)),
    }
}

/// Mean over the turns ψ about the scattering vector, cos χ = sin α cos ψ:
/// (2/π) ∫ (a cos² ψ + b sin² ψ)^(-3/2) dψ over a quarter turn = (2/π) E(1 - b/a) / (b √a).
fn around(square: f64, r: f64) -> Density {
    let a = r * r * (1.0 - square) + square / r;
    let b = 1.0 / r;
    let (e, slope) = elliptic(b / a);
    let value = FRAC_2_PI * e / (b * a.sqrt());
    let by_a = value * (slope * b / (a * a * e) - 0.5 / a);
    let by_b = -value * (slope / (a * e) + 1.0 / b);
    Density {
        value,
        by_square: by_a * (1.0 / r - r * r),
        by_r: by_a * (2.0 * r * (1.0 - square) - square / (r * r)) - by_b / (r * r),
    }
}

/// Complete elliptic integral of the second kind E(m) and dE/dm at m = 1 - `complement`, by the
/// arithmetic-geometric mean: Abramowitz & Stegun, 17.6 and 17.3.
fn elliptic(complement: f64) -> (f64, f64) {
    let m = 1.0 - complement;
    let (mut a, mut g) = (1.0, complement.sqrt());
    let (mut sum, mut power) = (0.5 * m, 0.5);
    while (a - g).abs() > 1.0e-9 * a {
        let c = 0.5 * (a - g);
        (a, g) = (0.5 * (a + g), (a * g).sqrt());
        power *= 2.0;
        sum += power * c * c;
    }
    let first = FRAC_PI_2 / (0.5 * (a + g));
    let second = first * (1.0 - sum);
    // Below, the difference is lost in rounding.
    let slope = match m.abs() < 1.0e-4 {
        true => -FRAC_PI_8 * (1.0 + 0.375 * m),
        false => -0.5 * first * sum / m,
    };
    (second, slope)
}

#[cfg(test)]
mod tests {
    use std::f64::consts::PI;
    use std::path::Path;

    use super::*;
    use crate::terms::tests::RAY;

    const AXES: [TextureAxis; 2] = [TextureAxis::ScatteringVector, TextureAxis::Spindle];

    fn density(axis: TextureAxis, square: f64, r: f64) -> Density {
        match axis {
            TextureAxis::ScatteringVector => along(square, r),
            TextureAxis::Spindle => around(square, r),
        }
    }

    #[test]
    fn the_mean_about_a_spindle_is_the_integral() {
        const TURNS: usize = 4000;
        for r in [0.1, 0.4, 1.0, 1.00001, 2.5, 10.0] {
            for square in [0.0, 0.2, 0.7, 1.0] {
                let turns = (0..TURNS).map(|i| {
                    let cos = (PI * i as f64 / TURNS as f64).cos();
                    along((1.0 - square) * cos * cos, r).value
                });
                let expected = turns.sum::<f64>() / TURNS as f64;
                let found = around(square, r).value;
                assert!((found / expected - 1.0).abs() < 1e-10, "{r} {square}");
            }
        }
    }

    /// Texture moves intensity between directions and makes none.
    #[test]
    fn the_mean_over_all_directions_is_one() {
        let (u, w) = crate::sampling::gauss_legendre(200);
        for axis in AXES {
            for r in [0.3, 1.0, 3.0] {
                let sum: f64 = (u.iter().zip(&w))
                    .map(|(u, w)| w * density(axis, u * u, r).value)
                    .sum();
                assert!((sum - 1.0).abs() < 1e-6, "{axis:?} {r} {sum}");
            }
        }
    }

    #[test]
    fn march_matches_finite_differences() {
        let cif = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/general.cif");
        let phase = Phase::from_cif("g", &cif).unwrap();
        for axis in AXES {
            for r in [0.4, 1.0, 2.5] {
                let march = March::new(0, &phase, [1, 0, 2], axis, r).unwrap();
                let at = |cell: [f64; 6], r: f64| {
                    let ray = Ray { cell, ..RAY };
                    march.intensity(&ray, &[r]).unwrap()
                };
                let here = at(RAY.cell, r);
                let compare = |analytic: f64, up: Factor, down: Factor, step: f64| {
                    let numeric = (up.effect.value - down.effect.value) / (2.0 * step);
                    let limit = 1e-6 * analytic.abs().max(1e-2);
                    assert!((analytic - numeric).abs() < limit, "{analytic} {numeric}");
                };
                const STEP: f64 = 1.0e-4;
                compare(
                    here.effect.by_parameters[0],
                    at(RAY.cell, r + STEP),
                    at(RAY.cell, r - STEP),
                    STEP,
                );
                for i in 0..6 {
                    let moved = |step: f64| {
                        let mut cell = RAY.cell;
                        cell[i] += step;
                        at(cell, r)
                    };
                    compare(here.by_cell[i], moved(STEP), moved(-STEP), STEP);
                }
            }
        }
    }
}
