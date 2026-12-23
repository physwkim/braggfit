//! An atom that is spread over a sphere, as the 60 carbons of a turning C60 molecule.

use std::f64::consts::PI;

use hrpd_magnetic::{Aspherical, Complex64};
use serde::{Deserialize, Serialize};

use crate::harmonics::{Basis, HIGHEST, Metric};
use crate::strain::Rotation;
use crate::{EngineError, Phase, unsupported};

/// The atoms of a site on a sphere around it, as many as its occupancy says, with the density
/// (1 + Σ C_lm y_lm(n)) / 4π in the direction n. The y_lm are orthonormal harmonics (mean square 1)
/// that have the symmetry of the site. Such a site scatters as
/// f (j₀(Qr) + Σ iˡ C_lm j_l(Qr) y_lm(Q/Q)): Press & Hüller, Acta Cryst. A29 (1973) 252.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Shell {
    /// Å; the parameter `<phase>/<site>/radius` starts from it.
    pub radius: f64,
    /// Highest degree l of the parameters `<phase>/<site>/shell_l_m+` and `…-`, the C_lm; 0 for a
    /// uniform sphere.
    #[serde(default)]
    pub order: usize,
}

/// One prepared for calculation.
pub(crate) struct ShellModel {
    pub site: usize,
    pub radius: f64,
    basis: Basis,
}

/// What takes the place of 1 in the amplitude of an atom, and its derivatives.
pub(crate) struct Spread {
    pub value: Complex64,
    /// By Q (Å).
    pub by_q: Complex64,
    /// At constant Q, as `by_index`.
    pub by_cell: [Complex64; 6],
    pub by_index: [Complex64; 3],
    /// By the radius and the coefficients.
    pub by_own: Vec<Complex64>,
}

impl Spread {
    /// Of an atom that is not spread.
    pub fn point() -> Self {
        Self {
            value: Complex64::new(1.0, 0.0),
            by_q: Complex64::default(),
            by_cell: [Complex64::default(); 6],
            by_index: [Complex64::default(); 3],
            by_own: Vec::new(),
        }
    }
}

impl ShellModel {
    /// Those of a phase in the order of its sites. `place` has the rotations that keep a site.
    pub fn all(
        phase: &Phase,
        place: impl Fn([f64; 3]) -> Vec<Rotation>,
    ) -> Result<Vec<Self>, EngineError> {
        let sites = &phase.structure.sites;
        let refuse =
            |label: &str, why: String| unsupported(format!("{}/{label}: {why}", phase.name));
        for (label, shell) in &phase.shells {
            if !sites.iter().any(|site| site.site_id == *label) {
                return Err(refuse(
                    label,
                    "a shell, but not an atom of the phase".into(),
                ));
            }
            if !(shell.radius >= 0.0 && shell.radius.is_finite()) {
                return Err(refuse(
                    label,
                    format!(
                        "a shell needs a radius from zero up, not {} Å",
                        shell.radius
                    ),
                ));
            }
            if shell.order > HIGHEST {
                return Err(refuse(
                    label,
                    format!(
                        "the order of a shell is at most {HIGHEST}, not {}",
                        shell.order
                    ),
                ));
            }
        }
        let own = phase.atoms().iter().enumerate();
        let own = own.filter_map(|(s, site)| Some((s, site, phase.shells.get(&site.site_id)?)));
        Ok(own
            .map(|(site, record, shell)| Self {
                site,
                radius: shell.radius,
                basis: Basis::of(&place(record.fractional_xyz), phase.cell(), 1..=shell.order),
            })
            .collect())
    }

    /// Without the name of the phase and the site.
    pub fn names(&self) -> impl Iterator<Item = String> {
        let coefficients = self.basis.labels().map(|label| format!("shell_{label}"));
        std::iter::once("radius".to_owned()).chain(coefficients)
    }

    pub fn count(&self) -> usize {
        1 + self.basis.labels().count()
    }

    /// Lowest density over all directions, in multiples of that of a uniform sphere.
    pub fn lowest(&self, values: &[f64]) -> f64 {
        self.basis.lowest(&values[1..])
    }

    /// j_l(Qr) and its derivative by Qr up to the highest degree.
    pub fn radial(&self, q: f64, values: &[f64]) -> Vec<[f64; 2]> {
        spherical_bessel(self.basis.degrees().max().unwrap_or(0), q * values[0])
    }

    /// At the reflection `hkl` with the length `q` (Å⁻¹) of its vector.
    pub fn at(
        &self,
        (hkl, q): ([f64; 3], f64),
        cell: [f64; 6],
        values: &[f64],
        radial: &[[f64; 2]],
    ) -> Spread {
        let radius = values[0];
        let real = |v: f64| Complex64::new(v, 0.0);
        let [first, slope] = radial[0];
        let mut spread = Spread {
            value: real(first),
            by_q: real(radius * slope),
            by_cell: [Complex64::default(); 6],
            by_index: [Complex64::default(); 3],
            by_own: vec![real(q * slope)],
        };
        if values.len() == 1 {
            return spread;
        }
        let functions = self.basis.at(hkl, cell);
        for ((function, l), c) in functions.iter().zip(self.basis.degrees()).zip(&values[1..]) {
            let turn = [
                Complex64::new(1.0, 0.0),
                Complex64::new(0.0, 1.0),
                Complex64::new(-1.0, 0.0),
                Complex64::new(0.0, -1.0),
            ][l % 4];
            let [j, slope] = radial[l];
            spread.value += turn * (c * j * function.value);
            spread.by_q += turn * (c * radius * slope * function.value);
            spread.by_own[0] += turn * (c * q * slope * function.value);
            spread.by_own.push(turn * (j * function.value));
            for (total, by_cell) in spread.by_cell.iter_mut().zip(function.by_cell) {
                *total += turn * (c * j * by_cell);
            }
            for (total, by_index) in spread.by_index.iter_mut().zip(function.by_index) {
                *total += turn * (c * j * by_index);
            }
        }
        spread
    }

    /// The same with what a change of the indices and of the cell does to Q in it.
    pub fn aspherical(
        &self,
        hkl: [f64; 3],
        (cell, metric): ([f64; 6], &Metric),
        values: &[f64],
    ) -> Aspherical {
        let (square, square_by_cell) = metric.q_squared(hkl);
        let q = 2.0 * PI * square.sqrt();
        let spread = self.at((hkl, q), cell, values, &self.radial(q, values));
        let by_square = spread.by_q * (0.5 * q / square);
        let square_by_index = metric.q_squared_by_index(hkl);
        Aspherical {
            value: spread.value,
            by_index: std::array::from_fn(|i| spread.by_index[i] + by_square * square_by_index[i]),
            by_cell: std::array::from_fn(|i| spread.by_cell[i] + by_square * square_by_cell[i]),
            by_own: spread.by_own,
        }
    }
}

/// j_l(x) and its derivative for l from 0 to `highest`, by the recurrence downwards, which is
/// stable: Abramowitz & Stegun, Handbook of Mathematical Functions (1964), 10.5.
fn spherical_bessel(highest: usize, x: f64) -> Vec<[f64; 2]> {
    const LARGE: f64 = 1.0e200;
    let mut j = vec![0.0; highest + 2];
    if x < 1.0e-8 {
        j[0] = 1.0;
        j[1] = x / 3.0;
    } else {
        let far = (highest as f64).max(x);
        let start = (far + 20.0 + (40.0 * far).sqrt()) as usize;
        let (mut above, mut own) = (0.0, 1.0);
        for l in (0..=start).rev() {
            if l < j.len() {
                j[l] = own;
            }
            if l == 0 {
                break;
            }
            let below = (2 * l + 1) as f64 / x * own - above;
            (above, own) = (own, below);
            if own.abs() > LARGE {
                own /= LARGE;
                above /= LARGE;
                for value in &mut j {
                    *value /= LARGE;
                }
            }
        }
        // The two have no common zero.
        let (sin, cos) = x.sin_cos();
        let exact = [sin / x, sin / (x * x) - cos / x];
        let of = usize::from(j[1].abs() > j[0].abs());
        let scale = exact[of] / j[of];
        for value in &mut j {
            *value *= scale;
        }
    }
    let slope = |l: usize| match l {
        0 => -j[1],
        1 if x < 1.0e-8 => 1.0 / 3.0,
        _ if x < 1.0e-8 => 0.0,
        _ => j[l - 1] - (l + 1) as f64 / x * j[l],
    };
    (0..=highest).map(|l| [j[l], slope(l)]).collect()
}

/// Length of the vector of a reflection at sin θ/λ = `s`.
pub(crate) fn q(s: f64) -> f64 {
    4.0 * PI * s
}
