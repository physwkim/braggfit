//! Which X-ray form factor an atom takes.

use phasesmith_crystallography::{PreparedXrayScattering, ScatteringBatch, xray_species_metadata};
use serde::{Deserialize, Serialize};

use crate::background::{curvature, increasing, interval};
use crate::{EngineError, Phase, upstream};

/// f₀ (electrons) of an atom by s = sin θ/λ (Å⁻¹), in place of the built-in table.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case", deny_unknown_fields)]
pub enum FormFactor {
    /// Σ a exp(−b s²) + constant, with a and b (Å²) in every term: International Tables C, eq.
    /// 6.1.1.15.
    Gaussians { terms: Vec<[f64; 2]>, constant: f64 },
    /// Pairs of s and f₀, with a natural cubic spline through them. They have to reach every
    /// reflection.
    Table(Vec<[f64; 2]>),
}

impl FormFactor {
    fn check(&self) -> Result<(), &'static str> {
        let finite = |pairs: &[[f64; 2]]| pairs.iter().flatten().all(|v| v.is_finite());
        match self {
            Self::Gaussians { terms, constant } if !finite(terms) || !constant.is_finite() => {
                Err("a number is not finite")
            }
            Self::Gaussians { terms, .. } if terms.iter().any(|[_, b]| *b < 0.0) => {
                Err("it grows with the angle: b is below 0")
            }
            Self::Table(pairs)
                if pairs.len() < 2
                    || !finite(pairs)
                    || !increasing(&pairs.iter().map(|p| p[0]).collect::<Vec<_>>()) =>
            {
                Err("a table needs two or more pairs with increasing sin θ/λ")
            }
            _ => Ok(()),
        }
    }
}

/// The form factors of the atoms of a phase.
pub(crate) struct FormFactors {
    table: PreparedXrayScattering,
    /// By position of the atom, with its name and the curvatures of a table.
    own: Vec<(usize, String, FormFactor, Vec<f64>)>,
}

impl FormFactors {
    /// `species` are the entries of the built-in table.
    pub fn new(phase: &Phase, mut species: Vec<String>) -> Result<Self, EngineError> {
        let sites = &phase.structure.sites;
        let mut own = Vec::new();
        for (label, factor) in &phase.form_factors {
            let name = format!("{}/{label}", phase.name);
            let refuse =
                |reason| EngineError::Unsupported(format!("form factor of {name}: {reason}"));
            let Some(i) = sites.iter().position(|site| site.site_id == *label) else {
                return Err(refuse("not an atom of the phase"));
            };
            factor.check().map_err(refuse)?;
            let bend = match factor {
                FormFactor::Gaussians { .. } => Vec::new(),
                FormFactor::Table(pairs) => {
                    let (s, f): (Vec<_>, Vec<_>) = pairs.iter().map(|&[s, f]| (s, f)).unzip();
                    curvature(&s, &f)
                }
            };
            // Any entry that exists: its values are replaced.
            "H".clone_into(&mut species[i]);
            own.push((i, name, factor.clone(), bend));
        }
        Ok(Self {
            table: PreparedXrayScattering::new(species).map_err(upstream)?,
            own,
        })
    }

    pub fn evaluate(&self, s: &[f64]) -> Result<ScatteringBatch, EngineError> {
        let mut batch = self.table.evaluate(s).map_err(upstream)?;
        for (i, name, factor, bend) in &self.own {
            for (row, &s) in s.iter().enumerate() {
                let at = row * batch.site_count + i;
                [batch.real[at], batch.d_real_d_s[at]] = match factor {
                    FormFactor::Gaussians { terms, constant } => {
                        terms.iter().fold([*constant, 0.0], |[f, slope], [a, b]| {
                            let term = a * (-b * s * s).exp();
                            [f + term, slope - 2.0 * b * s * term]
                        })
                    }
                    FormFactor::Table(pairs) => spline(pairs, bend, s).ok_or_else(|| {
                        EngineError::Unsupported(format!(
                            "form factor of {name}: the table does not reach sin θ/λ = {s:.4}"
                        ))
                    })?,
                };
            }
        }
        Ok(batch)
    }
}

/// Value and slope, or nothing beyond the ends.
fn spline(pairs: &[[f64; 2]], bend: &[f64], x: f64) -> Option<[f64; 2]> {
    if !(pairs[0][0]..=pairs[pairs.len() - 1][0]).contains(&x) {
        return None;
    }
    let knots: Vec<f64> = pairs.iter().map(|p| p[0]).collect();
    let i = interval(&knots, x);
    let ([left, low], [right, high]) = (pairs[i], pairs[i + 1]);
    let step = right - left;
    let b = (x - left) / step;
    let a = 1.0 - b;
    let sixth = step * step / 6.0;
    Some([
        a * low + b * high + ((a * a * a - a) * bend[i] + (b * b * b - b) * bend[i + 1]) * sixth,
        (high - low) / step
            + ((3.0 * b * b - 1.0) * bend[i + 1] - (3.0 * a * a - 1.0) * bend[i]) * step / 6.0,
    ])
}

/// The entry for an atom of this charge in the built-in table of Waasmaier & Kirfel, Acta Cryst.
/// A51 (1995) 416: `Ti4+` for `Ti` and 4. `None` where the table does not have that state.
#[must_use]
pub fn form_factor(element: &str, charge: Option<i32>) -> Option<String> {
    let key = match charge {
        None | Some(0) => element.to_owned(),
        Some(charge) => {
            let sign = if charge > 0 { '+' } else { '-' };
            format!("{element}{}{sign}", charge.unsigned_abs())
        }
    };
    xray_species_metadata(&key).map(|_| key)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_table_has_common_ions_and_no_others() {
        let key = |element, charge| form_factor(element, charge);
        assert_eq!(key("Ti", Some(4)).as_deref(), Some("Ti4+"));
        assert_eq!(key("O", Some(-2)).as_deref(), Some("O2-"));
        assert_eq!(key("Na", Some(1)).as_deref(), Some("Na1+"));
        assert_eq!(key("Ti", None).as_deref(), Some("Ti"));
        assert_eq!(key("Ti", Some(0)).as_deref(), Some("Ti"));
        assert_eq!(key("P", Some(5)), None);
        assert_eq!(key("Qq", None), None);
    }

    /// At sin θ/λ = 0 it is the number of electrons; the fit is off by 0.05 % for Zr4+.
    #[test]
    fn an_ion_scatters_with_its_own_electrons() {
        for (element, charge, electrons) in [
            ("Ti", None, 22.0),
            ("Ti", Some(4), 18.0),
            ("O", None, 8.0),
            ("O", Some(-2), 10.0),
            ("Al", Some(3), 10.0),
            ("Zr", Some(4), 36.0),
        ] {
            let key = form_factor(element, charge).unwrap();
            let table = PreparedXrayScattering::new([key]).unwrap();
            let forward = table.evaluate(&[0.0]).unwrap().real[0];
            assert!(
                (forward - electrons).abs() < 1.0e-3 * electrons,
                "{element}: {forward}"
            );
        }
    }
}
