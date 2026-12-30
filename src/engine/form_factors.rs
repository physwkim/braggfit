//! Which form factor for X-rays or electrons an atom takes.

use phasesmith_crystallography::{PreparedXrayScattering, xray_species_metadata};
use serde::{Deserialize, Serialize};
use std::f64::consts::PI;

use crate::engine::background::{curvature, increasing, spline};
use crate::engine::electrons::{Atom, BOHR_RADIUS, relative_mass};
use crate::engine::{EngineError, Phase, unsupported, upstream};

/// f₀ (electrons) of an atom by s = sin θ/λ (Å⁻¹), in place of the built-in table. A beam of
/// electrons is scattered by the charge this leaves of the nucleus.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case", deny_unknown_fields)]
pub enum FormFactor {
    /// Σ a exp(−b s²) + constant, with a and b (Å²) in every term: International Tables C, eq.
    /// 6.1.1.15.
    Gaussians { terms: Vec<[f64; 2]>, constant: f64 },
    /// Pairs of s and f₀, with a natural cubic spline through them. They have to reach every
    /// reflection that has a peak.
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

/// What every atom scatters, by reflection and then by atom, with the slopes by s = sin θ/λ:
/// electrons for X-rays, Å for electrons, fm for neutrons.
pub(crate) struct SiteAmplitudes {
    pub real: Vec<f64>,
    pub imag: Vec<f64>,
    pub d_real_d_s: Vec<f64>,
    pub d_imag_d_s: Vec<f64>,
    pub site_count: usize,
}

/// The form factors of the atoms of a phase.
pub(crate) struct FormFactors {
    table: PreparedXrayScattering,
    /// By position of the atom, with its name and the s, f₀ and curvatures of a table.
    own: Vec<(usize, String, FormFactor, [Vec<f64>; 3])>,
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
            let curve = match factor {
                FormFactor::Gaussians { .. } => Default::default(),
                FormFactor::Table(pairs) => {
                    let (s, f): (Vec<_>, Vec<_>) = pairs.iter().map(|&[s, f]| (s, f)).unzip();
                    let bend = curvature(&s, &f);
                    [s, f, bend]
                }
            };
            // Any entry that exists: its values are replaced.
            "H".clone_into(&mut species[i]);
            own.push((i, name, factor.clone(), curve));
        }
        Ok(Self {
            table: PreparedXrayScattering::new(species).map_err(upstream)?,
            own,
        })
    }

    /// Beyond `seen` (Å⁻¹) no reflection has a peak and a table need not go on: it keeps its last
    /// value.
    pub fn evaluate(&self, s: &[f64], seen: f64) -> Result<SiteAmplitudes, EngineError> {
        let table = self.table.evaluate(s).map_err(upstream)?;
        let mut batch = SiteAmplitudes {
            real: table.real,
            imag: table.imag,
            d_real_d_s: table.d_real_d_s,
            d_imag_d_s: table.d_imag_d_s,
            site_count: table.site_count,
        };
        for (i, name, factor, [knots, heights, bend]) in &self.own {
            for (row, &s) in s.iter().enumerate() {
                let at = row * batch.site_count + i;
                [batch.real[at], batch.d_real_d_s[at]] = match factor {
                    FormFactor::Gaussians { terms, constant } => {
                        terms.iter().fold([*constant, 0.0], |[f, slope], [a, b]| {
                            let term = a * (-b * s * s).exp();
                            [f + term, slope - 2.0 * b * s * term]
                        })
                    }
                    FormFactor::Table(_) => match spline(knots, heights, bend, s) {
                        Some(found) => found,
                        None if s > seen => [heights[heights.len() - 1], 0.0],
                        None => {
                            return Err(EngineError::Unsupported(format!(
                                "form factor of {name}: the table does not reach sin θ/λ = {s:.4}"
                            )));
                        }
                    },
                };
            }
        }
        Ok(batch)
    }
}

/// The amplitudes (Å) with which the atoms of a phase scatter electrons: Lobato & Van Dyck, Acta
/// Cryst. A70 (2014) 636, for neutral atoms. What the X-ray form factor of an ion differs by from
/// that of the atom, or Z - f₀ of a form factor given by hand, comes in by the formula of Mott and
/// Bethe, International Tables C, eq. 4.3.1.13: f_e = (Z - f₀) / (8π² a₀ s²).
pub(crate) struct ElectronFactors {
    neutral: Vec<&'static Atom>,
    /// By position of the atom.
    changed: Vec<Change>,
    clouds: FormFactors,
    atoms: PreparedXrayScattering,
    /// Relativistic mass over rest mass.
    mass: f64,
}

struct Change {
    site: usize,
    /// Z where the form factor is given by hand.
    nucleus: Option<f64>,
}

impl ElectronFactors {
    /// `species` are the entries of the table for X-rays.
    pub fn new(phase: &Phase, species: Vec<String>, wavelength: f64) -> Result<Self, EngineError> {
        let sites = &phase.structure.sites;
        let elements: Vec<&str> = (sites.iter())
            .map(|site| site.element_symbol.as_str())
            .collect();
        let neutral = (elements.iter())
            .map(|element| {
                Atom::of(element)
                    .ok_or_else(|| unsupported(format!("no amplitude for electrons of {element}")))
            })
            .collect::<Result<Vec<_>, _>>()?;
        let mut changed = Vec::new();
        for (i, (site, key)) in sites.iter().zip(&species).enumerate() {
            let given = phase.form_factors.contains_key(&site.site_id);
            let nucleus = given.then(|| f64::from(neutral[i].atomic_number));
            if given || *key != site.element_symbol {
                changed.push(Change { site: i, nucleus });
            }
        }
        let mass = relative_mass(wavelength)
            .ok_or_else(|| unsupported("electrons need a wavelength above 0".into()))?;
        Ok(Self {
            neutral,
            changed,
            clouds: FormFactors::new(phase, species)?,
            atoms: PreparedXrayScattering::new(&elements).map_err(upstream)?,
            mass,
        })
    }

    pub fn evaluate(&self, s: &[f64], seen: f64) -> Result<SiteAmplitudes, EngineError> {
        if !s.iter().all(|s| *s >= 0.0 && s.is_finite()) {
            return Err(unsupported("sin θ/λ is not a number of 0 or more".into()));
        }
        let sites = self.neutral.len();
        let at = |s: f64| self.neutral.iter().map(move |atom| atom.amplitude(s));
        let (real, d_real_d_s) = s
            .iter()
            .copied()
            .flat_map(at)
            .map(|[f, slope]| (f, slope))
            .unzip();
        let mut batch = SiteAmplitudes {
            real,
            imag: vec![0.0; s.len() * sites],
            d_real_d_s,
            d_imag_d_s: vec![0.0; s.len() * sites],
            site_count: sites,
        };
        if !self.changed.is_empty() {
            let clouds = self.clouds.evaluate(s, seen)?;
            let atoms = self.atoms.evaluate(s).map_err(upstream)?;
            for (row, &s) in s.iter().enumerate() {
                let scale = 1.0 / (8.0 * PI * PI * BOHR_RADIUS * s * s);
                for Change { site, nucleus } in &self.changed {
                    let at = row * batch.site_count + site;
                    let [charge, slope] = match nucleus {
                        Some(z) => {
                            (batch.real[at], batch.d_real_d_s[at]) = (0.0, 0.0);
                            [z - clouds.real[at], -clouds.d_real_d_s[at]]
                        }
                        None => [
                            atoms.real[at] - clouds.real[at],
                            atoms.d_real_d_s[at] - clouds.d_real_d_s[at],
                        ],
                    };
                    batch.real[at] += scale * charge;
                    batch.d_real_d_s[at] += scale * (slope - 2.0 * charge / s);
                }
            }
        }
        let values = batch.real.iter_mut().chain(&mut batch.d_real_d_s);
        values.for_each(|value| *value *= self.mass);
        Ok(batch)
    }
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

    fn oxide(ions: bool) -> Phase {
        let [ti, o] = if ions { ["Ti4+", "O2-"] } else { ["Ti", "O"] };
        let cif = include_str!("../../tests/engine/data/oxide.cif")
            .replace("TI", ti)
            .replace("OXYGEN", o);
        Phase::from_cif_text("p", cif.into()).unwrap()
    }

    fn electrons(phase: &Phase, wavelength: f64) -> ElectronFactors {
        let sites = phase.structure.sites.iter();
        let species = sites.map(|site| form_factor(&site.element_symbol, site.charge).unwrap());
        ElectronFactors::new(phase, species.collect(), wavelength).unwrap()
    }

    /// The formula of Mott and Bethe ties two tables of different authors together, that for
    /// electrons and that for X-rays: 0.0239337 (Z - f₀) / s² at rest.
    #[test]
    fn electrons_are_scattered_by_the_charge_within_the_atom() {
        // 200 kV: 1 + 200 / 510.99895.
        let mass = 1.391_390_4;
        let s = [0.25, 0.4, 0.6, 1.0];
        for ions in [false, true] {
            let phase = oxide(ions);
            let found = electrons(&phase, 0.025_079_34)
                .evaluate(&s, f64::INFINITY)
                .unwrap();
            let keys = if ions { ["Ti4+", "O2-"] } else { ["Ti", "O"] };
            let clouds = PreparedXrayScattering::new(keys).unwrap();
            let clouds = clouds.evaluate(&s).unwrap();
            for (at, f0) in clouds.real.iter().enumerate() {
                let z = [22.0, 8.0][at % 2];
                let expected = mass * 0.023_933_7 * (z - f0) / s[at / 2].powi(2);
                assert!(
                    (found.real[at] / expected - 1.0).abs() < 0.02,
                    "{ions} {at}: {} for {expected}",
                    found.real[at]
                );
            }
        }
    }

    /// 100 kV: 1 + 100 / 510.99895.
    #[test]
    fn a_form_factor_given_by_hand_leaves_the_rest_of_the_nucleus_to_electrons() {
        let mut phase = oxide(true);
        let given = FormFactor::Gaussians {
            terms: vec![[9.0, 12.0], [9.0, 0.6]],
            constant: 0.0,
        };
        phase.form_factors.insert("Ti1".into(), given);
        let s: f64 = 0.35;
        let found = electrons(&phase, 0.037_014_36)
            .evaluate(&[s], f64::INFINITY)
            .unwrap();
        let f0 = 9.0 * ((-12.0 * s * s).exp() + (-0.6 * s * s).exp());
        let expected = 1.195_695_1 * 0.023_933_66 * (22.0 - f0) / (s * s);
        assert!(
            (found.real[0] / expected - 1.0).abs() < 1.0e-6,
            "{} for {expected}",
            found.real[0]
        );
        let near = electrons(&phase, 0.037_014_36);
        let near = near
            .evaluate(&[s - 1.0e-5, s + 1.0e-5], f64::INFINITY)
            .unwrap();
        for i in 0..2 {
            let slope = (near.real[2 + i] - near.real[i]) / 2.0e-5;
            assert!((found.d_real_d_s[i] / slope - 1.0).abs() < 1.0e-6);
        }
    }
}
