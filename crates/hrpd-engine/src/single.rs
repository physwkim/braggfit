//! Width and place of single reflections.

use std::collections::HashMap;

use crate::model::Phase;
use crate::terms::{Effect, Parameter, Ray, Term, TermSpec, Widths};
use crate::{EngineError, upstream};

/// `<phase>/variance_h_k_l` (deg²) adds to the Gaussian variance of a reflection and its
/// equivalents, `<phase>/lorentzian_h_k_l` (degrees) to its Lorentzian FWHM and
/// `<phase>/shift_h_k_l` (degrees) to its 2θ.
#[derive(Debug)]
pub struct Single {
    spec: TermSpec,
    phase: usize,
    names: Vec<String>,
    /// Which of the chosen reflections one is.
    chosen: HashMap<[i32; 3], usize>,
}

impl Single {
    /// `index` is the position of `phase` in [`crate::Setup::phases`].
    pub fn new(index: usize, phase: &Phase, reflections: &[[i32; 3]]) -> Result<Self, EngineError> {
        let group = &phase.structure.space_group;
        let mut names = Vec::new();
        let mut chosen = HashMap::new();
        for (i, &hkl) in reflections.iter().enumerate() {
            let [h, k, l] = hkl;
            let refuse =
                |why: &str| EngineError::Unsupported(format!("{}: {h} {k} {l} {why}", phase.name));
            if hkl == [0; 3] || group.is_systematically_absent(hkl).map_err(upstream)? {
                return Err(refuse("is no reflection of this phase"));
            }
            for member in group.reflection_orbit(hkl, true).map_err(upstream)? {
                if chosen.insert(member, i).is_some_and(|other| other != i) {
                    return Err(refuse("is equivalent to another single reflection"));
                }
            }
            let name = |what| format!("{}/{what}_{h}_{k}_{l}", phase.name);
            names.extend(["variance", "lorentzian", "shift"].map(name));
        }
        Ok(Self {
            spec: TermSpec::Single {
                phase: index,
                reflections: reflections.to_vec(),
            },
            phase: index,
            names,
            chosen,
        })
    }

    fn effect(&self, ray: &Ray, values: &[f64], which: usize) -> Option<Effect> {
        let i = 3 * self
            .chosen
            .get(&ray.whole()?)
            .filter(|_| ray.phase == self.phase)?
            + which;
        let mut effect = Effect::constant(values[i], values.len());
        effect.by_parameters[i] = 1.0;
        Some(effect)
    }
}

impl Term for Single {
    fn spec(&self) -> Option<TermSpec> {
        Some(self.spec.clone())
    }

    fn parameters(&self) -> Vec<Parameter> {
        let limits = [[0.0, f64::INFINITY], [0.0, f64::INFINITY], [-1.0, 1.0]];
        (self.names.iter().zip(limits.into_iter().cycle()))
            .map(|(name, limits)| Parameter {
                limits,
                ..Parameter::new(name, 0.0)
            })
            .collect()
    }

    fn shift(&self, ray: &Ray, values: &[f64]) -> Option<Effect> {
        self.effect(ray, values, 2)
    }

    fn widths(&self, ray: &Ray, values: &[f64]) -> Option<Widths> {
        Some(Widths {
            variance: self.effect(ray, values, 0)?,
            lorentzian: self.effect(ray, values, 1)?,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::terms::tests::{RAY, check};

    fn phase() -> Phase {
        let cif = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/data/corundum.cif");
        Phase::from_cif("g", cif.as_ref()).unwrap()
    }

    #[test]
    fn it_acts_on_the_equivalents_of_its_reflections_alone() {
        let single = Single::new(0, &phase(), &[[0, 1, 2], [1, 1, 0]]).unwrap();
        let values = [0.01, 0.02, 0.03, 0.04, 0.05, 0.06];
        let at = |phase, hkl: [i32; 3]| {
            let hkl = hkl.map(f64::from);
            let ray = Ray { phase, hkl, ..RAY };
            let widths = single.widths(&ray, &values)?;
            let shift = single.shift(&ray, &values).unwrap();
            Some([widths.variance, widths.lorentzian, shift].map(|effect| effect.value))
        };
        for hkl in [[0, 1, 2], [-1, 0, 2], [1, 0, -2]] {
            assert_eq!(at(0, hkl), Some([0.01, 0.02, 0.03]), "{hkl:?}");
        }
        assert_eq!(at(0, [1, -2, 0]), Some([0.04, 0.05, 0.06]));
        // 1 0 2 is absent, as is its family.
        assert_eq!(at(0, [1, 0, 2]), None);
        assert_eq!(at(1, [0, 1, 2]), None);
        let satellite = Ray {
            hkl: [0.0, 1.0, 2.5],
            ..RAY
        };
        assert!(single.widths(&satellite, &values).is_none());
        let ray = |two_theta| Ray {
            hkl: [1.0, 1.0, 0.0],
            two_theta,
            ..RAY
        };
        check("variance", &values, &|t, v| {
            single.widths(&ray(t), v).unwrap().variance
        });
        check("lorentzian", &values, &|t, v| {
            single.widths(&ray(t), v).unwrap().lorentzian
        });
        check("shift", &values, &|t, v| single.shift(&ray(t), v).unwrap());
    }

    #[test]
    fn what_is_no_reflection_or_there_twice_is_refused() {
        let error = |hkl: &[[i32; 3]]| {
            let refused = Single::new(0, &phase(), hkl).unwrap_err();
            refused.to_string()
        };
        assert!(error(&[[1, 0, 2]]).contains("1 0 2 is no reflection"));
        assert!(error(&[[0, 0, 0]]).contains("0 0 0 is no reflection"));
        let twice = error(&[[0, 1, 2], [1, 0, -2]]);
        assert!(twice.contains("1 0 -2 is equivalent"), "{twice}");
    }
}
