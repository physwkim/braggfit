//! Factors on the intensities of single reflections.

use std::collections::HashMap;

use serde::{Deserialize, Serialize};

use crate::extraction::{equivalents, is_same};
use crate::model::Phase;
use crate::terms::{Effect, Parameter, Ray, Term, TermSpec, whole};
use crate::{EngineError, unsupported};

#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct HklFactor {
    /// Any of the equivalents; not whole for a satellite.
    pub hkl: [f64; 3],
    pub value: f64,
}

/// Known corrections of the intensities, for example of a texture that was measured on its own.
/// The equivalents of a reflection share its factor, and one that is not in the list keeps its
/// intensity.
#[derive(Debug)]
pub struct HklFactors {
    phase: usize,
    list: Vec<HklFactor>,
    /// By whole indices, for all equivalents.
    main: HashMap<[i32; 3], f64>,
    satellites: Vec<(Vec<[f64; 3]>, f64)>,
}

impl HklFactors {
    /// `index` is the position of `phase` in [`crate::Setup::phases`].
    pub fn new(index: usize, phase: &Phase, list: &[HklFactor]) -> Result<Self, EngineError> {
        let mut own = Self {
            phase: index,
            list: list.to_vec(),
            main: HashMap::new(),
            satellites: Vec::new(),
        };
        for &HklFactor { hkl, value: factor } in list {
            let [h, k, l] = hkl;
            let refuse = |why: &str| {
                let name = &phase.name;
                Err(unsupported(format!("{name}: factor of {h} {k} {l}: {why}")))
            };
            if !(factor.is_finite() && factor >= 0.0) {
                return refuse("a factor cannot be below 0");
            }
            if hkl.iter().any(|v| !v.is_finite()) || hkl == [0.0; 3] {
                return refuse("this is no reflection");
            }
            if own.of(hkl).is_some() {
                return refuse("it or an equivalent is there twice");
            }
            // Not 0, which other terms divide by.
            let factor = factor.max(1.0e-200);
            let images = equivalents(phase.space_group(), hkl);
            if whole(hkl).is_some() {
                let both = images.into_iter().flat_map(|own| [own, own.map(|v| -v)]);
                own.main
                    .extend(both.filter_map(whole).map(|own| (own, factor)));
            } else {
                own.satellites.push((images, factor));
            }
        }
        Ok(own)
    }

    fn of(&self, hkl: [f64; 3]) -> Option<f64> {
        match whole(hkl) {
            Some(hkl) => self.main.get(&hkl).copied(),
            None => (self.satellites.iter())
                .find(|(images, _)| is_same(images, hkl))
                .map(|(_, factor)| *factor),
        }
    }
}

impl Term for HklFactors {
    fn spec(&self) -> Option<TermSpec> {
        Some(TermSpec::HklFactors {
            phase: self.phase,
            factors: self.list.clone(),
        })
    }

    fn parameters(&self) -> Vec<Parameter> {
        Vec::new()
    }

    fn intensity(&self, ray: &Ray, _values: &[f64]) -> Option<Effect> {
        let factor = (ray.phase == self.phase).then(|| self.of(ray.hkl))??;
        Some(Effect::constant(factor, 0))
    }

    fn unlisted(&self, phase: usize, hkl: [f64; 3]) -> bool {
        phase == self.phase && self.of(hkl).is_none()
    }
}
