//! Layers that lie on each other at random.

use serde::{Deserialize, Serialize};

use crate::EngineError;
use crate::model::{Phase, Setup};
use crate::terms::{Effect, Parameter, Ray, Term, TermSpec};
use crate::texture::orbit;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum CellAxis {
    A,
    B,
    C,
}

/// A phase whose cell is `layers` spacings long along `stacking` and has one layer in it, after
/// Ufer et al., Z. Kristallogr. 219 (2004) 519. Its reflections off the axis are the points at
/// which the rods of a layer alone are summed, and are to be broader than the steps between them.
/// The spacing itself is kept in any stacking, so that on the axis there are the reflections of a
/// cell of one spacing, with the strength that they have there.
#[derive(Debug)]
pub struct Turbostratic {
    phase: usize,
    stacking: CellAxis,
    layers: u32,
}

impl Turbostratic {
    /// `index` is the position of `phase` in [`Setup::phases`].
    pub fn new(
        index: usize,
        phase: &Phase,
        stacking: CellAxis,
        layers: u32,
    ) -> Result<Self, EngineError> {
        let refused = |reason: &str| {
            let name = &phase.name;
            Err(EngineError::Unsupported(format!("{name}: {reason}")))
        };
        if layers == 0 {
            return refused("a cell of 0 layer spacings");
        }
        let axis = stacking as usize;
        let planes = std::array::from_fn(|i| i32::from(i == axis));
        let mut across = orbit(phase, planes)?.into_iter().flat_map(|hkl| {
            let off = hkl.into_iter().enumerate().filter(|(i, _)| *i != axis);
            off.map(|(_, index)| index).collect::<Vec<_>>()
        });
        if across.any(|index| index != 0) {
            return refused("the space group turns the stacking axis of the layers into another");
        }
        Ok(Self {
            phase: index,
            stacking,
            layers,
        })
    }

    /// Volume of the cell over that of the layer in it.
    pub(crate) fn dilution(setup: &Setup, index: usize) -> f64 {
        let specs = setup.terms.iter().filter_map(|term| term.spec());
        let mut own = specs.filter_map(|spec| match spec {
            TermSpec::Turbostratic { phase, layers, .. } if phase == index => Some(layers),
            _ => None,
        });
        own.next().map_or(1.0, f64::from)
    }
}

impl Term for Turbostratic {
    fn spec(&self) -> Option<TermSpec> {
        Some(TermSpec::Turbostratic {
            phase: self.phase,
            stacking: self.stacking,
            layers: self.layers,
        })
    }

    fn parameters(&self) -> Vec<Parameter> {
        Vec::new()
    }

    fn intensity(&self, ray: &Ray, _values: &[f64]) -> Option<Effect> {
        if ray.phase != self.phase {
            return None;
        }
        let axis = self.stacking as usize;
        let near = |value: f64| value.abs() < 1.0e-6;
        if (0..3).any(|i| i != axis && !near(ray.hkl[i])) {
            return Some(Effect::constant(1.0, 0));
        }
        let layers = f64::from(self.layers);
        let order = ray.hkl[axis] / layers;
        // Not 0, which other terms divide by.
        let factor = if near(order - order.round()) {
            layers
        } else {
            1.0e-200
        };
        Some(Effect::constant(factor, 0))
    }
}
