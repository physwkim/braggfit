//! Layers that lie on each other at random.

use std::f64::consts::LN_2;

use serde::{Deserialize, Serialize};

use crate::engine::EngineError;
use crate::engine::harmonics::Metric;
use crate::engine::model::{Phase, Setup};
use crate::engine::terms::{Effect, Parameter, Ray, Term, TermSpec, Widths};
use crate::engine::texture::orbit;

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
    broadening: f64,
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
            broadening: 0.0,
        })
    }

    /// Gives the reflections of the rods a Gaussian width besides the others, whose FWHM is
    /// `steps` times the distance along 2θ to the next one of its rod.
    pub fn with_broadening(mut self, steps: f64) -> Result<Self, EngineError> {
        if !(steps >= 0.0 && steps.is_finite()) {
            return Err(EngineError::Unsupported(format!(
                "a broadening of layers by {steps} steps"
            )));
        }
        self.broadening = steps;
        Ok(self)
    }

    fn is_on_axis(&self, hkl: [f64; 3]) -> bool {
        (0..3).all(|i| i == self.stacking as usize || is_near(hkl[i]))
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

fn is_near(value: f64) -> bool {
    value.abs() < 1.0e-6
}

impl Term for Turbostratic {
    fn spec(&self) -> Option<TermSpec> {
        Some(TermSpec::Turbostratic {
            phase: self.phase,
            stacking: self.stacking,
            layers: self.layers,
            broadening: self.broadening,
        })
    }

    fn parameters(&self) -> Vec<Parameter> {
        Vec::new()
    }

    fn intensity(&self, ray: &Ray, _values: &[f64]) -> Option<Effect> {
        if ray.phase != self.phase {
            return None;
        }
        if !self.is_on_axis(ray.hkl) {
            return Some(Effect::constant(1.0, 0));
        }
        let layers = f64::from(self.layers);
        let order = ray.hkl[self.stacking as usize] / layers;
        // Not 0, which other terms divide by.
        let factor = if is_near(order - order.round()) {
            layers
        } else {
            1.0e-200
        };
        Some(Effect::constant(factor, 0))
    }

    /// The points of a rod are s* apart, so that Δ(1/d) = s*·s/|s| to the next one and
    /// Δ2θ = λ Δ(1/d) / cos θ.
    fn widths(&self, ray: &Ray, _values: &[f64]) -> Option<Widths> {
        if ray.phase != self.phase || self.broadening == 0.0 || self.is_on_axis(ray.hkl) {
            return None;
        }
        let metric = Metric::new(ray.cell);
        let moved = |step: f64| {
            let mut hkl = ray.hkl;
            hkl[self.stacking as usize] += step;
            metric.q_squared(hkl)
        };
        let (q, q_by_cell) = metric.q_squared(ray.hkl);
        let (up, down) = (moved(1.0), moved(-1.0));
        let product = 0.25 * (up.0 - down.0);
        let theta = (0.5 * ray.two_theta).to_radians();
        let per_step = (self.broadening * ray.line.wavelength / theta.cos()).to_degrees();
        let unit = per_step * per_step / (8.0 * LN_2 * q);
        let value = unit * product * product;
        Some(Widths {
            variance: Effect {
                value,
                by_two_theta: value * theta.tan() * 1.0_f64.to_radians(),
                by_wavelength: 2.0 * value,
                by_cell: std::array::from_fn(|i| {
                    let by_product = 0.5 * unit * product * (up.1[i] - down.1[i]);
                    by_product - value * q_by_cell[i] / q
                }),
                by_parameters: Vec::new(),
            },
            lorentzian: Effect::constant(0.0, 0),
            form: None,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::engine::terms::tests::{RAY, check_at};

    #[test]
    fn widths_of_the_rods_match_finite_differences() {
        let layers = Turbostratic {
            phase: RAY.phase,
            stacking: CellAxis::C,
            layers: 10,
            broadening: 2.0,
        };
        let of = |ray: &Ray| layers.widths(ray, &[]);
        let cell = [5.0, 9.0, 70.0, 88.0, 97.0, 93.0];
        for hkl in [[1.0, 2.0, 7.0], [-1.0, 0.0, 3.0]] {
            let ray = Ray { hkl, cell, ..RAY };
            check_at("rod", &ray, &[], &|r, _| of(r).unwrap().variance);
        }
        // 2 (180/π) λ cos φ / (c cos θ), cos φ = l d / c
        let ray = Ray {
            hkl: [1.0, 1.0, 8.0],
            cell: [5.0, 9.0, 70.0, 90.0, 90.0, 90.0],
            two_theta: 60.0,
            ..RAY
        };
        let d = ray.cell[..3]
            .iter()
            .zip(ray.hkl)
            .map(|(a, h)| (h / a).powi(2));
        let d = d.sum::<f64>().sqrt().recip();
        let expected = 2.0 * ray.line.wavelength * 8.0 * d / (70.0 * 70.0 * 0.75_f64.sqrt());
        let fwhm = (8.0 * LN_2 * of(&ray).unwrap().variance.value).sqrt();
        assert!((fwhm - expected.to_degrees()).abs() < 1.0e-12);
        let along = |l| Ray {
            hkl: [0.0, 0.0, l],
            ..ray.clone()
        };
        assert!(of(&along(10.0)).is_none());
        let flat = Ray {
            hkl: [1.0, 0.0, 0.0],
            ..ray
        };
        assert!(of(&flat).unwrap().variance.value < 1.0e-20);
    }
}
