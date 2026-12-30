//! The magnetic reflections of a phase atom by atom, for a search that moves the atoms.

use super::Model;
use crate::engine::experiment::{Patterns, Reflections, Stack};
use crate::engine::known::resolve;
use crate::engine::model::{Params, Setup};
use crate::engine::modulated::Waves;
use crate::engine::terms::Effect;
use crate::engine::{EngineError, unsupported};

/// What one image of a site adds to the magnetic interaction vector of a reflection.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SiteImage {
    /// Of the sites of the phase.
    pub site: usize,
    /// With the site at x it adds `vector`·exp(2πi `turned`·x).
    pub turned: [f64; 3],
    /// In fm along three orthogonal axes, real and imaginary part. Linear in the moments.
    pub vector: [[f64; 2]; 3],
}

/// A magnetic reflection in one magnetic domain.
#[derive(Clone, Debug, PartialEq)]
pub struct MagneticImages {
    pub hkl: [f64; 3],
    pub multiplicity: u32,
    /// Of the domain in the crystal.
    pub share: f64,
    pub domain: usize,
    /// As many and in the same order at all values of the moments. The square of the length of
    /// their sum is [`crate::engine::MagneticFactor::squared`].
    pub images: Vec<SiteImage>,
}

/// Of the magnetic reflections of a phase with these moments. The sites count with the
/// multiplicity that they have where `params` puts them.
pub fn magnetic_images(
    setup: &Setup,
    phase: &str,
    params: &Params,
) -> Result<Vec<MagneticImages>, EngineError> {
    let p = (setup.phases.iter())
        .position(|own| own.name == phase)
        .ok_or_else(|| unsupported(format!("no phase is named {phase}")))?;
    if setup.phases[p].modulated.is_some() {
        return Err(unsupported(format!(
            "{phase} is modulated: its atoms have no single places that a reflection could be \
             the sum over"
        )));
    }
    let patterns = Patterns::from(setup);
    let params = resolve(patterns.clone(), params)?;
    let stack = Stack::new(&patterns, &Reflections::Calculated(&params))?;
    let part = &stack.parts[0];
    part.model.magnetic_images(p, &part.local(&params)?)
}

impl Model<'_> {
    fn magnetic_images(
        &self,
        p: usize,
        params: &Params,
    ) -> Result<Vec<MagneticImages>, EngineError> {
        let phase = &self.phases[p];
        let (Some(Waves::Magnetic(model)), Some(now)) = (&phase.waves, self.waves(p, params)?)
        else {
            return Ok(Vec::new());
        };
        let indices = self.indices(p, params)?;
        let domains = self.terms.domains(p);
        let at = self.values(params)?;
        let found = (phase.satellites.iter().zip(&indices[phase.hkl.len()..])).filter_map(
            |(satellite, &hkl)| {
                let whole = Effect::constant(1.0, at.terms.len());
                let share = self
                    .terms
                    .of_domain(whole, (p, satellite.domain), &at.terms);
                let images = model.contributions(&now, satellite, &domains)?;
                Some(MagneticImages {
                    hkl,
                    multiplicity: satellite.multiplicity,
                    share: share.value,
                    domain: satellite.domain,
                    images: (images.into_iter())
                        .map(|own| SiteImage {
                            site: own.atom,
                            turned: own.turned,
                            vector: own.vector.map(|v| [v.re, v.im]),
                        })
                        .collect(),
                })
            },
        );
        Ok(found.collect())
    }
}
