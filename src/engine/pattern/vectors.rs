//! The magnetic structure factors of the reflections of a phase.

use crate::magnetic::Complex64;

use super::Model;
use crate::engine::EngineError;
use crate::engine::harmonics::Metric;
use crate::engine::model::Params;
use crate::engine::terms::Effect;

/// In one magnetic domain, of one unit cell in μB, real and imaginary part of the components along unit vectors parallel
/// to a, b and c.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct MagneticFactor {
    /// ∫ M(r) exp(2πi q·r) dr with the form factors and displacements: the magnetic structure
    /// factor.
    pub whole: [[f64; 2]; 3],
    /// Its part across the scattering vector, which alone scatters: the magnetic interaction
    /// vector.
    pub across: [[f64; 2]; 3],
    /// The square of `across` in fm². Their sum over the domains, each times its share, is
    /// [`crate::engine::Reflection::squared`].
    pub squared: f64,
    /// Of the domain in the crystal.
    pub share: f64,
}

impl MagneticFactor {
    fn new(
        whole: [Complex64; 3],
        q: [f64; 3],
        cell: [f64; 6],
        metric: &Metric,
        share: f64,
    ) -> Self {
        let along: Complex64 = (0..3).map(|i| q[i] / cell[i] * whole[i]).sum();
        let raised = metric.q_squared_by_index(q).map(|c| 0.5 * c);
        let square = metric.q_squared(q).0;
        let across: [Complex64; 3] =
            std::array::from_fn(|i| whole[i] - along * raised[i] * cell[i] / square);
        let parts = |own: Complex64| [own.re, own.im];
        let length = |part: fn(&Complex64) -> f64| {
            let own = std::array::from_fn(|i| part(&across[i]) / cell[i]);
            metric.product(own, own).0
        };
        let per_magneton = crate::magnetic::LENGTH_PER_MAGNETON.powi(2);
        Self {
            whole: whole.map(parts),
            across: across.map(parts),
            squared: per_magneton * (length(|c| c.re) + length(|c| c.im)),
            share,
        }
    }
}

impl Model<'_> {
    /// Of the satellites of phase `p`, whose reflections are at `indices`; none for a modulated
    /// structure.
    pub(super) fn magnetic_factors(
        &self,
        p: usize,
        indices: &[[f64; 3]],
        params: &Params,
    ) -> Result<Vec<Option<MagneticFactor>>, EngineError> {
        let phase = &self.phases[p];
        let mut found = vec![None; phase.hkl.len()];
        if let Some(now) = self.waves(p, params)? {
            let cell = self.cell(p, params)?;
            let metric = Metric::new(cell);
            let domains = self.terms.domains(p);
            let at = self.values(params)?;
            let shares: Vec<f64> = (0..domains.len())
                .map(|domain| {
                    let whole = Effect::constant(1.0, at.terms.len());
                    self.terms.of_domain(whole, (p, domain), &at.terms).value
                })
                .collect();
            let satellites = phase.satellites.iter().zip(&indices[phase.hkl.len()..]);
            found.extend(satellites.map(|(satellite, q)| {
                let whole = now.coefficient(satellite.wave, *q, &domains[satellite.domain])?;
                let share = shares[satellite.domain];
                Some(MagneticFactor::new(whole, *q, cell, &metric, share))
            }));
        }
        Ok(found)
    }
}
