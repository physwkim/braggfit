//! The magnetic structure factors of the reflections of a phase.

use hrpd_magnetic::Complex64;

use super::Model;
use crate::EngineError;
use crate::harmonics::Metric;
use crate::model::Params;

/// Of one unit cell in μB, real and imaginary part of the components along unit vectors parallel
/// to a, b and c.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct MagneticFactor {
    /// ∫ M(r) exp(2πi q·r) dr with the form factors and displacements: the magnetic structure
    /// factor.
    pub whole: [[f64; 2]; 3],
    /// Its part across the scattering vector, which alone scatters: the magnetic interaction
    /// vector. Its square times that of [`hrpd_magnetic::LENGTH_PER_MAGNETON`] is
    /// [`crate::Reflection::squared`].
    pub across: [[f64; 2]; 3],
}

impl MagneticFactor {
    fn new(whole: [Complex64; 3], q: [f64; 3], cell: [f64; 6], metric: &Metric) -> Self {
        let along: Complex64 = (0..3).map(|i| q[i] / cell[i] * whole[i]).sum();
        let raised = metric.q_squared_by_index(q).map(|c| 0.5 * c);
        let square = metric.q_squared(q).0;
        let across: [Complex64; 3] =
            std::array::from_fn(|i| whole[i] - along * raised[i] * cell[i] / square);
        let parts = |own: Complex64| [own.re, own.im];
        Self {
            whole: whole.map(parts),
            across: across.map(parts),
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
            let satellites = phase.satellites.iter().zip(&indices[phase.hkl.len()..]);
            found.extend(satellites.map(|(satellite, q)| {
                let whole = now.coefficient(satellite.wave, *q)?;
                Some(MagneticFactor::new(whole, *q, cell, &metric))
            }));
        }
        Ok(found)
    }
}
