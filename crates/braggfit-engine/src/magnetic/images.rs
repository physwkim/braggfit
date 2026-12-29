use std::f64::consts::TAU;

use braggfit_magnetic::{self as magnetic, Complex64, Contribution};

use super::{Built, MagneticModel, Now};
use crate::modulated::Satellite;

impl MagneticModel {
    /// What each image of the sites adds to a satellite, for the positions of the sites; `None`
    /// for a modulated structure.
    pub(crate) fn contributions(
        &self,
        now: &Now,
        satellite: &Satellite,
        domains: &[magnetic::Domain],
    ) -> Option<Vec<Contribution>> {
        let reflection = magnetic::Reflection {
            wave: satellite.wave,
            hkl: satellite.hkl,
            spacing: satellite.spacing,
            multiplicity: satellite.multiplicity,
        };
        let domain = &domains[satellite.domain];
        let densities = &now.densities;
        let mut found = match &now.built {
            Built::Atoms(built) => {
                built.contributions(&reflection, domain, |atom, q| densities.at(atom, 0, q))
            }
            Built::Modes(built) => built.contributions(&reflection, domain, |(site, image), q| {
                densities.at(site, image, q)
            }),
            Built::Modulated(_) => return None,
        };
        for own in &mut found {
            let carrier = &self.carriers[own.atom];
            own.atom = carrier.site;
            if matches!(now.built, Built::Modes(_)) {
                continue;
            }
            // The atom is this image of the site.
            let turned = own.turned;
            let at = |a: usize| turned[a] * carrier.image.translation[a];
            let phase = Complex64::cis(TAU * (0..3).map(at).sum::<f64>());
            own.vector = own.vector.map(|v| phase * v);
            own.turned = std::array::from_fn(|j| {
                (0..3)
                    .map(|i| turned[i] * f64::from(carrier.image.rotation[i][j]))
                    .sum()
            });
        }
        Some(found)
    }
}
