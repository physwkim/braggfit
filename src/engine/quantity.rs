//! Weight fractions of a mixture.

use crate::engine::layers::Turbostratic;
use crate::engine::model::{Fraction, Setup};
use crate::engine::pattern::Contents;
use crate::engine::sampling::gauss_legendre;
use crate::engine::{EngineError, Phase, anomalous};

/// Classical electron radius (Å).
const RADIUS: f64 = 2.817_940_3e-5;
const MICROMETRE: f64 = 1.0e4;
/// Change of a factor between 2θ = 0° and 180° that is worth a warning.
const BY_ANGLE: f64 = 0.01;

/// Mean of exp(−(μ − μ̄)x) over a sphere, for `x` = (μ − μ̄)R: the absorption contrast factor of
/// Brindley (1945) Philos. Mag. 36, 347, in the form of Taylor (1991) Powder Diffr. 6, 2, eq. (2),
/// for rays that pass through, 2θ = 0°, and for rays that return, 2θ = 180°.
fn contrast(x: f64) -> [f64; 2] {
    let (nodes, weights) = gauss_legendre(32);
    let mut factors = [0.0; 2];
    for (node, weight) in nodes.iter().zip(weights) {
        // Half the chord over R; a chord counts by the cross section and by its length.
        let half = 0.5 * (1.0 + node);
        let weight = 3.0 * weight * half * half;
        let path = 4.0 * half * x;
        factors[0] += weight * (-0.5 * path).exp();
        factors[1] += weight
            * match path {
                0.0 => 1.0,
                path => -(-path).exp_m1() / path,
            };
    }
    factors
}

/// The factors hold for 2θ = 180°, which reproduces the published ones of Madsen et al. (2001)
/// J. Appl. Cryst. 34, 409, Table 16. They do not depend on the angle in this model, so the
/// pattern is the same with and without them.
struct Mixture {
    /// Scale × mass × volume of the cell, and that over the density.
    mass: Vec<f64>,
    volume: Vec<f64>,
    /// 1/µm.
    absorption: Vec<f64>,
    radius: Vec<f64>,
}

impl Mixture {
    fn factors(&self, mean: f64) -> Vec<[f64; 2]> {
        (self.absorption.iter().zip(&self.radius))
            .map(|(mu, radius)| contrast((mu - mean) * radius))
            .collect()
    }

    /// The mean absorption follows from the corrected volumes, which follow from it.
    fn solve(&self) -> Vec<[f64; 2]> {
        let excess = |mean: f64| {
            let factors = self.factors(mean);
            let parts = self.volume.iter().zip(&factors).zip(&self.absorption);
            parts
                .map(|((volume, [_, factor]), mu)| volume / factor * (mu - mean))
                .sum::<f64>()
        };
        let mut low = self.absorption.iter().copied().fold(f64::MAX, f64::min);
        let mut high = self.absorption.iter().copied().fold(0.0, f64::max);
        for _ in 0..60 {
            let middle = 0.5 * (low + high);
            match excess(middle) > 0.0 {
                true => low = middle,
                false => high = middle,
            }
        }
        self.factors(0.5 * (low + high))
    }
}

/// The magnetic lines alone belong to the mass of another phase.
fn has_mass(phase: &Phase) -> bool {
    phase.magnetic.as_ref().is_none_or(|m| m.nuclear)
}

/// What does not change in a refinement.
pub(crate) struct Quantities<'a> {
    setup: &'a Setup,
    /// Atomic mass and absorption cross section (Å², mean over the emission lines) by site.
    atoms: Vec<Vec<[f64; 2]>>,
}

impl<'a> Quantities<'a> {
    /// `None` for a single phase.
    pub fn new(setup: &'a Setup) -> Result<Option<Self>, EngineError> {
        let sized = setup.phases.iter().filter(|p| p.particle_um.is_some());
        let corrected = sized.count() > 0;
        for phase in &setup.phases {
            match phase.particle_um {
                None if corrected => {
                    return Err(EngineError::Unsupported(format!(
                        "{} has no particle size; the correction for microabsorption needs one \
                         for every phase",
                        phase.name
                    )));
                }
                Some(size) if !(size.is_finite() && size > 0.0) => {
                    return Err(EngineError::Unsupported(format!(
                        "{}: a particle size of {size} µm",
                        phase.name
                    )));
                }
                _ => {}
            }
        }
        if corrected && !setup.radiation.is_x_ray() {
            return Err(EngineError::Unsupported(
                "the correction for microabsorption is for X-rays alone".into(),
            ));
        }
        // A phase of given or extracted intensities has a scale that says nothing about its mass.
        let mut phases = setup.phases.iter();
        let given = phases.any(|phase| phase.intensities.is_some() || phase.lebail);
        if setup.phases.iter().filter(|p| has_mass(p)).count() < 2 || given {
            return Ok(None);
        }
        let atoms = setup.phases.iter().map(|phase| {
            let masses = anomalous::masses(phase)?;
            let cross_sections = match corrected {
                true => anomalous::absorbed(phase, &setup.lines)?
                    .into_iter()
                    .map(|v| 2.0 * RADIUS * v)
                    .collect(),
                false => vec![0.0; masses.len()],
            };
            Ok(masses
                .into_iter()
                .zip(cross_sections)
                .map(|(mass, cross_section)| [mass, cross_section])
                .collect())
        });
        Ok(Some(Self {
            setup,
            atoms: atoms.collect::<Result<_, EngineError>>()?,
        }))
    }

    /// The fractions, without uncertainties, and what limits the factors.
    pub fn at(&self, contents: &[Contents]) -> (Vec<Fraction>, Vec<String>) {
        let phases = &self.setup.phases;
        let total = |p: usize, field: usize| {
            let atoms = contents[p].atoms.iter().zip(&self.atoms[p]);
            atoms.map(|(n, atom)| n * atom[field]).sum::<f64>()
        };
        let mut mixture = Mixture {
            mass: Vec::new(),
            volume: Vec::new(),
            absorption: Vec::new(),
            radius: Vec::new(),
        };
        for (p, Contents { scale, volume, .. }) in contents.iter().enumerate() {
            let scale = if has_mass(&phases[p]) { *scale } else { 0.0 };
            // Taylor (1991), eq. (8).
            mixture.mass.push(scale * total(p, 0) * volume);
            let filled = volume / Turbostratic::dilution(self.setup, p);
            mixture.volume.push(scale * volume * filled);
            mixture.absorption.push(MICROMETRE * total(p, 1) / filled);
            let size = phases[p].particle_um.unwrap_or(0.0);
            mixture.radius.push(0.5 * size);
        }
        let corrected = phases.iter().any(|phase| phase.particle_um.is_some());
        let factors = match corrected {
            true => mixture.solve(),
            false => vec![[1.0; 2]; phases.len()],
        };
        let parts = mixture.mass.iter().zip(&factors);
        let parts: Vec<f64> = parts.map(|(mass, [_, factor])| mass / factor).collect();
        let sum: f64 = parts.iter().sum();
        if sum.is_nan() || sum <= 0.0 {
            return (Vec::new(), Vec::new());
        }
        let mut warnings = Vec::new();
        let mut fractions = Vec::new();
        for ((phase, part), [through, back]) in phases.iter().zip(parts).zip(factors) {
            if !has_mass(phase) {
                continue;
            }
            if (through / back - 1.0).abs() > BY_ANGLE {
                warnings.push(format!(
                    "{}: the particles are too coarse for one microabsorption factor, {through:.3} \
                     at low and {back:.3} at high angles",
                    phase.name
                ));
            }
            fractions.push(Fraction {
                phase: phase.name.clone(),
                value: part / sum,
                esd: None,
                microabsorption: phase.particle_um.map(|_| back),
            });
        }
        (fractions, warnings)
    }
}

#[cfg(test)]
mod tests {
    use std::sync::Arc;

    use std::path::Path;

    use super::*;
    use crate::engine::{Line, Radiation, Sampling};

    /// Sample 1g of Madsen et al. (2001): weighed percentages, and the number of formula units
    /// with their mass in the cell of volume V.
    const SAMPLE: [(&str, f64, f64); 3] = [
        ("corundum", 31.37, 6.0 * 101.961),
        ("fluorite", 34.42, 4.0 * 78.074),
        ("zincite", 34.21, 2.0 * 81.379),
    ];

    fn setup(sizes: [Option<f64>; 3]) -> Setup {
        let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/engine/data");
        let phases = SAMPLE.iter().zip(sizes).map(|((name, ..), size)| {
            let mut phase = Phase::from_cif(name, &data.join(format!("{name}.cif"))).unwrap();
            phase.particle_um = size;
            phase
        });
        Setup {
            data: Arc::new(crate::io::Pattern {
                two_theta: vec![20.0, 20.1, 20.2],
                intensity: vec![1.0; 3],
                sigma: None,
            }),
            sampling: Sampling::Point,
            weighting: None,
            lines: vec![Line::sharp(1.541)],
            radiation: Radiation::XRay { polarization: 0.5 },
            axial: None,
            radius_mm: None,
            shape: None,
            phases: phases.collect(),
            background_terms: 0,
            background_parts: Vec::new(),
            background_filter: None,
            background_least: None,
            max_iterations: 1,
            terms: Vec::new(),
        }
    }

    /// Scales that stand for the weighed composition once divided by `factors`, and the
    /// absorption changed to Table 3 (cm² / g) if `published`.
    fn fractions(
        sizes: [Option<f64>; 3],
        factors: [f64; 3],
        published: bool,
    ) -> (Vec<Fraction>, Vec<String>) {
        let setup = setup(sizes);
        let model = crate::engine::pattern::Model::new(&setup).unwrap();
        let mut contents = model
            .contents(&crate::engine::initial_parameters(&setup).unwrap())
            .unwrap();
        let mut quantities = Quantities::new(&setup).unwrap().unwrap();
        for (p, (_, weighed, mass)) in SAMPLE.into_iter().enumerate() {
            contents[p].scale = weighed * factors[p] / (mass * contents[p].volume);
            if published {
                for atom in &mut quantities.atoms[p] {
                    atom[1] = MASS_ABSORPTION[p] * atom[0] / PER_GRAM;
                }
            }
        }
        quantities.at(&contents)
    }

    const MASS_ABSORPTION: [f64; 3] = [31.4, 95.6, 49.3];
    /// cm² / g in Å² / u.
    const PER_GRAM: f64 = 6.022_140_76e7;

    #[test]
    fn scales_give_the_weighed_composition() {
        let (found, warnings) = fractions([None; 3], [1.0; 3], false);
        assert!(warnings.is_empty());
        for (fraction, (name, weighed, _)) in found.iter().zip(SAMPLE) {
            assert_eq!(fraction.phase, name);
            assert!((100.0 * fraction.value - weighed).abs() < 2e-3);
            assert_eq!(fraction.microabsorption, None);
        }
    }

    /// Table 3 (cm² / g). Ours leaves out the scattering, 3 % of the attenuation of zincite.
    #[test]
    fn mass_absorption_agrees_with_the_published_values() {
        let setup = setup([Some(1.0); 3]);
        let quantities = Quantities::new(&setup).unwrap().unwrap();
        let counts = [[12.0, 18.0], [4.0, 8.0], [2.0, 2.0]];
        for ((atoms, counts), expected) in quantities.atoms.iter().zip(counts).zip(MASS_ABSORPTION)
        {
            let sum =
                |field: usize| -> f64 { atoms.iter().zip(counts).map(|(a, n)| n * a[field]).sum() };
            let found = sum(1) * PER_GRAM / sum(0);
            assert!((found / expected - 1.0).abs() < 0.05);
        }
    }

    /// Table 16, replicates 1, 3 and 4.
    #[test]
    fn factors_agree_with_the_published_ones() {
        for (sizes, factors) in [
            ([8.4, 13.0, 11.6], [1.076, 0.942, 0.968]),
            ([0.5, 0.8, 0.7], [1.004, 0.996, 0.998]),
            ([28.0, 3.6, 1.4], [1.290, 0.985, 0.997]),
        ] {
            let (found, warnings) = fractions(sizes.map(Some), factors, true);
            for ((fraction, factor), (_, weighed, _)) in found.iter().zip(factors).zip(SAMPLE) {
                let got = fraction.microabsorption.unwrap();
                assert!((got - factor).abs() < 0.006);
                assert!((100.0 * fraction.value - weighed).abs() < 0.2);
            }
            assert_eq!(warnings.len(), usize::from(sizes[0] > 20.0), "{warnings:?}");
        }
    }

    #[test]
    fn no_contrast_leaves_the_mass_alone() {
        assert!(contrast(0.0).iter().all(|f| (f - 1.0).abs() < 1e-14));
        for x in [-1.0, -1e-3, 1e-3, 1.0, 10.0] {
            // ∫ 3h² exp(−2hx) dh over 0..1
            let a: f64 = 2.0 * x;
            let through = match a.abs() < 0.1 {
                true => 1.0 - 0.75 * a + 0.3 * a * a,
                false => 3.0 * (2.0 - (-a).exp() * (a * a + 2.0 * a + 2.0)) / a.powi(3),
            };
            assert!((contrast(x)[0] / through - 1.0).abs() < 1e-8);
        }
    }

    #[test]
    fn a_size_for_some_phases_only_is_refused() {
        let error = |sizes| Quantities::new(&setup(sizes)).map(|_| ()).unwrap_err();
        assert!(
            error([Some(1.0), None, Some(1.0)])
                .to_string()
                .contains("fluorite")
        );
        assert!(
            error([Some(1.0), Some(0.0), Some(1.0)])
                .to_string()
                .contains("0 µm")
        );
    }
}
