//! What the waves of a structure do to each atom of the cell: moments and displacements.

use std::f64::consts::TAU;

use hrpd_engine::{FourierMoment, Moments, Period, Phase};
use hrpd_magnetic::{Complex64, FilledWaves, Harmonic, ModeStructure, Model, Operation, Structure};

use crate::magnetic::{applied, constant_factor, mode_model, site};

fn words(error: impl std::fmt::Display) -> String {
    error.to_string()
}

/// An atom of the cell with a vector, along unit vectors parallel to a, b and c: moments in μ_B,
/// displacements in Å.
#[derive(Clone, Debug, PartialEq)]
pub struct Arrow {
    /// Label of the atom of the phase.
    pub site: String,
    /// From 0 to 1; of a modulated phase the average.
    pub position: [f64; 3],
    pub occupancy: f64,
    /// Wave vectors with what they give, counted from the cell of the atom.
    pub waves: Vec<([f64; 3], FourierMoment)>,
}

fn along(k: [f64; 3], r: [f64; 3]) -> f64 {
    (0..3).map(|i| k[i] * r[i]).sum()
}

impl Arrow {
    /// In the cell at `r`.
    pub fn at(&self, r: [f64; 3]) -> [f64; 3] {
        std::array::from_fn(|i| {
            let each = self.waves.iter().map(|(k, own)| {
                let (sine, cosine) = (TAU * along(*k, r)).sin_cos();
                own.real[i] * cosine + own.imaginary[i] * sine
            });
            each.sum()
        })
    }
}

/// The waves of superspace, which count from the origin, counted from the cell.
fn from_cell(own: &FilledWaves, k: [f64; 3], start: f64, waves: &[Harmonic]) -> Waves {
    let harmonic = |(n, wave): (usize, &Harmonic)| {
        let n = (n + 1) as f64;
        let turn = Complex64::cis(-TAU * n * (along(k, own.position) + start));
        let made: [Complex64; 3] =
            std::array::from_fn(|i| Complex64::new(wave.cosine[i], wave.sine[i]) * turn);
        let moment = FourierMoment {
            real: made.map(|c| c.re),
            imaginary: made.map(|c| c.im),
        };
        (k.map(|c| n * c), moment)
    };
    waves.iter().enumerate().map(harmonic).collect()
}

type Waves = Vec<([f64; 3], FourierMoment)>;

struct Superspace {
    atoms: Vec<FilledWaves>,
    general: usize,
    wave: [f64; 3],
    /// x₄ at the origin.
    start: f64,
}

fn modulated(phase: &Phase) -> Result<Option<Superspace>, String> {
    let Some(own) = &phase.modulated else {
        return Ok(None);
    };
    if let Some(atom) = own.atoms.iter().find(|atom| atom.crenel.is_some()) {
        return Err(format!(
            "{}/{}: an atom with a crenel, which is in some of the cells alone, cannot be drawn",
            phase.name, atom.site
        ));
    }
    let built = own.structure(phase).map_err(words)?;
    let start = match own.period {
        Period::Incommensurate { .. } => 0.0,
        Period::Commensurate { phase } => phase,
    };
    Ok(Some(Superspace {
        atoms: built.filled(),
        general: built.general(),
        wave: built.model().wave,
        start,
    }))
}

fn label(phase: &Phase, number: usize) -> String {
    phase.sites()[number].label.clone()
}

/// Of a modulated phase what the waves add to the average positions; without waves of position
/// none.
pub fn displacements(phase: &Phase) -> Result<Vec<Arrow>, String> {
    let Some(own) = modulated(phase)? else {
        return Ok(Vec::new());
    };
    let (k, start, cell) = (own.wave, own.start, phase.cell());
    let own = own.atoms.iter().filter(|own| !own.shifts.is_empty());
    let arrows = own.map(|own| {
        let mut waves = from_cell(own, k, start, &own.shifts);
        for (_, wave) in &mut waves {
            for (i, length) in cell.into_iter().take(3).enumerate() {
                wave.real[i] *= length;
                wave.imaginary[i] *= length;
            }
        }
        Arrow {
            site: label(phase, own.atom),
            position: own.position,
            occupancy: own.occupancy,
            waves,
        }
    });
    Ok(arrows.collect())
}

/// The moments of all atoms of the cell; none without a magnetic structure.
pub fn moments(phase: &Phase) -> Result<Vec<Arrow>, String> {
    Ok(with_multiplicity(phase)?.0)
}

/// Besides, the multiplicity of the general position of the magnetic group. Basis vectors come
/// without a group.
pub(crate) fn with_multiplicity(phase: &Phase) -> Result<(Vec<Arrow>, Option<usize>), String> {
    if let Some(own) = modulated(phase)? {
        let Superspace {
            atoms,
            general,
            wave,
            start,
        } = own;
        let magnetic = |own: &&FilledWaves| {
            !own.moments.is_empty() || own.mean.iter().any(|component| *component != 0.0)
        };
        let arrows = atoms.iter().filter(magnetic).map(|own| {
            let mean = FourierMoment {
                real: own.mean,
                imaginary: [0.0; 3],
            };
            let mut waves = vec![([0.0; 3], mean)];
            waves.extend(from_cell(own, wave, start, &own.moments));
            Arrow {
                site: label(phase, own.atom),
                position: own.position,
                occupancy: own.occupancy,
                waves,
            }
        });
        return Ok((arrows.collect(), Some(general)));
    }
    let Some(magnetic) = &phase.magnetic else {
        return Ok((Vec::new(), None));
    };
    let (model, sites) = match &magnetic.moments {
        Moments::Atoms(atoms) => {
            let operations = magnetic
                .operations
                .iter()
                .map(|text| Operation::parse(text));
            let mut made = Vec::new();
            for own in atoms {
                let image = Operation::parse(&own.image).map_err(words)?;
                let moments = own.moments.iter().map(|moment| hrpd_magnetic::Moment {
                    real: moment.real,
                    imaginary: moment.imaginary,
                });
                made.push(hrpd_magnetic::Atom {
                    position: applied(&image, site(phase, &own.site)?.xyz),
                    occupancy: 1.0,
                    displacement: hrpd_magnetic::Displacement::Isotropic(0.0),
                    form_factor: constant_factor(),
                    moments: moments.collect(),
                });
            }
            let model = Model {
                cell: phase.cell(),
                operations: operations.collect::<Result<_, _>>().map_err(words)?,
                waves: magnetic.waves.clone(),
                atoms: made,
            };
            let sites: Vec<String> = atoms.iter().map(|own| own.site.clone()).collect();
            (model, sites)
        }
        Moments::Modes(own) => {
            let model = mode_model(phase, magnetic, own, |mode, _| [mode.real, mode.imaginary])?;
            let built = ModeStructure::new(model).map_err(words)?;
            let sites = own
                .iter()
                .flat_map(|own| own.images.iter().map(|_| own.site.clone()));
            (built.atoms().clone(), sites.collect())
        }
    };
    let built = Structure::new(model).map_err(words)?;
    let group = matches!(magnetic.moments, Moments::Atoms(_));
    let arrows = built.filled().into_iter().map(|own| {
        let label = &sites[own.atom];
        let moments = own.moments.iter().map(|moment| FourierMoment {
            real: moment.real,
            imaginary: moment.imaginary,
        });
        Ok(Arrow {
            site: label.clone(),
            position: own.position,
            occupancy: site(phase, label)?.occupancy,
            waves: magnetic.waves.iter().copied().zip(moments).collect(),
        })
    });
    let arrows = arrows.collect::<Result<_, String>>()?;
    Ok((arrows, group.then(|| built.general())))
}
