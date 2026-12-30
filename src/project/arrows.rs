//! What the waves of a structure do to each atom of the cell: moments and displacements.

use std::f64::consts::TAU;

use crate::engine::{FourierMoment, MagneticDomain, Moments, Period, Phase, TermSpec};
use crate::magnetic::{
    Complex64, FilledWaves, Harmonic, ModeStructure, Model, Operation, Structure,
};

use crate::project::Snapshot;
use crate::project::magnetic::{applied, constant_factor, mode_model, site};

/// In parts of the cell.
const SAME: f64 = 1.0e-4;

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
fn from_cell(own: &FilledWaves, space: &Superspace, waves: &[Harmonic]) -> Waves {
    let harmonic = |(n, wave): (usize, &Harmonic)| {
        let (k, start) = space.harmonics[n];
        let turn = Complex64::cis(-TAU * (along(k, own.position) + start));
        let made: [Complex64; 3] =
            std::array::from_fn(|i| Complex64::new(wave.cosine[i], wave.sine[i]) * turn);
        let moment = FourierMoment {
            real: made.map(|c| c.re),
            imaginary: made.map(|c| c.im),
        };
        (k, moment)
    };
    waves.iter().enumerate().map(harmonic).collect()
}

type Waves = Vec<([f64; 3], FourierMoment)>;

struct Superspace {
    atoms: Vec<FilledWaves>,
    general: usize,
    /// The wave vector of each and where it is at the origin, in periods.
    harmonics: Vec<([f64; 3], f64)>,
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
    let atoms = built.filled();
    let start = match own.period {
        Period::Incommensurate { .. } => 0.0,
        Period::Commensurate { phase } => phase,
    };
    let most = atoms
        .iter()
        .map(|own| own.shifts.len().max(own.moments.len()));
    let harmonic = |place: usize| {
        let orders = built.model().combination(place).map(f64::from);
        let waves = &built.model().waves;
        let k = |i| {
            (orders.iter().zip(waves))
                .map(|(n, wave)| n * wave[i])
                .sum()
        };
        // Only the one wave of a commensurate structure starts elsewhere.
        (std::array::from_fn(k), orders[0] * start)
    };
    Ok(Some(Superspace {
        harmonics: (0..most.max().unwrap_or(0)).map(harmonic).collect(),
        atoms,
        general: built.general(),
    }))
}

fn label(phase: &Phase, number: usize) -> String {
    phase.sites()[number].label.clone()
}

/// Of a modulated phase what the waves add to the average positions; without waves of position
/// none.
pub fn displacements(phase: &Phase) -> Result<Vec<Arrow>, String> {
    let Some(space) = modulated(phase)? else {
        return Ok(Vec::new());
    };
    let cell = phase.cell();
    let own = space.atoms.iter().filter(|own| !own.shifts.is_empty());
    let arrows = own.map(|own| {
        let mut waves = from_cell(own, &space, &own.shifts);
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

/// The arrangement of the moments in the magnetic domain `number`, counted from 1.
pub fn domain(snapshot: &Snapshot, phase: &str, number: usize) -> Result<MagneticDomain, String> {
    let setups = snapshot.experiment.patterns.iter().map(|own| &own.setup);
    let further = setups
        .flat_map(|setup| {
            let specs = setup.terms.iter().filter_map(|term| term.spec());
            specs.filter_map(|spec| match spec {
                TermSpec::MagneticDomains {
                    phase: own,
                    domains,
                } if setup.phases[own].name == phase => Some(domains),
                _ => None,
            })
        })
        .next();
    let further = further.ok_or_else(|| format!("{phase} has no magnetic domains"))?;
    match number.checked_sub(1) {
        Some(0) => Ok(MagneticDomain::FIRST),
        Some(own) if own <= further.len() => Ok(further[own - 1]),
        _ => Err(format!(
            "{phase} has the magnetic domains 1 to {}",
            further.len() + 1
        )),
    }
}

/// As [`moments`], in a magnetic domain of the phase.
pub fn moments_in(phase: &Phase, domain: &MagneticDomain) -> Result<Vec<Arrow>, String> {
    let mut arrows = arranged(phase, domain)?.0;
    if !domain.turns_atoms {
        return Ok(arrows);
    }
    let places = placed(phase, &arrows, &domain.rotation).ok_or_else(|| {
        format!(
            "{}: the rotation of this magnetic domain takes magnetic atoms to places where there \
             are none, so it cannot be drawn",
            phase.name
        )
    })?;
    for (arrow, place) in arrows.iter_mut().zip(places) {
        arrow.position = place.map(|x| x - (x + 0.5 * SAME).floor());
        let cells = std::array::from_fn(|i| arrow.position[i] - place[i]);
        for (k, own) in &mut arrow.waves {
            let turn = Complex64::cis(-TAU * along(*k, cells));
            let own_turned = turned(own, &domain.rotation, phase.cell());
            let made: [Complex64; 3] = std::array::from_fn(|i| {
                Complex64::new(own_turned.real[i], own_turned.imaginary[i]) * turn
            });
            own.real = made.map(|c| c.re);
            own.imaginary = made.map(|c| c.im);
        }
    }
    Ok(arrows)
}

/// Where the atoms come to by an operation of the space group with this rotation, or by the
/// rotation alone, whichever takes all to atoms of the same site.
fn placed(phase: &Phase, arrows: &[Arrow], rotation: &[[i32; 3]; 3]) -> Option<Vec<[f64; 3]>> {
    let group = phase.space_group();
    let own = group
        .operations()
        .iter()
        .filter(|own| own.rotation() == *rotation);
    let translations = own.map(|own| {
        (own.translation()).map(|part| part.numerator() as f64 / part.denominator() as f64)
    });
    let sites = phase.sites();
    let is_there = |label: &str, x: [f64; 3]| {
        let near = |a: f64, b: f64| (a - b - (a - b).round()).abs() < SAME;
        let mut sites = sites.iter().filter(|site| site.label == label);
        sites.any(|site| {
            group.operations().iter().any(|own| {
                let (rotation, translation) = (own.rotation(), own.translation());
                (0..3).all(|i| {
                    let turned = (0..3).map(|j| f64::from(rotation[i][j]) * site.xyz[j]);
                    let moved = translation[i].numerator() as f64;
                    near(
                        turned.sum::<f64>() + moved / translation[i].denominator() as f64,
                        x[i],
                    )
                })
            })
        })
    };
    translations.chain([[0.0; 3]]).find_map(|translation| {
        let each = arrows.iter().map(|arrow| {
            let place = std::array::from_fn(|i| {
                let turned = (0..3).map(|j| f64::from(rotation[i][j]) * arrow.position[j]);
                turned.sum::<f64>() + translation[i]
            });
            is_there(&arrow.site, place).then_some(place)
        });
        each.collect()
    })
}

/// `rotation` is of coordinates, the moment along unit vectors.
fn turned(moment: &FourierMoment, rotation: &[[i32; 3]; 3], cell: [f64; 6]) -> FourierMoment {
    let turn = |own: [f64; 3]| {
        std::array::from_fn(|i| {
            let each = (0..3).map(|j| f64::from(rotation[i][j]) * cell[i] / cell[j] * own[j]);
            each.sum()
        })
    };
    FourierMoment {
        real: turn(moment.real),
        imaginary: turn(moment.imaginary),
    }
}

/// Besides, the multiplicity of the general position of the magnetic group. Basis vectors come
/// without a group.
pub(crate) fn with_multiplicity(phase: &Phase) -> Result<(Vec<Arrow>, Option<usize>), String> {
    arranged(phase, &MagneticDomain::FIRST)
}

/// As the domain gives the coefficients, but before its rotation where this turns the atoms too.
fn arranged(phase: &Phase, domain: &MagneticDomain) -> Result<(Vec<Arrow>, Option<usize>), String> {
    if let Some(space) = modulated(phase)? {
        let magnetic = |own: &&FilledWaves| {
            !own.moments.is_empty() || own.mean.iter().any(|component| *component != 0.0)
        };
        let arrows = space.atoms.iter().filter(magnetic).map(|own| {
            let mean = FourierMoment {
                real: own.mean,
                imaginary: [0.0; 3],
            };
            let mut waves = vec![([0.0; 3], mean)];
            waves.extend(from_cell(own, &space, &own.moments));
            Arrow {
                site: label(phase, own.atom),
                position: own.position,
                occupancy: own.occupancy,
                waves,
            }
        });
        return Ok((arrows.collect(), Some(space.general)));
    }
    let Some(magnetic) = &phase.magnetic else {
        return Ok((Vec::new(), None));
    };
    let (mut model, sites) = match &magnetic.moments {
        Moments::Atoms(atoms) => {
            let operations = magnetic
                .operations
                .iter()
                .map(|text| Operation::parse(text));
            let mut made = Vec::new();
            for own in atoms {
                let image = Operation::parse(&own.image).map_err(words)?;
                let moments = own.moments.iter().map(|moment| crate::magnetic::Moment {
                    real: moment.real,
                    imaginary: moment.imaginary,
                });
                made.push(crate::magnetic::Atom {
                    position: applied(&image, site(phase, &own.site)?.xyz),
                    occupancy: 1.0,
                    displacement: crate::magnetic::Displacement::Isotropic(0.0),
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
            let mut own = own.clone();
            if let Some(entry) = domain.amplitudes.checked_sub(1) {
                for mode in own.iter_mut().flat_map(|site| &mut site.modes) {
                    let given = mode.domains.get(entry).cloned();
                    mode.amplitudes = given.ok_or("a basis vector lacks this domain")?;
                }
            }
            let model = mode_model(phase, magnetic, &own, |mode, _| [mode.real, mode.imaginary])?;
            let built = ModeStructure::new(model).map_err(words)?;
            let sites = own
                .iter()
                .flat_map(|own| own.images.iter().map(|_| own.site.clone()));
            (built.atoms().clone(), sites.collect())
        }
    };
    for moment in model.atoms.iter_mut().flat_map(|atom| &mut atom.moments) {
        let mut own = FourierMoment {
            real: moment.real,
            imaginary: moment.imaginary,
        };
        if domain.conjugate {
            own.imaginary = own.imaginary.map(|component| -component);
        }
        if !domain.turns_atoms {
            own = turned(&own, &domain.rotation, phase.cell());
        }
        (moment.real, moment.imaginary) = (own.real, own.imaginary);
    }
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
