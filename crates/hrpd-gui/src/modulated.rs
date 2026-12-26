//! Changes of the waves of a modulated phase, as they are typed.

use hrpd_engine::{
    Crenel, DisplacementWave, Harmonic, Modulated, ModulatedAtom, ModulatedMoment, Period, Phase,
};
use hrpd_mcp::view::operation_text;
use hrpd_project::Command;

pub fn set(phase: &str, modulated: Option<Modulated>) -> Command {
    Command::SetModulated {
        phase: phase.to_owned(),
        modulated,
    }
}

/// What a wave changes along the crystal.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Of {
    Occupancy,
    Position,
    Displacement,
    Crenel,
    PositionInCrenel,
    DisplacementInCrenel,
    Moment,
}

impl Of {
    pub const ALL: [Self; 7] = [
        Self::Occupancy,
        Self::Position,
        Self::Displacement,
        Self::Crenel,
        Self::PositionInCrenel,
        Self::DisplacementInCrenel,
        Self::Moment,
    ];

    pub fn name(self) -> &'static str {
        match self {
            Self::Occupancy => "occupancy",
            Self::Position => "position",
            Self::Displacement => "displacement parameter",
            Self::Crenel => "crenel",
            Self::PositionInCrenel => "position in the crenel",
            Self::DisplacementInCrenel => "displacement parameter in the crenel",
            Self::Moment => "moment",
        }
    }
}

/// Of at least one wave vector.
pub fn started(waves: &[[f64; 3]], operations: Vec<String>, commensurate: bool) -> Modulated {
    let period = match commensurate {
        true => Period::Commensurate { phase: 0.0 },
        false => Period::Incommensurate { order: 1 },
    };
    Modulated {
        operations,
        wave: waves[0],
        further_waves: waves[1..].to_vec(),
        harmonics: Vec::new(),
        satellites: Vec::new(),
        period,
        atoms: Vec::new(),
    }
}

/// With one more harmonic or polynomial, still zero, for an atom that may have none yet, or with a
/// crenel of half the wave. Harmonics that symmetry takes to each other come together.
pub fn with_wave(
    modulated: Modulated,
    phase: &Phase,
    site: &str,
    of: Of,
) -> Result<Modulated, String> {
    let one = with_one(modulated, phase, site, of)?;
    let mut all = one.clone();
    for _ in 0..together(&one) {
        if all.structure(phase).is_ok() {
            return Ok(all);
        }
        all = with_one(all, phase, site, of)?;
    }
    // The engine says of this what is wrong.
    Ok(one)
}

/// How many harmonics can be needed beside one.
fn together(modulated: &Modulated) -> usize {
    match modulated.further_waves.len() {
        0 => 0,
        more => modulated.harmonics.len().max(more + 1),
    }
}

fn with_one(
    mut modulated: Modulated,
    phase: &Phase,
    site: &str,
    of: Of,
) -> Result<Modulated, String> {
    let sites = phase.sites();
    let own = sites.iter().find(|own| own.label == site);
    let own = own.ok_or_else(|| format!("{site}: no such atom"))?;
    let components = own.u_aniso.map_or(1, |six| six.len());
    let centres = match of {
        Of::Crenel | Of::PositionInCrenel | Of::DisplacementInCrenel => modulated
            .crenel_centres(phase, site, &[])
            .map_err(|error| error.to_string())?,
        _ => None,
    };
    let start = || Crenel {
        along: Vec::new(),
        centre: centres.map_or(0.5, |all| all.first().copied().unwrap_or(0.5)),
        width: 0.5,
        position: Vec::new(),
        displacement: Vec::new(),
    };
    let atoms = &mut modulated.atoms;
    let index = atoms.iter().position(|own| own.site == site);
    let index = index.unwrap_or_else(|| {
        atoms.push(ModulatedAtom {
            site: site.to_owned(),
            occupancy: Vec::new(),
            position: Vec::new(),
            displacement: Vec::new(),
            crenel: None,
            moment: None,
        });
        atoms.len() - 1
    });
    let atom = &mut atoms[index];
    match of {
        Of::Occupancy => atom.occupancy.push([0.0; 2]),
        Of::Position => atom.position.push(Harmonic::default()),
        Of::Displacement => atom.displacement.push(DisplacementWave {
            cosine: vec![0.0; components],
            sine: vec![0.0; components],
        }),
        Of::Crenel if atom.crenel.is_some() => return Err(format!("{site} has a crenel")),
        Of::Crenel => atom.crenel = Some(start()),
        Of::PositionInCrenel => {
            let crenel = atom.crenel.get_or_insert_with(start);
            crenel.position.push([0.0; 3]);
        }
        Of::DisplacementInCrenel => {
            let crenel = atom.crenel.get_or_insert_with(start);
            crenel.displacement.push(vec![0.0; components]);
        }
        Of::Moment => {
            let start = || ModulatedMoment {
                form_factor: hrpd_mcp::magnetic::constant(),
                multipoles: Vec::new(),
                mean: [0.0; 3],
                waves: Vec::new(),
            };
            let moment = atom.moment.get_or_insert_with(start);
            moment.waves.push(Harmonic::default());
        }
    }
    Ok(modulated)
}

/// Without the last harmonic of an atom, or without its mean moment if that is all that is left of
/// the moment; nothing if no atom has a wave any more. Harmonics that symmetry takes to each other
/// go together.
pub fn without_last(
    modulated: Modulated,
    phase: &Phase,
    index: usize,
    of: Of,
) -> Option<Modulated> {
    let site = modulated.atoms[index].site.clone();
    let more = together(&modulated);
    let one = without_one(modulated, index, of)?;
    let mut left = one.clone();
    for _ in 0..more {
        if left.structure(phase).is_ok() {
            return Some(left);
        }
        if left.atoms.get(index).is_none_or(|own| own.site != site) {
            break;
        }
        left = without_one(left, index, of)?;
    }
    Some(one)
}

fn without_one(mut modulated: Modulated, index: usize, of: Of) -> Option<Modulated> {
    let atom = &mut modulated.atoms[index];
    match of {
        Of::Occupancy => drop(atom.occupancy.pop()),
        Of::Position => drop(atom.position.pop()),
        Of::Displacement => drop(atom.displacement.pop()),
        Of::Crenel => atom.crenel = None,
        Of::PositionInCrenel => {
            if let Some(own) = &mut atom.crenel {
                own.position.pop();
            }
        }
        Of::DisplacementInCrenel => {
            if let Some(own) = &mut atom.crenel {
                own.displacement.pop();
            }
        }
        Of::Moment => {
            let popped = atom.moment.as_mut().and_then(|own| own.waves.pop());
            if popped.is_none() {
                atom.moment = None;
            }
        }
    }
    let empty = atom.occupancy.is_empty()
        && atom.position.is_empty()
        && atom.displacement.is_empty()
        && atom.crenel.is_none()
        && atom.moment.is_none();
    match empty {
        true => without_atom(modulated, index),
        false => Some(modulated),
    }
}

pub fn without_atom(mut modulated: Modulated, index: usize) -> Option<Modulated> {
    modulated.atoms.remove(index);
    (!modulated.atoms.is_empty()).then_some(modulated)
}

/// Whether every wave is zero and no atom is missing from a part of it. Intensities of satellites go with the square of their sizes, so
/// that a refinement has nothing to follow from there.
pub fn flat(modulated: &Modulated) -> bool {
    let zero = |waves: &[Harmonic]| waves.iter().all(|wave| *wave == Harmonic::default());
    let none = |list: &[f64]| list.iter().all(|value| *value == 0.0);
    modulated.atoms.iter().all(|atom| {
        atom.occupancy.iter().all(|pair| none(pair))
            && zero(&atom.position)
            && (atom.displacement.iter()).all(|wave| none(&wave.cosine) && none(&wave.sine))
            && atom.crenel.as_ref().is_none_or(|own| {
                own.width == 1.0
                    && own.position.iter().all(|vector| none(vector))
                    && own.displacement.iter().all(|list| none(list))
            })
            && atom.moment.as_ref().is_none_or(|own| zero(&own.waves))
    })
}

pub fn operations(text: &str) -> Vec<String> {
    let operations = text.split(';').map(|part| part.trim().to_owned());
    operations.filter(|part| !part.is_empty()).collect()
}

/// The space group with an x4 for each operation: x4 or −x4 as it keeps or reverses k, without a
/// shift along x4, which diffraction has to tell. For several wave vectors x5 and x6 as well, each
/// of which may become a sum or a difference of them.
pub fn suggested(phase: &Phase, waves: &[[f64; 3]]) -> Result<String, String> {
    let group = phase.space_group();
    let count = waves.len();
    let digits = (0..3_usize.pow(count as u32)).map(|n| {
        let digit = |place: usize| [0, 1, -1][n / 3_usize.pow(place as u32) % 3];
        (0..count).map(digit).collect::<Vec<i32>>()
    });
    let mut sums: Vec<Vec<i32>> = digits.collect();
    sums.sort_by_key(|own| own.iter().map(|c| c.abs()).sum::<i32>());
    sums.remove(0);
    let all = group.operations().iter().map(|operation| {
        let rotation = operation.rotation();
        let mut text = operation_text(*operation);
        for k in waves {
            let turned: [f64; 3] = std::array::from_fn(|j| {
                (0..3)
                    .map(|i| k[i] * f64::from(rotation[i][j]))
                    .sum::<f64>()
            });
            let met = sums.iter().find_map(|sum| {
                let left: [f64; 3] = std::array::from_fn(|j| {
                    let there = sum.iter().zip(waves).map(|(n, k)| f64::from(*n) * k[j]);
                    turned[j] - there.sum::<f64>()
                });
                // But for a vector of the reciprocal lattice.
                let is_met = left.iter().all(|c| (c - c.round()).abs() < 1.0e-6);
                is_met.then_some((sum, left))
            });
            let Some((sum, left)) = met else {
                return Err(format!(
                    "{text} of the space group turns k into another direction: give the phase the \
                     symmetry of its average structure that keeps k, or the other wave vectors too"
                ));
            };
            let terms = sum.iter().zip(["x4", "x5", "x6"]);
            let terms = terms.map(|(n, axis)| (f64::from(*n), axis));
            let own = terms.chain(left.into_iter().zip(["x", "y", "z"]));
            let own = own.map(|(c, axis)| {
                let term = if c < 0.0 { "-" } else { "+" };
                format!("{term}{axis}").repeat(c.round().abs() as usize)
            });
            let own = own.collect::<String>();
            text = format!("{text},{}", own.trim_start_matches('+'));
        }
        Ok(text)
    });
    let all: Vec<String> = all.collect::<Result<_, _>>()?;
    Ok(all.join("; "))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn phase(group: &str) -> Phase {
        let cif = include_str!("../../hrpd-engine/tests/data/general.cif");
        let mut phase = Phase::from_cif_text("g", cif.into()).unwrap();
        phase.set_symmetry(&operations(group)).unwrap();
        phase
    }

    #[test]
    fn the_space_group_gets_a_fourth_coordinate() {
        let phase = phase("x,y,z; -x,y+1/2,-z");
        let of = |k| suggested(&phase, &[k]);
        assert_eq!(of([0.0, 0.0, 0.31]).unwrap(), "-x,y+1/2,-z,-x4; x,y,z,x4");
        assert_eq!(of([0.0, 0.31, 0.0]).unwrap(), "-x,y+1/2,-z,x4; x,y,z,x4");
        assert_eq!(of([0.5, 0.31, 0.0]).unwrap(), "-x,y+1/2,-z,x4-x; x,y,z,x4");
        let error = of([0.1, 0.31, 0.0]).unwrap_err();
        assert!(
            error.starts_with("-x,y+1/2,-z of the space group"),
            "{error}"
        );
    }

    #[test]
    fn waves_that_symmetry_exchanges_come_and_go_together() {
        let cif = phase("x,y,z")
            .cif()
            .replace("0.150 0.220 0.310", "0 0.22 0");
        let mut phase = Phase::from_cif_text("g", cif.into()).unwrap();
        phase.set_symmetry(&operations("x,y,z; -x,y,-z")).unwrap();
        let k = [[0.2, 0.3, 0.0], [-0.2, 0.3, 0.0]];
        let text = suggested(&phase, &k).unwrap();
        assert_eq!(text, "-x,y,-z,x5,x4; x,y,z,x4,x5");
        assert!(
            suggested(&phase, &k[..1])
                .unwrap_err()
                .contains("the other wave vectors")
        );
        let none = started(&k, operations(&text), false);
        let both = with_wave(none.clone(), &phase, "Pb1", Of::Position).unwrap();
        assert_eq!(both.atoms[0].position.len(), 2);
        assert_eq!(without_last(both, &phase, 0, Of::Position), None);
        let general = with_wave(none, &phase, "O1", Of::Position).unwrap();
        assert_eq!(general.atoms[0].position.len(), 1);

        let sum = suggested(&phase, &[k[0], [0.0, 0.6, 0.0]]).unwrap();
        assert_eq!(sum, "-x,y,-z,-x4+x5,x5; x,y,z,x4,x5");
    }

    #[test]
    fn waves_come_and_go_from_the_last() {
        let none = started(&[[0.0, 0.0, 0.31]], Vec::new(), false);
        let phase = phase("x,y,z");
        let with = |before, site, of| with_wave(before, &phase, site, of).unwrap();
        let one = with(none, "Pb1", Of::Position);
        let two = with(with(one.clone(), "Pb1", Of::Moment), "O1", Of::Occupancy);
        assert_eq!(two.atoms.len(), 2);
        assert!(flat(&two));
        let one_atom = without_last(two, &phase, 1, Of::Occupancy).unwrap();
        let mean = without_last(one_atom, &phase, 0, Of::Moment).unwrap();
        assert!(mean.atoms[0].moment.is_some());
        let left = without_last(mean, &phase, 0, Of::Moment).unwrap();
        assert_eq!(left, one);
        assert_eq!(without_last(left, &phase, 0, Of::Position), None);
    }

    #[test]
    fn a_crenel_starts_where_symmetry_lets_it() {
        let general = phase("x,y,z");
        let started = || started(&[[0.0, 0.0, 0.31]], Vec::new(), false);
        let made = with_wave(started(), &general, "Pb1", Of::PositionInCrenel).unwrap();
        assert!(!flat(&made));
        let crenel = made.atoms[0].crenel.as_ref().unwrap();
        assert_eq!((crenel.centre, crenel.width), (0.5, 0.5));
        assert_eq!(crenel.position, [[0.0; 3]]);
        let again = with_wave(made.clone(), &general, "Pb1", Of::Crenel);
        assert_eq!(again.unwrap_err(), "Pb1 has a crenel");
        let bare = without_last(made, &general, 0, Of::PositionInCrenel).unwrap();
        assert_eq!(without_last(bare, &general, 0, Of::Crenel), None);

        // An inversion at the atom turns x4 into 0.3 − x4.
        let cif = general.cif().replace("0.150 0.220 0.310", "0 0 0.5");
        let mut held = Phase::from_cif_text("g", cif.into()).unwrap();
        held.set_symmetry(&operations("x,y,z; -x,-y,-z")).unwrap();
        let reversed = Modulated {
            operations: vec!["-x1,-x2,-x3,-x4+0.3,1".into()],
            ..started()
        };
        let made = with_wave(reversed, &held, "Pb1", Of::Crenel).unwrap();
        let centre = made.atoms[0].crenel.as_ref().unwrap().centre;
        assert!((centre - 0.15).abs() < 1.0e-9, "{centre}");
    }
}
