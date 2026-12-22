//! Changes of the waves of a modulated phase, as they are typed.

use hrpd_engine::{Harmonic, Modulated, ModulatedAtom, ModulatedMoment, Period, Phase};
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
    Moment,
}

impl Of {
    pub const ALL: [Self; 3] = [Self::Occupancy, Self::Position, Self::Moment];

    pub fn name(self) -> &'static str {
        match self {
            Self::Occupancy => "occupancy",
            Self::Position => "position",
            Self::Moment => "moment",
        }
    }
}

pub fn started(k: [f64; 3], operations: Vec<String>, commensurate: bool) -> Modulated {
    let period = match commensurate {
        true => Period::Commensurate { phase: 0.0 },
        false => Period::Incommensurate { order: 1 },
    };
    Modulated {
        operations,
        wave: k,
        period,
        atoms: Vec::new(),
    }
}

/// With one more harmonic, still zero, for an atom that may have none yet.
pub fn with_wave(mut modulated: Modulated, site: &str, of: Of) -> Modulated {
    let atoms = &mut modulated.atoms;
    let index = atoms.iter().position(|own| own.site == site);
    let index = index.unwrap_or_else(|| {
        atoms.push(ModulatedAtom {
            site: site.to_owned(),
            occupancy: Vec::new(),
            position: Vec::new(),
            moment: None,
        });
        atoms.len() - 1
    });
    let atom = &mut atoms[index];
    match of {
        Of::Occupancy => atom.occupancy.push([0.0; 2]),
        Of::Position => atom.position.push(Harmonic::default()),
        Of::Moment => {
            let start = || ModulatedMoment {
                form_factor: hrpd_mcp::magnetic::constant(),
                mean: [0.0; 3],
                waves: Vec::new(),
            };
            let moment = atom.moment.get_or_insert_with(start);
            moment.waves.push(Harmonic::default());
        }
    }
    modulated
}

/// Without the last harmonic of an atom, or without its mean moment if that is all that is left of
/// the moment; nothing if no atom has a wave any more.
pub fn without_last(mut modulated: Modulated, index: usize, of: Of) -> Option<Modulated> {
    let atom = &mut modulated.atoms[index];
    match of {
        Of::Occupancy => drop(atom.occupancy.pop()),
        Of::Position => drop(atom.position.pop()),
        Of::Moment => {
            let popped = atom.moment.as_mut().and_then(|own| own.waves.pop());
            if popped.is_none() {
                atom.moment = None;
            }
        }
    }
    let empty = atom.occupancy.is_empty() && atom.position.is_empty() && atom.moment.is_none();
    match empty {
        true => without_atom(modulated, index),
        false => Some(modulated),
    }
}

pub fn without_atom(mut modulated: Modulated, index: usize) -> Option<Modulated> {
    modulated.atoms.remove(index);
    (!modulated.atoms.is_empty()).then_some(modulated)
}

/// Whether every wave is zero. Intensities of satellites go with the square of their sizes, so
/// that a refinement has nothing to follow from there.
pub fn flat(modulated: &Modulated) -> bool {
    let zero = |waves: &[Harmonic]| waves.iter().all(|wave| *wave == Harmonic::default());
    modulated.atoms.iter().all(|atom| {
        atom.occupancy.iter().all(|pair| *pair == [0.0; 2])
            && zero(&atom.position)
            && atom.moment.as_ref().is_none_or(|own| zero(&own.waves))
    })
}

pub fn operations(text: &str) -> Vec<String> {
    let operations = text.split(';').map(|part| part.trim().to_owned());
    operations.filter(|part| !part.is_empty()).collect()
}

/// The space group with an x4 for each operation: x4 or −x4 as it keeps or reverses k, without a
/// shift along x4, which diffraction has to tell.
pub fn suggested(phase: &Phase, k: [f64; 3]) -> Result<String, String> {
    let group = phase.space_group();
    let all = group.operations().iter().map(|operation| {
        let rotation = operation.rotation();
        let turned: [f64; 3] = std::array::from_fn(|j| {
            (0..3)
                .map(|i| k[i] * f64::from(rotation[i][j]))
                .sum::<f64>()
        });
        let text = operation_text(*operation);
        for (sign, fourth) in [(1.0, "x4"), (-1.0, "-x4")] {
            let left: [f64; 3] = std::array::from_fn(|j| turned[j] - sign * k[j]);
            if left.iter().any(|c| (c - c.round()).abs() > 1.0e-6) {
                continue;
            }
            // k is met again but for a vector of the reciprocal lattice.
            let own = left.iter().zip(["x", "y", "z"]).map(|(c, axis)| {
                let term = if *c < 0.0 { "-" } else { "+" };
                format!("{term}{axis}").repeat(c.round().abs() as usize)
            });
            return Ok(format!("{text},{fourth}{}", own.collect::<String>()));
        }
        Err(format!(
            "{text} of the space group turns k into another direction: give the phase the symmetry \
             of its average structure that keeps k"
        ))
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
        let of = |k| suggested(&phase, k);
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
    fn waves_come_and_go_from_the_last() {
        let none = started([0.0, 0.0, 0.31], Vec::new(), false);
        let one = with_wave(none, "Pb1", Of::Position);
        let two = with_wave(
            with_wave(one.clone(), "Pb1", Of::Moment),
            "O1",
            Of::Occupancy,
        );
        assert_eq!(two.atoms.len(), 2);
        assert!(flat(&two));
        let one_atom = without_last(two, 1, Of::Occupancy).unwrap();
        let mean = without_last(one_atom, 0, Of::Moment).unwrap();
        assert!(mean.atoms[0].moment.is_some());
        let left = without_last(mean, 0, Of::Moment).unwrap();
        assert_eq!(left, one);
        assert_eq!(without_last(left, 0, Of::Position), None);
    }
}
