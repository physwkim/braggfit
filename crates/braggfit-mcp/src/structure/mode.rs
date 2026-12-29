//! What one symmetry mode, or one representation, does to the atoms by itself.

use std::collections::BTreeMap;

use braggfit_engine::{FourierMoment, MagneticDomain, Moments, Phase, State};
use braggfit_magnetic::Quantity;
use braggfit_project::Snapshot;
use braggfit_project::arrows::{self, Arrow};

use super::{Choice, Structure, placed, with_arrows};
use crate::magnetic::{self, Own, Wanted};

/// Å, or fractions of the cell: less is no displacement.
const STILL: f64 = 1.0e-9;

#[derive(Clone, Debug, PartialEq)]
pub enum Mode {
    /// Names of amplitudes of the model, each with its value, or 1 where that is 0. All other
    /// amplitudes are 0.
    Amplitudes(Vec<String>),
    Representation(Basis),
}

/// Basis vectors of displacements, each with the coefficient 1.
#[derive(Clone, Debug, PartialEq)]
pub struct Basis {
    /// In reciprocal lattice units.
    pub wave: [f64; 3],
    /// From 1, as the representations are listed.
    pub number: usize,
    /// Labels; all atoms if there are none.
    pub atoms: Vec<String>,
    /// From 1, of a single atom; without them the first for each orbit.
    pub vectors: Vec<usize>,
    pub own: Own,
}

/// A phase without the displacements, and what the mode adds to it.
pub(crate) struct Alone {
    pub phase: Phase,
    pub moments: Vec<Arrow>,
    pub shifts: Vec<Arrow>,
}

impl Alone {
    /// With all that the model has, the moments in the first magnetic domain without one named.
    pub fn model(phase: Phase, domain: Option<&MagneticDomain>) -> Result<Self, String> {
        Ok(Self {
            moments: arrows::moments_in(&phase, domain.unwrap_or(&MagneticDomain::FIRST))?,
            shifts: arrows::displacements(&phase)?,
            phase,
        })
    }
}

/// The structure of a phase as [`placed`] has it, or what `mode` alone does to it.
pub fn drawn(
    snapshot: &Snapshot,
    values: &BTreeMap<String, f64>,
    phase: Option<&str>,
    mode: Option<&Mode>,
    choice: &Choice,
) -> Result<Structure, String> {
    let Alone {
        phase,
        moments,
        shifts,
    } = match mode {
        Some(mode) => alone(snapshot, values, phase, mode)?,
        None => Alone::model(placed(snapshot, values, phase)?, None)?,
    };
    with_arrows(&phase, &moments, &shifts, choice)
}

/// The names that [`Mode::Amplitudes`] can have for a phase.
#[must_use]
pub fn amplitudes(snapshot: &Snapshot, phase: &str) -> Vec<String> {
    let start = format!("{phase}/amplitude_");
    let own = snapshot.params.keys();
    own.filter_map(|name| Some(name.strip_prefix(&start)?.to_owned()))
        .collect()
}

pub(crate) fn alone(
    snapshot: &Snapshot,
    values: &BTreeMap<String, f64>,
    phase: Option<&str>,
    mode: &Mode,
) -> Result<Alone, String> {
    let model = placed(snapshot, values, phase)?;
    match mode {
        Mode::Representation(basis) => of_basis(model, basis),
        Mode::Amplitudes(names) => of_amplitudes(snapshot, values, &model.name, names),
    }
}

fn of_amplitudes(
    snapshot: &Snapshot,
    values: &BTreeMap<String, f64>,
    phase: &str,
    names: &[String],
) -> Result<Alone, String> {
    let known = amplitudes(snapshot, phase);
    if known.is_empty() {
        return Err(format!(
            "{phase} has no amplitudes of modes; name a wave vector and a representation"
        ));
    }
    if names.is_empty() {
        return Err("name at least one amplitude".into());
    }
    if let Some(name) = names.iter().find(|name| !known.contains(name)) {
        let known = known.join(", ");
        return Err(format!("{phase} has no amplitude {name}; it has {known}"));
    }
    let with = |chosen: &[String]| {
        let mut own = snapshot.clone();
        for (name, value) in values {
            let param = own.params.get_mut(name);
            param.ok_or_else(|| format!("no parameter {name}"))?.value = *value;
        }
        for name in &known {
            let full = format!("{phase}/amplitude_{name}");
            let param = own.params.get_mut(&full).expect("it is of the parameters");
            param.value = match chosen.contains(name) {
                true if param.value == 0.0 => 1.0,
                true => param.value,
                false => 0.0,
            };
            param.state = State::Fixed;
        }
        magnetic::phase(&own, Some(phase))
    };
    let (parent, moved) = (with(&[])?, with(names)?);
    let shifts = between(&parent, &moved);
    let moments = arrows::moments(&moved)?;
    if shifts.is_empty() && moments == arrows::moments(&parent)? {
        let names = names.join(", ");
        return Err(format!("{names} of {phase} moves no atom and no moment"));
    }
    Ok(Alone {
        phase: parent,
        moments,
        shifts,
    })
}

/// From the atoms of one phase to those of another that differs in the positions alone; none if
/// nothing moves.
fn between(from: &Phase, to: &Phase) -> Vec<Arrow> {
    let [a, b, c, ..] = from.cell();
    let mut all = Vec::new();
    for (own, other) in from.sites().iter().zip(to.sites()) {
        let by: [f64; 3] = std::array::from_fn(|i| other.xyz[i] - own.xyz[i]);
        for operation in from.space_group().operations() {
            let (rotation, translation) = (operation.rotation(), operation.translation());
            let turned = |v: [f64; 3]| -> [f64; 3] {
                std::array::from_fn(|i| (0..3).map(|j| f64::from(rotation[i][j]) * v[j]).sum())
            };
            let (at, by) = (turned(own.xyz), turned(by));
            all.push(Arrow {
                site: own.label.clone(),
                position: std::array::from_fn(|i| {
                    (at[i] + translation[i].as_f64()).rem_euclid(1.0)
                }),
                occupancy: own.occupancy,
                waves: vec![(
                    [0.0; 3],
                    FourierMoment {
                        real: [a * by[0], b * by[1], c * by[2]],
                        imaginary: [0.0; 3],
                    },
                )],
            });
        }
    }
    let still = |own: &Arrow| own.waves[0].1.real.iter().all(|by| by.abs() < STILL);
    if all.iter().all(still) {
        all.clear();
    }
    all
}

fn of_basis(model: Phase, basis: &Basis) -> Result<Alone, String> {
    let moments = arrows::moments(&model)?;
    // The waves of a modulated phase would be added to those of the basis vectors.
    let mut average = model;
    (average.modulated, average.magnetic) = (None, None);
    for label in &basis.atoms {
        magnetic::site(&average, label)?;
    }
    let sites = average.sites().into_iter();
    let sites: Vec<_> = sites
        .filter(|site| basis.atoms.is_empty() || basis.atoms.contains(&site.label))
        .map(|site| (site.label, site.xyz))
        .collect();
    let one = sites.len() == 1;
    if !(one || basis.vectors.is_empty() && basis.own.sublattices.is_empty()) {
        return Err(
            "basis vectors and positions are numbered for each atom: name one atom for them".into(),
        );
    }
    let mut made = None;
    for (label, position) in &sites {
        let found = magnetic::choices(
            &average,
            *position,
            basis.wave,
            Quantity::Displacement,
            &basis.own,
        )?;
        let (count, number) = (found.representations.len(), basis.number);
        let chosen = number.checked_sub(1);
        let (index, chosen) = chosen
            .and_then(|index| Some((index, found.representations.get(index)?)))
            .ok_or_else(|| {
                format!("there is no representation {number}: this wave vector has {count}")
            })?;
        if chosen.vectors.is_empty() {
            continue;
        }
        let mut vectors = Vec::new();
        for own in &basis.vectors {
            let index = own.checked_sub(1);
            vectors.push(index.ok_or("basis vectors are counted from 1")?);
        }
        if vectors.is_empty() {
            for orbit in 0..found.orbits.len() {
                let mut own = chosen.vectors.iter();
                vectors.extend(own.position(|vector| vector.orbit == orbit));
            }
        }
        let wanted = Wanted {
            site: label,
            wave: 0,
            choices: &found,
            representation: index,
            vectors: &vectors,
            form_factor: None,
            multipoles: Vec::new(),
            start: 1.0,
        };
        made = Some(magnetic::with_representation(
            &average,
            made.as_ref(),
            wanted,
        )?);
    }
    let Some(mut made) = made else {
        let number = basis.number;
        return Err(match basis.atoms.is_empty() {
            true => format!("representation {number} moves no atom"),
            false => {
                let atoms = basis.atoms.join(", ");
                format!("representation {number} does not move {atoms}")
            }
        });
    };
    if let Moments::Modes(sites) = &mut made.moments {
        for vector in sites.iter_mut().flat_map(|site| &mut site.modes) {
            vector.real = 1.0;
        }
    }
    // What a basis vector does to an atom is worked out the same way for a moment and for a
    // displacement; only which vectors there are depends on it.
    let mut moving = average.clone();
    moving.magnetic = Some(made);
    Ok(Alone {
        shifts: arrows::moments(&moving)?,
        phase: average,
        moments,
    })
}
