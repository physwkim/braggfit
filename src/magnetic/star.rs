use crate::magnetic::cell::Cell;
use crate::magnetic::operation::{Member, close, is_lattice, is_whole, rotate, turn};
use crate::magnetic::structure::{SAME_SITE, fits};
use crate::magnetic::{Error, Operation};

/// The space group of the crystal without magnetic order; time reversal by itself is understood.
pub struct SpaceGroup {
    cell: Cell,
    /// Of the given cell, so with the centring translations; the identity first.
    members: Vec<Member>,
}

/// The wave vectors that the space group makes of one.
pub struct Star {
    pub(crate) cell: Cell,
    /// The given wave vector first.
    pub arms: Vec<Arm>,
    /// The arm equivalent to −k; that and k make one wave of moments.
    pub opposite: Option<usize>,
    /// The little group: the operations that keep the first arm, one for each rotation, the
    /// identity first. Lattice and centring translations are left out.
    pub little_group: Vec<Operation>,
    /// The same with the centring translations.
    pub(crate) little: Vec<Member>,
    members: Vec<Member>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Arm {
    /// Equal to an equivalent vector of another program up to a vector of the reciprocal lattice.
    pub k: [f64; 3],
    /// Takes the first arm to this one.
    pub operation: Operation,
}

/// Atoms of one cell that the little group makes of one.
#[derive(Clone, Debug, PartialEq)]
pub struct Orbit {
    /// Each takes the given position to an atom.
    pub images: Vec<Operation>,
    pub positions: Vec<[f64; 3]>,
}

impl SpaceGroup {
    /// From generators or the whole group, with the centring translations.
    pub fn new(cell: [f64; 6], operations: &[Operation]) -> Result<Self, Error> {
        let cell = Cell::new(cell)?;
        for (number, operation) in operations.iter().enumerate() {
            if operation.reverses_time || !operation.extra.is_empty() {
                return Err(Error::Paramagnetic { operation: number });
            }
            if !fits(operation, &cell) {
                return Err(Error::Metric { operation: number });
            }
        }
        let members = close(operations, &[])?;
        Ok(Self { cell, members })
    }

    /// The components of `k` have to hold their special values to 0.0001: 0.3333 is 1/3, 0.333
    /// is not.
    pub fn star(&self, k: [f64; 3]) -> Star {
        let centring: Vec<[f64; 3]> = self
            .members
            .iter()
            .filter(|m| m.rotation == self.members[0].rotation)
            .map(|m| m.translation)
            .collect();
        let equivalent = |p: [f64; 3], q: [f64; 3]| {
            let difference: [f64; 3] = std::array::from_fn(|a| (p[a] - q[a]).round());
            is_lattice(std::array::from_fn(|a| p[a] - q[a]))
                && centring
                    .iter()
                    .all(|t| is_whole((0..3).map(|a| difference[a] * t[a]).sum()))
        };
        let mut arms: Vec<Arm> = Vec::new();
        let mut little = Vec::new();
        for member in &self.members {
            let turned = turn(k, &inverse(&self.members, member));
            if equivalent(turned, k) {
                little.push(member.clone());
            }
            if !arms.iter().any(|arm| equivalent(arm.k, turned)) {
                arms.push(Arm {
                    k: turned,
                    operation: plain(member),
                });
            }
        }
        let mut little_group: Vec<Operation> = Vec::new();
        for member in &little {
            if !little_group.iter().any(|o| o.rotation == member.rotation) {
                little_group.push(plain(member));
            }
        }
        let opposite = arms.iter().position(|arm| equivalent(arm.k, k.map(|c| -c)));
        Star {
            cell: self.cell.clone(),
            arms,
            opposite,
            little_group,
            little,
            members: self.members.clone(),
        }
    }
}

impl Star {
    /// The atoms in one cell of the site at `position`, by orbits of the little group. The first
    /// orbit has the given atom first.
    pub fn orbits(&self, position: [f64; 3]) -> Vec<Orbit> {
        let mut orbits: Vec<Orbit> = Vec::new();
        for member in &self.members {
            let start = image(member, position).1;
            if orbits.iter().any(|o| find(&o.positions, start).is_some()) {
                continue;
            }
            let mut orbit = Orbit {
                images: Vec::new(),
                positions: Vec::new(),
            };
            for second in &self.little {
                let (operation, place) = image(&second.after(member), position);
                if find(&orbit.positions, place).is_none() {
                    orbit.images.push(operation);
                    orbit.positions.push(place);
                }
            }
            orbits.push(orbit);
        }
        orbits
    }

    /// The same atoms with those at `listed` first, in that order and in the cells named there.
    /// All of them are of the site at `position`.
    pub fn orbits_from(
        &self,
        position: [f64; 3],
        listed: &[[f64; 3]],
    ) -> Result<Vec<Orbit>, Error> {
        let mut rest = self.orbits(position);
        let mut orbits: Vec<(usize, Orbit)> = Vec::new();
        for &place in listed {
            let found = rest.iter().enumerate().find_map(|(number, orbit)| {
                find(&orbit.positions, place).map(|(atom, cells)| (number, atom, cells))
            });
            let (number, atom, cells) = found.ok_or(Error::Sublattice(place))?;
            let mut operation = rest[number].images.remove(atom);
            let mut at = rest[number].positions.remove(atom);
            for a in 0..3 {
                operation.translation[a] += cells[a];
                at[a] += cells[a];
            }
            let known = orbits.iter().position(|(own, _)| *own == number);
            let known = known.unwrap_or_else(|| {
                let empty = Orbit {
                    images: Vec::new(),
                    positions: Vec::new(),
                };
                orbits.push((number, empty));
                orbits.len() - 1
            });
            orbits[known].1.images.push(operation);
            orbits[known].1.positions.push(at);
        }
        for (number, orbit) in rest.into_iter().enumerate() {
            match orbits.iter_mut().find(|(own, _)| *own == number) {
                Some((_, own)) => {
                    own.images.extend(orbit.images);
                    own.positions.extend(orbit.positions);
                }
                None => orbits.push((number, orbit)),
            }
        }
        Ok(orbits.into_iter().map(|(_, orbit)| orbit).collect())
    }
}

/// The rotation part of the inverse, which is in every group with the member.
fn inverse(members: &[Member], member: &Member) -> [[i32; 3]; 3] {
    let one = members[0].rotation;
    members
        .iter()
        .find(|other| other.after(member).rotation == one)
        .map_or(one, |other| other.rotation)
}

fn plain(member: &Member) -> Operation {
    Operation {
        rotation: member.rotation,
        translation: member.translation,
        reverses_time: false,
        extra: Vec::new(),
    }
}

/// The member with the lattice translation that brings the image of `position` into the first
/// cell, and the image.
fn image(member: &Member, position: [f64; 3]) -> (Operation, [f64; 3]) {
    let mut operation = plain(member);
    let turned = rotate(&member.rotation, position);
    let place = std::array::from_fn(|a| {
        let cells = (turned[a] + operation.translation[a] + SAME_SITE).floor();
        operation.translation[a] -= cells;
        turned[a] + operation.translation[a]
    });
    (operation, place)
}

/// The atom at `place` but for a lattice translation, which is returned with it.
pub(crate) fn find(positions: &[[f64; 3]], place: [f64; 3]) -> Option<(usize, [f64; 3])> {
    positions.iter().enumerate().find_map(|(i, known)| {
        let shift: [f64; 3] = std::array::from_fn(|a| place[a] - known[a]);
        let cells = shift.map(f64::round);
        (0..3)
            .all(|a| (shift[a] - cells[a]).abs() < SAME_SITE)
            .then_some((i, cells))
    })
}
