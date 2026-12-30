//! A cell that is changed by hand, with what its space group leaves free of it.

use crate::engine::Phase;
use crate::index::Lattice;
use phasesmith_crystallography::SpaceGroup;
use phasesmith_io::{space_group_by_hall_symbol, space_group_by_symbol};

use crate::project::compare::{Trial, has_lattice, symbol, system};
use crate::project::peaks::Listed;
use crate::project::{Command, Snapshot};

pub const CONSTANTS: [&str; 6] = ["a", "b", "c", "alpha", "beta", "gamma"];

/// What a space group says about one constant of the cell.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Tie {
    Free,
    /// As the constant of this index, which is free.
    Same(usize),
    /// An angle in degrees.
    Fixed(f64),
}

#[derive(Clone, Debug)]
pub struct Group {
    /// None for the group of a phase, which need not have one.
    symbols: Option<[String; 2]>,
    pub space_group: SpaceGroup,
    pub ties: [Tie; 6],
}

/// The edges on either side of α, β and γ.
const SIDES: [[usize; 2]; 3] = [[1, 2], [0, 2], [0, 1]];

fn ties(group: &SpaceGroup) -> Result<[Tie; 6], String> {
    // The products of the axes with themselves, then bc, ac and ab.
    let basis = &group.metric_constraints().parameterization_basis;
    let equal = |i: usize, j: usize| basis.iter().all(|row| row[i] == row[j]);
    let edge = |edge: usize| {
        let first = (0..edge).find(|first| equal(*first, edge));
        first.map_or(Tie::Free, Tie::Same)
    };
    let mut ties = [edge(0), edge(1), edge(2), Tie::Free, Tie::Free, Tie::Free];
    for angle in 3..6 {
        let [i, j] = SIDES[angle - 3];
        let alike = |other: &usize| {
            let [k, l] = SIDES[other - 3];
            equal(angle, *other) && equal(i, k) && equal(j, l)
        };
        let cosine = (basis.iter())
            .find(|row| row[i] != 0)
            .map(|row| row[angle] as f64 / row[i] as f64)
            .filter(|_| equal(i, j));
        let has = |cosine: f64| {
            let mut rows = basis.iter();
            rows.all(|row| row[angle] as f64 == cosine * row[i] as f64)
        };
        ties[angle] = if has(0.0) {
            Tie::Fixed(90.0)
        } else if let Some(cosine) = cosine.filter(|own| has(*own)) {
            Tie::Fixed(cosine.acos().to_degrees().round())
        } else if let Some(first) = (3..angle).find(alike) {
            Tie::Same(first)
        } else {
            Tie::Free
        };
    }
    let free = ties.iter().filter(|tie| **tie == Tie::Free).count();
    match free == group.metric_constraints().independent_parameter_count {
        true => Ok(ties),
        false => Err("in this setting the constants of the cell cannot be changed singly".into()),
    }
}

impl Group {
    pub fn named(wanted: &str) -> Result<Self, String> {
        let known = space_group_by_hall_symbol(wanted).or_else(|_| space_group_by_symbol(wanted));
        let known = known.map_err(|_| format!("no space group {wanted:?} is known"))?;
        Ok(Self {
            symbols: Some([symbol(&known), known.hall_symbol.clone()]),
            ties: ties(&known.space_group)?,
            space_group: known.space_group,
        })
    }

    pub fn of(phase: &Phase) -> Result<Self, String> {
        let space_group = phase.space_group().clone();
        Ok(Self {
            symbols: None,
            ties: ties(&space_group)?,
            space_group,
        })
    }

    pub fn symbol(&self) -> Option<&str> {
        self.symbols.as_ref().map(|[symbol, _]| &**symbol)
    }

    pub fn hall(&self) -> Option<&str> {
        self.symbols.as_ref().map(|[_, hall]| &**hall)
    }

    /// The names of what is free.
    pub fn free(&self) -> Vec<&'static str> {
        let own = CONSTANTS.into_iter().zip(self.ties);
        own.filter(|(_, tie)| *tie == Tie::Free)
            .map(|(name, _)| name)
            .collect()
    }

    /// The cell with the free constants of `cell`.
    pub fn tied(&self, cell: [f64; 6]) -> [f64; 6] {
        std::array::from_fn(|i| match self.ties[i] {
            Tie::Free => cell[i],
            Tie::Same(first) => cell[first],
            Tie::Fixed(angle) => angle,
        })
    }

    /// For a new phase with this group.
    pub fn trial(&self, cell: [f64; 6]) -> Result<Trial, String> {
        let mut known = Lattice::ALL.into_iter();
        let lattice = known.find(|own| has_lattice(&self.space_group, *own));
        Ok(Trial {
            system: system(self.space_group.crystal_system()),
            lattice: lattice.ok_or("the lattice of this setting has no letter")?,
            cell: self.tied(cell),
            zero: 0.0,
        })
    }
}

/// The parameter of a cell constant: that of the pattern alone, or the one that patterns share.
fn parameter(snapshot: &Snapshot, [pattern, phase]: [&str; 2], constant: &str) -> Option<String> {
    let names = [
        format!("{pattern}/{phase}/{constant}"),
        format!("{phase}/{constant}"),
    ];
    (names.into_iter()).find(|name| snapshot.params.contains_key(name))
}

/// The cell that a phase has in a pattern, by the present values.
pub fn present(snapshot: &Snapshot, of: [&str; 2], group: &Group) -> Result<[f64; 6], String> {
    let [pattern, phase] = of;
    let mut members = snapshot.experiment.patterns.iter();
    let member = members.find(|own| own.name == pattern);
    let mut phases = member.into_iter().flat_map(|own| &own.setup.phases);
    let own = phases.find(|own| own.name == phase);
    let given = own
        .ok_or_else(|| format!("{pattern} has no phase {phase}"))?
        .cell();
    Ok(group.tied(std::array::from_fn(|i| {
        let name = parameter(snapshot, of, CONSTANTS[i]);
        let value = name.and_then(|name| Some(snapshot.params.get(&name)?.value));
        value.unwrap_or(given[i])
    })))
}

/// What gives a phase the free constants of `cell`.
pub fn commands(
    snapshot: &Snapshot,
    of: [&str; 2],
    group: &Group,
    cell: [f64; 6],
) -> Result<Vec<Command>, String> {
    let free = (0..6).filter(|i| group.ties[*i] == Tie::Free);
    free.map(|i| {
        let constant = CONSTANTS[i];
        let name = parameter(snapshot, of, constant);
        Ok(Command::Set {
            name: name.ok_or_else(|| format!("{} has no parameter {constant}", of[1]))?,
            value: cell[i],
        })
    })
    .collect()
}

/// A peak in use and the reflection nearest to it.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Nearest {
    /// From 0, in the list of the pattern.
    pub peak: usize,
    pub at: f64,
    /// The place of the reflection less that of the peak.
    pub off: f64,
    /// Whether that is within half the width of the peak.
    pub explained: bool,
}

pub fn nearest(peaks: &[Listed], places: &[f64]) -> Vec<Nearest> {
    let used = peaks.iter().enumerate().filter(|(_, own)| own.used);
    let near = used.filter_map(|(peak, own)| {
        let at = own.peak.at;
        let offs = places.iter().map(|place| place - at);
        let off = offs.min_by(|a, b| a.abs().total_cmp(&b.abs()))?;
        Some(Nearest {
            peak,
            at,
            off,
            explained: off.abs() <= 0.5 * own.peak.fwhm,
        })
    });
    near.collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_group_ties_the_cell_as_its_system_does() {
        use Tie::{Fixed, Free, Same};
        let [right, wide] = [Fixed(90.0), Fixed(120.0)];
        for (group, ties) in [
            ("F m -3 m", [Free, Same(0), Same(0), right, right, right]),
            ("P 63/m m c", [Free, Same(0), Free, right, right, wide]),
            ("R -3 c", [Free, Same(0), Free, right, right, wide]),
            ("I 4/m m m", [Free, Same(0), Free, right, right, right]),
            ("P n m a", [Free, Free, Free, right, right, right]),
            ("P 21/c", [Free, Free, Free, right, Free, right]),
            ("P -1", [Free; 6]),
            // R -3 on rhombohedral axes.
            ("-P 3*", [Free, Same(0), Same(0), Free, Same(3), Same(3)]),
        ] {
            assert_eq!(Group::named(group).unwrap().ties, ties, "{group}");
        }
        let hexagonal = Group::named("P 63/m m c").unwrap();
        let cell = hexagonal.tied([3.0, 1.0, 5.0, 1.0, 1.0, 1.0]);
        assert_eq!(cell, [3.0, 3.0, 5.0, 90.0, 90.0, 120.0]);
        assert_eq!(hexagonal.free(), ["a", "c"]);
        assert!(Group::named("P 99").is_err());
    }
}
