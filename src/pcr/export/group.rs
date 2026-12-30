use std::collections::{BTreeMap, BTreeSet};

use crate::engine::{centring_vectors, setting_symbol};
use moyo::data::hall_symbol_entry;
use phasesmith_crystallography::{SpaceGroup, SymmetryOperation};
use phasesmith_io::space_group_by_hall_symbol;

use super::at;
use crate::pcr::convert::space_group;
use crate::pcr::convert::symmetry::{centred_triclinic, own_group, reflections_agree, written};
use crate::pcr::model::Symmetry;

pub struct Named {
    pub symbol: String,
    /// The operators, where no symbol has the same.
    pub symmetry: Option<Symmetry>,
}

fn operators(group: &SpaceGroup) -> BTreeSet<String> {
    group.operations().iter().copied().map(written).collect()
}

/// A symbol that our own reader takes for exactly this group, or the operators beside a symbol
/// of the same absences.
pub fn named(group: &SpaceGroup) -> Option<Named> {
    let own = operators(group);
    let mut alike = Vec::new();
    for number in 1..=530 {
        let entry = hall_symbol_entry(number)?;
        let Ok(info) = space_group_by_hall_symbol(entry.hall_symbol) else {
            continue;
        };
        if info.space_group.operations().len() != own.len() {
            continue;
        }
        let symbol = setting_symbol(&info);
        if operators(&info.space_group) == own {
            let [origin, axes] = [":1", ":R"].map(|end| format!("{}{end}", info.hm_symbol));
            for symbol in [symbol, info.hm_symbol.clone(), origin, axes] {
                let read = space_group(&symbol);
                if read.is_some_and(|read| operators(&read.space_group) == own) {
                    return Some(Named {
                        symbol,
                        symmetry: None,
                    });
                }
            }
        }
        if reflections_agree(&info.space_group, group) {
            alike.push(info.hm_symbol.clone());
        }
    }
    for lattice in ["A", "B", "C", "I", "F"] {
        for symbol in ["1", "-1"].map(|end| format!("{lattice} {end}")) {
            let read = centred_triclinic(&symbol);
            if read.is_some_and(|(_, read)| operators(&read.group) == own) {
                return Some(Named {
                    symbol,
                    symmetry: None,
                });
            }
        }
    }
    let with_operators = |symbol: String, symmetry: &Symmetry| {
        let of_symbol = space_group(&symbol)?.space_group;
        let read = own_group(symmetry, &symbol, &of_symbol).ok()?;
        (operators(&read.group) == own).then(|| Named {
            symbol,
            symmetry: Some(symmetry.clone()),
        })
    };
    let few = symmetry(group);
    let known = (alike.into_iter()).find_map(|symbol| with_operators(symbol, &few));
    known.or_else(|| {
        // Translations that are no lattice of a symbol stand among the operators.
        let has_centre = own.contains("-x,-y,-z");
        let symbol = if has_centre { "P -1" } else { "P 1" };
        let every = listed(every(group, has_centre), has_centre, laue(group));
        with_operators(symbol.into(), &every).filter(|_| own.len() <= 48)
    })
}

/// The operators as they are, with one of each two that the centre joins.
fn every(group: &SpaceGroup, has_centre: bool) -> Vec<String> {
    let mut kept: Vec<String> = vec!["x,y,z".into()];
    let mut joined: BTreeSet<String> = BTreeSet::new();
    joined.insert("x,y,z".into());
    if has_centre {
        joined.insert("-x,-y,-z".into());
    }
    for operation in group.operations().iter().copied() {
        if !joined.insert(written(operation)) {
            continue;
        }
        if let Some(opposite) = has_centre.then(|| opposite(&operation)).flatten() {
            joined.insert(written(opposite));
        }
        kept.push(written(operation));
    }
    kept
}

fn opposite(operation: &SymmetryOperation) -> Option<SymmetryOperation> {
    let rotation = operation.rotation().map(|row| row.map(|i| -i));
    let translation = operation
        .translation()
        .map(|t| (-t.as_f64()).rem_euclid(1.0));
    crate::engine::operation(rotation, translation).ok()
}

fn listed(lines: Vec<String>, has_centre: bool, laue: i32) -> Symmetry {
    Symmetry {
        header: at([lines.len() as i32, if has_centre { 2 } else { 1 }, laue]),
        operators: (lines.iter().map(|text| at(format!("SYMM {text}")))).collect(),
        moments: None,
    }
}

/// One operator for each rotation, without the lattice and, where the origin is one, without the
/// centre.
fn symmetry(group: &SpaceGroup) -> Symmetry {
    let mut by_rotation: BTreeMap<[[i32; 3]; 3], SymmetryOperation> = BTreeMap::new();
    for operation in group.operations() {
        let shift = |one: &SymmetryOperation| -> f64 {
            let parts = one
                .translation()
                .map(|t| (t.numerator() as f64 / t.denominator() as f64).rem_euclid(1.0));
            parts.iter().sum()
        };
        let rotation = operation.rotation().map(|row| row.map(i32::from));
        by_rotation
            .entry(rotation)
            .and_modify(|kept| {
                if shift(operation) < shift(kept) {
                    *kept = *operation;
                }
            })
            .or_insert(*operation);
    }
    let whole = operators(group);
    let has_centre = whole.contains("-x,-y,-z");
    let mut kept: BTreeMap<[[i32; 3]; 3], SymmetryOperation> = BTreeMap::new();
    for (rotation, operation) in by_rotation.into_iter().rev() {
        let turned = rotation.map(|row| row.map(|i| -i));
        if !(has_centre && kept.contains_key(&turned)) {
            kept.insert(rotation, operation);
        }
    }
    let identity = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
    let mut lines: Vec<String> = Vec::new();
    lines.extend(kept.remove(&identity).map(written));
    lines.extend(kept.into_values().map(written));
    debug_assert!(!lines.is_empty() && centring_vectors(group).len() < 4);
    listed(lines, has_centre, laue(group))
}

/// The number the program checks the operators against.
fn laue(group: &SpaceGroup) -> i32 {
    let mut rotations: BTreeSet<[[i32; 3]; 3]> = BTreeSet::new();
    for rotation in group.rotations() {
        let rotation = rotation.map(|row| row.map(i32::from));
        rotations.insert(rotation);
        rotations.insert(rotation.map(|row| row.map(|i| -i)));
    }
    let trace = |r: &[[i32; 3]; 3]| (r[0][0] + r[1][1] + r[2][2]).abs();
    let has_six = rotations.iter().any(|r| trace(r) == 2);
    let has_three = rotations.iter().filter(|r| trace(r) == 0).count();
    let has_c = rotations.contains(&[[0, -1, 0], [1, -1, 0], [0, 0, 1]]);
    let has_a = rotations.contains(&[[0, 1, 0], [1, 0, 0], [0, 0, -1]]);
    match rotations.len() {
        2 => 1,
        4 => 2,
        8 if has_three == 0 && !rotations.iter().any(|r| trace(r) == 1 && r[0][0] == 0) => 3,
        8 => 4,
        16 => 5,
        6 if has_c => 8,
        6 => 6,
        12 if has_six => 11,
        12 if has_c && has_a => 9,
        12 if has_c => 10,
        12 => 7,
        24 if has_c || has_six && has_three <= 8 => 12,
        24 => 13,
        _ => 14,
    }
}
