//! The order in which the program numbers the operators of a space group symbol.
//!
//! It starts from generators and appends the products that are new, pair by pair, until none is.
//! For a symbol of International Tables they are the generators of the general position there, for
//! another orthorhombic setting those of the Hall symbol. Operators that differ by the inversion
//! at the origin count once; without it the proper ones come first. Found from the program's own
//! listings, and checked against its patterns.
//!
//! With the inversion elsewhere than at the origin all operators count: the proper ones from the
//! generators of the Hall symbol, then each times the inversion.

use braggfit_magnetic::Operation;

use super::bns::family;
use super::magnetic::{Rotation, determinant};

const UNIT: Rotation = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];

/// Of a group in its standard setting, from orthorhombic on.
fn tabulated(number: i32) -> &'static str {
    match number {
        16..=24 | 47..=74 => "-x,-y,z; -x,y,-z",
        25..=46 => "-x,-y,z; x,-y,z",
        75..=80 | 83..=88 => "-x,-y,z; -y,x,z",
        81..=82 => "-x,-y,z; y,-x,-z",
        89..=98 | 123..=142 => "-x,-y,z; -y,x,z; -x,y,-z",
        99..=110 => "-x,-y,z; -y,x,z; x,-y,z",
        111..=114 | 121..=122 => "-x,-y,z; y,-x,-z; -x,y,-z",
        115..=120 => "-x,-y,z; y,-x,-z; x,-y,z",
        143..=148 => "-y,x-y,z",
        149 | 151 | 153 | 162..=163 => "-y,x-y,z; -y,-x,-z",
        150 | 152 | 154..=155 | 164..=167 => "-y,x-y,z; y,x,-z",
        156 | 158 | 160..=161 => "-y,x-y,z; -y,-x,z",
        157 | 159 => "-y,x-y,z; y,x,z",
        168..=173 | 175..=176 => "-y,x-y,z; -x,-y,z",
        174 => "-y,x-y,z; x,y,-z",
        177..=182 | 191..=194 => "-y,x-y,z; -x,-y,z; y,x,-z",
        183..=186 => "-y,x-y,z; -x,-y,z; -y,-x,z",
        187..=188 => "-y,x-y,z; x,y,-z; -y,-x,z",
        189..=190 => "-y,x-y,z; x,y,-z; y,x,-z",
        195..=206 => "-x,-y,z; -x,y,-z; z,x,y",
        207..=214 | 221..=230 => "-x,-y,z; -x,y,-z; z,x,y; y,x,-z",
        215..=220 => "-x,-y,z; -x,y,-z; z,x,y; y,x,z",
        _ => "",
    }
}

pub fn product(a: &Rotation, b: &Rotation) -> Rotation {
    std::array::from_fn(|i| std::array::from_fn(|j| (0..3).map(|k| a[i][k] * b[k][j]).sum()))
}

fn rotations(text: &str) -> Option<Vec<Rotation>> {
    (text.split(';'))
        .map(|xyz| Some(Operation::parse(xyz).ok()?.rotation))
        .collect()
}

/// All rotations of a group with the inversion, but not at the origin. Such groups are
/// orthorhombic, tetragonal or cubic.
pub fn numbered_about_a_centre_elsewhere(own: &[Rotation]) -> Option<Vec<Rotation>> {
    let proper: Vec<Rotation> = (own.iter().filter(|r| determinant(r) == 1).copied()).collect();
    let generators = match proper.len() {
        4 if proper.contains(&rotations("-y,x,z")?[0]) => "-y,x,z",
        4 => "-x,-y,z; x,-y,-z",
        8 => "-y,x,z; x,-y,-z",
        12 => "-x,-y,z; x,-y,-z; z,x,y",
        24 => "-y,x,z; x,-y,-z; z,x,y",
        _ => return None,
    };
    let mut found = closed(rotations(generators)?, &proper, false)?;
    let turned: Vec<Rotation> = found.iter().map(|r| r.map(|row| row.map(|v| -v))).collect();
    found.extend(turned);
    Some(found)
}

/// The rotations in their order, those with the inversion left out if the group has it at the
/// origin. `None` where the order is not known.
pub fn numbered(symbol: &str, own: &[Rotation], is_centric: bool) -> Option<Vec<Rotation>> {
    let count = own.len() / if is_centric { 2 } else { 1 };
    let generators: Vec<Rotation> = if count <= 2 {
        let proper = |r: &&Rotation| {
            !is_known(r, &[UNIT], is_centric) && (!is_centric || determinant(r) == 1)
        };
        own.iter().filter(proper).copied().collect()
    } else {
        let name = symbol.replace([' ', '_'], "").to_lowercase();
        let lattice = name.chars().next()?.to_ascii_uppercase();
        let is_orthorhombic =
            (own.iter()).all(|r| (0..3).all(|i| (0..3).all(|j| (r[i][j] != 0) == (i == j))));
        match family(lattice, &name[lattice.len_utf8()..]) {
            Some(info) => rotations(tabulated(info.number))?,
            None if is_orthorhombic => {
                // Along z and x, each a turn if the group has it and a mirror if not.
                let along = |turn: &str, mirror: &str| {
                    let [turn, mirror] = [turn, mirror].map(rotations);
                    turn.filter(|r| own.contains(&r[0])).or(mirror)
                };
                [along("-x,-y,z", "x,y,-z")?, along("x,-y,-z", "-x,y,z")?].concat()
            }
            None => return None,
        }
    };
    closed(generators, own, is_centric)
}

fn is_known(r: &Rotation, found: &[Rotation], is_centric: bool) -> bool {
    found.contains(r) || is_centric && found.contains(&r.map(|row| row.map(|v| -v)))
}

/// The unit, the generators, and their products as they come up.
fn closed(generators: Vec<Rotation>, own: &[Rotation], is_centric: bool) -> Option<Vec<Rotation>> {
    let count = own.len() / if is_centric { 2 } else { 1 };
    if generators.iter().any(|r| !own.contains(r)) {
        return None;
    }
    let mut found = vec![UNIT];
    found.extend(generators);
    loop {
        let before = found.len();
        for i in 1..before {
            for j in 1..before {
                let next = product(&found[i], &found[j]);
                if !is_known(&next, &found, is_centric) {
                    found.push(next);
                }
            }
        }
        if found.len() == before {
            break;
        }
    }
    found.sort_by_key(|r| -determinant(r));
    (found.len() == count).then_some(found)
}
