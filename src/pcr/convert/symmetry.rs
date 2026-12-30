//! Operators of the user's own in place of those of the space-group symbol.

use crate::engine::{
    EngineError, centring, centring_vectors, inversion, operation, parse_operation, space_group,
};
use phasesmith_crystallography::{Rational, SpaceGroup, SymmetryOperation};

use crate::pcr::model::Symmetry;
use crate::pcr::text::Issue;

/// Indices up to this one tell the absences of two groups apart.
const INDEX: i32 = 6;

/// A group and the entries of `symmetry` that make the engine build it.
pub struct Own {
    pub group: SpaceGroup,
    pub entries: Vec<String>,
}

/// As the program does it: the translations of the lattice are those of the symbol, `Cen` 2 adds
/// the centre at the origin, and the reflections are those of the symbol.
pub fn own_group(user: &Symmetry, symbol: &str, of_symbol: &SpaceGroup) -> Result<Own, Issue> {
    let refuse = |reason: String| Issue::new(user.header.line, "Nsym", reason);
    let (group, entries, counted) = generated(user, symbol, of_symbol)?;
    let order = group.operations().len();
    if counted != order {
        return Err(refuse(format!(
            "the program sums over {counted} operations, the group they generate has {order}"
        )));
    }
    if !reflections_agree(of_symbol, &group) {
        return Err(refuse(format!(
            "the reflections come from {symbol:?}, which has symmetry or absences that the \
             operators do not"
        )));
    }
    Ok(Own { group, entries })
}

/// The smallest group with the operators of a purely magnetic phase and the lattice of the symbol.
/// The program sums over the operators as they are, so they need not be a group.
pub fn closure(user: &Symmetry, symbol: &str, of_symbol: &SpaceGroup) -> Result<Own, Issue> {
    let (group, entries, _) = generated(user, symbol, of_symbol)?;
    Ok(Own { group, entries })
}

/// Triclinic symbols of a lattice the tables do not have, `C 1` or `I -1`: that of the primitive
/// lattice, and the group.
pub fn centred_triclinic(symbol: &str) -> Option<(&'static str, Own)> {
    let mut words = symbol.split_whitespace();
    let (lattice, rest) = (words.next()?.to_ascii_uppercase(), words.next()?);
    if !["A", "B", "C", "I", "F"].contains(&lattice.as_str()) || words.next().is_some() {
        return None;
    }
    let mut generators = centring(lattice.chars().next()?).ok()?;
    let mut entries = vec![lattice];
    let primitive = match rest {
        "1" => "P 1",
        "-1" => {
            generators.push(inversion().ok()?);
            entries.push("-x,-y,-z".into());
            "P -1"
        }
        _ => return None,
    };
    let group = space_group(&generators).ok()?;
    Some((primitive, Own { group, entries }))
}

/// The group, its entries, and over how many operations the program sums.
fn generated(
    user: &Symmetry,
    symbol: &str,
    of_symbol: &SpaceGroup,
) -> Result<(SpaceGroup, Vec<String>, usize), Issue> {
    let line = user.header.line;
    let refuse = |reason: String| Issue::new(line, "Nsym", reason);
    let engine = |error: EngineError| refuse(error.to_string());
    let [_, cen, _] = user.header.item;
    if !(1..=2).contains(&cen) {
        return Err(Issue::new(line, "Cen", format!("{cen} is not 1 or 2")));
    }
    let mut given = Vec::new();
    for text in &user.operators {
        given.push(read(&text.item).map_err(|reason| {
            let what = "symmetry operator";
            Issue::new(text.line, what, reason)
        })?);
    }
    let mut entries: Vec<String> = given.iter().copied().map(written).collect();
    let mut generators = given.clone();
    if cen == 2 {
        generators.push(inversion().map_err(engine)?);
        entries.push("-x,-y,-z".into());
    }
    let lattice = 1 + centring_vectors(of_symbol).len();
    let letter = symbol.trim_start().chars().next().unwrap_or('P');
    if lattice > 1 {
        generators.extend(centring(letter).map_err(engine)?);
        entries.insert(0, letter.to_ascii_uppercase().into());
    }
    let group = space_group(&generators).map_err(engine)?;
    let counted = given.len() * if cen == 2 { 2 } else { 1 } * lattice;
    Ok((group, entries, counted))
}

/// `SYMM x,y,z`, the first part of `SHUB x,y,z u,v,w`, or three rows of three integers and a
/// translation.
pub fn read(text: &str) -> Result<SymmetryOperation, String> {
    let text = shub(text).map_or(text, |[position, _]| position);
    let numbers: Option<Vec<f64>> = text.split_whitespace().map(|w| w.parse().ok()).collect();
    let Some(numbers) = numbers else {
        return parse_operation(text).map_err(|e| e.to_string());
    };
    let rows: [f64; 12] = (numbers.try_into())
        .map_err(|n: Vec<f64>| format!("{} numbers in the place of twelve", n.len()))?;
    let mut rotation = [[0; 3]; 3];
    let mut translation = [0.0; 3];
    for (i, row) in rows.chunks(4).enumerate() {
        for (j, element) in row[..3].iter().enumerate() {
            if ![-1.0, 0.0, 1.0].contains(element) {
                return Err(format!("{element} in a rotation"));
            }
            rotation[i][j] = *element as i32;
        }
        translation[i] = row[3];
    }
    operation(rotation, translation).map_err(|e| e.to_string())
}

/// What `SHUB` makes of the position and of the moment.
pub fn shub(text: &str) -> Option<[&str; 2]> {
    let (word, rest) = text.trim().split_once(char::is_whitespace)?;
    if !word.eq_ignore_ascii_case("SHUB") {
        return None;
    }
    let at = rest.find(['u', 'v', 'w', 'U', 'V', 'W'])?;
    let start = rest[..at].rfind(char::is_whitespace)?;
    Some([rest[..start].trim(), rest[start..].trim()])
}

pub fn written(operation: SymmetryOperation) -> String {
    let rows = operation
        .rotation()
        .into_iter()
        .zip(operation.translation());
    let rows = rows.map(|(row, shift)| {
        let mut text = String::new();
        for (element, axis) in row.into_iter().zip(["x", "y", "z"]) {
            match element {
                0 => continue,
                -1 => text.push('-'),
                _ if text.is_empty() => {}
                _ => text.push('+'),
            }
            text.push_str(axis);
        }
        if shift != Rational::zero() {
            text.push_str(&format!("+{}/{}", shift.numerator(), shift.denominator()));
        }
        text
    });
    rows.collect::<Vec<_>>().join(",")
}

pub fn reflections_agree(symbol: &SpaceGroup, own: &SpaceGroup) -> bool {
    let turns = |rotation: &[[i32; 3]; 3]| {
        let opposite = rotation.map(|row| row.map(|e| -e));
        own.rotations().contains(rotation) || own.rotations().contains(&opposite)
    };
    let is_absent = |group: &SpaceGroup, hkl| group.is_systematically_absent(hkl).unwrap_or(false);
    let axis = -INDEX..=INDEX;
    let mut indices = (axis.clone())
        .flat_map(|h| (axis.clone()).flat_map(move |k| (0..=INDEX).map(move |l| [h, k, l])));
    symbol.rotations().iter().all(turns)
        && indices.all(|hkl| !is_absent(symbol, hkl) || is_absent(own, hkl))
}
