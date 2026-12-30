//! Hall symbols with time reversal, after González-Platas, Katcho and Rodríguez-Carvajal, J. Appl.
//! Cryst. 54, 338 (2021): a prime is time reversal, so the two diagonal axes are ^ and = here.

use crate::crystal::affine::{Affine, expression, within};
use crate::crystal::lattice::{Matrix, Rotation, Vector, real};
use crate::crystal::operations::Operations;
use crate::crystal::{CrystalError, refuse};

const ONE: Matrix = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];

#[derive(Clone, Copy, PartialEq)]
enum Axis {
    /// 0 to 2 for x to z.
    Along(usize),
    /// Between the two others: their difference, or their sum.
    Difference(usize),
    Sum(usize),
    Body,
}

/// About z, or about the direction that the axis is.
fn turn(fold: u32, axis: Axis) -> Option<Rotation> {
    let about_z = match fold {
        1 => [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
        2 => [[-1, 0, 0], [0, -1, 0], [0, 0, 1]],
        3 => [[0, -1, 0], [1, -1, 0], [0, 0, 1]],
        4 => [[0, -1, 0], [1, 0, 0], [0, 0, 1]],
        6 => [[1, -1, 0], [1, 0, 0], [0, 0, 1]],
        _ => return None,
    };
    let (own, along): (Rotation, usize) = match axis {
        _ if fold == 1 => (about_z, 2),
        Axis::Along(along) => (about_z, along),
        Axis::Difference(along) if fold == 2 => ([[0, -1, 0], [-1, 0, 0], [0, 0, -1]], along),
        Axis::Sum(along) if fold == 2 => ([[0, 1, 0], [1, 0, 0], [0, 0, -1]], along),
        Axis::Body if fold == 3 => return Some([[0, 0, 1], [1, 0, 0], [0, 1, 0]]),
        _ => return None,
    };
    let at = |i: usize| (i + 2 - along) % 3;
    Some(std::array::from_fn(|i| {
        std::array::from_fn(|j| own[at(i)][at(j)])
    }))
}

fn centring(lattice: char) -> Option<&'static [Vector]> {
    const H: f64 = 0.5;
    const T: f64 = 1.0 / 3.0;
    Some(match lattice {
        // All translations are given behind.
        'P' | 'X' => &[],
        'A' => &[[0.0, H, H]],
        'B' => &[[H, 0.0, H]],
        'C' => &[[H, H, 0.0]],
        'I' => &[[H, H, H]],
        'F' => &[[0.0, H, H], [H, 0.0, H]],
        'R' => &[[2.0 * T, T, T]],
        'H' => &[[2.0 * T, T, 0.0]],
        _ => return None,
    })
}

struct Element {
    map: Affine,
    reverses: bool,
}

/// `-4n'`, with what the one before was for the axis that is not written.
fn element(text: &str, before: Option<(u32, Axis)>, place: usize) -> Option<(Element, u32, Axis)> {
    let (improper, rest) = match text.strip_prefix('-') {
        Some(rest) => (true, rest),
        None => (false, text),
    };
    let mut letters = rest.chars();
    let fold = letters.next()?.to_digit(10)?;
    let mut rest: String = letters.collect();
    let reverses = rest.contains('\'');
    if reverses {
        rest = rest.replacen('\'', "", 1);
    }
    let along = match before {
        Some((_, Axis::Along(own) | Axis::Difference(own) | Axis::Sum(own))) => own,
        _ => 2,
    };
    // 2^x is about b-c, as 2^ behind an element about x.
    let mut diagonal = None;
    if let Some(own) = rest.chars().next().filter(|c| "^=\"".contains(*c)) {
        diagonal = Some(own == '^');
        rest.remove(0);
    }
    let mut named = None;
    if let Some(own) = "xyz*".find(rest.chars().next().unwrap_or(' ')) {
        named = Some(own);
        rest.remove(0);
    }
    let axis = match (diagonal, named) {
        (None, Some(3)) => Axis::Body,
        (Some(_), Some(3)) => return None,
        (None, Some(own)) => Axis::Along(own),
        (Some(true), own) => Axis::Difference(own.unwrap_or(along)),
        (Some(false), own) => Axis::Sum(own.unwrap_or(along)),
        (None, None) => match (place, before) {
            _ if fold == 1 => Axis::Along(2),
            (0, _) => Axis::Along(2),
            (1, Some((2 | 4, _))) if fold == 2 => Axis::Along(0),
            (1, Some((3 | 6, own))) if fold == 2 => match own {
                Axis::Along(own) => Axis::Difference(own),
                Axis::Body => Axis::Difference(2),
                _ => return None,
            },
            (_, _) if fold == 3 => Axis::Body,
            _ => return None,
        },
    };
    let mut shift = [0.0; 3];
    for own in rest.chars() {
        let by: Vector = match own {
            'a' => [0.5, 0.0, 0.0],
            'b' => [0.0, 0.5, 0.0],
            'c' => [0.0, 0.0, 0.5],
            'n' => [0.5; 3],
            'u' => [0.25, 0.0, 0.0],
            'v' => [0.0, 0.25, 0.0],
            'w' => [0.0, 0.0, 0.25],
            'd' => [0.25; 3],
            _ => {
                let part = own.to_digit(10).filter(|own| (1..fold).contains(own))?;
                let Axis::Along(along) = axis else {
                    return None;
                };
                let mut by = [0.0; 3];
                by[along] = f64::from(part) / f64::from(fold);
                by
            }
        };
        shift = std::array::from_fn(|i| shift[i] + by[i]);
    }
    let sign = if improper { -1.0 } else { 1.0 };
    let linear = real(&turn(fold, axis)?).map(|row| row.map(|v| v * sign));
    let map = Affine { linear, shift };
    Some((Element { map, reverses }, fold, axis))
}

/// `(0 0 1)`, in twelfths.
fn origin(text: &str) -> Option<Vector> {
    let inside = text.strip_prefix('(')?.strip_suffix(')')?;
    let own: Result<Vec<i32>, _> = inside.split_whitespace().map(str::parse).collect();
    let own: [i32; 3] = own.ok()?.try_into().ok()?;
    Some(own.map(|v| f64::from(v) / 12.0))
}

fn symbol(text: &str) -> Option<Vec<Element>> {
    let (text, shift) = match text.find('(') {
        Some(at) => (&text[..at], origin(text[at..].trim())?),
        None => (text, [0.0; 3]),
    };
    let mut parts = text.split_whitespace();
    let first = parts.next()?;
    let (central, lattice) = match first.strip_prefix('-') {
        Some(own) => (true, own),
        None => (false, first),
    };
    let mut lattice = lattice.chars();
    let steps = centring(lattice.next()?)?;
    if lattice.next().is_some() {
        return None;
    }
    let mut all: Vec<Element> = Vec::new();
    let mut before = None;
    let mut place = 0;
    for own in parts {
        let (own, fold, axis) = element(own, before, place)?;
        all.push(own);
        if fold > 1 {
            before = Some((fold, axis));
            place += 1;
        }
    }
    if central {
        all.push(Element {
            map: Affine {
                linear: ONE.map(|row| row.map(|v| -v)),
                shift: [0.0; 3],
            },
            reverses: false,
        });
    }
    if all.is_empty() {
        return None;
    }
    let to = Affine { linear: ONE, shift };
    for own in &mut all {
        own.map = to.after(&own.map).after(&to.inverse());
    }
    all.extend(steps.iter().map(|shift| Element {
        map: Affine {
            linear: ONE,
            shift: *shift,
        },
        reverses: false,
    }));
    Some(all)
}

/// The generators that a symbol such as `-P 4n' 1'u` stands for, written `-y+1/2,x+1/2,z+1/2,-1`
/// with semicolons between them. New axes and a new origin may follow a colon, as `: a+b,a-b,c;0,0,0`.
pub fn generators(text: &str) -> Result<String, CrystalError> {
    let (own, axes) = match text.split_once(':') {
        Some((own, axes)) => (own, Some(axes)),
        None => (text, None),
    };
    let Some(mut all) = symbol(own) else {
        return refuse(format!(
            "“{}” is no Hall symbol such as -P 2ac 2n or, with time reversal, -P 4n' 1'u; the \
             diagonal axes are ^ and = there",
            own.trim()
        ));
    };
    if let Some(axes) = axes {
        let to = Affine::from_axes(axes).map_err(CrystalError::Refused)?;
        let units = ONE.map(|shift| Element {
            map: Affine { linear: ONE, shift },
            reverses: false,
        });
        all.extend(units);
        for own in &mut all {
            own.map = to.inverse().after(&own.map).after(&to);
        }
    }
    let written = all.iter().map(|own| {
        let row = |i: usize| {
            expression(
                &own.map.linear[i],
                within(own.map.shift[i]),
                &["x", "y", "z"],
            )
        };
        let sign = if own.reverses { "-1" } else { "1" };
        format!("{},{sign}", [0, 1, 2].map(row).join(","))
    });
    Ok(written.collect::<Vec<_>>().join("; "))
}

/// An operation by its rotation, translation and whether it reverses time.
pub type Turn = (Rotation, Vector, bool);

/// All operations of the group, but whole translations, that generators with commas or a Hall
/// symbol make.
pub fn group(text: &str) -> Result<Vec<Turn>, CrystalError> {
    let own = match text.contains(',') && !text.contains(':') {
        true => Operations::generated(text)?,
        false => Operations::generated(&generators(text)?)?,
    };
    if own.waves() > 0 {
        return refuse("the operations of a magnetic space group have three coordinates");
    }
    Ok(own.turns().collect())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::BTreeSet;

    use crate::engine::centring_vectors;
    use moyo::data::{MagneticHallSymbol, hall_symbol_entry};
    use phasesmith_io::space_group_by_hall_symbol;

    type Key = (Rotation, [i64; 3], bool);

    fn key((rotation, shift, reverses): Turn) -> Key {
        let shift = shift.map(|v| (within(v) * 2400.0).round() as i64);
        (rotation, shift, reverses)
    }

    #[test]
    fn generators_are_those_of_the_paper() {
        assert_eq!(
            generators("-P 4n' 1'u").unwrap(),
            "-y+1/2,x+1/2,z+1/2,-1; x+1/4,y,z,-1; -x,-y,-z,1"
        );
        let changed = generators("-P 4n' 1'u : -a/4-b/4,a/4-b/4,c;-1/8,-1/8,0").unwrap();
        assert!(
            changed.starts_with("-y+1/2,x+1/2,z+1/2,-1; x+1/2,y+1/2,z,-1; -x,-y,-z,1"),
            "{changed}"
        );
        assert_eq!(generators("X 4' 1u").unwrap(), "-y,x,z,-1; x+1/4,y,z,1");
        assert_eq!(group("X 4' 1u").unwrap().len(), 64);
        for wrong in [
            "",
            "P",
            "Q 2",
            "P 5",
            "P 2q",
            "P 27",
            "P 2 (0 0)",
            "P 2 : a,b",
            "Pnma",
        ] {
            assert!(generators(wrong).is_err(), "{wrong}");
        }
    }

    /// Each of the 1651 symbols of the tables makes the operations that the library has for it.
    #[test]
    fn symbols_of_the_tables_make_their_groups() {
        for number in 1..=1651 {
            let own = MagneticHallSymbol::from_uni_number(number).unwrap();
            let mut wanted: BTreeSet<Key> = BTreeSet::new();
            for step in own.centering.lattice_points() {
                for had in own.traverse() {
                    let (linear, shift) = (had.operation.rotation, had.operation.translation);
                    let rotation = std::array::from_fn(|i| std::array::from_fn(|j| linear[(i, j)]));
                    let shift = std::array::from_fn(|i| shift[i] + step[i]);
                    wanted.insert(key((rotation, shift, had.time_reversal)));
                }
            }
            let text = &own.magnetic_hall_symbol;
            let made = group(text).unwrap_or_else(|error| panic!("{text}: {error}"));
            let made: BTreeSet<Key> = made.into_iter().map(key).collect();
            assert!(made == wanted, "{number} {text}");
        }
    }

    #[test]
    fn symbols_without_time_reversal_are_those_of_the_space_groups() {
        for number in 1..=530 {
            let text = hall_symbol_entry(number).unwrap().hall_symbol;
            let own = space_group_by_hall_symbol(text).unwrap().space_group;
            assert!(centring_vectors(&own).len() < 4);
            let wanted: BTreeSet<Key> = (own.operations().iter())
                .map(|own| key((own.rotation(), own.translation().map(|t| t.as_f64()), false)))
                .collect();
            let made: BTreeSet<Key> = group(text).unwrap().into_iter().map(key).collect();
            assert!(made == wanted, "{number} {text}");
        }
    }
}
