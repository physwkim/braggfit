//! The other names of a magnetic space group: its number of Belov, Neronova and Smirnova, its
//! unified symbol, and its symbol of Opechowski and Guccione.
//!
//! In the last one the letters are those of the family F and not of the group without time
//! reversal: `P_2cmm'2'` is P m m 2 with the translation c, the mirror along y and the axis going
//! with time reversal (Litvin, Magnetic Group Tables, 2013, section 1.2).

use moyo::base::{Lattice, MagneticOperation};
use moyo::data::{ConstructType, NUM_MAGNETIC_SPACE_GROUP_TYPES, get_magnetic_space_group_type};
use moyo::identify::MagneticSpaceGroup;
use nalgebra::{Matrix3, Vector3};
use phasesmith_io::space_group_by_number;

use super::super::magnetic::Rotation;
use super::{
    Element, FORMER, UNIT, axes, closure, elements, family, generators, operations, signs, within,
};

/// Families in which one of several axes that are alike is marked, and it is not the first one:
/// primes on the last two elements, and the translation along the last axis possible.
const LAST_TWO: [i32; 12] = [17, 18, 20, 21, 58, 59, 65, 66, 67, 68, 72, 74];
const LAST_AXIS: [i32; 12] = [18, 19, 23, 24, 32, 48, 56, 59, 71, 72, 73, 74];

/// Elements of the symbol, counted from 0, that stand for the operation of the family after the
/// translation with time reversal, and not for the one with the translation of the letter.
const OTHER: [(i32, &[usize]); 10] = [
    (45, &[0, 1]),
    (64, &[2]),
    (67, &[1]),
    (68, &[0, 2]),
    (72, &[0, 1]),
    (74, &[2]),
    (108, &[2]),
    (134, &[3]),
    (206, &[0]),
    (214, &[0]),
];

/// A group by one of its other names.
pub struct Named {
    /// In the standard setting of Belov, Neronova and Smirnova.
    pub elements: Vec<Element>,
    /// Their symbol.
    pub symbol: String,
}

pub fn named(text: &str) -> Option<Named> {
    let text: String = text.chars().filter(|c| !c.is_whitespace()).collect();
    if text.starts_with(|c: char| c.is_ascii_digit()) {
        return of_serial(serial(&text)?);
    }
    if text.contains(".1'") {
        return unified(&text);
    }
    let (basis, generators) = opechowski(&text)?;
    of_serial(identified(&basis, &generators)?)
}

fn serial(number: &str) -> Option<i32> {
    (1..=NUM_MAGNETIC_SPACE_GROUP_TYPES as i32).find(|serial| {
        get_magnetic_space_group_type(*serial).is_some_and(|own| own.bns_number == number)
    })
}

/// The group in its standard setting, found as that symbol which names it.
fn of_serial(serial: i32) -> Option<Named> {
    let own = get_magnetic_space_group_type(serial)?;
    let number: i32 = own.bns_number.split('.').next()?.parse().ok()?;
    let plain = standard_symbol(number)?;
    let lattice = plain.chars().next()?;
    let body = &plain[lattice.len_utf8()..];
    let candidates: Vec<String> = match own.construct_type {
        ConstructType::Type1 => vec![plain],
        ConstructType::Type2 => vec![format!("{plain}1'")],
        ConstructType::Type3 => {
            let primed = primed(body, LAST_TWO.contains(&number));
            primed.map(|own| format!("{lattice}{own}")).collect()
        }
        ConstructType::Type4 => {
            let marks = match number {
                1 | 2 => "S",
                32 | 56 => "cbaCABI",
                _ if LAST_AXIS.contains(&number) => "cbaCBAI",
                25..=56 if number != 49 => "abcCABIS",
                _ => "abcCBAIS",
            };
            let marks = marks.chars();
            marks
                .map(|mark| format!("{lattice}_{mark}{body}"))
                .collect()
        }
    };
    let is_plain = matches!(
        own.construct_type,
        ConstructType::Type1 | ConstructType::Type2
    );
    candidates.into_iter().find_map(|symbol| {
        let elements = elements(&symbol)?;
        let is_it = is_plain || identified(&primitive(lattice)?, &elements) == Some(serial);
        is_it.then_some(Named { elements, symbol })
    })
}

/// `P2_1/c`, with its lines below.
fn standard_symbol(number: i32) -> Option<String> {
    if let Some((name, _)) = FORMER.iter().find(|own| own.1 == number) {
        return Some((*name).to_owned());
    }
    let symbol = space_group_by_number(number).ok()?.hm_symbol;
    let mut made = String::new();
    let mut last_is_axis = false;
    for c in symbol.chars() {
        if c == ' ' {
            last_is_axis = false;
            continue;
        }
        if c.is_ascii_digit() && last_is_axis {
            made.push('_');
        }
        last_is_axis = c.is_ascii_digit();
        made.push(c);
    }
    Some(made)
}

/// With primes on some of the elements, those on the first ones first.
fn primed(body: &str, last_two: bool) -> impl Iterator<Item = String> {
    let mut parts: Vec<String> = Vec::new();
    for c in body.chars() {
        match parts.last_mut() {
            Some(last) if last.ends_with(['-', '/', '_']) || c == '_' => last.push(c),
            _ => parts.push(c.to_string()),
        }
    }
    let count = parts.len();
    let two = last_two.then_some(0b011);
    two.into_iter()
        .chain((1..1_u32 << count).rev())
        .map(move |own| {
            let with = |(i, part): (usize, &String)| {
                let mark = if own >> (count - 1 - i) & 1 == 1 {
                    "'"
                } else {
                    ""
                };
                format!("{part}{mark}")
            };
            parts.iter().enumerate().map(with).collect()
        })
}

/// `P-1.1'_c[P-1]`: the group without time reversal, the translation with it, and the family.
fn unified(text: &str) -> Option<Named> {
    let (plain, rest) = text.split_once(".1'")?;
    if rest.is_empty() {
        let symbol = format!("{plain}1'");
        return elements(&symbol).map(|elements| Named { elements, symbol });
    }
    let mark = rest.strip_prefix('_')?.split('[').next()?;
    let lattice = plain.chars().next()?;
    let half = 0.5;
    let t = match mark {
        "a" => [half, 0.0, 0.0],
        "b" => [0.0, half, 0.0],
        "c" => [0.0, 0.0, half],
        "A" => [0.0, half, half],
        "B" => [half, 0.0, half],
        "C" => [half, half, 0.0],
        "I" => [half; 3],
        _ => return None,
    };
    let mut own = elements(plain)?;
    own.push((UNIT, t, -1));
    of_serial(identified(&primitive(lattice)?, &own)?)
}

/// The primitive translations of a lattice, one in each row.
fn primitive(lattice: char) -> Option<[[f64; 3]; 3]> {
    let (h, a, b) = (0.5, 1.0 / 3.0, 2.0 / 3.0);
    Some(match lattice {
        'P' => [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
        'A' => [[1.0, 0.0, 0.0], [0.0, h, h], [0.0, -h, h]],
        'C' => [[h, h, 0.0], [-h, h, 0.0], [0.0, 0.0, 1.0]],
        'I' => [[-h, h, h], [h, -h, h], [h, h, -h]],
        'F' => [[0.0, h, h], [h, 0.0, h], [h, h, 0.0]],
        'R' => [[b, a, a], [-a, a, a], [-a, -b, a]],
        _ => return None,
    })
}

/// The primitive translations without time reversal, and the elements in the symbol with the
/// translation that goes with it.
fn opechowski(symbol: &str) -> Option<([[f64; 3]; 3], Vec<Element>)> {
    let lattice = symbol.chars().next()?;
    let rest = symbol[lattice.len_utf8()..].strip_prefix('_')?;
    let length = if rest.starts_with('2') { 2 } else { 1 };
    let (mark, body) = rest.split_at_checked(length)?;
    let info = family(lattice, &body.replace('\'', ""))?;
    let mut basis = primitive(lattice)?;
    // Which of the primitive translations go with time reversal.
    let reversed = match (lattice, info.number, mark) {
        ('P', 1..=2, "2s") => [false, false, true],
        ('P', 3..=74, "2a") | ('A', _, "2a") => [true, false, false],
        ('P', 3..=74, "2b") => [false, true, false],
        ('P', 3..=194, "2c") | ('C', _, "2c") => [false, false, true],
        ('P', 16..=74, "A") | ('A', _, "P") | ('F', 16..=74, "A") => [false, true, true],
        ('P', 3..=74, "C") | ('P', 75..=142, "P") => [true, true, false],
        ('C', _, "P") | ('F', 16..=74, "C") => [true, true, false],
        ('P', 16..=74 | 195..=230, "F") | ('P', 75..=142, "I") => [true; 3],
        ('A' | 'C', 16..=74, "I") | ('I', _, "P") | ('R', _, "R") => [true; 3],
        _ => return None,
    };
    let own = operations(&info);
    let mut elements = generators(&own, body, axes(info.number))?;
    let pivot = reversed.iter().position(|own| *own)?;
    let step = basis[pivot];
    for (row, _) in basis.iter_mut().zip(reversed).filter(|own| own.1) {
        for (value, by) in row.iter_mut().zip(step) {
            *value += by;
        }
    }
    let others = (OTHER.iter()).find(|own| own.0 == info.number && ["P", "I"].contains(&mark));
    let count = elements.len();
    for (i, (rotation, shift, _)) in elements.iter_mut().enumerate() {
        let is_other = others.is_some_and(|own| own.1.contains(&i));
        // A threefold axis cannot go with time reversal, whatever its translation.
        let is_odd = (0..3).map(|i| rotation[i][i]).sum::<i32>() == 0
            && group(&basis, &[(*rotation, *shift, 1), (UNIT, step, -1)]).is_none();
        if is_other || is_odd {
            *shift = std::array::from_fn(|i| shift[i] + step[i]);
        }
    }
    elements.push((UNIT, step, -1));
    let agree = signs(&own, body, info.number).is_some();
    if group(&basis, &elements).is_some() {
        return Some((basis, elements));
    }
    // Two of three elements make the third one, of which the letter names the other operation.
    let third = match info.number {
        75..=142 if count > 2 => count - 2,
        195..=230 if count > 2 => count - 1,
        _ => return None,
    };
    let (rotation, ..) = elements.remove(third);
    let is_made = closure(&elements)?.iter().any(|own| own.0 == rotation);
    (agree && is_made).then_some((basis, elements))
}

/// The serial number of the group that the elements generate with the translations in the rows.
fn identified(basis: &[[f64; 3]; 3], elements: &[Element]) -> Option<i32> {
    let all = group(basis, elements)?;
    // A metric that the rotations keep, to reduce the axes by.
    let metric: Matrix3<f64> = (all.iter())
        .map(|(rotation, ..)| matrix(rotation).transpose() * matrix(rotation))
        .sum();
    let lattice = Lattice {
        basis: metric.cholesky()?.l().transpose(),
    };
    let reduced = lattice.minkowski_reduce().ok()?.1.map(f64::from);
    let back = reduced.try_inverse()?;
    let all: Vec<MagneticOperation> = (all.iter())
        .map(|(rotation, shift, sign)| {
            let rotation = (back * matrix(rotation) * reduced).map(|v| v.round() as i32);
            let shift = (back * Vector3::from(*shift)).map(within);
            MagneticOperation::new(rotation, shift, *sign == -1)
        })
        .collect();
    let found = MagneticSpaceGroup::new(&all, 1.0e-4).ok()?;
    Some(found.uni_number)
}

/// The operations in the basis of the rows, up to its translations; none if time reversal alone
/// is one of them.
fn group(basis: &[[f64; 3]; 3], elements: &[Element]) -> Option<Vec<Element>> {
    let basis = Matrix3::from_fn(|i, j| basis[j][i]);
    let back = basis.try_inverse()?;
    let own: Option<Vec<Element>> = (elements.iter())
        .map(|(rotation, shift, sign)| {
            let turn = back * matrix(rotation) * basis;
            let whole = turn.map(f64::round);
            let shift: [f64; 3] = (back * Vector3::from(*shift)).into();
            let rotation = std::array::from_fn(|i| std::array::from_fn(|j| whole[(i, j)] as i32));
            ((turn - whole).amax() < 1.0e-6).then(|| (rotation, shift.map(within), *sign))
        })
        .collect();
    let all = closure(&own?)?;
    let is_reversal = |own: &Element| own.0 == UNIT && own.1 == [0.0; 3] && own.2 == -1;
    (!all.iter().any(is_reversal)).then_some(all)
}

fn matrix(own: &Rotation) -> Matrix3<f64> {
    Matrix3::from_fn(|i, j| f64::from(own[i][j]))
}
