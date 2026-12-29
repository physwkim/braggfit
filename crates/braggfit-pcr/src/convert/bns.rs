//! Magnetic space groups from their symbols of Belov, Neronova and Smirnova.
//!
//! Such a symbol is that of an ordinary space group F with marks: primes on the elements that go
//! with time reversal, a subscript on the lattice for the translation t with it, or 1' at the end.
//! The operators are then F with signs, F and F·t', or F and F·1' (Litvin, Magnetic Group Tables,
//! 2013, section 1.2). F is in its standard setting.

use braggfit_magnetic::Operation;
use phasesmith_io::{SpaceGroupInfo, space_group_by_number, space_group_by_symbol};

use super::magnetic::{Rotation, determinant, triplet};

mod tables;
mod waves;

pub use tables::named;
pub use waves::superspace;

const UNIT: Rotation = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
const TURN: Rotation = [[-1, 0, 0], [0, -1, 0], [0, 0, -1]];

/// Rotation, translation, and −1 with time reversal.
pub type Element = (Rotation, [f64; 3], i32);

/// Symbols of space groups from before the glide plane e.
const FORMER: [(&str, i32); 5] = [
    ("Abm2", 39),
    ("Aba2", 41),
    ("Cmca", 64),
    ("Cmma", 67),
    ("Ccca", 68),
];

/// A new basis (rows of the matrix by the old axes) and the shift of the origin.
pub struct Setting {
    matrix: [[f64; 3]; 3],
    origin: [f64; 3],
}

impl Setting {
    /// `b,-c,-a-b;0,-3/4,0`: the standard axes by those of the file, and the standard origin.
    pub fn parse(text: &str) -> Option<Self> {
        let (axes, origin) = text.split_once(';')?;
        let axes: Vec<[f64; 3]> = axes.split(',').map(combination).collect::<Option<_>>()?;
        let axes: [[f64; 3]; 3] = axes.try_into().ok()?;
        let origin: Vec<f64> = (origin.split(','))
            .map(|t| fraction(t.trim()))
            .collect::<Option<_>>()?;
        Some(Self {
            matrix: std::array::from_fn(|i| std::array::from_fn(|j| axes[j][i])),
            origin: origin.try_into().ok()?,
        })
    }

    /// `c,a,b;1/4,0,0`, or the axes alone: those of the file by the standard ones, and its origin.
    pub fn parse_reversed(text: &str) -> Option<Self> {
        let given = match text.contains(';') {
            true => Self::parse(text)?,
            false => Self::parse(&format!("{text};0,0,0"))?,
        };
        let matrix = inverse(&given.matrix)?;
        let origin = turned(&matrix, given.origin).map(|v| -v);
        Some(Self { matrix, origin })
    }

    /// The operators in the axes of the file, one of each class of its lattice.
    pub fn of(&self, elements: &[Element]) -> Result<Vec<Element>, &'static str> {
        let p = &self.matrix;
        let q = inverse(p).ok_or("the transformation has no volume")?;
        let mut lattice: Vec<([f64; 3], i32)> = vec![([0.0; 3], 1)];
        let own = (0..3).map(|j| (std::array::from_fn(|i| p[i][j]), 1));
        let centring = (elements.iter())
            .filter(|(rotation, ..)| *rotation == UNIT)
            .map(|(_, t, sign)| (turned(p, *t), *sign));
        let generators: Vec<_> = own.chain(centring).collect();
        let mut at = 0;
        while at < lattice.len() {
            let (from, reverses) = lattice[at];
            for (t, sign) in &generators {
                let next = (
                    std::array::from_fn(|i| within(from[i] + t[i])),
                    reverses * sign,
                );
                if !lattice
                    .iter()
                    .any(|(t, s)| *s == next.1 && is_same(*t, next.0))
                {
                    lattice.push(next);
                }
            }
            if lattice.len() > 192 {
                return Err("the transformation makes too many translations");
            }
            at += 1;
        }
        // The axes of the file are translations of the group.
        let ordinary: Vec<[f64; 3]> = (elements.iter())
            .filter(|(rotation, _, sign)| *rotation == UNIT && *sign == 1)
            .map(|(_, t, _)| *t)
            .collect();
        let axes: [[f64; 3]; 3] = std::array::from_fn(|j| std::array::from_fn(|i| q[i][j]));
        for axis in axes {
            if !ordinary.iter().any(|t| is_same(*t, axis)) {
                return Err("an axis of the cell is not a translation of the group");
            }
        }
        let mut made: Vec<Element> = Vec::new();
        for (rotation, translation, sign) in elements {
            let old: [[f64; 3]; 3] = rotation.map(|row| row.map(f64::from));
            let turn = product(&product(p, &old), &q);
            let whole = turn.map(|row| row.map(f64::round));
            if (turn.as_flattened().iter())
                .zip(whole.as_flattened())
                .any(|(a, b)| (a - b).abs() > 1.0e-6)
            {
                return Err("an operator is not of whole numbers in the cell of the file");
            }
            let (moved, of_origin) = (turned(p, *translation), turned(&whole, self.origin));
            let rotation = whole.map(|row| row.map(|v| v as i32));
            for (t, reverses) in &lattice {
                let shift = std::array::from_fn(|i| {
                    within(moved[i] + self.origin[i] - of_origin[i] + t[i])
                });
                let sign = sign * reverses;
                if !(made.iter())
                    .any(|(r, t, s)| *r == rotation && *s == sign && is_same(*t, shift))
                {
                    made.push((rotation, shift, sign));
                }
            }
        }
        Ok(made)
    }
}

/// All operators of the group, the centring among them, in the standard setting.
pub fn elements(symbol: &str) -> Option<Vec<Element>> {
    let symbol: String = symbol.chars().filter(|c| !c.is_whitespace()).collect();
    let lattice = symbol.chars().next()?;
    let body = &symbol[lattice.len_utf8()..];
    let (subscript, body) = match body.strip_prefix('_') {
        Some(rest) => {
            let mark = rest.chars().next()?;
            (Some(mark), &rest[mark.len_utf8()..])
        }
        None => (None, body),
    };
    let grey = (body.strip_suffix("1'"))
        .filter(|rest| !rest.ends_with('_') && family(lattice, rest).is_some());
    let plain = grey.map_or_else(|| body.replace('\'', ""), str::to_owned);
    let info = family(lattice, &plain)?;
    let own = operations(&info);
    let with = |t: [f64; 3]| {
        let turned = (own.iter()).map(move |(r, own)| {
            let shift = std::array::from_fn(|i| within(own[i] + t[i]));
            (*r, shift, -1)
        });
        let all = own.iter().map(|(r, t)| (*r, *t, 1)).chain(turned);
        Some(all.collect())
    };
    match (subscript, grey, body.contains('\'')) {
        (Some(mark), None, false) => with(reversing(lattice, mark)?),
        (None, Some(_), _) => with([0.0; 3]),
        (None, None, _) => {
            let signs = signs(&own, body, info.number)?;
            let sign = |r: &Rotation| signs.iter().find(|(own, _)| own == r).map(|(_, s)| *s);
            own.iter().map(|(r, t)| Some((*r, *t, sign(r)?))).collect()
        }
        _ => None,
    }
}

fn operations(info: &SpaceGroupInfo) -> Vec<(Rotation, [f64; 3])> {
    (info.space_group.operations().iter())
        .map(|operation| {
            let t = operation.translation();
            let t = t.map(|t| t.numerator() as f64 / t.denominator() as f64);
            (operation.rotation(), t)
        })
        .collect()
}

/// The group in its standard setting, if that is what the short symbol names.
pub fn family(lattice: char, body: &str) -> Option<SpaceGroupInfo> {
    let symbol = format!("{lattice}{body}").replace('_', "");
    if let Some((_, number)) = FORMER.iter().find(|(name, _)| *name == symbol) {
        return space_group_by_number(*number).ok();
    }
    // The look-up by symbol is generous and knows other settings.
    let number = space_group_by_symbol(&symbol).ok()?.number;
    let info = space_group_by_number(number).ok()?;
    (info.hm_symbol.replace([' ', '_'], "") == symbol).then_some(info)
}

/// The translation with time reversal that a subscript names.
fn reversing(lattice: char, mark: char) -> Option<[f64; 3]> {
    let is_known = match lattice {
        'P' => "abcABCIS",
        'A' => "abB",
        'C' => "acA",
        'I' => "abc",
        'F' => "S",
        'R' => "I",
        _ => "",
    };
    if !is_known.contains(mark) {
        return None;
    }
    let half = 0.5;
    Some(match (lattice, mark) {
        (_, 'a') => [half, 0.0, 0.0],
        (_, 'b') => [0.0, half, 0.0],
        ('F', _) | ('P', 'I') => [half, half, half],
        (_, 'c' | 'S' | 'I') => [0.0, 0.0, half],
        (_, 'A') => [0.0, half, half],
        (_, 'B') => [half, 0.0, half],
        _ => [half, half, 0.0],
    })
}

/// The axes that the places of a symbol stand for.
fn axes(number: i32) -> [[i32; 3]; 3] {
    match number {
        1..=2 => [[0, 0, 0]; 3],
        3..=15 => [[0, 1, 0]; 3],
        16..=74 => [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
        75..=142 => [[0, 0, 1], [1, 0, 0], [1, -1, 0]],
        143..=194 => [[0, 0, 1], [1, 0, 0], [1, -1, 0]],
        _ => [[0, 0, 1], [1, 1, 1], [1, 1, 0]],
    }
}

/// The elements in the symbol, with −1 for those with a prime.
fn generators(
    own: &[(Rotation, [f64; 3])],
    body: &str,
    axes: [[i32; 3]; 3],
) -> Option<Vec<Element>> {
    let mut generators: Vec<Element> = Vec::new();
    let mut rest = body;
    let mut places = axes.iter();
    let mut axis = places.next()?;
    let mut is_joined = true;
    while !rest.is_empty() {
        if let Some(after) = rest.strip_prefix('/') {
            rest = after;
            is_joined = true;
        }
        if !is_joined {
            axis = places.next()?;
        }
        is_joined = false;
        let (inverts, after) = match rest.strip_prefix('-') {
            Some(after) => (true, after),
            None => (false, rest),
        };
        let kind = after.chars().next()?;
        rest = &after[kind.len_utf8()..];
        let mut steps = 0;
        if let Some(screw) = rest.strip_prefix('_') {
            steps = screw.chars().next()?.to_digit(10)?;
            rest = screw.get(1..)?;
        }
        let sign = match rest.strip_prefix('\'') {
            Some(after) => {
                rest = after;
                -1
            }
            None => 1,
        };
        let (order, proper) = match kind.to_digit(10) {
            Some(order) => (order, if inverts { -1 } else { 1 }),
            None => (2, -1),
        };
        let is_it = |r: &Rotation| {
            let kept = |i: usize| (0..3).map(|j| r[i][j] * axis[j]).sum::<i32>();
            let trace = proper * (r[0][0] + r[1][1] + r[2][2]);
            let of = [(3, 1), (-1, 2), (0, 3), (1, 4), (2, 6)];
            determinant(r) == proper
                && of.contains(&(trace, order))
                && (order == 1 || (0..3).all(|i| kept(i) == proper * axis[i]))
        };
        let is_named = |(r, t): &(Rotation, [f64; 3])| {
            let along = if inverts { [0.0; 3] } else { along(r, *t) };
            let of = |i: usize| (along[i] * 2.0).round() == 1.0;
            match kind {
                'm' => along == [0.0; 3],
                'a' => of(0) && !of(1) && !of(2),
                'b' => !of(0) && of(1) && !of(2),
                'c' => !of(0) && !of(1) && of(2),
                'n' | 'd' | 'e' => true,
                _ => {
                    let length = f64::from(steps) / f64::from(order);
                    is_same(along, axis.map(|v| f64::from(v) * length))
                }
            }
        };
        let turns_left = |r: &Rotation| order < 3 || sense(r, axis) * proper > 0;
        let mut of_kind: Vec<_> = own.iter().filter(|(r, _)| is_it(r)).collect();
        of_kind.sort_by_key(|own| (!turns_left(&own.0), !is_named(own)));
        let (found, shift) = of_kind.first()?;
        generators.push((*found, *shift, sign));
    }
    Some(generators)
}

/// The translation along the axis or in the plane of an operation, which no origin takes away.
fn along(rotation: &Rotation, shift: [f64; 3]) -> [f64; 3] {
    let own = rotation.map(|row| row.map(f64::from));
    let (mut sum, mut power, mut count) = (shift, own, 1.0);
    let unit = UNIT.map(|row| row.map(f64::from));
    while power != unit {
        let step = turned(&power, shift);
        sum = std::array::from_fn(|i| sum[i] + step[i]);
        power = product(&power, &own);
        count += 1.0;
    }
    sum.map(|v| within(v / count))
}

/// Positive for a turn to the left about the axis, if it is proper.
fn sense(rotation: &Rotation, axis: &[i32; 3]) -> i32 {
    let units = UNIT.iter().map(|own| {
        let to: [i32; 3] = std::array::from_fn(|i| (0..3).map(|j| rotation[i][j] * own[j]).sum());
        determinant(&[*own, to, *axis])
    });
    units.sum()
}

/// The sign of each rotation: those of the elements in the symbol, and of their products.
fn signs(own: &[(Rotation, [f64; 3])], body: &str, number: i32) -> Option<Vec<(Rotation, i32)>> {
    let generators = generators(own, body, axes(number))?;
    let mut all = vec![(UNIT, 1)];
    let mut at = 0;
    while at < all.len() {
        let (from, sign) = all[at];
        for (by, _, of) in &generators {
            let next: Rotation = std::array::from_fn(|i| {
                std::array::from_fn(|j| (0..3).map(|k| from[i][k] * by[k][j]).sum())
            });
            match all.iter().find(|(r, _)| *r == next) {
                Some((_, known)) if *known != sign * of => return None,
                Some(_) => {}
                None => all.push((next, sign * of)),
            }
        }
        at += 1;
    }
    Some(all)
}

/// The group that the operators generate, up to translations of the cell.
pub fn closure(given: &[Element]) -> Option<Vec<Element>> {
    let mut all: Vec<Element> = vec![(UNIT, [0.0; 3], 1)];
    let mut at = 0;
    while at < all.len() {
        let (rotation, shift, sign) = all[at];
        for (own, translation, reverses) in given {
            let moved = turned(&own.map(|row| row.map(f64::from)), shift);
            let next: Element = (
                std::array::from_fn(|i| {
                    std::array::from_fn(|j| (0..3).map(|k| own[i][k] * rotation[k][j]).sum())
                }),
                std::array::from_fn(|i| within(moved[i] + translation[i])),
                sign * reverses,
            );
            let is_known =
                |(r, t, s): &Element| *r == next.0 && *s == next.2 && is_same(*t, next.1);
            if !all.iter().any(is_known) {
                all.push(next);
            }
        }
        // The largest are F m -3 m with time reversal of its own.
        if all.len() > 384 {
            return None;
        }
        at += 1;
    }
    Some(all)
}

/// What the operators with their signs leave to extract beside the nuclear reflections.
#[derive(Clone, Copy, PartialEq)]
pub enum Kind {
    Colourless,
    /// With time reversal itself, so without magnetic reflections.
    Grey,
    BlackAndWhite,
}

pub fn kind(group: &[Element]) -> Kind {
    let is_grey = |(rotation, shift, sign): &Element| {
        *rotation == UNIT && *sign == -1 && is_same(*shift, [0.0; 3])
    };
    if group.iter().any(is_grey) {
        Kind::Grey
    } else if group.iter().any(|(.., sign)| *sign == -1) {
        Kind::BlackAndWhite
    } else {
        Kind::Colourless
    }
}

/// `-x,y+1/2,-z,-1`.
pub fn text((rotation, shift, sign): &Element) -> String {
    format!("{},{sign}", triplet(rotation, *shift))
}

/// The other way round, +1 where the sign is missing.
pub fn read(text: &str) -> Option<Element> {
    let (place, sign) = match text.rsplit_once(',')? {
        (place, "1" | "+1") => (place, 1),
        (place, "-1") => (place, -1),
        _ => (text, 1),
    };
    if place.split(',').count() != 3 {
        return None;
    }
    let own = Operation::parse(place).ok()?;
    Some((own.rotation, own.translation, sign))
}

pub fn is_centre(element: &Element) -> bool {
    element.0 == TURN
}

/// `-a+1/2b` by the axes.
fn combination(text: &str) -> Option<[f64; 3]> {
    let text: String = text.chars().filter(|c| !c.is_whitespace()).collect();
    let mut sum = [0.0; 3];
    let mut rest = text.as_str();
    while !rest.is_empty() {
        let end = rest.find(['a', 'b', 'c'])?;
        let axis = (rest.as_bytes()[end] - b'a') as usize;
        let factor = rest[..end].trim_end_matches('*');
        let factor = match factor {
            "" | "+" => 1.0,
            "-" => -1.0,
            factor => fraction(factor)?,
        };
        rest = &rest[end + 1..];
        let mut divisor = 1.0;
        if let Some(after) = rest.strip_prefix('/') {
            let end = after.find(['+', '-']).unwrap_or(after.len());
            divisor = after[..end].parse().ok()?;
            rest = &after[end..];
        }
        if !rest.is_empty() && !rest.starts_with(['+', '-']) {
            return None;
        }
        sum[axis] += factor / divisor;
    }
    (sum != [0.0; 3]).then_some(sum)
}

fn fraction(text: &str) -> Option<f64> {
    let value: f64 = match text.split_once('/') {
        Some((a, b)) => a.parse::<f64>().ok()? / b.parse::<f64>().ok()?,
        None => text.parse().ok()?,
    };
    value.is_finite().then_some(value)
}

/// From 0 up to 1, a rounded 1 being 0.
fn within(value: f64) -> f64 {
    let value = value.rem_euclid(1.0);
    if value > 1.0 - 1.0e-6 || value < 1.0e-6 {
        0.0
    } else {
        value
    }
}

fn is_same(a: [f64; 3], b: [f64; 3]) -> bool {
    (0..3).all(|i| within(a[i] - b[i]) == 0.0)
}

fn turned(matrix: &[[f64; 3]; 3], v: [f64; 3]) -> [f64; 3] {
    std::array::from_fn(|i| (0..3).map(|j| matrix[i][j] * v[j]).sum())
}

fn product(a: &[[f64; 3]; 3], b: &[[f64; 3]; 3]) -> [[f64; 3]; 3] {
    std::array::from_fn(|i| std::array::from_fn(|j| (0..3).map(|k| a[i][k] * b[k][j]).sum()))
}

fn inverse(m: &[[f64; 3]; 3]) -> Option<[[f64; 3]; 3]> {
    let minor = |i: usize, j: usize| {
        let (a, b, c, d) = ((i + 1) % 3, (i + 2) % 3, (j + 1) % 3, (j + 2) % 3);
        m[a][c] * m[b][d] - m[a][d] * m[b][c]
    };
    let volume: f64 = (0..3).map(|j| m[0][j] * minor(0, j)).sum();
    (volume.abs() > 1.0e-6)
        .then(|| std::array::from_fn(|i| std::array::from_fn(|j| minor(j, i) / volume)))
}
