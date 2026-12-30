//! Superspace groups with one wave from their symbols, `Pnma(0,0,γ)0s0`.
//!
//! Numbers in the wave vector of a symbol are a part k_r of it that no crystal changes. The cell is
//! taken so large that k_r is a vector of its reciprocal lattice; a translation t of the lattice of
//! the average group then goes with the shift −k_r·t of the wave, and a letter is the shift that goes
//! with its element. The shifts of elements that turn the wave are those with which the operators
//! make a group (van Smaalen, Campbell & Stokes, Acta Cryst. A69, 75 (2013)).

use moyo::data::{HallSymbol, HallSymbolEntry, hall_symbol_entry};

use super::super::magnetic::{Rotation, fraction, triplet};
use super::{UNIT, along, axes, generators, inverse, is_same, turned, within};

const SETTINGS: i32 = 530;
/// Shifts that a choice of the origin leaves open are looked for in these parts of a turn.
const PARTS: u32 = 24;

#[derive(Clone, Copy, Debug)]
struct Element {
    rotation: Rotation,
    translation: [f64; 3],
    sign: i32,
    shift: f64,
}

impl Element {
    const NONE: Self = Self {
        rotation: UNIT,
        translation: [0.0; 3],
        sign: 1,
        shift: 0.0,
    };

    fn after(&self, first: &Self) -> Self {
        let (a, b) = (&self.rotation, &first.rotation);
        let entry = |i: usize, j: usize| (0..3).map(|k| a[i][k] * b[k][j]).sum::<i32>();
        let moved = turned(&a.map(|row| row.map(f64::from)), first.translation);
        Self {
            rotation: std::array::from_fn(|i| std::array::from_fn(|j| entry(i, j))),
            translation: std::array::from_fn(|i| within(self.translation[i] + moved[i])),
            sign: self.sign * first.sign,
            shift: within(self.shift + f64::from(self.sign) * first.shift),
        }
    }

    fn text(&self) -> String {
        let own = if self.sign < 0 { "-x4" } else { "x4" };
        let place = triplet(&self.rotation, self.translation);
        format!("{place},{own}{},1", fraction(self.shift))
    }
}

/// The rows are the axes of the larger cell by those of the average group.
struct Cell {
    rows: [[f64; 3]; 3],
    /// Takes coordinates in the cell of the average group to those in the larger one.
    to: [[f64; 3]; 3],
    fixed: [f64; 3],
    times: [i32; 3],
}

impl Cell {
    fn new(fixed: [f64; 3], number: i32) -> Option<Self> {
        let of = |v: f64| (1..=6).find(|&n| (v * f64::from(n)).fract().abs() < 1.0e-6);
        let times = [of(fixed[0])?, of(fixed[1])?, of(fixed[2])?];
        let alike = times[0] == times[1] && times[2] == 1;
        let rows = match (number, times[0]) {
            (75..=142, 2) if alike => [[1, -1, 0], [1, 1, 0], [0, 0, 1]],
            (143..=194, 3) if alike => [[2, 1, 0], [-1, 1, 0], [0, 0, 1]],
            (1..=74, _) | (_, 1) if number < 75 || times == [1; 3] => {
                [[times[0], 0, 0], [0, times[1], 0], [0, 0, times[2]]]
            }
            _ => return None,
        };
        let rows = rows.map(|row| row.map(f64::from));
        let across = std::array::from_fn(|i| std::array::from_fn(|j| rows[j][i]));
        let to = inverse(&across)?;
        Some(Self {
            rows,
            to,
            fixed,
            times,
        })
    }

    fn rotation(&self, own: &Rotation) -> Option<Rotation> {
        let entry = |i: usize, j: usize| -> f64 {
            let pairs = (0..3).flat_map(|k| (0..3).map(move |l| (k, l)));
            pairs
                .map(|(k, l)| self.to[i][k] * f64::from(own[k][l]) * self.rows[j][l])
                .sum()
        };
        let all: [[f64; 3]; 3] = std::array::from_fn(|i| std::array::from_fn(|j| entry(i, j)));
        let is_whole = all.iter().flatten().all(|v| (v - v.round()).abs() < 1.0e-6);
        is_whole.then(|| all.map(|row| row.map(|v| v.round() as i32)))
    }

    fn wanted(&self, symbol: &str) -> String {
        let named = self.rows.map(|row| {
            let terms = row.iter().zip(["a", "b", "c"]).filter(|(v, _)| **v != 0.0);
            let text: String = terms.map(|(v, axis)| format!("{v:+}{axis}")).collect();
            text.replace("+1", "+")
                .replace("-1", "-")
                .trim_start_matches('+')
                .to_owned()
        });
        format!(
            "in {symbol} the numbers of the wave vector belong to the cell: give it as {} of the \
             average group, with 0 for them in the vector",
            named.join(", ")
        )
    }

    fn place(&self, own: [f64; 3]) -> [f64; 3] {
        turned(&self.to, own).map(within)
    }

    fn translation(&self, own: [f64; 3]) -> Element {
        Element {
            translation: self.place(own),
            shift: within(-(0..3).map(|i| self.fixed[i] * own[i]).sum::<f64>()),
            ..Element::NONE
        }
    }

    /// Where an element with a letter can stand: those of its places that keep its glide or screw
    /// part as short as it can be, one for each shift of the wave between them.
    fn alike(&self, rotation: &Rotation, own: [f64; 3]) -> Vec<[f64; 3]> {
        let steps = [0, 1, -1];
        let all = steps.into_iter().flat_map(|a| {
            steps
                .into_iter()
                .flat_map(move |b| steps.map(move |c| [a, b, c]))
        });
        let moved: Vec<_> = all
            .map(|step| {
                let translation = std::array::from_fn(|i| own[i] + f64::from(step[i]));
                let part = along(rotation, translation);
                (translation, part.iter().map(|v| v * v).sum::<f64>())
            })
            .collect();
        let least = moved.iter().map(|m| m.1).fold(f64::INFINITY, f64::min);
        let mut found: Vec<([f64; 3], f64)> = Vec::new();
        for (translation, _) in moved.iter().filter(|m| m.1 < least + 1.0e-6) {
            let shift = self.translation(*translation).shift;
            let is_new = |f: &([f64; 3], f64)| within(f.1 - shift + 5.0e-7) > 1.0e-6;
            if found.iter().all(is_new) {
                found.push((*translation, shift));
            }
        }
        found.into_iter().map(|(t, _)| self.place(t)).collect()
    }

    /// The lattice of the average group in the larger cell, with its shifts.
    fn lattice(&self, centring: &[[f64; 3]]) -> Vec<Element> {
        let mut all: Vec<Element> = Vec::new();
        let steps = (0..self.times[0]).flat_map(|a| {
            (0..self.times[1]).flat_map(move |b| (0..self.times[2]).map(move |c| [a, b, c]))
        });
        for step in steps {
            for own in std::iter::once(&[0.0; 3]).chain(centring) {
                let made = self.translation(std::array::from_fn(|i| own[i] + f64::from(step[i])));
                if !all.iter().any(|o| is_same(o.translation, made.translation)) {
                    all.push(made);
                }
            }
        }
        all
    }
}

/// The number of each component, and whether it has a letter instead.
fn wave_of(text: &str) -> Option<([f64; 3], [bool; 3])> {
    let mut fixed = [0.0; 3];
    let mut is_free = [false; 3];
    let items: Vec<&str> = text.split(',').collect();
    if items.len() != 3 {
        return None;
    }
    for (i, item) in items.into_iter().enumerate() {
        if ["a", "b", "g", "α", "β", "γ"].contains(&item) {
            is_free[i] = true;
        } else {
            fixed[i] = super::fraction(item)?;
        }
    }
    Some((fixed, is_free))
}

/// Old symbols have a, b or c where one of today has e.
fn is_named(own: &str, given: &str) -> bool {
    let same = |(a, b): (char, char)| a == b || (a == 'e' && "abc".contains(b));
    own.len() == given.len() && own.chars().zip(given.chars()).all(same)
}

/// The setting that a symbol of the tables names; a monoclinic group has its axis along c there.
fn setting(symbol: &str) -> Option<HallSymbolEntry> {
    let name = |entry: &HallSymbolEntry| match entry.hm_full.split(' ').collect::<Vec<_>>()[..] {
        [lattice, "1", "1", element] => Some(format!("{lattice}{element}")),
        _ if (3..=15).contains(&entry.number) => None,
        _ => Some(entry.hm_short.replace(' ', "")),
    };
    (1..=SETTINGS)
        .filter_map(hall_symbol_entry)
        .find(|entry| name(entry).is_some_and(|own| is_named(&own, symbol)))
}

/// Operators that generate the group, such as `x+1/2,-y+1/2,-z+1/2,-x4,1`.
pub fn superspace(symbol: &str, wave: [f64; 3]) -> Result<Vec<String>, String> {
    let symbol: String = symbol.split_whitespace().collect();
    if symbol.starts_with(|first: char| first.is_ascii_digit()) {
        return Err("only the symbol of a superspace group is read, not its number".to_owned());
    }
    let unread = || format!("{symbol} is not a symbol such as Pnma(0,0,g)0s0");
    let (average, rest) = symbol.split_once('(').ok_or_else(unread)?;
    let (pattern, letters) = rest.split_once(')').ok_or_else(unread)?;
    if letters.contains('(') {
        return Err("only groups with one wave are converted".to_owned());
    }
    if average.contains('\'') {
        return Err("only the operators of a group with time reversal are read".to_owned());
    }
    let (fixed, is_free) = wave_of(pattern).ok_or_else(unread)?;
    let shifts: Option<Vec<f64>> = (letters.chars())
        .map(|letter| match letter {
            '0' => Some(0.0),
            's' => Some(1.0 / 2.0),
            't' => Some(1.0 / 3.0),
            'q' => Some(1.0 / 4.0),
            'h' => Some(1.0 / 6.0),
            _ => None,
        })
        .collect();
    let shifts = shifts.ok_or_else(unread)?;

    let entry = setting(average).ok_or_else(|| {
        format!("{average} is not a space group in a setting of the tables; write the operators")
    })?;
    let hall = HallSymbol::from_hall_number(entry.hall_number).ok_or_else(unread)?;
    let own: Vec<(Rotation, [f64; 3])> = (hall.traverse().iter())
        .map(|o| {
            let rotation = std::array::from_fn(|i| std::array::from_fn(|j| o.rotation[(i, j)]));
            let translation = std::array::from_fn(|i| within(o.translation[i]));
            (rotation, translation)
        })
        .collect();
    let centring: Vec<[f64; 3]> = (hall.centering_translations.iter())
        .map(|t| std::array::from_fn(|i| within(t[i])))
        .filter(|t| *t != [0.0; 3])
        .collect();
    let axes = match entry.number {
        3..=15 => [[0, 0, 1]; 3],
        number => axes(number),
    };
    let body = &average[1..];
    if matches!(entry.number, 104 | 106 | 126) && letters.contains('q') {
        return Err(format!(
            "the letters of {symbol} leave open which of two waves is meant; write the operators"
        ));
    }
    let cell = Cell::new(fixed, entry.number).ok_or_else(unread)?;
    if (0..3).any(|i| !is_free[i] && wave[i].abs() > 1.0e-4) {
        return Err(cell.wanted(&symbol));
    }
    let named = centred(&own, &centring);
    let elements = generators(&named, body, axes).ok_or_else(unread)?;
    if elements.len() != shifts.len() {
        return Err(format!(
            "{symbol} has not one letter for each of its elements"
        ));
    }

    let other = || format!("an element of {average} makes another wave of the vector");
    let mut found = cell.lattice(&centring);
    let count = own.len() * found.len();
    let first = found.len();
    let mut open = Vec::new();
    let mut places = Vec::new();
    for ((rotation, translation, _), letter) in elements.iter().zip(shifts) {
        let alike = cell.alike(rotation, *translation);
        let rotation = cell.rotation(rotation).ok_or_else(other)?;
        let sign = sign_of(&rotation, is_free).ok_or_else(other)?;
        if sign < 0 {
            if letter != 0.0 {
                return Err(format!(
                    "{symbol} has a letter for an element that turns the wave"
                ));
            }
            open.push(found.len());
        }
        found.push(Element {
            rotation,
            translation: alike[0],
            sign,
            shift: letter,
        });
        places.push(if sign < 0 { vec![alike[0]] } else { alike });
    }
    // The origin along the wave takes away the first of the open shifts.
    let more = open.len().saturating_sub(1) as u32;
    for chosen in 0..places.iter().map(Vec::len).product() {
        let mut rest = chosen;
        for (element, places) in found[first..].iter_mut().zip(&places) {
            element.translation = places[rest % places.len()];
            rest /= places.len();
        }
        for trial in 0..PARTS.pow(more) {
            let mut rest = trial;
            for place in open.iter().skip(1) {
                found[*place].shift = f64::from(rest % PARTS) / f64::from(PARTS);
                rest /= PARTS;
            }
            if makes(&found, count) {
                return Ok(found.iter().map(Element::text).collect());
            }
        }
    }
    Err(format!("the letters of {symbol} make no group"))
}

fn centred(own: &[(Rotation, [f64; 3])], centring: &[[f64; 3]]) -> Vec<(Rotation, [f64; 3])> {
    let mut all = own.to_vec();
    for t in centring {
        let moved = (own.iter()).map(|(r, v)| (*r, std::array::from_fn(|i| within(v[i] + t[i]))));
        all.extend(moved);
    }
    all
}

/// Whether every wave with such free components stays (+1) or is turned (−1).
fn sign_of(rotation: &Rotation, is_free: [bool; 3]) -> Option<i32> {
    [1, -1].into_iter().find(|sign| {
        let keeps = |i: usize| (0..3).all(|j| rotation[i][j] == if i == j { *sign } else { 0 });
        (0..3).all(|i| !is_free[i] || keeps(i))
    })
}

/// Whether the elements make a group of so many, one shift for each.
fn makes(generators: &[Element], count: usize) -> bool {
    let mut all = vec![Element::NONE];
    let mut next = 0;
    while next < all.len() {
        for generator in generators {
            let made = generator.after(&all[next]);
            let known = all.iter().find(|own| {
                own.rotation == made.rotation && is_same(own.translation, made.translation)
            });
            match known {
                Some(own) if within(own.shift - made.shift + 5.0e-7) > 1.0e-6 => return false,
                Some(_) => {}
                None if all.len() == count => return false,
                None => all.push(made),
            }
        }
        next += 1;
    }
    all.len() == count
}
