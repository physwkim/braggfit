//! Objects that stand for many atoms: spherical shells and solid balls.

use phasesmith_crystallography::SpaceGroup;

use super::links::{Links, Unit};
use super::magnetic::{Rotation, determinant};
use super::{Log, TOLERANCE};
use crate::model::{Atom, Harmonics, Object};

/// A site that is a shell or a ball.
pub struct Shell<'a> {
    object: &'a Object,
    pub element: &'a str,
    /// Name of each coefficient, with the factor that makes it ours.
    coefficients: Vec<(String, f64)>,
    order: i32,
    /// Its atoms are those of no element: each scatters as one electron, or with 10 fm.
    pub is_ball: bool,
    thins: bool,
}

impl<'a> Shell<'a> {
    /// `None` after a refusal.
    pub fn new(
        atom: &'a Atom,
        object: &'a Object,
        (group, cell, xyz): (&SpaceGroup, [f64; 6], [f64; 3]),
        log: &mut Log,
    ) -> Option<Self> {
        let line = atom.numbers.line;
        let kind = atom.kind.to_ascii_uppercase();
        let is_ball = kind == "SPHE";
        if !is_ball && !matches!(kind.as_str(), "SPHS" | "SASH") {
            let reason = match kind.as_str() {
                "ELLI" => {
                    "an ellipsoid (ELLI) scatters nothing in the program, whatever its f1 to f7"
                }
                "DISK" => "the program knows no scattering of a disk (DISK) and stops",
                _ => "with N_t 4 only spherical shells (SPHS, SASH) and balls (SPHE) are supported",
            };
            log.fatal(line, &atom.label, reason);
            return None;
        }
        // The program looks at two characters, and calculates with f = 1 where they are no element.
        let start = atom.label.get(..2).unwrap_or(&atom.label);
        let is_element = super::species(start).is_some_and(|kind| kind.eq_ignore_ascii_case(start));
        if is_ball {
            let form = object.values[2].item.value.get();
            if ![1.0, 2.0].contains(&form) {
                let reason = format!(
                    "a ball (SPHE) with f3 = {form}: 1 is one of even density and 2 one that thins \
                     out towards its surface, any other a point"
                );
                log.fatal(object.values[2].line, "f3", reason);
                return None;
            }
        } else if !is_element {
            let reason = "the name of a shell has to start with the symbol of its element";
            log.fatal(line, &atom.label, reason);
            return None;
        }
        let mut shell = Self {
            object,
            element: if is_element { start } else { "C" },
            coefficients: Vec::new(),
            order: 0,
            is_ball,
            thins: is_ball && object.values[2].item.value.get() == 2.0,
        };
        let Some(harmonics) = &object.harmonics else {
            return Some(shell);
        };
        let site = rotations_at(group, xyz);
        match shell.expand(harmonics, group, cell, &site) {
            Ok(()) => Some(shell),
            Err(reason) => {
                log.fatal(harmonics.axes.line, "harmonics", reason);
                None
            }
        }
    }

    fn expand(
        &mut self,
        harmonics: &Harmonics,
        group: &SpaceGroup,
        cell: [f64; 6],
        site: &[Rotation],
    ) -> Result<(), String> {
        let own = [1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0];
        if harmonics.axes.item.iter().map(|v| v.get()).ne(own) {
            return Err("axes other than those of the cell are not supported".into());
        }
        let uniform: &[i32] = if harmonics.cubic { &[0, 1] } else { &[0, 0, 1] };
        if harmonics.indices.first().is_none_or(|i| i != uniform) {
            return Err("the first coefficient has to be that of l = 0".into());
        }
        let first = self.object.values[2].item.value.get();
        if first <= 0.0 {
            return Err(format!("a coefficient of l = 0 of {first}"));
        }
        let laue = |rotations: &[Rotation]| {
            let twice = |r: &Rotation| rotations.contains(&r.map(|row| row.map(|v| -v)));
            rotations.len() * if rotations.iter().any(twice) { 1 } else { 2 }
        };
        let [a, b, c, angles @ ..] = cell;
        let is_right = angles == [90.0; 3];
        let is_cubic = is_right && a == b && b == c;
        if harmonics.cubic && !(is_cubic && laue(site) == 48) {
            return Err(
                "cubic harmonics (klj) are supported at a site of cubic symmetry with \
                        its fourfold axes only"
                    .into(),
            );
        }
        // Ours have z along the axis of the highest order.
        let proper = rotations(group).into_iter().filter(|r| determinant(r) == 1);
        let trace = |r: &Rotation| r[0][0] + r[1][1] + r[2][2];
        let proper: Vec<Rotation> = proper.filter(|r| matches!(trace(r), -1 | 1)).collect();
        let highest = proper.iter().map(trace).max();
        let mut highest = proper.iter().filter(|r| Some(trace(r)) == highest);
        let is_along_c = proper.is_empty() || highest.any(|r| r[2][2] == 1);
        if !harmonics.cubic && !(is_right && is_along_c) {
            return Err(
                "harmonics ylmp are supported in cells of right angles with the axis of \
                        the highest order along c only"
                    .into(),
            );
        }
        for indices in &harmonics.indices[1..] {
            let written = || {
                let words: Vec<String> = indices.iter().map(i32::to_string).collect();
                words.join(" ")
            };
            let (label, sign) = match indices[..] {
                [l @ (4 | 6 | 8 | 10 | 12 | 14 | 16 | 18), 1] => (format!("{l}_0"), 1.0),
                [l @ (12 | 16 | 18), 2] => (format!("{l}_4+"), 1.0),
                [l @ 1..=18, m, p @ (-1 | 1)] if m <= l && (m > 0 || m == 0 && p == 1) => {
                    if !site.iter().all(|r| keeps([l, m, p], r)) {
                        return Err(format!("{} is not of the symmetry of the site", written()));
                    }
                    let part = match (m, p) {
                        (0, _) => "",
                        (_, 1) => "+",
                        _ => "-",
                    };
                    let sign = if m % 2 == 0 { 1.0 } else { -1.0 };
                    (format!("{l}_{m}{part}"), sign)
                }
                _ => return Err(format!("no function {} is known", written())),
            };
            if self.coefficients.iter().any(|(known, _)| *known == label) {
                return Err(format!("{} is there twice", written()));
            }
            // The program goes wrong where l falls.
            if indices[0] < self.order {
                return Err("the coefficients have to be in the order of l".into());
            }
            self.order = indices[0];
            self.coefficients.push((label, sign / first));
        }
        Ok(())
    }

    /// How many times the amplitude of one atom of the site it scatters in all.
    pub fn count(&self) -> f64 {
        let value = |i: usize| self.object.values[i].item.value.get();
        value(1) * self.object.harmonics.as_ref().map_or(1.0, |_| value(2))
    }

    /// The parameters of the site `prefix`; `occupancy` is that of a single atom.
    pub fn refine(
        &self,
        (atom, prefix): (&Atom, &str),
        occupancy: f64,
        links: &mut Links,
        log: &mut Log,
    ) {
        let values = &self.object.values;
        let radius = format!("{prefix}/radius");
        links.set(&radius, values[0].item.value.get());
        links.refine(radius, values[0], Unit::scale(1.0), log);
        let first = self.object.harmonics.as_ref().map(|_| values[2]);
        let coefficients = values.iter().skip(3).zip(&self.coefficients);
        for (value, (label, factor)) in coefficients.clone() {
            let name = format!("{prefix}/shell_{label}");
            let unit = Unit::scale(*factor);
            links.set(&name, unit.of(value.item.value.get()));
            links.refine(name, *value, unit, log);
        }
        if links.can_move(values[1]) {
            if links.can_move(atom.site.occ) {
                let reason = "the number of atoms of a shell next to its refined occupancy";
                log.drop(values[1].line, "f2", reason);
            } else {
                let each = first.map_or(1.0, |first| first.item.value.get());
                let unit = Unit::scale(occupancy * each);
                links.refine(format!("{prefix}/occ"), values[1], unit, log);
            }
        }
        if let Some(first) = first.filter(|first| links.can_move(*first)) {
            let reason = "the coefficient of l = 0, which does the same as the number of atoms";
            log.drop(first.line, "f3", reason);
        }
        let used = match first {
            Some(_) => 3 + self.coefficients.len(),
            None => 2,
        };
        for (i, value) in values.iter().enumerate().skip(used) {
            if links.can_move(*value) {
                let reason = "nothing in this shell depends on it";
                log.note(value.line, &format!("f{}", i + 1), reason);
            }
        }
    }

    /// The entry in `shells` of the phase.
    pub fn toml(&self) -> String {
        let radius = self.object.values[0].item.value.get();
        match self.order {
            _ if self.thins => format!("{{ thinning_ball = {{ radius = {radius:?} }} }}"),
            _ if self.is_ball => format!("{{ ball = {{ radius = {radius:?} }} }}"),
            0 => format!("{{ radius = {radius:?} }}"),
            order => format!("{{ radius = {radius:?}, order = {order} }}"),
        }
    }
}

fn rotations(group: &SpaceGroup) -> Vec<Rotation> {
    distinct(group.operations().iter().map(|o| o.rotation()))
}

pub fn rotations_at(group: &SpaceGroup, xyz: [f64; 3]) -> Vec<Rotation> {
    let fixes = |image: [f64; 3]| {
        image.iter().zip(xyz).all(|(a, b)| {
            let apart = a - b;
            (apart - apart.round()).abs() <= TOLERANCE
        })
    };
    let own = group.operations().iter();
    let own = own.filter(|o| fixes(o.apply_fractional(xyz)));
    distinct(own.map(|o| o.rotation()))
}

fn distinct(all: impl Iterator<Item = Rotation>) -> Vec<Rotation> {
    let mut rotations: Vec<Rotation> = all.collect();
    rotations.sort_unstable();
    rotations.dedup();
    rotations
}

/// Whether the harmonic `l m p`, cosine or sine, is the same after a rotation that only
/// interchanges and reverses right-angled axes.
fn keeps([l, m, p]: [i32; 3], rotation: &Rotation) -> bool {
    let z = rotation[2][2];
    if z == 0 {
        return false;
    }
    let part = |x: f64, y: f64| {
        let angle = f64::from(m) * y.atan2(x);
        if p == 1 { angle.cos() } else { angle.sin() }
    };
    let (x, y) = (0.9, 0.2);
    let turned = |row: [i32; 3]| f64::from(row[0]) * x + f64::from(row[1]) * y;
    let sign = if z < 0 && (l - m) % 2 != 0 { -1.0 } else { 1.0 };
    (sign * part(turned(rotation[0]), turned(rotation[1])) - part(x, y)).abs() < 1.0e-9
}
