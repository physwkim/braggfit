//! Objects that stand for many atoms: spherical shells and solid balls.

use std::collections::BTreeMap;

use crate::engine::ShellFunctions;
use phasesmith_crystallography::SpaceGroup;

use super::links::{Links, Move, Unit};
use super::magnetic::Rotation;
use super::{Log, TOLERANCE};
use crate::pcr::model::{Atom, Harmonics, Object};
use crate::pcr::text::Number;

/// Below this a part of a harmonic comes from the digits of the matrix of its axes.
const ROUNDING: f64 = 1.0e-4;

/// A site that is a shell or a ball.
pub struct Shell<'a> {
    object: &'a Object,
    pub element: &'a str,
    /// The names of what each coefficient after the first adds to, with its factor.
    coefficients: Vec<Vec<(String, f64)>>,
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
        match shell.expand(harmonics, cell, &site) {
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
        cell: [f64; 6],
        site: &[Rotation],
    ) -> Result<(), String> {
        let axes = Axes::new(&harmonics.axes.item, cell)?;
        let uniform: &[i32] = if harmonics.cubic { &[0, 1] } else { &[0, 0, 1] };
        if harmonics.indices.first().is_none_or(|i| i != uniform) {
            return Err("the first coefficient has to be that of l = 0".into());
        }
        let first = self.object.values[2].item.value.get();
        if first <= 0.0 {
            return Err(format!("a coefficient of l = 0 of {first}"));
        }
        let every = signed_permutations();
        let [plain, cubic] = [&every[..1], &every[..]];
        for (i, indices) in harmonics.indices.iter().enumerate().skip(1) {
            let written = || {
                let words: Vec<String> = indices.iter().map(i32::to_string).collect();
                words.join(" ")
            };
            let (l, label, sign, rotations) = match indices[..] {
                [l @ (4 | 6 | 8 | 10 | 12 | 14 | 16 | 18), 1] => (l, format!("{l}_0"), 1.0, cubic),
                [l @ (12 | 16 | 18), 2] => (l, format!("{l}_4+"), 1.0, cubic),
                [l @ 1..=18, m, p @ (-1 | 1)] if m <= l && (m > 0 || m == 0 && p == 1) => {
                    let part = match (m, p) {
                        (0, _) => "",
                        (_, 1) => "+",
                        _ => "-",
                    };
                    let sign = if m % 2 == 0 { 1.0 } else { -1.0 };
                    (l, format!("{l}_{m}{part}"), sign, plain)
                }
                _ => return Err(format!("no function {} is known", written())),
            };
            if harmonics.indices[..i].contains(indices) {
                return Err(format!("{} is there twice", written()));
            }
            // The program goes wrong where l falls.
            if l < self.order {
                return Err("the coefficients have to be in the order of l".into());
            }
            self.order = l;
            let degree = l.unsigned_abs() as usize;
            let given = ShellFunctions::new(rotations, [1.0, 1.0, 1.0, 90.0, 90.0, 90.0], degree);
            let place = given.labels().position(|own| own == label);
            let place = place.ok_or_else(|| format!("no function {} is known", written()))?;
            let ours = ShellFunctions::new(site, cell, degree);
            let along = |hkl| sign * given.at(axes.local(hkl))[place];
            let Some(parts) = ours.expand(along, degree) else {
                return Err(format!("{} is not of the symmetry of the site", written()));
            };
            let parts = ours.labels().zip(parts);
            let parts = parts.filter(|(_, part)| part.abs() > ROUNDING);
            let parts = parts.map(|(label, part)| (label.to_owned(), part / first));
            self.coefficients.push(parts.collect());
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
        self.refine_coefficients(prefix, links, log);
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

    fn refine_coefficients(&self, prefix: &str, links: &mut Links, log: &mut Log) {
        let given: Vec<_> = (self.object.values.iter().skip(3))
            .zip(&self.coefficients)
            .collect();
        let mut ours: BTreeMap<&str, f64> = BTreeMap::new();
        let mut movers: BTreeMap<&str, usize> = BTreeMap::new();
        for (value, parts) in &given {
            for (label, factor) in *parts {
                *ours.entry(label).or_default() += factor * value.item.value.get();
                *movers.entry(label).or_default() += usize::from(links.can_move(**value));
            }
        }
        let name = |label: &str| format!("{prefix}/shell_{label}");
        if movers.values().all(|count| *count < 2) {
            for (label, value) in &ours {
                links.set(name(label), *value);
            }
            for (value, parts) in given {
                let own = value.item.value.get();
                let unit =
                    |(label, by): &(String, f64)| Unit::meeting(*by, own, ours[label.as_str()]);
                let parts = parts.iter().map(|part| (name(&part.0), unit(part)));
                links.refine_together(parts.collect(), *value, log);
            }
            return;
        }
        let mut moves = Vec::new();
        for (value, parts) in given {
            if links.refines(*value) {
                let by = |label: &str| parts.iter().find(|part| part.0 == label).map(|part| part.1);
                let rates = ours.keys().map(|label| by(label).unwrap_or(0.0));
                let rates = rates.map(|by| by * value.item.multiplier()).collect();
                moves.push(Move {
                    param: *value,
                    rates,
                });
            }
        }
        let labels: Vec<&str> = ours.keys().copied().collect();
        links.curve(ours.values().copied().collect(), moves, |i| name(labels[i]));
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

/// The axes of harmonics in the program.
struct Axes {
    /// The lattice vectors, with x along a and z along c*.
    edges: [[f64; 3]; 3],
    /// The local axes, in columns.
    turn: [[f64; 3]; 3],
}

impl Axes {
    fn new(numbers: &[Number], cell: [f64; 6]) -> Result<Self, String> {
        let turn = [0, 3, 6].map(|j| [0, 1, 2].map(|i| numbers[j + i].get()));
        for i in 0..3 {
            for j in 0..=i {
                let product: f64 = turn.iter().map(|row| row[i] * row[j]).sum();
                if (product - f64::from(i == j)).abs() > 0.002 {
                    return Err("the matrix of the axes is no rotation".into());
                }
            }
        }
        let [a, b, c] = [cell[0], cell[1], cell[2]];
        let [alpha, beta, gamma] = [cell[3], cell[4], cell[5]].map(|v| v.to_radians().cos());
        let across = (1.0 - gamma * gamma).sqrt();
        let tilt = (alpha - beta * gamma) / across;
        let up = (1.0 - beta * beta - tilt * tilt).sqrt();
        Ok(Self {
            edges: [
                [a, 0.0, 0.0],
                [b * gamma, b * across, 0.0],
                [c * beta, c * tilt, c * up],
            ],
            turn,
        })
    }

    /// The direction of the normal of the planes `hkl` in the local axes.
    fn local(&self, hkl: [f64; 3]) -> [f64; 3] {
        let mut normal = [0.0; 3];
        for i in 0..3 {
            let before: f64 = (0..i).map(|j| self.edges[i][j] * normal[j]).sum();
            normal[i] = (hkl[i] - before) / self.edges[i][i];
        }
        [0, 1, 2].map(|i| (0..3).map(|j| self.turn[j][i] * normal[j]).sum())
    }
}

/// The rotations of a cube with their inversions, the identity first.
fn signed_permutations() -> Vec<Rotation> {
    let mut all = Vec::new();
    for order in [
        [0, 1, 2],
        [1, 2, 0],
        [2, 0, 1],
        [0, 2, 1],
        [2, 1, 0],
        [1, 0, 2],
    ] {
        for signs in 0..8 {
            let row = |i: usize| {
                let mut row = [0; 3];
                row[order[i]] = if signs >> i & 1 == 0 { 1 } else { -1 };
                row
            };
            all.push([row(0), row(1), row(2)]);
        }
    }
    all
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
