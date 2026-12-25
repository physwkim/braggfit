//! The propagation vector that explains the lines a cell leaves over: tried at the points, on the
//! lines and planes of the zone and in all of it, and judged by how many vectors would do as well
//! by chance.

mod boxes;
mod lattice;
mod letter;
mod shape;
pub mod zone;

use serde::{Deserialize, Serialize};

use crate::merit::Line;
use crate::{IndexError, refuse};
use boxes::Hunt;
pub use lattice::Basic;
use lattice::{Near, Space};
use letter::Letters;
pub use shape::{Face, Mark, Shape, Special, shape};
use zone::{Stratum, strata};

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum Kind {
    Point,
    Line,
    Plane,
    General,
}

impl Kind {
    pub const ALL: [Self; 4] = [Self::Point, Self::Line, Self::Plane, Self::General];
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct Options {
    /// The least special vectors that are tried.
    pub upto: Kind,
    /// Only vectors with fractions of a denominator up to [`Options::DENOMINATOR`].
    pub commensurate: bool,
    /// Satellites up to this order.
    pub orders: u8,
    /// How many lines may belong to something else; a fifth of them if left out.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub impurities: Option<usize>,
    /// Whether two vectors together are tried; if left out, where one alone does not do.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub two: Option<bool>,
    /// If one to three points of the zone together explain at least so many percent of the lines,
    /// the smallest such sets are the answer and nothing else is tried.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub points: Option<f64>,
}

impl Default for Options {
    fn default() -> Self {
        Self {
            upto: Kind::General,
            commensurate: false,
            orders: 1,
            impurities: None,
            two: None,
            points: None,
        }
    }
}

impl Options {
    pub const DENOMINATOR: i32 = 8;
    pub const MOST_ORDERS: u8 = 7;
    pub const MOST_LINES: usize = 64;

    /// How many of so many lines may belong to something else.
    #[must_use]
    pub fn left(&self, lines: usize) -> usize {
        self.impurities.unwrap_or(lines / 5)
    }

    pub fn check(&self) -> Result<(), IndexError> {
        if !(1..=Self::MOST_ORDERS).contains(&self.orders) {
            return refuse(format!(
                "the orders of the satellites go from 1 to {}",
                Self::MOST_ORDERS
            ));
        }
        if (self.points).is_some_and(|share| !(share > 0.0 && share <= 100.0)) {
            return refuse("the share of the lines for sets of points is above 0 and up to 100 %");
        }
        Ok(())
    }
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Wave {
    /// In a*, b*, c* of the cell; the shortest of those that a powder does not tell apart.
    pub k: [f64; 3],
    /// Of the free components, from the scatter of the lines; none of a vector that was not
    /// refined or has as many of them as lines.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub esd: Option<[f64; 3]>,
    pub kind: Kind,
    /// The vectors of its kind, as `(0, u, 1/2)`.
    pub form: String,
    /// The letter of a point or line of the zone, for the standard axes of the lattice.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub letter: Option<String>,
}

/// A line with the satellite that a vector gives it: `hkl` + `order`·k.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Satellite {
    pub place: f64,
    /// Which of the vectors explains it, if one does.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub of: Option<Indexed>,
}

#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Indexed {
    pub wave: usize,
    pub order: u8,
    pub hkl: [i32; 3],
    /// Seen less calculated, in the unit of the pattern.
    pub difference: f64,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Solution {
    /// One, or up to three together.
    pub waves: Vec<Wave>,
    /// Vectors that put a satellite at the same place of every line, in the stead of the last.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub alike: Vec<[f64; 3]>,
    pub explained: usize,
    /// Logarithm of one over the number of vectors expected to do as well by chance.
    pub rank: f64,
    pub lines: Vec<Satellite>,
}

/// Solutions that are given.
const KEPT: usize = 20;
/// Special vectors that a second one is looked for beside.
const FIRST: usize = 3;
/// Points of the zone that make a set.
const SET: usize = 3;

/// The vectors that explain the lines, the best first; a search that `stop` ends gives what it
/// has. `told` counts the vectors and boxes tried.
pub fn search(
    basic: &Basic,
    lines: &[Line],
    options: &Options,
    threads: usize,
    told: &(dyn Fn(u64) + Sync),
    stop: &(dyn Fn() -> bool + Sync),
) -> Result<Vec<Solution>, IndexError> {
    options.check()?;
    let sound = |l: &Line| {
        let all = [l.q, l.tolerance, l.slope.abs(), l.weight];
        all.iter().all(|v| *v > 0.0 && v.is_finite()) && l.place.is_finite()
    };
    if !lines.iter().all(sound) {
        return refuse("a line has a place, and 1/d², a tolerance and a weight above zero");
    }
    if lines.is_empty() || lines.len() > Options::MOST_LINES {
        return refuse(format!(
            "a propagation vector is looked for from 1 to {} lines, and there are {}",
            Options::MOST_LINES,
            lines.len()
        ));
    }
    let space = Space::of(basic)?;
    let strata = strata(&space.operations);
    let letters = Letters::of(&space);
    if let Some(share) = options.points {
        let hunt = Hunt::new(&space, lines, options, threads.max(1), told, stop)?;
        let sets = hunt.sets(&strata, &letters, share);
        if !sets.is_empty() {
            return Ok(sets);
        }
    }
    let hunt = |lines: &[Line]| -> Result<Vec<Solution>, IndexError> {
        let mut hunt = Hunt::new(&space, lines, options, threads.max(1), told, stop)?;
        for own in strata.iter().filter(|own| own.kind() <= options.upto) {
            hunt.stratum(own);
        }
        Ok(hunt.solutions(&strata, &letters))
    };
    let mut found = hunt(lines)?;
    let lacks = |own: &Solution| own.explained < lines.len() || own.waves[0].kind == Kind::General;
    if options.two.unwrap_or(found.first().is_none_or(lacks)) {
        let special = |own: &&Solution| own.waves[0].kind == Kind::Point && own.explained > 1;
        let firsts: Vec<Solution> = found.iter().filter(special).take(FIRST).cloned().collect();
        for first in firsts {
            let of = |n: &usize| first.lines[*n].of.is_none();
            let rest: Vec<usize> = (0..lines.len()).filter(of).collect();
            if rest.is_empty() || stop() {
                continue;
            }
            let left: Vec<Line> = rest.iter().map(|n| lines[*n]).collect();
            let seconds = hunt(&left)?;
            found.extend(seconds.into_iter().take(FIRST).map(|second| {
                let mut both = first.clone();
                for (n, line) in rest.iter().zip(second.lines) {
                    both.lines[*n].of = line.of.map(|of| Indexed { wave: 1, ..of });
                }
                both.waves.extend(second.waves);
                both.alike = second.alike;
                both.explained += second.explained;
                let sum = (first.rank + second.rank).max(0.0);
                both.rank = -boxes::by_chance(2, sum) - (FIRST as f64).ln();
                both
            }));
        }
    }
    let enough = lines.len() - options.left(lines.len()).min(lines.len() - 1);
    found.retain(|own| own.explained >= enough);
    found.sort_by(|a, b| b.rank.total_cmp(&a.rank));
    found.truncate(KEPT);
    Ok(found)
}

impl Stratum {
    pub fn kind(&self) -> Kind {
        Kind::ALL[self.along.len()]
    }
}

impl Wave {
    fn new(
        space: &Space,
        letters: &Letters,
        near: &Near,
        stratum: &Stratum,
        esd: Option<[f64; 3]>,
    ) -> Self {
        Self {
            k: near.k,
            esd,
            kind: stratum.kind(),
            form: space.form(near, stratum),
            letter: (letters.name(&space.operations, stratum, near.own)).map(str::to_owned),
        }
    }
}
