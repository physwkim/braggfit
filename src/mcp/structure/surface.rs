//! A map of the cell in the picture of the structure: where it has one value.

use std::sync::Arc;

use crate::engine::MapKind;
use serde::Serialize;

use super::Structure;
use crate::mcp::density::Drawn;
use crate::mcp::drawing::{self, Points, plain_level};
use crate::mcp::landscape::Mapped;

/// More are not turned smoothly.
const MOST_POINTS: usize = 8_000_000;
/// Of a cell: nearer points are one.
const SAME: f64 = 1.0e-6;

/// The values of a map on a grid.
#[derive(Clone, Debug, PartialEq)]
pub struct Volume {
    pub title: String,
    pub unit: String,
    pub revision: u64,
    /// How many cells of the phase it holds along a, b and c.
    cells: [usize; 3],
    size: [usize; 3],
    /// That along a runs fastest.
    values: Vec<f32>,
    pub lowest: f64,
    pub highest: f64,
    of: Of,
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum Of {
    /// Peaks are at atoms.
    Atoms,
    /// A difference or vectors.
    Contrast,
    /// What an ion meets, who goes where it is low: up to there the usual surface goes.
    Ways(f64),
}

fn ends(values: &[f32]) -> [f64; 2] {
    let start = (f32::INFINITY, f32::NEG_INFINITY);
    let (low, high) = (values.iter()).fold(start, |(a, b), own| (a.min(*own), b.max(*own)));
    [low, high].map(f64::from)
}

impl Volume {
    #[must_use]
    pub fn of_density(drawn: &Drawn) -> Self {
        let own = &drawn.density;
        let [lowest, highest] = ends(&own.values);
        Self {
            title: drawn.name(),
            unit: format!("{}/Å³", own.unit),
            revision: drawn.revision,
            cells: own.cells,
            size: own.size,
            values: own.values.clone(),
            lowest,
            highest,
            of: match own.kind {
                MapKind::Observed | MapKind::Calculated | MapKind::Double => Of::Atoms,
                MapKind::Difference
                | MapKind::Patterson
                | MapKind::PattersonCalculated
                | MapKind::Given => Of::Contrast,
            },
        }
    }

    #[must_use]
    pub fn of_landscape(mapped: &Mapped) -> Self {
        let own = &mapped.found;
        let [lowest, highest] = ends(&own.values);
        let on = own.directions[0];
        // A mismatch is 0 on a whole surface: how high it is between the points of the grid says
        // only how far apart they are.
        let above = match own.unit {
            "eV" if on.is_finite() => on,
            _ if on.is_finite() => on.max(own.above),
            _ => own.above,
        };
        Self {
            title: mapped.name(),
            unit: own.unit.to_owned(),
            revision: mapped.revision,
            cells: [1; 3],
            size: own.size,
            values: own.values.clone(),
            lowest,
            highest,
            of: Of::Ways(own.lowest + above),
        }
    }

    /// Whether a surface lies at the level below 0 too.
    #[must_use]
    pub fn both(&self) -> bool {
        !matches!(self.of, Of::Ways(_))
    }

    fn at(&self, [x, y, z]: [usize; 3]) -> f32 {
        self.values[(z * self.size[1] + y) * self.size[0] + x]
    }

    fn usual(&self, atoms: &[drawing::Atom], cell: [f64; 6]) -> (f64, String) {
        match self.of {
            Of::Atoms => drawing::surface(
                &Points {
                    cell,
                    cells: self.cells,
                    size: self.size,
                    at: &|own| self.at(own),
                },
                atoms,
            ),
            Of::Contrast => (
                plain_level(&self.values),
                "the mean of the absolute values and twice their spread".into(),
            ),
            Of::Ways(level) => (
                level,
                "there the ion goes on without end, if it can at all".into(),
            ),
        }
    }

    /// The values in a part of the crystal, with its faces.
    pub fn cut(&self, range: [[f64; 2]; 3]) -> Result<Cut, String> {
        // Between which two points of the grid each is, and how far from the first.
        let along = [0, 1, 2].map(|axis| {
            let ([from, to], count) = (range[axis], self.size[axis]);
            let step = self.cells[axis] as f64 / count as f64;
            let (first, last) = ((from / step - SAME).ceil(), (to / step + SAME).floor());
            let inside = (0..)
                .map(|own| (first + f64::from(own)) * step)
                .take_while(|at| *at <= (last + 0.5) * step);
            let inside = inside.filter(|at| at - from > SAME && to - at > SAME);
            let all: Vec<f64> = [from].into_iter().chain(inside).chain([to]).collect();
            let near = all.iter().map(|at| {
                let own = at / step;
                let whole = (own + SAME).floor();
                let first = whole.rem_euclid(count as f64) as usize % count;
                let part = (own - whole).max(0.0);
                let part = if part < 1.0e-4 { 0.0 } else { part };
                (first, (first + 1) % count, part as f32)
            });
            let near: Vec<(usize, usize, f32)> = near.collect();
            (all, near)
        });
        let count: usize = along.iter().map(|own| own.0.len()).product();
        if count > MOST_POINTS {
            return Err(format!(
                "the map has {count} points in what is drawn, more than {MOST_POINTS}: draw fewer \
                 cells or make the map with a longer step"
            ));
        }
        let [(a, xs), (b, ys), (c, zs)] = along;
        let mut values = Vec::with_capacity(count);
        let between = |low: f32, high: f32, part: f32| low + (high - low) * part;
        for &(z, up, high) in &zs {
            for &(y, beside, wide) in &ys {
                for &(x, next, far) in &xs {
                    let line = |y: usize, z: usize| match far > 0.0 {
                        true => between(self.at([x, y, z]), self.at([next, y, z]), far),
                        false => self.at([x, y, z]),
                    };
                    let plane = |z: usize| match wide > 0.0 {
                        true => between(line(y, z), line(beside, z), wide),
                        false => line(y, z),
                    };
                    values.push(match high > 0.0 {
                        true => between(plane(z), plane(up), high),
                        false => plane(z),
                    });
                }
            }
        }
        Ok(Cut {
            along: [a, b, c],
            values,
        })
    }
}

/// A block of a map.
#[derive(Clone, Debug, PartialEq)]
pub struct Cut {
    /// Fractional, of its points.
    pub along: [Vec<f64>; 3],
    /// That along a runs fastest.
    pub values: Vec<f32>,
}

/// Where a map has a value.
#[derive(Clone, Debug, PartialEq)]
pub struct Surface {
    pub map: Arc<Volume>,
    pub level: f64,
    /// Why the level is there, if nobody chose it.
    pub about: String,
}

impl Surface {
    /// The values that have a surface in the map: that at the level first.
    pub fn levels(&self) -> impl Iterator<Item = f64> + '_ {
        let other = (self.map.both() && self.level != 0.0).then_some(-self.level);
        let there = |level: &f64| self.map.lowest < *level && *level < self.map.highest;
        std::iter::once(self.level).chain(other).filter(there)
    }

    pub(super) fn told(&self) -> Told<'_> {
        Told {
            map: &self.map.title,
            unit: &self.map.unit,
            lowest: self.map.lowest,
            highest: self.map.highest,
            level: self.level,
            drawn_at: self.levels().collect(),
            about: &self.about,
        }
    }
}

#[derive(Debug, Serialize)]
pub(super) struct Told<'a> {
    map: &'a str,
    unit: &'a str,
    lowest: f64,
    highest: f64,
    level: f64,
    /// Yellow above 0, blue below, green for what an ion meets.
    drawn_at: Vec<f64>,
    #[serde(skip_serializing_if = "str::is_empty")]
    about: &'a str,
}

impl Structure {
    /// Adds a surface; at a level that suits the map if none is given.
    pub fn draw(&mut self, map: Arc<Volume>, level: Option<f64>) -> Result<(), String> {
        let (level, about) = match level {
            Some(level) if !level.is_finite() => return Err("the level is not a number".into()),
            Some(level) => (level, String::new()),
            None => map.usual(&self.once, self.cell),
        };
        self.surface = Some(Surface { map, level, about });
        Ok(())
    }
}
