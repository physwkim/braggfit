use std::collections::BTreeSet;

use crate::engine::Phase;

use crate::search::data::families;
use crate::search::geometry::{Cell, Matrix, Vector, inverse, length, minus, plus, product, times};
use crate::search::problem::echelon;
use crate::search::{Observed, SearchError};

/// Origins are shifted by multiples of 1/24 of the cell. The normalizers of the space groups need
/// no others: International Tables A (2016), table 3.5.2.
const GRID: usize = 24;

/// The changes of a structure that neither the space group nor the data can tell.
pub struct Same {
    changes: Vec<(Matrix, Vector)>,
    /// Along these the origin is free.
    polar: Vec<Vector>,
    /// By atom: only atoms of one kind are exchanged.
    kinds: Vec<usize>,
}

fn whole(v: f64) -> bool {
    (v - v.round()).abs() < 1.0e-4
}

/// The integer matrices that keep every length, with elements up to 1: those of a reduced or
/// conventional cell have no larger ones.
fn metric(basis: &Matrix) -> Vec<[[i32; 3]; 3]> {
    let square: Matrix = std::array::from_fn(|i| {
        std::array::from_fn(|j| (0..3).map(|k| basis[k][i] * basis[k][j]).sum())
    });
    let edge = |i: usize| square[i][i].sqrt();
    let along = |a: Vector, b: Vector| {
        let turned = times(&square, b);
        a[0] * turned[0] + a[1] * turned[1] + a[2] * turned[2]
    };
    let columns: Vec<[i32; 3]> = (0..27)
        .map(|n| [n / 9 - 1, n / 3 % 3 - 1, n % 3 - 1])
        .collect();
    let fits = |chosen: &[[i32; 3]], next: [i32; 3]| {
        let j = chosen.len();
        (chosen.iter().chain([&next]).enumerate()).all(|(i, own)| {
            let found = along(own.map(f64::from), next.map(f64::from));
            (found - square[i][j]).abs() < 1.0e-3 * edge(i) * edge(j)
        })
    };
    let mut list = Vec::new();
    for &a in columns.iter().filter(|a| fits(&[], **a)) {
        for &b in columns.iter().filter(|b| fits(&[a], **b)) {
            for &c in columns.iter().filter(|c| fits(&[a, b], **c)) {
                list.push(std::array::from_fn(|i| [a[i], b[i], c[i]]));
            }
        }
    }
    list
}

/// Whether the change turns the reflections of every observation into the same reflections.
fn unseen(phase: &Phase, turn: &[[i32; 3]; 3], observed: &[Observed]) -> Result<bool, SearchError> {
    let turned = |h: [i32; 3]| std::array::from_fn(|j| (0..3).map(|i| h[i] * turn[i][j]).sum());
    for own in observed {
        let hkl = own.reflections.iter().map(|r| r.hkl);
        if families(phase, hkl.clone())? != families(phase, hkl.map(turned))? {
            return Ok(false);
        }
    }
    Ok(true)
}

impl Same {
    pub fn new(phase: &Phase, cell: &Cell, observed: &[Observed]) -> Result<Self, SearchError> {
        let sites = phase.sites();
        let kinds = (sites.iter())
            .map(|site| {
                let same = |other: &&crate::engine::Site| {
                    other.element == site.element
                        && (other.occupancy - site.occupancy).abs() < 1.0e-3
                };
                sites.iter().take_while(|other| !same(other)).count()
            })
            .collect();
        let rotations: BTreeSet<[[i32; 3]; 3]> = (cell.operations.iter())
            .map(|own| own.exact.rotation())
            .collect();
        // Fixed by every rotation R: the columns of the sum of all R are such directions.
        let sum = |i: usize, j: usize| rotations.iter().map(|r| f64::from(r[i][j])).sum::<f64>();
        let kept = (0..3).map(|j| std::array::from_fn(|i| sum(i, j) / rotations.len() as f64));
        let polar = echelon(kept.collect());
        let steps = |axis: usize| {
            let free = polar.iter().any(|(own, _)| *own == axis);
            0..if free { 1 } else { GRID }
        };
        let mut origins: Vec<Vector> = Vec::new();
        for i in steps(0) {
            for j in steps(1) {
                for k in steps(2) {
                    origins.push([i, j, k].map(|n| n as f64 / GRID as f64));
                }
            }
        }
        let mut done: BTreeSet<[[i32; 3]; 3]> = BTreeSet::new();
        let mut changes = Vec::new();
        for turn in metric(&cell.basis) {
            let after = |r: &[[i32; 3]; 3]| {
                turn.map(|row| std::array::from_fn(|k| (0..3).map(|j| row[j] * r[j][k]).sum()))
            };
            if done.contains(&turn) || !unseen(phase, &turn, observed)? {
                continue;
            }
            // Followed by an operation of the group it is the same change.
            done.extend(rotations.iter().map(after));
            let turn = turn.map(|row| row.map(f64::from));
            let back = inverse(&turn);
            // The operation (R, t) becomes (WRW⁻¹, p + Wt − WRW⁻¹p), which has to be in the group.
            let moved: Vec<(Matrix, Vector, Vec<Vector>)> = (cell.operations.iter())
                .map(|own| {
                    let rotation = product(&product(&turn, &own.rotation), &back);
                    let same = cell.operations.iter().filter(|other| {
                        let pairs = other.rotation.as_flattened().iter();
                        pairs
                            .zip(rotation.as_flattened())
                            .all(|(a, b)| (a - b).abs() < 1.0e-6)
                    });
                    let targets = same.map(|other| other.translation).collect();
                    (rotation, times(&turn, own.translation), targets)
                })
                .collect();
            let fits = |origin: Vector| {
                moved.iter().all(|(rotation, translation, targets)| {
                    let new = minus(plus(origin, *translation), times(rotation, origin));
                    let same = |target: &Vector| minus(new, *target).into_iter().all(whole);
                    targets.iter().any(same)
                })
            };
            changes.extend(
                (origins.iter())
                    .filter(|origin| fits(**origin))
                    .map(|origin| (turn, *origin)),
            );
        }
        Ok(Self {
            changes,
            polar: polar.into_iter().map(|(_, direction)| direction).collect(),
            kinds,
        })
    }

    pub fn difference(&self, cell: &Cell, a: &[Vector], b: &[Vector], within: f64) -> Option<f64> {
        let mut best: Option<f64> = None;
        for (turn, origin) in &self.changes {
            let changed: Vec<Vector> = (a.iter())
                .map(|xyz| plus(times(turn, *xyz), *origin))
                .collect();
            for shift in self.shifts(cell, &changed, b) {
                let mut shift = shift;
                let limit = best.unwrap_or(within);
                // The first pair fixes the shift with its own error: better the mean of all.
                for pass in 0..2 {
                    let moved: Vec<Vector> = changed.iter().map(|xyz| plus(*xyz, shift)).collect();
                    let slack = if pass == 0 && !self.polar.is_empty() {
                        2.0 * within
                    } else {
                        limit
                    };
                    let Some(pairs) = self.pairs(cell, &moved, b, slack) else {
                        break;
                    };
                    let worst = pairs.iter().map(|pair| pair.0).fold(0.0, f64::max);
                    if worst <= best.unwrap_or(within) {
                        best = Some(worst);
                    }
                    if self.polar.is_empty() {
                        break;
                    }
                    let mean = (pairs.iter())
                        .fold([0.0; 3], |sum, pair| plus(sum, pair.1))
                        .map(|v| v / pairs.len() as f64);
                    shift = plus(shift, self.along(cell, mean));
                }
            }
        }
        best
    }

    /// The part of a vector along the free directions.
    fn along(&self, cell: &Cell, v: Vector) -> Vector {
        let mut left = times(&cell.basis, v);
        let mut axes: Vec<Vector> = Vec::new();
        for direction in &self.polar {
            let mut axis = times(&cell.basis, *direction);
            for own in &axes {
                let part: f64 = (0..3).map(|i| axis[i] * own[i]).sum();
                axis = minus(axis, own.map(|v| part * v));
            }
            let size = length(axis);
            axes.push(axis.map(|v| v / size));
        }
        let all = left;
        for own in &axes {
            let part: f64 = (0..3).map(|i| left[i] * own[i]).sum();
            left = minus(left, own.map(|v| part * v));
        }
        times(&cell.inverse, minus(all, left))
    }

    /// The free shifts to try: those that bring the first atom of the rarest kind onto an image of
    /// one of its kind.
    fn shifts(&self, cell: &Cell, a: &[Vector], b: &[Vector]) -> Vec<Vector> {
        if self.polar.is_empty() {
            return vec![[0.0; 3]];
        }
        let count = |kind: usize| self.kinds.iter().filter(|own| **own == kind).count();
        let Some(first) = (0..a.len()).min_by_key(|&i| count(self.kinds[i])) else {
            return Vec::new();
        };
        let mut shifts = Vec::new();
        for (j, to) in b.iter().enumerate() {
            if self.kinds[j] == self.kinds[first] {
                for operation in &cell.operations {
                    let off = minus(operation.apply(*to), a[first]);
                    shifts.push(self.along(cell, off.map(|v| v - v.round())));
                }
            }
        }
        shifts
    }

    /// Each atom of `a` with one of `b`, none farther than `within`: how far, and the way to it.
    /// Of all such pairings the one whose farthest pair is nearest.
    fn pairs(
        &self,
        cell: &Cell,
        a: &[Vector],
        b: &[Vector],
        within: f64,
    ) -> Option<Vec<(f64, Vector)>> {
        let mut near = Vec::with_capacity(a.len());
        for (i, from) in a.iter().enumerate() {
            let others = (0..b.len()).filter(|&j| self.kinds[i] == self.kinds[j]);
            let row: Vec<(usize, f64, Vector)> = others
                .map(|j| {
                    let way = cell.nearest(*from, b[j]);
                    let place = plus(
                        cell.operations[way.operation].apply(b[j]),
                        way.cells.map(f64::from),
                    );
                    (j, way.distance, minus(place, *from))
                })
                .filter(|(_, distance, _)| *distance <= within)
                .collect();
            if row.is_empty() {
                return None;
            }
            near.push(row);
        }
        let mut limits: Vec<f64> = near.iter().flatten().map(|own| own.1).collect();
        limits.sort_by(f64::total_cmp);
        let mut chosen = matching(&near, b.len(), *limits.last()?)?;
        let (mut low, mut high) = (0, limits.len() - 1);
        while low < high {
            let middle = (low + high) / 2;
            match matching(&near, b.len(), limits[middle]) {
                Some(found) => (chosen, high) = (found, middle),
                None => low = middle + 1,
            }
        }
        Some(
            (chosen.into_iter().zip(&near))
                .map(|(k, row)| (row[k].1, row[k].2))
                .collect(),
        )
    }
}

/// For each row the entry it takes, no two taking the same column.
fn matching(near: &[Vec<(usize, f64, Vector)>], count: usize, limit: f64) -> Option<Vec<usize>> {
    fn take(
        near: &[Vec<(usize, f64, Vector)>],
        limit: f64,
        row: usize,
        seen: &mut [bool],
        owner: &mut [Option<(usize, usize)>],
    ) -> bool {
        for (k, (column, distance, _)) in near[row].iter().enumerate() {
            if *distance > limit || std::mem::replace(&mut seen[*column], true) {
                continue;
            }
            let free = match owner[*column] {
                Some((other, _)) => take(near, limit, other, seen, owner),
                None => true,
            };
            if free {
                owner[*column] = Some((row, k));
                return true;
            }
        }
        false
    }
    let mut owner = vec![None; count];
    for row in 0..near.len() {
        if !take(near, limit, row, &mut vec![false; count], &mut owner) {
            return None;
        }
    }
    let mut chosen = vec![0; near.len()];
    for (row, k) in owner.into_iter().flatten() {
        chosen[row] = k;
    }
    Some(chosen)
}
