//! Maximal subgroups of a space group, computed from its operations.
//!
//! By Hermann's theorem a maximal subgroup keeps all translations or all rotations. The first are
//! the maximal subgroups of the point group. Of the second the translations are a sublattice whose
//! quotient has no smaller part that the rotations keep, so that the index is a power of a prime p
//! and all sums can be done modulo p.

use std::collections::BTreeSet;

use phasesmith_crystallography::{Rational, SpaceGroup, SymmetryOperation};

use crate::crystal::affine::{Affine, kind, within};
use crate::crystal::lattice::{
    Matrix, Rotation, Vector, any_metric, determinant, inverse, laue, primitive, product, real,
    times,
};
use crate::crystal::settings::{Known, identify};
use crate::crystal::{CrystalError, geometry::refused, refuse};

/// Larger ones differ only in how many cells of a series they take.
pub const LARGEST_INDEX: usize = 27;

type Whole = [i64; 3];
type Row = Vec<i64>;

pub struct Found {
    pub index: usize,
    pub keeps_translations: bool,
    /// How many subgroups of the class there are.
    pub conjugates: usize,
    pub known: Known,
    /// One operation from each left coset, in coordinates of the group; the first is x,y,z.
    pub cosets: Vec<Affine>,
}

struct Primitive {
    /// Columns: the primitive vectors in the cell of the group.
    basis: Matrix,
    /// One for each rotation, with a translation in fractions of the primitive cell; the first is
    /// the identity.
    operations: Vec<(Rotation, Vector)>,
    /// Which operation has the rotation of the product.
    product: Vec<Vec<usize>>,
    /// Rotations from which all others come.
    generators: Vec<usize>,
}

fn composed(a: &Rotation, b: &Rotation) -> Rotation {
    a.map(|row| std::array::from_fn(|k| (0..3).map(|j| row[j] * b[j][k]).sum()))
}

fn turned(r: &Rotation, v: Whole) -> Whole {
    r.map(|row| (0..3).map(|k| i64::from(row[k]) * v[k]).sum())
}

impl Primitive {
    fn new(group: &SpaceGroup) -> Self {
        let basis = primitive(group, &any_metric(&laue(group)));
        let to = inverse(&basis);
        let mut operations: Vec<(Rotation, Vector)> = Vec::new();
        for own in group.operations() {
            let own = Affine::of(own);
            let turned = product(&to, &product(&own.linear, &basis));
            let rotation = turned.map(|row| row.map(|v| v.round() as i32));
            if operations.iter().all(|had| had.0 != rotation) {
                operations.push((rotation, times(&to, own.shift)));
            }
        }
        let one = |own: &(Rotation, Vector)| kind(&own.0) != "1";
        operations.sort_by_key(one);
        operations[0].1 = [0.0; 3];
        let place = |wanted: Rotation| {
            let own = operations.iter().position(|own| own.0 == wanted);
            own.expect("the rotations of a group are a group")
        };
        let product: Vec<Vec<usize>> = (operations.iter())
            .map(|a| {
                let row = operations.iter().map(|b| place(composed(&a.0, &b.0)));
                row.collect()
            })
            .collect();
        let mut own = Self {
            basis,
            operations,
            product,
            generators: Vec::new(),
        };
        let mut reached = 1;
        for i in 1..own.operations.len() {
            let more = own.closed(reached | 1 << i);
            if reached >> i & 1 == 0 {
                own.generators.push(i);
                reached = more;
            }
        }
        own
    }

    fn all(&self) -> u64 {
        u64::MAX >> (64 - self.operations.len())
    }

    /// The smallest group with these rotations, a bit for each.
    fn closed(&self, mut own: u64) -> u64 {
        loop {
            let members = || (0..self.operations.len()).filter(move |i| own >> i & 1 == 1);
            let more = members()
                .flat_map(|i| members().map(move |j| (i, j)))
                .fold(own, |more, (i, j)| more | 1 << self.product[i][j]);
            if more == own {
                return own;
            }
            own = more;
        }
    }

    /// One of each class of conjugate maximal subgroups of the point group, and how many it has.
    fn maximal(&self) -> Vec<(u64, usize)> {
        let count = self.operations.len();
        let cyclic: BTreeSet<u64> = (0..count).map(|i| self.closed(1 | 1 << i)).collect();
        let mut every = cyclic.clone();
        let mut open: Vec<u64> = cyclic.iter().copied().collect();
        while let Some(own) = open.pop() {
            for more in &cyclic {
                let joined = self.closed(own | more);
                if every.insert(joined) {
                    open.push(joined);
                }
            }
        }
        every.remove(&self.all());
        let mut largest: Vec<u64> = (every.iter().copied())
            .filter(|own| {
                every
                    .iter()
                    .all(|other| other == own || own & other != *own)
            })
            .collect();
        largest.sort_by_key(|own| std::cmp::Reverse(own.count_ones()));
        let mut classes: Vec<(u64, BTreeSet<u64>)> = Vec::new();
        for own in largest {
            if classes.iter().any(|class| class.1.contains(&own)) {
                continue;
            }
            let conjugates = (0..count).map(|g| {
                let back = (0..count).find(|i| self.product[g][*i] == 0).unwrap_or(0);
                (0..count).filter(|i| own >> i & 1 == 1).fold(0, |all, i| {
                    all | 1 << self.product[self.product[g][i]][back]
                })
            });
            let class = conjugates.collect();
            classes.push((own, class));
        }
        let classes = classes.into_iter();
        classes.map(|(own, class)| (own, class.len())).collect()
    }

    fn in_the_cell(&self, rotation: &Matrix, shift: Vector) -> Affine {
        Affine {
            linear: product(&self.basis, &product(rotation, &inverse(&self.basis))),
            shift: times(&self.basis, shift),
        }
    }

    /// The subgroup with these operations and the sublattice with these columns, by name.
    fn named(
        &self,
        operations: &[(Rotation, Vector)],
        sublattice: &Matrix,
    ) -> Result<Known, CrystalError> {
        let to = inverse(sublattice);
        let own: Result<Vec<SymmetryOperation>, _> = (operations.iter())
            .map(|(rotation, shift)| {
                let turned = product(&to, &product(&real(rotation), sublattice));
                // Those of the tables are multiples of 1/24.
                let parts = 24 * determinant(sublattice).round() as i64;
                let [x, y, z] = times(&to, *shift)
                    .map(|v| Rational::new((v * parts as f64).round() as i64, parts));
                let turned = turned.map(|row| row.map(|v| v.round() as i32));
                SymmetryOperation::new(turned, [x?, y?, z?])
            })
            .collect();
        let group = SpaceGroup::new(own.map_err(refused)?).map_err(refused)?;
        let mut known = identify(&group)?;
        let axes = Affine {
            linear: product(&self.basis, sublattice),
            shift: [0.0; 3],
        };
        known.to = axes.after(&known.to);
        Ok(known)
    }
}

/// Of one prime.
struct Modulo(i64);

impl Modulo {
    fn of(&self, v: i64) -> i64 {
        v.rem_euclid(self.0)
    }

    fn inverse(&self, v: i64) -> i64 {
        let own = (1..self.0).find(|own| self.of(own * v) == 1);
        own.expect("a number that the prime does not divide")
    }

    fn sum(&self, a: &[i64], factor: i64, b: &[i64]) -> Row {
        a.iter()
            .zip(b)
            .map(|(a, b)| self.of(a + factor * b))
            .collect()
    }

    /// Rows that begin with a 1 where all others have a 0, and where it is.
    fn reduced(&self, rows: impl IntoIterator<Item = Row>) -> Vec<(usize, Row)> {
        let mut own: Vec<(usize, Row)> = Vec::new();
        for row in rows {
            let row = self.left(&own, row);
            let Some(lead) = row.iter().position(|v| *v != 0) else {
                continue;
            };
            let by = self.inverse(row[lead]);
            let row: Row = row.iter().map(|v| self.of(by * v)).collect();
            for (_, other) in &mut own {
                *other = self.sum(other, -other[lead], &row);
            }
            own.push((lead, row));
        }
        own
    }

    fn left(&self, reduced: &[(usize, Row)], row: Row) -> Row {
        let row: Row = row.iter().map(|v| self.of(*v)).collect();
        let take = |row: Row, (lead, own): &(usize, Row)| self.sum(&row, -row[*lead], own);
        reduced.iter().fold(row, take)
    }

    /// One of each set of vectors that differ by a factor.
    fn directions(&self) -> Vec<Whole> {
        let p = self.0;
        let all = (0..p * p * p).map(|n| [n / (p * p), n / p % p, n % p]);
        all.filter(|v| v.iter().find(|v| **v != 0) == Some(&1))
            .collect()
    }

    fn parallel(&self, a: Whole, b: Whole) -> bool {
        (0..3).all(|i| (0..3).all(|j| self.of(a[i] * b[j] - a[j] * b[i]) == 0))
    }
}

/// Translations T' between T and pT, as the kernel of a map of T onto T/T'.
struct Sublattice {
    /// Rows, one for each dimension of T/T'.
    map: Vec<Whole>,
    /// Vectors of T that the map takes to 1,0,0 and so on.
    sections: Vec<Whole>,
    /// Columns.
    basis: Matrix,
}

fn dot(a: Whole, b: Whole) -> i64 {
    (0..3).map(|i| a[i] * b[i]).sum()
}

impl Sublattice {
    /// Every one that all rotations keep and that is in no larger one.
    fn all(p: &Modulo, rotations: &[Rotation]) -> Vec<Self> {
        let directions = p.directions();
        let across = |n: Whole, r: &Rotation| -> Whole {
            std::array::from_fn(|k| (0..3).map(|i| n[i] * i64::from(r[i][k])).sum())
        };
        let normals = directions.iter().copied();
        let planes: Vec<Whole> = normals
            .filter(|n| rotations.iter().all(|r| p.parallel(*n, across(*n, r))))
            .collect();
        let lines: Vec<Whole> = (directions.iter().copied())
            .filter(|v| rotations.iter().all(|r| p.parallel(*v, turned(r, *v))))
            .filter(|v| planes.iter().all(|n| p.of(dot(*n, *v)) != 0))
            .collect();
        let mut maps: Vec<Vec<Whole>> = planes.iter().map(|n| vec![*n]).collect();
        for line in &lines {
            let normals = directions.iter().filter(|n| p.of(dot(**n, *line)) == 0);
            let rows = p.reduced(normals.map(|n| n.to_vec()));
            maps.push(
                rows.iter()
                    .map(|(_, row)| [row[0], row[1], row[2]])
                    .collect(),
            );
        }
        if planes.is_empty() && lines.is_empty() {
            maps.push(vec![[1, 0, 0], [0, 1, 0], [0, 0, 1]]);
        }
        maps.into_iter().map(|map| Self::new(p, map)).collect()
    }

    fn new(p: &Modulo, map: Vec<Whole>) -> Self {
        let rows = p.reduced(map.iter().map(|row| row.to_vec()));
        let mut rows: Vec<(usize, Whole)> = (rows.into_iter())
            .map(|(lead, row)| (lead, [row[0], row[1], row[2]]))
            .collect();
        rows.sort_unstable();
        let unit = |i: usize| -> Whole { std::array::from_fn(|k| i64::from(i == k)) };
        // Each axis without a leading 1 is made to vanish by those that have one.
        let columns: [Whole; 3] = std::array::from_fn(|k| {
            let Some(_) = rows.iter().find(|own| own.0 == k) else {
                let mut own = unit(k);
                for (lead, row) in &rows {
                    let back = p.of(-row[k]);
                    own[*lead] = if 2 * back > p.0 { back - p.0 } else { back };
                }
                return own;
            };
            unit(k).map(|v| v * p.0)
        });
        Self {
            sections: rows.iter().map(|own| unit(own.0)).collect(),
            map: rows.into_iter().map(|own| own.1).collect(),
            basis: std::array::from_fn(|i| std::array::from_fn(|j| columns[j][i] as f64)),
        }
    }

    fn of(&self, p: &Modulo, v: Whole) -> Row {
        self.map.iter().map(|row| p.of(dot(*row, v))).collect()
    }

    fn vector(&self, of: &[i64]) -> Whole {
        std::array::from_fn(|i| {
            let parts = self.sections.iter().zip(of);
            parts.map(|(own, n)| own[i] * n).sum()
        })
    }
}

/// Every way to choose for each rotation R of the group a translation s(R) of T/T' to be added to
/// that of its operation, so that the operations with T' are a group; of those that are moved into
/// each other by a translation of T one. With the number of the others.
fn complements(own: &Primitive, p: &Modulo, sub: &Sublattice) -> (Vec<Vec<Row>>, usize) {
    let size = sub.map.len();
    let count = own.operations.len();
    let unknowns = size * own.generators.len();
    // The translation of a product less that of the operation with its rotation is in T.
    let excess = |i: usize, j: usize| -> Row {
        let (rotation, first) = &own.operations[i];
        let turned = times(&real(rotation), own.operations[j].1);
        let of = own.operations[own.product[i][j]].1;
        let v: Whole = std::array::from_fn(|k| (first[k] + turned[k] - of[k]).round() as i64);
        sub.of(p, v)
    };
    let acting = |i: usize| -> Vec<Row> {
        let images = sub
            .sections
            .iter()
            .map(|v| turned(&own.operations[i].0, *v));
        let columns: Vec<Row> = images.map(|v| sub.of(p, v)).collect();
        let row = |a: usize| columns.iter().map(|own| own[a]).collect();
        (0..size).map(row).collect()
    };
    // s(R_i R_j) = c(i, j) + s(R_i) + R_i s(R_j), each element a sum of the unknowns and a number.
    let combined = |i: usize, j: usize, first: &[Row], second: &[Row]| -> Vec<Row> {
        let turn = acting(i);
        let more = excess(i, j);
        let rows = (0..size).map(|a| {
            let start = first[a].clone();
            let mut row = (0..size).fold(start, |row, b| p.sum(&row, turn[a][b], &second[b]));
            row[unknowns] = p.of(row[unknowns] + more[a]);
            row
        });
        rows.collect()
    };
    let mut sums: Vec<Option<Vec<Row>>> = vec![None; count];
    sums[0] = Some(vec![vec![0; unknowns + 1]; size]);
    for (g, i) in own.generators.iter().enumerate() {
        let unit = |a: usize| {
            let mut row = vec![0; unknowns + 1];
            row[g * size + a] = 1;
            row
        };
        sums[*i] = Some((0..size).map(unit).collect());
    }
    let mut open: Vec<usize> = own.generators.clone();
    while let Some(i) = open.pop() {
        for j in &own.generators {
            let k = own.product[i][*j];
            if sums[k].is_none()
                && let (Some(first), Some(second)) = (&sums[i], &sums[*j])
            {
                sums[k] = Some(combined(i, *j, first, second));
                open.push(k);
            }
        }
    }
    let sums: Vec<Vec<Row>> = sums.into_iter().flatten().collect();
    let mut conditions = Vec::new();
    for i in 0..count {
        for j in &own.generators {
            let made = combined(i, *j, &sums[i], &sums[*j]);
            let of = &sums[own.product[i][*j]];
            conditions.extend((made.iter().zip(of)).map(|(a, b)| p.sum(a, -1, b)));
        }
    }
    let conditions = p.reduced(conditions);
    if conditions.iter().any(|own| own.0 == unknowns) {
        return (Vec::new(), 0);
    }
    // One solution, and those of the conditions without their numbers.
    let mut one = vec![0; unknowns];
    for (lead, row) in &conditions {
        one[*lead] = p.of(-row[unknowns]);
    }
    let free = (0..unknowns).filter(|k| conditions.iter().all(|own| own.0 != *k));
    let free = free.map(|k| {
        let mut own = vec![0; unknowns];
        own[k] = 1;
        for (lead, row) in &conditions {
            own[*lead] = p.of(-row[k]);
        }
        own
    });
    let moved = (0..size).map(|a| {
        let of_generator = |i: &usize| {
            let turn = acting(*i);
            (0..size).map(move |b| i64::from(a == b) - turn[b][a])
        };
        own.generators.iter().flat_map(of_generator).collect()
    });
    let mut had = p.reduced(moved);
    let conjugates = p.0.pow(had.len() as u32) as usize;
    let mut ways = vec![one];
    for own in free {
        let left = p.left(&had, own);
        if left.iter().all(|v| *v == 0) {
            continue;
        }
        let more = |way: &Row| (0..p.0).map(|n| p.sum(way, n, &left)).collect::<Vec<_>>();
        ways = ways.iter().flat_map(more).collect();
        let rows: Vec<Row> = had.into_iter().map(|own| own.1).chain([left]).collect();
        had = p.reduced(rows);
    }
    let chosen = |way: &Row| -> Vec<Row> {
        let value = |row: &Row| {
            let parts = row.iter().zip(way);
            p.of(parts.map(|(a, b)| a * b).sum::<i64>() + row[unknowns])
        };
        let of = |own: &Vec<Row>| own.iter().map(value).collect();
        sums.iter().map(of).collect()
    };
    (ways.iter().map(chosen).collect(), conjugates)
}

/// All maximal subgroups up to the index, one of each class of conjugates.
pub fn maximal(group: &SpaceGroup, most: usize) -> Result<Vec<Found>, CrystalError> {
    if !(2..=LARGEST_INDEX).contains(&most) {
        return refuse(format!(
            "the index of the subgroups is from 2 to {LARGEST_INDEX}, not {most}"
        ));
    }
    const ONE: Matrix = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    let own = Primitive::new(group);
    let count = own.operations.len();
    let mut found = Vec::new();
    for (members, conjugates) in own.maximal() {
        let index = count / members.count_ones() as usize;
        if index > most {
            continue;
        }
        let kept: Vec<usize> = (0..count).filter(|i| members >> i & 1 == 1).collect();
        let operations: Vec<_> = kept.iter().map(|i| own.operations[*i]).collect();
        let mut reached = 0_u64;
        let mut cosets = Vec::new();
        // An inversion or a rotation of low order speaks best for its coset.
        let mut order: Vec<usize> = (0..count).collect();
        let places = ["1", "-1", "2", "m", "3", "4", "6", "-3", "-4", "-6"];
        order.sort_by_key(|i| {
            places
                .iter()
                .position(|k| *k == kind(&own.operations[*i].0))
        });
        for i in order {
            if reached >> i & 1 == 0 {
                reached |= (kept.iter()).fold(0, |all, j| all | 1 << own.product[i][*j]);
                let (rotation, shift) = own.operations[i];
                let mut one = own.in_the_cell(&real(&rotation), shift);
                one.shift = one.shift.map(within);
                cosets.push(one);
            }
        }
        found.push(Found {
            index,
            keeps_translations: true,
            conjugates,
            known: own.named(&operations, &ONE)?,
            cosets,
        });
    }
    let rotations: Vec<Rotation> = own.operations.iter().map(|own| own.0).collect();
    let prime = |n: &usize| (2..*n).all(|d| !n.is_multiple_of(d));
    for p in (2..=most).filter(prime) {
        let p = Modulo(p as i64);
        for sub in Sublattice::all(&p, &rotations) {
            let index = (p.0 as usize).pow(sub.map.len() as u32);
            if index > most {
                continue;
            }
            let (ways, conjugates) = complements(&own, &p, &sub);
            for way in ways {
                let operations: Vec<_> = (own.operations.iter().zip(&way))
                    .map(|((rotation, shift), more)| {
                        let more = sub.vector(more);
                        (
                            *rotation,
                            std::array::from_fn(|k| shift[k] + more[k] as f64),
                        )
                    })
                    .collect();
                let cosets = (0..index as i64).map(|n| {
                    let digits: Row = (0..sub.map.len())
                        .map(|k| n / p.0.pow(k as u32) % p.0)
                        .collect();
                    own.in_the_cell(&ONE, sub.vector(&digits).map(|v| v as f64))
                });
                found.push(Found {
                    index,
                    keeps_translations: false,
                    conjugates,
                    known: own.named(&operations, &sub.basis)?,
                    cosets: cosets.collect(),
                });
            }
        }
    }
    found.sort_by_key(|own| {
        let number = std::cmp::Reverse(own.known.info.number);
        (!own.keeps_translations, own.index, number)
    });
    Ok(found)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::crystal::affine::whole;
    use phasesmith_io::space_group_by_number;

    /// Whether the operation, with some whole steps of the cell, is one of the subgroup's.
    fn holds(known: &Known, own: &Affine) -> bool {
        let inside = known.to.inverse().after(own).after(&known.to);
        let all = known.info.space_group.operations().iter().map(Affine::of);
        let mut all = all.filter(|other| {
            let pairs = other
                .linear
                .iter()
                .flatten()
                .zip(inside.linear.iter().flatten());
            pairs.into_iter().all(|(a, b)| (a - b).abs() < 1.0e-5)
        });
        all.any(|other| (0..3).all(|i| whole(other.shift[i] - inside.shift[i])))
    }

    type Entry = (usize, i32, usize);

    fn of(number: i32, most: usize) -> (Vec<Entry>, Vec<Entry>) {
        let group = space_group_by_number(number).unwrap().space_group;
        let all = maximal(&group, most).unwrap();
        let entry = |own: &Found| (own.index, own.known.info.number, own.conjugates);
        let sorted = |keeps: bool| {
            let own = all.iter().filter(|own| own.keeps_translations == keeps);
            let mut own: Vec<Entry> = own.map(entry).collect();
            own.sort_unstable();
            own
        };
        (sorted(true), sorted(false))
    }

    /// Index, number and count of conjugates from International Tables A1.
    #[test]
    fn maximal_subgroups_are_those_of_the_international_tables() {
        // P m -3 m: P 4/m m m, R -3 m and the four of index 2; then F m -3 m and F m -3 c with
        // two origins each and I m -3 m, all with doubled axes.
        let (same, other) = of(221, 4);
        assert_eq!(
            same,
            [
                (2, 200, 1),
                (2, 207, 1),
                (2, 215, 1),
                (3, 123, 3),
                (4, 166, 4)
            ]
        );
        assert_eq!(
            other,
            [(2, 225, 1), (2, 225, 1), (2, 226, 1), (2, 226, 1)]
                .into_iter()
                .chain([(4, 229, 4), (4, 229, 4)])
                .collect::<Vec<_>>()
        );
        // P n m a: seven without a change of the cell; no doubled cell, only tripled ones.
        let (same, other) = of(62, 3);
        let numbers: Vec<i32> = same.iter().map(|own| own.1).collect();
        assert_eq!(numbers, [11, 14, 14, 19, 26, 31, 33]);
        assert_eq!(other, [(3, 62, 3), (3, 62, 3), (3, 62, 3)]);
        // P -1: one for each of the seven doubled cells and each of two origins.
        let (same, other) = of(2, 2);
        assert_eq!(same, [(2, 1, 1)]);
        assert_eq!(other, [(2, 2, 1); 14]);
        assert_eq!(of(1, 3).1.len(), 7 + 13);
        // F m -3 m without its centring.
        let (_, other) = of(225, 4);
        assert_eq!(other, [(4, 221, 4), (4, 224, 4)]);
    }

    /// Whatever the tables say: closed, of the index it claims, and none within another.
    #[test]
    fn subgroups_have_their_index_and_cosets_make_up_the_group() {
        for number in [
            2, 14, 15, 43, 62, 88, 96, 122, 148, 152, 166, 194, 205, 214, 227,
        ] {
            let group = space_group_by_number(number).unwrap().space_group;
            let all: Vec<Affine> = group.operations().iter().map(Affine::of).collect();
            let found = maximal(&group, 5).unwrap();
            assert!(!found.is_empty());
            for own in &found {
                let which = format!("{number} > {} [{}]", own.known.symbol(), own.index);
                assert_eq!(own.cosets.len(), own.index, "{which}");
                let back = own.known.to.inverse();
                for operation in own.known.info.space_group.operations() {
                    let in_group = own.known.to.after(&Affine::of(operation)).after(&back);
                    let known = all.iter().any(|had| had.same_place(&in_group));
                    assert!(known, "{which}: {}", in_group.text());
                }
                for (i, a) in own.cosets.iter().enumerate() {
                    for b in &own.cosets[..i] {
                        assert!(!holds(&own.known, &a.inverse().after(b)), "{which}");
                    }
                }
            }
        }
    }

    #[test]
    fn a_large_index_is_reached_and_a_larger_one_refused() {
        // The isomorphic subgroup of P m -3 m with tripled axes.
        let own = of(221, 27).1;
        assert!(own.contains(&(27, 221, 27)));
        let group = space_group_by_number(221).unwrap().space_group;
        assert!(maximal(&group, 28).is_err() && maximal(&group, 1).is_err());
    }
}
