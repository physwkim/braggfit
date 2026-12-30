use crate::magnetic::cell::dot;
use crate::magnetic::operation::{Rotation, TOLERANCE, exact, is_whole, rotate};
use crate::magnetic::{Error, Operation, Star};
use num_complex::Complex64;
use std::collections::HashSet;
use std::f64::consts::TAU;

/// An irreducible representation of the little group in which a lattice translation t is
/// `exp(2πi k·t)`. The matrices are unitary.
#[derive(Clone, Debug, PartialEq)]
pub struct Representation {
    pub dimension: usize,
    /// For each operation of [`Star::little_group`], row by row.
    pub matrices: Vec<Vec<Complex64>>,
}

impl Representation {
    /// The trace for each operation of the little group.
    pub fn characters(&self) -> Vec<Complex64> {
        self.matrices
            .iter()
            .map(|m| m.iter().step_by(self.dimension + 1).sum())
            .collect()
    }
}

impl Star {
    /// All of them, by dimension and then by their characters. The order is that of this
    /// program: tables number them in several ways, so compare characters.
    pub fn representations(&self) -> Vec<Representation> {
        let products = Products::new(self);
        let mut group = vec![0];
        let mut found = vec![vec![Square::one(1)]];
        for step in products.chain() {
            found = products.extend(&group, &found, step);
            group = products.enlarge(&group, step);
        }
        let mut order = vec![0; group.len()];
        for (place, &element) in group.iter().enumerate() {
            order[element] = place;
        }
        let mut all: Vec<Representation> = found
            .into_iter()
            .map(|matrices| Representation {
                dimension: matrices[0].size,
                matrices: order.iter().map(|&p| matrices[p].entries.clone()).collect(),
            })
            .collect();
        all.sort_by_cached_key(|r| {
            let whole = |x: f64| -(1.0e6 * x).round() as i64;
            let characters = r.characters();
            let keys: Vec<_> = characters
                .iter()
                .map(|c| (whole(c.re), whole(c.im)))
                .collect();
            (r.dimension, keys)
        });
        all
    }

    /// Those of a table, with a matrix for each of `operations`, which are the little group but
    /// for lattice translations and in any order. A table that gives a translation t
    /// `exp(−2πi k·t)` has the complex conjugates of these.
    pub fn given(
        &self,
        operations: &[Operation],
        representations: &[Representation],
    ) -> Result<Vec<Representation>, Error> {
        let sources = self
            .little_group
            .iter()
            .map(|own| self.source(own, operations));
        let sources: Vec<(usize, Complex64)> = sources.collect::<Result<_, _>>()?;
        let [found, expected] = [operations.len(), self.little_group.len()];
        if found != expected {
            return Err(Error::LittleGroup { found, expected });
        }
        let products = Products::new(self);
        let taken = representations.iter().enumerate();
        let taken = taken.map(|(number, given)| {
            let size = given.dimension;
            let wrong = |what| Error::Given { number, what };
            let is_whole = given.matrices.len() == operations.len()
                && given.matrices.iter().all(|m| m.len() == size * size);
            if size == 0 || !is_whole {
                return Err(wrong("has not one square matrix for each operation"));
            }
            let own = sources.iter().map(|&(source, phase)| Square {
                size,
                entries: (given.matrices[source].iter()).map(|e| phase * e).collect(),
            });
            let own: Vec<Square> = own.collect();
            products.check(&own).map_err(wrong)?;
            Ok(Representation {
                dimension: size,
                matrices: own.into_iter().map(|m| m.entries).collect(),
            })
        });
        taken.collect()
    }

    /// Which of `operations` is `own` but for a lattice translation, and the phase of that.
    fn source(
        &self,
        own: &Operation,
        operations: &[Operation],
    ) -> Result<(usize, Complex64), Error> {
        let k = exact(self.arms[0].k);
        let one = self.little[0].rotation;
        let centring = self.little.iter().filter(|member| member.rotation == one);
        let found = operations.iter().enumerate().find_map(|(place, given)| {
            let shift: [f64; 3] =
                std::array::from_fn(|a| own.translation[a] - given.translation[a]);
            let is_same = given.rotation == own.rotation
                && !given.reverses_time
                && (centring.clone())
                    .any(|t| (0..3).all(|a| is_whole(shift[a] - t.translation[a])));
            is_same.then(|| (place, Complex64::cis(TAU * dot(k, shift))))
        });
        found.ok_or(Error::Missing {
            rotation: own.rotation,
            translation: own.translation,
        })
    }
}

/// The multiplication table of the little group modulo the lattice. Operation a after b is a
/// lattice translation after operation `table[a][b]`, and that translation is `phases[a][b]`.
/// On the zone boundary of a group with screw axes or glide planes the phases are not all one,
/// so what follows never leaves them out.
struct Products {
    table: Vec<Vec<usize>>,
    phases: Vec<Vec<Complex64>>,
}

/// Adds to a group an element that keeps it, whose power `prime` is the first in the group.
#[derive(Clone, Copy)]
struct Step {
    element: usize,
    prime: usize,
}

impl Products {
    fn new(star: &Star) -> Self {
        let k = exact(star.arms[0].k);
        let operations = &star.little_group;
        let entry = |a: usize, b: usize| {
            let [first, second] = [&operations[b], &operations[a]];
            let rotation: Rotation = std::array::from_fn(|i| {
                std::array::from_fn(|j| {
                    (0..3)
                        .map(|m| second.rotation[i][m] * first.rotation[m][j])
                        .sum()
                })
            });
            let product = operations
                .iter()
                .position(|o| o.rotation == rotation)
                .expect("the little group is closed");
            let moved = rotate(&second.rotation, first.translation);
            let shift = std::array::from_fn(|i| {
                moved[i] + second.translation[i] - operations[product].translation[i]
            });
            (product, Complex64::cis(TAU * dot(k, shift)))
        };
        let n = operations.len();
        let entries: Vec<Vec<_>> = (0..n)
            .map(|a| (0..n).map(|b| entry(a, b)).collect())
            .collect();
        let part = |row: &Vec<(usize, Complex64)>| row.iter().copied().unzip();
        let (table, phases) = entries.iter().map(part).unzip();
        Self { table, phases }
    }

    /// That these are an irreducible representation by unitary matrices.
    fn check(&self, matrices: &[Square]) -> Result<(), &'static str> {
        let is_close = |a: &Square, b: &Square| {
            let mut pairs = a.entries.iter().zip(&b.entries);
            pairs.all(|(a, b)| (a - b).norm() < matrices[0].size as f64 * TOLERANCE)
        };
        let one = Square::one(matrices[0].size);
        if !matrices
            .iter()
            .all(|m| is_close(&m.times(&m.adjoint()), &one))
        {
            return Err("has a matrix that is not unitary to four decimals");
        }
        for (a, first) in matrices.iter().enumerate() {
            for (b, second) in matrices.iter().enumerate() {
                let product = matrices[self.table[a][b]].scaled(self.phases[a][b]);
                if !is_close(&first.times(second), &product) {
                    return Err(
                        "has matrices that do not multiply as the operations do, with \
                                exp(2πi k·t) for a lattice translation t",
                    );
                }
            }
        }
        let squares: f64 = matrices.iter().map(|m| m.trace().norm_sqr()).sum();
        match squares < 1.5 * matrices.len() as f64 {
            true => Ok(()),
            false => Err("is reducible"),
        }
    }

    /// From the identity to the whole group. Every crystallographic point group has such a chain,
    /// but not every partial one can be continued: D4 in O cannot.
    fn chain(&self) -> Vec<Step> {
        let mut steps = Vec::new();
        let found = self.search(&[0], &mut steps, &mut HashSet::new());
        assert!(found, "a crystallographic point group is solvable");
        steps
    }

    fn search(&self, group: &[usize], steps: &mut Vec<Step>, seen: &mut HashSet<u64>) -> bool {
        if group.len() == self.table.len() {
            return true;
        }
        for element in (0..self.table.len()).filter(|e| !group.contains(e)) {
            let keeps = group
                .iter()
                .all(|&h| group.contains(&self.conjugate(element, h).0));
            let square = self.table[element][element];
            let prime = if group.contains(&square) {
                2
            } else if group.contains(&self.table[element][square]) {
                3
            } else {
                continue;
            };
            let step = Step { element, prime };
            if !keeps {
                continue;
            }
            let larger = self.enlarge(group, step);
            if !seen.insert(larger.iter().fold(0, |mask, e| mask | 1 << e)) {
                continue;
            }
            steps.push(step);
            if self.search(&larger, steps, seen) {
                return true;
            }
            steps.pop();
        }
        false
    }

    /// The group, then its products q·h, and q²·h for a prime of three.
    fn enlarge(&self, group: &[usize], step: Step) -> Vec<usize> {
        let mut larger = Vec::new();
        for (power, _) in self.powers(step) {
            larger.extend(group.iter().map(|&h| self.table[power][h]));
        }
        larger
    }

    /// q⁻¹·h·q as an element, with its phase.
    fn conjugate(&self, q: usize, h: usize) -> (usize, Complex64) {
        let product = self.table[h][q];
        let element = self.table[q]
            .iter()
            .position(|&p| p == product)
            .expect("a row of a group table holds every element");
        let phase = self.phases[h][q] / self.phases[q][element];
        (element, phase)
    }

    /// The elements qⁱ below the prime, with the phase by which the power of the operation is
    /// ahead of the element.
    fn powers(&self, step: Step) -> Vec<(usize, Complex64)> {
        let mut powers = vec![(0, Complex64::ONE)];
        for _ in 1..step.prime {
            powers.push(self.next_power(step.element, powers[powers.len() - 1]));
        }
        powers
    }

    fn next_power(&self, q: usize, (power, phase): (usize, Complex64)) -> (usize, Complex64) {
        (self.table[q][power], phase * self.phases[q][power])
    }

    /// The irreducible representations of the enlarged group from those of `group`, with the
    /// matrices in the order of the elements in each.
    fn extend(&self, group: &[usize], known: &[Vec<Square>], step: Step) -> Vec<Vec<Square>> {
        let q = step.element;
        let powers = self.powers(step);
        let (last, last_phase) = self.next_power(q, powers[step.prime - 1]);
        let place = |element: usize| {
            group
                .iter()
                .position(|&h| h == element)
                .expect("the element keeps the group")
        };
        let conjugate = |matrices: &[Square]| -> Vec<Square> {
            group
                .iter()
                .map(|&h| {
                    let (element, phase) = self.conjugate(q, h);
                    matrices[place(element)].scaled(phase)
                })
                .collect()
        };
        // From the matrices of h and the powers of that of q.
        let complete = |of_group: &[Square], of_powers: &[Square]| -> Vec<Square> {
            let mut all = Vec::new();
            for (&(power, phase), square) in powers.iter().zip(of_powers) {
                all.extend(group.iter().zip(of_group).map(|(&h, matrix)| {
                    let ahead = phase * self.phases[power][h];
                    square.times(matrix).scaled(ahead.inv())
                }));
            }
            all
        };

        let mut found = Vec::new();
        let mut used = vec![false; known.len()];
        for (number, matrices) in known.iter().enumerate() {
            if used[number] {
                continue;
            }
            let turned = conjugate(matrices);
            let power_of_q = matrices[place(last)].scaled(last_phase);
            if is_equivalent(matrices, &turned) {
                let mut own = intertwiner(matrices, &turned);
                let ratio = own.power(step.prime).ratio(&power_of_q);
                own = own.scaled(ratio.powf(1.0 / step.prime as f64).inv());
                for m in 0..step.prime {
                    let root = Complex64::cis(TAU * m as f64 / step.prime as f64);
                    let of_q = own.scaled(root);
                    let of_powers: Vec<Square> = (0..step.prime).map(|i| of_q.power(i)).collect();
                    found.push(complete(matrices, &of_powers));
                }
            } else {
                let mut conjugates = vec![matrices.clone(), turned];
                while conjugates.len() < step.prime {
                    conjugates.push(conjugate(&conjugates[conjugates.len() - 1]));
                }
                for (other, used) in known.iter().zip(&mut used) {
                    *used |= conjugates.iter().any(|c| is_equivalent(other, c));
                }
                let of_group: Vec<Square> = (0..group.len())
                    .map(|h| {
                        let blocks: Vec<_> = conjugates.iter().map(|c| &c[h]).collect();
                        Square::diagonal(&blocks)
                    })
                    .collect();
                let of_q = Square::cycle(step.prime, &power_of_q);
                let of_powers: Vec<Square> = (0..step.prime).map(|i| of_q.power(i)).collect();
                found.push(complete(&of_group, &of_powers));
            }
        }
        found
    }
}

fn is_equivalent(a: &[Square], b: &[Square]) -> bool {
    let product: Complex64 = a
        .iter()
        .zip(b)
        .map(|(a, b)| a.trace().conj() * b.trace())
        .sum();
    a[0].size == b[0].size && product.norm() > 0.5 * a.len() as f64
}

/// The unitary U with a·U = U·b, for equivalent irreducible a and b.
fn intertwiner(a: &[Square], b: &[Square]) -> Square {
    let n = a[0].size;
    let mut best = Square::zero(n);
    for entry in 0..n * n {
        let mut start = Square::zero(n);
        start.entries[entry] = Complex64::ONE;
        let mut sum = Square::zero(n);
        for (a, b) in a.iter().zip(b) {
            let term = a.times(&start).times(&b.adjoint());
            for (sum, term) in sum.entries.iter_mut().zip(term.entries) {
                *sum += term;
            }
        }
        // The first of equal ones, whatever the rounding.
        if sum.square() > 1.01 * best.square() {
            best = sum;
        }
    }
    let length = (best.square() / n as f64).sqrt();
    best.scaled(Complex64::from(1.0 / length))
}

#[derive(Clone)]
struct Square {
    size: usize,
    entries: Vec<Complex64>,
}

impl Square {
    fn zero(size: usize) -> Self {
        let entries = vec![Complex64::ZERO; size * size];
        Self { size, entries }
    }

    fn one(size: usize) -> Self {
        let mut one = Self::zero(size);
        for entry in one.entries.iter_mut().step_by(size + 1) {
            *entry = Complex64::ONE;
        }
        one
    }

    fn put(&mut self, row: usize, column: usize, block: &Self) {
        for i in 0..block.size {
            for j in 0..block.size {
                self.entries[(row + i) * self.size + column + j] =
                    block.entries[i * block.size + j];
            }
        }
    }

    fn diagonal(blocks: &[&Self]) -> Self {
        let size = blocks[0].size;
        let mut whole = Self::zero(size * blocks.len());
        for (i, block) in blocks.iter().enumerate() {
            whole.put(i * size, i * size, block);
        }
        whole
    }

    /// Takes each block to the next and the last to the first with `closing`.
    fn cycle(count: usize, closing: &Self) -> Self {
        let size = closing.size;
        let mut whole = Self::zero(size * count);
        for i in 1..count {
            whole.put(i * size, (i - 1) * size, &Self::one(size));
        }
        whole.put(0, (count - 1) * size, closing);
        whole
    }

    fn times(&self, other: &Self) -> Self {
        let n = self.size;
        let entry = |at: usize| {
            (0..n)
                .map(|m| self.entries[at / n * n + m] * other.entries[m * n + at % n])
                .sum()
        };
        let entries = (0..n * n).map(entry).collect();
        Self { size: n, entries }
    }

    fn power(&self, exponent: usize) -> Self {
        (0..exponent).fold(Self::one(self.size), |product, _| product.times(self))
    }

    fn adjoint(&self) -> Self {
        let n = self.size;
        let entry = |at: usize| self.entries[at % n * n + at / n].conj();
        let entries = (0..n * n).map(entry).collect();
        Self { size: n, entries }
    }

    fn scaled(&self, factor: Complex64) -> Self {
        let entries = self.entries.iter().map(|e| factor * e).collect();
        let size = self.size;
        Self { size, entries }
    }

    fn trace(&self) -> Complex64 {
        self.entries.iter().step_by(self.size + 1).sum()
    }

    fn square(&self) -> f64 {
        self.entries.iter().map(Complex64::norm_sqr).sum()
    }

    /// The number this is of `other`, which is unitary.
    fn ratio(&self, other: &Self) -> Complex64 {
        self.times(&other.adjoint()).trace() / self.size as f64
    }
}
