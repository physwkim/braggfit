//! The points, lines and planes of the Brillouin zone that the symmetry of a lattice singles out,
//! from its operations alone. All of it in the axes of a primitive reciprocal cell, where the
//! vectors of the reciprocal lattice are the whole numbers.

use std::collections::{BTreeSet, HashSet};

pub type Matrix = [[i32; 3]; 3];
pub type Vector = [f64; 3];

/// Special points have fractions of it: the operations of a lattice have the orders 2, 3, 4, 6.
const PARTS: i32 = 12;

/// The vectors `at` + `along`·u that the same operations leave as they are, up to a vector of the
/// reciprocal lattice.
#[derive(Clone, Debug)]
pub struct Stratum {
    /// In parts of [`PARTS`].
    at: [i32; 3],
    pub along: Vec<[i32; 3]>,
    /// u of a vector k of it is `back`·(k − `at`), up to whole numbers.
    back: Vec<[i32; 3]>,
}

pub fn times(m: &Matrix, v: Vector) -> Vector {
    m.map(|row| (0..3).map(|i| f64::from(row[i]) * v[i]).sum())
}

fn apply(m: &Matrix, v: [i32; 3]) -> [i32; 3] {
    m.map(|row| dot(row, v))
}

fn dot(a: [i32; 3], b: [i32; 3]) -> i32 {
    (0..3).map(|i| a[i] * b[i]).sum()
}

fn product(a: &Matrix, b: &Matrix) -> Matrix {
    std::array::from_fn(|i| std::array::from_fn(|j| (0..3).map(|k| a[i][k] * b[k][j]).sum()))
}

const ONE: Matrix = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];

/// Whole `free`, whose columns span the vectors that `rows` take to nothing, and `bound`, whose
/// rows span the lattice of the whole vectors in the space of `rows`; `back`·`free` is one.
struct Split {
    free: Vec<[i32; 3]>,
    bound: Vec<[i32; 3]>,
    back: Vec<[i32; 3]>,
}

fn split(rows: &[[i32; 3]]) -> Split {
    // Of determinant ±1 and inverse to each other: rows·u has the columns from `rank` on empty.
    let (mut u, mut v) = (ONE, ONE);
    let mut rank = 0;
    for row in rows {
        let at = |u: &Matrix, j: usize| (0..3).map(|i| row[i] * u[i][j]).sum::<i32>();
        loop {
            let left = (rank..3).filter(|j| at(&u, *j) != 0);
            let Some(least) = left.min_by_key(|j| at(&u, *j).abs()) else {
                break;
            };
            for line in &mut u {
                line.swap(rank, least);
            }
            v.swap(rank, least);
            let own = at(&u, rank);
            for j in rank + 1..3 {
                let n = at(&u, j).div_euclid(own);
                for line in &mut u {
                    line[j] -= n * line[rank];
                }
                let other = v[j];
                for (x, y) in v[rank].iter_mut().zip(other) {
                    *x += n * y;
                }
            }
            if (rank + 1..3).all(|j| at(&u, j) == 0) {
                rank += 1;
                break;
            }
        }
    }
    Split {
        free: (rank..3).map(|j| [u[0][j], u[1][j], u[2][j]]).collect(),
        bound: v[..rank].to_vec(),
        back: v[rank..].to_vec(),
    }
}

/// The one basis of the lattice of `rows` in stairs.
fn stairs(mut rows: Vec<[i32; 3]>) -> Vec<[i32; 3]> {
    let mut done = 0;
    for j in 0..3 {
        while let Some(least) = (done..rows.len())
            .filter(|i| rows[*i][j] != 0)
            .min_by_key(|i| rows[*i][j].abs())
        {
            rows.swap(done, least);
            if rows[done][j] < 0 {
                rows[done] = rows[done].map(|x| -x);
            }
            let own = rows[done];
            for (i, row) in rows.iter_mut().enumerate().filter(|(i, _)| *i != done) {
                let n = row[j].div_euclid(own[j]);
                if i > done || n != 0 {
                    *row = std::array::from_fn(|k| row[k] - n * own[k]);
                }
            }
            if rows[done + 1..].iter().all(|row| row[j] == 0) {
                done += 1;
                break;
            }
        }
    }
    rows.truncate(done);
    rows
}

/// The rows of `m` − 1.
fn moved(m: &Matrix) -> Matrix {
    std::array::from_fn(|i| std::array::from_fn(|j| m[i][j] - ONE[i][j]))
}

/// What tells one stratum from another: the lattice of the whole vectors that are at right angles
/// to it, and what those give with it.
type Key = (Vec<[i32; 3]>, Vec<i32>);

fn key(across: &[[i32; 3]], at: [i32; 3]) -> Key {
    let parts = across.iter().map(|row| dot(*row, at).rem_euclid(PARTS));
    (across.to_vec(), parts.collect())
}

/// Every stratum once, of those that `operations` take into each other. They are a group with
/// inversion, and act on the vectors k.
pub fn strata(operations: &[Matrix]) -> Vec<Stratum> {
    let mut spaces = BTreeSet::from([Vec::new()]);
    for m in operations {
        spaces.insert(stairs(split(&moved(m)).bound));
    }
    loop {
        let all: Vec<_> = spaces.iter().cloned().collect();
        for (i, a) in all.iter().enumerate() {
            for b in &all[..i] {
                spaces.insert(stairs(split(&[a.as_slice(), b].concat()).bound));
            }
        }
        if spaces.len() == all.len() {
            break;
        }
    }
    let mut seen = HashSet::new();
    let mut found = Vec::new();
    let vectors = (0..PARTS.pow(3)).map(|n| [n / PARTS / PARTS, n / PARTS % PARTS, n % PARTS]);
    let vectors: Vec<_> = vectors.collect();
    for across in &spaces {
        let along = split(across).free;
        let still: Vec<&Matrix> = (operations.iter())
            .filter(|m| along.iter().all(|v| apply(m, *v) == *v))
            .collect();
        for at in &vectors {
            if seen.contains(&key(across, *at)) {
                continue;
            }
            let keeps = |m: &&&Matrix| {
                let to = apply(m, *at);
                (0..3).all(|i| (to[i] - at[i]) % PARTS == 0)
            };
            let kept = still.iter().filter(keeps).flat_map(|m| moved(m));
            if stairs(split(&kept.collect::<Vec<_>>()).bound) != *across {
                continue;
            }
            for m in operations {
                let to = split(&(along.iter().map(|v| apply(m, *v))).collect::<Vec<_>>());
                // What is at right angles to the turned one.
                let turned = stairs(split(&to.free).bound);
                seen.insert(key(&turned, apply(m, *at)));
            }
            found.push(Stratum::new(*at, across));
        }
    }
    found.sort_by_key(|own| own.along.len());
    found
}

impl Stratum {
    fn new(at: [i32; 3], across: &[[i32; 3]]) -> Self {
        let own = split(across);
        Self {
            at,
            along: own.free,
            back: own.back,
        }
    }

    pub fn at(&self) -> Vector {
        self.at.map(|x| f64::from(x) / f64::from(PARTS))
    }

    pub fn vector(&self, u: &[f64]) -> Vector {
        let mut k = self.at();
        for (v, u) in self.along.iter().zip(u) {
            for i in 0..3 {
                k[i] += f64::from(v[i]) * u;
            }
        }
        k
    }

    /// Whether k is on it, up to a vector of the reciprocal lattice.
    pub fn holds(&self, k: Vector, off: f64) -> bool {
        let at = self.at();
        split(&split(&self.along).free).bound.iter().all(|row| {
            let along: f64 = (0..3).map(|i| f64::from(row[i]) * (k[i] - at[i])).sum();
            (along - along.round()).abs() <= off
        })
    }

    /// How the operations that take the stratum to itself move u: by a matrix and a shift.
    pub fn folds(&self, operations: &[Matrix]) -> Vec<(Vec<Vec<i32>>, Vec<f64>)> {
        let across = stairs(split(&split(&self.along).free).bound);
        let mut folds = Vec::new();
        for m in operations {
            let turned: Vec<_> = self.along.iter().map(|v| apply(m, *v)).collect();
            let there = apply(m, self.at);
            let same = turned
                .iter()
                .all(|v| across.iter().all(|row| dot(*row, *v) == 0))
                && key(&across, there) == key(&across, self.at);
            if !same {
                continue;
            }
            let by = (self.back.iter())
                .map(|row| turned.iter().map(|v| dot(*row, *v)).collect())
                .collect();
            let shift = std::array::from_fn(|i| there[i] - self.at[i]);
            let shift = self
                .back
                .iter()
                .map(|row| f64::from(dot(*row, shift).rem_euclid(PARTS)) / f64::from(PARTS));
            let fold = (by, shift.collect());
            if !folds.contains(&fold) {
                folds.push(fold);
            }
        }
        folds
    }
}

/// All products of some operations and the inversion.
pub fn closed(operations: &[Matrix]) -> Vec<Matrix> {
    let mut all = vec![ONE, ONE.map(|row| row.map(|x| -x))];
    let mut next = 0;
    while next < all.len() {
        for m in operations.iter().chain([&ONE.map(|row| row.map(|x| -x))]) {
            let made = product(&all[next], m);
            if !all.contains(&made) {
                all.push(made);
            }
        }
        next += 1;
    }
    all
}

#[cfg(test)]
mod tests {
    use super::*;

    fn counts(generators: &[Matrix]) -> [usize; 4] {
        let mut counts = [0; 4];
        for own in strata(&closed(generators)) {
            counts[own.along.len()] += 1;
        }
        counts
    }

    const TWO: Matrix = [[-1, 0, 0], [0, 1, 0], [0, 0, -1]];
    const FOUR: Matrix = [[0, -1, 0], [1, 0, 0], [0, 0, 1]];
    const THREE: Matrix = [[0, 0, 1], [1, 0, 0], [0, 1, 0]];

    #[test]
    fn the_zones_of_simple_lattices_have_their_points_lines_and_planes() {
        // Triclinic: the eight halves. Monoclinic P: those, four lines and two planes.
        assert_eq!(counts(&[]), [8, 0, 0, 1]);
        assert_eq!(counts(&[TWO]), [8, 4, 2, 1]);
        // Orthorhombic P: Γ X Y Z S T U R, twelve lines, six planes.
        let other = [[1, 0, 0], [0, -1, 0], [0, 0, -1]];
        assert_eq!(counts(&[TWO, other]), [8, 12, 6, 1]);
        // Tetragonal P: Γ Z M A X R, nine lines, five planes.
        assert_eq!(counts(&[FOUR, TWO]), [6, 9, 5, 1]);
        // Cubic P: Γ X M R; Δ T Z Λ S Σ; three planes.
        assert_eq!(counts(&[FOUR, THREE]), [4, 6, 3, 1]);
        // Hexagonal P: Γ A M L K H; Δ U P Σ R T T' S S'; planes of the prism and its faces.
        let six = [[1, -1, 0], [1, 0, 0], [0, 0, 1]];
        let across = [[0, 1, 0], [1, 0, 0], [0, 0, -1]];
        let own = counts(&[six, across]);
        assert_eq!((own[0], own[3]), (6, 1));
    }

    #[test]
    fn a_vector_of_a_stratum_stays_in_it_when_it_is_folded() {
        let operations = closed(&[FOUR, THREE]);
        for own in strata(&operations) {
            let u = [0.13, 0.29, 0.41];
            let u = &u[..own.along.len()];
            let k = own.vector(u);
            for (by, shift) in own.folds(&operations) {
                let to: Vec<f64> = (by.iter().zip(&shift))
                    .map(|(row, s)| {
                        row.iter()
                            .zip(u)
                            .map(|(a, b)| f64::from(*a) * b)
                            .sum::<f64>()
                            + s
                    })
                    .collect();
                let to = own.vector(&to);
                let same = |m: &Matrix| {
                    let made = times(m, k);
                    (0..3).all(|i| {
                        let off = made[i] - to[i];
                        (off - off.round()).abs() < 1.0e-9
                    })
                };
                assert!(operations.iter().any(same));
            }
        }
    }
}
