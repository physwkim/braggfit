//! Linear equations with whole factors for unknowns that count up to whole numbers.

/// Parts of a whole, so that the fractions of crystals and their halves and thirds are exact.
pub(crate) const WHOLE: i64 = (1 << 14) * 729;

pub(crate) type Grid = Vec<Vec<i64>>;

pub(crate) fn unit(size: usize) -> Grid {
    let row = |i| (0..size).map(|j| i64::from(i == j)).collect();
    (0..size).map(row).collect()
}

pub(crate) fn product(a: &Grid, b: &Grid) -> Grid {
    let columns = b.first().map_or(0, Vec::len);
    let entry = |row: &Vec<i64>, j: usize| row.iter().zip(b).map(|(v, own)| v * own[j]).sum();
    let row = |row| (0..columns).map(|j| entry(row, j)).collect();
    a.iter().map(row).collect()
}

/// The equations brought to one unknown each: x = `back` y with `size` y = `right`.
#[derive(Debug)]
pub(crate) struct Congruence {
    /// Of each y, 0 for one that is free.
    size: Vec<i64>,
    right: Vec<i64>,
    back: Grid,
    there: Grid,
}

impl Congruence {
    /// Of rows and their right sides in parts of a whole; none if they contradict each other.
    pub fn new(unknowns: usize, mut rows: Vec<(Vec<i64>, i64)>) -> Option<Self> {
        for row in &mut rows {
            row.1 = row.1.rem_euclid(WHOLE);
        }
        rows.sort_unstable();
        rows.dedup();
        let (mut back, mut there) = (unit(unknowns), unit(unknowns));
        let mut done = 0;
        while done < unknowns {
            let entries = (done..rows.len()).flat_map(|i| (done..unknowns).map(move |j| (i, j)));
            let smallest = entries
                .filter(|(i, j)| rows[*i].0[*j] != 0)
                .min_by_key(|(i, j)| rows[*i].0[*j].abs());
            let Some((i, j)) = smallest else { break };
            rows.swap(done, i);
            for row in rows.iter_mut().map(|own| &mut own.0).chain(&mut back) {
                row.swap(done, j);
            }
            there.swap(done, j);
            let pivot = rows[done].clone();
            let by = pivot.0[done];
            let mut is_alone = true;
            for row in &mut rows[done + 1..] {
                let factor = row.0[done].div_euclid(by);
                if factor != 0 {
                    row.0
                        .iter_mut()
                        .zip(&pivot.0)
                        .for_each(|(v, own)| *v -= factor * own);
                    row.1 = (row.1 - factor * pivot.1).rem_euclid(WHOLE);
                }
                is_alone &= row.0[done] == 0;
            }
            for j in done + 1..unknowns {
                let factor = rows[done].0[j].div_euclid(by);
                if factor != 0 {
                    for row in rows.iter_mut().map(|own| &mut own.0).chain(&mut back) {
                        row[j] -= factor * row[done];
                    }
                    let own = there[j].clone();
                    there[done]
                        .iter_mut()
                        .zip(own)
                        .for_each(|(v, own)| *v += factor * own);
                }
                is_alone &= rows[done].0[j] == 0;
            }
            if is_alone {
                done += 1;
            }
        }
        if rows[done.min(rows.len())..].iter().any(|own| own.1 != 0) {
            return None;
        }
        let mut size = vec![0; unknowns];
        let mut right = vec![0; unknowns];
        for (i, row) in rows.iter().take(done).enumerate() {
            size[i] = row.0[i].abs();
            right[i] = (row.0[i].signum() * row.1).rem_euclid(WHOLE);
            if right[i] % size[i] != 0 || WHOLE % size[i] != 0 {
                return None;
            }
        }
        Some(Self {
            size,
            right,
            back,
            there,
        })
    }

    /// One solution of each family that the free unknowns make.
    pub fn solutions(&self) -> Vec<Vec<i64>> {
        let mut all = vec![Vec::new()];
        for (size, right) in self.size.iter().zip(&self.right) {
            let steps = (0..(*size).max(1)).map(|n| match size {
                0 => 0,
                size => (right + n * WHOLE) / size,
            });
            let steps: Vec<i64> = steps.collect();
            let with = |own: &Vec<i64>| {
                let own = own.clone();
                steps
                    .clone()
                    .into_iter()
                    .map(move |v| [own.as_slice(), &[v]].concat())
            };
            all = all.iter().flat_map(with).collect();
        }
        let whole = |y: &Vec<i64>| {
            let row = |row: &Vec<i64>| row.iter().zip(y).map(|(w, v)| w * v).sum::<i64>();
            self.back
                .iter()
                .map(|own| row(own).rem_euclid(WHOLE))
                .collect()
        };
        all.iter().map(whole).collect()
    }

    /// Which of `solutions` the family of x has.
    pub fn family(&self, x: &[i64]) -> usize {
        let mut number = 0;
        for ((size, right), row) in self.size.iter().zip(&self.right).zip(&self.there) {
            if *size == 0 {
                continue;
            }
            let y = row.iter().zip(x).map(|(w, v)| w * v).sum::<i64>();
            let step = (y * size - right).div_euclid(WHOLE);
            number = number * *size as usize + step.rem_euclid(*size) as usize;
        }
        number
    }

    /// The solution next to x, both in wholes, without what is free.
    pub fn exact(&self, x: &[f64]) -> Vec<i64> {
        let whole = WHOLE as f64;
        let y = self.there.iter().zip(&self.size).zip(&self.right);
        let y = y.map(|((row, size), right)| {
            let y: f64 = row.iter().zip(x).map(|(w, v)| *w as f64 * v).sum();
            match size {
                0 => 0,
                size => {
                    let n = (y * *size as f64 - *right as f64 / whole).round() as i64;
                    (right + n * WHOLE) / size
                }
            }
        });
        let y: Vec<i64> = y.collect();
        let row = |row: &Vec<i64>| row.iter().zip(&y).map(|(w, v)| w * v).sum();
        self.back.iter().map(row).collect()
    }

    /// The whole numbers in a difference of two of one family that the free unknowns leave.
    pub fn whole_part(&self, difference: &[f64]) -> Vec<i64> {
        let y = self.there.iter().zip(&self.size).map(|(row, size)| {
            let y: f64 = row.iter().zip(difference).map(|(w, v)| *w as f64 * v).sum();
            if *size == 0 { 0 } else { y.round() as i64 }
        });
        let y: Vec<i64> = y.collect();
        let row = |row: &Vec<i64>| row.iter().zip(&y).map(|(w, v)| w * v).sum();
        self.back.iter().map(row).collect()
    }

    /// Whole vectors that span what is free.
    pub fn free(&self) -> Vec<Vec<i64>> {
        let columns = (0..self.size.len()).filter(|j| self.size[*j] == 0);
        let column = |j: usize| self.back.iter().map(|row| row[j]).collect();
        columns.map(column).collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn solutions_are_all_families_and_know_their_number() {
        // 2x = 1/2 and x + y - z = 1/3: two families with one free unknown.
        let rows = vec![(vec![2, 0, 0], WHOLE / 2), (vec![1, 1, -1], WHOLE / 3)];
        let own = Congruence::new(3, rows).unwrap();
        let all = own.solutions();
        assert_eq!(all.len(), 2);
        for (number, x) in all.iter().enumerate() {
            assert_eq!((2 * x[0] - WHOLE / 2).rem_euclid(WHOLE), 0);
            assert_eq!((x[0] + x[1] - x[2] - WHOLE / 3).rem_euclid(WHOLE), 0);
            let moved = [x[0] + WHOLE, x[1] + 1234, x[2] + 1234 - 2 * WHOLE];
            assert_eq!(own.family(&moved), number);
        }
        assert_eq!(own.free().len(), 1);
    }

    #[test]
    fn contradicting_equations_have_no_solution() {
        let rows = vec![(vec![2], 0), (vec![2], WHOLE / 2)];
        assert!(Congruence::new(1, rows).is_none());
    }
}
