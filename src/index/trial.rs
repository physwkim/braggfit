//! Indexing by trial: a few base lines are given small indices, the constants of the form are
//! solved from them, and what explains the other lines too is kept (Werner 1964; Werner, Eriksson
//! & Westdahl 1985). A triclinic form is solved in its reduced setting instead, where the base
//! lines are 100, 010, 001 and one of each pair 110, 101 and 011.

use fearless_simd::{Level, dispatch, f64x8, prelude::*};

use crate::index::form::{Hkl, Lattice, System, volume};
use crate::index::indexing::Task;
use crate::index::jobs::{self, Job};
use crate::index::merit::{Cell, Line, polish};

/// Windows are this many tolerances wide where the constants come from single lines.
const WIDE: f64 = 3.0;
/// Lines that a trial cell is tested with first, at least so many and so many more than may be
/// left over.
const TESTED: usize = 14;
const MORE: usize = 10;
const BINS: usize = 4096;
/// The bins are filled up to a power of 2, so that a mask keeps a place within them.
const PLACES: usize = 2 * BINS;
const LANES: usize = 8;

/// Which lines the windows around a value of Q belong to.
pub(crate) struct Windows {
    end: f64,
    bins: Box<[u64; PLACES]>,
    lines: usize,
}

pub(crate) struct Trial<'a> {
    task: &'a Task<'a>,
    /// The rows of the smallest indices, which meet the first lines already.
    small: Vec<Block>,
    others: Vec<Block>,
    /// No constant of a square is smaller.
    least: f64,
}

/// By column, [`LANES`] rows; the last ones may be repeated.
type Block = [[f64; LANES]; 6];

fn blocks(rows: &[[f64; 6]]) -> Vec<Block> {
    let block = |rows: &[[f64; 6]]| {
        std::array::from_fn(|i| std::array::from_fn(|lane| rows[lane.min(rows.len() - 1)][i]))
    };
    rows.chunks(LANES).map(block).collect()
}

/// The first lines, which small indices explain.
const FIRST: u32 = 6;

impl Windows {
    pub fn new(task: &Task<'_>, zero: f64) -> Self {
        let tested = TESTED.max(task.rules.spare + MORE).min(task.lines.len());
        let lines = &task.lines[..tested];
        let window = |i: usize| {
            let line = &lines[i];
            let wide = WIDE * (line.slope * line.tolerance).abs();
            let q = line.q - line.slope * zero;
            [q - wide, q + wide]
        };
        let end = window(lines.len() - 1)[1];
        let mut bins = Box::new([0; PLACES]);
        for i in 0..lines.len() {
            let [from, to] = window(i).map(|q| (q / end * BINS as f64).max(0.0) as usize);
            for bin in &mut bins[from.min(BINS)..to.saturating_add(1).min(BINS)] {
                *bin |= 1 << i;
            }
        }
        Self {
            end,
            bins,
            lines: lines.len(),
        }
    }
}

impl<'a> Trial<'a> {
    /// Tests with reflections up to an index, of which those up to a smaller one have to explain
    /// the first lines.
    pub fn new(task: &'a Task<'a>, most: i32, near: Option<i32>) -> (Self, Vec<Hkl>) {
        let system = task.system;
        let first = if system == System::Trigonal {
            Lattice::R
        } else {
            Lattice::P
        };
        let mut allowed = system.reflections([most; 3]);
        allowed.retain(|hkl| first.allows(*hkl));
        let largest = |hkl: &Hkl| hkl.iter().map(|h| h.abs()).max();
        allowed.sort_by_key(largest);
        let near = Some(near.unwrap_or(most));
        let rows: Vec<[f64; 6]> = allowed.iter().map(|hkl| system.row(*hkl)).collect();
        let small = allowed.iter().filter(|hkl| largest(hkl) <= near).count();
        let trial = Self {
            task,
            small: blocks(&rows[..small]),
            others: blocks(&rows[small..]),
            least: 0.98 * task.limits.least_q(),
        };
        (trial, allowed)
    }

    fn hopeful(&self, own: &[f64; 6], windows: &Windows) -> bool {
        dispatch!(Level::new(), simd => match self.task.system.size() {
            1 => self.meets::<_, 1>(simd, own, windows),
            2 => self.meets::<_, 2>(simd, own, windows),
            3 => self.meets::<_, 3>(simd, own, windows),
            4 => self.meets::<_, 4>(simd, own, windows),
            _ => self.meets::<_, 6>(simd, own, windows),
        })
    }

    /// Whether enough lines have a reflection of the form, whose first `N` constants count.
    #[inline(always)]
    fn meets<S: Simd, const N: usize>(&self, simd: S, own: &[f64; 6], windows: &Windows) -> bool {
        let spare = self.task.rules.spare;
        let mut found = met::<S, N>(simd, &self.small, own, windows);
        let early = (found & ((1 << FIRST) - 1)).count_ones() as usize;
        if N > 2 && early + spare < FIRST as usize {
            return false;
        }
        found |= met::<S, N>(simd, &self.others, own, windows);
        found.count_ones() as usize + spare >= windows.lines
    }

    pub fn take(&self, own: &[f64; 6], zero: f64, windows: &Windows, job: &mut Job<'_>) {
        let task = self.task;
        let volume = volume(task.system.full(own));
        let long = own[..task.system.size().min(3)]
            .iter()
            .any(|q| *q < self.least);
        if long || !task.has([volume; 2]) || !self.hopeful(own, windows) {
            return;
        }
        let wide = (WIDE, None);
        let cell = polish(task.system, own, zero, task.lines, &task.rules, wide);
        if let Some(cell) = cell.filter(|cell| task.admits(cell)) {
            let enough = task.system.size() > 2 && cell.rank >= task.enough;
            job.keep(cell, enough);
        }
    }
}

/// The lines that reflections meet. Without fused operations, so that every instruction set finds
/// the same.
#[inline(always)]
fn met<S: Simd, const N: usize>(
    simd: S,
    blocks: &[Block],
    own: &[f64; 6],
    windows: &Windows,
) -> u64 {
    // Added to a whole number, it leaves that in the lowest bits.
    const WHOLE: f64 = (1_u64 << 52) as f64;
    let scale = BINS as f64 / windows.end;
    let mut met = 0;
    for block in blocks {
        let mut place = f64x8::splat(simd, 0.0);
        for i in 0..N {
            place += f64x8::from_slice(simd, &block[i]) * (own[i] * scale);
        }
        // Past the last bin there is one without a line.
        let place = place.max(0.0).min(BINS as f64).floor() + WHOLE;
        let place: [f64; LANES] = place.into();
        for place in place {
            met |= windows.bins[place.to_bits() as usize % PLACES];
        }
    }
    met
}

/// The inverse of a small matrix.
pub(crate) fn inverse(rows: &[[f64; 6]], n: usize) -> Option<[[f64; 4]; 4]> {
    let mut left = [[0.0; 4]; 4];
    let mut right = [[0.0; 4]; 4];
    for i in 0..n {
        left[i][..n].copy_from_slice(&rows[i][..n]);
        right[i][i] = 1.0;
    }
    for i in 0..n {
        let pivot = (i..n).max_by(|a, b| left[*a][i].abs().total_cmp(&left[*b][i].abs()))?;
        if left[pivot][i].abs() < 1.0e-6 {
            return None;
        }
        left.swap(i, pivot);
        right.swap(i, pivot);
        let scale = left[i][i].recip();
        left[i] = left[i].map(|v| v * scale);
        right[i] = right[i].map(|v| v * scale);
        for j in (0..n).filter(|j| *j != i) {
            let factor = left[j][i];
            for k in 0..n {
                left[j][k] -= factor * left[i][k];
                right[j][k] -= factor * right[i][k];
            }
        }
    }
    Some(right)
}

/// All choices of `n` of the first `of` lines, the lowest first.
fn choices(n: usize, of: usize) -> Vec<Vec<usize>> {
    let mut all: Vec<Vec<usize>> = vec![Vec::new()];
    for _ in 0..n {
        let longer = |choice: Vec<usize>| {
            let next = choice.last().map_or(0, |last| last + 1);
            (next..of).map(move |i| [choice.as_slice(), &[i]].concat())
        };
        all = all.into_iter().flat_map(longer).collect();
    }
    all.sort_by_key(|choice| choice.iter().sum::<usize>());
    all
}

/// The zero shifts to try, up to the largest: those nearer than the windows need no trial of
/// their own.
pub(crate) fn zeros(lines: &[Line], most: f64) -> Vec<f64> {
    let step = 1.5 * lines[lines.len() / 2].tolerance;
    let steps = (most / step).ceil() as i32;
    let turns = (0..=2 * steps).map(|i| if i % 2 == 0 { i / 2 } else { -(i + 1) / 2 });
    turns
        .map(|i| (f64::from(i) * step).clamp(-most, most))
        .collect()
}

/// The cells of a system in the range of volumes that explain the lines.
pub fn search(task: &Task<'_>) -> Vec<Cell> {
    let system = task.system;
    // Highest index of a tested reflection, highest sum of indices of a base line, and how many
    // lines the base is chosen from.
    let (up, sum, from) = match system {
        System::Cubic => (10, 9, 3),
        System::Hexagonal | System::Trigonal | System::Tetragonal => (9, 6, 5),
        System::Orthorhombic => (7, 4, 6),
        System::Monoclinic => (6, 3, 7),
        System::Triclinic => (5, 0, 10),
    };
    let from = (from + task.rules.spare).min(task.lines.len());
    let (trial, allowed) = Trial::new(task, up, Some(3));
    let zeros = zeros(task.lines, task.rules.zero);
    let windows: Vec<Windows> = zeros.iter().map(|zero| Windows::new(task, *zero)).collect();
    let n = system.size();
    let base = if n == 6 {
        choices(2, from)
    } else {
        choices(n, from)
    };
    let mut inverses = Vec::new();
    if n < 6 {
        let rows: Vec<[f64; 6]> = allowed
            .iter()
            .filter(|hkl| hkl.iter().map(|h| h.abs()).sum::<i32>() <= sum)
            .map(|hkl| system.row(*hkl))
            .collect();
        let mut at = vec![0; n];
        'all: loop {
            let chosen: Vec<[f64; 6]> = at.iter().map(|i| rows[*i]).collect();
            inverses.extend(inverse(&chosen, n));
            for place in &mut at {
                *place += 1;
                if *place < rows.len() {
                    continue 'all;
                }
                *place = 0;
            }
            break;
        }
    }
    jobs::run(task.control, base.len() * zeros.len(), |i, job| {
        let lines = &base[i / zeros.len()];
        let (zero, windows) = (zeros[i % zeros.len()], &windows[i % zeros.len()]);
        let q = |i: usize| task.lines[i].q - task.lines[i].slope * zero;
        if n == 6 {
            triclinic(&trial, lines, &q, zero, windows, job);
        } else {
            let mut known = [0.0; 4];
            for (known, line) in known.iter_mut().zip(lines) {
                *known = q(*line);
            }
            solved(&trial, &inverses, &known, zero, windows, job);
        }
    })
}

fn solved(
    trial: &Trial<'_>,
    inverses: &[[[f64; 4]; 4]],
    known: &[f64; 4],
    zero: f64,
    windows: &Windows,
    job: &mut Job<'_>,
) {
    let system = trial.task.system;
    let least = known[0] / 100.0;
    for (i, inverse) in inverses.iter().enumerate() {
        if i % 1024 == 0 && job.over() {
            return;
        }
        job.tried += 1;
        let mut own = [0.0; 6];
        for i in 0..4 {
            for j in 0..4 {
                own[i] += inverse[i][j] * known[j];
            }
        }
        let [a, b, c, e, ..] = own;
        let sound = match system {
            System::Cubic => a > least,
            System::Hexagonal | System::Trigonal | System::Tetragonal => a > least && b > least,
            System::Orthorhombic => a > least && a <= b && b <= c,
            _ => a > least && b > least && a <= c && e <= 1.0e-9 && -e <= 1.001 * a,
        };
        if sound {
            trial.take(&own, zero, windows, job);
        }
    }
}

/// Lines that may stand for a constant by their second order, or as one of a pair.
const SEEN: usize = 16;

/// Two of the constants A, B and C are those of two lines, by the first order or one of them by
/// the second; the third is that of a later line, or comes from a pair of lines h+k and h−k, since
/// Q(h+k) + Q(h−k) = 2Q(h) + 2Q(k).
fn triclinic(
    trial: &Trial<'_>,
    lines: &[usize],
    q: &dyn Fn(usize) -> f64,
    zero: f64,
    windows: &Windows,
    job: &mut Job<'_>,
) {
    let all = trial.task.lines.len();
    let seen = all.min(SEEN);
    let first = trial.task.rules.spare + 10;
    let (one, two) = (q(lines[0]), q(lines[1]));
    for third in lines[1] + 1..seen.min(first) {
        forms(trial, [one, two, q(third)], None, q, zero, windows, job);
    }
    for third in 0..seen {
        let base = [one, two, 0.25 * q(third)];
        forms(trial, base, None, q, zero, windows, job);
    }
    for (one, two) in [(one, two), (two, one)] {
        for i in 0..seen {
            for j in i..seen {
                let third = 0.5 * (q(i) + q(j)) - one;
                let mixed = 0.5 * (q(j) - q(i));
                if third > 0.0 && mixed <= 1.001 * one.min(third) {
                    let base = [one, two, third];
                    forms(trial, base, Some(mixed), q, zero, windows, job);
                }
            }
            if job.over() {
                return;
            }
        }
    }
}

/// Tries the mixed constants of three squares; `known` is that of the first and the last.
fn forms(
    trial: &Trial<'_>,
    [a, b, c]: [f64; 3],
    known: Option<f64>,
    q: &dyn Fn(usize) -> f64,
    zero: f64,
    windows: &Windows,
    job: &mut Job<'_>,
) {
    let mixed = |one: f64, two: f64| -> Vec<f64> {
        (0..trial.task.lines.len())
            .map(|i| (q(i) - one - two).abs())
            .filter(|v| *v <= 1.001 * one.min(two))
            .collect()
    };
    let least = a + b + c - a.max(b).max(c);
    let fs = mixed(a, b);
    let ds = mixed(b, c);
    let es = known.map_or_else(|| mixed(a, c), |e| vec![e]);
    for f in &fs {
        for e in &es {
            for d in &ds {
                trial.take(&[a, b, c, *d, *e, *f], zero, windows, job);
                if d + e + f <= 1.001 * least {
                    trial.take(&[a, b, c, -d, -e, -f], zero, windows, job);
                }
            }
        }
    }
    job.tried += 2 * (fs.len() * es.len() * ds.len()) as u64;
}
