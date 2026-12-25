//! Indexing by trial: a few base lines are given small indices, the constants of the form are
//! solved from them, and what explains the other lines too is kept (Werner 1964; Werner, Eriksson
//! & Westdahl 1985). A triclinic form is solved in its reduced setting instead, where the base
//! lines are 100, 010, 001 and one of each pair 110, 101 and 011.

use std::sync::Mutex;
use std::sync::atomic::{AtomicBool, AtomicU64, AtomicUsize, Ordering};

use crate::form::{Hkl, Lattice, System, volume};
use crate::index::{Task, hold};
use crate::merit::{Cell, Line, polish};

/// Windows are this many tolerances wide where the constants come from single lines.
const WIDE: f64 = 3.0;
/// Lines that a trial cell is tested with first, at least so many and so many more than may be
/// left over.
const TESTED: usize = 14;
const MORE: usize = 10;
const BINS: usize = 4096;

/// Which lines the windows around a value of Q belong to.
pub(crate) struct Windows {
    end: f64,
    bins: Vec<u64>,
    lines: usize,
}

pub(crate) struct Trial<'a> {
    task: &'a Task<'a>,
    rows: Vec<[f64; 6]>,
    /// How many of the rows, those of the smallest indices, meet the first lines already.
    small: usize,
    /// No constant of a square is smaller.
    least: f64,
    pub found: Mutex<Vec<Cell>>,
    sure: AtomicBool,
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
        let mut bins = vec![0; BINS + 1];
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
        let trial = Self {
            task,
            rows: allowed.iter().map(|hkl| system.row(*hkl)).collect(),
            small: allowed.iter().filter(|hkl| largest(hkl) <= near).count(),
            least: 0.98 * task.limits.least_q(),
            found: Mutex::new(Vec::new()),
            sure: AtomicBool::new(false),
        };
        (trial, allowed)
    }

    pub fn stopped(&self) -> bool {
        self.sure.load(Ordering::Relaxed) || self.task.control.stopped()
    }

    fn hopeful(&self, own: &[f64; 6], windows: &Windows) -> bool {
        match self.task.system.size() {
            1 => self.meets::<1>(own, windows),
            2 => self.meets::<2>(own, windows),
            3 => self.meets::<3>(own, windows),
            4 => self.meets::<4>(own, windows),
            _ => self.meets::<6>(own, windows),
        }
    }

    /// Whether enough lines have a reflection of the form, whose first `N` constants count.
    fn meets<const N: usize>(&self, own: &[f64; 6], windows: &Windows) -> bool {
        let scale = BINS as f64 / windows.end;
        let own: [f64; N] = std::array::from_fn(|i| own[i] * scale);
        let met = |rows: &[[f64; 6]]| {
            let mut met = 0u64;
            for row in rows {
                let mut place = 0.0;
                for i in 0..N {
                    place += row[i] * own[i];
                }
                // Past the last bin there is one without a line.
                met |= windows.bins[(place as usize).min(BINS)];
            }
            met
        };
        let (small, others) = self.rows.split_at(self.small);
        let spare = self.task.rules.spare;
        let mut found = met(small);
        let early = (found & ((1 << FIRST) - 1)).count_ones() as usize;
        if N > 2 && early + spare < FIRST as usize {
            return false;
        }
        found |= met(others);
        found.count_ones() as usize + spare >= windows.lines
    }

    pub fn take(&self, own: &[f64; 6], zero: f64, windows: &Windows) {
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
            if task.system.size() > 2 && cell.rank >= task.enough {
                self.sure.store(true, Ordering::Relaxed);
            }
            hold(&mut self.found.lock().unwrap(), cell);
        }
    }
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
    let next = AtomicUsize::new(0);
    let tried = AtomicU64::new(0);
    std::thread::scope(|scope| {
        for _ in 0..task.control.threads.max(1) {
            scope.spawn(|| {
                let mut count = 0;
                loop {
                    let i = next.fetch_add(1, Ordering::Relaxed);
                    let Some(lines) = base.get(i / zeros.len()) else {
                        break;
                    };
                    if trial.stopped() {
                        break;
                    }
                    let (zero, windows) = (zeros[i % zeros.len()], &windows[i % zeros.len()]);
                    let q = |i: usize| task.lines[i].q - task.lines[i].slope * zero;
                    count += if n == 6 {
                        triclinic(&trial, lines, &q, zero, windows)
                    } else {
                        let mut known = [0.0; 4];
                        for (known, line) in known.iter_mut().zip(lines) {
                            *known = q(*line);
                        }
                        solved(&trial, &inverses, &known, zero, windows)
                    };
                }
                tried.fetch_add(count, Ordering::Relaxed);
            });
        }
    });
    task.control.note(tried.into_inner());
    trial.found.into_inner().unwrap()
}

fn solved(
    trial: &Trial<'_>,
    inverses: &[[[f64; 4]; 4]],
    known: &[f64; 4],
    zero: f64,
    windows: &Windows,
) -> u64 {
    let system = trial.task.system;
    let least = known[0] / 100.0;
    for (i, inverse) in inverses.iter().enumerate() {
        if i % 1024 == 0 && trial.stopped() {
            return i as u64;
        }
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
            trial.take(&own, zero, windows);
        }
    }
    inverses.len() as u64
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
) -> u64 {
    let all = trial.task.lines.len();
    let seen = all.min(SEEN);
    let first = trial.task.rules.spare + 10;
    let (one, two) = (q(lines[0]), q(lines[1]));
    let mut count = 0;
    for third in lines[1] + 1..seen.min(first) {
        count += forms(trial, [one, two, q(third)], None, q, zero, windows);
    }
    for third in 0..seen {
        count += forms(trial, [one, two, 0.25 * q(third)], None, q, zero, windows);
    }
    for (one, two) in [(one, two), (two, one)] {
        for i in 0..seen {
            for j in i..seen {
                let third = 0.5 * (q(i) + q(j)) - one;
                let mixed = 0.5 * (q(j) - q(i));
                if third > 0.0 && mixed <= 1.001 * one.min(third) {
                    let base = [one, two, third];
                    count += forms(trial, base, Some(mixed), q, zero, windows);
                }
            }
            if trial.stopped() {
                return count;
            }
        }
    }
    count
}

/// Tries the mixed constants of three squares; `known` is that of the first and the last.
fn forms(
    trial: &Trial<'_>,
    [a, b, c]: [f64; 3],
    known: Option<f64>,
    q: &dyn Fn(usize) -> f64,
    zero: f64,
    windows: &Windows,
) -> u64 {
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
                trial.take(&[a, b, c, *d, *e, *f], zero, windows);
                if d + e + f <= 1.001 * least {
                    trial.take(&[a, b, c, -d, -e, -f], zero, windows);
                }
            }
        }
    }
    2 * (fs.len() * es.len() * ds.len()) as u64
}
