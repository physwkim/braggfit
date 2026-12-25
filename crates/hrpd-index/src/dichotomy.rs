//! Indexing by successive dichotomy: a box in the space of the constants of the quadratic form,
//! and of the zero shift, is halved as long as every line falls into the interval of some
//! reflection (Boultif & Louër 1991, 2004). The form is linear in its constants, so that the
//! intervals are exact.

use std::sync::Mutex;
use std::sync::atomic::{AtomicBool, AtomicU64, AtomicUsize, Ordering};

use crate::form::{Hkl, Lattice, System};
use crate::index::{Task, hold};
use crate::merit::{Cell, SHORTEST, polish};

/// Six constants, then the zero shift.
const DIMENSIONS: usize = 7;

#[derive(Clone, Copy, Debug)]
struct Region {
    low: [f64; DIMENSIONS],
    high: [f64; DIMENSIONS],
}

/// A reflection with its least and its greatest Q in a box, and the lines `first..past` it reaches:
/// halving a box takes lines from either end and never adds one.
#[derive(Clone, Copy, Debug)]
struct Reach {
    row: u32,
    first: u8,
    past: u8,
    low: f64,
    high: f64,
}

/// Where a reflection explains a line, for the zero shifts of a box: from and to, both rising.
#[derive(Clone, Copy)]
struct Windows([[f64; 2]; MOST]);

/// Lines that a search has at most.
const MOST: usize = 64;

struct Walk<'a> {
    task: &'a Task<'a>,
    size: usize,
    dimensions: usize,
    /// How much Q changes with each side of a box: the row of a reflection, and nothing with the
    /// zero shift.
    rows: Vec<[f64; DIMENSIONS]>,
    hkls: Vec<Hkl>,
    /// Halving ends when the box is this small in Q at the last line.
    leaf: f64,
    found: Mutex<Vec<Cell>>,
    done: AtomicBool,
}

fn product(a: [f64; 2], b: [f64; 2]) -> [f64; 2] {
    let all = [a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1]];
    [
        all.iter().copied().fold(f64::INFINITY, f64::min),
        all.iter().copied().fold(f64::NEG_INFINITY, f64::max),
    ]
}

impl Region {
    fn side(&self, i: usize) -> [f64; 2] {
        [self.low[i], self.high[i]]
    }

    /// The least and the greatest 1/V².
    fn det(&self, system: System) -> [f64; 2] {
        let s = |i| self.side(i);
        match system {
            System::Cubic => s(0).map(|a| a * a * a),
            System::Hexagonal | System::Trigonal => {
                product(product(s(0), s(0)), s(1)).map(|v| 0.75 * v)
            }
            System::Tetragonal => product(product(s(0), s(0)), s(1)),
            System::Orthorhombic => product(product(s(0), s(1)), s(2)),
            System::Monoclinic => {
                let [ac, e] = [product(s(0), s(2)), square(s(3))];
                product([ac[0] - 0.25 * e[1], ac[1] - 0.25 * e[0]], s(1))
            }
            System::Triclinic => {
                let abc = product(product(s(0), s(1)), s(2));
                let def = product(product(s(3), s(4)), s(5));
                let of = |i, j| product(s(i), square(s(j)));
                let [ad, be, cf] = [of(0, 3), of(1, 4), of(2, 5)];
                [
                    abc[0] + 0.25 * (def[0] - ad[1] - be[1] - cf[1]),
                    abc[1] + 0.25 * (def[1] - ad[0] - be[0] - cf[0]),
                ]
            }
        }
    }

    /// Whether the box has a reduced form that no other one stands for.
    fn reduced(&self, system: System) -> bool {
        let (low, high) = (&self.low, &self.high);
        match system {
            System::Orthorhombic => low[0] <= high[1] && low[1] <= high[2],
            // The net across b, by its two shortest vectors at an angle not acute.
            System::Monoclinic => low[0] <= high[2] && -high[3] <= high[0],
            System::Triclinic => {
                low[0] <= high[1]
                    && low[1] <= high[2]
                    && least(self.side(3)) <= high[1]
                    && least(self.side(4)) <= high[0]
                    && least(self.side(5)) <= high[0]
                    // The three products are all positive or none is.
                    && (high[3] >= 0.0 && high[4] >= 0.0 && high[5] >= 0.0
                        || low[3] <= 0.0
                            && low[4] <= 0.0
                            && low[5] <= 0.0
                            && low[3] + low[4] + low[5] <= 0.0
                            && high[0] + high[1] + high[3] + high[4] + high[5] >= 0.0)
            }
            _ => true,
        }
    }
}

fn square([low, high]: [f64; 2]) -> [f64; 2] {
    let ends = [low * low, high * high];
    let least = if low <= 0.0 && high >= 0.0 {
        0.0
    } else {
        ends[0].min(ends[1])
    };
    [least, ends[0].max(ends[1])]
}

fn least([low, high]: [f64; 2]) -> f64 {
    if low <= 0.0 && high >= 0.0 {
        0.0
    } else {
        low.abs().min(high.abs())
    }
}

impl Walk<'_> {
    fn stopped(&self) -> bool {
        self.done.load(Ordering::Relaxed) || self.task.control.stopped()
    }

    /// The box of all cells in question.
    fn whole(&self) -> Region {
        let task = self.task;
        let q = |i: usize| {
            let line = &task.lines[i.min(task.lines.len() - 1)];
            line.q + (line.slope * (task.rules.zero + line.tolerance)).abs()
        };
        let spare = task.rules.spare;
        // A shortest vector is no longer than any line; and edges are not many times the first
        // spacing.
        let (first, last) = (q(spare), q(task.lines.len() - 1));
        let longest = 0.98 * task.limits.least_q();
        let floor = (first / 64.0).max(longest);
        // Two edges of a reduced cell are at 120° at most.
        let most = last.min(4.0 / 3.0 * SHORTEST.powi(-2));
        let mut low = [0.0; DIMENSIONS];
        let mut high = [0.0; DIMENSIONS];
        let sides: &[[f64; 2]] = match task.system {
            System::Cubic => &[[(first / 40.0).max(longest), first]],
            System::Hexagonal | System::Trigonal | System::Tetragonal => {
                &[[floor, most], [floor, most]]
            }
            System::Orthorhombic => &[[floor, first], [floor, most], [floor, most]],
            System::Monoclinic => &[[floor, most], [floor, most], [floor, most], [-last, 0.0]],
            System::Triclinic => &[
                [floor, first],
                [floor, last],
                [floor, last],
                [-last, last],
                [-first, first],
                [-first, first],
            ],
        };
        for (i, side) in sides.iter().enumerate() {
            (low[i], high[i]) = (side[0].min(side[1]), side[1]);
        }
        low[self.size] = -task.rules.zero;
        high[self.size] = task.rules.zero;
        Region { low, high }
    }

    fn windows(&self, zero: [f64; 2]) -> Windows {
        let lines = self.task.lines;
        let mut windows = [[0.0; 2]; MOST];
        for (window, line) in windows.iter_mut().zip(lines) {
            let ends = zero.map(|z| line.q - line.slope * z);
            let wide = (line.slope * line.tolerance).abs();
            *window = [ends[0].min(ends[1]) - wide, ends[0].max(ends[1]) + wide];
        }
        for i in 1..lines.len() {
            windows[i][1] = windows[i][1].max(windows[i - 1][1]);
            let back = lines.len() - 1 - i;
            windows[back][0] = windows[back][0].min(windows[back + 1][0]);
        }
        Windows(windows)
    }

    /// Whether the box may have a cell in question at all.
    fn sound(&self, region: &Region) -> bool {
        let task = self.task;
        if !region.reduced(task.system) {
            return false;
        }
        let det = region.det(task.system);
        let volume = |det: f64| det.max(0.0).sqrt().recip();
        det[1] > 0.0 && task.has([volume(det[1]), volume(det[0])])
    }

    /// Whether half a box can explain the lines. `list` in `from` has the reflections of the
    /// whole box, and gets the ones left at its end; `cut` are the side that was halved, and how
    /// far its lower and its upper end moved.
    fn holds(
        &self,
        windows: &Windows,
        list: &mut Vec<Reach>,
        from: std::ops::Range<usize>,
        (side, up, down): (usize, f64, f64),
    ) -> bool {
        let lines = self.task.lines.len();
        let windows = &windows.0[..lines];
        let mut covered = 0u64;
        for at in from {
            let mut reach = list[at];
            let step = self.rows[reach.row as usize][side];
            let [less, more] = [step.min(0.0), step.max(0.0)];
            reach.low += more * up - less * down;
            reach.high += less * up - more * down;
            while reach.first < reach.past && windows[reach.first as usize][1] < reach.low {
                reach.first += 1;
            }
            while reach.first < reach.past && windows[reach.past as usize - 1][0] > reach.high {
                reach.past -= 1;
            }
            if reach.first < reach.past {
                covered |= (u64::MAX >> (64 - (reach.past - reach.first))) << reach.first;
                list.push(reach);
            }
        }
        covered.count_ones() as usize + self.task.rules.spare >= lines
    }

    /// The side of the box that moves the lines most, and how far all sides move the last one.
    fn widest(&self, region: &Region, list: &[Reach]) -> (usize, f64) {
        let mut most = [0.0f64; DIMENSIONS];
        for reach in list {
            for (most, r) in most.iter_mut().zip(&self.rows[reach.row as usize]) {
                *most = most.max(r.abs());
            }
        }
        most[self.size] = self.task.lines[self.task.lines.len() - 1].slope.abs();
        let effects = (0..self.dimensions).map(|i| (region.high[i] - region.low[i]) * most[i]);
        let mut widest = (0, 0.0);
        for (i, effect) in effects.enumerate() {
            if effect > widest.1 {
                widest = (i, effect);
            }
        }
        widest
    }

    /// Both halves with their cuts, as `holds` takes them.
    fn halves(region: &Region, side: usize) -> [(Region, (usize, f64, f64)); 2] {
        let middle = 0.5 * (region.low[side] + region.high[side]);
        let (mut below, mut above) = (*region, *region);
        below.high[side] = middle;
        above.low[side] = middle;
        let half = middle - region.low[side];
        [(below, (side, 0.0, half)), (above, (side, half, 0.0))]
    }

    /// Goes through the box, whose reflections `list` has past `start`.
    fn walk(
        &self,
        region: &Region,
        windows: &Windows,
        list: &mut Vec<Reach>,
        start: usize,
        count: &mut u64,
    ) {
        *count += 1;
        if *count & 0xfff == 0 && self.stopped() {
            return;
        }
        let end = list.len();
        let (side, effect) = self.widest(region, &list[start..end]);
        if effect <= self.leaf {
            let near: Vec<Hkl> = (list[start..end].iter())
                .map(|reach| self.hkls[reach.row as usize])
                .collect();
            self.leaf(region, &near);
            return;
        }
        for (half, cut) in Self::halves(region, side) {
            let moved = (side == self.size).then(|| self.windows(half.side(side)));
            let windows = moved.as_ref().unwrap_or(windows);
            if self.sound(&half) && self.holds(windows, list, start..end, cut) {
                self.walk(&half, windows, list, end, count);
            }
            list.truncate(end);
            if self.stopped() {
                return;
            }
        }
    }

    fn leaf(&self, region: &Region, near: &[Hkl]) {
        let task = self.task;
        let mut own = [0.0; 6];
        for (i, own) in own.iter_mut().enumerate().take(self.size) {
            *own = 0.5 * (region.low[i] + region.high[i]);
        }
        let zero = 0.5 * (region.low[self.size] + region.high[self.size]);
        let known = |cell: &Cell| {
            let near = |a: f64, b: f64| (a - b).abs() < 2.0e-3 * a.abs().max(own[0].abs());
            cell.form().is_some_and(|full| {
                let other = task.system.own(&full);
                other.iter().zip(&own).all(|(a, b)| near(*a, *b))
            })
        };
        if self.found.lock().unwrap().iter().any(known) {
            return;
        }
        let near = (2.0, Some(near));
        let cell = polish(task.system, &own, zero, task.lines, &task.rules, near);
        if let Some(cell) = cell.filter(|cell| task.admits(cell)) {
            if self.size > 2 && cell.rank >= task.enough {
                self.done.store(true, Ordering::Relaxed);
            }
            hold(&mut self.found.lock().unwrap(), cell);
        }
    }
}

/// All cells of a system in the range of volumes that explain the lines.
pub fn search(task: &Task<'_>) -> Vec<Cell> {
    let size = task.system.size();
    let last = &task.lines[task.lines.len() - 1];
    let mut walk = Walk {
        task,
        size,
        dimensions: size + usize::from(task.rules.zero > 0.0),
        rows: Vec::new(),
        hkls: Vec::new(),
        leaf: (last.slope * last.tolerance).abs(),
        found: Mutex::new(Vec::new()),
        done: AtomicBool::new(false),
    };
    let whole = walk.whole();
    let reach = |i: usize| ((last.q * 1.05 / whole.low[i]).sqrt() as i32).min(24);
    let up: Hkl = match task.system {
        System::Cubic => [reach(0); 3],
        System::Hexagonal | System::Trigonal | System::Tetragonal => [reach(0), reach(0), reach(1)],
        _ => [reach(0).min(12), reach(1).min(12), reach(2).min(12)],
    };
    let lattice = if task.system == System::Trigonal {
        Lattice::R
    } else {
        Lattice::P
    };
    walk.hkls = task.system.reflections(up);
    walk.hkls.retain(|hkl| lattice.allows(*hkl));
    walk.rows = (walk.hkls.iter())
        .map(|hkl| {
            let row = task.system.row(*hkl);
            std::array::from_fn(|i| if i < size { row[i] } else { 0.0 })
        })
        .collect();
    // Broad first, so that the threads have parts of the box to share.
    let all: Vec<Reach> = (walk.rows.iter().zip(0..))
        .map(|(of, row)| {
            let sides = of.iter().zip(whole.low.iter().zip(&whole.high));
            let ends = sides.map(|(r, (low, high))| [r * low, r * high]);
            let [low, high] = ends.fold([0.0; 2], |[low, high], [a, b]| {
                [low + a.min(b), high + a.max(b)]
            });
            Reach {
                row,
                first: 0,
                past: task.lines.len() as u8,
                low,
                high,
            }
        })
        .collect();
    let mut parts = vec![(whole, all)];
    for _ in 0..12 {
        let mut next = Vec::new();
        for (region, list) in &parts {
            let (side, _) = walk.widest(region, list);
            for (half, cut) in Walk::halves(region, side) {
                let mut own = list.clone();
                let windows = walk.windows(half.side(size));
                if walk.sound(&half) && walk.holds(&windows, &mut own, 0..list.len(), cut) {
                    next.push((half, own.split_off(list.len())));
                }
            }
        }
        parts = next;
        if parts.len() > 400 || parts.is_empty() || task.control.stopped() {
            break;
        }
    }
    let next = AtomicUsize::new(0);
    let boxes = AtomicU64::new(0);
    std::thread::scope(|scope| {
        for _ in 0..task.control.threads.min(parts.len()) {
            scope.spawn(|| {
                let mut count = 0;
                while let Some((region, list)) = parts.get(next.fetch_add(1, Ordering::Relaxed)) {
                    let mut list = list.clone();
                    let windows = walk.windows(region.side(size));
                    walk.walk(region, &windows, &mut list, 0, &mut count);
                }
                boxes.fetch_add(count, Ordering::Relaxed);
            });
        }
    });
    task.control.note(boxes.into_inner());
    walk.found.into_inner().unwrap()
}
