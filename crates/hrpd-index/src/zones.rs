//! Indexing by zones: planes of the reciprocal lattice through its origin are looked for among the
//! lines first, and put together to lattices, two that share a row or one with a line beside it
//! (Runge 1917; Ito 1949; de Wolff 1957; Visser 1969). It does not matter how high the indices
//! are, which is why it finds cells with one short axis.

use std::sync::atomic::{AtomicUsize, Ordering};

use serde::{Deserialize, Serialize};

use crate::form::{self, System};
use crate::index::{Options, Task, prepared};
use crate::jobs;
use crate::merit::{Cell, Line};
use crate::trial::{Trial, Windows, inverse, zeros};
use crate::{IndexError, refuse};

/// Zones that are put together, at most.
const USED: usize = 12;
/// The two shortest vectors of a zone are looked for among so many lines, and so many more than
/// may be left over.
const FIRST: usize = 8;
/// A zone with more places than this up to the last line says nothing.
const PLACES: usize = 600;
/// Lines that one zone holds where an axis is short.
const SHORT: usize = 6;
/// The widths of the windows, in tolerances: of constants from single lines, and refined.
const WIDE: [f64; 2] = [3.0, 2.0];
/// Constants nearer than this part of the smallest are the same.
const SAME: f64 = 5.0e-3;

/// Lines beside a zone that make its third axis sure.
const BESIDE: usize = 5;
/// The least rank of a zone that is taken for one of the cell.
const SOUND: f64 = 15.0;
/// The place of a line may be given wrong by this part of itself.
const OFF: f64 = 0.01;
/// How many times the lines that were asked for are used where one zone holds nearly all.
const FURTHER: usize = 3;

/// What the zones are made of, instead of what is found among the lines.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct Known {
    /// Zones: the spacings in Å of two reflections of each, and the angle between their
    /// reciprocal vectors in degrees.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub zones: Vec<[f64; 3]>,
    /// The places of two lines each, whose reciprocal vectors span a zone.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub pairs: Vec<[f64; 2]>,
}

impl Known {
    pub(crate) fn is_empty(&self) -> bool {
        self.zones.is_empty() && self.pairs.is_empty()
    }

    pub(crate) fn check(&self) -> Result<(), IndexError> {
        let positive = |v: &f64| *v > 0.0 && v.is_finite();
        let zone =
            |[a, b, angle]: &[f64; 3]| positive(a) && positive(b) && *angle > 0.0 && *angle < 180.0;
        if !self.zones.iter().all(zone) {
            return refuse("a zone is two spacings above zero and an angle from 0 to 180°");
        }
        if !self
            .pairs
            .iter()
            .all(|[a, b]| positive(a) && positive(b) && a != b)
        {
            return refuse("a zone is spanned by the places of two lines that differ");
        }
        Ok(())
    }

    pub(crate) fn among(&self, lines: &[Line]) -> Result<Among, IndexError> {
        let nearest = |at: f64| {
            let off = |i: &usize| (lines[*i].place - at).abs();
            let near = (0..lines.len()).min_by(|a, b| off(a).total_cmp(&off(b)));
            match near.filter(|i| off(i) <= OFF * at) {
                Some(i) => Ok(i),
                None => refuse(format!(
                    "a zone is to be spanned by a line at {at}, and none of the first {} is there",
                    lines.len()
                )),
            }
        };
        let pair = |[one, two]: &[f64; 2]| {
            let pair = [nearest(*one)?, nearest(*two)?];
            if pair[0] == pair[1] {
                return refuse(format!(
                    "a zone is spanned by two lines, and {one} and {two} are the same one"
                ));
            }
            Ok(pair)
        };
        Ok(Among {
            zones: self.zones.clone(),
            pairs: self.pairs.iter().map(pair).collect::<Result<_, _>>()?,
        })
    }
}

/// [`Known`] with its pairs as the numbers of the lines.
#[derive(Default)]
pub(crate) struct Among {
    zones: Vec<[f64; 3]>,
    pairs: Vec<[usize; 2]>,
}

/// A plane of the reciprocal lattice: Q = h²A + k²B + hkF, with 0 ≤ F ≤ A ≤ B.
#[derive(Clone, Debug, PartialEq)]
pub struct Zone {
    pub form: [f64; 3],
    pub zero: f64,
    /// ln of the odds against so many lines by chance.
    pub rank: f64,
    /// The indices of each line that it holds.
    pub lines: Vec<Option<[i32; 2]>>,
}

impl Zone {
    /// The two longest spacings in Å and the angle between their reciprocal vectors.
    pub fn mesh(&self) -> [f64; 3] {
        let [a, b, f] = self.form;
        let angle = (0.5 * f / (a * b).sqrt()).clamp(-1.0, 1.0).acos();
        [a.sqrt().recip(), b.sqrt().recip(), angle.to_degrees()]
    }

    pub fn explained(&self) -> usize {
        self.lines.iter().flatten().count()
    }

    /// Whether the first lines all lie in it, as they do where one axis is short.
    pub fn holds_the_first(&self) -> bool {
        self.lines.len() > SHORT && self.lines[..SHORT].iter().all(Option::is_some)
    }

    fn is_near(&self, other: &Self) -> bool {
        let near = |i: usize| (self.form[i] - other.form[i]).abs() < SAME * self.form[0];
        (0..3).all(near)
    }

    /// The same zone, or a coarser or finer one, on two vectors at right angles.
    fn rectangles(&self) -> Vec<[f64; 2]> {
        let [a, b, f] = self.form;
        let same = |one: f64, other: f64| (one - other).abs() < SAME * a;
        let mut all = Vec::new();
        if same(f, 0.0) {
            all.push([a, b]);
        }
        if same(f, a) {
            all.push([0.25 * a, b - 0.25 * a]);
        }
        if same(a, b) {
            all.push([0.25 * (a + b + f), 0.25 * (a + b - f)]);
        }
        // Without the odd orders of an axis, by a glide plane or a centring, it seems half.
        let halved = |[a, b]: [f64; 2]| {
            [[1.0, 1.0], [0.25, 1.0], [1.0, 0.25], [0.25, 0.25]].map(|[m, n]| [m * a, n * b])
        };
        all.into_iter().flat_map(halved).collect()
    }
}

/// The two shortest vectors of the plane, at an angle not above 90°.
fn reduced([mut a, mut b, mut f]: [f64; 3]) -> Option<[f64; 3]> {
    for _ in 0..50 {
        if b < a {
            std::mem::swap(&mut a, &mut b);
        }
        if !(a > 0.0 && 4.0 * a * b > f * f) {
            return None;
        }
        let n = (0.5 * f / a).round();
        if n == 0.0 {
            return Some([a, b, f.abs()]);
        }
        b += n * (n * a - f);
        f -= 2.0 * n * a;
    }
    None
}

/// The same for a lattice, near enough: no vector is made shorter by one of the others.
fn shortest([a, b, c, d, e, f]: [f64; 6]) -> Option<[f64; 6]> {
    let mut own = [a, b, c];
    // Twice the products of the vectors, each opposite to the one that has no part in it.
    let mut mixed = [d, e, f];
    for _ in 0..50 {
        let mut done = true;
        for i in 0..3 {
            for j in (0..3).filter(|j| *j != i) {
                let other = 3 - i - j;
                if own[i] <= 0.0 {
                    return None;
                }
                let n = (0.5 * mixed[other] / own[i]).round();
                if n != 0.0 && own[j] - n * (mixed[other] - n * own[i]) < own[j] * (1.0 - 1.0e-9) {
                    own[j] -= n * (mixed[other] - n * own[i]);
                    mixed[other] -= 2.0 * n * own[i];
                    mixed[i] -= n * mixed[j];
                    done = false;
                }
            }
        }
        if done {
            let [a, b, c] = own;
            let [d, e, f] = mixed;
            return Some([a, b, c, d, e, f]);
        }
    }
    None
}

/// ln of the odds against at least `n` events where `mean` are expected.
fn odds(n: usize, mean: f64) -> f64 {
    let mut term = -mean;
    for k in 1..=n {
        term += (mean / k as f64).ln();
    }
    // The terms after the first, as parts of it.
    let (mut part, mut sum) = (1.0, 1.0);
    for k in n + 1..n + 60 {
        part *= mean / k as f64;
        sum += part;
    }
    -(term + f64::ln(sum)).min(0.0)
}

/// The lines at one zero shift: 1/d² and its tolerance.
struct Places {
    zero: f64,
    all: Vec<[f64; 2]>,
}

impl Places {
    fn new(lines: &[Line], zero: f64) -> Self {
        let place = |line: &Line| {
            [
                line.q - line.slope * zero,
                (line.slope * line.tolerance).abs(),
            ]
        };
        Self {
            zero,
            all: lines.iter().map(place).collect(),
        }
    }

    /// The zone judged by the lines in it, within so many tolerances.
    fn judged(&self, form: [f64; 3], wide: f64) -> Option<Zone> {
        let [a, b, f] = form;
        let last = self.all.last()?;
        let end = last[0] + wide * last[1];
        let area = (a * b - 0.25 * f * f).sqrt();
        let right = f == 0.0;
        let dense = std::f64::consts::PI / if right { 4.0 * area } else { 2.0 * area };
        let chance = |[_, within]: &[f64; 2]| 1.0 - (-2.0 * wide * within * dense).exp();
        let mean: f64 = self.all.iter().map(chance).sum();
        if !(mean < 0.6 * self.all.len() as f64 && end * dense < PLACES as f64) {
            return None;
        }
        let mut lines: Vec<Option<(f64, [i32; 2])>> = vec![None; self.all.len()];
        let height = b - 0.25 * f * f / a;
        for k in 0..=(end / height).sqrt() as i32 {
            let own = f64::from(k);
            let middle = -0.5 * own * f / a;
            let half = ((end - own * own * height) / a).max(0.0).sqrt();
            let from = if k == 0 || right {
                i32::from(k == 0)
            } else {
                (middle - half).ceil() as i32
            };
            for h in from..=(middle + half).floor() as i32 {
                let q = f64::from(h * h) * a + own * own * b + f64::from(h * k) * f;
                let after = self.all.partition_point(|line| line[0] < q);
                for i in after.saturating_sub(1)..(after + 1).min(lines.len()) {
                    let off = (self.all[i][0] - q).abs() / self.all[i][1];
                    if off <= wide && lines[i].is_none_or(|(known, _)| off < known) {
                        lines[i] = Some((off, [h, k]));
                    }
                }
            }
        }
        let lines: Vec<_> = lines.iter().map(|own| own.map(|(_, hk)| hk)).collect();
        let count = lines.iter().flatten().count();
        let free = if right { 2 } else { 3 };
        (count >= free + 2).then(|| Zone {
            form,
            zero: self.zero,
            rank: odds(count - free, mean),
            lines,
        })
    }

    /// The constants from the lines in the zone, and with `lines` the zero shift.
    fn fitted(&self, zone: &Zone, lines: Option<&[Line]>) -> Option<([f64; 3], f64)> {
        let right = zone.form[2] == 0.0;
        let own = if right { 2 } else { 3 };
        let size = own + usize::from(lines.is_some());
        let mut normal = [[0.0; 6]; 4];
        let mut side = [0.0; 4];
        for (n, ([q, within], hk)) in self.all.iter().zip(&zone.lines).enumerate() {
            let Some([h, k]) = hk.map(|hk| hk.map(f64::from)) else {
                continue;
            };
            let mut row = [h * h, k * k, h * k, 0.0];
            if let Some(lines) = lines {
                row[own] = lines[n].slope;
            }
            for i in 0..size {
                side[i] += row[i] * q / (within * within);
                for j in 0..size {
                    normal[i][j] += row[i] * row[j] / (within * within);
                }
            }
        }
        let scale: [f64; 4] = std::array::from_fn(|i| normal[i][i].sqrt());
        if scale[..size].contains(&0.0) {
            return None;
        }
        for i in 0..size {
            side[i] /= scale[i];
            (0..size).for_each(|j| normal[i][j] /= scale[i] * scale[j]);
        }
        let solved = inverse(&normal, size)?;
        let value = |i: usize| (0..size).map(|j| solved[i][j] * side[j]).sum::<f64>() / scale[i];
        let form = [value(0), value(1), if right { 0.0 } else { value(2) }];
        Some((form, if size > own { value(own) } else { 0.0 }))
    }

    /// The constants refined on the lines in the zone.
    fn refined(&self, zone: Zone) -> Option<Zone> {
        let mut best = zone;
        for wide in [WIDE[1]; 2] {
            let (form, _) = self.fitted(&best, None)?;
            best = self.judged(reduced(form)?, wide)?;
        }
        Some(best)
    }

    /// The zones that two lines span, with the angle from each of the lines.
    fn spanned(&self, [i, j]: [usize; 2], found: &mut Vec<Zone>) {
        for (m, n) in [(1.0, 1.0), (0.25, 1.0), (1.0, 0.25), (0.25, 0.25)] {
            let (a, b) = (m * self.all[i][0], n * self.all[j][0]);
            found.extend(reduced([a, b, 0.0]).and_then(|form| self.judged(form, WIDE[0])));
            for [q, _] in &self.all {
                for (h, k) in [(1.0, 1.0), (1.0, 2.0), (2.0, 1.0)] {
                    let f = (q - h * h * a - k * k * b) / (h * k);
                    if f.abs() < 1.02 * a.min(b) {
                        let form = reduced([a, b, f]);
                        found.extend(form.and_then(|form| self.judged(form, WIDE[0])));
                    }
                }
            }
        }
    }

    fn zones(&self, known: &Among, lines: &[Line], spare: usize) -> Vec<Zone> {
        let mut found = Vec::new();
        for [one, two, angle] in &known.zones {
            let (a, b) = (one.powi(-2), two.powi(-2));
            let f = 2.0 * angle.to_radians().cos() * (a * b).sqrt();
            let f = if (angle - 90.0).abs() < 1.0e-6 {
                0.0
            } else {
                f
            };
            let form = reduced([a, b, f]);
            let own = form.map(|form| {
                let judged = self.judged(form, WIDE[0]);
                let refined = judged.clone().and_then(|zone| self.refined(zone));
                refined.or(judged).unwrap_or_else(|| Zone {
                    form,
                    zero: self.zero,
                    rank: 0.0,
                    lines: vec![None; lines.len()],
                })
            });
            found.extend(own);
        }
        let mut looked = Vec::new();
        for pair in &known.pairs {
            self.spanned(*pair, &mut looked);
        }
        if known.zones.is_empty() && known.pairs.is_empty() {
            let first = (FIRST + spare).min(self.all.len());
            for j in 1..first {
                for i in 0..j {
                    self.spanned([i, j], &mut looked);
                }
            }
        }
        looked.sort_by(|a, b| b.rank.total_cmp(&a.rank));
        let mut all: Vec<Zone> = Vec::new();
        for zone in looked {
            if all.len() >= 4 * USED {
                break;
            }
            if !all.iter().any(|known| known.is_near(&zone)) {
                all.push(zone);
            }
        }
        let refined = all.into_iter().filter_map(|zone| self.refined(zone));
        let mut refined: Vec<Zone> = refined.collect();
        refined.sort_by(|a, b| b.rank.total_cmp(&a.rank));
        for zone in refined {
            if !found.iter().any(|known| known.is_near(&zone)) {
                found.push(zone);
            }
        }
        found.truncate(USED);
        found
    }
}

/// The zones among the lines at each zero shift.
pub(crate) fn all(
    lines: &[Line],
    zeros: &[f64],
    known: &Among,
    spare: usize,
    threads: usize,
) -> Vec<Vec<Zone>> {
    let found = parallel(threads, zeros.len(), |i| {
        Places::new(lines, zeros[i]).zones(known, lines, spare)
    });
    found.into_iter().map(|(_, zones)| zones).collect()
}

/// Adds of the further lines what it takes to have some beside a zone that holds nearly all of
/// the first: they say nothing of the axis across it.
pub(crate) fn reach(
    lines: &mut Vec<Line>,
    rest: Vec<Line>,
    most: f64,
    options: &Options,
    threads: usize,
) {
    let beside = |zone: &Zone| zone.lines.len() - zone.explained();
    let Ok(zones) = zones(lines, options, threads) else {
        return;
    };
    let mut zones = zones.into_iter();
    let Some(mut zone) = zones.find(|zone| zone.rank >= SOUND && beside(zone) < BESIDE) else {
        return;
    };
    let room = (FURTHER - 1) * lines.len();
    for more in rest[..room.min(rest.len())].chunks(BESIDE) {
        lines.extend(more);
        match settled(lines, &zone, most) {
            Some(next) => zone = next,
            None => return,
        }
        if beside(&zone) >= BESIDE {
            return;
        }
    }
}

/// The zone with its zero shift refined too, none if it becomes larger than `most`.
fn settled(lines: &[Line], zone: &Zone, most: f64) -> Option<Zone> {
    let mut best = zone.clone();
    for _ in 0..10 {
        let (form, more) = Places::new(lines, best.zero).fitted(&best, Some(lines))?;
        let zero = best.zero + more;
        if zero.abs() > most {
            return None;
        }
        let next = Places::new(lines, zero).judged(reduced(form)?, WIDE[1])?;
        let same = next.lines == best.lines;
        best = next;
        if same {
            break;
        }
    }
    (best.explained() >= zone.explained()).then_some(best)
}

/// The zones that hold most of the lines, against what chance would do, the best first.
pub fn zones(lines: &[Line], options: &Options, threads: usize) -> Result<Vec<Zone>, IndexError> {
    let (lines, zero) = prepared(lines, options)?;
    let known = options.zones.among(&lines)?;
    let zeros = zeros(&lines, zero);
    let found = all(&lines, &zeros, &known, options.impurities, threads);
    let settle = |zone: Zone| settled(&lines, &zone, zero).unwrap_or(zone);
    let mut found: Vec<Zone> = found.into_iter().flatten().map(settle).collect();
    found.sort_by(|a, b| b.rank.total_cmp(&a.rank));
    let mut told: Vec<Zone> = Vec::new();
    for zone in found {
        if told.len() < USED && !told.iter().any(|known| known.is_near(&zone)) {
            told.push(zone);
        }
    }
    Ok(told)
}

/// What `one` gives for each of `count` numbers, in their order.
fn parallel<T: Send>(
    threads: usize,
    count: usize,
    one: impl Fn(usize) -> T + Sync,
) -> Vec<(usize, T)> {
    let next = AtomicUsize::new(0);
    let work = || {
        let numbers = std::iter::repeat_with(|| next.fetch_add(1, Ordering::Relaxed));
        let numbers = numbers.take_while(|i| *i < count);
        numbers.map(|i| (i, one(i))).collect::<Vec<_>>()
    };
    let mut all: Vec<(usize, T)> = std::thread::scope(|scope| {
        let threads: Vec<_> = (0..threads.max(1)).map(|_| scope.spawn(work)).collect();
        let done = threads.into_iter().map(|own| own.join().unwrap());
        done.flatten().collect()
    });
    all.sort_by_key(|(i, _)| *i);
    all
}

/// The cells of a system in the range of volumes that zones make and that explain the lines.
/// The systems above the orthorhombic one are found as that.
pub fn search(task: &Task<'_>) -> Vec<Cell> {
    let own;
    let (zeros, zones) = match task.zones {
        Some((zeros, zones)) => (zeros, zones),
        None => {
            let zeros = zeros(task.lines, task.rules.zero);
            let known = Among::default();
            let threads = task.control.threads;
            let zones = all(task.lines, &zeros, &known, task.rules.spare, threads);
            own = (zeros, zones);
            (&own.0[..], &own.1[..])
        }
    };
    let most = if task.system == System::Triclinic {
        7
    } else {
        9
    };
    // Two zones that share a wrong third axis can give a sure cell too: all are tried.
    let task = &Task {
        enough: f64::INFINITY,
        ..*task
    };
    let (trial, _) = Trial::new(task, most, None);
    let windows: Vec<Windows> = zeros.iter().map(|zero| Windows::new(task, *zero)).collect();
    let places: Vec<[usize; 2]> = (0..zeros.len())
        .flat_map(|i| (0..zones[i].len()).map(move |j| [i, j]))
        .collect();
    jobs::run(task.control, places.len(), |place, job| {
        let [i, j] = places[place];
        let mut take = |full: [f64; 6]| {
            job.tried += 1;
            if !job.over() {
                trial.take(&task.system.own(&full), zeros[i], &windows[i], job);
            }
        };
        let q: Vec<f64> = (task.lines.iter())
            .map(|line| line.q - line.slope * zeros[i])
            .collect();
        match task.system {
            System::Orthorhombic => beside(&zones[i][j], &q, &mut take),
            System::Monoclinic => {
                along(&zones[i][j], &q, &mut take);
                at_right_angles(&zones[i], j, &q, &mut take);
            }
            _ => with_a_common_row(&zones[i], j, &q, &mut take),
        }
    })
}

/// A zone with two vectors at right angles, and one from a line that is at right angles to both.
fn beside(zone: &Zone, lines: &[f64], take: &mut impl FnMut([f64; 6])) {
    for [a, b] in zone.rectangles() {
        for q in lines {
            for (h, k, l) in indices([0, 0, 1], [2, 2, 2]) {
                let c = (q - h * h * a - k * k * b) / (l * l);
                if c > 0.0 {
                    let mut own = [a, b, c];
                    own.sort_by(f64::total_cmp);
                    let [a, b, c] = own;
                    take([a, b, c, 0.0, 0.0, 0.0]);
                }
            }
        }
    }
}

/// The zone h0l, and b from a line beside it.
fn along(zone: &Zone, lines: &[f64], take: &mut impl FnMut([f64; 6])) {
    let [a, c, e] = zone.form;
    // Without half the places, by a glide plane or a centring, it seems coarser.
    let finer = [
        [a, c, e],
        [0.25 * a, c, 0.5 * e],
        [a, 0.25 * c, 0.5 * e],
        [a, 0.25 * (a + c + e), a + 0.5 * e],
    ];
    for [a, c, e] in finer.into_iter().filter_map(reduced) {
        for q in lines {
            for (h, l, k) in indices([-2, 0, 1], [2, 2, 2]) {
                let b = (q - h * h * a - l * l * c - h * l * e) / (k * k);
                if b > 0.0 {
                    take([a, b, c, 0.0, -e, 0.0]);
                }
            }
        }
    }
}

/// Two zones with two vectors at right angles, one of them b in both, and β from a line.
fn at_right_angles(zones: &[Zone], from: usize, lines: &[f64], take: &mut impl FnMut([f64; 6])) {
    for second in &zones[from + 1..] {
        for one in zones[from].rectangles() {
            for other in second.rectangles() {
                for (i, j) in [(0, 0), (0, 1), (1, 0), (1, 1)] {
                    if (one[i] - other[j]).abs() > SAME * one[i] {
                        continue;
                    }
                    let (a, b, c) = (one[1 - i], 0.5 * (one[i] + other[j]), other[1 - j]);
                    for q in lines {
                        for (h, k, l) in indices([1, 0, 1], [2, 2, 2]) {
                            let e = (q - h * h * a - k * k * b - l * l * c) / (h * l);
                            if let Some([a, c, e]) = reduced([a, c, e]) {
                                take([a, b, c, 0.0, -e, 0.0]);
                            }
                        }
                    }
                }
            }
        }
    }
}

/// Two zones with a common row, and the angle between them from a line.
fn with_a_common_row(zones: &[Zone], from: usize, lines: &[f64], take: &mut impl FnMut([f64; 6])) {
    // A vector of the zone and one that spans it with that: Q of both and what mixes them.
    let rows = |zone: &Zone| {
        let [a, b, f] = zone.form;
        [
            [1, 0, 0, 1],
            [0, 1, 1, 0],
            [1, 1, 0, 1],
            [1, -1, 0, 1],
            [1, 2, 0, 1],
            [1, -2, 0, 1],
            [2, 1, 1, 0],
            [2, -1, 1, 0],
        ]
        .map(|own: [i32; 4]| own.map(f64::from))
        .map(|[h, k, m, n]| {
            [
                h * h * a + k * k * b + h * k * f,
                m * m * a + n * n * b + m * n * f,
                2.0 * (h * m * a + k * n * b) + (h * n + k * m) * f,
            ]
        })
    };
    for second in &zones[from + 1..] {
        for [one, a, e] in rows(&zones[from]) {
            for [other, b, d] in rows(second) {
                if (one - other).abs() > SAME * one {
                    continue;
                }
                let c = 0.5 * (one + other);
                for q in lines {
                    for (l, h, k) in indices([-2, 1, -2], [2, 2, 2]) {
                        if k == 0.0 {
                            continue;
                        }
                        let rest = h * h * a + k * k * b + l * l * c + k * l * d + h * l * e;
                        let own = [a, b, c, d, e, (q - rest) / (h * k)];
                        if let Some(own) = shortest(own).filter(|own| form::cell(*own).is_some()) {
                            take(own);
                        }
                    }
                }
            }
        }
    }
}

/// All three indices from the first to the second ones.
fn indices(from: [i32; 3], to: [i32; 3]) -> impl Iterator<Item = (f64, f64, f64)> {
    let all = (from[0]..=to[0]).flat_map(move |h| {
        (from[1]..=to[1]).flat_map(move |k| (from[2]..=to[2]).map(move |l| (h, k, l)))
    });
    all.map(|(h, k, l)| (f64::from(h), f64::from(k), f64::from(l)))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_odds_are_those_of_poisson() {
        let direct = 1.0 - (-2.0f64).exp() * (1.0 + 2.0 + 2.0);
        assert!((odds(3, 2.0) + direct.ln()).abs() < 1.0e-9);
        assert!(odds(0, 2.0).abs() < 1.0e-12);
    }

    #[test]
    fn a_skew_basis_becomes_a_short_one() {
        let [a, b, f] = reduced([1.0, 2.0 + 9.0 + 3.0 * 0.3, 0.3 + 6.0]).unwrap();
        assert!((a - 1.0).abs() + (b - 2.0).abs() + (f - 0.3).abs() < 1.0e-9);
        let own = [1.0, 2.0, 3.0, 0.4, 0.5, 0.6];
        // The second vector and three times the first.
        let [a, b, c, d, e, f] = own;
        let skew = [a, b + 9.0 * a + 3.0 * f, c, d + 3.0 * e, e, f + 6.0 * a];
        let back = shortest(skew).unwrap();
        assert!((form::volume(back) / form::volume(own) - 1.0).abs() < 1.0e-9);
        for i in 0..6 {
            assert!((back[i].abs() - own[i]).abs() < 1.0e-9, "{back:?}");
        }
    }
}
