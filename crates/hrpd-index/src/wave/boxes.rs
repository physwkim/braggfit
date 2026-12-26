//! Every vector of a stratum, by boxes of its free parameters that are halved as long as they can
//! hold one that explains enough of the lines.

use std::sync::Mutex;
use std::sync::atomic::{AtomicUsize, Ordering};

use super::lattice::Space;
use super::letter::Letters;
use super::zone::{Stratum, Vector};
use super::{Indexed, KEPT, Options, SET, Satellite, Solution, Wave};
use crate::merit::Line;
use crate::solve::{invert, times as product};
use crate::{IndexError, form, refuse};

/// Boxes along a parameter at first. The operations of the zone shift by twelfths.
const FIRST: i32 = 12;
/// Smallest difference counted, over the tolerance: a chance agreement much better than the places
/// are known says nothing for a vector.
const KNOWN: f64 = 0.1;
/// Places of a stratum that are refined.
const REFINED: usize = 200;
/// Logarithm of the odds for free parameters that make them more than chance.
const TOLD: f64 = 7.0;
/// Vectors this near to each other are one.
const SAME: f64 = 1.0e-3;

/// Logarithm of the chance that `n` numbers, each −ln of an even one from 0 to 1, add up to `sum`.
pub fn by_chance(n: usize, sum: f64) -> f64 {
    let (mut term, mut all) = (1.0, 0.0);
    for i in 0..n {
        if i > 0 {
            term *= sum / i as f64;
        }
        all += term;
    }
    f64::min(all.ln() - sum, 0.0)
}

/// A satellite: `hkl` + `order`·k.
#[derive(Clone, Copy)]
struct Place {
    hkl: Vector,
    order: u8,
}

struct Seen {
    line: Line,
    /// √q and the tolerance of it, in Å⁻¹.
    s: f64,
    within: f64,
}

struct Tried {
    stratum: usize,
    k: Vector,
    /// Parameters that were refined.
    free: usize,
    /// Covariances of them.
    spread: Option<Vec<f64>>,
    rank: f64,
    explained: usize,
}

pub struct Hunt<'a> {
    space: &'a Space,
    lines: Vec<Seen>,
    options: &'a Options,
    threads: usize,
    told: &'a (dyn Fn(u64) + Sync),
    stop: &'a (dyn Fn() -> bool + Sync),
    /// Satellites per Å⁻³ of a vector without symmetry.
    dense: f64,
    strata: usize,
    found: Vec<Tried>,
    /// Vectors that were there to be tried, by the number of free parameters: with fractions and
    /// refined.
    trials: [[f64; 2]; 4],
}

/// A satellite with where it is, and which of the lines has it nearest.
type Nearest = Option<(Place, f64)>;

impl<'a> Hunt<'a> {
    pub fn new(
        space: &'a Space,
        lines: &[Line],
        options: &'a Options,
        threads: usize,
        told: &'a (dyn Fn(u64) + Sync),
        stop: &'a (dyn Fn() -> bool + Sync),
    ) -> Result<Self, IndexError> {
        let seen = |line: &Line| {
            let s = line.q.sqrt();
            let within = line.slope.abs() * line.tolerance / (2.0 * s);
            let line = *line;
            Seen { line, s, within }
        };
        let own = Self {
            space,
            lines: lines.iter().map(seen).collect(),
            options,
            threads,
            told,
            stop,
            dense: 4.0 / 3.0
                * std::f64::consts::PI
                * form::volume(space.form)
                * f64::from(options.orders),
            strata: 0,
            found: Vec::new(),
            trials: [[0.0; 2]; 4],
        };
        if form::reach(space.form, own.furthest(&[1.0; 3]).powi(2)).is_none() {
            return refuse("the cell is too large for the places of the lines");
        }
        Ok(own)
    }

    fn last(&self) -> f64 {
        let reached = |own: &Seen| own.s + own.within;
        self.lines.iter().map(reached).fold(0.0, f64::max)
    }

    /// How long an hkl with a satellite up to the last line can be, of a vector k with components
    /// up to `most`.
    fn furthest(&self, most: &Vector) -> f64 {
        let unit = |i| std::array::from_fn(|j| if i == j { most[i] } else { 0.0 });
        let k: f64 = (0..3).map(|i| self.space.length(unit(i))).sum();
        self.last() + f64::from(self.options.orders) * k
    }

    fn places(&self, most: &Vector) -> Vec<Place> {
        let furthest = self.furthest(most);
        // As long as the cell is no longer than what `new` let in, up to the parameters of a
        // stratum along long vectors.
        let [h, k, l] = form::reach(self.space.form, furthest * furthest).unwrap_or([99; 3]);
        let mut all = Vec::new();
        for h in -h..=h {
            for k in -k..=k {
                for l in -l..=l {
                    let hkl = [h, k, l].map(f64::from);
                    if self.space.length(hkl) <= furthest {
                        all.extend((1..=self.options.orders).map(|order| Place { hkl, order }));
                    }
                }
            }
        }
        all
    }

    /// The nearest satellite of every line, and how many different places there are per Å⁻³.
    fn nearest(&self, places: &[Place], k: Vector) -> (Vec<Nearest>, f64) {
        let last = self.last();
        let mut all: Vec<(f64, usize)> = Vec::new();
        for (n, place) in places.iter().enumerate() {
            let s = self.space.length(place.at(k));
            if s <= last * 1.02 && s > 1.0e-6 {
                all.push((s, n));
            }
        }
        all.sort_by(|a, b| a.0.total_cmp(&b.0));
        let mut different = 0;
        let mut before = 0.0;
        for (s, _) in &all {
            if s - before > 1.0e-6 {
                different += 1;
                before = *s;
            }
        }
        let nearest = self.lines.iter().map(|own| {
            let next = all.partition_point(|(s, _)| *s < own.s);
            let beside = [next.checked_sub(1), Some(next)].into_iter().flatten();
            let beside = beside.filter_map(|i| all.get(i));
            // Of one place the lowest order names it.
            let near = beside.min_by(|a, b| {
                let off = |s: f64| (s - own.s).abs();
                off(a.0).total_cmp(&off(b.0))
            })?;
            let equal = all.iter().filter(|other| (other.0 - near.0).abs() < 1.0e-6);
            let order = |own: &&(f64, usize)| {
                let place = places[own.1];
                let down = place.hkl.iter().filter(|x| **x < 0.0).count();
                (place.order, down, own.1)
            };
            let first = equal.min_by_key(order).unwrap_or(near);
            Some((places[first.1], near.0))
        });
        let dense = f64::from(different.max(1)) / (last * 1.02).powi(3);
        (nearest.collect(), dense)
    }

    /// What a line at `s` says for a vector that has a satellite `off` it, with `dense` of them.
    fn says(own: &Seen, off: f64, dense: f64) -> f64 {
        let expected = 2.0 * off * 3.0 * dense * own.s * own.s;
        -own.line.weight * (-(-expected).exp_m1()).ln()
    }

    /// −ln of the chance that a vector with so many free parameters does as well, and how many
    /// lines this one explains.
    fn judge(&self, nearest: &[Nearest], dense: f64, free: usize) -> (f64, usize) {
        let mut said: Vec<f64> = (self.lines.iter().zip(nearest))
            .map(|(own, near)| match near {
                Some((_, s)) if (s - own.s).abs() <= own.within => {
                    let off = (s - own.s).abs().max(KNOWN * own.within);
                    Self::says(own, off, dense).max(f64::MIN_POSITIVE)
                }
                _ => 0.0,
            })
            .collect();
        let explained = said.iter().filter(|x| **x > 0.0).count();
        if said.len() <= free {
            return (0.0, explained);
        }
        // As many lines as there are free parameters can be met by any vector.
        said.sort_by(|a, b| b.total_cmp(a));
        let sum = said[free..].iter().sum();
        (-by_chance(said.len() - free, sum), explained)
    }

    fn enough(&self) -> usize {
        let lines = self.lines.len();
        (lines - self.options.left(lines).min(lines - 1)).max(1)
    }

    pub fn stratum(&mut self, own: &Stratum) {
        let number = self.strata;
        self.strata += 1;
        if (self.stop)() {
            return;
        }
        let free = own.along.len();
        let at = own.at();
        let most = std::array::from_fn(|i| {
            at[i]
                + (own.along.iter())
                    .map(|v| f64::from(v[i].abs()))
                    .sum::<f64>()
        });
        let places = self.places(&most);
        let folds = own.folds(&self.space.operations);
        let add = |hunt: &mut Self, k, spread, free| {
            let (nearest, dense) = hunt.nearest(&places, k);
            let (rank, explained) = hunt.judge(&nearest, dense, free);
            hunt.found.push(Tried {
                stratum: number,
                k,
                free,
                spread,
                rank,
                explained,
            });
        };
        let fractions = fractions();
        let count = fractions.len().pow(free as u32);
        self.trials[free][0] += (count as f64 / folds.len() as f64).max(1.0);
        for n in 0..count {
            if n % 256 == 0 && (self.stop)() {
                return;
            }
            let own_u = |j: usize| fractions[n / fractions.len().pow(j as u32) % fractions.len()];
            let u: Vec<f64> = (0..free).map(own_u).collect();
            add(self, own.vector(&u), None, 0);
            if self.found.len() > 4 * REFINED {
                self.trim();
            }
        }
        (self.told)(count as u64);
        if free == 0 || self.options.commensurate {
            return;
        }
        let boxes = Boxes::new(self, own, &folds);
        let trials = boxes.trials;
        let middles = boxes.run(&places);
        self.trials[free][1] += trials;
        for u in middles {
            let (k, spread) = self.refined(own, &places, u);
            add(self, k, spread, free);
        }
    }

    fn trim(&mut self) {
        let worth = |own: &Tried| own.rank;
        self.found.sort_by(|a, b| worth(b).total_cmp(&worth(a)));
        self.found.truncate(2 * REFINED);
    }

    /// The free parameters from the lines that are near, by least squares.
    fn refined(
        &self,
        own: &Stratum,
        places: &[Place],
        mut u: Vec<f64>,
    ) -> (Vector, Option<Vec<f64>>) {
        let free = u.len();
        let axes: Vec<Vector> = (own.along.iter())
            .map(|v| self.space.straight(v.map(f64::from)))
            .collect();
        let mut spread = None;
        for round in 0..12 {
            let k = own.vector(&u);
            let near = if round < 3 { 2.0 } else { 1.0 };
            let mut normal = vec![0.0; free * free];
            let mut right = vec![0.0; free];
            let (mut squares, mut met) = (0.0, 0);
            for (line, nearest) in self.lines.iter().zip(self.nearest(places, k).0) {
                let Some((place, s)) = nearest else { continue };
                let off = (line.s - s) / line.within;
                if off.abs() > near {
                    continue;
                }
                let to = self.space.straight(place.at(k));
                let by: Vec<f64> = (axes.iter())
                    .map(|axis| {
                        let along: f64 = (0..3).map(|i| axis[i] * to[i]).sum();
                        f64::from(place.order) * along / s / line.within
                    })
                    .collect();
                met += 1;
                squares += off * off;
                for a in 0..free {
                    right[a] += by[a] * off;
                    for b in 0..free {
                        normal[a * free + b] += by[a] * by[b];
                    }
                }
            }
            let Some(inverse) = invert(&normal, free) else {
                return (k, None);
            };
            let step = product(&inverse, &right);
            for (u, step) in u.iter_mut().zip(&step) {
                *u += step.clamp(-0.02, 0.02);
            }
            let scatter = (met > free).then(|| squares / (met - free) as f64);
            spread = scatter.map(|by| inverse.iter().map(|x| x * by).collect());
            if round >= 3 && step.iter().all(|x| x.abs() < 1.0e-9) {
                break;
            }
        }
        (own.vector(&u), spread)
    }

    /// Leaves out the vectors that were not refined where the lines tell a refined one beside
    /// them apart, which then stands in their place.
    fn settle(&self, kept: &mut Vec<Tried>) {
        let widest = self.lines.iter().map(|own| own.within).fold(0.0, f64::max);
        let (refined, other): (Vec<usize>, Vec<usize>) =
            (0..kept.len()).partition(|i| kept[*i].free > 0);
        let mut out = Vec::new();
        for n in other {
            let better = refined.iter().find(|i| {
                let own = &kept[**i];
                self.space.apart(own.k, kept[n].k) < 4.0 * widest && self.tells(own, &kept[n])
            });
            if let Some(better) = better {
                kept[*better].rank = kept[*better].rank.max(kept[n].rank);
                out.push(n);
            }
        }
        for n in out.into_iter().rev() {
            kept.remove(n);
        }
        kept.sort_by(|a, b| b.rank.total_cmp(&a.rank));
    }

    /// Whether the scatter of the lines about a refined vector is so much less than about another
    /// that its free parameters are not chance.
    fn tells(&self, refined: &Tried, other: &Tried) -> bool {
        let offs = |k: Vector| {
            let nearest = self.nearest(&self.places(&k.map(f64::abs)), k).0;
            let offs = self.lines.iter().zip(nearest);
            offs.map(|(own, near)| near.map_or(f64::INFINITY, |(_, s)| (own.s - s) / own.within))
                .collect::<Vec<f64>>()
        };
        let [own, other] = [refined, other].map(|tried| offs(self.space.near(tried.k).own));
        let (mut squares, mut n) = ([0.0; 2], 0);
        for (own, other) in own.iter().zip(other).filter(|(own, _)| own.abs() <= 1.0) {
            squares[0] += own * own;
            squares[1] += other * other;
            n += 1;
        }
        let left = n - refined.free.min(n);
        0.5 * left as f64 * (squares[1] / squares[0]).ln() > TOLD
    }

    fn satellite(&self, line: &Seen, near: Nearest, wave: usize) -> Satellite {
        let near = near.filter(|(_, s)| (s - line.s).abs() <= line.within);
        Satellite {
            place: line.line.place,
            of: near.map(|(place, s)| Indexed {
                wave,
                order: place.order,
                hkl: self.space.whole(place.hkl),
                difference: (line.line.q - s * s) / line.line.slope,
            }),
        }
    }

    /// The sets of points that explain `share` percent of the lines, of the smallest size that has
    /// any, the best first.
    pub fn sets(&self, strata: &[Stratum], letters: &Letters, share: f64) -> Vec<Solution> {
        let points = strata.iter().filter(|own| own.along.is_empty());
        let points: Vec<_> = points
            .map(|own| {
                let near = self.space.near(own.at());
                let k = near.own;
                let (nearest, dense) = self.nearest(&self.places(&k.map(f64::abs)), k);
                let wave = Wave::new(self.space, letters, &near, own, None);
                (wave, nearest, dense)
            })
            .collect();
        for size in 1..=SET.min(points.len()) {
            let sets: Vec<usize> = (0..1_usize << points.len())
                .filter(|set| set.count_ones() as usize == size)
                .collect();
            (self.told)(sets.len() as u64);
            let made = sets.iter().filter_map(|set| {
                let own = points.iter().enumerate();
                let own = own.filter(|(i, _)| set >> i & 1 == 1).map(|(_, own)| own);
                let own: Vec<_> = own.collect();
                let (nearest, of): (Vec<Nearest>, Vec<usize>) = (self.lines.iter().enumerate())
                    .map(|(n, line)| {
                        let off =
                            |at: &Nearest| at.map_or(f64::INFINITY, |(_, s)| (s - line.s).abs());
                        let all = own.iter().enumerate().map(|(wave, own)| (own.1[n], wave));
                        all.min_by(|a, b| off(&a.0).total_cmp(&off(&b.0)))
                            .unwrap_or((None, 0))
                    })
                    .unzip();
                let dense = own.iter().map(|own| own.2).sum();
                let (rank, explained) = self.judge(&nearest, dense, 0);
                let lines = self.lines.iter().zip(nearest).zip(of);
                (100.0 * explained as f64 >= share * self.lines.len() as f64).then(|| Solution {
                    waves: own.iter().map(|own| own.0.clone()).collect(),
                    alike: Vec::new(),
                    explained,
                    rank: rank - (sets.len() as f64).ln(),
                    lines: lines
                        .map(|((line, near), wave)| self.satellite(line, near, wave))
                        .collect(),
                })
            });
            let mut made: Vec<Solution> = made.collect();
            if !made.is_empty() {
                made.sort_by(|a, b| b.rank.total_cmp(&a.rank));
                made.truncate(KEPT);
                return made;
            }
        }
        Vec::new()
    }

    /// The best first, each vector once.
    pub fn solutions(mut self, strata: &[Stratum], letters: &Letters) -> Vec<Solution> {
        let trials = self.trials;
        for own in &mut self.found {
            let refined = usize::from(own.free > 0);
            let free = strata[own.stratum].along.len();
            own.rank -= trials[free][refined].max(1.0).ln();
        }
        self.found.sort_by(|a, b| b.rank.total_cmp(&a.rank));
        let enough = self.enough();
        let mut kept: Vec<Tried> = Vec::new();
        for own in std::mem::take(&mut self.found) {
            // A second vector is looked for beside a point that explains some of the lines.
            let point = strata[own.stratum].along.is_empty();
            let least = if point { enough.min(2) } else { enough };
            let known = |other: &Tried| self.space.same(own.k, other.k, SAME);
            if own.explained >= least && !kept.iter().any(known) {
                kept.push(own);
            }
            if kept.len() == 3 * KEPT {
                break;
            }
        }
        self.settle(&mut kept);
        let made = kept.iter().map(|own| {
            let stratum = &strata[own.stratum];
            let near = self.space.near(own.k);
            let esd = own.spread.as_ref();
            let esd = esd.map(|of| self.space.esd(&near, stratum, of));
            let k = near.own;
            let most = k.map(f64::abs);
            let nearest = self.nearest(&self.places(&most), k).0;
            let lines = self.lines.iter().zip(nearest);
            let lines = lines.map(|(line, near)| self.satellite(line, near, 0));
            Solution {
                waves: vec![Wave::new(self.space, letters, &near, stratum, esd)],
                alike: Vec::new(),
                explained: own.explained,
                rank: own.rank,
                lines: lines.collect(),
            }
        });
        let mut all: Vec<Solution> = Vec::new();
        for own in made {
            let alike = |other: &&mut Solution| {
                let mut lines = own.lines.iter().zip(&other.lines).zip(&self.lines);
                lines.all(|((a, b), line)| match (a.of, b.of) {
                    (Some(a), Some(b)) => {
                        (a.difference - b.difference).abs() < 1.0e-3 * line.line.tolerance
                    }
                    (a, b) => a.is_none() && b.is_none(),
                })
            };
            match all.iter_mut().find(alike) {
                Some(other) => other.alike.push(own.waves[0].k),
                None => all.push(own),
            }
        }
        all.truncate(KEPT);
        all
    }
}

impl Place {
    fn at(&self, k: Vector) -> Vector {
        std::array::from_fn(|i| self.hkl[i] + f64::from(self.order) * k[i])
    }
}

fn fractions() -> Vec<f64> {
    let mut all: Vec<f64> = (1..=Options::DENOMINATOR)
        .flat_map(|below| (0..below).map(move |above| f64::from(above) / f64::from(below)))
        .collect();
    all.sort_by(f64::total_cmp);
    all.dedup_by(|a, b| (*a - *b).abs() < 1.0e-9);
    all
}

struct Boxes<'a, 'b> {
    hunt: &'a Hunt<'b>,
    own: &'a Stratum,
    /// Along the parameters, in Å⁻¹.
    axes: Vec<Vector>,
    first: Vec<Vec<i32>>,
    /// Boxes are halved down to this radius, in Å⁻¹.
    fine: f64,
    enough: usize,
    trials: f64,
}

fn by_place(one: &[f64], other: &[f64]) -> std::cmp::Ordering {
    let mut each = one.iter().zip(other).map(|(a, b)| a.total_cmp(b));
    each.find(|order| order.is_ne())
        .unwrap_or(one.len().cmp(&other.len()))
}

struct Best(Vec<(f64, Vec<f64>)>);

impl Best {
    fn add(&mut self, said: f64, u: Vec<f64>) {
        self.0.push((said, u));
        if self.0.len() >= 2 * REFINED {
            self.trim();
        }
    }

    fn trim(&mut self) {
        // Which of equal ones stay must not depend on the threads that found them.
        self.0
            .sort_by(|a, b| b.0.total_cmp(&a.0).then_with(|| by_place(&a.1, &b.1)));
        self.0.truncate(REFINED);
    }
}

impl<'a, 'b> Boxes<'a, 'b> {
    fn new(hunt: &'a Hunt<'b>, own: &'a Stratum, folds: &[(Vec<Vec<i32>>, Vec<f64>)]) -> Self {
        let free = own.along.len();
        let mut first = Vec::new();
        for n in 0..FIRST.pow(free as u32) {
            let index: Vec<i32> = (0..free as u32).map(|j| n / FIRST.pow(j) % FIRST).collect();
            // Of the boxes that the operations take into each other the first; those that would
            // cut a box are not used.
            let least = folds.iter().all(|(by, shift)| {
                let straight = |row: &Vec<i32>| row.iter().map(|x| x.abs()).sum::<i32>() == 1;
                if !by.iter().all(straight) {
                    return true;
                }
                let to = by.iter().zip(shift).map(|(row, shift)| {
                    let middle = (0..free).map(|j| f64::from(row[j]) * (f64::from(index[j]) + 0.5));
                    let at = middle.sum::<f64>() + shift * f64::from(FIRST);
                    (at.floor() as i32).rem_euclid(FIRST)
                });
                index <= to.collect()
            });
            if least {
                first.push(index);
            }
        }
        let axes: Vec<Vector> = (own.along.iter())
            .map(|v| hunt.space.straight(v.map(f64::from)))
            .collect();
        let within = hunt.lines.iter().map(|own| own.within);
        let fine = within.fold(f64::INFINITY, f64::min) / f64::from(hunt.options.orders);
        let length = |v: &Vector| v.iter().map(|x| x * x).sum::<f64>().sqrt();
        let along = axes.iter().map(|v| (length(v) / (2.0 * fine)).max(1.0));
        let trials = (along.product::<f64>() / folds.len() as f64).max(1.0);
        let enough = hunt.enough();
        Self {
            hunt,
            own,
            axes,
            first,
            fine,
            enough,
            trials,
        }
    }

    fn radius(&self, half: &[f64]) -> f64 {
        let corners = (0..1 << (half.len() - 1)).map(|signs: usize| {
            let mut sum = [0.0; 3];
            for (j, (axis, half)) in self.axes.iter().zip(half).enumerate() {
                let sign = if signs >> j & 1 == 1 { -1.0 } else { 1.0 };
                for i in 0..3 {
                    sum[i] += sign * half * axis[i];
                }
            }
            sum.iter().map(|x| x * x).sum::<f64>().sqrt()
        });
        corners.fold(0.0, f64::max)
    }

    /// The middles of the best of the last boxes.
    fn run(&self, places: &[Place]) -> Vec<Vec<f64>> {
        let next = AtomicUsize::new(0);
        let all = Mutex::new(Best(Vec::new()));
        std::thread::scope(|scope| {
            for _ in 0..self.hunt.threads {
                scope.spawn(|| {
                    let mut best = Best(Vec::new());
                    let mut tried = 0;
                    while let Some(index) = self.first.get(next.fetch_add(1, Ordering::Relaxed)) {
                        let half = 0.5 / f64::from(FIRST);
                        let middle = index.iter().map(|i| (2 * i + 1) as f64 * half).collect();
                        let half = vec![half; index.len()];
                        self.halve(middle, half, places, &mut best, &mut tried);
                        (self.hunt.told)(std::mem::take(&mut tried));
                    }
                    let mut all = all.lock().unwrap_or_else(|error| error.into_inner());
                    for (said, u) in best.0 {
                        all.add(said, u);
                    }
                });
            }
        });
        let mut all = all.into_inner().unwrap_or_else(|error| error.into_inner());
        all.trim();
        all.0.into_iter().map(|own| own.1).collect()
    }

    fn halve(
        &self,
        middle: Vec<f64>,
        half: Vec<f64>,
        places: &[Place],
        best: &mut Best,
        tried: &mut u64,
    ) {
        if (self.hunt.stop)() {
            return;
        }
        *tried += 1;
        let lines = &self.hunt.lines;
        let k = self.own.vector(&middle);
        let radius = self.radius(&half);
        let last = radius <= self.fine;
        let mut met = 0_u64;
        let mut off = vec![f64::INFINITY; if last { lines.len() } else { 0 }];
        let mut left = Vec::new();
        for place in places {
            let s = self.hunt.space.length(place.at(k));
            let reach = radius * f64::from(place.order);
            let mut any = false;
            for (n, line) in lines.iter().enumerate() {
                let apart = (s - line.s).abs();
                if apart <= reach + line.within {
                    any = true;
                    met |= 1 << n;
                    if last {
                        off[n] = off[n].min(apart);
                    }
                }
            }
            if any && !last {
                left.push(*place);
            }
        }
        if (met.count_ones() as usize) < self.enough {
            return;
        }
        if last {
            let dense = self.hunt.dense;
            let says = lines.iter().zip(&off).filter(|(_, off)| off.is_finite());
            let says = says.map(|(own, off)| Hunt::says(own, off.max(0.5 * own.within), dense));
            best.add(says.sum(), middle);
            return;
        }
        let long = |j: &usize| {
            let square: f64 = self.axes[*j].iter().map(|x| x * x).sum();
            square.sqrt() * half[*j]
        };
        let along = (0..half.len()).max_by(|a, b| long(a).total_cmp(&long(b)));
        let along = along.unwrap_or(0);
        let mut half = half;
        half[along] *= 0.5;
        for sign in [-1.0, 1.0] {
            let mut middle = middle.clone();
            middle[along] += sign * half[along];
            self.halve(middle, half.clone(), &left, best, tried);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::{Best, REFINED};

    #[test]
    fn which_of_equal_ones_stay_does_not_depend_on_their_order() {
        let of = |places: &mut dyn Iterator<Item = usize>| {
            let mut best = Best(Vec::new());
            places.for_each(|n| best.add(1.0, vec![n as f64]));
            best.trim();
            best.0
        };
        let up = of(&mut (0..3 * REFINED));
        assert_eq!(up.len(), REFINED);
        assert_eq!(up, of(&mut (0..3 * REFINED).rev()));
    }
}
