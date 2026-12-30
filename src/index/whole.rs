//! A whole pattern as the sum of the reflections of a cell: their places from the cell, one width
//! and shape that change slowly along the pattern, and areas that are free but not negative, as
//! of Pawley, J. Appl. Cryst. 14 (1981) 357. Areas enter linearly, so a group with fewer
//! reflections is one more solution of the same equations, and compares at no cost.

use crate::index::form::{Hkl, Lattice, System, inverse, volume};
use crate::index::merit::{Line, coincide, follow, kinds};
use crate::index::peaks::{Data, Peak, Wavelengths, profile};
use crate::index::solve::{invert, times};
use crate::index::{IndexError, form, refuse};

/// How far a reflection reaches, in widths.
/// How far a peak goes, in units of its width.
pub const REACH: f64 = 12.0;
const BACKGROUND: usize = 10;
const STEPS: usize = 20;
/// Of the logarithm of the width, of η and of the skew.
const SHAPE: [usize; 3] = [3, 2, 1];
/// By how much one line may differ from the others: its place and width in widths, η and skew.
const OWN_SHAPE: f64 = 0.2;

/// What is fitted.
#[derive(Clone, Copy)]
pub struct Whole<'a> {
    pub data: Data<'a>,
    pub wavelengths: &'a Wavelengths,
    /// Those that reach into the range, by rising 1/d², with a line for each.
    pub peaks: &'a [&'a Peak],
    pub lines: &'a [Line],
    /// Places of those that are known to belong to something else.
    pub aside: &'a [f64],
    /// Where a spacing (Å) stands with the shifts that the pattern has already.
    pub place: &'a (dyn Fn(f64) -> f64 + Sync),
}

#[derive(Clone, Debug)]
pub struct Reflection {
    /// All kinds that the symmetry of the lattice gives this spacing.
    pub hkls: Vec<Hkl>,
    pub place: f64,
    pub width: f64,
    pub height: f64,
}

/// The pattern with all reflections of a lattice.
#[derive(Clone, Debug)]
pub struct Decomposed {
    pub cell: [f64; 6],
    /// What to take off the places.
    pub zero: f64,
    pub reflections: Vec<Reflection>,
    /// Peaks that the cell does not explain. Each is fitted at the place where it was found.
    pub foreign: Vec<f64>,
    pub points: usize,
    /// Of the residuals over their uncertainties.
    pub squares: f64,
    pub rwp: f64,
    /// Over how many points a residual goes on: 1 for scatter alone, more where the shape does
    /// not fit. Squares over N points weigh as much as N over this of independent ones.
    pub correlation: f64,
    equations: Equations,
    /// Those with the shape of each line free within [`OWN_SHAPE`].
    loose: Loose,
}

/// After the heights of the lines there is one unknown for each change of the shape of one.
#[derive(Clone, Debug)]
struct Loose {
    equations: Equations,
    /// The line that each change belongs to.
    of: Vec<usize>,
    /// Squares left with all lines.
    squares: f64,
}

/// Of the heights, with the background solved for.
#[derive(Clone, Debug)]
struct Equations {
    size: usize,
    /// Squares that are not worth another step.
    settled: f64,
    matrix: Vec<f64>,
    right: Vec<f64>,
    /// Squares left with the background alone.
    without: f64,
    /// The heights that solve them.
    solved: Vec<f64>,
}

impl Equations {
    /// The heights, none negative, of those columns that `present` has, by coordinate descent
    /// from `start`: of columns that hardly differ it settles the sum, and no pivot vanishes.
    /// Unknowns from `signed` on may be negative.
    fn solve(
        &self,
        start: &[f64],
        signed: usize,
        present: &dyn Fn(usize) -> bool,
    ) -> (Vec<f64>, f64) {
        const SWEEPS: usize = 5_000;
        let n = self.size;
        let columns: Vec<usize> = (0..n)
            .filter(|&i| present(i) && self.matrix[i * n + i] > 0.0)
            .collect();
        let mut heights = vec![0.0; n];
        let mut pull = self.right.clone();
        let mut change = |i: usize, by: f64, pull: &mut [f64]| {
            heights[i] += by;
            for (pull, own) in pull.iter_mut().zip(&self.matrix[i * n..(i + 1) * n]) {
                *pull -= own * by;
            }
        };
        for &i in &columns {
            change(i, start[i], &mut pull);
        }
        let mut now = start.to_vec();
        for _ in 0..SWEEPS {
            let mut gained = 0.0;
            for &i in &columns {
                let own = self.matrix[i * n + i];
                let new = now[i] + pull[i] / own;
                let new = if i < signed { new.max(0.0) } else { new };
                let by = new - now[i];
                let gain = by * by * own;
                if gain > self.settled / n as f64 {
                    gained += gain;
                    now[i] = new;
                    change(i, by, &mut pull);
                }
            }
            if gained < self.settled {
                break;
            }
        }
        let gain: f64 = (columns.iter())
            .map(|&i| heights[i] * (self.right[i] + pull[i]))
            .sum();
        (heights, self.without - gain)
    }
}

/// A column over the points from `first`, each over its uncertainty.
struct Column {
    first: usize,
    values: Vec<f64>,
}

impl Column {
    fn dot(&self, other: &Self) -> f64 {
        let first = self.first.max(other.first);
        let own = self.values.iter().skip(first - self.first);
        own.zip(other.values.iter().skip(first - other.first))
            .map(|(a, b)| a * b)
            .sum()
    }

    fn times(&self, values: &[f64]) -> f64 {
        let own = values.iter().skip(self.first).zip(&self.values);
        own.map(|(a, b)| a * b).sum()
    }
}

struct Fit<'a> {
    whole: &'a Whole<'a>,
    kind: (System, Lattice),
    /// Counts and what multiplies them, 1/σ.
    counts: Vec<f64>,
    weights: Vec<f64>,
    background: Vec<Column>,
    /// (BᵀB)⁻¹ of the background.
    inverse: Vec<f64>,
    hkls: Vec<Vec<Hkl>>,
    foreign: Vec<f64>,
}

/// The parameters that enter in no linear way: the form of the cell, the zero shift, the shape.
#[derive(Clone)]
struct Bent {
    own: [f64; 6],
    zero: f64,
    shape: Vec<f64>,
}

impl Fit<'_> {
    fn along(&self, place: f64) -> f64 {
        let places = self.whole.data.places;
        let [low, high] = [places[0], places[places.len() - 1]];
        2.0 * (place - low) / (high - low) - 1.0
    }

    /// The reflection of height 1.
    fn reflection(&self, bent: &Bent, hkl: Hkl) -> Peak {
        let (system, _) = self.kind;
        let q = form::at(&system.row(hkl), &bent.own);
        self.peak(
            bent,
            (self.whole.place)(q.max(1.0e-12).sqrt().recip()) + bent.zero,
        )
    }

    fn peak(&self, bent: &Bent, at: f64) -> Peak {
        let (width, rest) = bent.shape.split_at(SHAPE[0]);
        let (eta, skew) = rest.split_at(SHAPE[1]);
        let t = self.along(at);
        let of = |list: &[f64]| list.iter().rev().fold(0.0, |sum, own| sum * t + own);
        Peak {
            at,
            height: 1.0,
            fwhm: of(width).exp(),
            eta: of(eta).clamp(0.0, 1.0),
            skew: of(skew).clamp(-0.8, 0.8),
            ..Peak::default()
        }
    }

    fn column(&self, peak: &Peak) -> Column {
        let places = self.whole.data.places;
        let lines = self.whole.wavelengths.lines(peak.at);
        let ends = lines.fold([peak.at; 2], |ends, [at, ..]| {
            [ends[0].min(at), ends[1].max(at)]
        });
        let around = REACH * peak.fwhm;
        let first = places.partition_point(|x| *x < ends[0] - around);
        let last = places.partition_point(|x| *x <= ends[1] + around);
        let own = |i: usize| profile(peak, self.whole.wavelengths, places[i]) * self.weights[i];
        Column {
            first,
            values: (first..last).map(own).collect(),
        }
    }

    fn columns(&self, bent: &Bent) -> Vec<Column> {
        let own = self
            .hkls
            .iter()
            .map(|hkl| self.column(&self.reflection(bent, hkl[0])));
        // With a shape of its own a cell would gain by each strong peak that it does not explain.
        let foreign = self
            .foreign
            .iter()
            .map(|at| self.column(&self.peak(bent, *at)));
        own.chain(foreign).collect()
    }

    fn equations(&self, columns: &[Column]) -> Equations {
        let n = columns.len();
        let terms = self.background.len();
        let beside: Vec<Vec<f64>> = (columns.iter())
            .map(|own| self.background.iter().map(|term| term.dot(own)).collect())
            .collect();
        let of_counts: Vec<f64> = (self.background.iter())
            .map(|term| term.times(&self.counts))
            .collect();
        let solved = times(&self.inverse, &of_counts);
        let dot = |a: &[f64], b: &[f64]| -> f64 { a.iter().zip(b).map(|(a, b)| a * b).sum() };
        let total: f64 = self.counts.iter().map(|own| own * own).sum();
        let mut matrix = vec![0.0; n * n];
        let mut right = vec![0.0; n];
        for i in 0..n {
            let taken = times(&self.inverse, &beside[i]);
            debug_assert_eq!(taken.len(), terms);
            right[i] = columns[i].times(&self.counts) - dot(&beside[i], &solved);
            for j in i..n {
                let own = columns[i].dot(&columns[j]) - dot(&taken, &beside[j]);
                matrix[i * n + j] = own;
                matrix[j * n + i] = own;
            }
        }
        Equations {
            size: n,
            settled: 1.0e-5,
            matrix,
            right,
            without: total - dot(&solved, &of_counts),
            solved: vec![0.0; n],
        }
    }

    /// The changes of the lines that would show, in units of what is allowed.
    fn loose(&self, bent: &Bent, mut columns: Vec<Column>, heights: &[f64], of_one: f64) -> Loose {
        let own = (self.hkls.iter()).map(|hkl| self.reflection(bent, hkl[0]));
        let foreign = self.foreign.iter().map(|at| self.peak(bent, *at));
        let peaks: Vec<Peak> = own.chain(foreign).collect();
        let changes: [fn(&mut Peak, f64); 4] = [
            |own, by| own.at += by * own.fwhm,
            |own, by| own.fwhm *= 1.0 + by,
            |own, by| own.eta += by,
            |own, by| own.skew += by,
        ];
        let mut of = Vec::new();
        for (i, (peak, height)) in peaks.iter().zip(heights).enumerate() {
            for change in changes {
                const BY: f64 = 1.0e-3;
                let [up, down] = [BY, -BY].map(|by| {
                    let mut moved = peak.clone();
                    change(&mut moved, by);
                    self.column(&moved)
                });
                let first = up.first.min(down.first);
                let last = (up.first + up.values.len()).max(down.first + down.values.len());
                let mut slope = vec![0.0; last - first];
                for (own, sign) in [(&up, 1.0), (&down, -1.0)] {
                    let by = sign * height * OWN_SHAPE / (2.0 * BY);
                    for (slope, own) in slope[own.first - first..].iter_mut().zip(&own.values) {
                        *slope += by * own;
                    }
                }
                let slope = Column {
                    first,
                    values: slope,
                };
                if slope.dot(&slope) > of_one {
                    columns.push(slope);
                    of.push(i);
                }
            }
        }
        let mut equations = self.equations(&columns);
        let n = equations.size;
        equations.settled = 1.0e-4 * of_one;
        for i in peaks.len()..n {
            equations.matrix[i * n + i] += of_one;
        }
        let mut start = heights.to_vec();
        start.resize(n, 0.0);
        let (solved, squares) = equations.solve(&start, peaks.len(), &|_| true);
        equations.solved = solved;
        Loose {
            equations,
            of,
            squares,
        }
    }

    /// What the heights leave of the counts, with the background that goes with them.
    fn left(&self, columns: &[Column], heights: &[f64]) -> Vec<f64> {
        let mut left = self.counts.clone();
        for (own, height) in columns.iter().zip(heights) {
            take(&mut left, own, *height);
        }
        let of_left: Vec<f64> = self
            .background
            .iter()
            .map(|term| term.times(&left))
            .collect();
        for (term, height) in self.background.iter().zip(times(&self.inverse, &of_left)) {
            take(&mut left, term, height);
        }
        left
    }

    /// The step of the parameters that are not linear, with heights and background free beside
    /// them (Kaufman, BIT 15 (1975) 49).
    fn step(&self, bent: &Bent, columns: &[Column], heights: &[f64], damping: f64) -> Option<Bent> {
        let left = self.left(columns, heights);
        let size = self.kind.0.size();
        let count = size + 1 + bent.shape.len();
        let moved = |i: usize, by: f64| {
            let mut moved = bent.clone();
            match i {
                i if i < size => moved.own[i] += by,
                i if i == size => moved.zero += by,
                i => moved.shape[i - size - 1] += by,
            }
            moved
        };
        let by = |i: usize| match i {
            i if i < size => 1.0e-6 * bent.own.iter().fold(0.0_f64, |m, own| m.max(own.abs())),
            i if i == size => 1.0e-3 * bent.shape[0].exp(),
            _ => 1.0e-3,
        };
        let active: Vec<usize> = (0..self.hkls.len()).filter(|&i| heights[i] > 0.0).collect();
        let slopes = (0..count).map(|k| {
            let by = by(k);
            let (up, down) = (moved(k, by), moved(k, -by));
            let mut slope = vec![0.0; self.counts.len()];
            for &i in &active {
                let height = heights[i] / (2.0 * by);
                take(
                    &mut slope,
                    &self.column(&self.reflection(&up, self.hkls[i][0])),
                    -height,
                );
                take(
                    &mut slope,
                    &self.column(&self.reflection(&down, self.hkls[i][0])),
                    height,
                );
            }
            Column {
                first: 0,
                values: slope,
            }
        });
        let slopes: Vec<Column> = slopes.collect();
        let fixed = (active.iter().map(|&i| &columns[i])).chain(&self.background);
        let all: Vec<&Column> = slopes.iter().chain(fixed).collect();
        let n = all.len();
        let mut matrix = vec![0.0; n * n];
        for i in 0..n {
            for j in i..n {
                let own = all[i].dot(all[j]);
                matrix[i * n + j] = own;
                matrix[j * n + i] = own;
            }
            let ridge = if i < count { damping } else { 1.0e-8 };
            matrix[i * n + i] = matrix[i * n + i] * (1.0 + ridge) + 1.0e-12;
        }
        let right: Vec<f64> = all.iter().map(|own| own.times(&left)).collect();
        let step = times(&invert(&matrix, n)?, &right);
        let mut new = bent.clone();
        for (own, by) in new.own.iter_mut().zip(&step[..size]) {
            *own += by;
        }
        new.zero += step[size];
        for (own, by) in new.shape.iter_mut().zip(&step[size + 1..count]) {
            *own += by.clamp(-0.3, 0.3);
        }
        Some(new)
    }
}

fn take(from: &mut [f64], column: &Column, height: f64) {
    for (from, own) in from.iter_mut().skip(column.first).zip(&column.values) {
        *from -= own * height;
    }
}

/// A polynomial through values that may have strays among them.
fn smooth(points: &[[f64; 2]], terms: usize) -> Vec<f64> {
    let mut solved = vec![0.0; terms];
    let mut values: Vec<f64> = points.iter().map(|own| own[1]).collect();
    values.sort_by(f64::total_cmp);
    solved[0] = values.get(values.len() / 2).copied().unwrap_or(0.0);
    let terms = terms.min(points.len() / 4).max(1);
    for _ in 0..10 {
        let off =
            |[t, value]: &[f64; 2]| value - solved.iter().rev().fold(0.0, |sum, own| sum * t + own);
        let mut sizes: Vec<f64> = points.iter().map(|own| off(own).abs()).collect();
        sizes.sort_by(f64::total_cmp);
        let usual = sizes
            .get(sizes.len() / 2)
            .copied()
            .unwrap_or(0.0)
            .max(1.0e-6);
        let mut matrix = vec![0.0; terms * terms];
        let mut right = vec![0.0; terms];
        for own in points {
            let weight = (1.0 + (off(own) / (2.0 * usual)).powi(2)).powi(-2);
            for i in 0..terms {
                right[i] += weight * own[0].powi(i as i32) * own[1];
                for j in 0..terms {
                    matrix[i * terms + j] += weight * own[0].powi((i + j) as i32);
                }
            }
        }
        for i in 0..terms {
            matrix[i * terms + i] += 1.0e-9;
        }
        let Some(inverse) = invert(&matrix, terms) else {
            break;
        };
        solved[..terms].copy_from_slice(&times(&inverse, &right));
    }
    solved
}

/// Up to which 1/d² a cell has so many reflections, by the volume for each.
#[must_use]
pub fn reach((system, lattice): (System, Lattice), cell: [f64; 6], reflections: f64) -> f64 {
    let volume = inverse(cell).map_or(f64::INFINITY, volume);
    let each = system.multiplicity() * lattice.points() / volume;
    (3.0 * reflections * each / (4.0 * std::f64::consts::PI)).powf(2.0 / 3.0)
}

fn correlation(left: &[f64]) -> f64 {
    let product = |lag: usize| -> f64 {
        let pairs = left.iter().zip(&left[lag..]);
        pairs.map(|(a, b)| a * b).sum()
    };
    let own = product(0).max(f64::MIN_POSITIVE);
    let shares = (1..left.len()).map(|lag| product(lag) / own);
    1.0 + 2.0 * shares.take_while(|share| *share > 0.05).sum::<f64>()
}

impl Whole<'_> {
    /// Fits the pattern with this cell. `stop` is asked before each step.
    pub fn decompose(
        &self,
        kind: (System, Lattice),
        cell: [f64; 6],
        zero: f64,
        stop: &dyn Fn() -> bool,
    ) -> Result<Decomposed, IndexError> {
        let (system, lattice) = kind;
        let places = self.data.places;
        if places.len() < 100 {
            return refuse("there are fewer than 100 points in the range");
        }
        let followed = follow(kind, cell, zero, self.lines);
        let Some((cell, zero, named)) = followed else {
            return refuse("it does not go with the peaks");
        };
        let form = inverse(cell).ok_or_else(|| IndexError("there is no such cell".into()))?;
        let weights: Vec<f64> = match self.data.errors {
            Some(errors) => errors.iter().map(|own| own.recip()).collect(),
            None => self
                .data
                .counts
                .iter()
                .map(|own| own.max(1.0).sqrt().recip())
                .collect(),
        };
        let counts: Vec<f64> = self
            .data
            .counts
            .iter()
            .zip(&weights)
            .map(|(y, w)| y * w)
            .collect();
        let [low, high] = [places[0], places[places.len() - 1]];
        let mut background = Vec::new();
        for term in 0..BACKGROUND {
            let own = |(x, w): (&f64, &f64)| {
                let t: f64 = 2.0 * (x - low) / (high - low) - 1.0;
                w * (term as f64 * t.clamp(-1.0, 1.0).acos()).cos()
            };
            background.push(Column {
                first: 0,
                values: places.iter().zip(&weights).map(own).collect(),
            });
        }
        let products: Vec<f64> = (background.iter())
            .flat_map(|a| background.iter().map(|b| a.dot(b)))
            .collect();
        let Some(inverse) = invert(&products, BACKGROUND) else {
            return refuse("the background is not determined");
        };
        let mut fit = Fit {
            whole: self,
            kind,
            counts,
            weights,
            background,
            inverse,
            hkls: Vec::new(),
            foreign: (self.peaks.iter().zip(&named))
                .filter(|(_, hkl)| hkl.is_none())
                .map(|(own, _)| own.at)
                .chain(self.aside.iter().copied())
                .collect(),
        };
        let of = |value: &dyn Fn(&Peak) -> f64, terms: usize| {
            let points = self.peaks.iter().filter(|own| own.fwhm > 0.0);
            let points: Vec<[f64; 2]> = points.map(|own| [fit.along(own.at), value(own)]).collect();
            smooth(&points, terms)
        };
        let mut shape = of(&|own| own.fwhm.ln(), SHAPE[0]);
        shape.extend(of(&|own| own.eta, SHAPE[1]));
        shape.extend(of(&|own| own.skew, SHAPE[2]));
        let mut bent = Bent {
            own: system.own(&form),
            zero,
            shape,
        };
        let last = self.lines.iter().map(|own| own.q).fold(0.0, f64::max);
        let Some(all) = kinds(system, lattice, &form, 1.2 * last) else {
            return refuse("it is too long for this pattern");
        };
        let mut hkls: Vec<Vec<Hkl>> = Vec::new();
        let mut before = 0.0;
        for (q, hkl) in all {
            match hkls.last_mut() {
                Some(own) if coincide(before, q) => own.push(hkl),
                _ => hkls.push(vec![hkl]),
            }
            before = q;
        }
        // One beyond the ends that reaches into the range would be laid to one within.
        hkls.retain(|own| {
            let column = fit.column(&fit.reflection(&bent, own[0]));
            !column.values.is_empty()
        });
        fit.hkls = hkls;
        self.refine(fit, &mut bent, stop)
    }

    fn refine(
        &self,
        fit: Fit<'_>,
        bent: &mut Bent,
        stop: &dyn Fn() -> bool,
    ) -> Result<Decomposed, IndexError> {
        let system = fit.kind.0;
        let solve = |bent: &Bent, start: &[f64]| {
            let columns = fit.columns(bent);
            let mut equations = fit.equations(&columns);
            let (heights, squares) = equations.solve(start, columns.len(), &|_| true);
            equations.solved = heights;
            (columns, equations, squares)
        };
        let mut now = solve(bent, &vec![0.0; fit.hkls.len() + fit.foreign.len()]);
        let mut damping = 1.0e-3;
        for _ in 0..STEPS {
            if stop() {
                return refuse("cancelled");
            }
            let Some(next) = fit.step(bent, &now.0, &now.1.solved, damping) else {
                break;
            };
            let sound = form::cell(system.full(&next.own)).is_some();
            let tried = sound.then(|| solve(&next, &now.1.solved));
            match tried {
                Some(tried) if tried.2 < now.2 => {
                    let gained = now.2 - tried.2;
                    (*bent, now) = (next, tried);
                    damping *= 0.1;
                    if gained < 1.0e-4 * now.2 {
                        break;
                    }
                }
                _ if damping > 1.0e3 => break,
                _ => damping *= 10.0,
            }
        }
        let (columns, equations, squares) = now;
        let Some(cell) = form::cell(system.full(&bent.own)) else {
            return refuse("there is no such cell");
        };
        let left = fit.left(&columns, &equations.solved);
        let total: f64 = fit.counts.iter().map(|own| own * own).sum();
        let reflections = fit
            .hkls
            .iter()
            .zip(&equations.solved)
            .map(|(hkls, height)| {
                let own = fit.reflection(bent, hkls[0]);
                Reflection {
                    hkls: hkls.iter().map(|hkl| system.named(*hkl)).collect(),
                    place: own.at,
                    width: own.fwhm,
                    height: *height,
                }
            });
        let reflections = reflections.collect();
        let correlation = correlation(&left);
        let of_one = squares * correlation / fit.counts.len() as f64;
        let loose = fit.loose(bent, columns, &equations.solved, of_one);
        Ok(Decomposed {
            cell,
            zero: bent.zero,
            reflections,
            foreign: fit.foreign[..fit.foreign.len() - self.aside.len()].to_vec(),
            points: fit.counts.len(),
            squares,
            rwp: (squares / total).sqrt(),
            correlation,
            equations,
            loose,
        })
    }
}

impl Decomposed {
    /// What the squares of one independent point come to, errors of the shape included.
    #[must_use]
    pub fn of_one(&self) -> f64 {
        self.squares * self.correlation / self.points as f64
    }

    /// The squares left with those reflections alone that `present` has, the rest at zero.
    #[must_use]
    pub fn squares_with(&self, present: &[bool]) -> f64 {
        let has = |i: usize| present.get(i).copied().unwrap_or(true);
        let Equations { size, solved, .. } = &self.equations;
        self.equations.solve(solved, *size, &has).1
    }

    /// By how much the squares rise without the others, if each line that is left may have a shape
    /// of its own: a reflection on the flank of a strong one takes the error of its shape.
    #[must_use]
    pub fn missed_with(&self, present: &[bool]) -> f64 {
        let has = |i: usize| present.get(i).copied().unwrap_or(true);
        let lines = self.equations.size;
        let Loose { equations, of, .. } = &self.loose;
        let of = |i: usize| i.checked_sub(lines).map_or(i, |own| of[own]);
        let left = equations.solve(&equations.solved, lines, &|i| has(of(i))).1;
        (left - self.loose.squares).max(0.0)
    }

    /// How many of the heights of those reflections the pattern determines, if its squares are
    /// worth `of_one` each. Of reflections that nearly coincide the second counts once its shift
    /// shows: it can then make up for an error of the shape, or be a real splitting.
    #[must_use]
    pub fn determined(&self, present: &[bool], of_one: f64) -> usize {
        let Equations {
            size,
            matrix,
            solved,
            ..
        } = &self.equations;
        let mut heights: Vec<f64> = solved.iter().copied().filter(|own| *own > 0.0).collect();
        heights.sort_by(f64::total_cmp);
        let usual = heights.get(heights.len() / 2).copied().unwrap_or(1.0);
        let columns: Vec<usize> = (0..present.len()).filter(|&i| present[i]).collect();
        let n = columns.len();
        let scales: Vec<f64> = columns.iter().map(|&i| solved[i].max(usual)).collect();
        let mut rest = vec![0.0; n * n];
        for a in 0..n {
            for b in 0..n {
                rest[a * n + b] = matrix[columns[a] * size + columns[b]] * scales[a] * scales[b];
            }
        }
        let mut open: Vec<usize> = (0..n).collect();
        while let Some((at, &pivot)) = (open.iter().enumerate())
            .max_by(|a, b| rest[a.1 * n + a.1].total_cmp(&rest[b.1 * n + b.1]))
        {
            let own = rest[pivot * n + pivot];
            if own <= of_one {
                break;
            }
            open.swap_remove(at);
            for &a in &open {
                let share = rest[a * n + pivot] / own;
                if share != 0.0 {
                    for &b in &open {
                        rest[a * n + b] -= share * rest[pivot * n + b];
                    }
                }
            }
        }
        n - open.len()
    }
}
