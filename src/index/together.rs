//! Peaks of a pattern fitted together with constants that they share, as those of the law of their
//! widths. The places and areas are free, so neither a cell nor a structure is needed. Where the
//! places of the points have errors too, the distance to the curve is made least along both axes:
//! Boggs, Byrd & Schnabel, SIAM J. Sci. Stat. Comput. 8 (1987) 1052.

use std::ops::Range;

use crate::index::solve::{invert, times};
use crate::index::{Data, IndexError, Peak, refuse};

/// How far a peak is followed, in widths.
const TAIL: f64 = 12.0;
/// Widths from one knot of the background to the next.
const KNOTS: f64 = 15.0;
const ROUNDS: usize = 100;
/// Steps to the point of the curve that is nearest to a measured one.
const NEAREST: usize = 12;

#[derive(Clone, Copy, PartialEq)]
pub enum Depth {
    Value,
    /// By the place of the peak.
    Slope,
    /// And by every constant.
    All,
}

impl Depth {
    pub fn columns(self, constants: usize) -> usize {
        match self {
            Self::Value => 1,
            Self::Slope => 2,
            Self::All => 2 + constants,
        }
    }
}

pub trait Shared {
    fn len(&self) -> usize;
    fn bounds(&self, constant: usize) -> [f64; 2];
    /// Of a peak at this place: the place of each emission line, its strength, and how it goes
    /// with that place.
    fn lines(&self, at: f64) -> Vec<[f64; 3]>;
    /// A peak of area 1 at the points `x`, as many values for each as [`Depth::columns`].
    fn draw(&self, constants: &[f64], at: f64, x: &[f64], depth: Depth) -> Vec<f64>;
    fn fwhm(&self, constants: &[f64], at: f64) -> f64;
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Fitted {
    pub at: f64,
    pub at_esd: f64,
    pub area: f64,
    pub area_esd: f64,
    /// By the constants.
    pub fwhm: f64,
}

/// Peaks with the points around them. Its own parameters are the heights of the background at its
/// knots, then the place and the area of every peak.
struct Group {
    points: Range<usize>,
    peaks: Range<usize>,
    knots: Vec<f64>,
}

impl Group {
    fn len(&self) -> usize {
        self.knots.len() + 2 * self.peaks.len()
    }

    fn background(&self, x: f64) -> (usize, f64) {
        let i = (self.knots.partition_point(|k| *k <= x)).clamp(1, self.knots.len() - 1) - 1;
        let [a, b] = [self.knots[i], self.knots[i + 1]];
        (i, (x - a) / (b - a))
    }
}

/// The normal equations of a group: its own, those with the constants, and those of the constants.
#[derive(Clone)]
struct Normal {
    own: Vec<f64>,
    right: Vec<f64>,
    /// By own parameter, then constant.
    mixed: Vec<f64>,
    common: Vec<f64>,
    common_right: Vec<f64>,
}

struct Problem<'a, S> {
    shared: &'a S,
    data: &'a Data<'a>,
    errors: Vec<f64>,
    /// Of the places, if they have any.
    place_errors: Option<Vec<f64>>,
    groups: Vec<Group>,
    usual: Vec<f64>,
    starts: Vec<f64>,
}

#[derive(Clone)]
struct State {
    common: Vec<f64>,
    own: Vec<Vec<f64>>,
}

impl<S: Shared> Problem<'_, S> {
    /// The curve of a group and its slope along the axis, with that by every parameter, own ones
    /// first, if `depth` has them.
    fn curve(
        &self,
        group: &Group,
        common: &[f64],
        own: &[f64],
        x: &[f64],
        depth: Depth,
    ) -> (Vec<[f64; 2]>, Vec<f64>) {
        let full = depth == Depth::All;
        let n = group.len();
        let width = n + common.len();
        let mut rows = vec![0.0; if full { x.len() * width } else { 0 }];
        let mut sums = Vec::with_capacity(x.len());
        for (i, &x) in x.iter().enumerate() {
            let (knot, part) = group.background(x);
            let [a, b] = [own[knot], own[knot + 1]];
            let step = group.knots[knot + 1] - group.knots[knot];
            sums.push([a * (1.0 - part) + b * part, (b - a) / step]);
            if full {
                rows[i * width + knot] = 1.0 - part;
                rows[i * width + knot + 1] = part;
            }
        }
        for k in 0..group.peaks.len() {
            let place = group.knots.len() + 2 * k;
            let [first, area] = [own[place], own[place + 1]];
            for [at, strength, slope] in self.shared.lines(first) {
                let drawn = self.shared.draw(common, at, x, depth);
                let values = drawn.chunks_exact(depth.columns(common.len()));
                for (i, values) in values.enumerate() {
                    sums[i][0] += area * strength * values[0];
                    let Some(by_place) = values.get(1) else {
                        continue;
                    };
                    sums[i][1] -= area * strength * by_place;
                    if full {
                        let row = &mut rows[i * width..(i + 1) * width];
                        row[place] += area * strength * slope * by_place;
                        row[place + 1] += strength * values[0];
                        for (to, by) in row[n..].iter_mut().zip(&values[2..]) {
                            *to += area * strength * by;
                        }
                    }
                }
            }
        }
        (sums, rows)
    }

    /// How far along the axis the nearest point of the curve is from every measured one.
    fn nearest(
        &self,
        group: &Group,
        common: &[f64],
        own: &[f64],
        place_errors: &[f64],
    ) -> Vec<f64> {
        let x = &self.data.places[group.points.clone()];
        let y = &self.data.counts[group.points.clone()];
        let errors = &self.errors[group.points.clone()];
        let mut found = vec![0.0; x.len()];
        let mut best = vec![f64::INFINITY; x.len()];
        let mut steps = vec![0.0; x.len()];
        let mut tried = found.clone();
        for _ in 0..NEAREST {
            let moved: Vec<f64> = x.iter().zip(&tried).map(|(x, by)| x + by).collect();
            let (sums, _) = self.curve(group, common, own, &moved, Depth::Slope);
            for (i, [sum, slope]) in sums.into_iter().enumerate() {
                let (error, along) = (errors[i], place_errors[i]);
                let miss = y[i] - sum;
                let distance = (miss / error).powi(2) + (tried[i] / along).powi(2);
                if distance <= best[i] {
                    (best[i], found[i]) = (distance, tried[i]);
                    let both = error * error + (slope * along).powi(2);
                    let to = along * along * slope * (miss + slope * tried[i]) / both;
                    steps[i] = to - found[i];
                } else {
                    steps[i] *= 0.25;
                }
                tried[i] = found[i] + steps[i];
            }
            let small = |(step, along): (&f64, &f64)| step.abs() < 1.0e-6 * along;
            if steps.iter().zip(place_errors).all(small) {
                break;
            }
        }
        found
    }

    /// χ² of a group, with the normal equations if they are wanted.
    fn normal(
        &self,
        group: &Group,
        common: &[f64],
        own: &[f64],
        full: bool,
    ) -> (f64, Option<Normal>) {
        let x = &self.data.places[group.points.clone()];
        let y = &self.data.counts[group.points.clone()];
        let errors = &self.errors[group.points.clone()];
        let along = (self.place_errors.as_ref()).map(|all| &all[group.points.clone()]);
        let by = along.map(|along| self.nearest(group, common, own, along));
        let moved: Option<Vec<f64>> =
            (by.as_ref()).map(|by| x.iter().zip(by).map(|(x, by)| x + by).collect());
        let depth = if full { Depth::All } else { Depth::Value };
        let (sums, rows) = self.curve(group, common, own, moved.as_deref().unwrap_or(x), depth);
        let mut chi2 = 0.0;
        // Of the parameters alone, with the places of the points taken out of the equations.
        let mut misses = Vec::with_capacity(x.len());
        for (i, [sum, slope]) in sums.into_iter().enumerate() {
            let miss = y[i] - sum;
            let variance = errors[i] * errors[i];
            chi2 += miss * miss / variance;
            misses.push(match along.zip(by.as_ref()) {
                Some((along, by)) => {
                    chi2 += (by[i] / along[i]).powi(2);
                    let variance = variance + (slope * along[i]).powi(2);
                    [miss + slope * by[i], variance.recip()]
                }
                None => [miss, variance.recip()],
            });
        }
        if !full {
            return (chi2, None);
        }
        let n = group.len();
        let width = n + common.len();
        let mut whole = vec![0.0; width * width];
        let mut right = vec![0.0; width];
        for (row, [miss, weight]) in rows.chunks_exact(width).zip(misses) {
            for a in 0..width {
                if row[a] == 0.0 {
                    continue;
                }
                let value = weight * row[a];
                right[a] += value * miss;
                for (to, b) in whole[a * width..].iter_mut().zip(row) {
                    *to += value * b;
                }
            }
        }
        let part = |rows: Range<usize>, columns: Range<usize>| -> Vec<f64> {
            rows.flat_map(|a| whole[a * width + columns.start..a * width + columns.end].to_vec())
                .collect()
        };
        let normal = Normal {
            own: part(0..n, 0..n),
            mixed: part(0..n, n..width),
            common: part(n..width, n..width),
            common_right: right[n..].to_vec(),
            right: right[..n].to_vec(),
        };
        (chi2, Some(normal))
    }

    fn all(&self, state: &State, full: bool) -> (f64, Vec<Normal>) {
        let of = |(group, own): (&Group, &Vec<f64>)| self.normal(group, &state.common, own, full);
        let (chi2, normals): (Vec<f64>, Vec<_>) =
            self.groups.iter().zip(&state.own).map(of).unzip();
        (chi2.iter().sum(), normals.into_iter().flatten().collect())
    }

    /// The step of every parameter, with the variances of the constants among `free` and those of
    /// the own ones.
    fn solve(&self, normals: &[Normal], free: &[usize], damping: f64) -> Option<Solved> {
        let (k, all) = (free.len(), self.shared.len());
        let mut matrix = vec![0.0; k * k];
        let mut right = vec![0.0; k];
        let mut inverses = Vec::with_capacity(normals.len());
        for normal in normals {
            let n = normal.right.len();
            let mut own = normal.own.clone();
            for i in 0..n {
                own[i * n + i] = own[i * n + i] * (1.0 + damping) + 1.0e-30;
            }
            let inverse = invert(&own, n)?;
            let mixed: Vec<f64> = (0..n)
                .flat_map(|i| free.iter().map(move |c| normal.mixed[i * all + c]))
                .collect();
            // Own parameters by constants, taken out of the equations of these.
            let mut taken = vec![0.0; n * k];
            for i in 0..n {
                for j in 0..n {
                    let value = inverse[i * n + j];
                    for c in 0..k {
                        taken[i * k + c] += value * mixed[j * k + c];
                    }
                }
            }
            for (a, &from) in free.iter().enumerate() {
                right[a] += normal.common_right[from];
                for i in 0..n {
                    right[a] -= taken[i * k + a] * normal.right[i];
                }
                for (b, &to) in free.iter().enumerate() {
                    let mut value = normal.common[from * all + to];
                    if a == b {
                        value *= 1.0 + damping;
                    }
                    for i in 0..n {
                        value -= taken[i * k + a] * mixed[i * k + b];
                    }
                    matrix[a * k + b] += value;
                }
            }
            inverses.push((inverse, taken));
        }
        let covariance = if k == 0 {
            Vec::new()
        } else {
            invert(&matrix, k)?
        };
        let step = if k == 0 {
            Vec::new()
        } else {
            times(&covariance, &right)
        };
        let mut own = Vec::with_capacity(normals.len());
        let mut variances = Vec::with_capacity(normals.len());
        for (normal, (inverse, taken)) in normals.iter().zip(&inverses) {
            let n = normal.right.len();
            let mut steps = times(inverse, &normal.right);
            let mut variance: Vec<f64> = (0..n).map(|i| inverse[i * n + i]).collect();
            for i in 0..n {
                let row = &taken[i * k..(i + 1) * k];
                for a in 0..k {
                    steps[i] -= row[a] * step[a];
                    for b in 0..k {
                        variance[i] += row[a] * covariance[a * k + b] * row[b];
                    }
                }
            }
            own.push(steps);
            variances.push(variance);
        }
        Some(Solved {
            common: step,
            own,
            common_variances: (0..k).map(|i| covariance[i * k + i]).collect(),
            variances,
        })
    }

    fn moved(&self, state: &State, free: &[usize], by: &Solved) -> State {
        let mut next = state.clone();
        for (&i, step) in free.iter().zip(&by.common) {
            let [least, most] = self.shared.bounds(i);
            next.common[i] = (next.common[i] + step).clamp(least, most);
        }
        for ((group, own), steps) in self.groups.iter().zip(&mut next.own).zip(&by.own) {
            for (value, step) in own.iter_mut().zip(steps) {
                *value += step;
            }
            for (k, peak) in group.peaks.clone().enumerate() {
                let place = &mut own[group.knots.len() + 2 * k];
                let [start, usual] = [self.starts[peak], self.usual[peak]];
                *place = place.clamp(start - usual, start + usual);
            }
        }
        next
    }
}

struct Solved {
    common: Vec<f64>,
    own: Vec<Vec<f64>>,
    common_variances: Vec<f64>,
    variances: Vec<Vec<f64>>,
}

fn grouped(places: &[f64], peaks: &[Peak], shared: &impl Shared) -> Vec<Group> {
    let mut groups: Vec<([f64; 2], Range<usize>, f64)> = Vec::new();
    for (i, peak) in peaks.iter().enumerate() {
        let last = shared.lines(peak.at).into_iter().map(|line| line[0]);
        let last = last.fold(peak.at, f64::max);
        let range = [peak.at - TAIL * peak.fwhm, last + TAIL * peak.fwhm];
        match groups.last_mut() {
            Some((own, members, fwhm)) if range[0] <= own[1] => {
                own[1] = own[1].max(range[1]);
                own[0] = own[0].min(range[0]);
                members.end = i + 1;
                *fwhm = fwhm.max(peak.fwhm);
            }
            _ => groups.push((range, i..i + 1, peak.fwhm)),
        }
    }
    let group = |([from, to], peaks, fwhm): ([f64; 2], Range<usize>, f64)| {
        let points = places.partition_point(|x| *x < from)..places.partition_point(|x| *x <= to);
        let inside = &places[points.clone()];
        let (from, to) = match inside {
            [] => (from, to),
            _ => (inside[0], inside[inside.len() - 1]),
        };
        let pieces = ((to - from) / (KNOTS * fwhm)).round().max(1.0);
        let knots = (0..=pieces as usize)
            .map(|i| from + (to - from) * i as f64 / pieces)
            .collect();
        Group {
            points,
            peaks,
            knots,
        }
    };
    groups.into_iter().map(group).collect()
}

#[derive(Clone, Debug)]
pub struct Together {
    pub constants: Vec<f64>,
    /// Infinite where the peaks do not determine the value, 0 for one that was held.
    pub esds: Vec<f64>,
    /// Those that ended at the bound beyond which the counts would take them.
    pub at_bound: Vec<bool>,
    pub peaks: Vec<Fitted>,
    /// Peaks that share points.
    pub groups: Vec<Range<usize>>,
    /// Not reduced.
    pub chi2: f64,
    /// Σ (counts / error)²
    pub total: f64,
    pub points: usize,
    pub parameters: usize,
}

impl Together {
    pub fn rwp(&self) -> f64 {
        (self.chi2 / self.total).sqrt()
    }

    pub fn reduced(&self) -> f64 {
        self.chi2 / (self.points - self.parameters) as f64
    }
}

/// The errors of the places, from one that is given in steps from a point to the next.
fn along(places: &[f64], steps: f64) -> Vec<f64> {
    let last = places.len() - 1;
    let step = |i: usize| {
        let [a, b] = [i.saturating_sub(1), (i + 1).min(last)];
        (places[b] - places[a]) / (b - a) as f64
    };
    (0..=last).map(|i| steps * step(i)).collect()
}

/// Fits the constants among `free` with the places and areas of these peaks, from the best of
/// `starts`. The peaks have to have a width and to be by rising place. `place_error` is that of
/// the place of a point, in steps to the next.
pub fn fit<S: Shared>(
    data: &Data<'_>,
    shared: &S,
    peaks: &[Peak],
    starts: &[Vec<f64>],
    free: &[usize],
    place_error: f64,
) -> Result<Together, IndexError> {
    if !(place_error >= 0.0 && place_error.is_finite()) {
        return refuse("the error of a place cannot be negative");
    }
    let errors = match data.errors {
        Some(errors) => errors.to_vec(),
        None => data.counts.iter().map(|y| y.max(1.0).sqrt()).collect(),
    };
    let groups = grouped(data.places, peaks, shared);
    let points: usize = groups.iter().map(|group| group.points.len()).sum();
    let parameters = free.len() + groups.iter().map(Group::len).sum::<usize>();
    if points <= parameters || groups.iter().any(|group| group.points.len() <= group.len()) {
        return refuse("there are too few points around the peaks");
    }
    let problem = Problem {
        shared,
        data,
        errors,
        place_errors: (place_error > 0.0).then(|| along(data.places, place_error)),
        groups,
        usual: peaks.iter().map(|p| p.fwhm).collect(),
        starts: peaks.iter().map(|p| p.at).collect(),
    };
    let own = |group: &Group| {
        let y = &data.counts[group.points.clone()];
        let mut low = y.to_vec();
        low.sort_by(f64::total_cmp);
        let level = low[low.len() / 10];
        let mut own = vec![level; group.knots.len()];
        for peak in &peaks[group.peaks.clone()] {
            own.extend([peak.at, peak.area]);
        }
        own
    };
    let own: Vec<Vec<f64>> = problem.groups.iter().map(own).collect();
    let of = |common: &Vec<f64>| {
        let mut common = common.clone();
        for &i in free {
            let [least, most] = shared.bounds(i);
            common[i] = common[i].clamp(least, most);
        }
        let own = own.clone();
        State { common, own }
    };
    let states = starts.iter().map(of);
    let states = states.map(|state| (problem.all(&state, false).0, state));
    let best = states.min_by(|a, b| a.0.total_cmp(&b.0));
    let Some((_, mut state)) = best else {
        return refuse("there is no start");
    };
    let mut damping = 1.0e-2;
    let (mut chi2, mut normals) = problem.all(&state, true);
    // Those at their bound that the counts would take beyond it stay there.
    let moving = |state: &State, normals: &[Normal]| -> Vec<usize> {
        let stays = |i: usize| {
            let pushed: f64 = normals.iter().map(|n| n.common_right[i]).sum();
            let [least, most] = shared.bounds(i);
            (state.common[i] <= least && pushed <= 0.0)
                || (state.common[i] >= most && pushed >= 0.0)
        };
        free.iter().copied().filter(|i| !stays(*i)).collect()
    };
    for _ in 0..ROUNDS {
        let moving = moving(&state, &normals);
        let next = (problem.solve(&normals, &moving, damping))
            .map(|by| problem.moved(&state, &moving, &by));
        let next = next.map(|next| (problem.all(&next, false).0, next));
        match next {
            Some((better, next)) if better < chi2 => {
                let done = chi2 - better < 1.0e-5 * (chi2 / points as f64).max(1.0);
                state = next;
                (chi2, normals) = problem.all(&state, true);
                damping = (0.2 * damping).max(1.0e-9);
                if done {
                    break;
                }
            }
            _ => {
                damping *= 8.0;
                if damping > 1.0e8 {
                    break;
                }
            }
        }
    }
    let moving = moving(&state, &normals);
    let solved = problem.solve(&normals, &moving, 1.0e-9);
    let reduced = chi2 / (points - parameters) as f64;
    let esd = |variance: f64| (variance * reduced.max(1.0)).sqrt();
    let mut esds = vec![0.0; shared.len()];
    for (n, &i) in moving.iter().enumerate() {
        esds[i] = (solved.as_ref()).map_or(f64::INFINITY, |s| esd(s.common_variances[n]));
    }
    let mut found = Vec::with_capacity(peaks.len());
    let mut total = 0.0;
    for (g, group) in problem.groups.iter().enumerate() {
        for i in group.points.clone() {
            total += (data.counts[i] / problem.errors[i]).powi(2);
        }
        for k in 0..group.peaks.len() {
            let place = group.knots.len() + 2 * k;
            let esd =
                |i: usize| (solved.as_ref()).map_or(f64::INFINITY, |s| esd(s.variances[g][i]));
            let at = state.own[g][place];
            found.push(Fitted {
                at,
                at_esd: esd(place),
                area: state.own[g][place + 1],
                area_esd: esd(place + 1),
                fwhm: shared.fwhm(&state.common, at),
            });
        }
    }
    let at_bound = |i: usize| free.contains(&i) && !moving.contains(&i);
    Ok(Together {
        at_bound: (0..shared.len()).map(at_bound).collect(),
        constants: state.common,
        esds,
        peaks: found,
        groups: problem.groups.iter().map(|g| g.peaks.clone()).collect(),
        chi2,
        total,
        points,
        parameters,
    })
}
