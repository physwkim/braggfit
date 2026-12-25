//! One law of the peak widths fitted to all peaks of a pattern together. The places and areas are
//! free, so neither a cell nor a structure is needed: the pseudo-Voigt function of Thompson, Cox &
//! Hastings, J. Appl. Cryst. 20 (1987) 79, spread by axial divergence as Finger, Cox & Jephcoat,
//! J. Appl. Cryst. 27 (1994) 892, have it.

use std::f64::consts::{LN_2, PI};
use std::ops::Range;

use crate::solve::{invert, times};
use crate::{Data, IndexError, Peak, Wavelengths, refuse};

/// U, V, W, X, Y and S/L + H/L.
pub const CONSTANTS: usize = 6;
const AXIAL: usize = 5;
pub const NAMES: [&str; CONSTANTS] = ["U", "V", "W", "X", "Y", "S/L + H/L"];

/// (U tan θ + V) tan θ + W is the variance (deg²) of the Gaussian part and X / cos θ + Y tan θ the
/// full width at half maximum (degrees) of the Lorentzian one.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Law {
    pub widths: [f64; 5],
    /// S/L and H/L.
    pub axial: [f64; 2],
}

#[derive(Clone, Debug)]
pub struct Start {
    /// The widths of the peaks give the start of those that are free.
    pub law: Law,
    /// By [`NAMES`]. S/L and H/L keep their ratio.
    pub free: [bool; CONSTANTS],
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Fitted {
    pub at: f64,
    pub at_esd: f64,
    pub area: f64,
    pub area_esd: f64,
    /// By the law.
    pub fwhm: f64,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Found {
    pub law: Law,
    /// By [`NAMES`]; infinite where the peaks do not determine the value, 0 for one that was held.
    pub esds: [f64; CONSTANTS],
    /// Those that ended at their bound, zero.
    pub at_zero: [bool; CONSTANTS],
    /// As they were given.
    pub peaks: Vec<Fitted>,
    pub rwp: f64,
    /// Reduced.
    pub chi2: f64,
    pub points: usize,
}

const TO_FWHM: f64 = 8.0 * LN_2;
/// How far a peak is followed, in widths.
const TAIL: f64 = 12.0;
/// Widths from one knot of the background to the next.
const KNOTS: f64 = 15.0;
/// S/L + H/L from which a free one starts, as its slope is zero at zero.
const DIVERGENCE: f64 = 0.02;
const ROUNDS: usize = 100;

impl Law {
    fn of(p: &[f64; CONSTANTS], share: f64) -> Self {
        Self {
            widths: [p[0], p[1], p[2], p[3], p[4]],
            axial: [share * p[AXIAL], (1.0 - share) * p[AXIAL]],
        }
    }

    /// Variance of the Gaussian and FWHM of the Lorentzian part.
    #[must_use]
    pub fn parts(&self, two_theta: f64) -> [f64; 2] {
        let [u, v, w, x, y] = self.widths;
        let theta = (0.5 * two_theta).to_radians();
        let tan = theta.tan();
        [(u * tan + v) * tan + w, x / theta.cos() + y * tan]
    }

    /// Without what the axial divergence adds; `None` where a part is below zero.
    #[must_use]
    pub fn fwhm(&self, two_theta: f64) -> Option<f64> {
        let [variance, lorentz] = self.parts(two_theta);
        (variance >= 0.0 && lorentz >= 0.0 && variance + lorentz > 0.0)
            .then(|| joined(variance, lorentz)[0])
    }
}

/// FWHM and Lorentzian share of both parts together.
#[must_use]
pub fn joined(variance: f64, lorentz: f64) -> [f64; 2] {
    let g = (TO_FWHM * variance).sqrt();
    let l = lorentz;
    let sum = g.powi(5)
        + 2.69269 * g.powi(4) * l
        + 2.42843 * g.powi(3) * l * l
        + 4.47163 * g * g * l.powi(3)
        + 0.07842 * g * l.powi(4)
        + l.powi(5);
    let fwhm = sum.powf(0.2);
    let q = l / fwhm;
    [fwhm, q * (1.36603 + q * (-0.47719 + q * 0.11116))]
}

/// Both parts from the FWHM and the Lorentzian share.
#[must_use]
pub fn divided(fwhm: f64, eta: f64) -> [f64; 2] {
    let gauss = 1.0 - eta * (0.74417 + eta * (0.24781 + eta * 0.00810));
    let lorentz = eta * (0.72928 + eta * (0.19289 + eta * 0.07783));
    [fwhm * fwhm * gauss.max(0.0) / TO_FWHM, fwhm * lorentz]
}

/// Integral breadth of the pseudo-Voigt function.
#[must_use]
pub fn breadth(fwhm: f64, eta: f64) -> f64 {
    fwhm * (0.5 * PI * eta + (1.0 - eta) * 0.5 * (PI / LN_2).sqrt())
}

/// Places and weights on (0, 1).
fn rule(n: usize) -> Vec<[f64; 2]> {
    let of = |i: usize| {
        let mut x = (PI * (i as f64 + 0.75) / (n as f64 + 0.5)).cos();
        let mut slope = 0.0;
        for _ in 0..100 {
            let (mut before, mut value) = (1.0, x);
            for k in 2..=n {
                let k = k as f64;
                (before, value) = (
                    value,
                    ((2.0 * k - 1.0) * x * value - (k - 1.0) * before) / k,
                );
            }
            slope = n as f64 * (x * value - before) / (x * x - 1.0);
            let step = value / slope;
            x -= step;
            if step.abs() < 1.0e-15 {
                break;
            }
        }
        [0.5 * (1.0 + x), 1.0 / ((1.0 - x * x) * slope * slope)]
    };
    (0..n).map(of).collect()
}

/// A peak of area 1.
struct Shape {
    /// Where the arc of the cone puts it, with the shares.
    arc: Vec<[f64; 2]>,
    fwhm: f64,
    eta: f64,
}

impl Shape {
    fn new(at: f64, [variance, lorentz]: [f64; 2], [s, h]: [f64; 2], rule: &[[f64; 2]]) -> Self {
        let [fwhm, eta] = joined(variance, lorentz);
        let cosine = at.to_radians().cos();
        if s + h <= 0.0 || cosine.abs() < 1.0e-6 {
            return Self {
                arc: vec![[at, 1.0]],
                fwhm,
                eta,
            };
        }
        // Eqs. (4), (6) and (7) of Finger et al. over the height z on the detector, where the cone
        // ends at |tan 2θ|, with even steps of √(1 − z/|tan 2θ|).
        let top = at.to_radians().tan().abs();
        let step = |z: f64| (1.0 - z / top).max(0.0).sqrt();
        let flat = (s - h).abs();
        let mut arc = Vec::with_capacity(2 * rule.len());
        for [from, to] in [[0.0, flat], [flat, s + h]] {
            let [from, to] = [step(from), step(to)];
            for &[place, weight] in rule {
                let y = from + place * (to - from);
                let z = top * (1.0 - y * y);
                let seen = (2.0 * s.min(h)).min(s + h - z).max(0.0);
                let share = weight * (from - to) * seen / ((1.0 + z * z) * (1.0 + z / top).sqrt());
                if share > 0.0 {
                    let place = (cosine * 1.0f64.hypot(z)).clamp(-1.0, 1.0);
                    arc.push([place.acos().to_degrees(), share]);
                }
            }
        }
        let sum: f64 = arc.iter().map(|node| node[1]).sum();
        for node in &mut arc {
            node[1] /= sum;
        }
        Self { arc, fwhm, eta }
    }

    fn at(&self, x: f64) -> f64 {
        let half = 0.5 * self.fwhm;
        let gauss = (1.0 - self.eta) * (LN_2 / PI).sqrt() / half;
        let lorentz = self.eta / (PI * half);
        let value = |&[place, share]: &[f64; 2]| {
            let u = ((x - place) / half).powi(2);
            share * (lorentz / (1.0 + u) + gauss * (-LN_2 * u).exp())
        };
        self.arc.iter().map(value).sum()
    }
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
    common_right: [f64; CONSTANTS],
}

struct Problem<'a> {
    data: &'a Data<'a>,
    errors: Vec<f64>,
    wavelengths: &'a Wavelengths,
    groups: Vec<Group>,
    usual: Vec<f64>,
    starts: Vec<f64>,
    rule: Vec<[f64; 2]>,
    share: f64,
    /// Least Gaussian variance.
    floor: f64,
}

#[derive(Clone)]
struct State {
    common: [f64; CONSTANTS],
    own: Vec<Vec<f64>>,
}

impl Problem<'_> {
    fn parts(&self, law: &Law, at: f64) -> [f64; 2] {
        let [variance, lorentz] = law.parts(at);
        [variance.max(self.floor), lorentz.max(0.0)]
    }

    /// χ² of a group, with the normal equations if they are wanted.
    fn normal(
        &self,
        group: &Group,
        common: &[f64; CONSTANTS],
        own: &[f64],
        full: bool,
    ) -> (f64, Option<Normal>) {
        let law = Law::of(common, self.share);
        let n = group.len();
        let x = &self.data.places[group.points.clone()];
        let y = &self.data.counts[group.points.clone()];
        let errors = &self.errors[group.points.clone()];
        let m = x.len();
        let mut sums = vec![0.0; m];
        // By point: own parameters, then the constants.
        let width = n + CONSTANTS;
        let mut rows = vec![0.0; if full { m * width } else { 0 }];
        for (i, &x) in x.iter().enumerate() {
            let (knot, part) = group.background(x);
            sums[i] = own[knot] * (1.0 - part) + own[knot + 1] * part;
            if full {
                rows[i * width + knot] = 1.0 - part;
                rows[i * width + knot + 1] = part;
            }
        }
        let shape = |at: f64, parts, axial| Shape::new(at, parts, axial, &self.rule);
        for k in 0..group.peaks.len() {
            let place = group.knots.len() + 2 * k;
            let [first, area] = [own[place], own[place + 1]];
            for [at, strength, slope] in self.wavelengths.lines(first) {
                let parts = self.parts(&law, at);
                let base = shape(at, parts, law.axial);
                for (i, &x) in x.iter().enumerate() {
                    let value = strength * base.at(x);
                    sums[i] += area * value;
                    if full {
                        rows[i * width + place + 1] += value;
                    }
                }
                if !full {
                    continue;
                }
                let step = 1.0e-3 * base.fwhm;
                let mut slopes = |by: f64, low: Shape, high: Shape, to: &[(usize, f64)]| {
                    for (i, &x) in x.iter().enumerate() {
                        let change = strength * area * (high.at(x) - low.at(x)) / by;
                        for &(column, factor) in to {
                            rows[i * width + column] += factor * change;
                        }
                    }
                };
                slopes(
                    2.0 * step,
                    shape(at - step, parts, law.axial),
                    shape(at + step, parts, law.axial),
                    &[(place, slope)],
                );
                let theta = (0.5 * at).to_radians();
                let tan = theta.tan();
                let [variance, lorentz] = parts;
                let by = 1.0e-3 * (variance + base.fwhm.powi(2) / TO_FWHM);
                let low = (variance - by).max(0.0);
                slopes(
                    variance + by - low,
                    shape(at, [low, lorentz], law.axial),
                    shape(at, [variance + by, lorentz], law.axial),
                    &[(n, tan * tan), (n + 1, tan), (n + 2, 1.0)],
                );
                let low = (lorentz - step).max(0.0);
                slopes(
                    lorentz + step - low,
                    shape(at, [variance, low], law.axial),
                    shape(at, [variance, lorentz + step], law.axial),
                    &[(n + 3, 1.0 / theta.cos()), (n + 4, tan)],
                );
                let sum = common[AXIAL];
                if sum > 0.0 {
                    let by = 1.0e-3 * sum;
                    let with = |sum: f64| [self.share * sum, (1.0 - self.share) * sum];
                    slopes(
                        2.0 * by,
                        shape(at, parts, with(sum - by)),
                        shape(at, parts, with(sum + by)),
                        &[(n + AXIAL, 1.0)],
                    );
                }
            }
        }
        let chi2 = (y.iter().zip(&sums).zip(errors))
            .map(|((y, sum), error)| ((y - sum) / error).powi(2))
            .sum();
        if !full {
            return (chi2, None);
        }
        let mut whole = vec![0.0; width * width];
        let mut right = vec![0.0; width];
        for (i, row) in rows.chunks_exact(width).enumerate() {
            let weight = errors[i].powi(-2);
            for a in 0..width {
                if row[a] == 0.0 {
                    continue;
                }
                let value = weight * row[a];
                right[a] += value * (y[i] - sums[i]);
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
            common_right: std::array::from_fn(|i| right[n + i]),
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
        let k = free.len();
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
                .flat_map(|i| free.iter().map(move |c| normal.mixed[i * CONSTANTS + c]))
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
                    let mut value = normal.common[from * CONSTANTS + to];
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
            next.common[i] += step;
        }
        for value in &mut next.common[3..] {
            *value = value.max(0.0);
        }
        next.common[AXIAL] = next.common[AXIAL].min(0.5);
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

/// The straight line, or curve, of these terms through the values, by least squares.
fn through<const N: usize>(rows: &[([f64; N], f64)]) -> Option<[f64; N]> {
    let (mut matrix, mut right) = (vec![0.0; N * N], [0.0; N]);
    for (terms, value) in rows {
        for i in 0..N {
            right[i] += terms[i] * value;
            for j in 0..N {
                matrix[i * N + j] += terms[i] * terms[j];
            }
        }
    }
    let found = times(&invert(&matrix, N)?, &right);
    found.try_into().ok()
}

/// Constants that give about the widths of these peaks.
fn start(peaks: &[Peak], start: &Start) -> [f64; CONSTANTS] {
    let mut p = [0.0; CONSTANTS];
    p[..5].copy_from_slice(&start.law.widths);
    p[AXIAL] = start.law.axial.iter().sum();
    let tan = |peak: &Peak| (0.5 * peak.at).to_radians().tan();
    let parts = |peak: &Peak| divided(peak.fwhm, peak.eta.clamp(0.05, 0.95));
    if start.free[..3] == [true; 3] {
        let rows: Vec<([f64; 3], f64)> = (peaks.iter())
            .map(|peak| ([tan(peak).powi(2), tan(peak), 1.0], parts(peak)[0]))
            .collect();
        let law = through(&rows).filter(|&[u, v, w]| {
            let least = |([a, b, _], value): &([f64; 3], f64)| u * a + v * b + w > 0.2 * value;
            rows.iter().all(least)
        });
        let mut values: Vec<f64> = rows.iter().map(|row| row.1).collect();
        values.sort_by(f64::total_cmp);
        let flat = [0.0, 0.0, values[values.len() / 2]];
        p[..3].copy_from_slice(&law.unwrap_or(flat));
    }
    if start.free[3..5] == [true; 2] {
        let cos = |peak: &Peak| (0.5 * peak.at).to_radians().cos();
        let rows: Vec<([f64; 2], f64)> = (peaks.iter())
            .map(|peak| ([cos(peak).recip(), tan(peak)], parts(peak)[1]))
            .collect();
        let mean = rows.iter().map(|row| row.1).sum::<f64>() / rows.len() as f64;
        let law = through(&rows).filter(|law| law.iter().all(|value| *value > 0.0));
        p[3..5].copy_from_slice(&law.unwrap_or([0.5 * mean; 2]));
    }
    if start.free[AXIAL] && p[AXIAL] <= 0.0 {
        p[AXIAL] = DIVERGENCE;
    }
    p
}

fn grouped(places: &[f64], peaks: &[Peak], wavelengths: &Wavelengths) -> Vec<Group> {
    let mut groups: Vec<([f64; 2], Range<usize>, f64)> = Vec::new();
    for (i, peak) in peaks.iter().enumerate() {
        let last = wavelengths.lines(peak.at).map(|line| line[0]);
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

/// Fits the constants that are free with the places and areas of these peaks, which are angles 2θ
/// in degrees, by rising place.
pub fn law(
    data: &Data<'_>,
    wavelengths: &Wavelengths,
    peaks: &[Peak],
    from: &Start,
) -> Result<Found, IndexError> {
    let wanted = from.free[..5].iter().filter(|free| **free).count();
    if !from.free.contains(&true) {
        return refuse("no constant is free");
    }
    if peaks.len() < wanted.max(1) {
        return refuse(format!(
            "{wanted} constants of the widths need as many peaks, and there are {}",
            peaks.len()
        ));
    }
    if peaks
        .iter()
        .any(|p| !(p.at > 0.0 && p.at < 180.0 && p.fwhm > 0.0))
    {
        return refuse("the peaks have to be angles with a width");
    }
    if !peaks.is_sorted_by(|a, b| a.at < b.at) {
        return refuse("the peaks have to be by rising place, no two at one");
    }
    let [s, h] = from.law.axial;
    let errors = match data.errors {
        Some(errors) => errors.to_vec(),
        None => data.counts.iter().map(|y| y.max(1.0).sqrt()).collect(),
    };
    let narrowest = peaks.iter().map(|p| p.fwhm).fold(f64::INFINITY, f64::min);
    let groups = grouped(data.places, peaks, wavelengths);
    let points: usize = groups.iter().map(|group| group.points.len()).sum();
    let free: Vec<usize> = (0..CONSTANTS).filter(|i| from.free[*i]).collect();
    let parameters = free.len() + groups.iter().map(Group::len).sum::<usize>();
    if points <= parameters || groups.iter().any(|group| group.points.len() <= group.len()) {
        return refuse("there are too few points around the peaks");
    }
    let problem = Problem {
        data,
        errors,
        wavelengths,
        groups,
        usual: peaks.iter().map(|p| p.fwhm).collect(),
        starts: peaks.iter().map(|p| p.at).collect(),
        rule: rule(12),
        share: if s + h > 0.0 { s / (s + h) } else { 0.5 },
        floor: 1.0e-4 * narrowest * narrowest / TO_FWHM,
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
    let mut state = State {
        common: start(peaks, from),
        own: problem.groups.iter().map(own).collect(),
    };
    let mut damping = 1.0e-2;
    let (mut chi2, mut normals) = problem.all(&state, true);
    // Those at their bound that the counts would take below it stay there.
    let moving = |state: &State, normals: &[Normal]| -> Vec<usize> {
        let pushed = |i: usize| normals.iter().map(|n| n.common_right[i]).sum::<f64>();
        let stays = |i: usize| i >= 3 && state.common[i] <= 0.0 && pushed(i) <= 0.0;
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
    let law = Law::of(&state.common, problem.share);
    let below = |peak: &&Peak| law.parts(peak.at)[0] <= problem.floor;
    if let Some(peak) = peaks.iter().find(below) {
        return refuse(format!(
            "the peaks leave no Gaussian width at {:.3}: hold U and V, or X and Y",
            peak.at
        ));
    }
    let moving = moving(&state, &normals);
    let solved = problem.solve(&normals, &moving, 1.0e-9);
    let reduced = chi2 / (points - parameters) as f64;
    let esd = |variance: f64| (variance * reduced.max(1.0)).sqrt();
    let mut esds = [0.0; CONSTANTS];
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
                fwhm: law.fwhm(at).unwrap_or(0.0),
            });
        }
    }
    Ok(Found {
        law,
        esds,
        at_zero: std::array::from_fn(|i| from.free[i] && !moving.contains(&i)),
        peaks: found,
        rwp: (chi2 / total).sqrt(),
        chi2: reduced,
        points,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    const TRUE: Law = Law {
        widths: [4.0e-4, -2.0e-4, 1.5e-4, 0.006, 0.012],
        axial: [0.012, 0.012],
    };

    /// Peaks on a sloping background, with counts that scatter as they do.
    fn pattern(law: &Law, wavelengths: &Wavelengths) -> (Vec<f64>, Vec<f64>, Vec<f64>) {
        let rule = rule(40);
        let places: Vec<f64> = (0..26_000).map(|i| 12.0 + 0.005 * f64::from(i)).collect();
        let mut counts: Vec<f64> = places.iter().map(|x| 220.0 - x).collect();
        for n in 0..20 {
            let area = 900.0 / f64::from(1 + n % 4);
            for [at, strength, _] in wavelengths.lines(true_place(n)) {
                let shape = Shape::new(at, law.parts(at), law.axial, &rule);
                for (x, y) in places.iter().zip(&mut counts) {
                    *y += strength * area * shape.at(*x);
                }
            }
        }
        let mut seed = 7u64;
        let mut even = || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            (seed >> 11) as f64 / (1u64 << 53) as f64
        };
        for y in &mut counts {
            let normal = (-2.0 * (1.0 - even()).ln()).sqrt() * (2.0 * PI * even()).cos();
            *y = (*y + y.sqrt() * normal).max(1.0);
        }
        let errors = counts.iter().map(|y| y.sqrt()).collect();
        (places, counts, errors)
    }

    fn true_place(n: i32) -> f64 {
        18.0 + 5.3 * f64::from(n) + 0.37 * f64::from(n % 3)
    }

    fn fitted(wavelengths: &Wavelengths, start: &Start) -> Found {
        let (places, counts, errors) = pattern(&TRUE, wavelengths);
        let data = Data {
            places: &places,
            counts: &counts,
            errors: Some(&errors),
        };
        let mut peaks = crate::find(&data, wavelengths, &crate::Search::default()).unwrap();
        // So lopsided a peak as the first may be in the list as two; a person drops the weak one.
        peaks.retain(|peak| (0..20).any(|n| (peak.at - true_place(n)).abs() < 0.015));
        assert_eq!(peaks.len(), 20);
        law(&data, wavelengths, &peaks, start).unwrap()
    }

    #[test]
    fn the_law_behind_a_pattern_is_found() {
        let copper = Wavelengths(vec![[1.0, 1.0], [1.544_426 / 1.540_593, 0.5]]);
        let all = Start {
            law: Law::default(),
            free: [true; CONSTANTS],
        };
        for lines in [Wavelengths::default(), copper] {
            let found = fitted(&lines, &all);
            assert!((0.9..1.1).contains(&found.chi2), "{}", found.chi2);
            let is = [&found.law.widths[..], &[found.law.axial.iter().sum()]].concat();
            let expected = [&TRUE.widths[..], &[0.024]].concat();
            for i in 0..CONSTANTS {
                let off = (is[i] - expected[i]).abs();
                assert!(
                    off < 4.0 * found.esds[i],
                    "{} {is:?} {:?}",
                    NAMES[i],
                    found.esds
                );
            }
            for (n, peak) in found.peaks.iter().enumerate() {
                let place = true_place(n as i32);
                assert!(
                    (peak.at - place).abs() < 4.5 * peak.at_esd,
                    "{place} {peak:?}"
                );
                let fwhm = TRUE.fwhm(place).unwrap();
                assert!((peak.fwhm / fwhm - 1.0).abs() < 0.05, "{place} {peak:?}");
            }
        }
    }

    #[test]
    fn what_is_held_stays() {
        let mut law = TRUE;
        law.widths[2] = 0.0;
        law.widths[4] = 0.0;
        let found = fitted(
            &Wavelengths::default(),
            &Start {
                law,
                free: [false, false, true, false, true, false],
            },
        );
        assert_eq!(found.law.widths[..2], TRUE.widths[..2]);
        assert_eq!(found.law.axial, TRUE.axial);
        assert_eq!(found.esds[0], 0.0);
        assert!((found.law.widths[4] / TRUE.widths[4] - 1.0).abs() < 0.05);
    }

    #[test]
    fn both_parts_come_back_from_their_sum() {
        let [variance, lorentz] = [2.0e-4, 0.02];
        let [fwhm, eta] = joined(variance, lorentz);
        let [g, l] = divided(fwhm, eta);
        assert!((g / variance - 1.0).abs() < 0.02 && (l / lorentz - 1.0).abs() < 0.02);
    }

    #[test]
    fn too_few_peaks_are_refused() {
        let places: Vec<f64> = (0..100).map(f64::from).collect();
        let data = Data {
            places: &places,
            counts: &places,
            errors: None,
        };
        let start = Start {
            law: Law::default(),
            free: [true; CONSTANTS],
        };
        let refused = law(&data, &Wavelengths::default(), &[], &start).unwrap_err();
        assert!(refused.to_string().contains("as many peaks"), "{refused}");
    }
}
