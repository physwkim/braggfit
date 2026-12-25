//! One law of the peak shapes over times of flight fitted to all peaks of a pattern together, and
//! after it shapes of their own for single peaks: back-to-back exponentials, Von Dreele, Jorgensen
//! & Windsor, J. Appl. Cryst. 15 (1982) 581, under the pseudo-Voigt function of Thompson, Cox &
//! Hastings.

use std::f64::consts::LN_2;
use std::ops::Range;

use crate::resolution::voigt;
use crate::solve::{invert, times};
pub use crate::together::Fitted;
use crate::together::{Depth, Shared, Together, fit};
use crate::{Data, IndexError, Peak, refuse};

/// What the constants add up to at a d-spacing.
pub const PARTS: usize = 4;
pub const PART_NAMES: [&str; PARTS] = ["sigma²", "gamma", "alpha", "beta"];
const GAMMA: usize = 1;

pub const CONSTANTS: usize = 14;
/// Each with its part and the power of d that it goes with. The Gaussian variance is in µs², the
/// Lorentzian FWHM in µs, the rates in 1/µs. The first of every part is its constant term.
pub const LAW: [(&str, usize, f64); CONSTANTS] = [
    ("sigma0", 0, 0.0),
    ("sigma1", 0, 2.0),
    ("sigma2", 0, 4.0),
    ("sigma_over_d2", 0, -2.0),
    ("sigma_times_d", 0, 1.0),
    ("gamma0", 1, 0.0),
    ("gamma1", 1, 1.0),
    ("gamma2", 1, 2.0),
    ("alpha0", 2, 0.0),
    ("alpha1", 2, -1.0),
    ("alphaQ", 2, -0.5),
    ("beta0", 3, 0.0),
    ("beta1", 3, -4.0),
    ("betaQ", 3, -2.0),
];

/// Value and slopes by position, FWHM, η, rise and fall of a peak of area 1, at a time from that of
/// the pulse, for FWHM and η and the rates of rise and fall.
pub type Pulse = fn(f64, [f64; 2], [f64; 2]) -> [f64; 6];

#[derive(Clone, Debug)]
pub struct Start {
    /// Where the values do not give a shape for every peak, the widths of the peaks give the start
    /// of those that are free.
    pub values: [f64; CONSTANTS],
    pub free: [bool; CONSTANTS],
    /// The parts of which every peak, or group of peaks that overlap, gets a value of its own
    /// after the fit of the law.
    pub own: [bool; PARTS],
    /// As of [`crate::resolution::Start::place_error`].
    pub place_error: f64,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Shaped {
    pub peak: Fitted,
    pub spacing: f64,
    /// By [`PART_NAMES`].
    pub parts: [f64; PARTS],
    /// Of those that are its own, else 0; infinite where the peak does not determine the value.
    pub esds: [f64; PARTS],
}

#[derive(Clone, Debug, PartialEq)]
pub struct Found {
    pub values: [f64; CONSTANTS],
    /// Infinite where the peaks do not determine the value, 0 for one that was held.
    pub esds: [f64; CONSTANTS],
    /// Those that ended at their bound, zero.
    pub at_zero: [bool; CONSTANTS],
    /// As they were given.
    pub peaks: Vec<Shaped>,
    pub rwp: f64,
    /// Reduced.
    pub chi2: f64,
    pub points: usize,
}

/// The parts at a d-spacing.
#[must_use]
pub fn parts(values: &[f64], spacing: f64) -> [f64; PARTS] {
    let mut parts = [0.0; PARTS];
    for (value, (_, part, power)) in values.iter().zip(LAW) {
        parts[part] += value * spacing.powf(power);
    }
    parts
}

struct Times<'a> {
    pulse: Pulse,
    spacing: &'a dyn Fn(f64) -> f64,
    least: [f64; PARTS],
}

impl Times<'_> {
    /// Kept where there is a peak.
    fn kept(&self, constants: &[f64], at: f64) -> [f64; PARTS] {
        let parts = parts(constants, (self.spacing)(at));
        std::array::from_fn(|i| parts[i].max(self.least[i]))
    }
}

impl Shared for Times<'_> {
    fn len(&self) -> usize {
        CONSTANTS
    }

    fn bounds(&self, constant: usize) -> [f64; 2] {
        let least = match LAW[constant].1 == GAMMA {
            true => 0.0,
            false => f64::NEG_INFINITY,
        };
        [least, f64::INFINITY]
    }

    fn lines(&self, at: f64) -> Vec<[f64; 3]> {
        vec![[at, 1.0, 1.0]]
    }

    fn draw(&self, constants: &[f64], at: f64, x: &[f64], depth: Depth) -> Vec<f64> {
        let spacing = (self.spacing)(at);
        let powers = LAW.map(|(_, part, power)| (part, spacing.powf(power)));
        let slopes = |by_part: [f64; PARTS], drawn: &mut Vec<f64>| {
            drawn.extend(powers.map(|(part, power)| by_part[part] * power));
        };
        draw(self.pulse, self.kept(constants, at), at, x, depth, slopes)
    }

    fn fwhm(&self, constants: &[f64], at: f64) -> f64 {
        fwhm(self.pulse, self.kept(constants, at))
    }
}

/// Parts that belong to one peak each, or to several that are nearer to each other than their
/// width, beside those of the law. The constants are those parts themselves, peak after peak.
struct Singly<'a> {
    law: &'a Times<'a>,
    constants: &'a [f64],
    own: &'a [usize],
    /// Where the peaks began, with the number of the first peak that shares its values.
    tops: Vec<(f64, usize)>,
}

impl Singly<'_> {
    /// Where the constants of the peak at `at` begin.
    fn first(&self, at: f64) -> usize {
        let after = self.tops.partition_point(|top| top.0 < at);
        let near = [after.saturating_sub(1), after.min(self.tops.len() - 1)];
        let far = |i: usize| (self.tops[i].0 - at).abs();
        let nearest = near[usize::from(far(near[1]) < far(near[0]))];
        self.tops[nearest].1 * self.own.len()
    }

    fn parts(&self, constants: &[f64], at: f64) -> [f64; PARTS] {
        let mut parts = self.law.kept(self.constants, at);
        for (&part, value) in self.own.iter().zip(&constants[self.first(at)..]) {
            parts[part] = *value;
        }
        parts
    }
}

impl Shared for Singly<'_> {
    fn len(&self) -> usize {
        self.own.len() * self.tops.len()
    }

    fn bounds(&self, constant: usize) -> [f64; 2] {
        let part = self.own[constant % self.own.len()];
        [self.law.least[part], f64::INFINITY]
    }

    fn lines(&self, at: f64) -> Vec<[f64; 3]> {
        self.law.lines(at)
    }

    fn draw(&self, constants: &[f64], at: f64, x: &[f64], depth: Depth) -> Vec<f64> {
        let first = self.first(at);
        let slopes = |by_part: [f64; PARTS], drawn: &mut Vec<f64>| {
            let from = drawn.len();
            drawn.resize(from + self.len(), 0.0);
            for (i, &part) in self.own.iter().enumerate() {
                drawn[from + first + i] = by_part[part];
            }
        };
        let parts = self.parts(constants, at);
        draw(self.law.pulse, parts, at, x, depth, slopes)
    }

    fn fwhm(&self, constants: &[f64], at: f64) -> f64 {
        fwhm(self.law.pulse, self.parts(constants, at))
    }
}

/// `slopes` adds those by the constants, from those by the parts.
fn draw(
    pulse: Pulse,
    [variance, lorentz, rise, fall]: [f64; PARTS],
    at: f64,
    x: &[f64],
    depth: Depth,
    slopes: impl Fn([f64; PARTS], &mut Vec<f64>),
) -> Vec<f64> {
    let widths = voigt(variance, lorentz);
    // FWHM and η by the variance and by the Lorentzian width.
    let by = |low: [f64; 2], high: [f64; 2], step: f64| -> [f64; 2] {
        std::array::from_fn(|i| (high[i] - low[i]) / step)
    };
    let step = 1.0e-4 * variance;
    let by_variance = by(
        voigt(variance - step, lorentz),
        voigt(variance + step, lorentz),
        2.0 * step,
    );
    let step = 1.0e-4 * widths[0];
    let low = (lorentz - step).max(0.0);
    let by_lorentz = by(
        voigt(variance, low),
        voigt(variance, lorentz + step),
        lorentz + step - low,
    );
    let mut drawn = Vec::new();
    for x in x {
        let all = pulse(x - at, widths, [rise, fall]);
        let [value, by_place, by_fwhm, by_eta, by_rise, by_fall] = all;
        drawn.push(value);
        if depth != Depth::Value {
            drawn.push(by_place);
        }
        if depth == Depth::All {
            let of = |[fwhm, eta]: [f64; 2]| by_fwhm * fwhm + by_eta * eta;
            slopes(
                [of(by_variance), of(by_lorentz), by_rise, by_fall],
                &mut drawn,
            );
        }
    }
    drawn
}

/// Of the whole shape that these parts give.
#[must_use]
pub fn fwhm(pulse: Pulse, [variance, lorentz, rise, fall]: [f64; PARTS]) -> f64 {
    let widths = voigt(variance, lorentz);
    let reach = widths[0] + rise.recip() + fall.recip();
    let value = |x: f64| pulse(x, widths, [rise, fall])[0];
    // The peak has one top, so thirds of the range close in on it.
    let [mut low, mut high] = [-reach, reach];
    for _ in 0..80 {
        let third = (high - low) / 3.0;
        if value(low + third) < value(high - third) {
            low += third;
        } else {
            high -= third;
        }
    }
    let top = 0.5 * (low + high);
    let half = 0.5 * value(top);
    let side = |to: f64| {
        let [mut inside, mut outside] = [top, top + to];
        while value(outside) > half {
            outside += to;
        }
        for _ in 0..60 {
            let middle = 0.5 * (inside + outside);
            if value(middle) > half {
                inside = middle;
            } else {
                outside = middle;
            }
        }
        inside
    };
    side(reach) - side(-reach)
}

/// Whether there is a peak with these parts.
#[must_use]
pub fn is_shape(parts: [f64; PARTS]) -> bool {
    (0..PARTS).all(|i| parts[i] > 0.0 || (i == GAMMA && parts[i] == 0.0))
}

/// Values that give about the widths of these peaks: spacing and FWHM.
fn from_widths(peaks: &[[f64; 2]], start: &Start) -> [f64; CONSTANTS] {
    let mut values = start.values;
    let targets = |fwhm: f64| {
        let variance = (0.7 * fwhm).powi(2) / (8.0 * LN_2);
        [variance, 0.15 * fwhm, 5.0 / fwhm, 2.5 / fwhm]
    };
    for part in 0..PARTS {
        let of_part = (0..CONSTANTS).filter(|i| LAW[*i].1 == part);
        let (free, held): (Vec<usize>, Vec<usize>) = of_part.partition(|i| start.free[*i]);
        let Some(&first) = free.first() else {
            continue;
        };
        for &i in &free {
            values[i] = 0.0;
        }
        let term = |i: usize, spacing: f64| spacing.powf(LAW[i].2);
        // What is left for the free ones, by what is wanted.
        let left = peaks.iter().map(|&[spacing, fwhm]| {
            let held: f64 = held.iter().map(|&i| values[i] * term(i, spacing)).sum();
            let target = targets(fwhm)[part];
            (spacing, target, ((target - held) / target).max(0.1))
        });
        let left: Vec<(f64, f64, f64)> = left.collect();
        let n = free.len();
        let (mut matrix, mut right) = (vec![0.0; n * n], vec![0.0; n]);
        for &(spacing, target, share) in &left {
            for a in 0..n {
                let of_a = term(free[a], spacing) / target;
                right[a] += of_a * share;
                for b in 0..n {
                    matrix[a * n + b] += of_a * term(free[b], spacing) / target;
                }
            }
        }
        let found = invert(&matrix, n).map(|inverse| times(&inverse, &right));
        let good = found.filter(|found| {
            let bounded = part != GAMMA || found.iter().all(|value| *value >= 0.0);
            bounded
                && left.iter().all(|&(spacing, target, share)| {
                    let own = free
                        .iter()
                        .zip(found)
                        .map(|(&i, value)| value * term(i, spacing));
                    own.sum::<f64>() > 0.2 * share * target
                })
        });
        if let Some(good) = good {
            for (&i, value) in free.iter().zip(good) {
                values[i] = value;
            }
        } else {
            let mut one: Vec<f64> = (left.iter())
                .map(|&(spacing, target, share)| share * target / term(first, spacing))
                .collect();
            one.sort_by(f64::total_cmp);
            values[first] = one[one.len() / 2];
        }
    }
    values
}

/// Fits the constants that are free with the times and areas of these peaks, which are times of
/// flight in µs, by rising time; `spacing` gives the d-spacing (Å) of a time.
pub fn law(
    data: &Data<'_>,
    pulse: Pulse,
    spacing: &dyn Fn(f64) -> f64,
    peaks: &[Peak],
    from: &Start,
) -> Result<Found, IndexError> {
    if !from.free.contains(&true) && !from.own.contains(&true) {
        return refuse("no constant is free");
    }
    if peaks.is_empty() {
        return refuse("there are no peaks");
    }
    for (part, name) in PART_NAMES.iter().enumerate() {
        let wanted = (0..CONSTANTS).filter(|&i| from.free[i] && LAW[i].1 == part);
        let wanted = wanted.count();
        if wanted > peaks.len() {
            return refuse(format!(
                "{wanted} constants of {name} need as many peaks, and there are {}",
                peaks.len()
            ));
        }
    }
    if !peaks.is_sorted_by(|a, b| a.at < b.at) {
        return refuse("the peaks have to be by rising place, no two at one");
    }
    let of = |peak: &Peak| [spacing(peak.at), peak.fwhm];
    let widths: Vec<[f64; 2]> = peaks.iter().map(of).collect();
    let good = |own: &[f64; 2]| own.iter().all(|value| *value > 0.0 && value.is_finite());
    if !widths.iter().all(good) {
        return refuse("the peaks have to be times with a d-spacing and a width");
    }
    let wide = || widths.iter().map(|own| own[1]);
    let narrowest = wide().fold(f64::INFINITY, f64::min);
    let widest = wide().fold(0.0, f64::max);
    let shared = Times {
        pulse,
        spacing,
        least: [
            1.0e-4 * narrowest * narrowest / (8.0 * LN_2),
            0.0,
            0.02 / widest,
            0.02 / widest,
        ],
    };
    let refuse_below = |values: &[f64], at: f64, least: [f64; PARTS]| {
        let parts = parts(values, spacing(at));
        let below =
            (0..PARTS).find(|&i| parts[i] < least[i] || (i != GAMMA && parts[i] <= least[i]));
        match below {
            Some(i) => refuse(format!(
                "no {} is left for the peak at {at:.1}: free other constants of it or hold it at a \
                 value",
                PART_NAMES[i]
            )),
            None => Ok(parts),
        }
    };
    let good = |values: &[f64; CONSTANTS]| {
        let mut all = widths.iter().map(|own| parts(values, own[0]));
        all.all(is_shape)
    };
    let guess = from_widths(&widths, from);
    let starts: Vec<Vec<f64>> = [from.values, guess]
        .into_iter()
        .filter(good)
        .map(|own| own.to_vec())
        .collect();
    if starts.is_empty() {
        let at = |own: &&Peak| !is_shape(parts(&guess, spacing(own.at)));
        let first = peaks.iter().find(at).map_or(0.0, |peak| peak.at);
        refuse_below(&guess, first, [0.0; PARTS])?;
    }
    let free: Vec<usize> = (0..CONSTANTS).filter(|i| from.free[*i]).collect();
    let all = fit(data, &shared, peaks, &starts, &free, from.place_error)?;
    let mut shapes = Vec::with_capacity(peaks.len());
    for peak in &all.peaks {
        shapes.push(Shaped {
            peak: *peak,
            spacing: spacing(peak.at),
            parts: refuse_below(&all.constants, peak.at, shared.least)?,
            esds: [0.0; PARTS],
        });
    }
    let own: Vec<usize> = (0..PARTS).filter(|part| from.own[*part]).collect();
    let mut sums = measure(&all);
    if !own.is_empty() {
        sums = [0.0; 4];
        for group in &all.groups {
            let (one, singly) = by_themselves(data, &shared, peaks, &all, group, &own, from)?;
            for (sum, own) in sums.iter_mut().zip(measure(&one)) {
                *sum += own;
            }
            for (i, peak) in group.clone().zip(&one.peaks) {
                let first = singly.first(peak.at);
                let mut esds = [0.0; PARTS];
                for (&part, constant) in own.iter().zip(first..) {
                    // At its least value a part says nothing but that it is small.
                    esds[part] = match one.at_bound[constant] {
                        true => f64::INFINITY,
                        false => one.esds[constant],
                    };
                }
                shapes[i] = Shaped {
                    peak: *peak,
                    spacing: spacing(peak.at),
                    parts: singly.parts(&one.constants, peak.at),
                    esds,
                };
            }
        }
    }
    let [chi2, total, points, parameters] = sums;
    Ok(Found {
        values: std::array::from_fn(|i| all.constants[i]),
        esds: std::array::from_fn(|i| all.esds[i]),
        at_zero: std::array::from_fn(|i| all.at_bound[i]),
        peaks: shapes,
        rwp: (chi2 / total).sqrt(),
        chi2: chi2 / (points - parameters),
        points: points as usize,
    })
}

/// Fits the peaks of a group with values of `own` for each, from those of the law.
fn by_themselves<'a>(
    data: &Data<'_>,
    law: &'a Times<'a>,
    peaks: &[Peak],
    all: &'a Together,
    group: &Range<usize>,
    own: &'a [usize],
    from: &Start,
) -> Result<(Together, Singly<'a>), IndexError> {
    let fitted = &all.peaks[group.clone()];
    let near = fitted
        .iter()
        .zip(&peaks[group.clone()])
        .map(|(own, peak)| Peak {
            at: own.at,
            area: own.area,
            ..peak.clone()
        });
    let near: Vec<Peak> = near.collect();
    let mut tops: Vec<(f64, usize)> = Vec::with_capacity(near.len());
    let mut start = Vec::with_capacity(near.len() * own.len());
    for (i, peak) in fitted.iter().enumerate() {
        let shares = tops
            .last()
            .filter(|_| peak.at - fitted[i - 1].at < peak.fwhm);
        tops.push((peak.at, shares.map_or(i, |before| before.1)));
        let parts = law.kept(&all.constants, peak.at);
        start.extend(own.iter().map(|part| parts[*part]));
    }
    let free = tops.iter().enumerate().filter(|(i, top)| *i == top.1);
    let free = free.flat_map(|(i, _)| i * own.len()..(i + 1) * own.len());
    let free: Vec<usize> = free.collect();
    let singly = Singly {
        law,
        constants: &all.constants,
        own,
        tops,
    };
    let one = fit(data, &singly, &near, &[start], &free, from.place_error)?;
    Ok((one, singly))
}

fn measure(of: &Together) -> [f64; 4] {
    [of.chi2, of.total, of.points as f64, of.parameters as f64]
}
