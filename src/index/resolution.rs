//! One law of the peak widths fitted to all peaks of a pattern together. The places and areas are
//! free, so neither a cell nor a structure is needed: the pseudo-Voigt function of Thompson, Cox &
//! Hastings, J. Appl. Cryst. 20 (1987) 79, spread by axial divergence as Finger, Cox & Jephcoat,
//! J. Appl. Cryst. 27 (1994) 892, have it.

use std::f64::consts::{LN_2, PI};

use crate::index::solve::{invert, times};
pub use crate::index::together::Fitted;
use crate::index::together::{Depth, Shared, fit};
use crate::index::{Data, IndexError, Peak, Wavelengths, refuse};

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
    /// Of the place of a point, in steps to the next; above 0 the distance to the curve is made
    /// least along both axes.
    pub place_error: f64,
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
/// S/L + H/L from which a free one starts, as its slope is zero at zero.
const DIVERGENCE: f64 = 0.02;

impl Law {
    fn of(p: &[f64], share: f64) -> Self {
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
            .then(|| voigt(variance, lorentz)[0])
    }
}

/// FWHM and Lorentzian share of both parts together.
#[must_use]
pub fn voigt(variance: f64, lorentz: f64) -> [f64; 2] {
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
        let [fwhm, eta] = voigt(variance, lorentz);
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

/// The law over a scan of angles, with S/L and H/L at this ratio.
struct Angles<'a> {
    wavelengths: &'a Wavelengths,
    rule: Vec<[f64; 2]>,
    share: f64,
    /// Least Gaussian variance.
    floor: f64,
}

impl Angles<'_> {
    fn law(&self, constants: &[f64]) -> Law {
        Law::of(constants, self.share)
    }
}

impl Shared for Angles<'_> {
    fn len(&self) -> usize {
        CONSTANTS
    }

    fn bounds(&self, constant: usize) -> [f64; 2] {
        match constant {
            0..3 => [f64::NEG_INFINITY, f64::INFINITY],
            AXIAL => [0.0, 0.5],
            _ => [0.0, f64::INFINITY],
        }
    }

    fn lines(&self, at: f64) -> Vec<[f64; 3]> {
        self.wavelengths.lines(at).collect()
    }

    fn draw(&self, constants: &[f64], at: f64, x: &[f64], depth: Depth) -> Vec<f64> {
        let law = self.law(constants);
        let [variance, lorentz] = law.parts(at);
        let parts = [variance.max(self.floor), lorentz.max(0.0)];
        let [variance, lorentz] = parts;
        let shape = |at: f64, parts, axial| Shape::new(at, parts, axial, &self.rule);
        let base = shape(at, parts, law.axial);
        let columns = depth.columns(CONSTANTS);
        let mut drawn = vec![0.0; columns * x.len()];
        for (row, &x) in drawn.chunks_exact_mut(columns).zip(x) {
            row[0] = base.at(x);
        }
        let mut slopes = |by: f64, low: Shape, high: Shape, to: &[(usize, f64)]| {
            for (row, &x) in drawn.chunks_exact_mut(columns).zip(x) {
                let change = (high.at(x) - low.at(x)) / by;
                for &(column, factor) in to {
                    row[column] = factor * change;
                }
            }
        };
        if depth == Depth::Value {
            return drawn;
        }
        let step = 1.0e-3 * base.fwhm;
        slopes(
            2.0 * step,
            shape(at - step, parts, law.axial),
            shape(at + step, parts, law.axial),
            &[(1, 1.0)],
        );
        if depth == Depth::Slope {
            return drawn;
        }
        let theta = (0.5 * at).to_radians();
        let tan = theta.tan();
        let by = 1.0e-3 * (variance + base.fwhm.powi(2) / TO_FWHM);
        let low = (variance - by).max(0.0);
        slopes(
            variance + by - low,
            shape(at, [low, lorentz], law.axial),
            shape(at, [variance + by, lorentz], law.axial),
            &[(2, tan * tan), (3, tan), (4, 1.0)],
        );
        let low = (lorentz - step).max(0.0);
        slopes(
            lorentz + step - low,
            shape(at, [variance, low], law.axial),
            shape(at, [variance, lorentz + step], law.axial),
            &[(5, 1.0 / theta.cos()), (6, tan)],
        );
        let sum = constants[AXIAL];
        if sum > 0.0 {
            let by = 1.0e-3 * sum;
            let with = |sum: f64| [self.share * sum, (1.0 - self.share) * sum];
            slopes(
                2.0 * by,
                shape(at, parts, with(sum - by)),
                shape(at, parts, with(sum + by)),
                &[(2 + AXIAL, 1.0)],
            );
        }
        drawn
    }

    fn fwhm(&self, constants: &[f64], at: f64) -> f64 {
        self.law(constants).fwhm(at).unwrap_or(0.0)
    }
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
    let narrowest = peaks.iter().map(|p| p.fwhm).fold(f64::INFINITY, f64::min);
    let free: Vec<usize> = (0..CONSTANTS).filter(|i| from.free[*i]).collect();
    let shared = Angles {
        wavelengths,
        rule: rule(12),
        share: if s + h > 0.0 { s / (s + h) } else { 0.5 },
        floor: 1.0e-4 * narrowest * narrowest / TO_FWHM,
    };
    let start = start(peaks, from).to_vec();
    let fit = fit(data, &shared, peaks, &[start], &free, from.place_error)?;
    let law = shared.law(&fit.constants);
    let below = |peak: &&Peak| law.parts(peak.at)[0] <= shared.floor;
    if let Some(peak) = peaks.iter().find(below) {
        return refuse(format!(
            "the peaks leave no Gaussian width at {:.3}: hold U and V, or X and Y",
            peak.at
        ));
    }
    Ok(Found {
        law,
        esds: std::array::from_fn(|i| fit.esds[i]),
        at_zero: std::array::from_fn(|i| fit.at_bound[i]),
        rwp: fit.rwp(),
        chi2: fit.reduced(),
        points: fit.points,
        peaks: fit.peaks,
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
        let mut peaks =
            crate::index::find(&data, wavelengths, &crate::index::Search::default(), 0).unwrap();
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
            place_error: 0.0,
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

    /// The points of a pattern whose places are off by about two fifths of a step.
    #[test]
    fn places_that_scatter_are_met_along_both_axes() {
        let step = 0.02;
        let mut seed = 11u64;
        let mut normal = || {
            let mut even = || {
                seed = seed
                    .wrapping_mul(6_364_136_223_846_793_005)
                    .wrapping_add(1_442_695);
                (seed >> 11) as f64 / (1u64 << 53) as f64
            };
            let far = (-2.0 * (1.0 - even()).ln()).sqrt();
            far * (2.0 * PI * even()).cos()
        };
        let rule = rule(40);
        let law_of = Law {
            axial: [0.0; 2],
            ..TRUE
        };
        let shapes = (0..20)
            .map(|n| Shape::new(true_place(n), law_of.parts(true_place(n)), [0.0; 2], &rule));
        let shapes: Vec<Shape> = shapes.collect();
        let places: Vec<f64> = (0..5_500).map(|i| 12.0 + step * f64::from(i)).collect();
        let count = |x: &f64| {
            let true_x = x + 0.4 * step * normal();
            let peaks: f64 = shapes.iter().map(|own| own.at(true_x)).sum();
            let own = 200.0 + 3000.0 * peaks;
            own + own.sqrt() * normal()
        };
        let counts: Vec<f64> = places.iter().map(count).collect();
        let data = Data {
            places: &places,
            counts: &counts,
            errors: None,
        };
        let peaks: Vec<Peak> = (0..20)
            .map(|n| Peak {
                at: true_place(n) + 0.004,
                fwhm: law_of.fwhm(true_place(n)).unwrap(),
                area: 2800.0,
                ..Peak::default()
            })
            .collect();
        let run = |place_error: f64| {
            let mut free = [true; CONSTANTS];
            free[5] = false;
            let start = Start {
                law: Law::default(),
                free,
                place_error,
            };
            law(&data, &Wavelengths::default(), &peaks, &start).unwrap()
        };
        let [plain, both] = [0.0, 0.4].map(run);
        assert!(plain.chi2 > 3.0, "{}", plain.chi2);
        assert!((0.85..1.15).contains(&both.chi2), "{}", both.chi2);
        let miss = |found: &Found| -> f64 {
            let at = found.peaks.iter().enumerate();
            at.map(|(n, own)| (own.at - true_place(n as i32)).powi(2))
                .sum()
        };
        assert!(
            miss(&both) < miss(&plain),
            "{} {}",
            miss(&both),
            miss(&plain)
        );
        for (n, own) in both.peaks.iter().enumerate() {
            assert!(
                (own.at - true_place(n as i32)).abs() < 4.5 * own.at_esd,
                "{own:?}"
            );
        }
        for (i, letter) in NAMES.iter().enumerate().take(5) {
            let off = (both.law.widths[i] - TRUE.widths[i]).abs();
            assert!(off < 4.0 * both.esds[i], "{letter} {:?}", both.law);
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
                place_error: 0.0,
            },
        );
        assert_eq!(found.law.widths[..2], TRUE.widths[..2]);
        assert_eq!(found.law.axial, TRUE.axial);
        assert_eq!(found.esds[0], 0.0);
        assert!((found.law.widths[4] / TRUE.widths[4] - 1.0).abs() < 0.05);
        // Also beyond what the fit itself would go to.
        let mut start = Start {
            law: TRUE,
            free: [false, false, true, true, true, false],
            place_error: 0.0,
        };
        start.law.axial = [0.3, 0.3];
        let found = fitted(&Wavelengths::default(), &start);
        assert_eq!(found.law.axial, [0.3, 0.3]);
    }

    #[test]
    fn both_parts_come_back_from_their_sum() {
        let [variance, lorentz] = [2.0e-4, 0.02];
        let [fwhm, eta] = voigt(variance, lorentz);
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
            place_error: 0.0,
        };
        let refused = law(&data, &Wavelengths::default(), &[], &start).unwrap_err();
        assert!(refused.to_string().contains("as many peaks"), "{refused}");
    }
}
