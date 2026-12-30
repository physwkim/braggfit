//! Peaks of a pattern, found by the curvature of the data and fitted in groups with split
//! pseudo-Voigt functions on a straight background.

use std::borrow::Cow;

use crate::threads::each;
use serde::{Deserialize, Serialize};

use crate::index::smooth::{Kernel, Smoothing, runs};
use crate::index::solve::{invert, times};
use crate::index::{IndexError, refuse};

/// The points in use, by rising place.
#[derive(Clone, Copy, Debug)]
pub struct Data<'a> {
    pub places: &'a [f64],
    pub counts: &'a [f64],
    /// Taken from the scatter of the counts if there are none.
    pub errors: Option<&'a [f64]>,
}

/// The emission lines, for places that are angles 2θ in degrees: each with its wavelength over
/// that of the first and its intensity over that of the first. Empty for one line.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Wavelengths(pub Vec<[f64; 2]>);

#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct Search {
    /// How many standard deviations a peak stands out by.
    pub significance: f64,
    /// Full width at half maximum; found from the strongest peaks if it is not given.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub width: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub from: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub to: Option<f64>,
    /// Of the counts that peaks are looked for in; they are fitted to the measured ones.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub smoothing: Option<Smoothing>,
}

impl Default for Search {
    fn default() -> Self {
        Self {
            significance: 5.0,
            width: None,
            from: None,
            to: None,
            smoothing: None,
        }
    }
}

#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Peak {
    /// The top of the first emission line.
    pub at: f64,
    /// Infinite, like the others, where the data do not determine the value.
    #[serde(with = "infinite")]
    pub at_esd: f64,
    pub height: f64,
    #[serde(with = "infinite")]
    pub height_esd: f64,
    /// Full width at half maximum.
    pub fwhm: f64,
    #[serde(with = "infinite")]
    pub fwhm_esd: f64,
    pub area: f64,
    /// Lorentzian share.
    pub eta: f64,
    /// By which share of the mean the half width before the top is the larger one.
    pub skew: f64,
    /// Level of the background at the top and its slope.
    pub base: [f64; 2],
}

/// JSON has no infinity: it is `null` there.
mod infinite {
    use serde::{Deserialize, Deserializer, Serialize, Serializer};

    pub fn serialize<S: Serializer>(value: &f64, to: S) -> Result<S::Ok, S::Error> {
        value.is_finite().then_some(*value).serialize(to)
    }

    pub fn deserialize<'de, D: Deserializer<'de>>(from: D) -> Result<f64, D::Error> {
        Ok(Option::deserialize(from)?.unwrap_or(f64::INFINITY))
    }
}

impl Peak {
    /// How far its reflection may be from its place: three standard deviations, and no less than
    /// a part of the width, since asymmetry and overlap move a top by more than its error. For
    /// angles that part is 0.03° at most (Louër & Boultif 2014).
    pub fn tolerance(&self, angles: bool) -> f64 {
        let part = if angles {
            (self.fwhm / 3.0).min(0.03)
        } else {
            0.2 * self.fwhm
        };
        part.max((3.0 * self.at_esd).min(self.fwhm / 3.0))
    }
}

const LN2: f64 = std::f64::consts::LN_2;
/// FWHM of a Gaussian over its standard deviation.
const FWHM: f64 = 2.354_820_045;
/// Peaks nearer than this many widths share one width.
const TIED: f64 = 1.5;
/// How far a peak is followed, in widths.
const TAIL: f64 = 3.0;
/// Share of the wanted significance that a fitted peak has to keep.
const KEPT: f64 = 0.6;
/// Fewer widths than this say nothing of how the width changes with the place.
const SLOPED: usize = 8;
/// By how much of itself a tail may miss the counts. In 21 patterns of known cells 24 of the 26
/// lines between this and the whole of a tail are reflections; half of those below are none.
const MISFIT: f64 = 0.35;
/// A bump below this share of a strong line may be part of the shape of that line.
const COMPANION: f64 = 0.05;
/// The lines beside which the like of a companion is looked for: the next ones.
const NEXT: usize = 8;
const MOST_IN_GROUP: usize = 8;

impl Wavelengths {
    /// The places and strengths of all emission lines of a peak, with d(place)/d(first place).
    pub(crate) fn lines(&self, at: f64) -> impl Iterator<Item = [f64; 3]> + '_ {
        let (sine, cosine) = (0.5 * at).to_radians().sin_cos();
        let others = self.0.iter().filter(|line| line[0] != 1.0);
        std::iter::once([at, 1.0, 1.0]).chain(others.filter_map(move |&[ratio, strength]| {
            let other = ratio * sine;
            (other < 1.0).then(|| {
                let slope = ratio * cosine / (1.0 - other * other).sqrt();
                [2.0 * other.asin().to_degrees(), strength, slope]
            })
        }))
    }
}

/// The function of height 1 and its derivative by u, the distance in half widths.
fn shape(u: f64, eta: f64) -> (f64, f64) {
    let lorentz = (1.0 + u * u).recip();
    let gauss = (-LN2 * u * u).exp();
    (
        eta * lorentz + (1.0 - eta) * gauss,
        -2.0 * u * (eta * lorentz * lorentz + (1.0 - eta) * LN2 * gauss),
    )
}

/// The counts of a peak above its background.
pub fn profile(peak: &Peak, wavelengths: &Wavelengths, place: f64) -> f64 {
    let lines = wavelengths.lines(peak.at).map(|[at, strength, _]| {
        let side = if place < at { peak.skew } else { -peak.skew };
        let half = 0.5 * peak.fwhm * (1.0 + side);
        strength * shape((place - at) / half, peak.eta).0
    });
    peak.height * lines.sum::<f64>()
}

fn median(values: &mut [f64]) -> f64 {
    if values.is_empty() {
        return 0.0;
    }
    let middle = values.len() / 2;
    *values.select_nth_unstable_by(middle, f64::total_cmp).1
}

/// The width of one peak by place, from those of several places.
fn trend(widths: &[[f64; 2]], [first, last]: [f64; 2]) -> impl Fn(f64) -> f64 + use<> {
    // Overlapping peaks only widen: the narrower ones say what one peak is.
    let mut slopes = Vec::new();
    for (n, a) in widths.iter().enumerate() {
        for b in &widths[n + 1..] {
            if widths.len() >= SLOPED && a[0] != b[0] {
                slopes.push((a[1] / b[1]).ln() / (a[0] - b[0]));
            }
        }
    }
    let slope = median(&mut slopes);
    let mut levels: Vec<f64> = widths.iter().map(|k| k[1].ln() - slope * k[0]).collect();
    levels.sort_by(f64::total_cmp);
    let level = levels[(levels.len() - 1) * 2 / 5];
    move |x: f64| (level + slope * x.clamp(first, last)).exp()
}

/// By how much the widths of single peaks scatter around the usual one.
const SCATTER: f64 = 1.1;

/// How far the lines of each peak may lie from its top because it is wider than the usual peak at
/// its place: two equal lines of the usual width lie this far on both sides of a top as wide.
pub fn merged(peaks: &[Peak]) -> Vec<f64> {
    let known = peaks.iter().filter(|p| p.fwhm_esd < 0.2 * p.fwhm);
    let known: Vec<[f64; 2]> = known.map(|p| [p.at, p.fwhm]).collect();
    if known.len() < SLOPED {
        return vec![0.0; peaks.len()];
    }
    let ends = [f64::min, f64::max].map(|end| known.iter().map(|k| k[0]).reduce(end));
    let usual = trend(&known, ends.map(|end| end.expect("there is a known width")));
    // Widths need not rise or fall all the way, so that the neighbours are asked as well.
    let around = |at: f64| {
        let mut near = known.clone();
        near.sort_by(|a, b| (a[0] - at).abs().total_cmp(&(b[0] - at).abs()));
        median(&mut near[..SLOPED].iter().map(|k| k[1]).collect::<Vec<_>>())
    };
    let apart = |peak: &Peak| {
        let one = usual(peak.at).max(around(peak.at));
        if peak.fwhm - peak.fwhm_esd > SCATTER * one {
            0.425 * (peak.fwhm * peak.fwhm - one * one).sqrt()
        } else {
            0.0
        }
    };
    peaks.iter().map(apart).collect()
}

/// How many points a thread takes at a time.
const BLOCK: usize = 512;

struct Pattern<'a> {
    x: &'a [f64],
    y: Cow<'a, [f64]>,
    sigma: Vec<f64>,
    /// Runs of points without a gap.
    runs: Vec<std::ops::Range<usize>>,
    smoothing: Option<Smoothing>,
    threads: usize,
}

impl<'a> Pattern<'a> {
    fn new(data: &Data<'a>, search: &Search, threads: usize) -> Result<Self, IndexError> {
        if let Some(smoothing) = search.smoothing {
            smoothing.check()?;
        }
        let Data {
            places,
            counts,
            errors,
        } = *data;
        if counts.len() != places.len() || errors.is_some_and(|e| e.len() != places.len()) {
            return refuse("there are not as many counts as places");
        }
        if !places.windows(2).all(|p| p[1] > p[0]) {
            return refuse("the places do not rise");
        }
        let start = search
            .from
            .map_or(0, |x| places.partition_point(|p| *p < x));
        let end = (search.to).map_or(places.len(), |x| places.partition_point(|p| *p <= x));
        if end < start + 10 {
            return refuse("there are fewer than ten points in the range");
        }
        let (x, y) = (&places[start..end], &counts[start..end]);
        let runs = runs(x);
        let most = y.iter().copied().fold(0.0, f64::max);
        let sigma: Vec<f64> = match errors {
            Some(errors) => {
                let errors = &errors[start..end];
                let mut all: Vec<f64> = errors.iter().copied().filter(|e| *e > 0.0).collect();
                let usual = median(&mut all);
                let all = errors.iter().map(|e| if *e > 0.0 { *e } else { usual });
                all.map(|e| e.max(1.0e-9 * most)).collect()
            }
            None => {
                // One count, or less where the counts were divided by a time or a monitor.
                let mut above: Vec<f64> = y.iter().copied().filter(|y| *y > 0.0).collect();
                let least = median(&mut above).min(1.0);
                let roots: Vec<f64> = y.iter().map(|y| y.max(least).sqrt()).collect();
                let mut steps: Vec<f64> = (1..x.len() - 1)
                    .map(|i| {
                        let bend = y[i - 1] - 2.0 * y[i] + y[i + 1];
                        bend.abs() / (6f64.sqrt() * roots[i])
                    })
                    .collect();
                let factor = median(&mut steps) / 0.6745;
                // What has no scatter was calculated, and has the error of its digits at least.
                let floor = 1.0e-4 * most;
                roots.iter().map(|r| (factor * r).max(floor)).collect()
            }
        };
        if most <= 0.0 || !most.is_finite() || sigma.iter().any(|s| !(*s > 0.0 && s.is_finite())) {
            return refuse("there is nothing above zero in the range");
        }
        Ok(Self {
            x,
            y: y.into(),
            sigma,
            runs,
            smoothing: search.smoothing,
            threads,
        })
    }

    fn ends(&self) -> [f64; 2] {
        [self.x[0], self.x[self.x.len() - 1]]
    }

    fn run(&self, i: usize) -> std::ops::Range<usize> {
        let run = self.runs.partition_point(|r| r.end <= i);
        self.runs[run].clone()
    }

    /// The spacing of the points around one of them.
    fn step(&self, i: usize) -> f64 {
        let run = self.run(i);
        let (from, to) = (i.saturating_sub(2).max(run.start), (i + 2).min(run.end - 1));
        if to == from {
            return f64::INFINITY;
        }
        (self.x[to] - self.x[from]) / (to - from) as f64
    }

    /// Curvature of `y` at a point, smoothed by a Gaussian of `s` points, and its error.
    fn bend(&self, y: &[f64], i: usize, s: f64) -> Option<[f64; 2]> {
        let weights = self.bending(i, s)?;
        Some(self.weighted(&weights, i - weights.len() / 2, y))
    }

    /// As [`Self::bend`] of the counts after smoothing. The error takes in that their neighbours
    /// are no longer independent.
    fn smooth_bend(&self, by: &Kernel, y: &[f64], i: usize, s: f64) -> Option<[f64; 2]> {
        let run = self.run(i);
        let weights = self.bending(i, s)?;
        let first = i - weights.len() / 2;
        let points = weights.iter().zip(first..);
        let spread: Vec<_> = points.map(|(w, at)| (w, at, by.at(at, &run))).collect();
        let low = spread.iter().map(|(_, at, own)| at + 1 - own.len()).min()?;
        let high = spread.iter().map(|(_, at, own)| at + own.len()).max()?;
        let mut all = vec![0.0; high - low];
        for (w, at, own) in &spread {
            all[at - low] += *w * own[0];
            for (j, own) in own.iter().enumerate().skip(1) {
                all[at - j - low] += *w * own;
                all[at + j - low] += *w * own;
            }
        }
        Some(self.weighted(&all, low, y))
    }

    /// The sum of the counts from the point `first` on with these weights, and its error.
    fn weighted(&self, weights: &[f64], first: usize, y: &[f64]) -> [f64; 2] {
        let points = weights.iter().zip(first..);
        let [sum, error] = points.fold([0.0; 2], |[sum, error], (w, at)| {
            [sum + w * y[at], error + (w * self.sigma[at]).powi(2)]
        });
        [sum, error.sqrt()]
    }

    /// The weights of the points around one of them in its curvature.
    fn bending(&self, i: usize, s: f64) -> Option<Vec<f64>> {
        let run = self.run(i);
        let reach = (4.0 * s).ceil() as usize;
        let reach = reach.min(i - run.start).min(run.end - 1 - i);
        if (reach as f64) < 1.5 * s || reach < 2 {
            return None;
        }
        let weight = |j: usize| {
            let t = (j as f64 / s).powi(2);
            (1.0 - t) * (-0.5 * t).exp()
        };
        let half: Vec<f64> = (0..=reach).map(weight).collect();
        let total: f64 = half[0] + 2.0 * half[1..].iter().sum::<f64>();
        let mean = total / (2 * reach + 1) as f64;
        let around = (0..=2 * reach).map(|k| half[k.abs_diff(reach)] - mean);
        Some(around.collect())
    }

    /// The width of the peaks by place, from the scale at which the strongest bend most.
    fn width(&self) -> Result<impl Fn(f64) -> f64 + use<>, IndexError> {
        let mut found: Vec<[f64; 4]> = Vec::new();
        let most = (self.x.len() as f64 / 30.0).clamp(4.0, 80.0);
        let mut s = 0.8;
        let mut layers: Vec<(f64, Vec<[f64; 2]>)> = Vec::new();
        while s < most {
            let layer = each(self.threads, self.x.len(), BLOCK, |i| {
                let [bend, error] = self.bend(&self.y, i, s).unwrap_or([0.0, 1.0]);
                [bend / s.powf(1.5), bend / error]
            });
            layers.push((s, layer));
            s *= 1.25;
        }
        for (n, (s, layer)) in layers.iter().enumerate() {
            let near = s.ceil() as usize;
            for i in 0..layer.len() {
                let [value, significance] = layer[i];
                if significance < 10.0 {
                    continue;
                }
                let around = i.saturating_sub(near)..(i + near + 1).min(layer.len());
                let top = |layer: &[[f64; 2]]| {
                    layer[around.clone()].iter().all(|other| other[0] <= value)
                };
                let below = n == 0 || top(&layers[n - 1].1);
                if top(layer) && below && layers.get(n + 1).is_none_or(|l| top(&l.1)) {
                    // A parabola in the logarithm of the scale through the three layers.
                    let ends = [n.checked_sub(1), Some(n + 1)]
                        .map(|m| m.and_then(|m| layers.get(m)).map(|l| l.1[i][0]));
                    let shift = match ends {
                        [Some(a), Some(b)] if a + b < 2.0 * value => {
                            (0.5 * (a - b) / (a - 2.0 * value + b)).clamp(-0.5, 0.5)
                        }
                        _ => 0.0,
                    };
                    let width = FWHM * s * 1.25f64.powf(shift) * self.step(i);
                    found.push([self.x[i], width, significance, *s * self.step(i)]);
                }
            }
        }
        found.sort_by(|a, b| b[2].total_cmp(&a[2]));
        let mut kept: Vec<[f64; 4]> = Vec::new();
        for peak in found {
            if kept
                .iter()
                .all(|k| (k[0] - peak[0]).abs() > 2.0 * k[3].max(peak[3]))
            {
                kept.push(peak);
            }
            if kept.len() == 40 {
                break;
            }
        }
        if kept.is_empty() {
            return refuse("no peak stands out from the scatter of the data");
        }
        let kept: Vec<[f64; 2]> = kept.iter().map(|k| [k[0], k[1]]).collect();
        Ok(trend(&kept, self.ends()))
    }

    /// What the peaks leave over, known the less the more of it they took.
    fn without(&self, peaks: &[Peak], wavelengths: &Wavelengths) -> Self {
        let taken = each(self.threads, self.x.len(), BLOCK, |i| {
            let x = self.x[i];
            let near = peaks.partition_point(|p| p.at < x - 30.0 * p.fwhm);
            let close = peaks[near..]
                .iter()
                .take_while(|p| p.at < x + 30.0 * p.fwhm);
            close.map(|p| profile(p, wavelengths, x)).sum::<f64>()
        });
        let points = self.y.iter().zip(&self.sigma).zip(&taken);
        let (y, sigma) = points
            .map(|((y, sigma), sum)| (y - sum, sigma.hypot(COMPANION * sum)))
            .unzip();
        Self {
            x: self.x,
            y: Cow::Owned(y),
            sigma,
            runs: self.runs.clone(),
            smoothing: self.smoothing,
            threads: self.threads,
        }
    }

    /// The tops of the curvature of `y` that stand out, with their curvature.
    fn tops(
        &self,
        y: &[f64],
        width: &(dyn Fn(f64) -> f64 + Sync),
        significance: f64,
    ) -> Vec<[f64; 2]> {
        let kernel = self.smoothing.map(Kernel::new);
        let bends = each(self.threads, self.x.len(), BLOCK, |i| {
            let s = 0.8 * width(self.x[i]) / FWHM / self.step(i);
            let bend = match &kernel {
                Some(by) => self.smooth_bend(by, y, i, s.max(0.8)),
                None => self.bend(y, i, s.max(0.8)),
            };
            bend.unwrap_or([0.0, 1.0])
        });
        let mut tops = Vec::new();
        for i in 1..bends.len() - 1 {
            let [a, b, c] = [bends[i - 1][0], bends[i][0], bends[i + 1][0]];
            if b > a && b >= c && b > significance * bends[i][1] {
                let shift = 0.5 * (a - c) / (a - 2.0 * b + c);
                let step = if shift < 0.0 {
                    self.x[i] - self.x[i - 1]
                } else {
                    self.x[i + 1] - self.x[i]
                };
                tops.push([self.x[i] + shift * step, b]);
            }
        }
        tops
    }
}

impl Pattern<'_> {
    fn search(
        &self,
        wavelengths: &Wavelengths,
        search: &Search,
        width: &(dyn Fn(f64) -> f64 + Sync),
        scales: &[f64],
    ) -> Vec<Peak> {
        let mut tops = self.tops(&self.y, width, search.significance);
        // What the other emission lines of a stronger peak explain is no peak of its own.
        let all = tops.clone();
        tops.retain(|&[at, bend]| {
            !all.iter().any(|&[strong, more]| {
                let mut lines = wavelengths.lines(strong).skip(1);
                strong < at
                    && lines.any(|[line, strength, _]| {
                        (line - at).abs() < 0.4 * width(at) && bend < 1.6 * strength * more
                    })
            })
        });
        let mut places: Vec<f64> = tops.iter().map(|top| top[0]).collect();
        let mut peaks = fitted(self, wavelengths, &places, width, Some(search.significance));
        // A shoulder is seen in what the first peaks leave over, and lines that are too weak to show a
        // top of their own as one broad one.
        for &scale in scales {
            let left = self.without(&peaks, wavelengths);
            let more = left.tops(&left.y, &|x| scale * width(x), search.significance);
            let more = more.iter().map(|top| top[0]);
            let more: Vec<f64> = more
                .filter(|x| {
                    let far = |p: &Peak| (p.at - x).abs() > 0.4 * scale * width(*x);
                    peaks.iter().all(far)
                })
                .flat_map(|x| match scale {
                    1.0 => vec![x],
                    _ => left.resolved(x, scale, wavelengths, width, search.significance, self),
                })
                .collect();
            if more.is_empty() {
                continue;
            }
            places = peaks.iter().map(|p| p.at).chain(more).collect();
            places.sort_by(f64::total_cmp);
            peaks = fitted(self, wavelengths, &places, width, Some(search.significance));
        }
        // One that is broader than the others may be two as well.
        let mut places = Vec::new();
        for (i, peak) in peaks.iter().enumerate() {
            let usual = width(peak.at);
            if peak.fwhm - 2.0 * peak.fwhm_esd < 1.4 * usual {
                places.push(peak.at);
                continue;
            }
            let others: Vec<Peak> = (peaks.iter().enumerate())
                .filter(|(j, _)| *j != i)
                .map(|(_, p)| p.clone())
                .collect();
            let left = self.without(&others, wavelengths);
            let scale = (peak.fwhm / usual).min(3.0);
            let two = left.resolved(
                peak.at,
                scale,
                wavelengths,
                width,
                search.significance,
                self,
            );
            if two.len() == 2 {
                places.extend(two);
            } else {
                places.push(peak.at);
            }
        }
        if places.len() > peaks.len() {
            places.sort_by(f64::total_cmp);
            peaks = fitted(self, wavelengths, &places, width, Some(search.significance));
        }
        peaks
    }

    /// Whether what is left of the pattern has the like of `weak` beside the `lines` next to
    /// `strong` too: at the same distance in widths, or in wavelength if the places are `angles`.
    fn repeats(&self, weak: &Peak, strong: &Peak, lines: &[Peak], angles: bool) -> bool {
        // A line that was split has its height in two.
        let height = |own: &Peak| {
            let near = lines.iter().filter(|p| (p.at - own.at).abs() < own.fwhm);
            near.map(|p| p.height).sum::<f64>()
        };
        let share = weak.height / height(strong);
        let one = Wavelengths::default();
        // Of the curvature at a place in errors: what is expected of the companion of a line, and
        // what of it is found.
        let look = |other: &Peak, place: f64| {
            let i = self.x.partition_point(|x| *x < place);
            if i == 0 || i == self.x.len() {
                return None;
            }
            let like = Peak {
                at: self.x[i],
                height: share * height(other),
                ..other.clone()
            };
            let s = (0.8 * other.fwhm / FWHM / self.step(i)).max(0.8);
            let weights = self.bending(i, s)?;
            let first = i - weights.len() / 2;
            let [bend, error] = self.weighted(&weights, first, &self.y);
            let points = weights.iter().zip(&self.x[first..]);
            let expected: f64 = points.map(|(w, x)| w * profile(&like, &one, *x)).sum();
            (expected > 0.0).then_some([expected / error, bend.min(expected) / error])
        };
        // The shape of the lines changes along the pattern.
        let away = |own: &Peak| (own.at - strong.at).abs();
        let mut next: Vec<&Peak> = (lines.iter())
            .filter(|own| away(own) > strong.fwhm)
            .collect();
        next.sort_by(|a, b| away(a).total_cmp(&away(b)));
        next.truncate(NEXT);
        let is_shared = |place: &dyn Fn(&Peak) -> f64| {
            let seen = next.iter().filter_map(|own| look(own, place(own)));
            let seen: Vec<[f64; 2]> = seen
                .map(|[expected, found]| [found * expected, expected * expected])
                .collect();
            let found: f64 = seen.iter().map(|own| own[0]).sum();
            let whole: f64 = seen.iter().map(|own| own[1]).sum();
            // One of them may have a line of its own there.
            let most = seen.iter().max_by(|a, b| a[0].total_cmp(&b[0]));
            let Some([most, its]) = most else {
                return false;
            };
            // A bump that was found is mostly one that the scatter has raised.
            found > 3.0 * whole.sqrt()
                && found - most > 2.0 * (whole - its).sqrt()
                && found > whole / 3.0
        };
        let tan = |at: f64| (0.5 * at).to_radians().tan();
        let far = weak.at - strong.at;
        [0.0, -0.25, 0.25, -0.5, 0.5].iter().any(|by| {
            is_shared(&|own| own.at + (far / strong.fwhm + by) * own.fwhm)
                || angles
                    && is_shared(&|own| own.at + far * tan(own.at) / tan(strong.at) + by * own.fwhm)
        })
    }

    /// The places of two lines of the usual width where they explain a broad top of what is left of
    /// the pattern better than one line of any width, and else its own.
    fn resolved(
        &self,
        x: f64,
        scale: f64,
        wavelengths: &Wavelengths,
        width: &dyn Fn(f64) -> f64,
        significance: f64,
        pattern: &Self,
    ) -> Vec<f64> {
        let usual = width(x);
        let range = [x - 1.5 * scale * usual, x + 1.5 * scale * usual];
        let broad = |_: f64| scale * usual;
        let (one, alone) = Group::new(self, wavelengths, &[x], &broad, range).fit();
        let (at, whole) = (one[0].at, one[0].fwhm);
        // Beside a stronger peak it may be the misfit of that one's tail.
        let i = self.x.partition_point(|x| *x < at).min(self.x.len() - 1);
        if one[0].height < MISFIT * (pattern.y[i] - self.y[i]) {
            return Vec::new();
        }
        let apart = 0.85 * (whole * whole - usual * usual).max(0.0).sqrt();
        if apart < 0.4 * usual {
            return vec![at];
        }
        let clear = |p: &Peak| p.height > KEPT * significance * p.height_esd;
        // Two Gaussians that together have this width, equal or one of them three times the other.
        let starts = [[0.5, 0.5], [0.29, 0.87], [0.87, 0.29]];
        // What a pair has more than one line has to pay for itself: a place, and a width where that
        // is not the usual one.
        let mut best: Option<(Vec<Peak>, f64)> = None;
        for (more, range_of_width) in [(1.0, [1.0, 1.0]), (2.0, [0.7, 1.5])] {
            for [left, right] in starts {
                let places = [at - left * apart, at + right * apart];
                let two = Group::new(self, wavelengths, &places, width, range);
                let two = two.pair(range_of_width);
                let free = two.x.len().saturating_sub(7 + more as usize).max(1) as f64;
                let (two, both) = two.fit();
                let price = more * (both / free).max(1.0) * (free + 8.0).ln();
                if best.as_ref().is_none_or(|b| both + price < b.1) {
                    best = Some((two, both + price));
                }
            }
        }
        let (two, both) = best.expect("there are six tries");
        if both < alone && two.iter().all(clear) {
            two.iter().map(|p| p.at).collect()
        } else {
            vec![at]
        }
    }
}

/// The peaks of a pattern, by rising place. They do not depend on the threads, 0 for one on each
/// processor.
pub fn find(
    data: &Data<'_>,
    wavelengths: &Wavelengths,
    search: &Search,
    threads: usize,
) -> Result<Vec<Peak>, IndexError> {
    if !(search.significance > 0.0 && search.significance.is_finite()) {
        return refuse("the significance of a peak is a number above zero");
    }
    let pattern = Pattern::new(data, search, threads)?;
    let mut width = widths(&pattern, search)?;
    if search.width.is_none() {
        // Fitted, a peak has its own width, without that of its neighbours and other lines.
        let first = pattern.search(wavelengths, search, &width, &[1.0]);
        let known = first.iter().filter(|p| p.fwhm_esd < 0.2 * p.fwhm);
        let known: Vec<[f64; 2]> = known.map(|p| [p.at, p.fwhm]).collect();
        if !known.is_empty() {
            width = Box::new(trend(&known, pattern.ends()));
        }
    }
    let peaks = pattern.search(wavelengths, search, &width, &[1.0, 2.0, 3.0]);
    if peaks.is_empty() {
        return refuse("no peak stands out from the scatter of the data");
    }
    Ok(peaks)
}

/// Which peaks are part of the shape of the strong ones: a weak one beside a strong one whose like
/// stands at the same distance from the other strong ones too. The end of the band of a
/// monochromator and weak lines of the source make such.
pub fn repeated(
    data: &Data<'_>,
    wavelengths: &Wavelengths,
    peaks: &[Peak],
    search: &Search,
    threads: usize,
) -> Result<Vec<bool>, IndexError> {
    let pattern = Pattern::new(data, search, threads)?;
    let beside = |weak: &Peak, strong: &Peak| {
        let far = (weak.at - strong.at).abs() / strong.fwhm;
        weak.height < COMPANION * strong.height && far < 2.0 * TAIL + 1.0
    };
    let is_line = |own: &&Peak| !peaks.iter().any(|strong| beside(own, strong));
    let lines: Vec<Peak> = peaks.iter().filter(is_line).cloned().collect();
    let left = pattern.without(&lines, wavelengths);
    // Only an angle has several wavelengths.
    let angles = wavelengths.0.len() > 1;
    let is_repeated = |weak: &Peak| {
        let mut strong = lines.iter().filter(|strong| beside(weak, strong));
        strong.any(|strong| left.repeats(weak, strong, &lines, angles))
    };
    Ok(each(threads, peaks.len(), 1, |i| is_repeated(&peaks[i])))
}

/// The peaks at these places, each kept however weak it is.
pub fn fit(
    data: &Data<'_>,
    wavelengths: &Wavelengths,
    places: &[f64],
    search: &Search,
    threads: usize,
) -> Result<Vec<Peak>, IndexError> {
    let pattern = Pattern::new(data, search, threads)?;
    let mut places = places.to_vec();
    places.sort_by(f64::total_cmp);
    let [first, last] = pattern.ends();
    if let Some(place) = places.iter().find(|p| !(**p >= first && **p <= last)) {
        return refuse(format!("a peak at {place} is not among the data in use"));
    }
    if let Some(two) = places.windows(2).find(|two| two[0] == two[1]) {
        return refuse(format!("there are two peaks at {}", two[0]));
    }
    let width = widths(&pattern, search)?;
    Ok(fitted(&pattern, wavelengths, &places, &width, None))
}

fn widths(
    pattern: &Pattern<'_>,
    search: &Search,
) -> Result<Box<dyn Fn(f64) -> f64 + Sync>, IndexError> {
    match search.width {
        Some(width) if width > 0.0 && width.is_finite() => Ok(Box::new(move |_| width)),
        Some(_) => refuse("the width of a peak is above zero"),
        None => Ok(Box::new(pattern.width()?)),
    }
}

/// The peaks at these places. With a significance the weak ones are left out, else all stay.
fn fitted(
    pattern: &Pattern<'_>,
    wavelengths: &Wavelengths,
    places: &[f64],
    width: &(dyn Fn(f64) -> f64 + Sync),
    significance: Option<f64>,
) -> Vec<Peak> {
    let usual: Vec<[f64; 2]> = places.iter().map(|x| [*x, width(*x)]).collect();
    let first = grouped(pattern, wavelengths, &usual, width, None);
    // A broad one needs more of the background around it, and then its neighbours too.
    let own = |([at, usual], peak): (&[f64; 2], &Peak)| {
        let known = peak.fwhm_esd < 0.5 * peak.fwhm;
        let broad = if known { peak.fwhm } else { 0.0 };
        [*at, broad.clamp(*usual, 2.0 * usual)]
    };
    let own: Vec<[f64; 2]> = usual.iter().zip(&first).map(own).collect();
    let mut peaks = grouped(pattern, wavelengths, &own, width, significance);
    peaks.sort_by(|a, b| a.at.total_cmp(&b.at));
    peaks
}

/// The peaks from their places and expected widths, those that overlap together.
fn grouped(
    pattern: &Pattern<'_>,
    wavelengths: &Wavelengths,
    places: &[[f64; 2]],
    width: &(dyn Fn(f64) -> f64 + Sync),
    significance: Option<f64>,
) -> Vec<Peak> {
    let last = |at: f64| wavelengths.lines(at).map(|l| l[0]).fold(at, f64::max);
    let mut groups: Vec<Vec<[f64; 2]>> = Vec::new();
    for &[place, wide] in places {
        match groups.last_mut() {
            Some(group)
                if place - last(group[group.len() - 1][0])
                    < TAIL * wide.max(group[group.len() - 1][1])
                    && (group.len() < MOST_IN_GROUP
                        || place - group[group.len() - 1][0] < 0.8 * wide) =>
            {
                group.push([place, wide]);
            }
            _ => groups.push(vec![[place, wide]]),
        }
    }
    let one = |n: usize| {
        let group = &groups[n];
        let (first, end) = (group[0], group[group.len() - 1]);
        let (from, to) = (first[0], last(end[0]));
        let mut range = [from - TAIL * first[1], to + TAIL * end[1]];
        if n > 0 {
            let before = &groups[n - 1];
            let before = last(before[before.len() - 1][0]).min(from);
            range[0] = range[0].max(0.5 * (from + before));
        }
        if let Some(after) = groups.get(n + 1) {
            range[1] = range[1].min(0.5 * (after[0][0] + to.min(after[0][0])));
            range[1] = range[1].max(end[0] + 0.3 * end[1]);
        }
        let mut group: Vec<f64> = group.iter().map(|g| g[0]).collect();
        loop {
            let found = Group::new(pattern, wavelengths, &group, width, range)
                .fit()
                .0;
            let weak = significance.and_then(|least| {
                let ratios = found.iter().enumerate().map(|(i, p)| {
                    let sure = p.height / p.height_esd;
                    (i, if sure.is_finite() { sure } else { 0.0 })
                });
                let weakest = ratios.min_by(|a, b| a.1.total_cmp(&b.1));
                weakest.filter(|w| w.1 < KEPT * least).map(|w| w.0)
            });
            match weak {
                Some(weak) if group.len() > 1 => drop(group.remove(weak)),
                Some(_) => return Vec::new(),
                None => return found,
            }
        }
    };
    each(pattern.threads, groups.len(), 1, one)
        .into_iter()
        .flatten()
        .collect()
}

/// Parameters: level, slope, η, skew, then the widths, then place and height of every peak.
struct Group<'a> {
    x: &'a [f64],
    y: &'a [f64],
    sigma: &'a [f64],
    wavelengths: &'a Wavelengths,
    /// The width that each peak has.
    width: Vec<usize>,
    widths: usize,
    start: Vec<f64>,
    usual: f64,
    centre: f64,
    /// The least and the largest width, in usual ones.
    limits: [f64; 2],
}

impl<'a> Group<'a> {
    fn new(
        pattern: &'a Pattern<'a>,
        wavelengths: &'a Wavelengths,
        places: &[f64],
        width: &dyn Fn(f64) -> f64,
        [from, to]: [f64; 2],
    ) -> Self {
        let mut start = pattern.x.partition_point(|x| *x < from);
        let mut end = pattern.x.partition_point(|x| *x <= to);
        let least = 5 + 3 * places.len();
        while end - start < least && (start > 0 || end < pattern.x.len()) {
            start = start.saturating_sub(1);
            end = (end + 1).min(pattern.x.len());
        }
        let (x, y) = (&pattern.x[start..end], &pattern.y[start..end]);
        let usual = width(0.5 * (places[0] + places[places.len() - 1]));
        let mut own = vec![0];
        for two in places.windows(2) {
            let new = usize::from(two[1] - two[0] > TIED * usual);
            own.push(own[own.len() - 1] + new);
        }
        let widths = own[own.len() - 1] + 1;
        let edge = (y.len() / 8).max(1);
        let mean = |y: &[f64]| y.iter().sum::<f64>() / y.len() as f64;
        let (left, right) = (mean(&y[..edge]), mean(&y[y.len() - edge..]));
        let centre = 0.5 * (x[0] + x[x.len() - 1]);
        let slope = (right - left) / (x[x.len() - 1] - x[0]);
        let mut all = vec![0.5 * (left + right), slope, 0.5, 0.0];
        all.extend(vec![usual; widths]);
        for &place in places {
            let i = x.partition_point(|x| *x < place).clamp(1, x.len() - 1);
            let above = y[i].max(y[i - 1]) - (all[0] + slope * (place - centre));
            all.extend([place, above.max(pattern.sigma[start + i])]);
        }
        Self {
            x,
            y,
            sigma: &pattern.sigma[start..end],
            wavelengths,
            width: own,
            widths,
            start: all,
            usual,
            centre,
            limits: [0.3, 3.0],
        }
    }

    /// The two lines with one width within these limits.
    fn pair(mut self, limits: [f64; 2]) -> Self {
        self.limits = limits;
        self.start.drain(5..4 + self.widths);
        self.widths = 1;
        self.width.fill(0);
        self
    }

    /// χ², and the normal matrix and the right side if they are wanted.
    fn normal(&self, p: &[f64], full: bool) -> (f64, Vec<f64>, Vec<f64>) {
        let n = p.len();
        let (mut matrix, mut right) = (vec![0.0; n * n], vec![0.0; n]);
        let mut chi2 = 0.0;
        let mut row = vec![0.0; n];
        let lines: Vec<Vec<[f64; 3]>> = (0..self.width.len())
            .map(|i| self.wavelengths.lines(p[4 + self.widths + 2 * i]).collect())
            .collect();
        let (eta, skew) = (p[2], p[3]);
        for ((&x, &y), &sigma) in self.x.iter().zip(self.y).zip(self.sigma) {
            row.fill(0.0);
            row[0] = 1.0;
            row[1] = x - self.centre;
            let mut sum = p[0] + p[1] * row[1];
            for (i, lines) in lines.iter().enumerate() {
                let place = 4 + self.widths + 2 * i;
                let height = p[place + 1];
                let width = p[4 + self.width[i]];
                for &[at, strength, slope] in lines {
                    let side = if x < at { 1.0 } else { -1.0 };
                    let half = 0.5 * width * (1.0 + side * skew);
                    let u = (x - at) / half;
                    let (value, by_u) = shape(u, eta);
                    let strength = strength * height;
                    sum += strength * value;
                    if full {
                        row[place] -= strength * by_u / half * slope;
                        row[place + 1] += value * strength / height;
                        row[4 + self.width[i]] -= strength * by_u * u / width;
                        row[3] -= strength * by_u * u / half * 0.5 * width * side;
                        row[2] += strength * (shape(u, 1.0).0 - shape(u, 0.0).0);
                    }
                }
            }
            let weight = sigma.powi(-2);
            chi2 += weight * (y - sum).powi(2);
            if full {
                for i in 0..n {
                    right[i] += weight * row[i] * (y - sum);
                    for j in 0..=i {
                        matrix[i * n + j] += weight * row[i] * row[j];
                    }
                }
            }
        }
        for i in 0..n {
            for j in 0..i {
                matrix[j * n + i] = matrix[i * n + j];
            }
        }
        (chi2, matrix, right)
    }

    fn bounded(&self, p: &mut [f64]) {
        p[2] = p[2].clamp(0.0, 1.0);
        p[3] = p[3].clamp(-0.7, 0.7);
        let [least, most] = self.limits;
        for width in &mut p[4..4 + self.widths] {
            *width = width.clamp(least * self.usual, most * self.usual);
        }
        for i in 0..self.width.len() {
            let place = 4 + self.widths + 2 * i;
            let start = self.start[place];
            p[place] = p[place].clamp(start - self.usual, start + self.usual);
            p[place + 1] = p[place + 1].max(1.0e-6 * self.sigma[0]);
        }
    }

    /// With the χ² that is left.
    fn fit(&self) -> (Vec<Peak>, f64) {
        let n = self.start.len();
        let mut p = self.start.clone();
        let mut damping = 1.0e-2;
        let (mut chi2, mut matrix, mut right) = self.normal(&p, true);
        for _ in 0..60 {
            let mut damped = matrix.clone();
            for i in 0..n {
                damped[i * n + i] *= 1.0 + damping;
                damped[i * n + i] += 1.0e-30;
            }
            let Some(inverse) = invert(&damped, n) else {
                damping *= 10.0;
                if damping > 1.0e8 {
                    break;
                }
                continue;
            };
            let step = times(&inverse, &right);
            let mut next: Vec<f64> = p.iter().zip(&step).map(|(p, s)| p + s).collect();
            self.bounded(&mut next);
            let better = self.normal(&next, false).0;
            if better < chi2 {
                let done = chi2 - better < 1.0e-4 * (chi2 / self.x.len() as f64).max(1.0);
                p = next;
                (chi2, matrix, right) = self.normal(&p, true);
                damping = (0.2 * damping).max(1.0e-9);
                if done {
                    break;
                }
            } else {
                damping *= 8.0;
                if damping > 1.0e8 {
                    break;
                }
            }
        }
        for i in 0..n {
            matrix[i * n + i] = matrix[i * n + i] * (1.0 + 1.0e-9) + 1.0e-30;
        }
        let inverse = invert(&matrix, n);
        let free = self.x.len().saturating_sub(n).max(1) as f64;
        let scale = (chi2 / free).max(1.0);
        let esd = |i: usize| {
            let inverse = inverse.as_ref();
            inverse.map_or(f64::INFINITY, |m| (m[i * n + i] * scale).sqrt())
        };
        let peaks = (0..self.width.len())
            .map(|i| {
                let place = 4 + self.widths + 2 * i;
                let width = 4 + self.width[i];
                let [at, height, fwhm, eta] = [p[place], p[place + 1], p[width], p[2]];
                let gauss = 0.5 * (std::f64::consts::PI / LN2).sqrt();
                let factor = eta * std::f64::consts::FRAC_PI_2 + (1.0 - eta) * gauss;
                Peak {
                    at,
                    at_esd: esd(place),
                    height,
                    height_esd: esd(place + 1),
                    fwhm,
                    fwhm_esd: esd(width),
                    area: height * fwhm * factor,
                    eta,
                    skew: p[3],
                    base: [p[0] + p[1] * (at - self.centre), p[1]],
                }
            })
            .collect();
        (peaks, chi2)
    }
}
