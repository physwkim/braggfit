//! What the pairs beyond the last distance have at the cut-off, from the reflections near it.
//!
//! The curve that is cut fades to 0 beyond the last distance, by which every reflection is as wide
//! as the wave of that length, and one near Qmax is cut in part. The pairs that the fade leaves
//! out are a sum of reflections with a smooth envelope that is 0 up to the last distance, so
//! that only those near Qmax have a part there after the cut.

use super::super::pattern::execution;
use super::{Pairs, Tensor, Thermal, Which, along, dot, fourier, smooth, times};
use std::f64::consts::PI;

/// Points of the envelope with their mirror images, and their distance (Å).
const SIZE: usize = 8192;
const STEP: f64 = 0.5;
/// Width σ of a reflection without qdamp (Å⁻¹).
const LINE: f64 = 0.003;
/// Farthest reflection from Qmax that counts (Å⁻¹).
const NEAR: f64 = 1.0;
/// Over this (Å⁻¹) before [`NEAR`] they come in, as the curve would jump when a cell moves one
/// across.
const ENTRY: f64 = 0.25;
/// Their parts are taken this far (Å⁻¹) to both sides of Qmax: less, and the curve would jump
/// when one moves across it.
const SPAN: f64 = 2.0;
/// Greatest value of an envelope that has no effect.
const NOTHING: f64 = 1.0e-6;
/// Distances whose sums run side by side.
const LANES: usize = 8;

/// The envelope of the pairs left out at a distance, and its slopes with qdamp and the size of the particles.
pub(super) type Envelope<'a> = &'a (dyn Fn(f64) -> [f64; 3] + Sync);

/// The composition: count/mean², and by wanted parameter its relative slope less that of the
/// volume.
pub(super) struct Norm<'a> {
    pub value: f64,
    pub slopes: &'a [f64],
}

struct Line {
    /// Distance from Qmax in nodes.
    place: f64,
    area: f64,
    /// By wanted parameter, of place and area.
    slopes: Vec<[f64; 2]>,
}

/// The curve and its slopes at the distances `r`; none if there is nothing to add.
pub(super) fn beyond(
    pairs: &Pairs,
    wanted: &[Which],
    qmax: f64,
    norm: &Norm,
    left_out: Envelope,
    r: &[f64],
) -> Vec<Vec<f64>> {
    let terms = pairs.terms;
    let width = 2.0 * PI / (SIZE as f64 * STEP);
    // The far peaks are wider than U alone by the terms of the distance, taken for the mean atom.
    let (mean, by_mean) = mean_square(pairs, wanted.len());
    let damping = qmax * qmax * mean;
    let joint = |r: f64| terms.qbroad.powi(2) * r * r - terms.delta1 / r - terms.delta2 / (r * r);
    let shape = |which: Option<&Which>, r: f64| -> f64 {
        let [value, by_qdamp, by_size] = left_out(r);
        if value == 0.0 && by_size == 0.0 {
            return 0.0;
        }
        let own = (-damping * joint(r) - 0.5 * (LINE * r).powi(2)).exp();
        own * match which {
            None => value,
            // By the mean U.
            Some(Which::Structure { .. }) => -value * qmax * qmax * joint(r),
            Some(Which::Delta1) => value * damping / r,
            Some(Which::Delta2) => value * damping / (r * r),
            Some(Which::Qbroad) => -2.0 * value * damping * terms.qbroad * r * r,
            Some(Which::Qdamp) => by_qdamp,
            Some(Which::Diameter | Which::Thickness) => by_size,
            Some(Which::Ratio | Which::Sharpening) => 0.0,
        }
    };
    let sample = |which: Option<&Which>| -> Vec<f64> {
        (0..=SIZE / 2)
            .map(|k| shape(which, STEP * k as f64))
            .collect()
    };
    let whole = sample(None);
    if whole.iter().all(|v| *v < NOTHING) {
        return Vec::new();
    }
    let whole = spectrum(&whole);
    let lines = lines(pairs, wanted, qmax, norm, width);
    let nodes = (SPAN / width).ceil() as usize;
    let mut areas = vec![0.0; 2 * nodes + 1];
    for line in &lines {
        spread(&mut areas, nodes, line.place, [line.area, 0.0]);
    }
    // What is below the cut-off by the curve, by the width of its lines and by each parameter.
    let structure = |which: &&Which| matches!(which, Which::Structure { .. });
    let by_width = wanted.iter().find(structure);
    let cuts = execution().map_ordered(2 + wanted.len(), 2, |i| {
        let through = |which: &Which| across(&areas, &spectrum(&sample(Some(which))), nodes, width);
        match i {
            0 => Some(across(&areas, &whole, nodes, width)),
            1 => by_width.map(through),
            _ => match &wanted[i - 2] {
                Which::Structure { .. } => {
                    let mut moved = vec![0.0; 2 * nodes + 1];
                    for line in &lines {
                        let [by_place, by_area] = line.slopes[i - 2];
                        let by = [by_area, line.area * by_place];
                        spread(&mut moved, nodes, line.place, by);
                    }
                    Some(across(&moved, &whole, nodes, width))
                }
                Which::Ratio | Which::Sharpening => None,
                which => Some(through(which)),
            },
        }
    });
    let blocks = execution().map_ordered(r.len().div_ceil(LANES), 2, |block| {
        let near: [f64; LANES] =
            std::array::from_fn(|i| r.get(block * LANES + i).copied().unwrap_or(0.0));
        let waves: Vec<[f64; LANES]> = (0..=2 * nodes)
            .map(|j| qmax + (j as f64 - nodes as f64) * width)
            .map(|q| near.map(|r| (q * r).sin()))
            .collect();
        let one = |cut: &Option<Vec<f64>>| {
            let mut sums = [0.0; LANES];
            for (wave, cut) in waves.iter().zip(cut.iter().flatten()) {
                for (sum, wave) in sums.iter_mut().zip(wave) {
                    *sum += wave * cut;
                }
            }
            sums
        };
        cuts.iter().map(one).collect::<Vec<_>>()
    });
    let mut out = (0..cuts.len()).map(|i| {
        let own = blocks.iter().flat_map(|block| block[i]);
        own.take(r.len()).collect::<Vec<f64>>()
    });
    let curve = out.next().expect("the curve comes first");
    let by_width = out.next().expect("the width comes next");
    let slopes = wanted
        .iter()
        .zip(out)
        .enumerate()
        .map(|(column, (which, mut own))| {
            if structure(&which) {
                for (y, by) in own.iter_mut().zip(&by_width) {
                    *y += by_mean[column] * by;
                }
            }
            own
        });
    std::iter::once(curve).chain(slopes).collect()
}

/// The mean U of the atoms by the square of their weight, and its slopes by wanted parameter.
fn mean_square(pairs: &Pairs, wanted: usize) -> (f64, Vec<f64>) {
    let metric = &pairs.metric;
    let third = |u: &[f64; 6], one: [f64; 3], other: [f64; 3], direct: &Tensor| {
        let [xx, yy, zz, yz, xz, xy] = *u;
        let rows = [[xx, xy, xz], [xy, yy, yz], [xz, yz, zz]];
        let row = |i: usize| {
            let own: [f64; 3] = std::array::from_fn(|j| rows[i][j] * direct[i][j]);
            one[i] * dot(own, other)
        };
        (row(0) + row(1) + row(2)) / 3.0
    };
    let lengths = metric.lengths;
    let atoms = &pairs.crystal.atoms;
    let each = atoms.iter().map(|atom| match &atom.thermal {
        Thermal::Isotropic(u) => *u,
        Thermal::Anisotropic(u) => third(u, lengths, lengths, &metric.direct),
    });
    let each: Vec<f64> = each.collect();
    let weights = atoms.iter().map(|a| (a.occupancy * a.weight).powi(2));
    let weights: Vec<f64> = weights.collect();
    let size: f64 = weights.iter().sum();
    let mean = weights.iter().zip(&each).map(|(w, u)| w * u).sum::<f64>() / size;
    let mut slopes = vec![0.0; wanted];
    for change in &pairs.changes {
        let mut by = 0.0;
        for (i, atom) in atoms.iter().enumerate() {
            let shift = change.atoms[i].unwrap_or_default();
            by += 2.0 * atom.occupancy * atom.weight.powi(2) * shift.occupancy * (each[i] - mean);
            by += weights[i]
                * match (&atom.thermal, &change.metric) {
                    (Thermal::Isotropic(_), _) => shift.displacement[0],
                    (Thermal::Anisotropic(u), slope) => {
                        third(&shift.displacement, lengths, lengths, &metric.direct)
                            + slope.as_ref().map_or(0.0, |slope| {
                                2.0 * third(u, slope.lengths, lengths, &metric.direct)
                                    + third(u, lengths, lengths, &slope.direct)
                            })
                    }
                };
        }
        slopes[change.column] = by / size;
    }
    (mean, slopes)
}

/// 1/π of the cosine transform of an even curve, at the nodes from 0 on.
fn spectrum(half: &[f64]) -> Vec<f64> {
    let waves: Vec<[f64; 2]> = (0..SIZE / 2)
        .map(|k| {
            let (sin, cos) = (2.0 * PI * k as f64 / SIZE as f64).sin_cos();
            [cos, -sin]
        })
        .collect();
    let mut values: Vec<[f64; 2]> = (0..SIZE).map(|k| [half[k.min(SIZE - k)], 0.0]).collect();
    fourier(&mut values, &waves);
    let own = values.iter().take(SIZE / 2);
    own.map(|[v, _]| v * STEP / (2.0 * PI)).collect()
}

/// The part of the reflections above the cut-off that is below it, less that of those below it
/// that is above it.
fn across(areas: &[f64], spectrum: &[f64], nodes: usize, width: f64) -> Vec<f64> {
    let mut out = vec![0.0; areas.len()];
    let back: Vec<f64> = spectrum[..=2 * nodes].iter().rev().copied().collect();
    for (j, area) in areas.iter().enumerate().filter(|(_, a)| **a != 0.0) {
        let (range, own, sign) = if j > nodes {
            (0..=nodes, &back[2 * nodes - j..], width)
        } else {
            (nodes..=2 * nodes, &spectrum[nodes - j..], -width)
        };
        let factor = sign * area;
        for (out, by) in out[range].iter_mut().zip(own) {
            *out += factor * by;
        }
    }
    out[nodes] *= 0.5;
    out
}

/// Adds a value, and a slope times the change of the place, to the six nodes about a place.
fn spread(areas: &mut [f64], nodes: usize, place: f64, [value, moved]: [f64; 2]) {
    let below = place.floor();
    let t = place - below + 2.0;
    let first = (below as i64 + nodes as i64 - 2) as usize;
    for i in 0..6 {
        let (mut weight, mut slope) = (1.0, 0.0);
        for j in (0..6).filter(|&j| j != i) {
            let by = 1.0 / f64::from(i - j);
            slope = (slope * (t - f64::from(j)) + weight) * by;
            weight *= (t - f64::from(j)) * by;
        }
        areas[first + i as usize] += value * weight + moved * slope;
    }
}

fn lines(pairs: &Pairs, wanted: &[Which], qmax: f64, norm: &Norm, width: f64) -> Vec<Line> {
    let metric = &pairs.metric;
    let atoms = &pairs.crystal.atoms;
    let [low, high] = [(qmax - NEAR).max(0.0), qmax + NEAR].map(|q| q * q);
    let [hs, ks, ls] = std::array::from_fn(|i| {
        (metric.direct[i][i].sqrt() * (qmax + NEAR) / (2.0 * PI)).floor() as i32
    });
    // -G* dG G*, the slope of the reciprocal metric, between the indices.
    let turned = |change: &super::MetricSlope, h: [f64; 3]| {
        let own = times(&metric.reciprocal, h);
        -dot(own, times(&change.direct, own))
    };
    let mut near = Vec::new();
    for h in 0..=hs {
        for k in if h == 0 { 0 } else { -ks }..=ks {
            for l in if h == 0 && k == 0 { 1 } else { -ls }..=ls {
                let hkl = [h, k, l].map(f64::from);
                let square = 4.0 * PI * PI * dot(hkl, times(&metric.reciprocal, hkl));
                if square > low && square < high {
                    near.push((hkl, square));
                }
            }
        }
    }
    execution().map_ordered(near.len(), 16, |i| {
        let (hkl, square) = near[i];
        let q = square.sqrt();
        let s: [f64; 3] = std::array::from_fn(|i| hkl[i] * metric.lengths[i]);
        let waves: Vec<[f64; 2]> = (atoms.iter())
            .map(|atom| {
                let still = match &atom.thermal {
                    Thermal::Isotropic(u) => 0.5 * u * square,
                    Thermal::Anisotropic(u) => 2.0 * PI * PI * along(u, s, s)[0],
                };
                let size = atom.weight * (-still).exp();
                let (sin, cos) = (2.0 * PI * dot(hkl, atom.xyz)).sin_cos();
                [size * cos, size * sin]
            })
            .collect();
        let mut sum = [0.0; 2];
        for (atom, wave) in atoms.iter().zip(&waves) {
            sum[0] += atom.occupancy * wave[0];
            sum[1] += atom.occupancy * wave[1];
        }
        // Twice, for the reflection opposite.
        let x = (NEAR - (q - qmax).abs()) / ENTRY;
        let part = smooth(x);
        let factor = part * 8.0 * PI * norm.value / (metric.volume * q);
        // The slope of `part` with q, over it.
        let entry = if part > 0.0 && x < 1.0 {
            let by = 1.0 / (x * x) + 1.0 / ((1.0 - x) * (1.0 - x));
            -(1.0 - part) * by * (q - qmax).signum() / ENTRY
        } else {
            0.0
        };
        let area = factor * (sum[0] * sum[0] + sum[1] * sum[1]);
        let mut slopes = vec![[0.0; 2]; wanted.len()];
        for change in &pairs.changes {
            let metric_slope = change.metric.as_ref();
            let by_q = metric_slope.map_or(0.0, |m| 2.0 * PI * PI * turned(m, hkl) / q);
            let by_s: [f64; 3] =
                metric_slope.map_or([0.0; 3], |m| std::array::from_fn(|i| hkl[i] * m.lengths[i]));
            let mut by = 0.0;
            for ((atom, wave), shift) in atoms.iter().zip(&waves).zip(&change.atoms) {
                if shift.is_none() && metric_slope.is_none() {
                    continue;
                }
                let shift = shift.unwrap_or_default();
                let by_still = match &atom.thermal {
                    Thermal::Isotropic(u) => u * q * by_q + 0.5 * shift.displacement[0] * square,
                    Thermal::Anisotropic(u) => {
                        let own = along(u, s, by_s)[1];
                        2.0 * PI * PI * (own + along(&shift.displacement, s, s)[0])
                    }
                };
                let size = shift.occupancy - atom.occupancy * by_still;
                let turn = atom.occupancy * 2.0 * PI * dot(hkl, shift.xyz);
                by += size * (sum[0] * wave[0] + sum[1] * wave[1])
                    + turn * (sum[1] * wave[0] - sum[0] * wave[1]);
            }
            slopes[change.column] = [
                by_q / width,
                2.0 * factor * by + area * (norm.slopes[change.column] + by_q * (entry - 1.0 / q)),
            ];
        }
        Line {
            place: (q - qmax) / width,
            area,
            slopes,
        }
    })
}
