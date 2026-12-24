//! What the pairs beyond the last distance have at the cut-off, from the reflections near it.
//!
//! The curve that is cut fades to 0 beyond the last distance, by which every reflection is as wide
//! as the wave of that length, and one near Qmax is cut in part. The pairs that the fade leaves
//! out are a sum of reflections with a smooth envelope that is 0 up to the last distance, so
//! that only those near Qmax have a part there after the cut.

use super::{Pairs, Thermal, Which, along, dot, fourier, times};
use std::f64::consts::PI;

/// Points of the envelope with their mirror images, and their distance (Å).
const SIZE: usize = 8192;
const STEP: f64 = 0.5;
/// Width σ of a reflection without qdamp (Å⁻¹).
const LINE: f64 = 0.003;
/// Farthest reflection from Qmax that counts (Å⁻¹).
const NEAR: f64 = 1.0;
/// Greatest value of an envelope that has no effect.
const NOTHING: f64 = 1.0e-6;

/// The envelope of the pairs left out at a distance, and its slopes with qdamp and the diameter.
pub(super) type Envelope<'a> = &'a dyn Fn(f64) -> [f64; 3];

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
    // The far peaks are wider than U alone by the terms of the distance, taken for the mean atom,
    // whose own slopes are left out.
    let damping = qmax * qmax * mean_square(pairs);
    let shape = |which: Option<&Which>, r: f64| -> f64 {
        let [value, by_qdamp, by_diameter] = left_out(r);
        if value == 0.0 && by_diameter == 0.0 {
            return 0.0;
        }
        let joint = terms.qbroad.powi(2) * r * r - terms.delta1 / r - terms.delta2 / (r * r);
        let own = (-damping * joint - 0.5 * (LINE * r).powi(2)).exp();
        own * match which {
            None | Some(Which::Structure { .. }) => value,
            Some(Which::Delta1) => value * damping / r,
            Some(Which::Delta2) => value * damping / (r * r),
            Some(Which::Qbroad) => -2.0 * value * damping * terms.qbroad * r * r,
            Some(Which::Qdamp) => by_qdamp,
            Some(Which::Diameter) => by_diameter,
            Some(Which::Ratio) => 0.0,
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
    let nodes = (NEAR / width).ceil() as usize + 3;
    let waves: Vec<Vec<f64>> = (r.iter())
        .map(|r| {
            let each = (0..=2 * nodes).map(|j| qmax + (j as f64 - nodes as f64) * width);
            each.map(|q| (q * r).sin()).collect()
        })
        .collect();
    let finish = |areas: &[f64], spectrum: &[f64]| -> Vec<f64> {
        let cut = across(areas, spectrum, nodes, width);
        let one = |wave: &Vec<f64>| wave.iter().zip(&cut).map(|(a, b)| a * b).sum();
        waves.iter().map(one).collect()
    };
    let mut areas = vec![0.0; 2 * nodes + 1];
    for line in &lines {
        spread(&mut areas, nodes, line.place, [line.area, 0.0]);
    }
    let mut out = vec![finish(&areas, &whole)];
    for (column, which) in wanted.iter().enumerate() {
        out.push(match which {
            Which::Structure { .. } => {
                let mut moved = vec![0.0; 2 * nodes + 1];
                for line in &lines {
                    let [by_place, by_area] = line.slopes[column];
                    spread(
                        &mut moved,
                        nodes,
                        line.place,
                        [by_area, line.area * by_place],
                    );
                }
                finish(&moved, &whole)
            }
            Which::Ratio => vec![0.0; r.len()],
            _ => finish(&areas, &spectrum(&sample(Some(which)))),
        });
    }
    out
}

fn mean_square(pairs: &Pairs) -> f64 {
    let (mut sum, mut size) = (0.0, 0.0);
    for atom in &pairs.crystal.atoms {
        let u = match &atom.thermal {
            Thermal::Isotropic(u) => *u,
            Thermal::Anisotropic(u) => {
                let lengths = pairs.metric.lengths;
                let part = |i: usize, j: usize| lengths[i] * lengths[j] * pairs.metric.direct[i][j];
                let [xx, yy, zz, yz, xz, xy] = *u;
                let cross = yz * part(1, 2) + xz * part(0, 2) + xy * part(0, 1);
                (xx * part(0, 0) + yy * part(1, 1) + zz * part(2, 2) + 2.0 * cross) / 3.0
            }
        };
        let weight = (atom.occupancy * atom.weight).powi(2);
        sum += weight * u;
        size += weight;
    }
    sum / size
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
    for (j, area) in areas.iter().enumerate().filter(|(_, a)| **a != 0.0) {
        let (range, sign) = if j > nodes {
            (0..=nodes, width)
        } else {
            (nodes..=2 * nodes, -width)
        };
        for k in range {
            out[k] += sign * area * spectrum[k.abs_diff(j)];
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
    let mut out = Vec::new();
    for h in 0..=hs {
        for k in if h == 0 { 0 } else { -ks }..=ks {
            for l in if h == 0 && k == 0 { 1 } else { -ls }..=ls {
                let hkl = [h, k, l].map(f64::from);
                let square = 4.0 * PI * PI * dot(hkl, times(&metric.reciprocal, hkl));
                if square <= low || square >= high {
                    continue;
                }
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
                let factor = 8.0 * PI * norm.value / (metric.volume * q);
                let area = factor * (sum[0] * sum[0] + sum[1] * sum[1]);
                let mut slopes = vec![[0.0; 2]; wanted.len()];
                for change in &pairs.changes {
                    let metric_slope = change.metric.as_ref();
                    let by_q = metric_slope.map_or(0.0, |m| 2.0 * PI * PI * turned(m, hkl) / q);
                    let by_s: [f64; 3] = metric_slope
                        .map_or([0.0; 3], |m| std::array::from_fn(|i| hkl[i] * m.lengths[i]));
                    let mut by = 0.0;
                    for ((atom, wave), shift) in atoms.iter().zip(&waves).zip(&change.atoms) {
                        if shift.is_none() && metric_slope.is_none() {
                            continue;
                        }
                        let shift = shift.unwrap_or_default();
                        let by_still = match &atom.thermal {
                            Thermal::Isotropic(u) => {
                                u * q * by_q + 0.5 * shift.displacement[0] * square
                            }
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
                        2.0 * factor * by + area * (norm.slopes[change.column] - by_q / q),
                    ];
                }
                out.push(Line {
                    place: (q - qmax) / width,
                    area,
                    slopes,
                });
            }
        }
    }
    out
}
