//! Fourier synthesis of what scatters in the cell, from the intensities of a pattern and the phases
//! of its model: Giacovazzo (ed.), Fundamentals of Crystallography (2011), ch. 5. The amplitudes a
//! powder pattern has are Rietveld's partition and lean on the model where reflections overlap.

use std::collections::BTreeMap;
use std::f64::consts::TAU;

use phasesmith_crystallography::SpaceGroup;
use serde::{Deserialize, Serialize};

use super::{Model, execution};
use crate::bragg::Reflection;
use crate::harmonics::Metric;
use crate::model::{Params, Radiation};
use crate::{EngineError, unsupported};
use hrpd_magnetic::Complex64;

/// Points of the largest grid.
const LARGEST: usize = 1 << 25;

/// The coefficients of the synthesis, with the phase of the model.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum MapKind {
    /// Fo
    Observed,
    /// Fc
    Calculated,
    /// Fo − Fc
    #[default]
    Difference,
    /// 2Fo − Fc
    Double,
}

impl MapKind {
    pub const ALL: [Self; 4] = [
        Self::Difference,
        Self::Observed,
        Self::Calculated,
        Self::Double,
    ];

    #[must_use]
    pub fn name(self) -> &'static str {
        match self {
            Self::Observed => "observed",
            Self::Calculated => "calculated",
            Self::Difference => "difference",
            Self::Double => "double",
        }
    }

    /// Of Fo and of Fc.
    fn weights(self) -> [f64; 2] {
        match self {
            Self::Observed => [1.0, 0.0],
            Self::Calculated => [0.0, 1.0],
            Self::Difference => [1.0, -1.0],
            Self::Double => [2.0, -1.0],
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct Synthesis {
    pub kind: MapKind,
    /// Reflections of a smaller d (Å) are left out.
    pub d_min: Option<f64>,
    /// The largest distance of grid points along an axis (Å); a quarter of the smallest d if left
    /// out, which is also the coarsest there is.
    pub step: Option<f64>,
    /// How many peaks and holes to look for.
    pub peaks: usize,
}

impl Default for Synthesis {
    fn default() -> Self {
        Self {
            kind: MapKind::default(),
            d_min: None,
            step: None,
            peaks: 20,
        }
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct Density {
    pub kind: MapKind,
    /// Å and degrees.
    pub cell: [f64; 6],
    /// "e" or "fm", per Å³.
    pub unit: &'static str,
    /// Points along a, b and c; the first is at the origin and the one past the last is a whole
    /// axis away.
    pub size: [usize; 3],
    /// That along a runs fastest.
    pub values: Vec<f32>,
    /// F(000) / V, which a difference map does not have.
    pub mean: f64,
    /// Root of the mean square of the deviation from `mean`.
    pub rms: f64,
    /// Reflections in the sum, of those that are not equivalent.
    pub reflections: usize,
    /// Down to the smallest d of the sum, but with less than half of the profile on measured points.
    pub unmeasured: usize,
    /// The smallest and the largest d in the sum (Å).
    pub d: [f64; 2],
    /// One of each set of equivalent ones, the highest or deepest first.
    pub peaks: Vec<Peak>,
}

/// A maximum above the mean, or a minimum below it.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Peak {
    /// Of the equivalent ones that nearest to an atom of the list.
    pub xyz: [f64; 3],
    pub height: f64,
    /// (height − mean) / rms
    pub sigmas: f64,
    /// Label of the nearest atom and the distance to it (Å).
    pub nearest: Option<(String, f64)>,
}

/// F(hkl) of one of h and −h, for ρ(x) = Σ F exp(−2πi h·x) / V.
struct Terms {
    list: Vec<([i32; 3], Complex64)>,
    mean: f64,
    volume: f64,
}

impl Terms {
    /// By F(hR) = F(h) exp(−2πi h·t) of every operation x → Rx + t, and Friedel's law. Two
    /// reflections of the list that the group makes equal count by their mean.
    fn new(list: &[([i32; 3], Complex64)], group: &SpaceGroup, mean: f64, volume: f64) -> Self {
        let mut all: BTreeMap<[i32; 3], (Complex64, f64)> = BTreeMap::new();
        for &(hkl, factor) in list {
            let mut own = BTreeMap::new();
            for operation in group.operations() {
                let rotation = operation.rotation();
                let turned: [i32; 3] =
                    std::array::from_fn(|i| (0..3).map(|k| hkl[k] * rotation[k][i]).sum());
                let shift = operation.translation().map(|t| t.as_f64());
                let phase: f64 = (0..3).map(|k| f64::from(hkl[k]) * shift[k]).sum();
                let value = factor * Complex64::cis(-TAU * phase);
                match turned > [0; 3] {
                    true => own.insert(turned, value),
                    false => own.insert(turned.map(|h| -h), value.conj()),
                };
            }
            for (hkl, value) in own {
                let entry = all.entry(hkl).or_default();
                entry.0 += value;
                entry.1 += 1.0;
            }
        }
        let list = all
            .into_iter()
            .map(|(hkl, (sum, count))| (hkl, sum / count));
        Self {
            list: list.collect(),
            mean,
            volume,
        }
    }

    /// By Parseval's theorem.
    fn rms(&self) -> f64 {
        let sum: f64 = self.list.iter().map(|(_, f)| f.norm_sqr()).sum::<f64>();
        f64::sqrt(2.0 * sum) / self.volume
    }

    fn largest(&self) -> [usize; 3] {
        let each = |i: usize| self.list.iter().map(|(hkl, _)| hkl[i].unsigned_abs()).max();
        std::array::from_fn(|i| each(i).unwrap_or(0) as usize)
    }

    /// The value with its first and second derivatives by the fractional coordinates.
    fn at(&self, xyz: [f64; 3]) -> (f64, [f64; 3], [[f64; 3]; 3]) {
        let (mut value, mut slope, mut bend) = (0.0, [0.0; 3], [[0.0; 3]; 3]);
        for (hkl, factor) in &self.list {
            let h = hkl.map(|h| TAU * f64::from(h));
            let angle: f64 = h.iter().zip(xyz).map(|(h, x)| h * x).sum();
            let turned = factor * Complex64::cis(-angle);
            value += turned.re;
            for i in 0..3 {
                slope[i] += h[i] * turned.im;
                for j in 0..3 {
                    bend[i][j] -= h[i] * h[j] * turned.re;
                }
            }
        }
        let unit = 2.0 / self.volume;
        (
            self.mean + unit * value,
            slope.map(|v| unit * v),
            bend.map(|row| row.map(|v| unit * v)),
        )
    }

    /// Axis by axis, so that the time goes with the number of points and not with that times the
    /// number of reflections.
    fn grid(&self, size: [usize; 3]) -> Vec<f32> {
        let waves = size.map(|n| -> Vec<Complex64> {
            let angle = -TAU / n as f64;
            (0..n).map(|i| Complex64::cis(angle * i as f64)).collect()
        });
        let wave = |axis: usize, h: i32, i: usize| {
            let n = size[axis];
            waves[axis][(h.rem_euclid(n as i32) as usize * i) % n]
        };
        let unit = 2.0 / self.volume;
        let slabs = execution().map_ordered(size[2], 1, |z| {
            // The list is sorted, so that those with the same h, and with the same h and k, follow
            // each other.
            let mut lines: Vec<(i32, i32, Complex64)> = Vec::new();
            for &([h, k, l], factor) in &self.list {
                let value = factor * wave(2, l, z);
                match lines.last_mut() {
                    Some((a, b, sum)) if (*a, *b) == (h, k) => *sum += value,
                    _ => lines.push((h, k, value)),
                }
            }
            let mut slab = vec![self.mean as f32; size[0] * size[1]];
            let mut row = vec![0.0; size[0]];
            for (y, target) in slab.chunks_mut(size[0]).enumerate() {
                row.fill(0.0);
                for same in lines.chunk_by(|a, b| a.0 == b.0) {
                    let sum: Complex64 = (same.iter()).map(|&(_, k, f)| f * wave(1, k, y)).sum();
                    for (x, value) in row.iter_mut().enumerate() {
                        *value += (sum * wave(0, same[0].0, x)).re;
                    }
                }
                for (target, value) in target.iter_mut().zip(&row) {
                    *target = (self.mean + unit * value) as f32;
                }
            }
            slab
        });
        slabs.concat()
    }
}

/// The grid points above, or below, all their 26 neighbours. Of equal ones the first counts.
fn extrema(values: &[f32], size: [usize; 3], mean: f64) -> Vec<(usize, [usize; 3])> {
    let index = |[x, y, z]: [usize; 3]| (z * size[1] + y) * size[0] + x;
    let mut found = Vec::new();
    for z in 0..size[2] {
        for y in 0..size[1] {
            for x in 0..size[0] {
                let own = index([x, y, z]);
                let sign = if f64::from(values[own]) < mean {
                    -1.0
                } else {
                    1.0
                };
                let is_highest = (0..27).filter(|n| *n != 13).all(|n| {
                    let near = |at: usize, step: usize, size: usize| (at + size + step - 1) % size;
                    let other = index([
                        near(x, n % 3, size[0]),
                        near(y, n / 3 % 3, size[1]),
                        near(z, n / 9, size[2]),
                    ]);
                    let (a, b) = (sign * values[own], sign * values[other]);
                    a > b || (a == b && own < other)
                });
                if is_highest {
                    found.push((own, [x, y, z]));
                }
            }
        }
    }
    let height = |i: usize| (f64::from(values[i]) - mean).abs();
    found.sort_by(|(a, _), (b, _)| height(*b).total_cmp(&height(*a)));
    found
}

fn solve(m: [[f64; 3]; 3], v: [f64; 3]) -> Option<[f64; 3]> {
    let minor = |r: usize, c: usize| {
        let [r1, r2] = [(r + 1) % 3, (r + 2) % 3];
        let [c1, c2] = [(c + 1) % 3, (c + 2) % 3];
        m[r1][c1] * m[r2][c2] - m[r1][c2] * m[r2][c1]
    };
    let determinant: f64 = (0..3).map(|c| m[0][c] * minor(0, c)).sum();
    let size = m.iter().flatten().fold(0.0f64, |most, v| most.max(v.abs()));
    (determinant.abs() > 1.0e-9 * size.powi(3))
        .then(|| std::array::from_fn(|i| (0..3).map(|r| minor(r, i) * v[r]).sum::<f64>()))
        .map(|sums: [f64; 3]| sums.map(|sum| sum / determinant))
}

struct Place<'a> {
    metric: Metric,
    group: &'a SpaceGroup,
}

impl Place<'_> {
    fn length(&self, v: [f64; 3]) -> f64 {
        let m = &self.metric.direct;
        let square: f64 = (0..3)
            .map(|i| (0..3).map(|j| v[i] * m[i][j] * v[j]).sum::<f64>())
            .sum();
        square.max(0.0).sqrt()
    }

    /// The shortest way from `a` to one of the points that the lattice makes of `b`.
    fn way(&self, a: [f64; 3], b: [f64; 3]) -> ([f64; 3], f64) {
        let near: [f64; 3] = std::array::from_fn(|i| {
            let way = b[i] - a[i];
            way - way.round()
        });
        let all = (0..27).map(|n| {
            let steps = [n % 3, n / 3 % 3, n / 9];
            let way: [f64; 3] = std::array::from_fn(|i| near[i] + f64::from(steps[i]) - 1.0);
            (way, self.length(way))
        });
        all.fold((near, self.length(near)), |best, own| {
            if own.1 < best.1 { own } else { best }
        })
    }

    fn images(&self, xyz: [f64; 3]) -> impl Iterator<Item = [f64; 3]> + '_ {
        let operations = self.group.operations().iter();
        operations.map(move |operation| operation.apply_fractional(xyz))
    }

    /// From a grid point to the extremum of the sum, or the point itself where none is within
    /// `reach` (Å).
    fn climb(&self, terms: &Terms, start: [f64; 3], reach: f64) -> [f64; 3] {
        let mut xyz = start;
        for _ in 0..20 {
            let (_, slope, bend) = terms.at(xyz);
            let Some(step) = solve(bend, slope) else {
                return start;
            };
            xyz = std::array::from_fn(|i| xyz[i] - step[i]);
            if self.length(std::array::from_fn(|i| xyz[i] - start[i])) > reach {
                return start;
            }
            if self.length(step) < 1.0e-6 {
                break;
            }
        }
        xyz
    }

    fn peaks(
        &self,
        terms: &Terms,
        found: &[(usize, [usize; 3])],
        size: [usize; 3],
        atoms: &[(String, [f64; 3])],
        most: usize,
    ) -> Vec<Peak> {
        // Nothing in the sum is finer than the smallest d, of which a step is a quarter at most, so
        // that two maxima are never this close.
        let steps = [0, 1, 2].map(|i| self.metric.direct[i][i].sqrt() / size[i] as f64);
        let near = 1.5 * steps.into_iter().fold(0.0, f64::max);
        let rms = terms.rms();
        if rms == 0.0 {
            return Vec::new();
        }
        let mut images: Vec<[f64; 3]> = Vec::new();
        let mut peaks = Vec::new();
        for (_, at) in found {
            if peaks.len() == most {
                break;
            }
            let known = |xyz: [f64; 3], images: &[[f64; 3]]| {
                images.iter().any(|image| self.way(xyz, *image).1 < near)
            };
            let start: [f64; 3] = std::array::from_fn(|i| at[i] as f64 / size[i] as f64);
            if known(start, &images) {
                continue;
            }
            let xyz = self.climb(terms, start, near);
            if known(xyz, &images) {
                continue;
            }
            let height = terms.at(xyz).0;
            images.extend(self.images(xyz));
            let pairs = self.images(xyz).flat_map(|image| {
                atoms.iter().map(move |(label, atom)| {
                    let (way, distance) = self.way(*atom, image);
                    let place: [f64; 3] = std::array::from_fn(|i| atom[i] + way[i]);
                    (place, label, distance)
                })
            });
            let nearest = pairs.min_by(|a, b| a.2.total_cmp(&b.2));
            peaks.push(Peak {
                xyz: nearest.map_or(xyz.map(|x| x.rem_euclid(1.0)), |(place, ..)| place),
                height,
                sigmas: (height - terms.mean) / rms,
                nearest: nearest.map(|(_, label, distance)| (label.clone(), distance)),
            });
        }
        peaks.sort_by(|a: &Peak, b| b.sigmas.abs().total_cmp(&a.sigmas.abs()));
        peaks
    }
}

impl Model<'_> {
    /// Of the phase `name`, whose reflections are among `list`.
    pub(crate) fn density(
        &self,
        name: &str,
        list: &[Reflection],
        params: &Params,
        wanted: &Synthesis,
    ) -> Result<Density, EngineError> {
        let found = self.setup.phases.iter().position(|own| own.name == name);
        let p = found.ok_or_else(|| unsupported(format!("no phase is named {name}")))?;
        let phase = &self.phases[p];
        let no_phases = |why: &str| Err(unsupported(format!("no density of {name}: {why}")));
        if phase.extracted {
            return no_phases("its intensities are those of a Le Bail fit, without phases");
        }
        if phase.has_areas() || self.setup.phases[p].sites().is_empty() {
            return no_phases("it has no atoms, and only they give the phases");
        }
        let d_min = wanted.d_min.unwrap_or(0.0);
        let own = list.iter().filter(|r| r.phase == name && r.d >= d_min);
        let own = own.filter_map(|r| Some((r, r.factor?)));
        let [fo, fc] = wanted.kind.weights();
        let (mut terms, mut unmeasured) = (Vec::new(), Vec::new());
        let mut range = [f64::INFINITY, 0.0f64];
        for (r, [a, b]) in own {
            let observed = r.squared_observed().filter(|_| r.measured >= 0.5);
            let (Some(observed), Some(squared)) = (observed, r.squared) else {
                if r.squared != Some(0.0) {
                    unmeasured.push(r.d);
                }
                continue;
            };
            let ratio = (observed.max(0.0) / squared).sqrt();
            let hkl = r.hkl.map(|h| h.round() as i32);
            terms.push((hkl, Complex64::new(a, b) * (fo * ratio + fc)));
            range = [range[0].min(r.d), range[1].max(r.d)];
        }
        if terms.is_empty() {
            return no_phases("no reflection in this range of d is on measured points");
        }

        let cell = self.cell(p, params)?;
        let metric = Metric::new(cell);
        let edges = [0, 1, 2].map(|i| metric.direct[i][i].sqrt());
        let group = phase.lattice.space_group();
        let xyz = self.coordinates(p, params)?;
        let occupancy = self.site_values(p, params, "occ")?;
        let forward = phase.amplitudes(&[0.0], &phase.anomalous[phase.set[0]])?;
        let images = group
            .expand_sites(&xyz, super::COORDINATE_TOLERANCE)
            .map_err(crate::upstream)?;
        let whole = images.source_site.iter();
        let whole: f64 = whole.map(|&i| occupancy[i] * forward.real[i]).sum();
        let volume = determinant(&metric.direct).sqrt();
        let mean = (fo + fc) * whole / volume;
        let terms_count = terms.len();
        let terms = Terms::new(&terms, group, mean, volume);

        let coarsest = 0.25 * range[0];
        let step = wanted.step.unwrap_or(coarsest);
        if !(step > 0.0 && step <= coarsest * (1.0 + 1.0e-9)) {
            return Err(unsupported(format!(
                "a grid of {step} Å: above 0 and up to a quarter of the smallest d, \
                 {coarsest:.4} Å, is needed"
            )));
        }
        let largest = terms.largest();
        let points = [0, 1, 2].map(|i| (edges[i] / step).ceil().max(4.0 * largest[i] as f64));
        let points = points.map(|n| n.max(8.0));
        if points.iter().product::<f64>() > LARGEST as f64 {
            return Err(unsupported(format!(
                "a grid of {} × {} × {} points: at most {LARGEST} in all, so ask for a larger \
                 step or a larger smallest d",
                points[0], points[1], points[2]
            )));
        }
        let size = points.map(|n| n as usize);
        let values = terms.grid(size);
        let sites = phase_labels(self, p)
            .into_iter()
            .zip(xyz)
            .collect::<Vec<_>>();
        let place = Place { metric, group };
        let candidates = extrema(&values, size, mean);
        let peaks = place.peaks(&terms, &candidates, size, &sites, wanted.peaks);
        Ok(Density {
            kind: wanted.kind,
            cell,
            unit: match self.setup.radiation {
                Radiation::XRay { .. } => "e",
                _ => "fm",
            },
            size,
            mean,
            rms: terms.rms(),
            reflections: terms_count,
            unmeasured: unmeasured.iter().filter(|d| **d > range[0]).count(),
            d: range,
            peaks,
            values,
        })
    }
}

fn phase_labels(model: &Model, p: usize) -> Vec<String> {
    let atoms = model.setup.phases[p].atoms().iter();
    atoms.map(|site| site.site_id.clone()).collect()
}

fn determinant(m: &[[f64; 3]; 3]) -> f64 {
    m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
        - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
        + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
}
