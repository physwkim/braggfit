//! Fourier synthesis of what scatters in the cell, from the intensities of a pattern and the phases
//! of its model: Giacovazzo (ed.), Fundamentals of Crystallography (2011), ch. 5. The amplitudes a
//! powder pattern has are Rietveld's partition and lean on the model where reflections overlap.

pub(crate) mod given;
mod moment;
mod section;

use std::collections::{BTreeMap, HashMap};
use std::f64::consts::TAU;

use phasesmith_crystallography::SpaceGroup;
use serde::{Deserialize, Serialize};

use super::{Extracted, Model, execution};
use crate::engine::bragg::Reflection;
use crate::engine::harmonics::Metric;
use crate::engine::model::{Params, Radiation};
use crate::engine::{EngineError, unsupported};
use crate::magnetic::Complex64;
pub use given::Coefficients;
pub use section::{Mark, Plane, Section};

/// Å
const NEIGHBOUR: f64 = 3.5;
const NEIGHBOURS: usize = 6;
/// The images of a peak on an element of symmetry are apart by the rounding of its place (Å).
const SAME_PEAK: f64 = 0.01;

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
    /// Fo² without a phase, which gives the vectors between the atoms: Patterson, Phys. Rev. 46
    /// (1934) 372.
    Patterson,
    /// Fc²
    PattersonCalculated,
    /// Of amplitudes that were given, not of a pattern: [`Coefficients`].
    Given,
}

impl MapKind {
    /// That a pattern has.
    pub const ALL: [Self; 6] = [
        Self::Difference,
        Self::Observed,
        Self::Calculated,
        Self::Double,
        Self::Patterson,
        Self::PattersonCalculated,
    ];

    #[must_use]
    pub fn name(self) -> &'static str {
        match self {
            Self::Observed => "observed",
            Self::Calculated => "calculated",
            Self::Difference => "difference",
            Self::Double => "double",
            Self::Patterson => "patterson",
            Self::PattersonCalculated => "patterson_calculated",
            Self::Given => "given",
        }
    }

    #[must_use]
    pub fn is_patterson(self) -> bool {
        matches!(self, Self::Patterson | Self::PattersonCalculated)
    }

    /// Of Fo and of Fc, or of their squares.
    #[must_use]
    pub fn weights(self) -> [f64; 2] {
        match self {
            Self::Observed | Self::Patterson | Self::Given => [1.0, 0.0],
            Self::Calculated | Self::PattersonCalculated => [0.0, 1.0],
            Self::Difference => [1.0, -1.0],
            Self::Double => [2.0, -1.0],
        }
    }
}

/// What the map is of.
#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum MapOf {
    /// The electrons for X-rays, the scattering lengths of the nuclei for neutrons.
    #[default]
    Scattering,
    /// The magnetic moment along a direction of the cell, or if left out along that of the largest
    /// moment.
    Moment { along: Option<[f64; 3]> },
}

#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct Synthesis {
    pub of: MapOf,
    pub kind: MapKind,
    /// Reflections of a smaller d (Å) are left out.
    pub d_min: Option<f64>,
    /// Reflections of a larger d (Å) are left out.
    pub d_max: Option<f64>,
    /// Those whose |F| is less than this many of its esds are left out, as the data tell both.
    pub sigmas: Option<f64>,
    /// The largest distance of grid points along an axis (Å); a quarter of the smallest d if left
    /// out, which is also the coarsest there is.
    pub step: Option<f64>,
    /// How many peaks and holes to look for.
    pub peaks: usize,
}

impl Default for Synthesis {
    fn default() -> Self {
        Self {
            of: MapOf::default(),
            kind: MapKind::default(),
            d_min: None,
            d_max: None,
            sigmas: None,
            step: None,
            peaks: 20,
        }
    }
}

impl Synthesis {
    fn check(&self) -> Result<(), EngineError> {
        let is_size = |v: f64| v.is_finite() && v >= 0.0;
        let given = [self.d_min, self.d_max, self.sigmas];
        if !given.into_iter().flatten().all(is_size) {
            return Err(unsupported(
                "the smallest and largest d and the least |F| / σ of a map are 0 or more".into(),
            ));
        }
        Ok(())
    }

    fn has(&self, d: f64) -> bool {
        d >= self.d_min.unwrap_or(0.0) && self.d_max.is_none_or(|most| d <= most)
    }

    /// `sigmas` is |F| in its esds.
    fn is_weak(&self, sigmas: Option<f64>) -> Result<bool, EngineError> {
        let Some(least) = self.sigmas else {
            return Ok(false);
        };
        let own = sigmas.ok_or_else(|| {
            unsupported(
                "the data have no standard uncertainties, and a least |F| / σ needs them".into(),
            )
        })?;
        Ok(own < least)
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct Density {
    /// With the direction that a map of the moment has.
    pub of: MapOf,
    pub kind: MapKind,
    /// Å and degrees.
    pub cell: [f64; 6],
    /// How many cells of the phase it is along a, b and c: more than one where the moments repeat
    /// after several.
    pub cells: [usize; 3],
    /// "e", "fm" or "μB", in a Patterson map "e²" or "fm²", or "arb." from intensities without a
    /// scale; per Å³.
    pub unit: &'static str,
    /// Points along a, b and c; the first is at the origin and the one past the last is a whole
    /// axis away.
    pub size: [usize; 3],
    /// That along a runs fastest.
    pub values: Vec<f32>,
    /// F(000) / V, which a difference map does not have and a Patterson map is without.
    pub mean: f64,
    /// Root of the mean square of the deviation from `mean`.
    pub rms: f64,
    /// Reflections in the sum, of those that are not equivalent.
    pub reflections: usize,
    /// Down to the smallest d of the sum, but with less than half of the profile on measured points.
    pub unmeasured: usize,
    /// Left out because of [`Synthesis::sigmas`].
    pub weak: usize,
    /// The smallest and the largest d in the sum (Å).
    pub d: [f64; 2],
    /// One of each set of equivalent ones, the highest or deepest first.
    pub peaks: Vec<Peak>,
    /// The sums of the positive and of the negative scattering amplitudes of the cell without
    /// absorption, atoms at the same place taken together, or of the moments along the direction of
    /// the map; none in a Patterson map.
    pub scattering: [f64; 2],
    terms: Terms,
    /// All of the cell; none in a Patterson map.
    atoms: Vec<Target>,
}

/// A term of the sum: F(hkl) for ρ(x) = Σ F exp(−2πi h·x) / V.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Amplitude {
    pub hkl: [i32; 3],
    pub factor: [f64; 2],
    /// Of |F|, as that of F² gives it; `None` without σ of the data.
    pub esd: Option<f64>,
}

impl Density {
    /// Of the whole cell, whatever its symmetry, one of each h and −h and without F(000).
    pub fn amplitudes(&self) -> impl Iterator<Item = Amplitude> + '_ {
        let all = self.terms.list.iter().zip(&self.terms.esds);
        all.map(|(&(hkl, factor), &esd)| Amplitude {
            hkl,
            factor: [factor.re, factor.im],
            esd,
        })
    }

    /// Every atom of the cell with its label; none in a Patterson map.
    pub fn atoms(&self) -> &[(String, [f64; 3])] {
        &self.atoms
    }
}

/// A maximum above the mean, or a minimum below it.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Peak {
    /// Of the equivalent ones that nearest to an atom of the list, or to a vector between atoms.
    pub xyz: [f64; 3],
    pub height: f64,
    /// (height − mean) / rms
    pub sigmas: f64,
    /// Label of the nearest atom, or labels of the pair whose vector is nearest, and the distance
    /// to it (Å).
    pub nearest: Option<(String, f64)>,
    /// How long the vector is (Å), in a Patterson map.
    pub length: Option<f64>,
    /// The nearest of the other peaks of the list and of the images of this one; none in a
    /// Patterson map.
    pub others: Vec<Neighbour>,
}

#[derive(Clone, Copy, Debug, PartialEq, Serialize)]
pub struct Neighbour {
    /// In the list, from 0.
    pub peak: usize,
    /// Å
    pub distance: f64,
}

/// x → Rx + t
#[derive(Clone, Copy, PartialEq)]
struct Motion {
    rotation: [[i32; 3]; 3],
    shift: [f64; 3],
}

impl Motion {
    fn of_group(group: &SpaceGroup) -> Vec<Self> {
        let operations = group.operations().iter();
        let own = operations.map(|operation| Self {
            rotation: operation.rotation(),
            shift: operation.translation().map(|t| t.as_f64()),
        });
        own.collect()
    }

    /// Those of the vectors between the atoms: the rotations with a centre of symmetry, and the
    /// centring of the lattice.
    fn of_vectors(group: &SpaceGroup) -> Vec<Self> {
        let all = Self::of_group(group);
        let identity = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
        let centring = all.iter().filter(|own| own.rotation == identity);
        let mut found: Vec<Self> = Vec::new();
        for Self { shift, .. } in centring {
            for own in &all {
                for sign in [1, -1] {
                    let rotation = own.rotation.map(|row| row.map(|r| sign * r));
                    let one = Self {
                        rotation,
                        shift: *shift,
                    };
                    if !found.contains(&one) {
                        found.push(one);
                    }
                }
            }
        }
        found
    }

    fn apply(&self, xyz: [f64; 3]) -> [f64; 3] {
        std::array::from_fn(|i| {
            let turned: f64 = (0..3)
                .map(|k| f64::from(self.rotation[i][k]) * xyz[k])
                .sum();
            turned + self.shift[i]
        })
    }

    /// F(hR) = F(h) exp(−2πi h·t)
    fn turn(&self, hkl: [i32; 3], factor: Complex64) -> ([i32; 3], Complex64) {
        let turned = std::array::from_fn(|i| (0..3).map(|k| hkl[k] * self.rotation[k][i]).sum());
        let phase: f64 = (0..3).map(|k| f64::from(hkl[k]) * self.shift[k]).sum();
        (turned, factor * Complex64::cis(-TAU * phase))
    }
}

/// With the esd of |F|.
type Term = ([i32; 3], Complex64, Option<f64>);

/// F(hkl) of one of h and −h, for ρ(x) = Σ F exp(−2πi h·x) / V.
#[derive(Clone, Debug, PartialEq)]
struct Terms {
    list: Vec<([i32; 3], Complex64)>,
    esds: Vec<Option<f64>>,
    mean: f64,
    volume: f64,
}

impl Terms {
    /// By F(hR) = F(h) exp(−2πi h·t) of every operation x → Rx + t, and Friedel's law. Two
    /// reflections of the list that the group makes equal count by their mean.
    fn new(list: &[Term], motions: &[Motion], mean: f64, volume: f64) -> Self {
        let mut all: BTreeMap<[i32; 3], (Complex64, f64, Option<f64>)> = BTreeMap::new();
        for &(hkl, factor, esd) in list {
            let mut own: BTreeMap<[i32; 3], (Complex64, f64)> = BTreeMap::new();
            for motion in motions {
                let (turned, value) = motion.turn(hkl, factor);
                let (hkl, value) = match turned > [0; 3] {
                    true => (turned, value),
                    false => (turned.map(|h| -h), value.conj()),
                };
                let entry = own.entry(hkl).or_default();
                *entry = (entry.0 + value, entry.1 + 1.0);
            }
            for (hkl, (sum, count)) in own {
                let value = sum / count;
                let entry = all
                    .entry(hkl)
                    .or_insert((Complex64::default(), 0.0, Some(0.0)));
                entry.0 += value;
                entry.1 += 1.0;
                entry.2 = entry.2.zip(esd).map(|(sum, esd)| sum + esd);
            }
        }
        let esds = (all.values()).map(|(_, count, esd)| esd.map(|sum| sum / count));
        Self {
            esds: esds.collect(),
            list: (all.into_iter())
                .map(|(hkl, (sum, count, _))| (hkl, sum / count))
                .collect(),
            mean,
            volume,
        }
    }

    /// 0 for a reflection that is not in the sum.
    fn factor(&self, hkl: [i32; 3]) -> Complex64 {
        let is_first = hkl > [0; 3];
        let own = if is_first { hkl } else { hkl.map(|h| -h) };
        let place = self.list.binary_search_by(|(other, _)| other.cmp(&own));
        let value = place.map_or(Complex64::default(), |place| self.list[place].1);
        if is_first { value } else { value.conj() }
    }

    /// By Parseval's theorem.
    fn rms(&self) -> f64 {
        let sum: f64 = self.list.iter().map(|(_, f)| f.norm_sqr()).sum::<f64>();
        f64::sqrt(2.0 * sum) / self.volume
    }

    /// On a grid of points at most `step` or a quarter of `smallest` apart (Å).
    fn drawn(
        &self,
        metric: &Metric,
        smallest: f64,
        step: Option<f64>,
    ) -> Result<([usize; 3], Vec<f32>), EngineError> {
        let edges = [0, 1, 2].map(|i| metric.direct[i][i].sqrt());
        let coarsest = 0.25 * smallest;
        let step = step.unwrap_or(coarsest);
        if !(step > 0.0 && step <= coarsest * (1.0 + 1.0e-9)) {
            return Err(unsupported(format!(
                "a grid of {step} Å: above 0 and up to a quarter of the smallest d, \
                 {coarsest:.4} Å, is needed"
            )));
        }
        let largest = self.largest();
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
        Ok((size, self.grid(size)))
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

struct Place {
    metric: Metric,
    motions: Vec<Motion>,
}

impl Place {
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
        self.motions.iter().map(move |motion| motion.apply(xyz))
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

    /// The vectors from each atom of the list to every one of the cell, one of each that is zero.
    fn vectors(&self, atoms: &[(String, [f64; 3])], whole: &[(usize, [f64; 3])]) -> Vec<Target> {
        let mut found = Vec::new();
        for (from, start) in atoms {
            for (i, end) in whole {
                let way = std::array::from_fn(|k| end[k] - start[k]);
                let is_origin = self.way([0.0; 3], way).1 < 1.0e-6;
                if !is_origin {
                    found.push((format!("{from}–{}", atoms[*i].0), way));
                }
            }
        }
        found.push(("origin".into(), [0.0; 3]));
        found
    }

    fn peaks(
        &self,
        terms: &Terms,
        found: &[(usize, [usize; 3])],
        size: [usize; 3],
        targets: &[Target],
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
                targets.iter().map(move |(label, atom)| {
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
                length: None,
                others: Vec::new(),
            });
        }
        peaks.sort_by(|a: &Peak, b| b.sigmas.abs().total_cmp(&a.sigmas.abs()));
        peaks
    }

    fn neighbours(&self, peaks: &mut [Peak]) {
        let places: Vec<[f64; 3]> = peaks.iter().map(|peak| peak.xyz).collect();
        for own in peaks {
            let mut found = Vec::new();
            for (peak, &other) in places.iter().enumerate() {
                let mut images: Vec<[f64; 3]> = Vec::new();
                for image in self.images(other) {
                    if images
                        .iter()
                        .all(|known| self.way(*known, image).1 > SAME_PEAK)
                    {
                        images.push(image);
                    }
                }
                for image in images {
                    let near = self.within(own.xyz, image, NEIGHBOUR);
                    let near = near.filter(|distance| *distance > SAME_PEAK);
                    found.extend(near.map(|distance| Neighbour { peak, distance }));
                }
            }
            found.sort_by(|a, b| a.distance.total_cmp(&b.distance));
            found.truncate(NEIGHBOURS);
            own.others = found;
        }
    }

    /// The distances up to `reach` from `a` to the points that the lattice makes of `b`.
    fn within(&self, a: [f64; 3], b: [f64; 3], reach: f64) -> impl Iterator<Item = f64> + '_ {
        let way: [f64; 3] = std::array::from_fn(|i| b[i] - a[i]);
        // A plane of lattice points is d(100) from the next.
        let axis = |i: usize| std::array::from_fn(|j| f64::from(u8::from(i == j)));
        let ranges = [0, 1, 2].map(|i| {
            let steps = reach / self.metric.spacing(axis(i));
            ((-way[i] - steps).ceil() as i32)..=((-way[i] + steps).floor() as i32)
        });
        let [x, y, z] = ranges;
        let cells = x.flat_map(move |x| {
            let z = z.clone();
            y.clone()
                .flat_map(move |y| z.clone().map(move |z| [x, y, z]))
        });
        let far = cells
            .map(move |cell| self.length(std::array::from_fn(|i| way[i] + f64::from(cell[i]))));
        far.filter(move |distance| *distance <= reach)
    }
}

/// What a peak may stand for, by name.
type Target = (String, [f64; 3]);

impl Model<'_> {
    fn phase_named(&self, name: &str) -> Result<usize, EngineError> {
        let found = self.setup.phases.iter().position(|own| own.name == name);
        found.ok_or_else(|| unsupported(format!("no phase is named {name}")))
    }

    /// Of the phase `name`, whose reflections are among `list`, or among `extracted` when a fit took
    /// their intensities from the data.
    pub(crate) fn density(
        &self,
        name: &str,
        list: &[Reflection],
        extracted: &[Extracted],
        params: &Params,
        wanted: &Synthesis,
    ) -> Result<Density, EngineError> {
        wanted.check()?;
        if wanted.kind == MapKind::Given {
            return Err(unsupported(
                "a map of given amplitudes needs them, not a pattern".into(),
            ));
        }
        if let MapOf::Moment { along } = wanted.of {
            return self.moment_density(name, list, extracted, params, wanted, along);
        }
        let p = self.phase_named(name)?;
        let phase = &self.phases[p];
        let no_phases = |why: &str| Err(unsupported(format!("no density of {name}: {why}")));
        let patterson = wanted.kind.is_patterson();
        let has_atoms = !self.setup.phases[p].sites().is_empty();
        if self.terms.paired().is_some() {
            return no_phases("G(r) has no reflections");
        }
        if phase.has_areas() {
            return no_phases("it is a list of areas, not of structure factors");
        }
        if phase.extracted && !extracted.iter().any(|own| own.phase == name) {
            return no_phases("the intensities of its Le Bail fit are not there");
        }
        if phase.extracted && wanted.kind != MapKind::Patterson {
            return no_phases(
                "its intensities are those of a Le Bail fit, and it has no atoms to give the \
                 phases; only a Patterson map needs none",
            );
        }
        let listed = phase.fixed.is_some();
        if listed && !patterson {
            return no_phases(
                "its intensities are a list, without phases; ask for a Patterson map",
            );
        }
        if !has_atoms && !phase.extracted && !listed {
            return no_phases("it has no atoms, and only they give the phases");
        }
        if self
            .terms
            .list()
            .is_some_and(|list| list.flipping.is_some())
        {
            return no_phases(
                "flipping ratios tell of the moments, not of the nuclei; ask for the map of the \
                 moment",
            );
        }
        let cell = self.cell(p, params)?;
        let metric = Metric::new(cell);
        let own = list.iter().filter(|r| r.phase == name && wanted.has(r.d));
        let factor = |r: &Reflection| match listed {
            true => r.squared.map(|squared| [squared.sqrt(), 0.0]),
            false => r.factor,
        };
        let own: Vec<_> = own.filter_map(|r| Some((r, factor(r)?))).collect();
        let extracted = of_nuclei(extracted, name);
        let taken: HashMap<[i32; 3], (f64, Option<f64>)> = (extracted.iter())
            .map(|(hkl, r)| (*hkl, (r.area / r.factor, r.esd.map(|esd| esd / r.factor))))
            .collect();
        let sums = own.iter().fold([0.0; 2], |[model, data], (r, _)| {
            let known = taken.get(&rounded(r.hkl)).zip(r.squared);
            let known = known.filter(|_| r.measured >= 0.5);
            let m = r.multiplicity as f64;
            known.map_or([model, data], |((own, _), squared)| {
                [model + m * squared, data + m * own]
            })
        });
        let observed = |r: &Reflection| match taken.is_empty() {
            true => r.squared_observed().map(|own| (own, r.squared_esd())),
            false => taken.get(&rounded(r.hkl)).map(|(own, esd)| {
                let scale = sums[0] / sums[1];
                (own * scale, esd.map(|esd| esd * scale))
            }),
        };
        let [fo, fc] = wanted.kind.weights();
        let (mut terms, mut unmeasured) = (Vec::new(), Vec::new());
        let mut range = [f64::INFINITY, 0.0f64];
        let mut weak = 0;
        for (r, [a, b]) in own {
            let observed = observed(r).filter(|_| r.measured >= 0.5);
            let (Some((observed, esd)), Some(squared)) = (observed, r.squared) else {
                if r.squared != Some(0.0) {
                    unmeasured.push(r.d);
                }
                continue;
            };
            if wanted.is_weak(esd.map(|esd| in_esds(observed, esd)))? {
                weak += 1;
                continue;
            }
            let ratio = observed.max(0.0) / squared;
            terms.push((
                rounded(r.hkl),
                match patterson {
                    true => ((a * a + b * b) * (fo * ratio + fc)).into(),
                    false => Complex64::new(a, b) * (fo * ratio.sqrt() + fc),
                },
                esd.map(|esd| esd_of_root(observed.max(0.0), esd)),
            ));
            range = [range[0].min(r.d), range[1].max(r.d)];
        }
        let x = &self.setup.data.two_theta;
        let seen = x.first().zip(x.last());
        for (hkl, r) in extracted.iter().filter(|_| phase.extracted) {
            let within = seen.is_some_and(|(a, b)| (*a..=*b).contains(&r.position));
            let d = metric.spacing(r.hkl);
            if within && wanted.has(d) {
                if wanted.is_weak(r.esd.map(|esd| in_esds(r.area, esd)))? {
                    weak += 1;
                    continue;
                }
                let squared = r.area.max(0.0) / r.factor;
                let esd = r.esd.map(|esd| esd_of_root(squared, esd / r.factor));
                terms.push((*hkl, squared.into(), esd));
                range = [range[0].min(d), range[1].max(d)];
            }
        }
        if terms.is_empty() {
            return no_phases(match weak {
                0 => "no reflection in this range of d is on measured points",
                _ => "no reflection is strong enough",
            });
        }
        let group = phase.lattice.space_group();
        let xyz = self.coordinates(p, params)?;
        let images = group
            .expand_sites(&xyz, super::COORDINATE_TOLERANCE)
            .map_err(crate::engine::upstream)?;
        let volume = determinant(&metric.direct).sqrt();
        let mut places: Vec<([f64; 3], f64)> = Vec::new();
        if !patterson {
            let occupancy = self.site_values(p, params, "occ")?;
            let forward = phase.amplitudes((&[0.0], 0.0), &phase.anomalous[phase.set[0]])?;
            for (&i, xyz) in images.source_site.iter().zip(&images.fractional_xyz) {
                let own = occupancy[i] * forward.real[i];
                match places.iter_mut().find(|(at, _)| is_one_place(*at, *xyz)) {
                    Some((_, sum)) => *sum += own,
                    None => places.push((*xyz, own)),
                }
            }
        }
        let scattering = places.iter().fold([0.0, 0.0], |[up, down], (_, own)| {
            [up + own.max(0.0), down + own.min(0.0)]
        });
        let mean = (fo + fc) * (scattering[0] + scattering[1]) / volume;
        let motions = match patterson {
            true => Motion::of_vectors(group),
            false => Motion::of_group(group),
        };
        let terms_count = terms.len();
        let terms = Terms::new(&terms, &motions, mean, volume);

        let (size, values) = terms.drawn(&metric, range[0], wanted.step)?;
        let sites = phase_labels(self, p)
            .into_iter()
            .zip(xyz)
            .collect::<Vec<_>>();
        let place = Place { metric, motions };
        let candidates = extrema(&values, size, mean);
        let whole = images.source_site.iter().copied();
        let whole: Vec<(usize, [f64; 3])> = whole.zip(images.fractional_xyz).collect();
        let named = |(i, xyz): &(usize, [f64; 3])| (sites[*i].0.clone(), *xyz);
        let (targets, atoms) = match patterson {
            true => (place.vectors(&sites, &whole), Vec::new()),
            false => (sites.clone(), whole.iter().map(named).collect()),
        };
        let mut peaks = place.peaks(&terms, &candidates, size, &targets, wanted.peaks);
        if patterson {
            for peak in &mut peaks {
                peak.length = Some(place.way([0.0; 3], peak.xyz).1);
            }
        } else {
            place.neighbours(&mut peaks);
        }
        Ok(Density {
            of: MapOf::Scattering,
            kind: wanted.kind,
            cell,
            cells: [1; 3],
            unit: match (&self.setup.radiation, patterson) {
                _ if phase.extracted || listed => "arb.",
                (Radiation::XRay { .. }, false) => "e",
                (Radiation::XRay { .. }, true) => "e²",
                (Radiation::Electron, false) => "Å",
                (Radiation::Electron, true) => "Å²",
                (_, false) => "fm",
                (_, true) => "fm²",
            },
            size,
            mean,
            rms: terms.rms(),
            reflections: terms_count,
            unmeasured: unmeasured.iter().filter(|d| **d > range[0]).count(),
            weak,
            d: range,
            peaks,
            values,
            scattering,
            terms,
            atoms,
        })
    }
}

/// From |F|² = `squared` to one esd more, so that it stays finite where |F|² is 0.
fn esd_of_root(squared: f64, esd: f64) -> f64 {
    (squared + esd).sqrt() - squared.sqrt()
}

/// |F| over its esd, from |F|² and that one's.
fn in_esds(squared: f64, esd: f64) -> f64 {
    let squared = squared.max(0.0);
    squared.sqrt() / esd_of_root(squared, esd)
}

fn is_one_place(a: [f64; 3], b: [f64; 3]) -> bool {
    (0..3).all(|i| {
        let way = a[i] - b[i];
        (way - way.round()).abs() < super::COORDINATE_TOLERANCE
    })
}

/// Without the satellites of a magnetic structure, and of two at one place the first: the nuclear
/// reflections stand before the magnetic ones.
fn of_nuclei<'a>(extracted: &'a [Extracted], name: &str) -> BTreeMap<[i32; 3], &'a Extracted> {
    let mut found = BTreeMap::new();
    for own in extracted
        .iter()
        .filter(|r| r.phase == name && r.factor > 0.0)
    {
        let hkl = rounded(own.hkl);
        if (0..3).all(|i| (own.hkl[i] - f64::from(hkl[i])).abs() < 1.0e-6) {
            found.entry(hkl).or_insert(own);
        }
    }
    found
}

fn rounded(hkl: [f64; 3]) -> [i32; 3] {
    hkl.map(|h| h.round() as i32)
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
