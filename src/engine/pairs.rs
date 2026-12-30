//! Pair distribution function G(r) of a crystal from the distances between its atoms: Proffen &
//! Billinge, J. Appl. Cryst. 32 (1999) 572, with the envelope of a sphere of Farrow & Billinge,
//! Acta Cryst. A65 (2009) 232.

use super::pattern::execution;
use fearless_simd::{Level, dispatch};
use std::collections::BTreeMap;
use std::f64::consts::PI;

#[path = "pairs/edge.rs"]
mod edge;

/// Half width of a peak in σ, beyond which it is left out.
const REACH: f64 = 6.5;
/// Points within a σ of the narrowest peak, and within half a wave of Qmax.
const FINE: [f64; 2] = [6.0, 10.0];
/// Pairs nearer than this (Å) are atoms that share a site.
const SHARED: f64 = 0.1;
/// Least width of a peak (Å).
const LEAST: f64 = 0.01;
/// Beyond the last distance the curve fades to 0 over this many waves of Qmax, as its end would
/// otherwise ripple back through the cut-off. [`edge`] adds what this takes from it.
const FADE: f64 = 40.0;
/// Points of the curve whose pairs one thread sums at a time.
const WINDOW: usize = 256;
/// The least number of parts that the pairs are summed in.
const PARTS: usize = 64;
/// Terms of the series in [`Moments`].
const ORDERS: usize = 10;
/// Leading bits of a mean square width that tell its level: 32 levels to each power of 2.
const LEVEL: u32 = 52 - 5;

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Thermal {
    /// U (Å²).
    Isotropic(f64),
    /// U_ij of a CIF in the order 11, 22, 33, 23, 13, 12 (Å²).
    Anisotropic([f64; 6]),
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Atom {
    pub xyz: [f64; 3],
    pub occupancy: f64,
    /// Neutron scattering length, or for X-rays the number of electrons: a form factor is taken
    /// as the same function of Q for all atoms. Its unit has no effect.
    pub weight: f64,
    /// Number of atoms of the cell that this one stands for as the first of a pair, itself
    /// included: 1 for every atom, or by symmetry the size of its orbit for one of them and 0 for
    /// the others. The changes in [`Which::Structure`] must then keep that symmetry.
    pub equivalents: u32,
    pub thermal: Thermal,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Crystal {
    /// a, b, c (Å), α, β, γ (degrees).
    pub cell: [f64; 6],
    /// All atoms of the cell.
    pub atoms: Vec<Atom>,
    /// The pairs that move together whatever their distance, from both of their atoms.
    pub bound: Vec<Bound>,
}

/// The pair of one atom with another one, that in the cell so many cells away.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct Bound {
    pub ends: [usize; 2],
    pub cells: [i32; 3],
}

/// The mean square width of the peak of a pair at the distance r is
/// (U_i + U_j along it) (1 - delta1/r - delta2/r² + qbroad² r²), and of near pairs, which are those
/// with r < within and [`Crystal::bound`], times ratio² (1 - exp(-sharpening r))².
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Terms {
    /// Å.
    pub delta1: f64,
    /// Å².
    pub delta2: f64,
    pub ratio: f64,
    /// Å⁻¹: of the notes on MolPDF, equation 13. `None` leaves the factor out.
    pub sharpening: Option<f64>,
    /// Å.
    pub within: f64,
    /// Å⁻¹.
    pub qbroad: f64,
    /// G(r) falls as exp(-(r qdamp)²/2), with qdamp in Å⁻¹.
    pub qdamp: f64,
    /// Å⁻¹. `None` is no cut-off. Without qdamp a reflection within about 0.006 Å⁻¹ of it is
    /// cut in part.
    pub qmax: Option<f64>,
    /// Of spherical particles (Å), the mean one with a degree.
    pub diameter: Option<f64>,
    /// n in the distribution d^n exp(-d/D) of the diameters over the atoms, 3 to 100; `None` is
    /// one size.
    pub degree: Option<u32>,
    /// Of sheets without an end (Å), in place of spheres.
    pub thickness: Option<f64>,
}

impl Default for Terms {
    fn default() -> Self {
        Self {
            delta1: 0.0,
            delta2: 0.0,
            ratio: 1.0,
            sharpening: None,
            within: 0.0,
            qbroad: 0.0,
            qdamp: 0.0,
            qmax: None,
            diameter: None,
            degree: None,
            thickness: None,
        }
    }
}

pub(crate) const DEGREES: std::ops::RangeInclusive<u32> = 3..=100;

/// The share of the pairs at the distance r that spheres of the diameter d have, and its slope by d:
/// Kodama et al., Acta Cryst. A62 (2006) 444.
fn sphere(r: f64, d: f64) -> [f64; 2] {
    let x = r / d;
    if x >= 1.0 {
        return [0.0; 2];
    }
    let by = 1.5 * (x - x * x * x) / d;
    [1.0 - 1.5 * x + 0.5 * x * x * x, by]
}

/// The same for diameters with the mean d distributed as in Howell, Proffen & Conradson, Phys. Rev.
/// B73 (2006) 094107: the integral of [`sphere`] over x^n exp(-x)/n! is a sum of Poisson terms.
fn spheres(r: f64, d: f64, degree: u32) -> [f64; 2] {
    let n = f64::from(degree);
    let x = r * (n + 1.0) / d;
    let share =
        |k: f64| 1.0 - 1.5 * k / n + 0.5 * k * (k - 1.0) * (k - 2.0) / (n * (n - 1.0) * (n - 2.0));
    let (mut term, mut value, mut by_x) = ((-x).exp(), 0.0, 0.0);
    for k in (0..degree - 1).map(f64::from) {
        value += share(k) * term;
        by_x += (share(k + 1.0) - share(k)) * term;
        term *= x / (k + 1.0);
    }
    [value, -by_x * x / d]
}

/// The same for sheets of the thickness t: Kodama et al. as for [`sphere`].
fn sheet(r: f64, t: f64) -> [f64; 2] {
    let x = r / t;
    if x < 1.0 {
        [1.0 - 0.5 * x, 0.5 * x / t]
    } else {
        [0.5 / x, 0.5 / r]
    }
}

/// Change of an atom with a parameter.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Shift {
    /// Index in [`Crystal::atoms`].
    pub atom: usize,
    pub xyz: [f64; 3],
    pub occupancy: f64,
    /// Of the U_ij, or the first of them of U.
    pub displacement: [f64; 6],
}

#[derive(Clone, Debug, PartialEq)]
pub enum Which {
    /// Any parameter of the crystal, by what it changes: the cell and each atom at most once.
    Structure {
        cell: [f64; 6],
        atoms: Vec<Shift>,
    },
    Delta1,
    Delta2,
    Ratio,
    Sharpening,
    Qbroad,
    Qdamp,
    Diameter,
    Thickness,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Curve {
    /// Å⁻².
    pub value: Vec<f64>,
    /// By wanted parameter.
    pub slopes: Vec<Vec<f64>>,
}

type Tensor = [[f64; 3]; 3];

fn dot(one: [f64; 3], other: [f64; 3]) -> f64 {
    one.iter().zip(other).map(|(a, b)| a * b).sum()
}

fn times(tensor: &Tensor, v: [f64; 3]) -> [f64; 3] {
    tensor.map(|row| dot(row, v))
}

fn sum(one: [f64; 3], other: [f64; 3]) -> [f64; 3] {
    std::array::from_fn(|i| one[i] + other[i])
}

struct Metric {
    direct: Tensor,
    reciprocal: Tensor,
    /// a*, b*, c* (Å⁻¹).
    lengths: [f64; 3],
    volume: f64,
}

/// Slopes of a [`Metric`], that of the volume over the volume.
struct MetricSlope {
    direct: Tensor,
    lengths: [f64; 3],
    volume: f64,
}

const OTHERS: [[usize; 2]; 3] = [[1, 2], [2, 0], [0, 1]];

impl Metric {
    fn new(cell: &[f64; 6]) -> Option<Self> {
        let mut direct = [[0.0; 3]; 3];
        for (i, [j, k]) in OTHERS.into_iter().enumerate() {
            direct[i][i] = cell[i] * cell[i];
            direct[j][k] = cell[j] * cell[k] * cell[3 + i].to_radians().cos();
            direct[k][j] = direct[j][k];
        }
        let minors: Tensor = OTHERS.map(|[a, b]| {
            OTHERS.map(|[c, d]| direct[a][c] * direct[b][d] - direct[a][d] * direct[b][c])
        });
        let square = dot(direct[0], minors[0]);
        let valid = cell.iter().all(|v| v.is_finite() && *v > 0.0)
            && cell[3..].iter().all(|v| *v < 180.0)
            && square > 0.0;
        let reciprocal = minors.map(|row| row.map(|v| v / square));
        valid.then(|| Self {
            direct,
            reciprocal,
            lengths: std::array::from_fn(|i| reciprocal[i][i].sqrt()),
            volume: square.sqrt(),
        })
    }

    fn slope(&self, cell: &[f64; 6], by: &[f64; 6]) -> MetricSlope {
        let mut direct = [[0.0; 3]; 3];
        for (i, [j, k]) in OTHERS.into_iter().enumerate() {
            let (sin, cos) = cell[3 + i].to_radians().sin_cos();
            direct[i][i] = 2.0 * cell[i] * by[i];
            direct[j][k] = (by[j] * cell[k] + cell[j] * by[k]) * cos
                - cell[j] * cell[k] * sin * by[3 + i].to_radians();
            direct[k][j] = direct[j][k];
        }
        let lengths = std::array::from_fn(|i| {
            let row = self.reciprocal[i];
            -0.5 * dot(row, times(&direct, row)) / self.lengths[i]
        });
        let volume = (0..3).map(|i| 0.5 * dot(self.reciprocal[i], direct[i]));
        MetricSlope {
            direct,
            lengths,
            volume: volume.sum(),
        }
    }
}

/// U along a direction with the reciprocal components `s`, not normalized, and its slope.
fn along(u: &[f64; 6], s: [f64; 3], moved: [f64; 3]) -> [f64; 2] {
    let [xx, yy, zz, yz, xz, xy] = *u;
    let row = times(&[[xx, xy, xz], [xy, yy, yz], [xz, yz, zz]], s);
    [dot(row, s), 2.0 * dot(row, moved)]
}

/// A parameter of the crystal.
struct Change {
    /// Its place among the wanted.
    column: usize,
    metric: Option<MetricSlope>,
    /// By atom.
    atoms: Vec<Option<Shift>>,
}

struct Pairs<'a> {
    crystal: &'a Crystal,
    terms: &'a Terms,
    metric: Metric,
    changes: Vec<Change>,
    /// The cells of [`Crystal::bound`].
    bound: BTreeMap<[usize; 2], Vec<[i32; 3]>>,
    /// The columns of delta1, delta2, ratio, sharpening and qbroad.
    widths: Vec<(usize, &'a Which)>,
}

/// The peak of a pair.
#[derive(Clone, Copy)]
struct Peak {
    distance: f64,
    /// Without the normalization by the composition.
    area: f64,
    square: f64,
    /// What the width of a near pair is times.
    factor: f64,
}

/// By column, the slopes of area, distance and mean square width of a peak.
type Slopes = Vec<(usize, [f64; 3])>;

const NONE: usize = usize::MAX;

/// Peaks summed before they are drawn, each on the nearest point of the curve and level of width.
///
/// With t = -σ d/dr, the peak at the distance r + δσ with the width σ²(1 + ε) is that at r with σ²
/// after exp(δt + εt²/2), and tⁿ makes the Hermite polynomial Heₙ of the Gaussian. The series
/// ends before [`ORDERS`], and |δ| ≤ 1/(2 [`FINE`]) and |ε| ≤ 1/64. So it leaves out at most 1.3e-9
/// of the height of a peak, and of the largest slope of a peak 5e-8 by its distance and 7e-7 by
/// its width.
struct Moments {
    step: f64,
    /// The first point of the window.
    first: usize,
    /// The curve, then its slopes.
    columns: usize,
    /// By level, for each point where its columns begin in `sums`, or [`NONE`].
    levels: BTreeMap<usize, [usize; WINDOW]>,
    sums: Vec<[f64; ORDERS]>,
}

/// The mean square width in the middle of a level.
fn middle(level: usize) -> f64 {
    f64::from_bits((level as u64) << LEVEL | 1 << (LEVEL - 1))
}

impl Moments {
    fn add(&mut self, peak: &Peak, slopes: &Slopes) {
        let Peak {
            distance,
            area,
            square,
            ..
        } = *peak;
        let level = (square.to_bits() >> LEVEL) as usize;
        let wide = middle(level);
        // Rounding may take a pair at the edge of the window to the next one.
        let index =
            ((distance / self.step).round() as usize).clamp(self.first, self.first + WINDOW - 1);
        let place = index as f64;
        let by_width = 1.0 / wide.sqrt();
        let off = (distance - self.step * place) * by_width;
        let wider = square / wide - 1.0;
        let mut series = [1.0; ORDERS];
        series[1] = off;
        for n in 2..ORDERS {
            series[n] = (off * series[n - 1] + wider * series[n - 2]) * INVERSE[n];
        }
        let [once, twice] = [1, 2].map(|by| -> [f64; ORDERS] {
            std::array::from_fn(|n| if n < by { 0.0 } else { series[n - by] })
        });
        let start =
            &mut self.levels.entry(level).or_insert_with(|| [NONE; WINDOW])[index - self.first];
        if *start == NONE {
            *start = self.sums.len();
            (self.sums).resize(*start + self.columns, [0.0; ORDERS]);
        }
        let own = &mut self.sums[*start..][..self.columns];
        let by_distance = 1.0 / distance;
        let height = area * by_distance;
        for (sum, term) in own[0].iter_mut().zip(series) {
            *sum += height * term;
        }
        for &(column, [by_area, along, by_square]) in slopes {
            let still = (by_area - height * along) * by_distance;
            let first = height * along * by_width;
            let second = 0.5 * height * by_square / wide;
            for (n, sum) in own[1 + column].iter_mut().enumerate() {
                *sum += still * series[n] + first * once[n] + second * twice[n];
            }
        }
    }

    /// The peaks on the first `points` of the curve: where they begin, and one column after
    /// another.
    fn drawn(&self, points: usize) -> (usize, Vec<f64>) {
        dispatch!(Level::new(), _simd => self.drawn_with(points))
    }

    #[inline(always)]
    fn drawn_with(&self, points: usize) -> (usize, Vec<f64>) {
        let reach = |level: usize| (REACH * middle(level).sqrt() / self.step) as usize;
        let most = self.levels.keys().last().map_or(0, |level| reach(*level));
        let from = self.first.saturating_sub(most);
        let to = (self.first + WINDOW + most).min(points).max(from);
        let mut sums = vec![0.0; self.columns * (to - from)];
        for (&level, own) in &self.levels {
            let (reach, by_width) = (reach(level), 1.0 / middle(level).sqrt());
            let norm = by_width / (2.0 * PI).sqrt();
            let mut shapes: [Vec<f64>; ORDERS] = Default::default();
            for k in 0..=2 * reach {
                let u = (k as f64 - reach as f64) * self.step * by_width;
                let (mut before, mut now) = (0.0, norm * (-0.5 * u * u).exp());
                for (n, shape) in shapes.iter_mut().enumerate() {
                    shape.push(now);
                    (before, now) = (now, u * now - n as f64 * before);
                }
            }
            for (i, &first) in own.iter().enumerate().filter(|(_, first)| **first != NONE) {
                let place = self.first + i;
                let start = place.saturating_sub(reach);
                let end = (place + reach + 1).min(points);
                if start >= end {
                    continue;
                }
                let [a, b, c, d, e, f, g, h, i, j]: [&[f64]; ORDERS] =
                    std::array::from_fn(|n| &shapes[n][start + reach - place..][..end - start]);
                let own = &self.sums[first..][..self.columns];
                for (sum, y) in own.iter().zip(sums.chunks_exact_mut(to - from)) {
                    if sum.iter().all(|v| *v == 0.0) {
                        continue;
                    }
                    for (k, y) in y[start - from..end - from].iter_mut().enumerate() {
                        *y += sum[0] * a[k]
                            + sum[1] * b[k]
                            + sum[2] * c[k]
                            + sum[3] * d[k]
                            + sum[4] * e[k]
                            + sum[5] * f[k]
                            + sum[6] * g[k]
                            + sum[7] * h[k]
                            + sum[8] * i[k]
                            + sum[9] * j[k];
                    }
                }
            }
        }
        (from, sums)
    }
}

/// 1/n.
const INVERSE: [f64; ORDERS] = {
    let mut own = [1.0; ORDERS];
    let mut n = 2;
    while n < ORDERS {
        own[n] = 1.0 / n as f64;
        n += 1;
    }
    own
};

impl Pairs<'_> {
    /// Calls `each` for the pairs of two atoms and their images from `start` to below `end`
    /// apart; the slopes are empty unless `with_slopes`.
    fn visit(
        &self,
        ends: [usize; 2],
        [start, end]: [f64; 2],
        with_slopes: bool,
        each: &mut dyn FnMut(&Peak, &Slopes),
    ) -> Result<(), String> {
        let [one, other] = ends.map(|i| &self.crystal.atoms[i]);
        let own: Vec<&Change> = (self.changes.iter())
            .filter(|c| {
                with_slopes && (c.metric.is_some() || ends.iter().any(|&i| c.atoms[i].is_some()))
            })
            .collect();
        let mut slopes = Slopes::new();
        let between: [f64; 3] = std::array::from_fn(|x| other.xyz[x] - one.xyz[x]);
        // A little wide, as the distance itself decides.
        let outside = end * (1.0 + 1.0e-9);
        let [xs, ys, zs] = std::array::from_fn(|x| {
            let far = outside * self.metric.lengths[x];
            (-far - between[x]).ceil() as i32..=(far - between[x]).floor() as i32
        });
        let direct = &self.metric.direct;
        let bound = self.bound.get(&ends).map_or(&[][..], Vec::as_slice);
        let start = start.max(SHARED);
        for x in xs {
            for y in ys.clone() {
                // Along c the squared distance is a parabola.
                let flat = sum(between, [f64::from(x), f64::from(y), 0.0]);
                let covariant = times(direct, flat);
                let lowest = -covariant[2] / direct[2][2];
                let nearest = dot(covariant, flat) + covariant[2] * lowest;
                let half = |r: f64| ((r * r - nearest) / direct[2][2]).max(0.0).sqrt();
                let [inner, outer] = [start, outside].map(half);
                if outer == 0.0 {
                    continue;
                }
                let from = (*zs.start()).max((lowest - outer).floor() as i32);
                let to = (*zs.end()).min((lowest + outer).ceil() as i32);
                let skipped = (lowest - inner).ceil() as i32 + 1..(lowest + inner).floor() as i32;
                let mut z = from;
                while z <= to {
                    if skipped.contains(&z) {
                        z = skipped.end;
                    }
                    let d = sum(flat, [0.0, 0.0, f64::from(z)]);
                    let is_bound = bound.contains(&[x, y, z]);
                    z += 1;
                    let covariant = times(direct, d);
                    let square = dot(covariant, d);
                    if square < start * start || square >= end * end {
                        continue;
                    }
                    slopes.clear();
                    let peak = self.peak(ends, d, is_bound, &own, &mut slopes)?;
                    each(&peak, &slopes);
                }
            }
        }
        Ok(())
    }

    fn peak(
        &self,
        ends: [usize; 2],
        d: [f64; 3],
        is_bound: bool,
        changes: &[&Change],
        slopes: &mut Slopes,
    ) -> Result<Peak, String> {
        let Terms {
            delta1,
            delta2,
            ratio,
            sharpening,
            within,
            qbroad,
            ..
        } = *self.terms;
        let covariant = times(&self.metric.direct, d);
        let square = dot(covariant, d);
        let r = square.sqrt();
        let pair = ends.map(|i| &self.crystal.atoms[i]);
        let lengths = self.metric.lengths;
        let s: [f64; 3] = std::array::from_fn(|x| lengths[x] * covariant[x]);
        let u = pair.map(|atom| match &atom.thermal {
            Thermal::Isotropic(u) => *u,
            Thermal::Anisotropic(u) => along(u, s, [0.0; 3])[0] / square,
        });
        let still = u[0] + u[1];
        let is_near = r < within || is_bound;
        // The factor on the width, and its slopes with the sharpening and the distance.
        let [sharpened, by_sharpening, by_distance] = match sharpening {
            Some(own) if is_near => {
                let rest = (-own * r).exp();
                [1.0 - rest, r * rest, own * rest]
            }
            _ => [1.0, 0.0, 0.0],
        };
        let factor = if is_near { ratio * sharpened } else { 1.0 };
        let sharp = factor * factor;
        let joint = sharp * (1.0 - delta1 / r - delta2 / square + qbroad * qbroad * square);
        let peak = Peak {
            distance: r,
            area: f64::from(pair[0].equivalents)
                * pair.iter().map(|a| a.occupancy * a.weight).product::<f64>(),
            square: still * joint,
            factor,
        };
        if peak.square.is_nan() || peak.square < LEAST * LEAST {
            return Err(format!(
                "the peak of the pair {} and {} at {r:.3} Å has a mean square width of {:.1e} Å²: \
                 its displacement parameters are too small, or delta1 or delta2 too large",
                ends[0], ends[1], peak.square
            ));
        }
        for change in changes {
            let shifts = ends.map(|i| change.atoms[i].unwrap_or_default());
            let moved: [f64; 3] = std::array::from_fn(|x| shifts[1].xyz[x] - shifts[0].xyz[x]);
            let mut turned = times(&self.metric.direct, moved);
            let mut by_r = dot(covariant, moved) / r;
            let mut by_s: [f64; 3] = std::array::from_fn(|x| lengths[x] * turned[x]);
            if let Some(slope) = &change.metric {
                let own = times(&slope.direct, d);
                by_r += 0.5 * dot(own, d) / r;
                turned = sum(turned, own);
                by_s = std::array::from_fn(|x| {
                    lengths[x] * turned[x] + slope.lengths[x] * covariant[x]
                });
            }
            let mut by_still = 0.0;
            for ((atom, shift), u) in pair.iter().zip(&shifts).zip(u) {
                by_still += match &atom.thermal {
                    Thermal::Isotropic(_) => shift.displacement[0],
                    Thermal::Anisotropic(own) => {
                        (along(own, s, by_s)[1] + along(&shift.displacement, s, [0.0; 3])[0])
                            / square
                            - 2.0 * u * by_r / r
                    }
                };
            }
            let by_joint = by_r
                * (sharp
                    * (delta1 / square + 2.0 * delta2 / (square * r) + 2.0 * qbroad * qbroad * r)
                    + 2.0 * joint * by_distance / sharpened);
            let [one, other] = [0, 1].map(|x| {
                shifts[x].occupancy
                    * pair[x].weight
                    * pair[1 - x].occupancy
                    * pair[1 - x].weight
                    * f64::from(pair[0].equivalents)
            });
            slopes.push((
                change.column,
                [one + other, by_r, by_still * joint + still * by_joint],
            ));
        }
        if !slopes.is_empty() || !self.widths.is_empty() {
            for (column, which) in &self.widths {
                let by = match which {
                    Which::Delta1 => -still * sharp / r,
                    Which::Delta2 => -still * sharp / square,
                    Which::Qbroad => 2.0 * still * sharp * qbroad * square,
                    Which::Ratio if is_near => 2.0 * peak.square / ratio,
                    Which::Sharpening if is_near => 2.0 * peak.square * by_sharpening / sharpened,
                    _ => continue,
                };
                slopes.push((*column, [0.0, 0.0, by]));
            }
        }
        Ok(peak)
    }
}

fn by_ends(bound: &[Bound]) -> BTreeMap<[usize; 2], Vec<[i32; 3]>> {
    let mut found: BTreeMap<_, Vec<_>> = BTreeMap::new();
    for own in bound {
        found.entry(own.ends).or_default().push(own.cells);
    }
    found
}

/// The pairs of two sites at one distance.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Alike {
    /// The lower one first.
    pub sites: [usize; 2],
    /// Å.
    pub distance: f64,
    /// Of the cell, each pair once.
    pub count: f64,
    /// Of their peak in the radial distribution function, whose peaks have the mean number of
    /// neighbours of an atom when all atoms scatter alike.
    pub area: f64,
    /// Mean square width of the peak (Å²).
    pub square: f64,
    /// What the width is times because the pairs are near ones.
    pub factor: f64,
}

/// Distances (Å) and widths (as a part) of pairs that symmetry makes alike differ by less.
const ALIKE: f64 = 1.0e-5;

/// Of all atoms of the cell, by the square of which G(r) is divided.
fn whole_length(atoms: &[Atom]) -> Result<f64, String> {
    let lengths = atoms.iter().map(|a| a.occupancy * a.weight);
    let (whole, size) = lengths.fold((0.0, 0.0), |(whole, size), own| {
        (whole + own, size + own.abs())
    });
    if whole.is_nan() || whole.abs() <= 1.0e-6 * size {
        return Err("the mean scattering length is 0, by which G(r) is divided".into());
    }
    Ok(whole)
}

/// The pairs less than `reach` (Å) apart by their distance, those of the same sites, distance and
/// width together. `sites` has the site of each atom of the cell.
pub fn list(
    crystal: &Crystal,
    terms: &Terms,
    sites: &[usize],
    reach: f64,
) -> Result<Vec<Alike>, String> {
    let atoms = &crystal.atoms;
    let pairs = Pairs {
        bound: by_ends(&crystal.bound),
        crystal,
        terms,
        metric: Metric::new(&crystal.cell).ok_or("this is no cell")?,
        changes: Vec::new(),
        widths: Vec::new(),
    };
    let count: f64 = atoms.iter().map(|a| a.occupancy).sum();
    let mean = whole_length(atoms)?;
    let mut found: Vec<Alike> = Vec::new();
    for one in (0..atoms.len()).filter(|&i| atoms[i].equivalents > 0) {
        for other in (0..atoms.len()).filter(|&j| sites[one] <= sites[j]) {
            // A pair of two sites is met from one of its ends only, one within a site from both.
            let ends = if sites[one] == sites[other] { 1.0 } else { 2.0 };
            let own = found.len();
            pairs.visit([one, other], [0.0, reach], false, &mut |peak, _| {
                let is_same = |to: &&mut Alike| {
                    (to.distance - peak.distance).abs() < ALIKE
                        && (to.square - peak.square).abs() < ALIKE * peak.square
                        && (to.factor - peak.factor).abs() < ALIKE
                };
                let count_here = 0.5 * ends * f64::from(atoms[one].equivalents);
                let area = ends * peak.area * count / (mean * mean);
                match found[own..].iter_mut().find(is_same) {
                    Some(same) => {
                        same.count += count_here;
                        same.area += area;
                    }
                    None => found.push(Alike {
                        sites: [sites[one], sites[other]],
                        distance: peak.distance,
                        count: count_here,
                        area,
                        square: peak.square,
                        factor: peak.factor,
                    }),
                }
            })?;
        }
    }
    found.sort_by(|a, b| (a.sites.cmp(&b.sites)).then(a.distance.total_cmp(&b.distance)));
    let mut alike: Vec<Alike> = Vec::new();
    for own in found {
        let near = alike
            .iter_mut()
            .rev()
            .take_while(|to| to.sites == own.sites && own.distance - to.distance < ALIKE);
        let mut near = near.filter(|to| {
            (to.square - own.square).abs() < ALIKE * own.square
                && (to.factor - own.factor).abs() < ALIKE
        });
        match near.next() {
            Some(same) => {
                same.count += own.count;
                same.area += own.area;
            }
            None => alike.push(own),
        }
    }
    alike.sort_by(|a, b| a.distance.total_cmp(&b.distance));
    Ok(alike)
}

/// G(r) at the distances `r` (Å), which rise from above 0.
///
/// The peak of a pair is a Gaussian over the distance of the pair, not over r as in PDFfit and
/// the notes on MolPDF: so it is for atoms that vibrate on their own in three dimensions, and it
/// differs from the other by σ²/r in place.
pub fn calculate(
    crystal: &Crystal,
    terms: &Terms,
    r: &[f64],
    wanted: &[Which],
) -> Result<Curve, String> {
    let metric = Metric::new(&crystal.cell).ok_or("this is no cell")?;
    let last = *r.last().ok_or("no distances")?;
    if r[0].is_nan() || r[0] <= 0.0 || !last.is_finite() || r.windows(2).any(|w| w[0] >= w[1]) {
        return Err("the distances must rise from above 0".into());
    }
    let whole = |v: f64| v.is_finite() && v > 0.0;
    if terms.qmax.is_some_and(|v| !whole(v)) || terms.diameter.is_some_and(|v| !whole(v)) {
        return Err("Qmax and the diameter must be above 0".into());
    }
    if terms.thickness.is_some_and(|v| !whole(v)) {
        return Err("the thickness must be above 0".into());
    }
    if terms.thickness.is_some() && terms.diameter.is_some() {
        return Err("the particles are spheres or sheets, not both".into());
    }
    if (terms.degree).is_some_and(|n| terms.diameter.is_none() || !DEGREES.contains(&n)) {
        return Err("a distribution of diameters needs their mean and a degree of 3 to 100".into());
    }
    let equivalents: u32 = crystal.atoms.iter().map(|a| a.equivalents).sum();
    if equivalents as usize != crystal.atoms.len() {
        return Err("the first atoms of the pairs do not stand for all of the cell".into());
    }
    let atoms = &crystal.atoms;
    let count: f64 = atoms.iter().map(|a| a.occupancy).sum();
    let mean = whole_length(atoms)?;
    let mut changes = Vec::new();
    let mut widths = Vec::new();
    for (column, which) in wanted.iter().enumerate() {
        match which {
            Which::Structure { cell, atoms: moved } => {
                let mut by_atom = vec![None; atoms.len()];
                for shift in moved {
                    *by_atom.get_mut(shift.atom).ok_or("no such atom")? = Some(*shift);
                }
                changes.push(Change {
                    column,
                    metric: (cell.iter().any(|v| *v != 0.0))
                        .then(|| metric.slope(&crystal.cell, cell)),
                    atoms: by_atom,
                });
            }
            Which::Diameter if terms.diameter.is_none() => {
                return Err("there is no diameter".into());
            }
            Which::Thickness if terms.thickness.is_none() => {
                return Err("there is no thickness".into());
            }
            Which::Sharpening if terms.sharpening.is_none() => {
                return Err("there is no sharpening".into());
            }
            Which::Qdamp | Which::Diameter | Which::Thickness => {}
            _ => widths.push((column, which)),
        }
    }
    let pairs = Pairs {
        bound: by_ends(&crystal.bound),
        crystal,
        terms,
        metric,
        changes,
        widths,
    };

    let fade = terms.qmax.map_or(0.0, |q| FADE * 2.0 * PI / q);
    let firsts = (0..atoms.len()).filter(|&i| atoms[i].equivalents > 0);
    let ends: Vec<[usize; 2]> = firsts
        .flat_map(|i| (0..atoms.len()).map(move |j| [i, j]))
        .collect();
    // Shells of the same width and groups of atoms, whatever the number of threads.
    let parts = |shells: usize| {
        let groups = PARTS.div_ceil(shells).min(ends.len());
        let each = ends.len().div_ceil(groups);
        let ends = &ends;
        (0..shells).flat_map(move |shell| ends.chunks(each).map(move |ends| (shell, ends)))
    };
    let shells = PARTS / 4;
    let own: Vec<_> = parts(shells).collect();
    let squares = |from: f64, to: f64, sofar: [f64; 2]| -> Result<[f64; 2], String> {
        let found = execution().map_ordered(own.len(), 2, |i| {
            let (shell, ends) = own[i];
            let ring = [shell, shell + 1].map(|k| from + (to - from) * k as f64 / shells as f64);
            let [mut least, mut widest] = [f64::INFINITY, 0.0];
            for ends in ends {
                pairs.visit(*ends, ring, false, &mut |peak, _| {
                    least = least.min(peak.square);
                    widest = widest.max(peak.square);
                })?;
            }
            Ok::<_, String>([least, widest])
        });
        found.into_iter().try_fold(sofar, |[least, widest], own| {
            let own = own?;
            Ok([least.min(own[0]), widest.max(own[1])])
        })
    };
    let within = squares(0.0, last + fade, [f64::INFINITY, 0.0])?;
    // Those beyond, of which a side is on the curve.
    let beyond = last + fade + 0.05 * last + REACH * within[1].sqrt();
    let [least, widest] = squares(last + fade, beyond, within)?;
    let mut step = (last / 100.0).min(least.sqrt() / FINE[0]);
    if let Some(q) = terms.qmax {
        step = step.min(PI / q / FINE[1]);
    }
    // One of a few steps, so that the curve moves smoothly with the parameters.
    step = (0.25 * (4.0 * step.log2()).floor()).exp2();
    let flat = last + 3.0 * step;
    let points = ((flat + fade) / step).ceil() as usize + 1;
    let end = step * points as f64;

    let far = end + REACH * widest.sqrt();
    let shells = (far / step) as usize / WINDOW + 1;
    let own: Vec<_> = parts(shells).collect();
    let drawn = execution().map_ordered(own.len(), 2, |i| {
        let (shell, ends) = own[i];
        let mut moments = Moments {
            step,
            first: shell * WINDOW,
            columns: 1 + wanted.len(),
            levels: BTreeMap::new(),
            sums: Vec::new(),
        };
        // From half a step before its first point to half a step before the next one's.
        let ring = [shell, shell + 1].map(|k| (step * ((WINDOW * k) as f64 - 0.5)).min(far));
        for ends in ends {
            pairs.visit(*ends, ring, true, &mut |peak, by| moments.add(peak, by))?;
        }
        Ok::<_, String>(moments.drawn(points))
    });
    let mut columns = vec![vec![0.0; points]; 1 + wanted.len()];
    for part in drawn {
        let (from, sums) = part?;
        let each = sums.len() / columns.len();
        if each > 0 {
            for (column, sums) in columns.iter_mut().zip(sums.chunks_exact(each)) {
                (column[from..].iter_mut().zip(sums)).for_each(|(y, own)| *y += own);
            }
        }
    }
    let mut slopes = columns.split_off(1);
    let mut curve = columns.remove(0);

    // Σ is divided by N <b>², and what a homogeneous crystal has is taken away.
    let by_composition = count / (mean * mean);
    let density = count / pairs.metric.volume;
    let shared = |r: f64| match (terms.diameter, terms.degree, terms.thickness) {
        (Some(d), None, _) => sphere(r, d),
        (Some(d), Some(degree), _) => spheres(r, d, degree),
        (None, _, Some(t)) => sheet(r, t),
        (None, _, None) => [1.0, 0.0],
    };
    let faded = |r: f64| {
        if fade == 0.0 || r <= flat {
            1.0
        } else {
            smooth((end - r) / (end - flat))
        }
    };
    // With its slopes by qdamp and the size of the particles.
    let envelope = |r: f64, part: f64| -> [f64; 3] {
        let damped = part * (-0.5 * (r * terms.qdamp).powi(2)).exp();
        let [value, by] = shared(r);
        let value = damped * value;
        [value, -r * r * terms.qdamp * value, damped * by]
    };
    let envelopes: Vec<[f64; 3]> = (0..points)
        .map(|k| step * k as f64)
        .map(|r| envelope(r, faded(r)))
        .collect();
    let mut by_norm = vec![0.0; wanted.len()];
    for ((which, slope), by_norm) in wanted.iter().zip(&mut slopes).zip(&mut by_norm) {
        let (mut by_factor, mut by_density) = (0.0, 0.0);
        if let Which::Structure { cell, atoms: moved } = which {
            let by_count: f64 = moved.iter().map(|m| m.occupancy).sum();
            let by_mean = moved.iter().map(|m| m.occupancy * atoms[m.atom].weight);
            by_factor =
                by_count / (mean * mean) - 2.0 * by_composition / mean * by_mean.sum::<f64>();
            let swelling = pairs.metric.slope(&crystal.cell, cell).volume;
            by_density = by_count / pairs.metric.volume - density * swelling;
            *by_norm = by_factor / by_composition - swelling;
        }
        for (k, (y, [envelope, by_damping, by_size])) in
            slope.iter_mut().zip(&envelopes).enumerate()
        {
            let line = 4.0 * PI * step * k as f64;
            let whole = by_composition * curve[k] - line * density;
            *y = match which {
                Which::Qdamp => whole * by_damping,
                Which::Diameter | Which::Thickness => whole * by_size,
                _ => envelope * (by_composition * *y + by_factor * curve[k] - line * by_density),
            };
        }
    }
    for (k, (y, [envelope, ..])) in curve.iter_mut().zip(&envelopes).enumerate() {
        *y = envelope * (by_composition * *y - 4.0 * PI * step * k as f64 * density);
    }
    let columns: Vec<Vec<f64>> = std::iter::once(curve).chain(slopes).collect();
    let cut = terms.qmax.map(|q| Cut::new(points, q * step));
    let taken = execution().map_ordered(columns.len().div_ceil(2), 2, |i| {
        let mut two: Vec<Vec<f64>> = columns.iter().skip(2 * i).take(2).cloned().collect();
        if let Some(cut) = &cut {
            cut.apply(&mut two);
        }
        two.iter().map(|own| at(own, step, r)).collect::<Vec<_>>()
    });
    let mut taken: Vec<Vec<f64>> = taken.into_iter().flatten().collect();
    if let Some(q) = terms.qmax {
        let norm = edge::Norm {
            value: by_composition,
            slopes: &by_norm,
        };
        let left_out = |r: f64| envelope(r, 1.0 - faded(r));
        let more = edge::beyond(&pairs, wanted, q, &norm, &left_out, r);
        for (own, more) in taken.iter_mut().zip(more) {
            own.iter_mut().zip(more).for_each(|(y, by)| *y += by);
        }
    }
    let slopes = taken.split_off(1);
    Ok(Curve {
        value: taken.remove(0),
        slopes,
    })
}

/// A given S(Q), at Q (Å⁻¹) that rise from above 0; the last of them is the cut-off.
#[derive(Clone, Copy, Debug)]
pub struct Structure<'a> {
    pub q: &'a [f64],
    pub value: &'a [f64],
    pub sigma: Option<&'a [f64]>,
}

/// G(r) from S(Q), as 2/π ∫ Q (S - 1) sin(Q r) dQ, and its standard uncertainty.
///
/// Q (S - 1) goes straight from point to point, and from 0 at Q = 0 to the first of them. `lorch`
/// multiplies it by sin(π Q/Qmax) / (π Q/Qmax): less ripple, for peaks that are broader than
/// [`calculate`] makes them. Neighbouring points of G(r) do not err independently.
pub fn transform(
    structure: &Structure,
    r: &[f64],
    lorch: bool,
) -> Result<(Vec<f64>, Option<Vec<f64>>), String> {
    let Structure { q, value, sigma } = *structure;
    let last = *q.last().ok_or("S(Q) has no points")?;
    if q[0].is_nan() || q[0] <= 0.0 || !last.is_finite() || q.windows(2).any(|w| w[0] >= w[1]) {
        return Err("Q must rise from above 0".into());
    }
    if value.len() != q.len() || sigma.is_some_and(|s| s.len() != q.len()) {
        return Err("S(Q) and its uncertainties must have a value at every Q".into());
    }
    if value
        .iter()
        .chain(sigma.unwrap_or(&[]))
        .any(|v| !v.is_finite())
    {
        return Err("S(Q) has a value that is no number".into());
    }
    if r.iter().any(|r| !r.is_finite() || *r <= 0.0) {
        return Err("the distances must be above 0".into());
    }
    let factors: Vec<f64> = (q.iter())
        .map(|q| {
            let x = PI * q / last;
            2.0 / PI * q * if lorch { x.sin() / x } else { 1.0 }
        })
        .collect();
    let one = |r: &f64| {
        let waves: Vec<[f64; 2]> = (q.iter().map(|q| (q * r).sin_cos()))
            .map(|(sin, cos)| [sin, cos])
            .collect();
        let (mut sum, mut variance) = (0.0, 0.0);
        for (i, [sin, cos]) in waves.iter().enumerate() {
            // The integral of the triangle that is 1 at this point and 0 at its neighbours.
            let (before, start) = if i == 0 {
                (0.0, 0.0)
            } else {
                (q[i - 1], waves[i - 1][0])
            };
            let mut weight = (sin - start) / ((q[i] - before) * r * r);
            weight += match waves.get(i + 1) {
                Some([end, _]) => (sin - end) / ((q[i + 1] - q[i]) * r * r),
                None => -cos / r,
            };
            weight *= factors[i];
            sum += weight * (value[i] - 1.0);
            variance += sigma.map_or(0.0, |s| (weight * s[i]).powi(2));
        }
        (sum, variance.sqrt())
    };
    let (own, errors): (Vec<f64>, Vec<f64>) = r.iter().map(one).unzip();
    Ok((own, sigma.map(|_| errors)))
}

/// From 0 to 1 with all its slopes 0 at both ends.
fn smooth(x: f64) -> f64 {
    let half = |x: f64| if x > 0.0 { (-1.0 / x).exp() } else { 0.0 };
    half(x) / (half(x) + half(1.0 - x))
}

/// A curve of points `step` apart from 0 on, odd about 0, between six of its points.
fn at(curve: &[f64], step: f64, r: &[f64]) -> Vec<f64> {
    let point = |k: i64| {
        let own = curve.get(k.unsigned_abs() as usize).copied();
        own.unwrap_or(0.0) * k.signum() as f64
    };
    let one = |r: &f64| {
        let below = (r / step).floor();
        let t = r / step - below + 2.0;
        let nodes = (0..6).map(|i| {
            let others = (0..6).filter(|&j| j != i);
            let weight = others.map(|j| (t - f64::from(j)) / f64::from(i - j));
            weight.product::<f64>() * point(below as i64 + i64::from(i) - 2)
        });
        nodes.sum()
    };
    r.iter().map(one).collect()
}

/// Takes out of odd curves the waves above a limit: the convolution with sin(limit n) / (π n).
struct Cut {
    /// Transformed.
    kernel: Vec<[f64; 2]>,
    waves: Vec<[f64; 2]>,
}

impl Cut {
    /// For curves of so many points; the limit is in radians by point.
    fn new(points: usize, limit: f64) -> Self {
        let size = (3 * points).next_power_of_two();
        let wrapped = |k: usize| if k <= size / 2 { k } else { size - k };
        let mut kernel: Vec<[f64; 2]> = (0..size)
            .map(|k| match wrapped(k) {
                0 => [limit / PI, 0.0],
                n => [(limit * n as f64).sin() / (PI * n as f64), 0.0],
            })
            .collect();
        let waves: Vec<[f64; 2]> = (0..size / 2)
            .map(|k| {
                let (sin, cos) = (2.0 * PI * k as f64 / size as f64).sin_cos();
                [cos, -sin]
            })
            .collect();
        fourier(&mut kernel, &waves);
        Self { kernel, waves }
    }

    /// The kernel is even, so that its transform is real, and two curves go as one complex.
    fn apply(&self, two: &mut [Vec<f64>]) {
        let size = self.kernel.len();
        let mut both = vec![[0.0; 2]; size];
        for (part, curve) in two.iter().enumerate() {
            for (k, y) in curve.iter().enumerate().skip(1) {
                both[k][part] = *y;
                both[size - k][part] = -y;
            }
        }
        fourier(&mut both, &self.waves);
        for (value, [by, _]) in both.iter_mut().zip(&self.kernel) {
            // The conjugate, whose transform is the conjugate of the inverse one.
            *value = [value[0] * by, -value[1] * by];
        }
        fourier(&mut both, &self.waves);
        for (part, curve) in two.iter_mut().enumerate() {
            let sign = if part == 0 { 1.0 } else { -1.0 };
            for (y, value) in curve.iter_mut().zip(&both) {
                *y = sign * value[part] / size as f64;
            }
        }
    }
}

/// Discrete Fourier transform in place; `waves` are exp(-2πi k/n) for the first half of k.
fn fourier(values: &mut [[f64; 2]], waves: &[[f64; 2]]) {
    let size = values.len();
    let bits = size.trailing_zeros();
    for k in 0..size {
        let other = k.reverse_bits() >> (usize::BITS - bits);
        if other > k {
            values.swap(k, other);
        }
    }
    let mut half = 1;
    while half < size {
        let every = size / (2 * half);
        for block in values.chunks_exact_mut(2 * half) {
            let (one, other) = block.split_at_mut(half);
            for ((a, b), [cos, sin]) in one.iter_mut().zip(other).zip(waves.iter().step_by(every)) {
                let turned = [b[0] * cos - b[1] * sin, b[0] * sin + b[1] * cos];
                *b = [a[0] - turned[0], a[1] - turned[1]];
                *a = [a[0] + turned[0], a[1] + turned[1]];
            }
        }
        half *= 2;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The curve and its slopes by area, distance and mean square width.
    fn gaussian(peak: &Peak, r: f64) -> [f64; 4] {
        let u = (r - peak.distance) / peak.square.sqrt();
        let own = (-0.5 * u * u).exp() / (peak.distance * (2.0 * PI * peak.square).sqrt());
        let by_distance = peak.area * own * (u / peak.square.sqrt() - 1.0 / peak.distance);
        let by_square = 0.5 * peak.area * own * (u * u - 1.0) / peak.square;
        [peak.area * own, own, by_distance, by_square]
    }

    #[test]
    fn a_sum_of_peaks_is_theirs_within_its_bound() {
        let step = 0.01;
        let least = (FINE[0] * step).powi(2);
        let slopes: Slopes = (0..3)
            .map(|k| (k, std::array::from_fn(|i| f64::from(u8::from(i == k)))))
            .collect();
        let mut worst = [0.0_f64; 4];
        // Between two points of the curve, over two levels of width from the finest step on.
        for (i, j) in (0..=20).flat_map(|i| (0..=64).map(move |j| (i, j))) {
            let peak = Peak {
                distance: step * (300.0 + 0.05 * f64::from(i)),
                area: 1.7,
                square: least * (1.0 + f64::from(j) / 640.0),
                factor: 1.0,
            };
            let mut moments = Moments {
                step,
                first: WINDOW,
                columns: 4,
                levels: BTreeMap::new(),
                sums: Vec::new(),
            };
            moments.add(&peak, &slopes);
            let (from, sums) = moments.drawn(1000);
            let each = sums.len() / 4;
            let mut off = [0.0_f64; 4];
            let mut top = [0.0_f64; 4];
            for k in 0..each {
                let own = gaussian(&peak, step * (from + k) as f64);
                for (column, own) in own.into_iter().enumerate() {
                    off[column] = off[column].max((own - sums[column * each + k]).abs());
                    top[column] = top[column].max(own.abs());
                }
            }
            for column in 0..4 {
                worst[column] = worst[column].max(off[column] / top[column]);
            }
        }
        println!("{}", worst.map(|v| format!("{v:.1e}")).join(" "));
        for (worst, bound) in worst.into_iter().zip([1.3e-9, 1.3e-9, 5.0e-8, 7.0e-7]) {
            assert!(worst < bound, "{worst:e} {bound:e}");
        }
    }
}
