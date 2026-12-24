//! Pair distribution function G(r) of a crystal from the distances between its atoms: Proffen &
//! Billinge, J. Appl. Cryst. 32 (1999) 572, with the envelope of a sphere of Farrow & Billinge,
//! Acta Cryst. A65 (2009) 232.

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
}

/// The mean square width of the peak of a pair at the distance r is
/// (U_i + U_j along it) (1 - delta1/r - delta2/r² + qbroad² r²), times ratio² for r < within.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Terms {
    /// Å.
    pub delta1: f64,
    /// Å².
    pub delta2: f64,
    pub ratio: f64,
    /// Å.
    pub within: f64,
    /// Å⁻¹.
    pub qbroad: f64,
    /// G(r) falls as exp(-(r qdamp)²/2), with qdamp in Å⁻¹.
    pub qdamp: f64,
    /// Å⁻¹. `None` is no cut-off. Without qdamp a reflection within about 0.006 Å⁻¹ of it is
    /// cut in part.
    pub qmax: Option<f64>,
    /// Of spherical particles (Å).
    pub diameter: Option<f64>,
}

impl Default for Terms {
    fn default() -> Self {
        Self {
            delta1: 0.0,
            delta2: 0.0,
            ratio: 1.0,
            within: 0.0,
            qbroad: 0.0,
            qdamp: 0.0,
            qmax: None,
            diameter: None,
        }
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
    Qbroad,
    Qdamp,
    Diameter,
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
    /// The columns of delta1, delta2, ratio and qbroad.
    widths: Vec<(usize, &'a Which)>,
}

/// The peak of a pair.
struct Peak {
    distance: f64,
    /// Without the normalization by the composition.
    area: f64,
    square: f64,
}

/// By column, the slopes of area, distance and mean square width of a peak.
type Slopes = Vec<(usize, [f64; 3])>;

impl Pairs<'_> {
    /// Calls `each` for every pair up to `end` apart; `slopes` is empty unless `with_slopes`.
    fn visit(
        &self,
        end: f64,
        with_slopes: bool,
        each: &mut dyn FnMut(&Peak, &Slopes),
    ) -> Result<(), String> {
        let atoms = &self.crystal.atoms;
        let mut slopes = Slopes::new();
        for (i, one) in atoms.iter().enumerate().filter(|(_, a)| a.equivalents > 0) {
            for (j, other) in atoms.iter().enumerate() {
                let own: Vec<&Change> = (self.changes.iter())
                    .filter(|c| c.metric.is_some() || c.atoms[i].is_some() || c.atoms[j].is_some())
                    .collect();
                let between: [f64; 3] = std::array::from_fn(|x| other.xyz[x] - one.xyz[x]);
                let [xs, ys, zs] = std::array::from_fn(|x| {
                    let far = end * self.metric.lengths[x];
                    (-far - between[x]).ceil() as i32..=(far - between[x]).floor() as i32
                });
                for x in xs {
                    for y in ys.clone() {
                        for z in zs.clone() {
                            let d = sum(between, [x, y, z].map(f64::from));
                            let covariant = times(&self.metric.direct, d);
                            let square = dot(covariant, d);
                            if square > end * end || square < SHARED * SHARED {
                                continue;
                            }
                            slopes.clear();
                            let own = if with_slopes { &own[..] } else { &[] };
                            let peak = self.peak([i, j], d, covariant, own, &mut slopes)?;
                            each(&peak, &slopes);
                        }
                    }
                }
            }
        }
        Ok(())
    }

    fn peak(
        &self,
        ends: [usize; 2],
        d: [f64; 3],
        covariant: [f64; 3],
        changes: &[&Change],
        slopes: &mut Slopes,
    ) -> Result<Peak, String> {
        let Terms {
            delta1,
            delta2,
            ratio,
            within,
            qbroad,
            ..
        } = *self.terms;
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
        let sharp = if r < within { ratio * ratio } else { 1.0 };
        let joint = sharp * (1.0 - delta1 / r - delta2 / square + qbroad * qbroad * square);
        let peak = Peak {
            distance: r,
            area: f64::from(pair[0].equivalents)
                * pair.iter().map(|a| a.occupancy * a.weight).product::<f64>(),
            square: still * joint,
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
            let by_joint = sharp
                * by_r
                * (delta1 / square + 2.0 * delta2 / (square * r) + 2.0 * qbroad * qbroad * r);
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
                    Which::Ratio if r < within => 2.0 * peak.square / ratio,
                    _ => continue,
                };
                slopes.push((*column, [0.0, 0.0, by]));
            }
        }
        Ok(peak)
    }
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
    let equivalents: u32 = crystal.atoms.iter().map(|a| a.equivalents).sum();
    if equivalents as usize != crystal.atoms.len() {
        return Err("the first atoms of the pairs do not stand for all of the cell".into());
    }
    let atoms = &crystal.atoms;
    let count: f64 = atoms.iter().map(|a| a.occupancy).sum();
    let mean: f64 = atoms.iter().map(|a| a.occupancy * a.weight).sum();
    let size: f64 = atoms.iter().map(|a| (a.occupancy * a.weight).abs()).sum();
    if mean.is_nan() || mean.abs() <= 1.0e-6 * size {
        return Err("the mean scattering length is 0, by which G(r) is divided".into());
    }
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
            Which::Qdamp | Which::Diameter => {}
            _ => widths.push((column, which)),
        }
    }
    let pairs = Pairs {
        crystal,
        terms,
        metric,
        changes,
        widths,
    };

    let fade = terms.qmax.map_or(0.0, |q| FADE * 2.0 * PI / q);
    let mut least = f64::INFINITY;
    let mut widest = 0.0_f64;
    pairs.visit(last + fade, false, &mut |peak, _| {
        least = least.min(peak.square);
        widest = widest.max(peak.square);
    })?;
    let mut step = (last / 100.0).min(least.sqrt() / FINE[0]);
    if let Some(q) = terms.qmax {
        step = step.min(PI / q / FINE[1]);
    }
    // One of a few steps, so that the curve moves smoothly with the parameters.
    step = (0.25 * (4.0 * step.log2()).floor()).exp2();
    let flat = last + 3.0 * step;
    let points = ((flat + fade) / step).ceil() as usize + 1;
    let end = step * points as f64;

    let mut curve = vec![0.0; points];
    let mut slopes = vec![vec![0.0; points]; wanted.len()];
    pairs.visit(end + REACH * widest.sqrt(), true, &mut |peak, by| {
        let Peak {
            distance,
            area,
            square,
        } = *peak;
        let reach = REACH * square.sqrt();
        let from = ((distance - reach) / step).ceil().max(0.0) as usize;
        let to = (((distance + reach) / step) as usize + 1).min(points);
        let Some(near) = curve.get_mut(from..to) else {
            return;
        };
        let norm = 1.0 / (distance * (2.0 * PI * square).sqrt());
        let gauss: Vec<[f64; 2]> = (from..to)
            .map(|k| {
                let u = step * k as f64 - distance;
                [u, norm * (-0.5 * u * u / square).exp()]
            })
            .collect();
        for (y, [_, g]) in near.iter_mut().zip(&gauss) {
            *y += area * g;
        }
        for &(column, [by_area, by_distance, by_square]) in by {
            let still = by_area - area * (by_distance / distance + 0.5 * by_square / square);
            let first = area * by_distance / square;
            let second = 0.5 * area * by_square / (square * square);
            for (y, [u, g]) in slopes[column][from..to].iter_mut().zip(&gauss) {
                *y += g * (still + u * (first + u * second));
            }
        }
    })?;

    // Σ is divided by N <b>², and what a homogeneous crystal has is taken away.
    let by_composition = count / (mean * mean);
    let density = count / pairs.metric.volume;
    let sphere = |r: f64| -> [f64; 2] {
        terms.diameter.map_or([1.0, 0.0], |d| {
            let x = r / d;
            if x >= 1.0 {
                return [0.0; 2];
            }
            let by = 1.5 * (x - x * x * x) / d;
            [1.0 - 1.5 * x + 0.5 * x * x * x, by]
        })
    };
    let faded = |r: f64| {
        if fade == 0.0 || r <= flat {
            1.0
        } else {
            smooth((end - r) / (end - flat))
        }
    };
    // With its slopes by qdamp and the diameter.
    let envelope = |r: f64, part: f64| -> [f64; 3] {
        let damped = part * (-0.5 * (r * terms.qdamp).powi(2)).exp();
        let [value, by] = sphere(r);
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
        for (k, (y, [envelope, by_damping, by_diameter])) in
            slope.iter_mut().zip(&envelopes).enumerate()
        {
            let line = 4.0 * PI * step * k as f64;
            let whole = by_composition * curve[k] - line * density;
            *y = match which {
                Which::Qdamp => whole * by_damping,
                Which::Diameter => whole * by_diameter,
                _ => envelope * (by_composition * *y + by_factor * curve[k] - line * by_density),
            };
        }
    }
    for (k, (y, [envelope, ..])) in curve.iter_mut().zip(&envelopes).enumerate() {
        *y = envelope * (by_composition * *y - 4.0 * PI * step * k as f64 * density);
    }
    let mut columns: Vec<&mut Vec<f64>> = std::iter::once(&mut curve).chain(&mut slopes).collect();
    if let Some(q) = terms.qmax {
        cut(&mut columns, q * step);
    }
    let mut taken: Vec<Vec<f64>> = columns.into_iter().map(|own| at(own, step, r)).collect();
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

/// Takes out of odd curves the waves above `limit`, in radians by point: the convolution with
/// sin(limit n) / (π n).
fn cut(curves: &mut [&mut Vec<f64>], limit: f64) {
    let points = curves[0].len();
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
    // The kernel is even, so that its transform is real, and two curves go as one complex.
    for two in curves.chunks_mut(2) {
        let mut both = vec![[0.0; 2]; size];
        for (part, curve) in two.iter().enumerate() {
            for (k, y) in curve.iter().enumerate().skip(1) {
                both[k][part] = *y;
                both[size - k][part] = -y;
            }
        }
        fourier(&mut both, &waves);
        for (value, [by, _]) in both.iter_mut().zip(&kernel) {
            // The conjugate, whose transform is the conjugate of the inverse one.
            *value = [value[0] * by, -value[1] * by];
        }
        fourier(&mut both, &waves);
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
