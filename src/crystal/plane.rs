//! Planes of the reciprocal lattice, with intensities and with settings of a diffractometer on
//! them.

use std::collections::BTreeMap;
use std::fmt::Write as _;

use schemars::JsonSchema;
use serde::{Deserialize, Serialize};

use crate::crystal::affine::whole;
use crate::crystal::lattice::{
    Hkl, Matrix, Rotation, Vector, cell, determinant, inverse, length, metric, misfit, product,
    real, times, transposed,
};
use crate::crystal::reduce::{Group, Rules};
use crate::crystal::{CrystalError, refuse};

const MOST_NODES: usize = 20_000;
/// Indices tried for the nodes.
const MOST_TRIED: f64 = 3.0e7;
/// How far from the plane, in steps from one plane to the next, a listed reflection may lie.
const ON_PLANE: f64 = 0.02;

fn zone() -> [i32; 3] {
    [0, 0, 1]
}

fn within() -> f64 {
    0.1
}

/// Which plane of which lattice.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct AskPlane {
    /// Å and degrees. That of the phase, of the file or of `ub` if left out.
    #[serde(default)]
    pub cell: Option<[f64; 6]>,
    /// Orientation matrix in 1/Å, by rows: its columns are a*, b* and c* with all angles of the
    /// diffractometer at zero, x along the scattering vector and z up the axis of ω. Without it
    /// `angles` are shown in a lattice that is not turned to the crystal.
    #[serde(default)]
    pub ub: Option<Matrix>,
    /// Marks what it forbids, and gives equivalents the same intensity: a space group, or
    /// operations with semicolons between them, or the symbol of a magnetic group or of one of
    /// superspace. That of the phase if left out.
    #[serde(default)]
    pub group: Option<String>,
    /// The direction u v w of the crystal to which the plane is perpendicular.
    #[serde(default = "zone")]
    pub axis: [i32; 3],
    /// h·u + k·v + l·w of the plane, for u v w without a common divisor. Of satellites a fraction.
    #[serde(default)]
    pub level: f64,
    /// All planes, which are then to be seen as a body.
    #[serde(default)]
    pub all_levels: bool,
    /// Å, to which nodes are shown. The smallest of the reflections if left out.
    #[serde(default)]
    pub d_min: Option<f64>,
    /// Propagation vectors, for nodes at ±k from the others.
    #[serde(default)]
    pub waves: Vec<Vector>,
    /// Å, for `angles`.
    #[serde(default)]
    pub wavelength: Option<f64>,
    /// Settings of the diffractometer to show: ω, χ, φ in degrees with 2θ = 2ω, or 2θ, ω, χ, φ.
    /// With `distance` the place on the detector stands before them.
    #[serde(default)]
    pub angles: Vec<Vec<f64>>,
    /// From the sample to a flat detector that faces it at 2θ, mm. Each of `angles` then begins
    /// with where the reflection is on it: mm from its centre towards larger 2θ, and mm up along
    /// the axis of ω.
    #[serde(default)]
    pub distance: Option<f64>,
    /// How far a setting may be from the plane, in steps from one plane to the next.
    #[serde(default = "within")]
    pub within: f64,
    /// Intensities stay where they were measured and do not go to the equivalents.
    #[serde(default)]
    pub as_measured: bool,
}

impl Default for AskPlane {
    fn default() -> Self {
        Self {
            cell: None,
            ub: None,
            group: None,
            axis: zone(),
            level: 0.0,
            all_levels: false,
            d_min: None,
            waves: Vec::new(),
            wavelength: None,
            angles: Vec::new(),
            distance: None,
            within: within(),
            as_measured: false,
        }
    }
}

/// The places `at` are in 1/Å: to the right and up in the plane, and towards the viewer.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Node {
    pub hkl: Vector,
    pub at: Vector,
    pub satellite: bool,
    pub absent: bool,
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Intense {
    pub hkl: Vector,
    pub at: Vector,
    /// The mean where several of the list are equivalent.
    pub intensity: f64,
    pub count: usize,
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Setting {
    /// From 1, in the order of the list.
    pub number: usize,
    pub hkl: Vector,
    pub at: Vector,
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct ReciprocalPlane {
    pub cell: [f64; 6],
    pub group: Option<String>,
    /// Without a common divisor.
    pub axis: [i32; 3],
    /// Nothing for all of them.
    pub level: Option<f64>,
    pub d_min: f64,
    /// The indices that go to the right.
    pub right: Hkl,
    /// Places of a*, b* and c*.
    pub axes: [Vector; 3],
    pub nodes: Vec<Node>,
    pub intensities: Vec<Intense>,
    pub settings: Vec<Setting>,
    /// Reflections and settings that are on no plane shown.
    pub elsewhere: [usize; 2],
    pub remarks: Vec<String>,
}

fn dot(a: Vector, b: Vector) -> f64 {
    (0..3).map(|i| a[i] * b[i]).sum()
}

fn cross(a: Vector, b: Vector) -> Vector {
    std::array::from_fn(|i| {
        let [j, k] = [(i + 1) % 3, (i + 2) % 3];
        a[j] * b[k] - a[k] * b[j]
    })
}

fn unit(v: Vector) -> Vector {
    let size = dot(v, v).sqrt();
    v.map(|part| part / size)
}

/// Columns a*, b*, c* with a* along x and b* in the plane of x and y.
fn standing(reciprocal: &Matrix) -> Matrix {
    let g = reciprocal;
    let mut b = [[0.0; 3]; 3];
    for j in 0..3 {
        for i in 0..=j {
            let rest = g[i][j] - (0..i).map(|k| b[k][i] * b[k][j]).sum::<f64>();
            b[i][j] = if i == j { rest.sqrt() } else { rest / b[i][i] };
        }
    }
    b
}

/// The scattering vector in 1/Å in the frame of [`AskPlane::ub`].
fn scattering(
    setting: &[f64],
    wavelength: f64,
    distance: Option<f64>,
) -> Result<Vector, CrystalError> {
    if !setting.iter().all(|own| own.is_finite()) {
        return refuse("a setting needs numbers");
    }
    // The place on the detector, as parts of its distance.
    let (right, up, angles) = match (distance, setting) {
        (None, angles) => (0.0, 0.0, angles),
        (Some(away), [x, y, angles @ ..]) if angles.len() > 2 => (x / away, y / away, angles),
        _ => {
            return refuse(
                "with a distance a setting has the place on the detector first: x y ω χ φ or \
                 x y 2θ ω χ φ",
            );
        }
    };
    let [two_theta, omega, chi, phi] = match *angles {
        [omega, chi, phi] => [2.0 * omega, omega, chi, phi],
        [two_theta, omega, chi, phi] => [two_theta, omega, chi, phi],
        _ => {
            return refuse(
                "a setting is ω χ φ or 2θ ω χ φ, and x y before them on a detector whose distance \
                 is given",
            );
        }
    };
    // The beam goes along y, and 2θ from there to x.
    let (sine, cosine) = two_theta.to_radians().sin_cos();
    let out = unit([sine + right * cosine, cosine - right * sine, up]);
    let q = [out[0], out[1] - 1.0, out[2]].map(|part| part / wavelength);

    let (sine, cosine) = omega.to_radians().sin_cos();
    let q = [
        cosine * q[0] - sine * q[1],
        sine * q[0] + cosine * q[1],
        q[2],
    ];
    let (sine, cosine) = chi.to_radians().sin_cos();
    let q = [
        cosine * q[0] - sine * q[2],
        q[1],
        sine * q[0] + cosine * q[2],
    ];
    let (sine, cosine) = phi.to_radians().sin_cos();
    Ok([
        cosine * q[0] - sine * q[1],
        sine * q[0] + cosine * q[1],
        q[2],
    ])
}

fn divisor(own: [i32; 3]) -> i32 {
    own.iter().fold(0, |a, b| {
        let (mut a, mut b) = (a, b.abs());
        while b != 0 {
            (a, b) = (b, a % b);
        }
        a
    })
}

/// a*, b* or c* if it lies in the plane, or else the shortest vector that does.
fn to_the_right(axis: [i32; 3], reciprocal: &Matrix) -> Hkl {
    if let Some(i) = (0..3).find(|i| axis[*i] == 0) {
        return std::array::from_fn(|j| i32::from(i == j));
    }
    let [u, v, w] = axis;
    let reach = axis.iter().map(|part| part.abs()).max().unwrap_or(1);
    let mut best = [v, -u, 0];
    let size = |own: Hkl| length(reciprocal, own.map(f64::from));
    for h in 0..=reach {
        for k in -reach..=reach {
            let rest = -(h * u + k * v);
            let own = [h, k, rest / w];
            let shorter = || size(own) < size(best) * (1.0 - 1.0e-9);
            if rest % w == 0 && own != [0; 3] && shorter() {
                best = own;
            }
        }
    }
    let common = divisor(best);
    let first = best
        .iter()
        .find(|part| **part != 0)
        .map_or(1, |p| p.signum());
    best.map(|part| part / common * first)
}

/// Which of the planes is asked for.
struct Frame {
    axis: Vector,
    level: Option<f64>,
    b: Matrix,
    right: Vector,
    up: Vector,
    forward: Vector,
}

impl Frame {
    fn at(&self, hkl: Vector) -> Vector {
        let q = times(&self.b, hkl);
        [self.right, self.up, self.forward].map(|own| dot(own, q))
    }

    fn has(&self, hkl: Vector, tolerance: f64) -> bool {
        self.level
            .is_none_or(|level| (dot(self.axis, hkl) - level).abs() <= tolerance)
    }
}

impl Group {
    fn forbids(&self, hkl: Hkl) -> bool {
        match &self.rules {
            Rules::Table(own) => own.is_systematically_absent(hkl) == Ok(true),
            Rules::Given(own) => own.nature(hkl, &vec![0; own.waves()]).is_none(),
        }
    }

    /// The centring translations with their steps along each of so many waves. A group of
    /// superspace with another number of waves says nothing of steps along these.
    fn centring(&self, waves: usize) -> Vec<(Vector, Vec<f64>)> {
        const ONE: Rotation = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
        match &self.rules {
            Rules::Table(own) => (own.operations().iter())
                .filter(|own| own.rotation() == ONE)
                .map(|own| (own.translation().map(|t| t.as_f64()), vec![0.0; waves]))
                .collect(),
            Rules::Given(own) => (own.all.iter())
                .filter(|own| own.rotation() == ONE && !own.reverses_time)
                .filter_map(|own| {
                    let along = own.shift[3..].to_vec();
                    let along = match along.len() == waves {
                        true => along,
                        false if along.iter().all(|t| whole(*t)) => vec![0.0; waves],
                        false => return None,
                    };
                    Some((std::array::from_fn(|i| own.shift[i]), along))
                })
                .collect(),
        }
    }
}

/// Where satellites lie from the nodes.
struct Offset {
    by: Vector,
    /// How often each wave is in it.
    orders: Vec<f64>,
}

fn lattice(asked: &AskPlane) -> Result<Matrix, CrystalError> {
    let of_ub = |ub: &Matrix| {
        let volume = determinant(ub);
        if !volume.is_finite() || volume.abs() < 1.0e-12 {
            return refuse("the orientation matrix has no volume");
        }
        Ok(product(&transposed(ub), ub))
    };
    match (&asked.cell, &asked.ub) {
        (Some(own), None) => Ok(inverse(&metric(*own)?)),
        (None, Some(ub)) => of_ub(ub),
        (Some(own), Some(ub)) => {
            let [given, turned] = [inverse(&metric(*own)?), of_ub(ub)?];
            let far = |i: usize, j: usize| {
                (given[i][j] - turned[i][j]).abs() / (given[i][i] * given[j][j]).sqrt()
            };
            if (0..9).any(|n| far(n / 3, n % 3) > 0.05) {
                let [a, b, c, alpha, beta, gamma] = cell(&inverse(&turned));
                return refuse(format!(
                    "the orientation matrix is of another cell, {a:.3} {b:.3} {c:.3} {alpha:.2} \
                     {beta:.2} {gamma:.2}; it has to be in 1/Å, without the wavelength"
                ));
            }
            Ok(given)
        }
        (None, None) => refuse("a cell is needed"),
    }
}

/// `measured` are indices with an intensity.
pub fn reciprocal_plane(
    asked: &AskPlane,
    measured: &[(Vector, f64)],
) -> Result<ReciprocalPlane, CrystalError> {
    let reciprocal = lattice(asked)?;
    let direct = inverse(&reciprocal);
    let common = divisor(asked.axis);
    if common == 0 {
        return refuse("the direction u v w cannot be 0 0 0");
    }
    if asked.axis.iter().any(|part| part.abs() > 100) {
        return refuse("u, v and w go to 100");
    }
    if !asked.level.is_finite() || !(0.0..=0.5).contains(&asked.within) {
        return refuse("the level is a number, and settings may be up to 0.5 from the plane");
    }
    let mut remarks = Vec::new();
    let group = asked.group.as_deref().map(Group::read).transpose()?;
    if let Some(group) = &group {
        let turns = group.laue();
        if turns.iter().any(|own| misfit(&direct, &real(own)) > 0.01) {
            return refuse(format!(
                "the cell does not have the symmetry of {}",
                group.name
            ));
        }
    }

    let axis = asked.axis.map(|part| part / common);
    let right = to_the_right(axis, &reciprocal);
    let b = standing(&reciprocal);
    let across = unit(times(&b, right.map(f64::from)));
    let forward = unit(times(&inverse(&transposed(&b)), axis.map(f64::from)));
    let frame = Frame {
        axis: axis.map(f64::from),
        level: (!asked.all_levels).then_some(asked.level),
        b,
        right: across,
        up: cross(forward, across),
        forward,
    };

    let settings = settings(asked, &reciprocal, &mut remarks)?;
    if !measured
        .iter()
        .all(|(hkl, own)| hkl.iter().chain([own]).all(|v| v.is_finite()))
    {
        return refuse("the reflections need finite indices and intensities");
    }
    let listed = measured.iter().map(|(hkl, _)| *hkl);
    let farthest = (listed.chain(settings.iter().copied()))
        .map(|hkl| length(&reciprocal, hkl))
        .fold(0.0, f64::max);
    let d_min = match asked.d_min {
        Some(d) if d > 0.0 && d.is_finite() => d,
        Some(_) => return refuse("the smallest d has to be above 0"),
        None if farthest > 0.0 => (1.0 - 1.0e-6) / farthest,
        None => determinant(&direct).cbrt() / 6.0,
    };

    let nodes = nodes(
        &frame,
        &direct,
        &reciprocal,
        d_min,
        &asked.waves,
        group.as_ref(),
    )?;
    let equivalents = group.as_ref().filter(|_| !asked.as_measured);
    let (intensities, unseen) = spread(measured, &frame, &reciprocal, d_min, equivalents);
    let far = |hkl: Vector| length(&reciprocal, hkl) * d_min > 1.0;
    let shown = settings.iter().enumerate().filter_map(|(i, hkl)| {
        let own = frame.has(*hkl, asked.within) && !far(*hkl);
        own.then(|| Setting {
            number: i + 1,
            hkl: *hkl,
            at: frame.at(*hkl),
        })
    });
    let shown: Vec<_> = shown.collect();
    Ok(ReciprocalPlane {
        cell: asked.cell.unwrap_or_else(|| cell(&direct)),
        group: group.map(|own| own.name),
        axis,
        level: frame.level,
        d_min,
        right,
        axes: [0, 1, 2].map(|i| frame.at(std::array::from_fn(|j| f64::from(u8::from(i == j))))),
        nodes,
        elsewhere: [unseen, settings.len() - shown.len()],
        intensities,
        settings: shown,
        remarks,
    })
}

/// Indices of the settings.
fn settings(
    asked: &AskPlane,
    reciprocal: &Matrix,
    remarks: &mut Vec<String>,
) -> Result<Vec<Vector>, CrystalError> {
    if asked.angles.is_empty() {
        return Ok(Vec::new());
    }
    let Some(wavelength) = asked.wavelength.filter(|own| *own > 0.0 && own.is_finite()) else {
        return refuse("the angles need a wavelength");
    };
    if (asked.distance).is_some_and(|own| !(own > 0.0 && own.is_finite())) {
        return refuse("the distance of the detector is above 0 mm");
    }
    let ub = asked.ub.unwrap_or_else(|| {
        remarks.push(
            "without an orientation matrix the settings are shown with a* along x and b* in the \
             plane of x and y of the diffractometer, so their pattern is turned against the nodes"
                .into(),
        );
        standing(reciprocal)
    });
    let back = inverse(&ub);
    let each = asked.angles.iter().enumerate().map(|(i, own)| {
        let q = scattering(own, wavelength, asked.distance)
            .map_err(|error| CrystalError::Refused(format!("setting {}: {error}", i + 1)))?;
        Ok(times(&back, q))
    });
    each.collect()
}

fn nodes(
    frame: &Frame,
    direct: &Matrix,
    reciprocal: &Matrix,
    d_min: f64,
    waves: &[Vector],
    group: Option<&Group>,
) -> Result<Vec<Node>, CrystalError> {
    let centring = group.map_or(Vec::new(), |own| own.centring(waves.len()));
    let in_lattice = |hkl: Vector, orders: &[f64]| {
        centring.iter().all(|(shift, along)| {
            let turn = orders.iter().zip(along).map(|(m, t)| m * t).sum::<f64>();
            whole(dot(hkl, *shift) + turn)
        })
    };
    let mut offsets = vec![Offset {
        by: [0.0; 3],
        orders: vec![0.0; waves.len()],
    }];
    for (n, wave) in waves.iter().enumerate() {
        if !wave
            .iter()
            .all(|part| part.is_finite() && part.abs() <= 10.0)
        {
            return refuse("a propagation vector has parts up to 10");
        }
        for sign in [1.0, -1.0] {
            let by = wave.map(|part| sign * part);
            let mut orders = vec![0.0; waves.len()];
            orders[n] = sign;
            // k and −k of half a reciprocal lattice vector give the same nodes.
            let same = |other: &Offset| {
                let step: Vector = std::array::from_fn(|i| by[i] - other.by[i]);
                let more: Vec<_> = orders
                    .iter()
                    .zip(&other.orders)
                    .map(|(a, b)| a - b)
                    .collect();
                let is_whole = step.iter().all(|v| (v - v.round()).abs() < 1.0e-6);
                is_whole && in_lattice(step.map(f64::round), &more)
            };
            if !offsets.iter().any(same) {
                offsets.push(Offset { by, orders });
            }
        }
    }
    let reach = [0, 1, 2].map(|i| direct[i][i].sqrt() / d_min);
    let tried: f64 = reach.iter().map(|own| 2.0 * own + 1.0).product();
    if tried * offsets.len() as f64 > MOST_TRIED {
        return refuse("too many nodes; ask for a larger smallest d");
    }
    let none = vec![0.0; waves.len()];
    let mut found = Vec::new();
    for (n, Offset { by, .. }) in offsets.iter().enumerate() {
        let range = |i: usize| {
            let ends = [-reach[i] - by[i], reach[i] - by[i]];
            ends[0].floor() as i32..=ends[1].ceil() as i32
        };
        for h in range(0) {
            for k in range(1) {
                for l in range(2) {
                    let own = [h, k, l];
                    let hkl: Vector = std::array::from_fn(|i| f64::from(own[i]) + by[i]);
                    let is_origin = hkl == [0.0; 3];
                    if is_origin
                        || !frame.has(hkl, 1.0e-4)
                        || length(reciprocal, hkl) * d_min > 1.0 + 1.0e-9
                        || n > 0 && !in_lattice(own.map(f64::from), &none)
                    {
                        continue;
                    }
                    if found.len() == MOST_NODES {
                        return refuse(format!(
                            "more than {MOST_NODES} nodes; ask for a larger smallest d"
                        ));
                    }
                    found.push(Node {
                        hkl,
                        at: frame.at(hkl),
                        satellite: n > 0,
                        absent: n == 0 && group.is_some_and(|group| group.forbids(own)),
                    });
                }
            }
        }
    }
    Ok(found)
}

/// The intensities on the plane, and how many of the list have none there.
fn spread(
    measured: &[(Vector, f64)],
    frame: &Frame,
    reciprocal: &Matrix,
    d_min: f64,
    group: Option<&Group>,
) -> (Vec<Intense>, usize) {
    let turns = group.map(|own| own.laue().iter().map(real).collect::<Vec<_>>());
    let turns = turns.unwrap_or_else(|| vec![[[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]]);
    let turns: Vec<_> = turns.iter().map(transposed).collect();
    let mut sums: BTreeMap<[i64; 3], (Vector, f64, usize)> = BTreeMap::new();
    let mut unseen = 0;
    for (hkl, intensity) in measured {
        let mut images = BTreeMap::new();
        if length(reciprocal, *hkl) * d_min <= 1.0 + 1.0e-9 {
            for turn in &turns {
                let own = times(turn, *hkl);
                if frame.has(own, ON_PLANE) {
                    images.insert(own.map(|part| (part * 1.0e3).round() as i64), own);
                }
            }
        }
        unseen += usize::from(images.is_empty());
        for (key, own) in images {
            let sum = sums.entry(key).or_insert((own, 0.0, 0));
            sum.1 += intensity;
            sum.2 += 1;
        }
    }
    let each = sums.into_values().map(|(hkl, sum, count)| Intense {
        hkl,
        at: frame.at(hkl),
        intensity: sum / count as f64,
        count,
    });
    (each.collect(), unseen)
}

/// `1 0 -2`, or with three decimals where they are not whole.
#[must_use]
pub fn indices(hkl: Vector) -> String {
    let each = hkl.map(|part| match (part - part.round()).abs() < 5.0e-4 {
        true => format!("{}", part.round() as i64),
        false => format!("{part:.3}"),
    });
    each.join(" ")
}

impl ReciprocalPlane {
    /// `perpendicular to [0 0 1], l = 0`.
    #[must_use]
    pub fn name(&self) -> String {
        let [u, v, w] = self.axis;
        let Some(level) = self.level else {
            return format!("all planes, seen along [{u} {v} {w}]");
        };
        let mut sum = String::new();
        for (part, index) in self.axis.iter().zip(["h", "k", "l"]) {
            if *part == 0 {
                continue;
            }
            let sign = match (sum.is_empty(), *part < 0) {
                (true, false) => "",
                (true, true) => "-",
                (false, false) => " + ",
                (false, true) => " - ",
            };
            let times = match part.abs() {
                1 => String::new(),
                n => n.to_string(),
            };
            let _ = write!(sum, "{sign}{times}{index}");
        }
        format!("plane perpendicular to [{u} {v} {w}], {sum} = {level}")
    }

    #[must_use]
    pub fn text(&self) -> String {
        let mut out = format!("{}\n", self.name());
        let [a, b, c, alpha, beta, gamma] = self.cell;
        let _ = write!(
            out,
            "cell {a:.4} {b:.4} {c:.4} {alpha:.3} {beta:.3} {gamma:.3}"
        );
        if let Some(group) = &self.group {
            let _ = write!(out, ", {group}");
        }
        let [h, k, l] = self.right;
        let absent = self.nodes.iter().filter(|own| own.absent).count();
        let satellites = self.nodes.iter().filter(|own| own.satellite).count();
        let _ = write!(
            out,
            "\nnodes to d = {:.4} Å: {}, of them {absent} forbidden",
            self.d_min,
            self.nodes.len()
        );
        if satellites > 0 {
            let _ = write!(out, " and {satellites} satellites");
        }
        let _ = writeln!(out, "\nx along {h} {k} {l}; x and y in 1/Å");
        for remark in &self.remarks {
            let _ = writeln!(out, "{remark}");
        }
        if !self.intensities.is_empty() || self.elsewhere[0] > 0 {
            let _ = writeln!(
                out,
                "\n{:>22} {:>9} {:>9} {:>12} {:>4}",
                "h k l", "x", "y", "intensity", "n"
            );
            for own in &self.intensities {
                let _ = writeln!(
                    out,
                    "{:>22} {:9.4} {:9.4} {:12.5} {:4}",
                    indices(own.hkl),
                    own.at[0],
                    own.at[1],
                    own.intensity,
                    own.count
                );
            }
            let _ = writeln!(out, "{} of the list are not shown", self.elsewhere[0]);
        }
        if !self.settings.is_empty() || self.elsewhere[1] > 0 {
            let _ = writeln!(
                out,
                "\n{:>7} {:>8} {:>8} {:>8} {:>9} {:>9}  nearest node",
                "setting", "h", "k", "l", "x", "y"
            );
            for own in &self.settings {
                let [h, k, l] = own.hkl;
                let near = indices(own.hkl.map(f64::round));
                let _ = writeln!(
                    out,
                    "{:7} {h:8.3} {k:8.3} {l:8.3} {:9.4} {:9.4}  {near}",
                    own.number, own.at[0], own.at[1]
                );
            }
            let _ = writeln!(out, "{} settings are not shown", self.elsewhere[1]);
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn cubic(group: &str, axis: [i32; 3], d_min: f64) -> AskPlane {
        AskPlane {
            cell: Some([4.0, 4.0, 4.0, 90.0, 90.0, 90.0]),
            group: Some(group.into()),
            axis,
            d_min: Some(d_min),
            ..AskPlane::default()
        }
    }

    fn near(a: Vector, b: Vector) -> bool {
        (0..3).all(|i| (a[i] - b[i]).abs() < 1.0e-9)
    }

    #[test]
    fn a_layer_of_a_centred_lattice() {
        // h² + k² ≤ 4: 12 nodes, and F leaves 2 0, 0 2 and 1 1 is forbidden for l = 0.
        let own = reciprocal_plane(&cubic("F m -3 m", [0, 0, 2], 2.0), &[]).unwrap();
        assert_eq!(own.axis, [0, 0, 1]);
        assert_eq!(own.nodes.len(), 12);
        let allowed: Vec<_> = own.nodes.iter().filter(|own| !own.absent).collect();
        assert_eq!(allowed.len(), 4);
        let up = own.nodes.iter().find(|own| own.hkl == [0.0, 2.0, 0.0]);
        assert!(near(up.unwrap().at, [0.0, 0.5, 0.0]));
        assert!(own.name().ends_with("[0 0 1], l = 0"));

        // With l = 1 the nodes h² + k² ≤ 3 with both odd.
        let first = AskPlane {
            level: 1.0,
            ..cubic("F m -3 m", [0, 0, 1], 2.0)
        };
        let own = reciprocal_plane(&first, &[]).unwrap();
        assert_eq!(own.nodes.len(), 9);
        let allowed = own.nodes.iter().filter(|own| !own.absent);
        assert!(allowed.clone().all(|own| (own.at[2] - 0.25).abs() < 1.0e-9));
        assert_eq!(allowed.count(), 4);
    }

    #[test]
    fn along_the_diagonal_of_a_cube() {
        let own = reciprocal_plane(&cubic("P m -3 m", [1, 1, 1], 2.8), &[]).unwrap();
        // Six of the kind 1 -1 0 at √2/4, 60° apart.
        assert_eq!(own.nodes.len(), 6);
        assert_eq!(
            own.nodes
                .iter()
                .filter(|own| own.at[1].abs() < 1.0e-9)
                .count(),
            2
        );
        for node in &own.nodes {
            assert!((dot(node.at, node.at) - 2.0 / 16.0).abs() < 1.0e-12);
            assert!(node.at[2].abs() < 1.0e-12);
        }
        assert_eq!(own.right.iter().sum::<i32>(), 0);
    }

    #[test]
    fn an_oblique_lattice_keeps_its_angle() {
        let asked = AskPlane {
            cell: Some([5.0, 7.0, 9.0, 90.0, 110.0, 90.0]),
            axis: [0, 1, 0],
            d_min: Some(3.0),
            ..AskPlane::default()
        };
        let own = reciprocal_plane(&asked, &[]).unwrap();
        let [a, b, c] = own.axes;
        let sine = 110f64.to_radians().sin();
        assert!(near(a, [1.0 / (5.0 * sine), 0.0, 0.0]));
        assert!(near(b, [0.0, 0.0, 1.0 / 7.0]));
        // β* = 70°; seen against b, c* is below a*.
        let turn = c[1].atan2(c[0]).to_degrees();
        assert!((turn + 70.0).abs() < 1.0e-9, "{turn}");
        assert!((c[0].hypot(c[1]) - 1.0 / (9.0 * sine)).abs() < 1.0e-12);
    }

    #[test]
    fn intensities_go_to_the_equivalents() {
        let list = [
            ([2.0, 0.0, 0.0], 10.0),
            ([0.0, 0.0, 2.0], 14.0),
            ([1.0, 1.0, 1.0], 5.0),
        ];
        let asked = cubic("F m -3 m", [0, 0, 1], 1.9);
        let own = reciprocal_plane(&asked, &list).unwrap();
        assert_eq!(own.intensities.len(), 4);
        for spot in &own.intensities {
            assert_eq!((spot.intensity, spot.count), (12.0, 2));
        }
        assert_eq!(own.elsewhere, [1, 0]);
        let asked = AskPlane {
            as_measured: true,
            ..asked
        };
        let own = reciprocal_plane(&asked, &list).unwrap();
        assert_eq!(own.intensities.len(), 1);
        assert_eq!(own.elsewhere, [2, 0]);
    }

    #[test]
    fn satellites_lie_beside_the_nodes() {
        let asked = AskPlane {
            level: 0.25,
            waves: vec![[0.0, 0.0, 0.25]],
            ..cubic("P m -3 m", [0, 0, 1], 3.9)
        };
        let own = reciprocal_plane(&asked, &[]).unwrap();
        assert_eq!(own.nodes.len(), 1);
        assert_eq!(own.nodes[0].hkl, [0.0, 0.0, 0.25]);
        let half = AskPlane {
            level: 0.5,
            waves: vec![[0.0, 0.0, 0.5]],
            ..cubic("P m -3 m", [0, 0, 1], 7.9)
        };
        assert_eq!(reciprocal_plane(&half, &[]).unwrap().nodes.len(), 1);
    }

    /// In a centred lattice they lie beside the nodes of the lattice alone, and an integer wave
    /// that is not of the lattice puts them where a node is forbidden.
    #[test]
    fn a_node_that_the_centring_forbids_has_no_satellites() {
        let of = |wave: Vector, level: f64| {
            let asked = AskPlane {
                level,
                waves: vec![wave],
                ..cubic("I m -3 m", [0, 0, 1], 1.9)
            };
            let own = reciprocal_plane(&asked, &[]).unwrap();
            let own = own.nodes.into_iter().filter(|own| own.satellite);
            own.map(|own| own.hkl).collect::<Vec<_>>()
        };
        let beside = of([0.0, 0.0, 0.25], 0.25);
        assert!(!beside.is_empty());
        for hkl in beside {
            assert_eq!((hkl[0] + hkl[1]) % 2.0, 0.0, "{hkl:?}");
        }
        let between = of([0.0, 0.0, 1.0], 0.0);
        assert!(between.contains(&[1.0, 0.0, 0.0]), "{between:?}");
        assert!(!between.contains(&[1.0, 1.0, 0.0]), "{between:?}");
    }

    #[test]
    fn a_place_on_the_detector_is_a_direction() {
        // The beam goes along y and the detector stands at 2θ = 90°, facing it along x: 30 mm
        // on towards larger 2θ are -y, 40 mm up are z.
        let long = 12500.0f64.sqrt();
        let lab = [100.0 / long, -30.0 / long - 1.0, 40.0 / long].map(|own| own / 1.5);
        let asked = |angles: Vec<f64>| AskPlane {
            ub: Some([[0.25, 0.0, 0.0], [0.0, 0.25, 0.0], [0.0, 0.0, 0.25]]),
            wavelength: Some(1.5),
            all_levels: true,
            distance: Some(100.0),
            angles: vec![angles],
            ..AskPlane::default()
        };
        let hkl = |own: &AskPlane| reciprocal_plane(own, &[]).unwrap().settings[0].hkl;
        let still = hkl(&asked(vec![30.0, 40.0, 90.0, 0.0, 0.0, 0.0]));
        assert!(near(still, lab.map(|own| 4.0 * own)), "{still:?}");
        // φ turns the crystal about z, from x to -y.
        let turned = hkl(&asked(vec![30.0, 40.0, 90.0, 0.0, 0.0, 90.0]));
        assert!(near(turned, [-still[1], still[0], still[2]]), "{turned:?}");

        // On the level line x is an angle more of 2θ, and the centre is none.
        let more = 0.3f64.atan().to_degrees();
        let plain = |angles| AskPlane {
            distance: None,
            ..asked(angles)
        };
        let off = hkl(&asked(vec![30.0, 0.0, 40.0, 25.0, 50.0, 70.0]));
        let straight = hkl(&plain(vec![40.0 + more, 25.0, 50.0, 70.0]));
        assert!(near(off, straight), "{off:?} {straight:?}");
        let centre = hkl(&asked(vec![0.0, 0.0, 25.0, 50.0, 70.0]));
        assert!(near(centre, hkl(&plain(vec![25.0, 50.0, 70.0]))));

        let said = |own: AskPlane| reciprocal_plane(&own, &[]).unwrap_err().to_string();
        assert!(said(asked(vec![25.0, 50.0, 70.0])).contains("place on the detector"));
        assert!(said(plain(vec![0.0, 0.0, 25.0, 50.0, 70.0])).contains("distance"));
        let none = AskPlane {
            distance: Some(0.0),
            ..asked(vec![0.0, 0.0, 25.0, 50.0, 70.0])
        };
        assert!(said(none).contains("above 0"));
    }

    #[test]
    fn settings_give_the_indices_of_a_turned_crystal() {
        // a* up the axis of ω, b* along x, c* along y: χ = 90° brings a* in the scattering vector.
        let ub = [[0.0, 0.25, 0.0], [0.0, 0.0, 0.25], [0.25, 0.0, 0.0]];
        // λ = 2: sin θ = q for q = 0.25, and 0.5 for the second order.
        let first = 0.25f64.asin().to_degrees();
        let asked = AskPlane {
            ub: Some(ub),
            wavelength: Some(2.0),
            all_levels: true,
            angles: vec![
                vec![first, 90.0, 0.0],
                vec![30.0, 0.0, 0.0],
                vec![30.0, 0.0, 90.0],
                // ω 10° on from the bisecting place turns q by it.
                vec![60.0, 40.0, 0.0, 0.0],
            ],
            ..AskPlane::default()
        };
        let own = reciprocal_plane(&asked, &[]).unwrap();
        let [a, b, c, d] = &own.settings[..] else {
            panic!("{:?}", own.settings)
        };
        assert!(near(a.hkl, [1.0, 0.0, 0.0]), "{:?}", a.hkl);
        assert!(near(b.hkl, [0.0, 2.0, 0.0]), "{:?}", b.hkl);
        assert!(near(c.hkl, [0.0, 0.0, 2.0]), "{:?}", c.hkl);
        let (sine, cosine) = 10f64.to_radians().sin_cos();
        assert!(near(d.hkl, [0.0, 2.0 * cosine, 2.0 * sine]), "{:?}", d.hkl);
        assert!((own.cell[0] - 4.0).abs() < 1.0e-9);
        assert!(own.remarks.is_empty());
    }

    #[test]
    fn refusals() {
        let plain = cubic("P m -3 m", [0, 0, 1], 1.0);
        let said = |asked: AskPlane| reciprocal_plane(&asked, &[]).unwrap_err().to_string();
        let none = AskPlane {
            axis: [0; 3],
            ..plain.clone()
        };
        assert!(said(none).contains("0 0 0"));
        let other = AskPlane {
            cell: Some([4.0, 5.0, 6.0, 90.0, 90.0, 90.0]),
            ..plain.clone()
        };
        assert!(said(other).contains("symmetry"));
        let ub = AskPlane {
            ub: Some([[0.4, 0.0, 0.0], [0.0, 0.4, 0.0], [0.0, 0.0, 0.4]]),
            ..plain.clone()
        };
        assert!(said(ub).contains("another cell, 2.500"));
        let angles = AskPlane {
            angles: vec![vec![10.0, 0.0, 0.0]],
            ..plain.clone()
        };
        assert!(said(angles).contains("wavelength"));
        let short = AskPlane {
            angles: vec![vec![10.0, 0.0]],
            wavelength: Some(1.0),
            ..plain.clone()
        };
        assert!(said(short).contains("setting 1"));
        let deep = AskPlane {
            d_min: Some(0.05),
            all_levels: true,
            ..plain
        };
        assert!(said(deep).contains("larger smallest d"));
    }
}
