//! Groups of atoms that move as one body.

use std::collections::{BTreeMap, BTreeSet};
use std::ops::{Add, Div, Mul, Neg, Sub};

use phasesmith_crystallography::{SpaceGroup, UnitCell};
use phasesmith_workflows::SiteCoordinateModel;
use serde::{Deserialize, Serialize};

use crate::engine::displacement::{self, COMPONENTS, INDICES};
use crate::engine::lattice::Lattice;
use crate::engine::model::{Params, Phase, cell_array};
use crate::engine::restraints::{Estimate, directions, value};
use crate::engine::terms::Parameter;
use crate::engine::{EngineError, unsupported, upstream};

const COORDINATE_TOLERANCE: f64 = 1.0e-4;
/// U_ij (Å²) of a CIF are taken to be rounded to this.
const TENSOR_ROUNDING: f64 = 1.0e-4;
/// Atoms closer than this (Å), or lines this far from an atom, define no direction.
const SHORT: f64 = 1.0e-6;
const SCREW: [&str; 9] = [
    "s11", "s12", "s13", "s21", "s22", "s23", "s31", "s32", "s33",
];

type Vector = [f64; 3];
type Matrix = [[f64; 3]; 3];
/// Free directions, each with the component that is its parameter.
type Basis<const N: usize> = Vec<(usize, [f64; N])>;

/// Where the atoms are in the axes of the body: Å and degrees.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Internal {
    Cartesian(Vec<[f64; 3]>),
    /// Distance from the origin, angle θ from z, and angle φ of the projection from x to y.
    Spherical(Vec<[f64; 3]>),
    ZMatrix(Vec<Link>),
}

/// One line of a Z-matrix. The first atom is the origin, the second lies on +z, the third in the
/// half-plane xz with x > 0. Atoms are numbered from 0 and refer to earlier ones.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Link {
    First,
    Second {
        distance: f64,
    },
    /// The angle is at atom `to`, 0 or 1, from the other of the two.
    Third {
        distance: f64,
        to: usize,
        angle: f64,
    },
    /// Distance to `to[0]`, angle to `to[1]` there, and the torsion about the bond between these
    /// two from `to[2]`, positive clockwise when looking from `to[1]` to `to[0]`.
    Further {
        distance: f64,
        angle: f64,
        torsion: f64,
        to: [usize; 3],
    },
}

/// Translation (Å²), libration (degrees²) and their correlation (Å degrees) about the centre of
/// the body, U = T + A L Aᵀ + A S + Sᵀ Aᵀ: Schomaker & Trueblood, Acta Cryst. B24 (1968) 63.
/// Axes: x along a, z along c*. T and L in the order 11, 22, 33, 23, 13, 12; S by rows, the first
/// index being that of the libration. No displacement depends on the trace of S; it is 0.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct Tls {
    pub t: [f64; 6],
    pub l: [f64; 6],
    pub s: [f64; 9],
    /// What atoms move beside the body, isotropic and added to its U (Å²), by label.
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub uiso: BTreeMap<String, f64>,
}

/// The atom at X in the axes of the body is at `centre` + X turned by Rz(φ) Ry(θ) Rz(χ), in axes
/// with x along a and z along c*. At θ = 0 or 180° only a sum of φ and χ has a meaning; one of
/// the two has to stay fixed there.
///
/// Its parameters are `<phase>/<name>/x|y|z|theta|phi|chi`, `<phase>/<name>/<atom>/<coordinate>`
/// and, as far as the symmetry of the centre leaves them free, `<phase>/<name>/t11…s32`,
/// with `<phase>/<name>/<atom>/uiso` for those of [`Tls::uiso`].
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Body {
    pub name: String,
    /// Name of the phase.
    pub phase: String,
    /// Labels, in the order of `internal`; `None` is a point that only helps to define others.
    pub atoms: Vec<Option<String>>,
    pub internal: Internal,
    pub centre: [f64; 3],
    /// θ, φ, χ (degrees).
    pub angles: [f64; 3],
    pub tls: Option<Tls>,
}

/// What a body makes of the parameters of its atoms.
#[derive(Clone, Debug, PartialEq)]
pub struct Placed {
    /// Coordinates, and with TLS displacements, by name, with derivatives by the parameters of
    /// the body and the cell.
    pub atoms: BTreeMap<String, Estimate>,
    /// Parameters of the body that take an atom off its special position, with that atom: they
    /// cannot be refined.
    pub held: BTreeMap<String, String>,
}

/// A number with its derivatives.
#[derive(Clone, Debug)]
struct Dual {
    value: f64,
    by: Vec<f64>,
}

impl Dual {
    fn join(self, a: f64, other: &Self, b: f64, value: f64) -> Self {
        let pairs = self.by.iter().zip(&other.by);
        Self {
            value,
            by: pairs.map(|(s, o)| a * s + b * o).collect(),
        }
    }

    fn map(self, value: f64, slope: f64) -> Self {
        Self {
            value,
            by: self.by.iter().map(|by| slope * by).collect(),
        }
    }

    fn times(self, factor: f64) -> Self {
        let value = factor * self.value;
        self.map(value, factor)
    }

    fn sqrt(self) -> Self {
        let root = self.value.sqrt();
        self.map(root, 0.5 / root)
    }

    /// Of an angle in degrees.
    fn sin_cos(self) -> (Self, Self) {
        let (sin, cos) = self.value.to_radians().sin_cos();
        let unit = 1f64.to_radians();
        (
            self.clone().map(sin, cos * unit),
            self.map(cos, -sin * unit),
        )
    }
}

impl Add for Dual {
    type Output = Self;
    fn add(self, other: Self) -> Self {
        let value = self.value + other.value;
        self.join(1.0, &other, 1.0, value)
    }
}

impl Sub for Dual {
    type Output = Self;
    fn sub(self, other: Self) -> Self {
        let value = self.value - other.value;
        self.join(1.0, &other, -1.0, value)
    }
}

impl Mul for Dual {
    type Output = Self;
    fn mul(self, other: Self) -> Self {
        let (a, b) = (self.value, other.value);
        self.join(b, &other, a, a * b)
    }
}

impl Div for Dual {
    type Output = Self;
    fn div(self, other: Self) -> Self {
        let (a, b) = (self.value, other.value);
        self.join(1.0 / b, &other, -a / (b * b), a / b)
    }
}

impl Neg for Dual {
    type Output = Self;
    fn neg(self) -> Self {
        self.times(-1.0)
    }
}

type Point = [Dual; 3];

fn sum(terms: impl Iterator<Item = Dual>) -> Dual {
    terms.reduce(Dual::add).expect("three terms or more")
}

fn zip(a: &Point, b: &Point, with: impl Fn(Dual, Dual) -> Dual) -> Point {
    std::array::from_fn(|i| with(a[i].clone(), b[i].clone()))
}

fn dot(a: &Point, b: &Point) -> Dual {
    sum((0..3).map(|i| a[i].clone() * b[i].clone()))
}

fn cross(a: &Point, b: &Point) -> Point {
    std::array::from_fn(|i| {
        let (j, k) = ((i + 1) % 3, (i + 2) % 3);
        a[j].clone() * b[k].clone() - a[k].clone() * b[j].clone()
    })
}

fn scaled(a: &Point, by: &Dual) -> Point {
    a.clone().map(|a| a * by.clone())
}

fn unit(a: &Point) -> Option<Point> {
    let length = dot(a, a).sqrt();
    (length.value > SHORT).then(|| a.clone().map(|a| a / length.clone()))
}

/// A line of internal coordinates with names in place of numbers.
struct Line {
    names: &'static [&'static str],
    values: Vec<f64>,
}

impl Internal {
    fn lines(&self) -> Vec<Line> {
        let line = |names, values: &[f64]| Line {
            names,
            values: values.to_vec(),
        };
        match self {
            Self::Cartesian(list) => list.iter().map(|v| line(&["x", "y", "z"], v)).collect(),
            Self::Spherical(list) => (list.iter())
                .map(|v| line(&["distance", "theta", "phi"], v))
                .collect(),
            Self::ZMatrix(links) => (links.iter())
                .map(|link| match *link {
                    Link::First => line(&[], &[]),
                    Link::Second { distance } => line(&["distance"], &[distance]),
                    Link::Third {
                        distance, angle, ..
                    } => line(&["distance", "angle"], &[distance, angle]),
                    Link::Further {
                        distance,
                        angle,
                        torsion,
                        ..
                    } => line(
                        &["distance", "angle", "torsion"],
                        &[distance, angle, torsion],
                    ),
                })
                .collect(),
        }
    }

    /// Whether every line refers to earlier atoms, all different.
    fn check(&self) -> Result<(), EngineError> {
        let Self::ZMatrix(links) = self else {
            return Ok(());
        };
        for (i, link) in links.iter().enumerate() {
            let fits = match (i, link) {
                (0, Link::First) | (1, Link::Second { .. }) => true,
                (2, Link::Third { to, .. }) => *to < 2,
                (3.., Link::Further { to: [a, b, c], .. }) => {
                    a.max(b).max(c) < &i && a != b && b != c && a != c
                }
                _ => false,
            };
            if !fits {
                return Err(unsupported(format!(
                    "line {i} of a Z-matrix refers to the wrong atoms"
                )));
            }
        }
        Ok(())
    }

    /// Places in the axes of the body; `lines` holds the coordinates and `zero` a constant 0.
    fn points(&self, lines: &[Vec<Dual>], zero: &Dual) -> Result<Vec<Point>, EngineError> {
        let mut points: Vec<Point> = Vec::with_capacity(lines.len());
        for (i, line) in lines.iter().enumerate() {
            let point = match self {
                Self::Cartesian(_) => std::array::from_fn(|k| line[k].clone()),
                Self::Spherical(_) => {
                    let (sin, cos) = line[1].clone().sin_cos();
                    let (sin_phi, cos_phi) = line[2].clone().sin_cos();
                    let across = line[0].clone() * sin;
                    [
                        across.clone() * cos_phi,
                        across * sin_phi,
                        line[0].clone() * cos,
                    ]
                }
                Self::ZMatrix(links) => match links[i] {
                    Link::First => [zero.clone(), zero.clone(), zero.clone()],
                    Link::Second { .. } => [zero.clone(), zero.clone(), line[0].clone()],
                    Link::Third { to, .. } => {
                        let (sin, cos) = line[1].clone().sin_cos();
                        let towards = if to == 0 { cos } else { -cos };
                        [
                            line[0].clone() * sin,
                            zero.clone(),
                            points[to][2].clone() + line[0].clone() * towards,
                        ]
                    }
                    Link::Further { to: [a, b, c], .. } => {
                        let along = unit(&zip(&points[a], &points[b], Dual::sub));
                        let across = along.as_ref().and_then(|along| {
                            let other = zip(&points[c], &points[b], Dual::sub);
                            let part = scaled(along, &dot(&other, along));
                            unit(&zip(&other, &part, Dual::sub))
                        });
                        let (Some(along), Some(across)) = (along, across) else {
                            return Err(unsupported(format!(
                                "line {i} of a Z-matrix: the atoms {a}, {b} and {c} lie on a line"
                            )));
                        };
                        let third = cross(&along, &across);
                        let (sin, cos) = line[1].clone().sin_cos();
                        let (sin_torsion, cos_torsion) = line[2].clone().sin_cos();
                        let direction: Point = std::array::from_fn(|k| {
                            across[k].clone() * sin.clone() * cos_torsion.clone()
                                + third[k].clone() * sin.clone() * sin_torsion.clone()
                                - along[k].clone() * cos.clone()
                        });
                        zip(&points[a], &scaled(&direction, &line[0]), Dual::add)
                    }
                },
            };
            points.push(point);
        }
        Ok(points)
    }

    /// Å, in the axes of the body.
    pub fn cartesian(&self) -> Result<Vec<[f64; 3]>, EngineError> {
        self.check()?;
        let constant = |value| Dual {
            value,
            by: Vec::new(),
        };
        let lines: Vec<Vec<Dual>> = (self.lines().into_iter())
            .map(|line| line.values.into_iter().map(constant).collect())
            .collect();
        let points = self.points(&lines, &constant(0.0))?;
        Ok(points.into_iter().map(|p| p.map(|v| v.value)).collect())
    }

    /// The same places as distances and angles.
    pub fn spherical(&self) -> Result<Self, EngineError> {
        let convert = |[x, y, z]: Vector| {
            let across = x.hypot(y);
            let theta = across.atan2(z).to_degrees();
            [across.hypot(z), theta, y.atan2(x).to_degrees()]
        };
        Ok(Self::Spherical(
            self.cartesian()?.into_iter().map(convert).collect(),
        ))
    }

    /// The same shape as a Z-matrix, whose first three atoms define the axes: they are those of
    /// `self` only if the first atom is the origin, the second on +z and the third at x > 0 in
    /// the xz plane.
    pub fn z_matrix(&self) -> Result<Self, EngineError> {
        let places = self.cartesian()?;
        let mut links = Vec::with_capacity(places.len());
        for (i, &own) in places.iter().enumerate() {
            links.push(match i {
                0 => Link::First,
                1 => Link::Second {
                    distance: size(minus(own, places[0])),
                },
                2 => Link::Third {
                    distance: size(minus(own, places[1])),
                    to: 1,
                    angle: between(minus(own, places[1]), minus(places[0], places[1])),
                },
                _ => further(&places[..i], own).ok_or_else(|| {
                    unsupported(format!(
                        "atom {i} cannot get a line of a Z-matrix: the atoms before it are on a \
                         line; put one that is not third"
                    ))
                })?,
            });
        }
        Ok(Self::ZMatrix(links))
    }
}

fn minus(a: Vector, b: Vector) -> Vector {
    std::array::from_fn(|i| a[i] - b[i])
}

fn inner(a: Vector, b: Vector) -> f64 {
    a.iter().zip(b).map(|(a, b)| a * b).sum()
}

fn outer(a: Vector, b: Vector) -> Vector {
    std::array::from_fn(|i| {
        let (j, k) = ((i + 1) % 3, (i + 2) % 3);
        a[j] * b[k] - a[k] * b[j]
    })
}

fn size(a: Vector) -> f64 {
    inner(a, a).sqrt()
}

/// Degrees; accurate near 0 and 180°.
fn between(a: Vector, b: Vector) -> f64 {
    size(outer(a, b)).atan2(inner(a, b)).to_degrees()
}

/// Of the triples of `places`, the one that defines the torsion best.
fn further(places: &[Vector], own: Vector) -> Option<Link> {
    let mut best = (1.0e-3, None);
    for (a, &first) in places.iter().enumerate() {
        for (b, &second) in places.iter().enumerate() {
            for (c, &third) in places.iter().enumerate() {
                let (axis, arm) = (minus(first, second), minus(third, second));
                let quality = size(outer(axis, arm)) / (size(axis) * size(arm));
                // Later atoms are nearer in most lists; an equal quality takes them.
                if a != b && b != c && a != c && quality >= best.0 {
                    best = (quality, Some([a, b, c]));
                }
            }
        }
    }
    let to = best.1?;
    let [first, second, third] = to.map(|k| places[k]);
    let axis = minus(first, second);
    let bond = minus(own, first);
    let arm = minus(third, second);
    let normal = outer(axis, arm);
    let sin = inner(bond, normal) * size(axis);
    let cos = inner(outer(axis, bond), normal);
    Some(Link::Further {
        distance: size(bond),
        angle: between(bond, axis.map(|v| -v)),
        torsion: sin.atan2(cos).to_degrees(),
        to,
    })
}

/// The part of the parameters of a body that its place in the crystal decides.
struct Centre {
    /// Free coordinates of the centre.
    coordinates: Basis<3>,
    t: Basis<6>,
    s: Basis<9>,
}

fn product(a: &Matrix, b: &Matrix) -> Matrix {
    std::array::from_fn(|i| std::array::from_fn(|j| (0..3).map(|k| a[i][k] * b[k][j]).sum()))
}

fn transposed(a: &Matrix) -> Matrix {
    std::array::from_fn(|i| std::array::from_fn(|j| a[j][i]))
}

/// Rotations of the site symmetry in the orthogonal axes: inverses are in the group as well, so
/// a mean over it does not depend on the direction of the transformation.
fn site_rotations(
    group: &SpaceGroup,
    cell: UnitCell,
    xyz: Vector,
) -> Result<Vec<Matrix>, EngineError> {
    let geometry = cell.geometry().map_err(upstream)?;
    let inverse = transposed(&geometry.reciprocal_basis);
    Ok((group.operations().iter())
        .filter(|own| {
            let off = minus(own.apply_fractional(xyz), xyz);
            off.iter()
                .all(|v| (v - v.round()).abs() <= COORDINATE_TOLERANCE)
        })
        .map(|own| {
            let rotation = own.rotation().map(|row| row.map(f64::from));
            product(&product(&geometry.direct_basis, &rotation), &inverse)
        })
        .collect())
}

fn determinant(m: &Matrix) -> f64 {
    inner(m[0], outer(m[1], m[2]))
}

/// The symmetric tensors, and the traceless correlations, that `rotations` leave alone.
fn invariant(rotations: &[Matrix]) -> (Basis<6>, Basis<9>) {
    let share = 1.0 / rotations.len() as f64;
    let mut symmetric = [[0.0; 6]; 6];
    let mut axial = [[0.0; 9]; 9];
    for q in rotations {
        for column in 0..6 {
            let mut one = [0.0; 6];
            one[column] = share;
            let turned = product(&product(q, &displacement::matrix(one)), &transposed(q));
            for (row, (i, j)) in INDICES.into_iter().enumerate() {
                symmetric[row][column] += turned[i][j];
            }
        }
        for column in 0..9 {
            let mut one = [[0.0; 3]; 3];
            one[column / 3][column % 3] = share * determinant(q);
            if column % 4 == 0 {
                for (i, row) in one.iter_mut().enumerate() {
                    row[i] -= share * determinant(q) / 3.0;
                }
            }
            let turned = product(&product(q, &one), &transposed(q));
            for (row, value) in turned.as_flattened().iter().enumerate() {
                axial[row][column] += value;
            }
        }
    }
    (
        directions(symmetric.as_flattened()),
        directions(axial.as_flattened()),
    )
}

fn same<const N: usize>(a: &[(usize, [f64; N])], b: &[(usize, [f64; N])]) -> bool {
    a.len() == b.len()
        && (a.iter().zip(b))
            .all(|(a, b)| a.0 == b.0 && a.1.iter().zip(b.1).all(|(a, b)| (a - b).abs() < 1.0e-9))
}

/// `values` have to be a combination of `basis` whose coefficients are its own components.
fn allowed<const N: usize>(basis: &[(usize, [f64; N])], values: &[f64; N], rounding: f64) -> bool {
    (0..N).all(|i| {
        let sum: f64 = basis.iter().map(|(k, d)| values[*k] * d[i]).sum();
        (sum - values[i]).abs() <= rounding
    })
}

/// `start`, where the components that are parameters take their values from `next` and the others
/// follow.
fn followed<const N: usize>(
    basis: &[(usize, [f64; N])],
    start: [f64; N],
    next: &mut impl FnMut() -> f64,
) -> [f64; N] {
    let mut all = start;
    for (own, direction) in basis {
        let value = next();
        let step = value - start[*own];
        for (component, d) in all.iter_mut().zip(direction) {
            *component += step * d;
        }
        all[*own] = value;
    }
    all
}

impl Body {
    /// A body in the axes given by three points of the present structure: `centre`, the atom
    /// `along` in the direction z from it, and the atom `beside` at x > 0 in the xz plane.
    pub fn from_atoms(
        name: &str,
        phase: &Phase,
        labels: &[&str],
        centre: [f64; 3],
        [along, beside]: [&str; 2],
    ) -> Result<Self, EngineError> {
        let basis = phase
            .structure
            .cell
            .geometry()
            .map_err(upstream)?
            .direct_basis;
        let place = |label: &str| {
            let site = (phase.structure.sites.iter())
                .find(|site| site.site_id == label)
                .ok_or_else(|| unsupported(format!("{} has no atom {label}", phase.name)))?;
            let off = minus(site.fractional_xyz, centre);
            Ok::<_, EngineError>(basis.map(|row| inner(row, off)))
        };
        let (z, x) = (place(along)?, place(beside)?);
        let y = outer(z, x);
        if size(y) <= SHORT * size(z).max(SHORT) {
            return Err(unsupported(format!(
                "{along} and {beside} are on a line with the centre of the body {name}"
            )));
        }
        let x = outer(y, z);
        let axes = [x, y, z].map(|axis| axis.map(|v| v / size(axis)));
        let list = (labels.iter())
            .map(|label| place(label).map(|p| axes.map(|axis| inner(axis, p))))
            .collect::<Result<_, _>>()?;
        let [x, y, z] = axes;
        let across = z[0].hypot(z[1]);
        let (phi, chi) = if across > 1.0e-9 {
            (z[1].atan2(z[0]), y[2].atan2(-x[2]))
        } else {
            (0.0, x[1].atan2(z[2] * x[0]))
        };
        Ok(Self {
            name: name.to_owned(),
            phase: phase.name.clone(),
            atoms: labels
                .iter()
                .map(|label| Some((*label).to_owned()))
                .collect(),
            internal: Internal::Cartesian(list),
            centre,
            angles: [across.atan2(z[2]), phi, chi].map(f64::to_degrees),
            tls: None,
        })
    }

    fn own<'a>(&self, phases: &'a [Phase]) -> Result<&'a Phase, EngineError> {
        let own = phases.iter().find(|phase| phase.name == self.phase);
        own.ok_or_else(|| self.refuse(&format!("no phase is named {}", self.phase)))
    }

    fn refuse(&self, text: &str) -> EngineError {
        unsupported(format!("rigid body {}: {text}", self.name))
    }

    fn check(&self, phase: &Phase) -> Result<(), EngineError> {
        self.internal.check()?;
        let sites = &phase.structure.sites;
        if !Phase::valid_name(&self.name)
            || (sites.iter()).any(|site| site.site_id.replace('/', "_") == self.name)
        {
            return Err(self.refuse("the name is not valid or that of an atom"));
        }
        if self.internal.lines().len() != self.atoms.len() {
            return Err(self.refuse("not as many places as atoms"));
        }
        let labels: Vec<_> = self.atoms.iter().flatten().collect();
        if labels.is_empty() || labels.iter().collect::<BTreeSet<_>>().len() != labels.len() {
            return Err(self.refuse("no atom, or one that comes twice"));
        }
        for label in labels {
            if !sites.iter().any(|site| site.site_id == *label) {
                return Err(self.refuse(&format!("{} has no atom {label}", phase.name)));
            }
        }
        let numbers = self
            .internal
            .lines()
            .into_iter()
            .flat_map(|line| line.values);
        if numbers
            .chain(self.centre)
            .chain(self.angles)
            .any(|v| !v.is_finite())
        {
            return Err(self.refuse("a coordinate is not a number"));
        }
        for (label, own) in self.tls.iter().flat_map(|tls| &tls.uiso) {
            if !self.atoms.iter().flatten().any(|atom| atom == label) {
                return Err(self.refuse(&format!("{label}, given a U of its own, is not in it")));
            }
            if !own.is_finite() {
                return Err(self.refuse(&format!("the U of {label} is not a number")));
            }
        }
        Ok(())
    }

    fn at_centre(&self, phase: &Phase) -> Result<Centre, EngineError> {
        let group = &phase.structure.space_group;
        let model =
            SiteCoordinateModel::new(group, self.centre, COORDINATE_TOLERANCE).map_err(upstream)?;
        let mut centre = Centre {
            coordinates: directions(model.basis()),
            t: Vec::new(),
            s: Vec::new(),
        };
        let Some(tls) = &self.tls else {
            return Ok(centre);
        };
        let cell = phase.structure.cell;
        let tensors =
            |cell| site_rotations(group, cell, self.centre).map(|rotations| invariant(&rotations));
        (centre.t, centre.s) = tensors(cell)?;
        let lattice = Lattice::new(group.clone(), cell)?;
        let values = lattice.values_from_cell(cell)?;
        for i in 0..values.len() {
            let mut moved = values.clone();
            moved[i] *= 1.01;
            let (t, s) = tensors(lattice.to_cell(&moved)?)?;
            if !same(&t, &centre.t) || !same(&s, &centre.s) {
                return Err(self.refuse(
                    "the axes its symmetry gives to TLS turn with the cell in this setting of \
                     the space group",
                ));
            }
        }
        let trace = tls.s[0] + tls.s[4] + tls.s[8];
        let fits = allowed(&centre.t, &tls.t, TENSOR_ROUNDING)
            && allowed(&centre.t, &tls.l, TENSOR_ROUNDING)
            && allowed(&centre.s, &tls.s, TENSOR_ROUNDING);
        if !fits {
            return Err(self.refuse(&format!(
                "the symmetry of its centre does not allow these TLS (the trace of S is {trace}, \
                 to be 0)"
            )));
        }
        Ok(centre)
    }

    fn prefix(&self, phase: &Phase) -> String {
        format!("{}/{}", phase.name, self.name)
    }

    /// What the internal coordinates of atom `i` are listed under.
    fn atom_prefix(&self, phase: &Phase, i: usize) -> String {
        let label = match &self.atoms[i] {
            Some(label) => label.replace('/', "_"),
            None => i.to_string(),
        };
        format!("{}/{label}", self.prefix(phase))
    }

    pub fn parameters(&self, phases: &[Phase]) -> Result<Vec<Parameter>, EngineError> {
        let phase = self.own(phases)?;
        self.check(phase)?;
        let centre = self.at_centre(phase)?;
        let prefix = self.prefix(phase);
        let one = |name: &str, value: f64| Parameter::new(&format!("{prefix}/{name}"), value);
        let mut list: Vec<Parameter> = (centre.coordinates.iter())
            .map(|(axis, _)| one(["x", "y", "z"][*axis], self.centre[*axis]))
            .collect();
        for (name, value) in ["theta", "phi", "chi"].iter().zip(self.angles) {
            list.push(one(name, value));
        }
        for (i, line) in self.internal.lines().iter().enumerate() {
            let prefix = self.atom_prefix(phase, i);
            for (name, value) in line.names.iter().zip(&line.values) {
                list.push(Parameter::new(&format!("{prefix}/{name}"), *value));
            }
        }
        if let Some(tls) = &self.tls {
            for (letter, values) in [("t", &tls.t), ("l", &tls.l)] {
                for (k, _) in &centre.t {
                    list.push(one(&COMPONENTS[*k].replace('u', letter), values[*k]));
                }
            }
            for (k, _) in &centre.s {
                list.push(one(SCREW[*k], tls.s[*k]));
            }
            for (label, own) in &tls.uiso {
                list.push(one(&format!("{}/uiso", label.replace('/', "_")), *own));
            }
        }
        Ok(list)
    }

    /// The same body with the values that `params` hold for [`Self::parameters`], and with what the
    /// symmetry of its centre makes from them.
    pub fn with_values(&self, phases: &[Phase], params: &Params) -> Result<Self, EngineError> {
        let centre = self.at_centre(self.own(phases)?)?;
        let values: Vec<f64> = (self.parameters(phases)?.iter())
            .map(|own| value(params, &own.name))
            .collect::<Result<_, _>>()?;
        let mut values = values.into_iter();
        let mut next = || values.next().expect("one for every parameter");
        let mut moved = self.clone();
        moved.centre = followed(&centre.coordinates, self.centre, &mut next);
        moved.angles = [next(), next(), next()];
        match &mut moved.internal {
            Internal::Cartesian(atoms) | Internal::Spherical(atoms) => {
                atoms.as_flattened_mut().fill_with(&mut next);
            }
            Internal::ZMatrix(links) => {
                for link in links {
                    match link {
                        Link::First => {}
                        Link::Second { distance } => *distance = next(),
                        Link::Third {
                            distance, angle, ..
                        } => (*distance, *angle) = (next(), next()),
                        Link::Further {
                            distance,
                            angle,
                            torsion,
                            ..
                        } => (*distance, *angle, *torsion) = (next(), next(), next()),
                    }
                }
            }
        }
        if let Some(tls) = &mut moved.tls {
            tls.t = followed(&centre.t, tls.t, &mut next);
            tls.l = followed(&centre.t, tls.l, &mut next);
            tls.s = followed(&centre.s, tls.s, &mut next);
            tls.uiso.values_mut().for_each(|own| *own = next());
        }
        Ok(moved)
    }

    /// The atoms at `params`, which hold those of [`Self::parameters`] and of the cell, tied ones
    /// with their present values.
    pub fn place(&self, phases: &[Phase], params: &Params) -> Result<Placed, EngineError> {
        let phase = self.own(phases)?;
        self.check(phase)?;
        let centre = self.at_centre(phase)?;
        let structure = &phase.structure;
        let lattice = Lattice::new(structure.space_group.clone(), structure.cell)?;
        let mut names: Vec<String> = (lattice.parameter_names().iter())
            .map(|name| name.trim_end_matches("_angstrom").trim_end_matches("_deg"))
            .map(|name| format!("{}/{name}", phase.name))
            .collect();
        let edges = names.len();
        names.extend(self.parameters(phases)?.into_iter().map(|p| p.name));
        let count = names.len();
        let mut values = Vec::with_capacity(count);
        for name in &names {
            values.push(value(params, name)?);
        }
        let constant = |value: f64| Dual {
            value,
            by: vec![0.0; count],
        };
        // In the order of `parameters`.
        let mut next = (edges..count).map(|k| {
            let mut own = constant(values[k]);
            own.by[k] = 1.0;
            own
        });
        let mut take = || next.next().expect("as many as there are names");

        let cell = lattice.to_cell(&values[..edges])?;
        let jacobian = lattice.cell_jacobian(&values[..edges])?;
        let edge = |i: usize| {
            let mut own = constant(cell_array(&cell)[i]);
            own.by[..edges].copy_from_slice(&jacobian[i * edges..(i + 1) * edges]);
            own
        };
        let inverse = inverse_basis(&std::array::from_fn(edge), &constant(0.0));

        let coordinates: Vec<_> = (centre.coordinates.iter())
            .map(|(axis, direction)| (take() - constant(self.centre[*axis]), direction))
            .collect();
        let origin: Point = std::array::from_fn(|i| {
            let start = constant(self.centre[i]);
            (coordinates.iter()).fold(start, |sum, (step, d)| sum + step.clone().times(d[i]))
        });
        let turn = rotation([take(), take(), take()]);
        let lines: Vec<Vec<Dual>> = (self.internal.lines().iter())
            .map(|line| line.names.iter().map(|_| take()).collect())
            .collect();
        let points = self.internal.points(&lines, &constant(0.0))?;
        let tls = self.tls.as_ref().map(|tls| {
            let mut full = |basis: &[(usize, [f64; 6])], unit: f64| {
                let own: Vec<_> = basis.iter().map(|_| take().times(unit)).collect();
                let tensor: [Dual; 6] = std::array::from_fn(|i| {
                    let parts = own.iter().zip(basis);
                    parts.fold(constant(0.0), |sum, (p, (_, d))| {
                        sum + p.clone().times(d[i])
                    })
                });
                symmetric(&tensor)
            };
            let degree = 1f64.to_radians();
            let t = full(&centre.t, 1.0);
            let l = full(&centre.t, degree * degree);
            let own: Vec<_> = centre.s.iter().map(|_| take().times(degree)).collect();
            let s: [Point; 3] = std::array::from_fn(|i| {
                std::array::from_fn(|j| {
                    let parts = own.iter().zip(&centre.s);
                    parts.fold(constant(0.0), |sum, (p, (_, d))| {
                        sum + p.clone().times(d[3 * i + j])
                    })
                })
            });
            let alone: BTreeMap<&str, Dual> = (tls.uiso.keys())
                .map(|label| (label.as_str(), take()))
                .collect();
            ([t, l, s], alone)
        });

        let mut found = Found {
            names: &names,
            placed: Placed {
                atoms: BTreeMap::new(),
                held: BTreeMap::new(),
            },
        };
        for (label, point) in self.atoms.iter().zip(&points) {
            let Some(label) = label else { continue };
            let site = (structure.sites.iter())
                .find(|site| site.site_id == *label)
                .expect("checked");
            let arm: Point = std::array::from_fn(|i| dot(&turn[i], point));
            let off: Point = std::array::from_fn(|i| dot(&inverse[i], &arm));
            let xyz = zip(&origin, &off, Dual::add);
            let model = SiteCoordinateModel::new(
                &structure.space_group,
                site.fractional_xyz,
                COORDINATE_TOLERANCE,
            )
            .map_err(upstream)?;
            let prefix = format!("{}/{}", phase.name, label.replace('/', "_"));
            let free = directions::<3>(model.basis());
            // An image of the atom a whole cell away will do. Where the free coordinate counts
            // half in another one, it has to be an even number of cells away.
            let near = (0..2).map(|cells| {
                let mut xyz = xyz.clone();
                if let Some((axis, _)) = free.first() {
                    xyz[*axis] = xyz[*axis].clone() - constant(f64::from(cells));
                }
                let rest: Vec<Dual> = (0..3)
                    .map(|i| {
                        let own = xyz[i].clone() - constant(site.fractional_xyz[i]);
                        free.iter().fold(own, |rest, (axis, d)| {
                            let step = xyz[*axis].clone() - constant(site.fractional_xyz[*axis]);
                            rest - step.times(d[i])
                        })
                    })
                    .collect();
                (xyz, rest)
            });
            let on_site = |rest: &[Dual]| {
                let off = rest.iter().map(|v| (v.value - v.value.round()).abs());
                off.fold(0.0, f64::max) <= COORDINATE_TOLERANCE
            };
            let Some((xyz, rest)) = near.into_iter().find(|(_, rest)| on_site(rest)) else {
                return Err(self.refuse(&format!(
                    "it puts {label} at {:.5} {:.5} {:.5}, off its special position",
                    xyz[0].value, xyz[1].value, xyz[2].value
                )));
            };
            found.hold(&rest, label);
            for (axis, _) in &free {
                found.add(format!("{prefix}/{}", ["x", "y", "z"][*axis]), &xyz[*axis]);
            }
            let Some(([t, l, s], alone)) = &tls else {
                continue;
            };
            let mut u = moved(t, l, s, &arm);
            if let Some(own) = alone.get(label.as_str()) {
                for (i, row) in u.iter_mut().enumerate() {
                    row[i] = row[i].clone() + own.clone();
                }
            }
            if site.anisotropic_displacement.is_none() {
                let mean = sum((0..3).map(|i| u[i][i].clone())).times(1.0 / 3.0);
                found.add(format!("{prefix}/uiso"), &mean);
                continue;
            }
            let lengths = inverse.each_ref().map(|row| dot(row, row).sqrt());
            let tensor = INDICES.map(|(i, j)| {
                let turned: Point = std::array::from_fn(|k| dot(&u[k], &inverse[j]));
                dot(&inverse[i], &turned) / (lengths[i].clone() * lengths[j].clone())
            });
            let projector = displacement::projector(
                &structure.space_group,
                site.fractional_xyz,
                cell,
                COORDINATE_TOLERANCE,
            )?;
            let free = directions::<6>(projector.as_flattened());
            let rest: Vec<Dual> = (0..6)
                .map(|i| {
                    (free.iter()).fold(tensor[i].clone(), |rest, (k, d)| {
                        rest - tensor[*k].clone().times(d[i])
                    })
                })
                .collect();
            if rest.iter().any(|v| v.value.abs() > TENSOR_ROUNDING) {
                return Err(self.refuse(&format!(
                    "its TLS give {label} a displacement the symmetry of the site does not allow"
                )));
            }
            found.hold(&rest, label);
            for (k, _) in &free {
                found.add(format!("{prefix}/{}", COMPONENTS[*k]), &tensor[*k]);
            }
        }
        Ok(found.placed)
    }
}

struct Found<'a> {
    names: &'a [String],
    placed: Placed,
}

impl Found<'_> {
    fn add(&mut self, name: String, own: &Dual) {
        let by = (self.names.iter().zip(&own.by))
            .filter(|(_, slope)| **slope != 0.0)
            .map(|(name, slope)| (name.clone(), *slope))
            .collect();
        let estimate = Estimate {
            value: own.value,
            by,
        };
        self.placed.atoms.insert(name, estimate);
    }

    /// `rest` has to stay 0: notes what changes it.
    fn hold(&mut self, rest: &[Dual], label: &str) {
        for (k, name) in self.names.iter().enumerate() {
            if rest.iter().any(|own| own.by[k].abs() > 1.0e-9) {
                let held = &mut self.placed.held;
                held.entry(name.clone()).or_insert_with(|| label.to_owned());
            }
        }
    }
}

/// From orthogonal axes, x along a and z along c*, to fractions of the cell. Its rows are the
/// reciprocal axes.
fn inverse_basis(cell: &[Dual; 6], zero: &Dual) -> [Point; 3] {
    let [a, b, c, alpha, beta, gamma] = cell;
    let cos = |angle: &Dual| angle.clone().sin_cos().1;
    let (sin_gamma, cos_gamma) = gamma.clone().sin_cos();
    // c as x, y, z.
    let x = cos(beta);
    let y = (cos(alpha) - x.clone() * cos_gamma.clone()) / sin_gamma.clone();
    let one = Dual {
        value: 1.0,
        ..zero.clone()
    };
    let z = (one.clone() - x.clone() * x.clone() - y.clone() * y.clone()).sqrt();
    let last = one.clone() / (c.clone() * z.clone());
    let middle = one.clone() / (b.clone() * sin_gamma.clone());
    [
        [
            one / a.clone(),
            -(cos_gamma.clone() / (a.clone() * sin_gamma.clone())),
            (y.clone() * cos_gamma / sin_gamma.clone() - x) / (a.clone() * z.clone()),
        ],
        [zero.clone(), middle, -(y / (b.clone() * sin_gamma * z))],
        [zero.clone(), zero.clone(), last],
    ]
}

/// Rz(φ) Ry(θ) Rz(χ)
fn rotation([theta, phi, chi]: [Dual; 3]) -> [Point; 3] {
    let (st, ct) = theta.sin_cos();
    let (sp, cp) = phi.sin_cos();
    let (sc, cc) = chi.sin_cos();
    let row = |along: Dual, across: Dual, last: Dual| {
        [
            along.clone() * cc.clone() + across.clone() * sc.clone(),
            across * cc.clone() - along * sc.clone(),
            last,
        ]
    };
    let zero = st.clone().times(0.0);
    [
        row(
            ct.clone() * cp.clone(),
            -sp.clone(),
            st.clone() * cp.clone(),
        ),
        row(ct.clone() * sp.clone(), cp, st.clone() * sp),
        row(-st, zero, ct),
    ]
}

fn symmetric(tensor: &[Dual; 6]) -> [Point; 3] {
    let [a, b, c, f, e, d] = tensor.clone();
    [[a, d.clone(), e.clone()], [d, b, f.clone()], [e, f, c]]
}

/// T + A L Aᵀ + A S + Sᵀ Aᵀ, where A λ = λ × r.
fn moved(t: &[Point; 3], l: &[Point; 3], s: &[Point; 3], r: &Point) -> [Point; 3] {
    let zero = r[0].clone().times(0.0);
    let [x, y, z] = r.clone();
    let a = [
        [zero.clone(), z.clone(), -y.clone()],
        [-z, zero.clone(), x.clone()],
        [y, -x, zero],
    ];
    let columns: [Point; 3] = std::array::from_fn(|j| std::array::from_fn(|k| s[k][j].clone()));
    std::array::from_fn(|i| {
        let turned: Point = std::array::from_fn(|k| dot(&a[i], &l[k]));
        std::array::from_fn(|j| {
            t[i][j].clone()
                + dot(&turned, &a[j])
                + dot(&a[i], &columns[j])
                + dot(&a[j], &columns[i])
        })
    })
}

#[cfg(test)]
mod tests {
    use phasesmith_io::space_group_settings_for_cell;

    use super::*;
    use crate::engine::model::unit_cell;
    use crate::engine::{Param, State};

    fn phase(cell: [f64; 6], group: &str, sites: &[(&str, Vector)], tensors: bool) -> Phase {
        let names = ["length_a", "length_b", "length_c"];
        let angles = ["angle_alpha", "angle_beta", "angle_gamma"];
        let mut cif = "data_p\n".to_owned();
        for (name, value) in names.iter().chain(&angles).zip(cell) {
            cif += &format!("_cell_{name} {value}\n");
        }
        cif += &format!("_symmetry_space_group_name_H-M '{group}'\nloop_\n");
        for name in ["label", "type_symbol", "fract_x", "fract_y", "fract_z"] {
            cif += &format!("_atom_site_{name}\n");
        }
        cif += "_atom_site_U_iso_or_equiv\n";
        for (label, [x, y, z]) in sites {
            let element = label.trim_end_matches(char::is_numeric);
            cif += &format!("{label} {element} {x:.17} {y:.17} {z:.17} 0.01\n");
        }
        let mut phase = Phase::from_cif_text("p", cif.into()).unwrap();
        phase.set_anisotropic(|_| tensors).unwrap();
        phase
    }

    fn params(phase: &Phase, body: &Body) -> Params {
        let structure = &phase.structure;
        let lattice = Lattice::new(structure.space_group.clone(), structure.cell).unwrap();
        let values = lattice.values_from_cell(structure.cell).unwrap();
        let names = lattice.parameter_names().iter().map(|name| {
            let name = name.trim_end_matches("_angstrom").trim_end_matches("_deg");
            format!("p/{name}")
        });
        let own = body.parameters(std::slice::from_ref(phase)).unwrap();
        (names.zip(values))
            .chain(own.into_iter().map(|p| (p.name, p.default)))
            .map(|(name, value)| {
                let state = State::Fixed;
                (name, Param { value, state })
            })
            .collect()
    }

    fn place(phase: &Phase, body: &Body, params: &Params) -> Result<Placed, EngineError> {
        body.place(std::slice::from_ref(phase), params)
    }

    const LABELS: [&str; 6] = ["C1", "C2", "O1", "N1", "C3", "O2"];

    /// A bent molecule in a triclinic cell; its second atom is over the edge of the cell.
    fn molecule(tensors: bool) -> Phase {
        let places = [
            [0.10, 0.90, 0.31],
            [0.27, 1.02, 0.36],
            [0.38, 0.93, 0.52],
            [0.31, 1.21, 0.22],
            [0.05, 0.71, 0.44],
            [0.44, 1.30, 0.29],
        ];
        let sites: Vec<_> = LABELS.into_iter().zip(places).collect();
        phase([7.1, 8.3, 9.2, 83.0, 97.0, 108.0], "P 1", &sites, tensors)
    }

    fn body(phase: &Phase) -> Body {
        let centre = phase.structure.sites[0].fractional_xyz;
        Body::from_atoms("m", phase, &LABELS, centre, ["C2", "O1"]).unwrap()
    }

    fn forms(body: &Body) -> [Body; 3] {
        let list = [
            body.internal.clone(),
            body.internal.spherical().unwrap(),
            body.internal.z_matrix().unwrap(),
        ];
        list.map(|internal| Body {
            internal,
            ..body.clone()
        })
    }

    #[test]
    fn three_forms_give_back_the_atoms() {
        let phase = molecule(false);
        let basis = phase.structure.cell.geometry().unwrap().direct_basis;
        let start = body(&phase);
        // Internal coordinates off those of the CIF as well, against each other.
        let places = start.internal.cartesian().unwrap();
        for form in forms(&start) {
            for (own, place) in form.internal.cartesian().unwrap().iter().zip(&places) {
                assert!(size(minus(*own, *place)) < 1.0e-10);
            }
            let placed = place(&phase, &form, &params(&phase, &form)).unwrap();
            assert!(placed.held.is_empty());
            for site in &phase.structure.sites {
                let at = ["x", "y", "z"]
                    .map(|axis| placed.atoms[&format!("p/{}/{axis}", site.site_id)].value);
                let off = minus(at, site.fractional_xyz);
                assert!(size(basis.map(|row| inner(row, off))) < 1.0e-10);
            }
        }
    }

    #[test]
    fn the_poles_of_the_orientation_are_reached() {
        let sites = [
            ("C1", [0.1; 3]),
            ("O1", [0.1, 0.1, 0.3]),
            ("N1", [0.3, 0.2, 0.2]),
        ];
        let phase = phase([5.0, 6.0, 7.0, 90.0, 90.0, 90.0], "P 1", &sites, false);
        for (centre, along) in [("C1", "O1"), ("O1", "C1")] {
            let at = |label: &str| sites.iter().find(|s| s.0 == label).unwrap().1;
            let labels = ["C1", "O1", "N1"];
            let body = Body::from_atoms("m", &phase, &labels, at(centre), [along, "N1"]).unwrap();
            let placed = place(&phase, &body, &params(&phase, &body)).unwrap();
            for (label, xyz) in &sites {
                for (axis, expected) in ["x", "y", "z"].iter().zip(xyz) {
                    let own = placed.atoms[&format!("p/{label}/{axis}")].value;
                    assert!((own - expected).abs() < 1.0e-12, "{label} {axis} {own}");
                }
            }
        }
    }

    #[test]
    fn a_torsion_turns_clockwise_seen_along_the_bond() {
        let to = [1, 0, 2];
        let links = vec![
            Link::First,
            Link::Second { distance: 1.0 },
            Link::Third {
                distance: 1.0,
                to: 0,
                angle: 90.0,
            },
            Link::Further {
                distance: 2.0,
                angle: 90.0,
                torsion: 90.0,
                to,
            },
        ];
        // From atom 0 to 1 is up; from x, clockwise seen from below is towards y.
        let own = Internal::ZMatrix(links).cartesian().unwrap()[3];
        assert!(size(minus(own, [0.0, 2.0, 1.0])) < 1.0e-12, "{own:?}");
    }

    fn check_derivatives(phase: &Phase, body: &Body) {
        let start = params(phase, body);
        let placed = place(phase, body, &start).unwrap();
        for name in start.keys().filter(|name| !placed.held.contains_key(*name)) {
            let at = |by: f64| {
                let mut moved = start.clone();
                moved.get_mut(name).unwrap().value += by;
                place(phase, body, &moved).unwrap().atoms
            };
            let h = 1.0e-2;
            let [a, b, c, d] = [-2.0, -1.0, 1.0, 2.0].map(|k| at(k * h));
            // One more order from half the step.
            let [e, f] = [-0.5, 0.5].map(|k| at(k * h));
            for (atom, estimate) in &placed.atoms {
                let v = |set: &BTreeMap<String, Estimate>| set[atom].value;
                let wide = (v(&a) - 8.0 * v(&b) + 8.0 * v(&c) - v(&d)) / (12.0 * h);
                let near = (v(&b) - 8.0 * v(&e) + 8.0 * v(&f) - v(&c)) / (6.0 * h);
                let expected = near + (near - wide) / 15.0;
                let own = estimate.by.get(name).copied().unwrap_or(0.0);
                assert!(
                    (own - expected).abs() <= 1.0e-6 * expected.abs() + 1.0e-11,
                    "{atom} by {name}: {own} and {expected}"
                );
            }
        }
    }

    const TLS: Tls = Tls {
        t: [0.020, 0.030, 0.025, 0.004, -0.003, 0.002],
        l: [9.0, 14.0, 6.0, 1.5, -2.0, 0.7],
        s: [0.05, 0.03, -0.02, 0.04, -0.08, 0.06, -0.01, 0.02, 0.03],
        uiso: BTreeMap::new(),
    };

    #[test]
    fn derivatives_are_those_of_differences() {
        for tensors in [false, true] {
            let phase = molecule(tensors);
            let start = Body {
                tls: Some(TLS),
                ..body(&phase)
            };
            for form in forms(&start) {
                check_derivatives(&phase, &form);
            }
        }
    }

    #[test]
    fn an_atom_moves_by_its_own_beside_the_body() {
        for tensors in [false, true] {
            let phase = molecule(tensors);
            let of = |uiso| Body {
                tls: Some(Tls { uiso, ..TLS }),
                ..body(&phase)
            };
            let bare = of(BTreeMap::new());
            let label = bare.atoms.iter().flatten().last().unwrap().clone();
            let own = of(BTreeMap::from([(label.clone(), 0.012)]));
            let at = |body| place(&phase, body, &params(&phase, body)).unwrap().atoms;
            let (before, after) = (at(&bare), at(&own));
            // An isotropic U in the reciprocal axes: U_ij = U cos of the angle between i and j.
            let axes = phase.structure.cell.geometry().unwrap().reciprocal_basis;
            for (name, estimate) in &after {
                let step = estimate.value - before[name].value;
                let component = name.strip_prefix(&format!("p/{label}/")).unwrap_or("");
                let expected = match COMPONENTS.iter().position(|own| *own == component) {
                    _ if component == "uiso" => 0.012,
                    Some(k) => {
                        let (i, j) = INDICES[k];
                        let [a, b] = [i, j].map(|i| axes.map(|row| row[i]));
                        0.012 * inner(a, b) / (size(a) * size(b))
                    }
                    None => 0.0,
                };
                assert!((step - expected).abs() < 1.0e-14, "{name}: {step}");
            }
            check_derivatives(&phase, &own);
            let phases = std::slice::from_ref(&phase);
            let mut moved = params(&phase, &own);
            let name = format!("p/{}/{label}/uiso", own.name);
            moved.get_mut(&name).unwrap().value = 0.02;
            let there = own.with_values(phases, &moved).unwrap();
            assert_eq!(there.tls.unwrap().uiso[&label], 0.02);
            let foreign = of(BTreeMap::from([("Zz9".to_owned(), 0.01)]));
            assert!(foreign.parameters(phases).is_err());
        }
    }

    #[test]
    fn tls_is_the_mean_of_small_motions() {
        let phase = molecule(true);
        // Any set of motions with a zero mean; S about the centre is made traceless.
        let motions: [(Vector, Vector); 4] = [
            ([0.02, -0.01, 0.03], [0.1, 0.05, -0.08]),
            ([-0.03, 0.02, 0.01], [0.02, -0.11, 0.06]),
            ([0.015, 0.025, -0.02], [-0.07, 0.04, 0.09]),
            ([-0.005, -0.035, -0.02], [-0.05, 0.02, -0.07]),
        ];
        let mean = |a: fn(&(Vector, Vector)) -> Vector, b: fn(&(Vector, Vector)) -> Vector| {
            let mut sum = [[0.0; 3]; 3];
            for motion in &motions {
                for (row, a) in sum.iter_mut().zip(a(motion)) {
                    for (sum, b) in row.iter_mut().zip(b(motion)) {
                        *sum += a * b / motions.len() as f64;
                    }
                }
            }
            sum
        };
        let degree = 1f64.to_degrees();
        let [t, l, mut s] = [
            mean(|m| m.1, |m| m.1),
            mean(|m| m.0, |m| m.0),
            mean(|m| m.0, |m| m.1),
        ];
        let third = (s[0][0] + s[1][1] + s[2][2]) / 3.0;
        for (i, row) in s.iter_mut().enumerate() {
            row[i] -= third;
        }
        let tls = Tls {
            t: INDICES.map(|(i, j)| t[i][j]),
            l: INDICES.map(|(i, j)| l[i][j] * degree * degree),
            s: std::array::from_fn(|k| s[k / 3][k % 3] * degree),
            ..Tls::default()
        };
        let body = Body {
            tls: Some(tls),
            ..body(&phase)
        };
        let placed = place(&phase, &body, &params(&phase, &body)).unwrap().atoms;
        let geometry = phase.structure.cell.geometry().unwrap();
        for site in &phase.structure.sites {
            let off = minus(site.fractional_xyz, body.centre);
            let arm = geometry.direct_basis.map(|row| inner(row, off));
            for (name, (i, j)) in COMPONENTS.iter().zip(INDICES) {
                let mut sum = 0.0;
                for (turn, shift) in motions {
                    let step = outer(turn, arm);
                    let step: Vector = std::array::from_fn(|k| step[k] + shift[k]);
                    // Along the reciprocal axes, whose lengths U leaves out.
                    let along = |i: usize| {
                        let axis = geometry.reciprocal_basis.map(|row| row[i]);
                        inner(axis, step) / size(axis)
                    };
                    sum += along(i) * along(j) / motions.len() as f64;
                }
                let own = placed[&format!("p/{}/{name}", site.site_id)].value;
                assert!(
                    (own - sum).abs() < 1.0e-12,
                    "{} {name}: {own} {sum}",
                    site.site_id
                );
            }
        }
    }

    /// CO3 of calcite: C on 32, O on a twofold axis.
    fn carbonate(tls: Option<Tls>, theta: f64) -> (Phase, Body) {
        let x = 0.2573;
        let phase = phase(
            [4.99, 4.99, 17.06, 90.0, 90.0, 120.0],
            "R -3 c",
            &[
                ("Ca1", [0.0; 3]),
                ("C1", [0.0, 0.0, 0.25]),
                ("O1", [x, 0.0, 0.25]),
            ],
            true,
        );
        let body = Body {
            name: "co3".into(),
            phase: "p".into(),
            atoms: vec![Some("C1".into()), Some("O1".into())],
            internal: Internal::Spherical(vec![[0.0; 3], [x * 4.99, theta, 0.0]]),
            centre: [0.0, 0.0, 0.25],
            angles: [0.0; 3],
            tls,
        };
        (phase, body)
    }

    #[test]
    fn a_body_on_a_special_position_keeps_its_symmetry() {
        let tls = Tls {
            t: [0.01, 0.01, 0.02, 0.0, 0.0, 0.0],
            l: [20.0, 20.0, 50.0, 0.0, 0.0, 0.0],
            s: [0.1, 0.0, 0.0, 0.0, 0.1, 0.0, 0.0, 0.0, -0.2],
            ..Tls::default()
        };
        let (phase, body) = carbonate(Some(tls.clone()), 90.0);
        let names: Vec<_> = (body
            .parameters(std::slice::from_ref(&phase))
            .unwrap()
            .into_iter())
        .map(|p| p.name.replace("p/co3/", ""))
        .collect();
        let expected = [
            "theta",
            "phi",
            "chi",
            "C1/distance",
            "C1/theta",
            "C1/phi",
            "O1/distance",
            "O1/theta",
            "O1/phi",
            "t11",
            "t33",
            "l11",
            "l33",
            "s11",
        ];
        assert_eq!(names, expected);
        let placed = place(&phase, &body, &params(&phase, &body)).unwrap();
        let held: Vec<_> = placed
            .held
            .keys()
            .map(|n| n.replace("p/co3/", ""))
            .collect();
        let off = ["C1/distance", "O1/phi", "O1/theta", "chi", "phi", "theta"];
        assert_eq!(held, off);
        let x = &placed.atoms["p/O1/x"];
        assert!((x.value - 0.2573).abs() < 1.0e-12);
        assert!((x.by["p/co3/O1/distance"] - 1.0 / 4.99).abs() < 1.0e-12);
        // Along c, libration about the axis in the plane across the bond moves O.
        let u33 = 0.02 + 20.0 * (0.2573f64 * 4.99).to_radians().powi(2);
        assert!((placed.atoms["p/O1/u33"].value - u33).abs() < 1.0e-12);
        check_derivatives(&phase, &body);

        let phases = std::slice::from_ref(&phase);
        let mut moved = params(&phase, &body);
        assert_eq!(body.with_values(phases, &moved).unwrap(), body);
        for (name, value) in [("t11", 0.03), ("s11", 0.2), ("O1/distance", 1.3)] {
            moved.get_mut(&format!("p/co3/{name}")).unwrap().value = value;
        }
        let there = body.with_values(phases, &moved).unwrap();
        let tls = there.tls.clone().unwrap();
        let near = |own: &[f64], wanted: &[f64]| {
            let off = own.iter().zip(wanted).map(|(a, b)| (a - b).abs());
            assert!(off.fold(0.0, f64::max) < 1.0e-12, "{own:?}");
        };
        near(&tls.t, &[0.03, 0.03, 0.02, 0.0, 0.0, 0.0]);
        near(&tls.s, &[0.2, 0.0, 0.0, 0.0, 0.2, 0.0, 0.0, 0.0, -0.4]);
        assert_eq!(there.internal.lines()[1].values[0], 1.3);
        for own in there.parameters(phases).unwrap() {
            assert_eq!(own.default, moved[&own.name].value, "{}", own.name);
        }

        let (phase, body) = carbonate(None, 80.0);
        let error = place(&phase, &body, &params(&phase, &body)).unwrap_err();
        assert!(
            error.to_string().contains("off its special position"),
            "{error}"
        );
        for tls in [
            Tls {
                l: [20.0, 10.0, 50.0, 0.0, 0.0, 0.0],
                ..tls.clone()
            },
            Tls {
                s: [0.1, 0.0, 0.0, 0.0, 0.1, 0.0, 0.0, 0.0, 0.1],
                ..tls
            },
        ] {
            let (phase, body) = carbonate(Some(tls), 90.0);
            assert!(body.parameters(&[phase]).is_err());
        }
    }

    #[test]
    fn an_atom_whose_free_coordinate_counts_half_is_found_in_any_cell() {
        let site = [0.4, 0.2, 0.3];
        let sites = [("O1", site)];
        let phase = phase(
            [5.0, 5.0, 7.0, 90.0, 90.0, 120.0],
            "P -3 m 1",
            &sites,
            false,
        );
        let basis = phase.structure.cell.geometry().unwrap().direct_basis;
        for cells in [[0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [1.0, -2.0, 1.0]] {
            let image: Vector = std::array::from_fn(|i| site[i] + cells[i]);
            let body = Body {
                name: "m".into(),
                phase: "p".into(),
                atoms: vec![Some("O1".into())],
                internal: Internal::Cartesian(vec![basis.map(|row| inner(row, image))]),
                centre: [0.0; 3],
                angles: [0.0; 3],
                tls: None,
            };
            let placed = place(&phase, &body, &params(&phase, &body)).unwrap();
            let x = placed.atoms["p/O1/x"].value;
            // The model makes y from x.
            let y = site[1] + (x - site[0]) / 2.0;
            assert!((x - image[0]).abs() < 1.0e-9 || (x - image[0] + 1.0).abs() < 1.0e-9);
            assert!((y - image[1] - (y - image[1]).round()).abs() < 1.0e-9);
        }
    }

    /// Characters of the representations count the invariants without a basis.
    #[test]
    fn free_components_are_as_many_as_the_characters_give() {
        let mut settings = 0;
        for cell in [
            [7.0, 7.0, 7.0, 90.0, 90.0, 90.0],
            [7.0, 7.0, 9.0, 90.0, 90.0, 120.0],
        ] {
            for info in space_group_settings_for_cell(unit_cell(cell)).unwrap() {
                settings += 1;
                for centre in [
                    [0.0; 3],
                    [0.5, 0.0, 0.0],
                    [0.25, 0.25, 0.25],
                    [0.0, 0.25, 0.125],
                    [1.0 / 3.0, 2.0 / 3.0, 0.25],
                    [0.137, 0.0, 0.0],
                    [0.11, 0.23, 0.37],
                ] {
                    let turns = site_rotations(&info.space_group, unit_cell(cell), centre).unwrap();
                    let mut counts = [0.0; 2];
                    for turn in &turns {
                        let trace = |m: &Matrix| m[0][0] + m[1][1] + m[2][2];
                        let own = trace(turn);
                        counts[0] += (own * own + trace(&product(turn, turn))) / 2.0;
                        counts[1] += determinant(turn) * (own * own - 1.0);
                    }
                    let counts = counts.map(|sum| sum / turns.len() as f64);
                    let (t, s) = invariant(&turns);
                    assert!(
                        (counts[0] - t.len() as f64).abs() < 1.0e-9,
                        "{}",
                        info.hall_symbol
                    );
                    assert!(
                        (counts[1] - s.len() as f64).abs() < 1.0e-9,
                        "{}",
                        info.hall_symbol
                    );
                }
            }
        }
        assert!(settings >= 527, "{settings}");
    }

    #[test]
    fn bodies_that_make_no_sense_are_refused() {
        let phase = molecule(false);
        let good = body(&phase);
        let phases = std::slice::from_ref(&phase);
        assert!(good.parameters(phases).is_ok());
        let link = |to| Link::Further {
            distance: 1.0,
            angle: 100.0,
            torsion: 20.0,
            to,
        };
        let matrix = |last| {
            let third = Link::Third {
                distance: 1.0,
                to: 1,
                angle: 180.0,
            };
            Body {
                atoms: vec![Some("C1".into()), None, None, None],
                internal: Internal::ZMatrix(vec![
                    Link::First,
                    Link::Second { distance: 1.0 },
                    third,
                    last,
                ]),
                ..good.clone()
            }
        };
        for (bad, reason) in [
            (matrix(link([3, 1, 0])), "wrong atoms"),
            (matrix(link([1, 1, 0])), "wrong atoms"),
            (matrix(Link::First), "wrong atoms"),
            (
                Body {
                    name: "C1".into(),
                    ..good.clone()
                },
                "name",
            ),
            (
                Body {
                    atoms: vec![None; 6],
                    ..good.clone()
                },
                "no atom",
            ),
            (
                Body {
                    atoms: vec![Some("C1".into()); 6],
                    ..good.clone()
                },
                "twice",
            ),
            (
                Body {
                    atoms: vec![Some("C1".into())],
                    ..good.clone()
                },
                "as many",
            ),
            (
                Body {
                    centre: [f64::NAN, 0.0, 0.0],
                    ..good.clone()
                },
                "not a number",
            ),
        ] {
            let error = bad.parameters(phases).unwrap_err().to_string();
            assert!(error.contains(reason), "{error}");
        }
        // Three atoms on a line define no torsion.
        let line = matrix(link([2, 1, 0]));
        let error = place(&phase, &line, &params(&phase, &line)).unwrap_err();
        assert!(error.to_string().contains("on a line"), "{error}");
    }
}
