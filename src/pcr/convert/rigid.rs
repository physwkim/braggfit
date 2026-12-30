//! Rigid bodies, `Jbt` 4: the manual, "Rigid body refinement", and the notes of 2004 on `DEG`
//! and `KIND`. A satellite, which starts at an atom of another body, becomes part of that body.

use std::f64::consts::PI;
use std::fmt::Write;

use crate::engine::cell_axes;
use phasesmith_crystallography::SpaceGroup;
use phasesmith_workflows::SiteCoordinateModel;

use super::links::{Links, Unit};
use super::{
    COMPONENTS, DISPLACEMENT, INDICES, Log, TOLERANCE, directions, is_active, plain_name,
    refine_site,
};
use crate::pcr::model::{BodyHead, Internal, Param, Phase};
use crate::pcr::read::body_of;

pub type Vector = [f64; 3];
pub type Matrix = [Vector; 3];
/// Free directions, each with the component that is its parameter.
type Basis<const N: usize> = Vec<(usize, [f64; N])>;

/// Rows of S: the first index is that of the libration.
const SCREW: [&str; 9] = [
    "s11", "s12", "s13", "s21", "s22", "s23", "s31", "s32", "s33",
];
/// Where the point on the z axis of a body is, beyond all its atoms.
const FAR: f64 = 1000.0;
/// Å; coordinates have five decimals.
const ROUNDING: f64 = 1.0e-5;
/// The least sine of the angle off an axis with which an atom counts a torsion about it.
const ON_A_LINE: f64 = 0.05;

/// Where the bodies put an atom.
#[derive(Clone, Copy)]
pub struct Place {
    pub xyz: Vector,
    /// U of the CIF in the order 11, 22, 33, 23, 13, 12, of a body with TLS.
    pub tensor: Option<[f64; 6]>,
}

#[derive(Default)]
pub struct Bodies {
    /// Of each atom of the phase, none for a free one.
    pub places: Vec<Option<Place>>,
    pub toml: Vec<String>,
}

struct Group<'a> {
    name: &'a str,
    head: &'a BodyHead,
    members: Vec<usize>,
}

impl Group<'_> {
    fn option(&self) -> f64 {
        self.head.placement.option.item.value.get().abs()
    }

    fn line(&self) -> usize {
        self.head.placement.option.line
    }

    /// Degrees in the unit of its angles.
    fn degree(&self) -> f64 {
        if self.head.degrees { 1.0 } else { 180.0 / PI }
    }

    /// In degrees. Radians with five decimals miss a right angle, and an atom that stands beside
    /// its mirror plane by that much cannot be refined.
    fn angle(&self, value: f64) -> f64 {
        const ROUNDING: f64 = 0.6e-5;
        if self.head.degrees {
            return value;
        }
        // Fractions of a turn, and the diagonal of a cube with its edges and with itself.
        let edge = (1.0 / 3.0_f64.sqrt()).acos();
        let steps = [
            (0.0, PI / 12.0),
            (edge, PI),
            (-edge, PI),
            (2.0 * edge, PI),
            (-2.0 * edge, PI),
        ];
        let exact = steps.map(|(from, step)| from + step * ((value - from) / step).round());
        let mut near = exact
            .into_iter()
            .filter(|exact| (value - exact).abs() < ROUNDING);
        near.next().unwrap_or(value).to_degrees()
    }

    /// The three numbers that place an atom, with angles in degrees.
    fn own_values(&self, own: &[Param; 3]) -> Vector {
        let [a, b, c] = own.map(|p| p.item.value.get());
        match self.head.kind {
            Internal::Cartesian => [a, b, c],
            Internal::Cylindrical => [a, self.angle(b), c],
            Internal::Spherical | Internal::ZMatrix => [a, self.angle(b), self.angle(c)],
        }
    }
}

struct Tls {
    t: [Param; 6],
    l: [Param; 6],
    s: [Param; 9],
}

const LIBRATION: f64 = 180.0 / PI;

impl Tls {
    fn read(phase: &Phase, log: &mut Log) -> Self {
        let mut own = Self {
            t: [Param::default(); 6],
            l: [Param::default(); 6],
            s: [Param::default(); 9],
        };
        for (name, param) in &phase.user {
            let name = name.to_lowercase();
            let symmetric = |letter: &str| {
                let mut names = COMPONENTS.iter().map(|c| c.replace('u', letter));
                names.position(|n| n == name)
            };
            if let Some(k) = symmetric("t") {
                own.t[k] = *param;
            } else if let Some(k) = symmetric("l") {
                own.l[k] = *param;
            } else if let Some(k) = SCREW.iter().position(|s| *s == name) {
                own.s[k] = *param;
            } else {
                log.drop(param.line, &name, "a parameter of the user's own");
            }
        }
        own
    }

    fn values(&self) -> ([f64; 6], [f64; 6], [f64; 9]) {
        let trace = self.trace() / 3.0;
        let mut s = self.s.map(|p| p.item.value.get() * LIBRATION);
        for k in [0, 4, 8] {
            s[k] -= trace * LIBRATION;
        }
        let t = self.t.map(|p| p.item.value.get());
        let l = self.l.map(|p| p.item.value.get() * LIBRATION * LIBRATION);
        (t, l, s)
    }

    fn trace(&self) -> f64 {
        [0, 4, 8].map(|k| self.s[k].item.value.get()).iter().sum()
    }

    /// U in the axes of the body at `arm` from the centre.
    fn at(&self, arm: Vector) -> Matrix {
        let (t, l, s) = self.values();
        let symmetric = |v: [f64; 6], unit: f64| {
            let mut full = [[0.0; 3]; 3];
            for (k, (i, j)) in INDICES.into_iter().enumerate() {
                full[i][j] = v[k] / unit;
                full[j][i] = v[k] / unit;
            }
            full
        };
        let t = symmetric(t, 1.0);
        let l = symmetric(l, LIBRATION * LIBRATION);
        let [x, y, z] = arm;
        let a = [[0.0, z, -y], [-z, 0.0, x], [y, -x, 0.0]];
        std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                let mut u = t[i][j];
                for m in 0..3 {
                    u += (a[i][m] * s[3 * m + j] + a[j][m] * s[3 * m + i]) / LIBRATION;
                    for n in 0..3 {
                        u += a[i][m] * l[m][n] * a[j][n];
                    }
                }
                u
            })
        })
    }
}

pub fn dot(a: Vector, b: Vector) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

pub fn cross(a: Vector, b: Vector) -> Vector {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

pub fn sum(a: Vector, b: Vector) -> Vector {
    std::array::from_fn(|i| a[i] + b[i])
}

pub fn times(a: Vector, f: f64) -> Vector {
    a.map(|v| v * f)
}

pub fn between(a: Vector, b: Vector) -> Vector {
    sum(b, times(a, -1.0))
}

pub fn apply(m: &Matrix, v: Vector) -> Vector {
    m.map(|row| dot(row, v))
}

fn product(a: &Matrix, b: &Matrix) -> Matrix {
    a.map(|row| std::array::from_fn(|j| (0..3).map(|k| row[k] * b[k][j]).sum()))
}

/// Rz(φ) Ry(θ) Rz(χ), in degrees.
pub fn turn([theta, phi, chi]: Vector) -> Matrix {
    let about_z = |angle: f64| {
        let (s, c) = angle.to_radians().sin_cos();
        [[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]]
    };
    let (s, c) = theta.to_radians().sin_cos();
    let about_y = [[c, 0.0, s], [0.0, 1.0, 0.0], [-s, 0.0, c]];
    product(&product(&about_z(phi), &about_y), &about_z(chi))
}

/// θ and φ of a direction, in degrees.
fn polar(v: Vector) -> [f64; 2] {
    let across = v[0].hypot(v[1]);
    [across.atan2(v[2]), v[1].atan2(v[0])].map(f64::to_degrees)
}

fn spherical([r, theta, phi]: Vector) -> Vector {
    let ((st, ct), (sp, cp)) = (theta.to_radians().sin_cos(), phi.to_radians().sin_cos());
    [r * st * cp, r * st * sp, r * ct]
}

/// The free components of T and L, and of S, which has no trace, at a place of `group`.
fn free(
    group: &SpaceGroup,
    centre: Vector,
    (to, back): (&Matrix, &Matrix),
) -> (Basis<6>, Basis<9>) {
    let mut symmetric = [0.0; 36];
    let mut screw = [0.0; 81];
    for operation in group.operations() {
        let image = operation.apply_fractional(centre);
        let is_fixed = image.iter().zip(centre).all(|(a, b)| {
            let apart = a - b;
            (apart - apart.round()).abs() <= TOLERANCE
        });
        if !is_fixed {
            continue;
        }
        let r = operation.rotation().map(|row| row.map(f64::from));
        let r = product(&product(to, &r), back);
        for (row, (i, j)) in INDICES.into_iter().enumerate() {
            for (column, (k, l)) in INDICES.into_iter().enumerate() {
                symmetric[6 * row + column] += r[i][k] * r[j][l];
                if k != l {
                    symmetric[6 * row + column] += r[i][l] * r[j][k];
                }
            }
        }
        let sign = dot(r[0], cross(r[1], r[2])).signum();
        for row in 0..9 {
            for column in 0..9 {
                let (i, j, k, l) = (row / 3, row % 3, column / 3, column % 3);
                let trace = if i == j && k == l { 1.0 / 3.0 } else { 0.0 };
                screw[9 * row + column] += sign * (r[i][k] * r[j][l] - trace);
            }
        }
    }
    (directions(&symmetric), directions(&screw))
}

/// A line of a Z-matrix; atoms are counted from 0.
struct Line {
    values: Vec<f64>,
    to: Vec<usize>,
}

/// The atoms of a body in the making.
struct Shape {
    /// Labels, empty for a point without an atom.
    labels: Vec<String>,
    /// Places from the centre, in the axes of the crystal.
    arms: Vec<Vector>,
    /// Coordinates as they are written down.
    rows: Vec<Line>,
    form: &'static str,
}

impl Shape {
    fn push(&mut self, label: &str, arm: Vector, values: &[f64], to: &[usize]) {
        self.labels.push(label.to_owned());
        self.arms.push(arm);
        self.rows.push(Line {
            values: values.to_vec(),
            to: to.to_vec(),
        });
    }

    fn toml(&self) -> String {
        let rows = self.rows.iter().map(|Line { values, to }| {
            if self.form != "z_matrix" {
                return format!("{values:?}");
            }
            let mut items: Vec<String> = ["distance", "angle", "torsion"]
                .iter()
                .zip(values)
                .map(|(name, value)| format!("{name} = {value:?}"))
                .collect();
            if values.len() > 1 {
                items.push(format!("to = {to:?}"));
            }
            format!("{{ {} }}", items.join(", "))
        });
        let rows: Vec<String> = rows.collect();
        format!("{} = [\n    {},\n]\n", self.form, rows.join(",\n    "))
    }
}

/// Distance and angles from the origin of what is not a Z-matrix.
fn as_spherical(values: Vector, kind: Internal) -> Vector {
    let xyz = match kind {
        Internal::Cartesian => values,
        Internal::Cylindrical => {
            let [across, phi, z] = values;
            let (s, c) = phi.to_radians().sin_cos();
            [across * c, across * s, z]
        }
        Internal::Spherical | Internal::ZMatrix => return values,
    };
    let [theta, phi] = polar(xyz);
    [dot(xyz, xyz).sqrt(), theta, phi]
}

/// Axes in which coordinates of atoms are given.
struct Axes {
    origin: Vector,
    /// From these axes to those of the crystal.
    turned: Matrix,
    /// The origin, a point far along z, and one at a φ of 0.
    points: [usize; 3],
}

struct Builder<'a, 'l> {
    phase: &'a Phase,
    name: &'a str,
    labels: &'a [String],
    links: &'l mut Links,
    log: &'l mut Log,
}

impl Builder<'_, '_> {
    fn own(&self, atom: usize) -> [Param; 3] {
        let rigid = self.phase.atoms[atom].rigid.as_ref();
        rigid.expect("an atom of a body").own
    }

    fn refine(&mut self, name: String, param: Param, unit: Unit) {
        if self.links.refines(param) {
            self.links.set(&name, unit.of(param.item.value.get()));
            self.links.refine(name, param, unit, self.log);
        }
    }

    fn fixed(&mut self, params: &[Param], reason: &str) {
        for param in params {
            if self.links.refines(*param) {
                self.log.drop(param.line, "codeword", reason);
            }
        }
    }

    /// The atoms of a body without satellites, in the coordinates of the file.
    fn plain(&mut self, group: &Group, body: &str, turned: &Matrix) -> Option<Shape> {
        let kind = group.head.kind;
        let degree = group.degree();
        let form = match kind {
            Internal::Spherical => "spherical",
            _ => "cartesian",
        };
        let mut shape = Shape {
            labels: Vec::new(),
            arms: Vec::new(),
            rows: Vec::new(),
            form,
        };
        let mut places: Vec<Vector> = Vec::new();
        for (i, &atom) in group.members.iter().enumerate() {
            let own = self.own(atom);
            let values = group.own_values(&own);
            let label = &self.labels[atom];
            if kind != Internal::ZMatrix {
                let place = spherical(as_spherical(values, kind));
                shape.push(label, apply(turned, place), &values, &[]);
                let names = if kind == Internal::Cartesian {
                    ["x", "y", "z"]
                } else {
                    ["distance", "theta", "phi"]
                };
                let unit = if kind == Internal::Cartesian {
                    1.0
                } else {
                    degree
                };
                let gains = [1.0, unit, unit];
                for k in 0..3 {
                    let name = format!("{}/{body}/{label}/{}", self.name, names[k]);
                    let unit = Unit::meeting(gains[k], own[k].item.value.get(), values[k]);
                    self.refine(name, own[k], unit);
                }
                continue;
            }
            self.fixed(&own, "the program does not refine a Z-matrix");
            let count = i.min(3);
            let line = own[0].line;
            let to = self.phase.atoms[atom].rigid.as_ref()?.to;
            let mut before = Vec::new();
            for to in &to[..count] {
                match usize::try_from(*to) {
                    Ok(to @ 1..) if to <= i && !before.contains(&(to - 1)) => before.push(to - 1),
                    _ => {
                        let reason = "the atoms it refers to are not two or three earlier ones";
                        self.log.fatal(line, label, reason);
                        return None;
                    }
                }
            }
            let place = z_place(&places, values, &before);
            places.push(place);
            shape.push(label, apply(turned, place), &place, &[]);
        }
        Some(shape)
    }

    /// Adds an atom whose own coordinates are parameters, some of them of helping points.
    fn follow(&mut self, shape: &mut Shape, axes: &Axes, body: &str, group: &Group, atom: usize) {
        let own = self.own(atom);
        let kind = group.head.kind;
        let values = group.own_values(&own);
        let given = own.map(|p| p.item.value.get());
        let degree = group.degree();
        let label = &self.labels[atom];
        let name = format!("{}/{body}", self.name);
        let [origin, up, side] = axes.points;
        let at = |v| sum(axes.origin, apply(&axes.turned, v));
        let place = at(spherical(as_spherical(values, kind)));
        if kind == Internal::Spherical {
            let [r, theta, phi] = values;
            shape.push(label, place, &[r, theta, -phi], &[origin, up, side]);
            self.refine(format!("{name}/{label}/distance"), own[0], Unit::scale(1.0));
            let unit = Unit::meeting(degree, given[1], theta);
            self.refine(format!("{name}/{label}/angle"), own[1], unit);
            let unit = Unit::meeting(-degree, given[2], -phi);
            self.refine(format!("{name}/{label}/torsion"), own[2], unit);
            return;
        }
        let z = values[2];
        let foot = shape.arms.len();
        shape.push("", at([0.0, 0.0, z]), &[z, 0.0, 0.0], &[origin, up, side]);
        self.refine(format!("{name}/{foot}/distance"), own[2], Unit::scale(1.0));
        if kind == Internal::Cylindrical {
            let [across, phi, _] = values;
            shape.push(label, place, &[across, 90.0, -phi], &[foot, up, side]);
            self.refine(format!("{name}/{label}/distance"), own[0], Unit::scale(1.0));
            let unit = Unit::meeting(-degree, given[1], -phi);
            self.refine(format!("{name}/{label}/torsion"), own[1], unit);
            return;
        }
        // With x and y in a fixed ratio the atom may stay on a mirror, which each alone would leave.
        if let Some(gain) = self.straight(&own) {
            let across = values[0].hypot(values[1]);
            let phi = values[1].atan2(values[0]).to_degrees();
            shape.push(label, place, &[across, 90.0, -phi], &[foot, up, side]);
            self.refine(
                format!("{name}/{label}/distance"),
                own[0],
                Unit::scale(gain),
            );
            return;
        }
        // A distance along x and then one along y, with a far point to hold the direction of x.
        let [x, y, _] = values;
        let (far, corner) = (foot + 1, foot + 2);
        shape.push("", at([FAR, 0.0, z]), &[FAR, 90.0, 0.0], &[foot, up, side]);
        shape.push("", at([x, 0.0, z]), &[x, 0.0, 0.0], &[foot, far, up]);
        shape.push(label, place, &[y, 90.0, 90.0], &[corner, far, up]);
        self.refine(
            format!("{name}/{corner}/distance"),
            own[0],
            Unit::scale(1.0),
        );
        self.refine(format!("{name}/{label}/distance"), own[1], Unit::scale(1.0));
    }

    /// The distance from the z axis over x, where x and y move as one number in their own ratio.
    fn straight(&self, own: &[Param; 3]) -> Option<f64> {
        let [x, y] = [own[0], own[1]].map(|p| p.item.value.get());
        let [by_x, by_y] = [own[0], own[1]].map(|p| p.item.multiplier());
        let number = own[0].item.parameter();
        let as_one = number != 0
            && number == own[1].item.parameter()
            && (by_y * x - by_x * y).abs() <= ROUNDING * (by_x.abs() + by_y.abs());
        (as_one && x != 0.0).then(|| x.hypot(y) / x)
    }

    /// The atoms as a Z-matrix about three points on the axes of the body.
    fn about_axes(&mut self, group: &Group, body: &str, turned: &Matrix) -> Option<Shape> {
        let mut shape = Shape {
            labels: Vec::new(),
            arms: Vec::new(),
            rows: Vec::new(),
            form: "z_matrix",
        };
        let axis = |v| apply(turned, v);
        shape.push("", [0.0; 3], &[], &[]);
        shape.push("", axis([0.0, 0.0, FAR]), &[FAR], &[0]);
        shape.push("", axis([1.0, 0.0, 0.0]), &[1.0, 90.0], &[0]);
        let kind = group.head.kind;
        if kind == Internal::ZMatrix {
            let reason = "a satellite of a body given as a Z-matrix, which the program does not \
                          place; its atoms can be further lines of that Z-matrix";
            self.log.fatal(group.line(), "P6", reason);
            return None;
        }
        let axes = Axes {
            origin: [0.0; 3],
            turned: *turned,
            points: [0, 1, 2],
        };
        for &atom in &group.members {
            let own = self.own(atom);
            if kind != Internal::Cartesian || own.iter().any(|p| self.links.refines(*p)) {
                self.follow(&mut shape, &axes, body, group, atom);
                continue;
            }
            let [r, theta, phi] = as_spherical(group.own_values(&own), kind);
            let place = axis(spherical([r, theta, phi]));
            shape.push(&self.labels[atom], place, &[r, theta, -phi], &[0, 1, 2]);
        }
        Some(shape)
    }

    /// Adds the atoms of a satellite. Its z axis is the line from the second atom, or the centre,
    /// to the first one, at which it starts; its x axis has the φ of that line and a θ of 90°
    /// more.
    fn satellite(
        &mut self,
        main: &Group,
        group: &Group,
        body: &str,
        shape: &mut Shape,
    ) -> Option<()> {
        let placement = group.head.placement;
        let line = placement.satellite.line;
        let given = placement.satellite.item.value.get();
        let numbers = [given.trunc(), (100.0 * given.fract()).round()];
        let member = |number: f64| {
            // Counted over the phase, not over the body.
            let atom = main.members.iter().find(|i| **i + 1 == number as usize)?;
            shape.labels.iter().position(|l| *l == self.labels[*atom])
        };
        let ends = match numbers {
            [_, 0.0] => (member(numbers[0]), Some(0)),
            [first, second] => (member(first), member(second)),
        };
        let (Some(first), Some(second)) = ends else {
            let reason = format!("{given} does not name atoms of {body}");
            self.log.fatal(line, "P16", reason);
            return None;
        };
        let along = between(shape.arms[second], shape.arms[first]);
        let length = dot(along, along).sqrt();
        if first == second || length < 0.1 {
            let reason = "a satellite needs two places apart for its axis";
            self.log.fatal(line, "P16", reason);
            return None;
        }
        let [theta, phi] = polar(along);
        let frame = |chi: f64| turn([theta, phi, chi]);
        // Any point off the axis can count the torsion.
        let (side, third) = (0..shape.arms.len())
            .map(|k| {
                let arm = between(shape.arms[second], shape.arms[k]);
                let normal = cross(along, arm);
                let size = dot(arm, arm).sqrt().max(1.0e-9);
                (dot(normal, normal).sqrt() / (size * length), k)
            })
            .max_by(|a, b| a.0.total_cmp(&b.0))?;
        if side <= ON_A_LINE {
            let reason = format!(
                "the atoms of {body} lie so near the axis of its satellite that none counts the \
                 torsion"
            );
            self.log.fatal(line, "P16", reason);
            return None;
        }
        let arm = between(shape.arms[second], shape.arms[third]);
        let local: Vector = {
            let axes = frame(0.0);
            std::array::from_fn(|j| (0..3).map(|i| axes[i][j] * arm[i]).sum())
        };
        let zero = local[1].atan2(local[0]).to_degrees();

        let degree = group.degree();
        let kind = group.head.kind;
        if kind == Internal::ZMatrix {
            let reason = "a satellite given as a Z-matrix; its atoms can be further lines of the \
                          Z-matrix of a [[body]]";
            self.log.fatal(line, "P6", reason);
            return None;
        }
        let chi = group.angle(placement.chi.item.value.get());
        let start = shape.arms[first];
        let turns_as_one = self.links.refines(placement.chi);
        let is_own = |atom: &usize| {
            let own = self.own(*atom);
            let [_, _, phi] = own.map(|p| self.links.refines(p));
            let any = own.iter().any(|p| self.links.refines(*p));
            if kind == Internal::Spherical {
                phi && turns_as_one
            } else {
                any
            }
        };
        if group.members.iter().any(is_own) {
            let up = shape.arms.len();
            let at = |v| sum(start, apply(&frame(chi), v));
            let far = at([0.0, 0.0, FAR]);
            shape.push("", far, &[FAR, 180.0, 0.0], &[first, second, third]);
            let side = up + 1;
            let angle = zero - chi;
            shape.push(
                "",
                at([1.0, 0.0, 0.0]),
                &[1.0, 90.0, angle],
                &[first, up, third],
            );
            let unit = Unit::meeting(-degree, placement.chi.item.value.get(), angle);
            self.refine(
                format!("{}/{body}/{side}/torsion", self.name),
                placement.chi,
                unit,
            );
            let axes = Axes {
                origin: start,
                turned: frame(chi),
                points: [first, up, side],
            };
            for &atom in &group.members {
                self.follow(shape, &axes, body, group, atom);
            }
            return Some(());
        }
        let mut turns = Vec::new();
        for &atom in &group.members {
            let own = self.own(atom);
            let label = &self.labels[atom];
            let prefix = format!("{}/{body}/{label}", self.name);
            let [r, theta, phi] = as_spherical(group.own_values(&own), kind);
            let place = sum(start, apply(&frame(chi), spherical([r, theta, phi])));
            let torsion = phi + chi - zero;
            let to = [first, second, third];
            shape.push(label, place, &[r, 180.0 - theta, torsion], &to);
            let [_, own_theta, own_phi] = own.map(|p| p.item.value.get());
            self.refine(format!("{prefix}/distance"), own[0], Unit::scale(1.0));
            let bend = Unit::meeting(-degree, own_theta, 180.0 - theta);
            self.refine(format!("{prefix}/angle"), own[1], bend);
            let unit = Unit::meeting(degree, own_phi, torsion);
            self.refine(format!("{prefix}/torsion"), own[2], unit);
            if turns_as_one {
                self.links.set(format!("{prefix}/torsion"), torsion);
                let unit = Unit::meeting(degree, placement.chi.item.value.get(), torsion);
                turns.push((format!("{prefix}/torsion"), unit));
            }
        }
        self.links.refine_together(turns, placement.chi, self.log);
        Some(())
    }
}

/// The place that a line of a Z-matrix gives. The second atom is on +x and the third in the plane
/// xy at y > 0, which the manual does not say; its example of urea shows it.
pub fn z_place(places: &[Vector], [r, angle, torsion]: Vector, to: &[usize]) -> Vector {
    let (s, c) = angle.to_radians().sin_cos();
    match to {
        [] => [0.0; 3],
        [_] => [r, 0.0, 0.0],
        [0, _] => [r * c, r * s, 0.0],
        [near, _] => [places[*near][0] - r * c, r * s, 0.0],
        [near, next, last, ..] => {
            let along = between(places[*next], places[*near]);
            let along = times(along, 1.0 / dot(along, along).sqrt());
            let arm = between(places[*next], places[*last]);
            let side = between(times(along, dot(arm, along)), arm);
            let side = times(side, 1.0 / dot(side, side).sqrt());
            let other = cross(side, along);
            let (st, ct) = torsion.to_radians().sin_cos();
            let off = sum(times(side, s * ct), times(other, s * st));
            sum(places[*near], times(sum(off, times(along, -c)), r))
        }
    }
}

/// `None` with the reason in the log.
pub fn bodies(
    phase: &Phase,
    name: &str,
    labels: &[String],
    (group, cell): (&SpaceGroup, [f64; 6]),
    links: &mut Links,
    log: &mut Log,
) -> Option<Bodies> {
    let mut groups: Vec<Group> = Vec::new();
    for (i, atom) in phase.atoms.iter().enumerate() {
        let Some(rigid) = &atom.rigid else { continue };
        let own = body_of(&atom.label)?;
        if let Some(head) = &rigid.head {
            groups.push(Group {
                name: own,
                head,
                members: Vec::new(),
            });
        }
        let group = groups.iter_mut().find(|group| group.name == own)?;
        group.members.push(i);
    }
    let mut mains: Vec<(usize, Vec<usize>)> = Vec::new();
    for (i, group) in groups.iter().enumerate() {
        match group.option().trunc() as i32 {
            0 | 1 | 4 | 5 => mains.push((i, Vec::new())),
            2 => {
                let number = (100.0 * group.option().fract()).round() as usize;
                let main = mains.iter_mut().find(|(k, _)| k + 1 == number);
                let Some((_, satellites)) = main else {
                    let reason = format!("body {number} is not an earlier one of its own");
                    log.fatal(group.line(), "P6", reason);
                    return None;
                };
                satellites.push(i);
            }
            3 => {
                let reason = "a body that the program sets up from fractional coordinates";
                log.fatal(group.line(), "P6", reason);
                return None;
            }
            _ => {
                let reason = format!("{} is no option of a body", group.option());
                log.fatal(group.line(), "P6", reason);
                return None;
            }
        }
    }
    let is_moving = |(i, _): &&(usize, Vec<usize>)| groups[*i].option().trunc() == 5.0;
    let mut moving = mains.iter().filter(is_moving).map(|(i, _)| *i);
    let of_tls = moving.next();
    for i in moving {
        let reason = "without effect: the program gives the TLS to the first body that asks for it";
        log.note(groups[i].line(), "P6", reason);
    }
    let tls = Tls::read(phase, log);
    if of_tls.is_none() {
        for (name, param) in &phase.user {
            log.drop(param.line, name, "TLS without a body that has them");
        }
    }

    let (to, back) = cell_axes(cell);
    let mut found = Bodies {
        places: vec![None; phase.atoms.len()],
        toml: Vec::new(),
    };
    let mut taken = labels.to_vec();
    for (i, satellites) in &mains {
        let main = &groups[*i];
        let body = plain_name(main.name, "body", &taken);
        taken.push(body.clone());
        let placement = main.head.placement;
        let centre = [placement.x, placement.y, placement.z];
        let origin = super::settled(group, centre.map(|p| p.item.value.get()));
        let angles = [placement.theta, placement.phi, placement.chi];
        let degree = main.degree();
        let turned = turn(angles.map(|p| main.angle(p.item.value.get())));
        let mut builder = Builder {
            phase,
            name,
            labels,
            links,
            log,
        };
        for (param, own) in angles.into_iter().zip(["theta", "phi", "chi"]) {
            let value = param.item.value.get();
            let unit = Unit::meeting(degree, value, main.angle(value));
            let own = format!("{name}/{body}/{own}");
            if !builder.links.can_move(param) {
                builder.links.rest([own.clone()]);
            }
            builder.refine(own, param, unit);
        }
        let shape = if satellites.is_empty() && main.head.kind != Internal::Cylindrical {
            builder.plain(main, &body, &turned)?
        } else {
            let mut shape = builder.about_axes(main, &body, &turned)?;
            for satellite in satellites {
                builder.satellite(main, &groups[*satellite], &body, &mut shape)?;
            }
            shape
        };
        let site = match SiteCoordinateModel::new(group, origin, TOLERANCE) {
            Ok(site) => site,
            Err(error) => {
                log.fatal(placement.x.line, &body, error.to_string());
                return None;
            }
        };
        let names = ["x", "y", "z"].map(|axis| format!("{name}/{body}/{axis}"));
        let at_rest = refine_site(
            names.clone(),
            centre,
            [Unit::scale(1.0); 3],
            &directions::<3>(site.basis()),
            links,
            log,
        );
        // On an element of symmetry the centre has no parameters.
        if site.basis().len() == 3 {
            links.rest(at_rest.into_iter().map(|axis| names[axis].clone()));
        }

        let mut toml = format!("[[body]]\nname = {body:?}\nphase = {name:?}\n");
        writeln!(toml, "atoms = {:?}", shape.labels).ok()?;
        writeln!(toml, "centre = {origin:?}").ok()?;
        let angles = angles.map(|p| main.angle(p.item.value.get()));
        writeln!(toml, "angles = {angles:?}").ok()?;
        toml.push_str(&shape.toml());
        let has_tls = of_tls == Some(*i);
        if has_tls {
            let (t, l, s) = tls.values();
            let mut alone = Vec::new();
            for (i, label) in labels.iter().enumerate() {
                let biso = phase.atoms[i].site.biso;
                if !(shape.labels.contains(label) && is_active(biso)) {
                    continue;
                }
                let own = format!("{name}/{body}/{label}/uiso");
                if !links.can_move(biso) {
                    links.rest([own.clone()]);
                }
                links.refine(own, biso, Unit::scale(DISPLACEMENT), log);
                alone.push(format!(
                    "{label} = {:?}",
                    biso.item.value.get() * DISPLACEMENT
                ));
            }
            let alone = match alone.is_empty() {
                true => String::new(),
                false => format!(", uiso = {{ {} }}", alone.join(", ")),
            };
            writeln!(toml, "tls = {{ t = {t:?}, l = {l:?}, s = {s:?}{alone} }}").ok()?;
            let (symmetric, screw) = free(group, origin, (&to, &back));
            for (letter, params, unit) in [("t", tls.t, 1.0), ("l", tls.l, LIBRATION * LIBRATION)] {
                let names = COMPONENTS.map(|c| format!("{name}/{body}/{}", c.replace('u', letter)));
                let units = [Unit::scale(unit); 6];
                refine_site(names, params, units, &symmetric, links, log);
            }
            let names = SCREW.map(|s| format!("{name}/{body}/{s}"));
            let units: [Unit; 9] = std::array::from_fn(|k| Unit {
                gain: LIBRATION,
                shift: if k % 4 == 0 {
                    -tls.trace() / 3.0 * LIBRATION
                } else {
                    0.0
                },
            });
            refine_site(names, tls.s, units, &screw, links, log);
        }
        found.toml.push(toml);

        let placed = shape.labels.iter().zip(&shape.arms);
        for (label, arm) in placed.filter(|(label, _)| !label.is_empty()) {
            let atom = labels.iter().position(|l| l == label)?;
            let lengths = back.map(|row| dot(row, row).sqrt());
            let tensor = has_tls.then(|| {
                let mut u = tls.at(*arm);
                let own = phase.atoms[atom].site.biso.item.value.get() * DISPLACEMENT;
                for (k, row) in u.iter_mut().enumerate() {
                    row[k] += own;
                }
                INDICES.map(|(i, j)| dot(back[i], apply(&u, back[j])) / (lengths[i] * lengths[j]))
            });
            found.places[atom] = Some(Place {
                xyz: sum(origin, apply(&back, *arm)),
                tensor,
            });
        }
    }
    Some(found)
}
