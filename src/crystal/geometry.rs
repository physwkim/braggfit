//! Lengths and angles in the lattice and its reciprocal, and a change of axes.

use std::collections::BTreeSet;
use std::fmt::{Result as Written, Write};

use phasesmith_crystallography::SpaceGroup;
use serde::Serialize;

use crate::crystal::calculate::{Unit, plain, two_theta};
use crate::crystal::lattice::{
    cell as cell_of, determinant, inverse, length, metric, named, of_cell, product, real, times,
    transposed,
};
use crate::crystal::{CrystalError, Hkl, Matrix, Vector, refuse};

/// Of a reflection. `two_theta` is `None` without a wavelength or beyond 180°.
#[derive(Clone, Copy, Debug, PartialEq, Serialize)]
pub struct Position {
    /// Å
    pub d: f64,
    pub q: f64,
    pub s: f64,
    pub two_theta: Option<f64>,
}

pub fn positive(value: f64, what: &str) -> Result<f64, CrystalError> {
    match value.is_finite() && value > 0.0 {
        true => Ok(value),
        false => refuse(format!("{what} must be above 0 and not {value}")),
    }
}

pub fn d_of(value: f64, unit: Unit, wavelength: Option<f64>) -> Result<f64, CrystalError> {
    let value = positive(value, "a position")?;
    Ok(match unit {
        Unit::D => value,
        Unit::Q => std::f64::consts::TAU / value,
        Unit::S => 0.5 / value,
        Unit::TwoTheta => {
            let Some(wavelength) = wavelength else {
                return refuse("2θ needs a wavelength");
            };
            if value > 180.0 {
                return refuse(format!("no 2θ is {value}°"));
            }
            positive(wavelength, "a wavelength")? / (2.0 * (value / 2.0).to_radians().sin())
        }
    })
}

pub fn position(d: f64, wavelength: Option<f64>) -> Result<Position, CrystalError> {
    let wavelength = wavelength.map(|own| positive(own, "a wavelength"));
    let sine = wavelength.transpose()?.map(|own| own / (2.0 * d));
    // The rounding of 2θ = 180° must not lose it.
    let angle =
        |sine: f64| (sine <= 1.0 + 1.0e-12).then(|| 2.0 * sine.min(1.0).asin().to_degrees());
    Ok(Position {
        d,
        q: std::f64::consts::TAU / d,
        s: 0.5 / d,
        two_theta: sine.and_then(angle),
    })
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Plane {
    pub hkl: Vector,
    #[serde(flatten)]
    pub position: Position,
    /// Friedel mates counted. `None` without a group or for indices that are not whole.
    pub multiplicity: Option<usize>,
    pub absent: Option<bool>,
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Planes {
    pub volume: f64,
    /// a* b* c* α* β* γ*, Å⁻¹ without 2π, and degrees.
    pub reciprocal_cell: [f64; 6],
    pub reflections: Vec<Plane>,
}

pub fn whole(hkl: Vector) -> Option<Hkl> {
    let near = hkl.iter().all(|v| (v - v.round()).abs() < 1.0e-6);
    (near && hkl != [0.0; 3]).then(|| hkl.map(|v| v.round() as i32))
}

/// One of each family that is not absent, by falling d.
pub fn families(metric: &Matrix, group: &SpaceGroup, d_min: f64) -> Result<Vec<Hkl>, CrystalError> {
    let d_min = positive(d_min, "the smallest d")?;
    let reciprocal = inverse(metric);
    let most = [0, 1, 2].map(|i| (metric[i][i].sqrt() / d_min).floor());
    if most.iter().map(|n| 2.0 * n + 1.0).product::<f64>() > 4.0e6 {
        return refuse(format!("down to {d_min} Å there are too many reflections"));
    }
    let most = most.map(|n| n as i32);
    let mut seen = BTreeSet::new();
    let mut found = Vec::new();
    for h in -most[0]..=most[0] {
        for k in -most[1]..=most[1] {
            for l in -most[2]..=most[2] {
                let hkl = [h, k, l];
                let inverse_d = length(&reciprocal, hkl.map(f64::from));
                if hkl == [0; 3] || inverse_d * d_min > 1.0 + 1.0e-9 || seen.contains(&hkl) {
                    continue;
                }
                let family = group.reflection_family(hkl, true).map_err(refused)?;
                seen.extend(family.orbit);
                if !group.is_systematically_absent(hkl).map_err(refused)? {
                    found.push((inverse_d, family.conventional_hkl));
                }
            }
        }
    }
    found.sort_by(|a, b| a.0.total_cmp(&b.0).then(b.1.cmp(&a.1)));
    Ok(found.into_iter().map(|own| own.1).collect())
}

pub fn refused(error: impl std::fmt::Display) -> CrystalError {
    CrystalError::Refused(error.to_string())
}

pub fn planes(
    cell: [f64; 6],
    group: Option<&str>,
    wavelength: Option<f64>,
    hkl: &[Vector],
    d_min: Option<f64>,
) -> Result<Planes, CrystalError> {
    let metric = metric(cell)?;
    let reciprocal = inverse(&metric);
    let known = group.map(|own| of_cell(own, &metric)).transpose()?;
    let known = known.map(|own| own.1);
    let hkl = match d_min {
        Some(d_min) => {
            let all = match &known {
                Some(group) => families(&metric, group, d_min)?,
                None => families(&metric, &named("P 1")?.1, d_min)?,
            };
            all.into_iter().map(|own| own.map(f64::from)).collect()
        }
        None => hkl.to_vec(),
    };
    let one = |hkl: Vector| -> Result<Plane, CrystalError> {
        let inverse_d = length(&reciprocal, hkl);
        if inverse_d == 0.0 {
            return refuse("0 0 0 is no reflection");
        }
        let mut own = Plane {
            hkl,
            position: position(1.0 / inverse_d, wavelength)?,
            multiplicity: None,
            absent: None,
        };
        if let (Some(group), Some(hkl)) = (&known, whole(hkl)) {
            let family = group.reflection_family(hkl, true).map_err(refused)?;
            own.multiplicity = Some(family.multiplicity);
            own.absent = Some(group.is_systematically_absent(hkl).map_err(refused)?);
        }
        Ok(own)
    };
    Ok(Planes {
        volume: determinant(&metric).sqrt(),
        reciprocal_cell: cell_of(&reciprocal),
        reflections: hkl.into_iter().map(one).collect::<Result<_, _>>()?,
    })
}

impl Planes {
    pub fn write(&self, text: &mut String) -> Written {
        let own = self.reciprocal_cell.map(|v| format!("{v:.6}")).join(" ");
        writeln!(text, "volume {:.4} Å³, reciprocal cell {own}", self.volume)?;
        if self.reflections.is_empty() {
            return Ok(());
        }
        writeln!(
            text,
            "\n{:<18} {:>10} {:>10} {:>10} {:>10} {:>5}",
            "h k l", "d (Å)", "Q (Å⁻¹)", "sin θ/λ", "2θ (°)", "mult"
        )?;
        for own in &self.reflections {
            let Position { d, q, s, .. } = own.position;
            let angle = two_theta(own.position.two_theta);
            let multiplicity = own.multiplicity.map_or("–".into(), |m| m.to_string());
            let absent = if own.absent == Some(true) {
                " absent"
            } else {
                ""
            };
            writeln!(
                text,
                "{:<18} {d:>10.5} {q:>10.5} {s:>10.5} {angle:>10} {multiplicity:>5}{absent}",
                plain(own.hkl)
            )?;
        }
        Ok(())
    }
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Angle {
    pub first: String,
    pub second: String,
    /// Degrees, 0 to 180.
    pub angle: f64,
    /// The direction in both planes, the plane that holds both directions, or `None` for one of
    /// each and for parallel ones.
    pub common: Option<String>,
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Angles {
    pub angles: Vec<Angle>,
}

/// `true` for a plane.
fn plane_or_direction(text: &str) -> Result<(bool, Vector), CrystalError> {
    let within = |open, close| text.strip_prefix(open)?.strip_suffix(close);
    let (plane, inner) = match (within('(', ')'), within('[', ']')) {
        (Some(inner), _) => (true, inner),
        (_, Some(inner)) => (false, inner),
        _ => {
            return refuse(format!(
                "“{text}” is neither a plane (h k l) nor a direction [u v w]"
            ));
        }
    };
    let own = crate::crystal::input::vector(inner).map_err(CrystalError::Refused)?;
    match own == [0.0; 3] {
        true => refuse(format!("{text} has no direction")),
        false => Ok((plane, own)),
    }
}

fn dot(a: Vector, b: Vector) -> f64 {
    (0..3).map(|i| a[i] * b[i]).sum()
}

fn cross(a: Vector, b: Vector) -> Vector {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

/// Degrees, also right for vectors that are nearly parallel.
fn between(metric: &Matrix, a: Vector, b: Vector) -> f64 {
    let across = determinant(metric).sqrt() * length(&inverse(metric), cross(a, b));
    across.atan2(dot(a, times(metric, b))).to_degrees()
}

pub fn angles(cell: [f64; 6], of: &[String]) -> Result<Angles, CrystalError> {
    let metric = metric(cell)?;
    let reciprocal = inverse(&metric);
    let of = (of.iter().map(|own| own.trim()))
        .map(|own| Ok((own, plane_or_direction(own)?)))
        .collect::<Result<Vec<_>, CrystalError>>()?;
    if of.len() < 2 {
        return refuse("an angle needs two planes or directions");
    }
    let mut angles = Vec::new();
    for (i, &(first, (plane, a))) in of.iter().enumerate() {
        for &(second, (other, b)) in &of[i + 1..] {
            let along = |plane: bool, v: Vector| match plane {
                true => times(&reciprocal, v),
                false => v,
            };
            let shared = cross(a, b);
            let common = (plane == other && shared.iter().any(|v| v.abs() > 1.0e-9))
                .then(|| lowest(shared))
                .map(|own| match plane {
                    true => format!("[{}]", plain(own)),
                    false => format!("({})", plain(own)),
                });
            angles.push(Angle {
                first: first.to_owned(),
                second: second.to_owned(),
                angle: between(&metric, along(plane, a), along(other, b)),
                common,
            });
        }
    }
    Ok(Angles { angles })
}

/// Without a common factor where the numbers are whole.
fn lowest(v: Vector) -> Vector {
    let Some(own) = whole(v) else { return v };
    let mut factor = 0;
    for value in own {
        let mut b = value.abs();
        while b != 0 {
            (factor, b) = (b, factor % b);
        }
    }
    own.map(|value| f64::from(value / factor))
}

impl Angles {
    pub fn write(&self, text: &mut String) -> Written {
        for own in &self.angles {
            write!(text, "{} and {}: {:.4}°", own.first, own.second, own.angle)?;
            if own.angle > 90.0 + 1.0e-9 {
                write!(text, ", {:.4}° as lines", 180.0 - own.angle)?;
            }
            match &own.common {
                Some(common) => writeln!(text, "; both share {common}")?,
                None => writeln!(text)?,
            }
        }
        Ok(())
    }
}

/// Before and after.
type Pair = [Vector; 2];

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Transformed {
    pub axes: Matrix,
    pub origin: Vector,
    pub cell: [f64; 6],
    pub volume: f64,
    /// Below zero if the new axes are left-handed.
    pub volume_ratio: f64,
    /// The rows are the old axes in the new ones.
    pub back: Matrix,
    pub hkl: Vec<Pair>,
    pub directions: Vec<Pair>,
    pub points: Vec<Pair>,
}

pub fn transform(
    cell: [f64; 6],
    axes: &Matrix,
    origin: Vector,
    [hkl, directions, points]: [&[Vector]; 3],
) -> Result<Transformed, CrystalError> {
    let metric = metric(cell)?;
    let volume_ratio = determinant(axes);
    if volume_ratio.abs() < 1.0e-9 {
        return refuse("the new axes lie in one plane");
    }
    let own = product(axes, &product(&metric, &transposed(axes)));
    let back = inverse(axes);
    let direct = transposed(&back);
    let shifted = |v: Vector| std::array::from_fn(|i| v[i] - origin[i]);
    let each = |all: &[Vector], new: &dyn Fn(Vector) -> Vector| -> Vec<Pair> {
        all.iter().map(|&v| [v, new(v)]).collect()
    };
    Ok(Transformed {
        axes: *axes,
        origin,
        cell: cell_of(&own),
        volume: determinant(&own).sqrt(),
        volume_ratio,
        back,
        hkl: each(hkl, &|v| times(axes, v)),
        directions: each(directions, &|v| times(&direct, v)),
        points: each(points, &|v| times(&direct, shifted(v))),
    })
}

impl Transformed {
    pub fn write(&self, text: &mut String) -> Written {
        let cell = self.cell.map(|v| format!("{v:.5}")).join(" ");
        writeln!(
            text,
            "new axes in the old {}\nold axes in the new {}\ncell {cell}\nvolume {:.4} Å³, {} times \
             the old",
            crate::crystal::input::rows(&self.axes),
            crate::crystal::input::rows(&self.back),
            self.volume,
            crate::crystal::input::fraction(self.volume_ratio.abs())
        )?;
        if self.volume_ratio < 0.0 {
            writeln!(text, "the new axes are left-handed")?;
        }
        for (what, all) in [("h k l", &self.hkl), ("u v w", &self.directions)] {
            for [old, new] in all {
                writeln!(text, "{what}  {}  →  {}", plain(*old), plain(*new))?;
            }
        }
        for [old, new] in &self.points {
            let [old, new] = [old, new].map(|v| v.map(|v| format!("{v:.5}")).join(" "));
            writeln!(text, "x y z  {old}  →  {new}")?;
        }
        Ok(())
    }
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Points {
    /// Å, from each point to the next as they are given.
    pub distances: Vec<f64>,
    /// Degrees, at the second of three points.
    pub angle: Option<f64>,
    /// Degrees, −180 to 180: seen from the second point to the third, the turn from the first to
    /// the fourth, clockwise positive.
    pub torsion: Option<f64>,
    pub nearest: Option<Nearest>,
}

/// The shortest distance between two points and their equivalents.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Nearest {
    pub distance: f64,
    /// The equivalent of the second point that is so near to the first.
    pub at: Vector,
    /// How many are as near.
    pub count: usize,
}

pub fn points(
    cell: [f64; 6],
    group: Option<&str>,
    points: &[Vector],
) -> Result<Points, CrystalError> {
    let metric = metric(cell)?;
    if !(2..=4).contains(&points.len()) {
        return refuse("give two points for a distance, three for an angle, four for a torsion");
    }
    let step = |a: Vector, b: Vector| -> Vector { std::array::from_fn(|i| b[i] - a[i]) };
    let steps: Vec<Vector> = points.windows(2).map(|own| step(own[0], own[1])).collect();
    let distances: Vec<f64> = steps.iter().map(|v| length(&metric, *v)).collect();
    if points.len() > 2 && distances.contains(&0.0) {
        return refuse("two points that follow each other are the same");
    }
    let angle = (points.len() == 3).then(|| {
        between(
            &metric,
            step(points[1], points[0]),
            step(points[1], points[2]),
        )
    });
    let torsion = if let [a, b, c] = steps[..] {
        // Normals of the two planes, as h k l.
        let [first, second] = [cross(a, b), cross(b, c)];
        let reciprocal = inverse(&metric);
        let cosine = dot(first, times(&reciprocal, second));
        let sine = dot(a, second) * length(&metric, b) / determinant(&metric).sqrt();
        if [first, second]
            .iter()
            .any(|v| length(&reciprocal, *v) < 1.0e-9)
        {
            return refuse("three points on a line have no torsion");
        }
        Some(sine.atan2(cosine).to_degrees())
    } else {
        None
    };
    let nearest = match (group, points) {
        (Some(group), &[a, b]) => Some(nearest(&metric, &of_cell(group, &metric)?.1, a, b)?),
        (Some(_), _) => return refuse("a group goes with two points only"),
        (None, _) => None,
    };
    Ok(Points {
        distances,
        angle,
        torsion,
        nearest,
    })
}

fn nearest(
    metric: &Matrix,
    group: &SpaceGroup,
    a: Vector,
    b: Vector,
) -> Result<Nearest, CrystalError> {
    const SAME: f64 = 1.0e-3;
    let reciprocal = inverse(metric);
    let mut images: Vec<Vector> = Vec::new();
    for own in group.operations() {
        let turned = times(&real(&own.rotation()), b);
        let shift = own.translation().map(|t| t.as_f64());
        // Within half a cell of the first point.
        let off = std::array::from_fn(|i| {
            let v = turned[i] + shift[i] - a[i];
            v - v.round()
        });
        let same = |other: &Vector| {
            let v: Vector = std::array::from_fn(|i| {
                let v = other[i] - off[i];
                v - v.round()
            });
            length(metric, v) < SAME
        };
        if !images.iter().any(same) {
            images.push(off);
        }
    }
    let shortest_axis = (0..3)
        .map(|i| metric[i][i].sqrt())
        .fold(f64::INFINITY, f64::min);
    let farthest = (images.iter().map(|v| length(metric, *v)))
        .filter(|own| *own > SAME)
        .fold(shortest_axis, f64::min);
    let reach: [i32; 3] =
        std::array::from_fn(|i| (farthest * reciprocal[i][i].sqrt() + 0.5).ceil() as i32);
    let mut found: Vec<(f64, Vector)> = Vec::new();
    for off in &images {
        for i in -reach[0]..=reach[0] {
            for j in -reach[1]..=reach[1] {
                for k in -reach[2]..=reach[2] {
                    let whole = [i, j, k].map(f64::from);
                    let v: Vector = std::array::from_fn(|n| off[n] + whole[n]);
                    let distance = length(metric, v);
                    if distance > SAME {
                        found.push((distance, v));
                    }
                }
            }
        }
    }
    found.sort_by(|a, b| a.0.total_cmp(&b.0));
    let (distance, off) = found[0];
    Ok(Nearest {
        distance,
        at: std::array::from_fn(|i| a[i] + off[i]),
        count: found.iter().filter(|own| own.0 < distance + SAME).count(),
    })
}

impl Points {
    pub fn write(&self, text: &mut String) -> Written {
        for (i, own) in self.distances.iter().enumerate() {
            writeln!(text, "{} to {}: {own:.5} Å", i + 1, i + 2)?;
        }
        if let Some(own) = self.angle {
            writeln!(text, "angle at 2: {own:.4}°")?;
        }
        if let Some(own) = self.torsion {
            writeln!(text, "torsion about 2 to 3: {own:.4}°")?;
        }
        if let Some(own) = &self.nearest {
            let at = own.at.map(|v| format!("{v:.5}")).join(" ");
            writeln!(
                text,
                "nearest equivalent of 2: {:.5} Å at {at}, {} as near",
                own.distance, own.count
            )?;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const CUBIC: [f64; 6] = [5.0, 5.0, 5.0, 90.0, 90.0, 90.0];

    fn close(a: f64, b: f64) {
        assert!((a - b).abs() < 1.0e-9, "{a} is not {b}");
    }

    #[test]
    fn positions_go_round() {
        // λ = d gives sin θ = 1/2.
        let own = position(d_of(60.0, Unit::TwoTheta, Some(1.5)).unwrap(), Some(1.5)).unwrap();
        close(own.d, 1.5);
        close(own.s, 1.0 / 3.0);
        close(own.q, 4.0 * std::f64::consts::PI / 3.0);
        for (value, unit) in [(own.q, Unit::Q), (own.s, Unit::S), (own.d, Unit::D)] {
            let again = position(d_of(value, unit, None).unwrap(), Some(1.5)).unwrap();
            close(again.two_theta.unwrap(), 60.0);
        }
        assert_eq!(position(0.7, Some(1.5)).unwrap().two_theta, None);
        assert!(position(0.75, Some(1.5)).unwrap().two_theta.is_some());
        assert!(d_of(60.0, Unit::TwoTheta, None).is_err());
        assert!(d_of(0.0, Unit::Q, None).is_err());
    }

    #[test]
    fn a_group_that_the_cell_cannot_have_is_refused() {
        const BRICK: [f64; 6] = [5.0, 6.0, 8.0, 90.0, 90.0, 90.0];
        let [a, b] = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0]];
        let of_planes = planes(BRICK, Some("P m -3 m"), None, &[a, b], None);
        let of_points = points(BRICK, Some("P m -3 m"), &[a, b]);
        for error in [of_planes.unwrap_err(), of_points.unwrap_err()] {
            assert!(
                error.to_string().contains("symmetry of the group"),
                "{error}"
            );
        }
        assert!(planes(BRICK, Some("P m m m"), None, &[a, b], None).is_ok());
        assert!(points(BRICK, Some("P m m m"), &[a, b]).is_ok());
    }

    /// 1/d² = (4/3)(h² + hk + k²)/a² + l²/c²
    #[test]
    fn planes_of_a_hexagonal_and_a_cubic_cell() {
        let hexagonal = [3.0, 3.0, 5.0, 90.0, 90.0, 120.0];
        let own = planes(hexagonal, None, None, &[[1.0, 1.0, 2.0]], None).unwrap();
        let inverse_d = (4.0 / 9.0 + 4.0 / 25.0_f64).sqrt();
        close(own.reflections[0].position.d, 1.0 / inverse_d);
        close(own.volume, 45.0 * 0.75_f64.sqrt());
        close(own.reciprocal_cell[5], 60.0);

        // F-centred: 111, 200, 220, 311, 222.
        let own = planes(CUBIC, Some("F m -3 m"), None, &[], Some(1.44)).unwrap();
        let found: Vec<_> = (own.reflections.iter())
            .map(|own| (own.hkl.map(|v| v as i32), own.multiplicity.unwrap()))
            .collect();
        let known = [
            ([1, 1, 1], 8),
            ([2, 0, 0], 6),
            ([2, 2, 0], 12),
            ([3, 1, 1], 24),
            ([2, 2, 2], 8),
        ];
        assert_eq!(found, known);
        let asked = [[1.0, 0.0, 0.0], [0.5, 0.0, 0.0]];
        let own = planes(CUBIC, Some("F m -3 m"), None, &asked, None).unwrap();
        assert_eq!(own.reflections[0].absent, Some(true));
        assert_eq!(own.reflections[1].absent, None);
        assert!(planes(CUBIC, None, None, &[[0.0; 3]], None).is_err());
        assert!(planes(CUBIC, None, None, &[], Some(0.001)).is_err());
    }

    #[test]
    fn angles_known_by_hand() {
        let angle = |cell, a: &str, b: &str| {
            let own = angles(cell, &[a.to_owned(), b.to_owned()]).unwrap();
            own.angles[0].clone()
        };
        let own = angle(CUBIC, "(1 1 1)", "(1 1 -1)");
        close(own.angle, (1.0_f64 / 3.0).acos().to_degrees());
        assert_eq!(own.common.unwrap(), "[-1 1 0]");
        let hexagonal = [3.0, 3.0, 5.0, 90.0, 90.0, 120.0];
        close(angle(hexagonal, "(1 0 0)", "(0 1 0)").angle, 60.0);
        close(angle(hexagonal, "[1 0 0]", "[0 1 0]").angle, 120.0);
        close(angle(hexagonal, "(1 0 0)", "[1 0 0]").angle, 30.0);
        close(angle(hexagonal, "(1 1 0)", "[1 1 0]").angle, 0.0);
        // The normal of (0 0 1) is off c by β − 90°.
        let monoclinic = [5.0, 6.0, 7.0, 90.0, 100.0, 90.0];
        close(angle(monoclinic, "(0 0 1)", "[0 0 1]").angle, 10.0);
        assert!(angles(CUBIC, &["1 1 1".into(), "[1 0 0]".into()]).is_err());
        assert!(angles(CUBIC, &["(0 0 0)".into(), "[1 0 0]".into()]).is_err());
    }

    /// The primitive cell of a face-centred cubic one.
    #[test]
    fn a_change_of_axes_keeps_what_does_not_depend_on_them() {
        let axes = [[0.0, 0.5, 0.5], [0.5, 0.0, 0.5], [0.5, 0.5, 0.0]];
        let (hkl, point) = ([1.0, 1.0, 1.0], [0.75, 0.5, 0.25]);
        let origin = [0.25; 3];
        let own = transform(CUBIC, &axes, origin, [&[hkl], &[point], &[point]]).unwrap();
        for i in 0..3 {
            close(own.cell[i], 5.0 * 0.5_f64.sqrt());
            close(own.cell[i + 3], 60.0);
        }
        close(own.volume_ratio, 0.25);
        assert_eq!(own.hkl[0][1], [1.0, 1.0, 1.0]);
        close(dot(own.hkl[0][1], own.directions[0][1]), dot(hkl, point));
        close(
            length(&metric(own.cell).unwrap(), own.directions[0][1]),
            length(&metric(CUBIC).unwrap(), point),
        );
        let back = [0, 1, 2].map(|i| -> f64 {
            origin[i]
                + (0..3)
                    .map(|j| axes[j][i] * own.points[0][1][j])
                    .sum::<f64>()
        });
        for i in 0..3 {
            close(back[i], point[i]);
        }
        assert!(transform(CUBIC, &[[1.0; 3]; 3], origin, [&[], &[], &[]]).is_err());
    }

    #[test]
    fn distances_angles_and_torsions() {
        let at = |x: f64, y: f64, z: f64| [x / 5.0, y / 5.0, z / 5.0];
        let four = [
            at(1.0, 0.0, 0.0),
            at(0.0, 0.0, 0.0),
            at(0.0, 0.0, 2.0),
            at(0.0, 1.0, 2.0),
        ];
        // From the second to the third one looks along +z and sees x turn to y clockwise.
        let own = points(CUBIC, None, &four).unwrap();
        close(own.torsion.unwrap(), 90.0);
        close(own.distances[1], 2.0);
        let mirrored = four.map(|[x, y, z]| [x, -y, z]);
        close(
            points(CUBIC, None, &mirrored).unwrap().torsion.unwrap(),
            -90.0,
        );
        let mut other = four;
        other[3] = at(-1.0, 1.0, 2.0);
        close(points(CUBIC, None, &other).unwrap().torsion.unwrap(), 135.0);
        close(
            points(CUBIC, None, &four[..3]).unwrap().angle.unwrap(),
            90.0,
        );
        let line = [four[1], four[2], at(0.0, 0.0, 3.0), four[0]];
        assert!(points(CUBIC, None, &line).is_err());
        assert!(points(CUBIC, None, &four[..1]).is_err());
    }

    #[test]
    fn the_nearest_equivalents() {
        // Fluorite: eight F about Ca at √3/4 a; twelve Ca about Ca at a/√2.
        let own = |a, b| {
            let own = points(CUBIC, Some("F m -3 m"), &[a, b]).unwrap();
            own.nearest.unwrap()
        };
        let (ca, f) = ([0.0; 3], [0.75, 0.75, 0.25]);
        let found = own(ca, f);
        close(found.distance, 5.0 * 0.75_f64.sqrt() / 2.0);
        assert_eq!(found.count, 8);
        let found = own(ca, [1.0; 3]);
        close(found.distance, 5.0 * 0.5_f64.sqrt());
        assert_eq!(found.count, 12);
        // A cell so skew that the nearest lattice point is three steps along a.
        let skew = [1.0, 10.0, 10.0, 90.0, 90.0, 162.0];
        let found = points(skew, Some("P 1"), &[[0.0; 3], [0.5, 0.5, 0.0]]).unwrap();
        let metric = metric(skew).unwrap();
        let brute = (-40..40).map(|n| length(&metric, [f64::from(n) + 0.5, 0.5, 0.0]));
        let brute = brute.fold(f64::INFINITY, f64::min);
        close(found.nearest.unwrap().distance, brute);
    }
}
