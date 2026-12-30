//! The body that the faces of a crystal close in.

use std::collections::BTreeSet;
use std::fmt::{Result as Written, Write};
use std::path::PathBuf;

use crate::io::cif::{name, tables, with_esd, words};
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};

use crate::crystal::geometry::whole;
use crate::crystal::input;
use crate::crystal::lattice::{Hkl, Vector, inverse, metric, of_cell, times, transposed};
use crate::crystal::positions::{Frame, axes};
use crate::crystal::{CrystalError, refuse};

const MOST: usize = 120;
/// Of the largest distance of a face: an open body reaches further.
const FAR: f64 = 1.0e3;
const NEAR: f64 = 1.0e-9;

#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct AskFaces {
    /// a b c α β γ, Å and degrees; left out, that of a CIF.
    #[serde(default)]
    pub cell: Option<[f64; 6]>,
    /// Every face stands for its form: all that the rotations of this group make of it.
    #[serde(default)]
    pub group: Option<String>,
    /// `h k l distance`, in mm from a point inside to the face.
    #[serde(default)]
    pub faces: Vec<String>,
    /// More of them: a text with one in a line, or a CIF that lists the faces of its crystal.
    #[serde(default)]
    pub file: Option<PathBuf>,
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Face {
    pub hkl: Hkl,
    /// mm
    pub distance: f64,
    /// mm²; 0 for one that the others cut off.
    pub area: f64,
    /// In turn, mm: X along a, Z along c*.
    pub corners: Vec<Vector>,
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Habit {
    pub faces: Vec<Face>,
    /// mm³
    pub volume: f64,
    /// mm²
    pub surface: f64,
    /// Between the two corners furthest apart, mm.
    pub longest: f64,
    /// Between the closest two parallel planes with the body between them, mm.
    pub thinnest: f64,
    /// Of the sphere with this volume, mm.
    pub radius: f64,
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

fn along(from: Vector, by: f64, way: Vector) -> Vector {
    std::array::from_fn(|i| from[i] + by * way[i])
}

fn long(v: Vector) -> f64 {
    dot(v, v).sqrt()
}

fn unit(v: Vector) -> Vector {
    let by = long(v);
    v.map(|own| own / by)
}

fn between(a: Vector, b: Vector) -> f64 {
    long(along(a, -1.0, b))
}

struct Listed {
    cell: Option<[f64; 6]>,
    faces: Vec<[f64; 4]>,
}

fn of_cif(text: &str) -> Result<Listed, String> {
    let words = words(text);
    let one = |asked: &str| {
        let at = (words.iter()).position(|own| name(own).as_deref() == Some(asked))?;
        Some(with_esd(words.get(at + 1)?.1)?[0])
    };
    let constants = [
        "_cell_length_a",
        "_cell_length_b",
        "_cell_length_c",
        "_cell_angle_alpha",
        "_cell_angle_beta",
        "_cell_angle_gamma",
    ];
    let cell: Option<Vec<f64>> = constants.into_iter().map(one).collect();
    let columns = [
        "_exptl_crystal_face_index_h",
        "_exptl_crystal_face_index_k",
        "_exptl_crystal_face_index_l",
        "_exptl_crystal_face_perp_dist",
    ];
    let mut faces = Vec::new();
    for table in tables(&words) {
        let places = columns.map(|own| table.names.iter().position(|name| name == own));
        let [Some(h), Some(k), Some(l), Some(distance)] = places else {
            continue;
        };
        for row in table.body.chunks_exact(table.names.len()) {
            let own = [h, k, l, distance].map(|at| with_esd(row[at].1).map(|own| own[0]));
            let [Some(h), Some(k), Some(l), Some(distance)] = own else {
                return Err("a face of the CIF has no h, k, l and distance".into());
            };
            faces.push([h, k, l, distance]);
        }
    }
    if faces.is_empty() {
        return Err("the CIF lists no faces with their distances".into());
    }
    Ok(Listed {
        cell: cell.and_then(|own| own.try_into().ok()),
        faces,
    })
}

fn of_text(text: &str) -> Result<Listed, String> {
    let is_cif = |line: &str| line.trim_start().to_ascii_lowercase().starts_with("data_");
    if text.lines().any(is_cif) {
        return of_cif(text);
    }
    let lines = text
        .lines()
        .map(|line| line.split('#').next().unwrap_or(""));
    let lines = lines.filter(|line| !line.trim().is_empty());
    Ok(Listed {
        cell: None,
        faces: lines.map(input::numbers).collect::<Result<_, _>>()?,
    })
}

/// What is left of the plane `at` between the others, its corners in turn.
fn left(planes: &[(Vector, f64)], at: usize, size: f64) -> Vec<Vector> {
    let (normal, distance) = planes[at];
    let least = (0..3).min_by(|&i, &j| normal[i].abs().total_cmp(&normal[j].abs()));
    let mut aside = [0.0; 3];
    aside[least.expect("three axes")] = 1.0;
    let u = unit(cross(normal, aside));
    let v = cross(normal, u);
    let middle = normal.map(|own| own * distance);
    let reach = 10.0 * FAR * size;
    let signs = [[1.0, 1.0], [-1.0, 1.0], [-1.0, -1.0], [1.0, -1.0]];
    let mut corners: Vec<Vector> = signs
        .map(|[a, b]| along(along(middle, a * reach, u), b * reach, v))
        .into();
    for (_, &(other, limit)) in planes.iter().enumerate().filter(|(i, _)| *i != at) {
        let mut kept: Vec<Vector> = Vec::with_capacity(corners.len() + 1);
        let mut keep = |own: Vector| {
            if (kept.last()).is_none_or(|last| between(*last, own) > NEAR * size) {
                kept.push(own);
            }
        };
        for (i, &from) in corners.iter().enumerate() {
            let to = corners[(i + 1) % corners.len()];
            let [here, there] = [from, to].map(|own| dot(other, own) - limit);
            if here <= 0.0 {
                keep(from);
            }
            if (here < 0.0 && there > 0.0) || (here > 0.0 && there < 0.0) {
                keep(along(from, here / (here - there), along(to, -1.0, from)));
            }
        }
        while kept.len() > 1 && between(kept[0], kept[kept.len() - 1]) <= NEAR * size {
            kept.pop();
        }
        corners = kept;
        if corners.len() < 3 {
            return Vec::new();
        }
    }
    corners
}

fn area(corners: &[Vector], normal: Vector) -> f64 {
    let Some((&first, rest)) = corners.split_first() else {
        return 0.0;
    };
    let parts = rest.windows(2).map(|pair| {
        let [a, b] = [pair[0], pair[1]].map(|own| along(own, -1.0, first));
        0.5 * dot(cross(a, b), normal)
    });
    parts.sum()
}

/// The least width of a body is across one of its faces or across two of its edges.
fn thinnest(faces: &[Face], normals: &[Vector]) -> f64 {
    let mut points: Vec<Vector> = Vec::new();
    let mut edges: Vec<Vector> = Vec::new();
    for own in faces {
        for (i, &corner) in own.corners.iter().enumerate() {
            let next = own.corners[(i + 1) % own.corners.len()];
            let edge = unit(along(next, -1.0, corner));
            if points.iter().all(|own| between(*own, corner) > NEAR) {
                points.push(corner);
            }
            if edges.iter().all(|own| long(cross(*own, edge)) > NEAR) {
                edges.push(edge);
            }
        }
    }
    let pairs = edges.iter().enumerate().flat_map(|(i, a)| {
        let crossed = edges[..i].iter().map(|b| cross(*a, *b));
        crossed.filter(|own| long(*own) > NEAR).map(unit)
    });
    let width = |way: Vector| {
        let places = points.iter().map(|own| dot(*own, way));
        let ends = places.fold([f64::INFINITY, f64::NEG_INFINITY], |[a, b], own| {
            [a.min(own), b.max(own)]
        });
        ends[1] - ends[0]
    };
    (normals.iter().copied().chain(pairs))
        .map(width)
        .fold(f64::INFINITY, f64::min)
}

pub fn faces(asked: &AskFaces) -> Result<Habit, CrystalError> {
    let own: Result<Vec<[f64; 4]>, _> = asked.faces.iter().map(|own| input::numbers(own)).collect();
    let mut listed = own.or_else(refuse)?;
    let mut cell = asked.cell;
    if let Some(file) = &asked.file {
        let text = crate::io::text(file).map_err(|error| error.to_string());
        let found = text.and_then(|text| of_text(&text));
        let found = found.or_else(|why| refuse(format!("{}: {why}", file.display())))?;
        listed.extend(found.faces);
        cell = cell.or(found.cell);
    }
    let Some(cell) = cell else {
        return refuse("faces need the cell a b c α β γ");
    };
    let axes = axes(cell, Frame::A)?;
    let mut rotations = BTreeSet::new();
    match &asked.group {
        Some(group) => {
            let (_, group) = of_cell(group, &metric(cell)?)?;
            rotations.extend(group.operations().iter().map(|own| own.rotation()));
        }
        None => {
            rotations.insert([[1, 0, 0], [0, 1, 0], [0, 0, 1]]);
        }
    }
    let to_plane = transposed(&inverse(&axes));
    let mut found: Vec<(Hkl, Vector, f64)> = Vec::new();
    for [h, k, l, distance] in listed {
        let hkl = whole([h, k, l]).filter(|own| *own != [0; 3] && distance > 0.0);
        let Some(hkl) = hkl else {
            return refuse(format!(
                "{h} {k} {l} {distance}: a face has h k l and a distance above 0 mm"
            ));
        };
        for rotation in &rotations {
            let own: Hkl =
                std::array::from_fn(|j| (0..3).map(|i| hkl[i] * rotation[i][j]).sum::<i32>());
            let normal = unit(times(&to_plane, own.map(f64::from)));
            let same = found.iter().find(|own| between(own.1, normal) < 1.0e-7);
            match same {
                None => found.push((own, normal, distance)),
                Some(other) if other.2 == distance => {}
                Some(_) => {
                    let [h, k, l] = own;
                    return refuse(format!("the face ({h} {k} {l}) has two distances"));
                }
            }
        }
    }
    if found.len() > MOST {
        return refuse(format!("{} faces are more than {MOST}", found.len()));
    }
    let size = found.iter().map(|own| own.2).fold(0.0, f64::max);
    let planes: Vec<_> = found.iter().map(|own| (own.1, own.2)).collect();
    let mut faces = Vec::new();
    for (at, &(hkl, normal, distance)) in found.iter().enumerate() {
        let mut corners = left(&planes, at, size);
        let mut area = area(&corners, normal);
        if area <= NEAR * size * size {
            (corners, area) = (Vec::new(), 0.0);
        }
        faces.push(Face {
            hkl,
            distance,
            area,
            corners,
        });
    }
    let corners: Vec<Vector> = faces.iter().flat_map(|own| own.corners.clone()).collect();
    if corners.is_empty() || corners.iter().any(|own| long(*own) > FAR * size) {
        return refuse("these faces do not close the crystal in: some side is open");
    }
    let volume = faces.iter().map(|own| own.area * own.distance).sum::<f64>() / 3.0;
    let apart = (corners.iter().enumerate())
        .flat_map(|(i, a)| corners[..i].iter().map(|b| between(*a, *b)));
    let normals: Vec<Vector> = planes.iter().map(|own| own.0).collect();
    Ok(Habit {
        volume,
        surface: faces.iter().map(|own| own.area).sum(),
        longest: apart.fold(0.0, f64::max),
        thinnest: thinnest(&faces, &normals),
        radius: (0.75 * volume / std::f64::consts::PI).cbrt(),
        faces,
    })
}

impl Habit {
    pub(crate) fn write(&self, text: &mut String) -> Written {
        writeln!(text, "   h   k   l   distance, mm   area, mm²  corners")?;
        for own in &self.faces {
            let [h, k, l] = own.hkl;
            write!(text, "{h:>4}{k:>4}{l:>4}   {:>12.4}", own.distance)?;
            match own.corners.len() {
                0 => writeln!(text, "   cut off by the others")?,
                count => writeln!(text, "   {:>9.6}  {count:>7}", own.area)?,
            }
        }
        writeln!(text, "\nvolume   {:.9} mm³", self.volume)?;
        writeln!(text, "surface  {:.6} mm²", self.surface)?;
        writeln!(text, "longest  {:.4} mm between two corners", self.longest)?;
        writeln!(text, "thinnest {:.4} mm", self.thinnest)?;
        writeln!(text, "sphere of this volume: radius {:.4} mm", self.radius)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const CUBE: [f64; 6] = [5.0, 5.0, 5.0, 90.0, 90.0, 90.0];

    fn asked(cell: [f64; 6], group: Option<&str>, faces: &[&str]) -> AskFaces {
        AskFaces {
            cell: Some(cell),
            group: group.map(str::to_owned),
            faces: faces.iter().map(|own| (*own).to_owned()).collect(),
            file: None,
        }
    }

    fn near(a: f64, b: f64) {
        assert!((a - b).abs() < 1.0e-9 * b.abs().max(1.0), "{a} {b}");
    }

    #[test]
    fn forms_close_in_a_cube_an_octahedron_and_a_cut_cube() {
        let cube = faces(&asked(CUBE, Some("P m -3 m"), &["1 0 0 0.1"])).unwrap();
        assert_eq!(cube.faces.len(), 6);
        near(cube.volume, 0.008);
        near(cube.surface, 0.24);
        near(cube.longest, 0.2 * 3f64.sqrt());
        near(cube.thinnest, 0.2);
        let octahedron = faces(&asked(CUBE, Some("P m -3 m"), &["1 1 1 0.1"])).unwrap();
        near(octahedron.volume, 0.001 * 4.0 * 3f64.sqrt());
        near(octahedron.thinnest, 0.2);
        // The corners of a cube of edge 2 cut where x + y + z = 2: eight pyramids of 1/6.
        let distance = format!("1 1 1 {}", 0.2 / 3f64.sqrt());
        let both = faces(&asked(CUBE, Some("P m -3 m"), &["1 0 0 0.1", &distance])).unwrap();
        near(both.volume, 0.008 - 0.001 * 8.0 / 6.0);
        assert_eq!(
            both.faces
                .iter()
                .filter(|own| own.corners.len() == 3)
                .count(),
            8
        );
        let far = faces(&asked(CUBE, Some("P m -3 m"), &["1 0 0 0.1", "1 1 1 0.5"])).unwrap();
        near(far.volume, 0.008);
        assert_eq!(far.faces.iter().filter(|own| own.area == 0.0).count(), 8);
    }

    #[test]
    fn a_group_that_the_cell_cannot_have_is_refused() {
        let brick = [5.0, 6.0, 8.0, 90.0, 90.0, 90.0];
        let error = faces(&asked(brick, Some("P m -3 m"), &["1 0 0 0.1"])).unwrap_err();
        assert!(
            error.to_string().contains("symmetry of the group"),
            "{error}"
        );
    }

    #[test]
    fn faces_of_an_oblique_cell_make_a_scaled_cell() {
        let cell = [5.0, 6.0, 7.0, 80.0, 95.0, 110.0];
        let axes = axes(cell, Frame::A).unwrap();
        let volume = crate::crystal::lattice::determinant(&axes);
        let back = inverse(&axes);
        let list: Vec<String> = (0..6)
            .map(|i| {
                let mut hkl = [0; 3];
                hkl[i / 2] = [1, -1][i % 2];
                let [h, k, l] = hkl;
                format!("{h} {k} {l} {}", 0.5 / long(back[i / 2]))
            })
            .collect();
        let list: Vec<&str> = list.iter().map(String::as_str).collect();
        near(faces(&asked(cell, None, &list)).unwrap().volume, volume);
    }

    #[test]
    fn a_cif_gives_the_faces_and_the_cell() {
        let text = "data_a\n_cell_length_a 5.0(1)\n_cell_length_b 5\n_cell_length_c 5\n\
            _cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 90\nloop_\n\
            _exptl_crystal_face_index_h\n_exptl_crystal_face_index_k\n\
            _exptl_crystal_face_index_l\n_exptl_crystal_face_perp_dist\n\
            1 0 0 0.05\n-1 0 0 0.05\n";
        let found = of_text(text).unwrap();
        assert_eq!(found.cell, Some(CUBE));
        assert_eq!(found.faces[1], [-1.0, 0.0, 0.0, 0.05]);
        assert!(of_text("data_b\n_cell_length_a 5\n").is_err());
        let plain = of_text("# mine\n1 0 0 0.05 # broad\n").unwrap();
        assert_eq!(plain.faces, [[1.0, 0.0, 0.0, 0.05]]);
    }

    #[test]
    fn an_open_crystal_and_two_distances_of_a_face_are_refused() {
        let open = faces(&asked(CUBE, Some("P 4/m m m"), &["1 0 0 0.1"]));
        assert!(open.unwrap_err().to_string().contains("open"));
        let twice = faces(&asked(CUBE, None, &["1 0 0 0.1", "2 0 0 0.2"]));
        assert!(twice.unwrap_err().to_string().contains("two distances"));
        assert!(faces(&asked(CUBE, None, &["1 0 0 0"])).is_err());
        assert!(faces(&asked(CUBE, None, &[])).is_err());
    }
}
