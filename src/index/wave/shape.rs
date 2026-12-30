//! The first Brillouin zone as a body: its corners and faces, and the special points and lines in
//! one part of it that the symmetry repeats.

use serde::{Deserialize, Serialize};

use super::Kind;
use super::lattice::{Basic, Near, Space, inverted, over};
use super::letter::Letters;
use super::zone::{Stratum, Vector, strata, times};
use crate::index::{IndexError, form, refuse};

/// Vectors k that are apart by less are one.
const SAME: f64 = 1.0e-5;
/// How well a vector that is given is on a point or line.
const GIVEN: f64 = 1.0e-4;
/// Of a square in Å⁻², over itself.
const EVEN: f64 = 1.0e-6;
/// Special points lie at whole numbers of these along a line.
const STEPS: usize = 12;

/// Vectors in a*, b*, c* of the cell.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Shape {
    /// a*, b* and c* at right angles, in Å⁻¹ without 2π.
    pub axes: [[f64; 3]; 3],
    /// Å⁻³.
    pub volume: f64,
    pub corners: Vec<[f64; 3]>,
    pub faces: Vec<Face>,
    pub points: Vec<Special>,
    pub lines: Vec<Special>,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Face {
    /// The reciprocal lattice vector that the face halves.
    pub hkl: [i32; 3],
    /// Its corners in turn.
    pub ring: Vec<usize>,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Special {
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub letter: Option<String>,
    /// As `(0, u, 1/2)`.
    pub form: String,
    /// Of a point the places where lines reach it, all the same to a powder; of a line both ends.
    pub at: Vec<[f64; 3]>,
}

/// A vector k where it lies in the part of the zone that the points and lines are given of.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Mark {
    /// As it was given.
    pub k: [f64; 3],
    pub at: [f64; 3],
    pub kind: Kind,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub letter: Option<String>,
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

/// The vectors that the faces halve: with every other one, those that no other vector apart by
/// twice one of the lattice is as short as.
fn halved(space: &Space) -> Result<Vec<([i32; 3], Vector)>, IndexError> {
    let unit = |i| std::array::from_fn(|j| f64::from(u8::from(i == j)));
    let most: f64 = (0..3).map(|i| space.length(unit(i))).sum();
    let Some([h, k, l]) = form::reach(space.form, most * most) else {
        return refuse("the axes of the cell are too different for its Brillouin zone");
    };
    let mut classes: [Vec<([i32; 3], Vector, f64)>; 8] = Default::default();
    for h in -h..=h {
        for k in -k..=k {
            for l in -l..=l {
                let own = [h, k, l];
                let at = space.straight(own.map(f64::from));
                let class = own.iter().fold(0, |n, x| 2 * n + x.rem_euclid(2) as usize);
                classes[class].push((own, at, dot(at, at)));
            }
        }
    }
    let mut all = Vec::new();
    for class in &mut classes[1..] {
        class.sort_by(|a, b| a.2.total_cmp(&b.2));
        if (class.get(2)).is_none_or(|next| next.2 > class[0].2 * (1.0 + EVEN)) {
            all.extend(class[..2].iter().map(|(own, at, _)| (*own, *at)));
        }
    }
    Ok(all)
}

/// The corners at right angles, and the ring of each of the `planes`.
fn body(planes: &[([i32; 3], Vector)]) -> (Vec<Vector>, Vec<Vec<usize>>) {
    let half = |g: Vector| 0.5 * dot(g, g);
    let mut corners: Vec<Vector> = Vec::new();
    for (i, (_, a)) in planes.iter().enumerate() {
        for (j, (_, b)) in planes[..i].iter().enumerate() {
            for (_, c) in &planes[..j] {
                // Vectors that lie in a plane nearly are no corner.
                let unit = |v: Vector| v.map(|x| x / dot(v, v).sqrt());
                if dot(unit(*a), cross(unit(*b), unit(*c))).abs() < 1.0e-6 {
                    continue;
                }
                let Some(into) = inverted(&[*a, *b, *c]) else {
                    continue;
                };
                let at = over(&into, [half(*a), half(*b), half(*c)]);
                let within = |(_, g): &_| dot(at, *g) <= half(*g) * (1.0 + EVEN);
                let size = dot(at, at);
                let known = |own: &Vector| {
                    let off: Vector = std::array::from_fn(|i| own[i] - at[i]);
                    dot(off, off) < size * SAME * SAME
                };
                if planes.iter().all(within) && !corners.iter().any(known) {
                    corners.push(at);
                }
            }
        }
    }
    let rings = planes.iter().map(|(_, g)| {
        let on = |n: &usize| dot(corners[*n], *g) > half(*g) * (1.0 - 1.0e-5);
        let mut ring: Vec<usize> = (0..corners.len()).filter(on).collect();
        let Some(first) = ring.first().map(|n| corners[*n]) else {
            return ring;
        };
        let along: Vector = std::array::from_fn(|i| first[i] - 0.5 * g[i]);
        let beside = cross(*g, along).map(|x| x / dot(*g, *g).sqrt());
        let angle = |n: &usize| dot(corners[*n], beside).atan2(dot(corners[*n], along));
        ring.sort_by(|a, b| angle(a).total_cmp(&angle(b)));
        ring
    });
    let rings = rings.collect();
    (corners, rings)
}

/// The zone of a lattice with its points and lines, and where the vectors `marks` lie in it.
pub fn shape(basic: &Basic, marks: &[[f64; 3]]) -> Result<(Shape, Vec<Mark>), IndexError> {
    let space = Space::of(basic)?;
    let letters = Letters::of(&space);
    let into = inverted(&space.out)
        .ok_or_else(|| IndexError("the cell and its symmetry do not make a lattice".into()))?;
    let unit = |i| std::array::from_fn(|j| f64::from(u8::from(i == j)));
    let axes: [Vector; 3] = [0, 1, 2].map(|i| space.straight(over(&into, unit(i))));
    // From a place at right angles.
    let back = inverted(&std::array::from_fn(|i| axes.map(|axis| axis[i])))
        .ok_or_else(|| IndexError("the axes of the cell lie in a plane".into()))?;

    let planes = halved(&space)?;
    let (corners, rings) = body(&planes);
    let faces = planes.iter().zip(rings).filter(|(_, ring)| ring.len() > 2);
    let faces = faces.map(|((own, _), ring)| Face {
        hkl: space.whole(own.map(f64::from)),
        ring,
    });

    let strata = strata(&space.operations);
    let of = |kind: Kind| strata.iter().filter(move |own| own.kind() == kind);
    let name = |own: &Stratum, near: &Near| {
        let letter = letters.name(&space.operations, own, near.own);
        letter.map(str::to_owned)
    };
    // The part of the zone toward a* of all, and toward b* before c*.
    let toward: Vector = {
        let long = axes.map(|axis| dot(axis, axis).sqrt());
        std::array::from_fn(|i| {
            let parts = [1.0, 0.73, 0.41].iter().zip(&axes).zip(long);
            parts
                .map(|((part, axis), long)| part * axis[i] / long)
                .sum()
        })
    };
    let placed = |k: Vector| space.toward(k, toward);

    let mut points: Vec<Special> = Vec::new();
    for own in of(Kind::Point) {
        let near = placed(own.at());
        points.push(Special {
            letter: name(own, &near),
            form: space.form(&near, own),
            at: vec![near.k],
        });
    }
    let special: Vec<Vector> = of(Kind::Point).map(Stratum::at).collect();
    let mut lines = Vec::new();
    for own in of(Kind::Line) {
        let mut seen: Vec<Vector> = Vec::new();
        for [from, to] in pieces(&space, &planes, own, &special) {
            let middle = own.vector(&[0.5 * (from + to)]);
            if seen.iter().any(|known| space.same(*known, middle, SAME)) {
                continue;
            }
            seen.push(middle);
            let near = placed(middle);
            let ends = [from, to].map(|u| space.moved(&near, own.vector(&[u])));
            for (u, end) in [from, to].into_iter().zip(ends) {
                let k = own.vector(&[u]);
                let same = |at: &Vector| space.same(*at, k, SAME);
                let Some(n) = special.iter().position(same) else {
                    continue;
                };
                let known = |at: &Vector| (0..3).all(|i| (at[i] - end[i]).abs() < SAME);
                if !points[n].at.iter().any(known) {
                    points[n].at.push(end);
                }
            }
            lines.push(Special {
                letter: name(own, &near),
                form: space.form(&near, own),
                at: ends.to_vec(),
            });
        }
    }

    let marks = marks.iter().map(|k| {
        let inner = over(&into, *k);
        let near = placed(inner);
        let turned = || space.operations.iter().map(|m| times(m, inner));
        let on = (strata.iter()).find(|own| turned().any(|k| own.holds(k, GIVEN)));
        Mark {
            k: *k,
            at: near.k,
            kind: on.map_or(Kind::General, Stratum::kind),
            letter: on.and_then(|own| name(own, &near)),
        }
    });
    let marks = marks.collect();
    let shape = Shape {
        axes,
        volume: form::volume(space.form).recip(),
        corners: corners.iter().map(|at| over(&back, *at)).collect(),
        faces: faces.collect(),
        points,
        lines,
    };
    Ok((shape, marks))
}

/// A period of a line, from one special point or face of a zone to the next.
fn pieces(
    space: &Space,
    planes: &[([i32; 3], Vector)],
    line: &Stratum,
    special: &[Vector],
) -> Vec<[f64; 2]> {
    let at = |u: f64| line.vector(&[u]);
    let mut cuts: Vec<f64> = Vec::new();
    for n in 0..STEPS {
        let u = n as f64 / STEPS as f64;
        if special.iter().any(|own| space.same(*own, at(u), SAME)) {
            cuts.push(u);
        }
    }
    let first = cuts.first().copied().unwrap_or(0.0);
    let along = space.straight(line.along[0].map(f64::from));
    let mut u = first;
    // A line leaves the zone of one lattice point for that of the next.
    while u < first + 1.0 {
        let k = at(u + SAME);
        let shift = space.nearest(k);
        let own = space.straight(std::array::from_fn(|i| k[i] - shift[i]));
        let steps = planes.iter().filter_map(|(_, g)| {
            let speed = dot(along, *g);
            let left = 0.5 * dot(*g, *g) - dot(own, *g);
            (speed > EVEN * dot(*g, *g)).then_some(left / speed)
        });
        u += SAME + steps.fold(f64::INFINITY, f64::min).max(0.0);
        cuts.push(u);
    }
    for u in &mut cuts {
        *u = first + (*u - first).rem_euclid(1.0);
    }
    cuts.push(first + 1.0);
    cuts.sort_by(f64::total_cmp);
    cuts.dedup_by(|a, b| (*a - *b).abs() < 10.0 * SAME);
    cuts.windows(2).map(|two| [two[0], two[1]]).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    const TWO: [[i32; 3]; 3] = [[-1, 0, 0], [0, 1, 0], [0, 0, -1]];
    const FOUR: [[i32; 3]; 3] = [[0, -1, 0], [1, 0, 0], [0, 0, 1]];
    const THREE: [[i32; 3]; 3] = [[0, 0, 1], [1, 0, 0], [0, 1, 0]];
    const SIX: [[i32; 3]; 3] = [[1, -1, 0], [1, 0, 0], [0, 0, 1]];
    const DIAGONAL: [[i32; 3]; 3] = [[0, 1, 0], [1, 0, 0], [0, 0, -1]];
    const I: &[Vector] = &[[0.5; 3]];
    const F: &[Vector] = &[[0.0, 0.5, 0.5], [0.5, 0.0, 0.5], [0.5, 0.5, 0.0]];

    fn right(a: f64, b: f64, c: f64) -> [f64; 6] {
        [a, b, c, 90.0, 90.0, 90.0]
    }

    fn of(cell: [f64; 6], centrings: &[Vector], own: &[[[i32; 3]; 3]]) -> Shape {
        let basic = Basic::new(cell, centrings, own.to_vec());
        shape(&basic, &[]).unwrap().0
    }

    /// Six times the volume of the body, by tetrahedra from the middle.
    fn sixfold(own: &Shape) -> f64 {
        let at = |n: usize| -> Vector {
            let k = own.corners[n];
            std::array::from_fn(|i| (0..3).map(|j| k[j] * own.axes[j][i]).sum())
        };
        let triangles = own.faces.iter().flat_map(|face| {
            let ring = &face.ring;
            (2..ring.len()).map(move |n| [ring[0], ring[n - 1], ring[n]])
        });
        triangles
            .map(|[a, b, c]| dot(at(a), cross(at(b), at(c))).abs())
            .sum()
    }

    fn sizes(own: &Shape) -> [usize; 3] {
        let edges: usize = own.faces.iter().map(|face| face.ring.len()).sum();
        [own.faces.len(), own.corners.len(), edges / 2]
    }

    #[test]
    fn the_zones_are_the_known_bodies_and_fill_the_reciprocal_cell() {
        let hexagonal = [4.0, 4.0, 6.0, 90.0, 90.0, 120.0];
        let cubic = right(4.0, 4.0, 4.0);
        for (own, expected) in [
            (of(cubic, &[], &[FOUR, THREE]), [6, 8, 12]),
            // The rhombic dodecahedron and the truncated octahedron.
            (of(cubic, I, &[FOUR, THREE]), [12, 14, 24]),
            (of(cubic, F, &[FOUR, THREE]), [14, 24, 36]),
            (of(hexagonal, &[], &[SIX, DIAGONAL]), [8, 12, 18]),
            (
                of([4.0, 5.0, 6.3, 80.0, 75.0, 98.0], &[], &[]),
                [14, 24, 36],
            ),
            (
                of([4.0, 9.0, 6.3, 90.0, 104.0, 90.0], &[], &[TWO]),
                [8, 12, 18],
            ),
            (of(right(4.0, 4.0, 9.0), I, &[FOUR, DIAGONAL]), [14, 24, 36]),
            (of(right(4.0, 4.0, 3.0), I, &[FOUR, DIAGONAL]), [12, 18, 28]),
        ] {
            assert_eq!(sizes(&own), expected, "{own:?}");
            let filled = sixfold(&own) / 6.0;
            assert!((filled / own.volume - 1.0).abs() < 1.0e-9, "{own:?}");
        }
    }

    fn named(all: &[Special]) -> String {
        let mut names: Vec<_> = all.iter().filter_map(|own| own.letter.as_deref()).collect();
        assert_eq!(names.len(), all.len(), "{all:?}");
        names.sort_unstable();
        names.dedup();
        names.join(" ")
    }

    #[test]
    fn the_lines_lie_in_the_zone_and_meet_at_its_points() {
        let cubic = right(4.0, 4.0, 4.0);
        for (own, points, lines) in [
            (of(cubic, &[], &[FOUR, THREE]), "M R X Γ", "S T Z Δ Λ Σ"),
            (of(cubic, F, &[FOUR, THREE]), "L W X Γ", "Q S V Δ Λ Σ"),
            (
                of(right(4.0, 4.0, 9.0), I, &[FOUR, DIAGONAL]),
                "M N P X Γ",
                "F Q U W Y Δ Λ Σ",
            ),
            (
                of(right(4.0, 4.0, 3.0), I, &[FOUR, DIAGONAL]),
                "M N P X Γ",
                "Q V W Y Δ Λ Σ",
            ),
            (
                of(
                    right(4.0, 5.0, 9.0),
                    F,
                    &[TWO, [[1, 0, 0], [0, -1, 0], [0, 0, -1]]],
                ),
                "L T Y Z Γ",
                "A B C H U Δ Λ Σ",
            ),
        ] {
            assert_eq!(
                (named(&own.points).as_str(), named(&own.lines).as_str()),
                (points, lines)
            );
            let at = |k: Vector| -> Vector {
                std::array::from_fn(|i| (0..3).map(|j| k[j] * own.axes[j][i]).sum())
            };
            let ends = || {
                own.lines
                    .iter()
                    .chain(&own.points)
                    .flat_map(|line| &line.at)
            };
            for face in &own.faces {
                let g = at(face.hkl.map(f64::from));
                let within = |k: &Vector| dot(at(*k), g) < 0.5 * dot(g, g) * (1.0 + 1.0e-6);
                assert!(ends().all(within), "{own:?}");
            }
        }
    }

    #[test]
    fn a_vector_that_is_given_is_put_among_the_points_and_lines() {
        let own = Basic::new(right(4.0, 4.0, 4.0), F, vec![FOUR, THREE]);
        let given = [
            [0.0, 0.0, -1.0],
            [-0.5, 0.5, 0.5],
            [0.0, 2.3, 0.0],
            [0.1, 0.2, 0.33],
        ];
        let (_, marks) = shape(&own, &given).unwrap();
        let told: Vec<_> = marks
            .iter()
            .map(|own| (own.kind, own.letter.as_deref()))
            .collect();
        let expected = [
            (Kind::Point, Some("X")),
            (Kind::Point, Some("L")),
            (Kind::Line, Some("Δ")),
            (Kind::General, None),
        ];
        assert_eq!(told, expected);
        for (mark, at) in marks
            .iter()
            .zip([[1.0, 0.0, 0.0], [0.5; 3], [0.3, 0.0, 0.0]])
        {
            assert!(
                (0..3).all(|i| (mark.at[i] - at[i]).abs() < 1.0e-6),
                "{mark:?}"
            );
        }

        let sixfold = [4.0, 4.0, 7.0, 90.0, 90.0, 120.0];
        let own = Basic::new(sixfold, &[], vec![SIX, DIAGONAL]);
        let given = [[0.3333, 0.3333, 0.0], [0.3333, 0.3333, 0.2]];
        let (_, marks) = shape(&own, &given).unwrap();
        let letters = marks.iter().map(|own| own.letter.as_deref());
        assert_eq!(letters.collect::<Vec<_>>(), [Some("K"), Some("P")]);
    }
}
