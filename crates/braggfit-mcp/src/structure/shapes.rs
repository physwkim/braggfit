//! Ellipsoids of displacement, polyhedra and the curves that moments go along.

use std::f64::consts::TAU;

use braggfit_project::arrows::Arrow;

use super::{cross, distance, dot};

type Vector = [f64; 3];

/// Half of a Gaussian distribution in three dimensions is within this many deviations of it.
pub(super) const HALF: f64 = 1.538_172;
/// Å
const FLAT: f64 = 1.0e-3;
/// Finding the faces takes the fourth power of it.
const MOST_CORNERS: usize = 24;
const PARTS: usize = 48;
const SAME: f64 = 1.0e-6;

/// Eigenvalues with eigenvectors of length 1, by Jacobi's rotations.
fn principal(mut m: [Vector; 3]) -> [(f64, Vector); 3] {
    let mut axes = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    let size: f64 = m.iter().flatten().map(|own| own.abs()).sum();
    for _ in 0..50 {
        for (p, q) in [(0, 1), (0, 2), (1, 2)] {
            if m[p][q].abs() <= 1.0e-15 * size {
                continue;
            }
            let angle = 0.5 * (2.0 * m[p][q]).atan2(m[q][q] - m[p][p]);
            let (sin, cos) = angle.sin_cos();
            for row in &mut m {
                (row[p], row[q]) = (cos * row[p] - sin * row[q], sin * row[p] + cos * row[q]);
            }
            for i in 0..3 {
                let (one, two) = (m[p][i], m[q][i]);
                (m[p][i], m[q][i]) = (cos * one - sin * two, sin * one + cos * two);
                let (one, two) = (axes[p][i], axes[q][i]);
                (axes[p][i], axes[q][i]) = (cos * one - sin * two, sin * one + cos * two);
            }
        }
    }
    [0, 1, 2].map(|i| (m[i][i], axes[i]))
}

/// Half axes in Å of what holds the atom half of the time; `None` if U is not positive in each
/// direction. `u` is 11, 22, 33, 23, 13, 12 along the reciprocal axes.
pub(super) fn ellipsoid(axes: &[Vector; 3], u: [f64; 6]) -> Option<[Vector; 3]> {
    let volume = dot(axes[0], cross(axes[1], axes[2]));
    let unit: [Vector; 3] = std::array::from_fn(|i| {
        let star = cross(axes[(i + 1) % 3], axes[(i + 2) % 3]);
        let length = dot(star, star).sqrt() / volume;
        axes[i].map(|x| x * length)
    });
    let [u11, u22, u33, u23, u13, u12] = u;
    let u = [[u11, u12, u13], [u12, u22, u23], [u13, u23, u33]];
    let across = std::array::from_fn(|i| {
        std::array::from_fn(|j| {
            let each = (0..9).map(|n| unit[n / 3][i] * u[n / 3][n % 3] * unit[n % 3][j]);
            each.sum()
        })
    });
    let all = principal(across);
    all.iter().all(|(own, _)| *own > 0.0).then(|| {
        all.map(|(own, along)| {
            let half = HALF * own.sqrt();
            along.map(|x| x * half)
        })
    })
}

/// The faces of the smallest body that holds the points, each a ring of numbers of points. Of
/// points in a plane it is one. `None` for more points than a polyhedron has.
pub(super) fn faces(points: &[Vector]) -> Option<Vec<Vec<usize>>> {
    if points.len() > MOST_CORNERS {
        return None;
    }
    let mut found: Vec<Vec<usize>> = Vec::new();
    for i in 0..points.len() {
        for j in i + 1..points.len() {
            for k in j + 1..points.len() {
                if found
                    .iter()
                    .any(|face| [i, j, k].iter().all(|own| face.contains(own)))
                {
                    continue;
                }
                let to = |own: usize| [0, 1, 2].map(|x| points[own][x] - points[i][x]);
                let out = cross(to(j), to(k));
                let length = dot(out, out).sqrt();
                if length < FLAT {
                    continue;
                }
                let above = |own: usize| dot(to(own), out) / length;
                let heights: Vec<f64> = (0..points.len()).map(above).collect();
                if heights.iter().any(|own| *own > FLAT) && heights.iter().any(|own| *own < -FLAT) {
                    continue;
                }
                let mut face: Vec<usize> = (0..points.len())
                    .filter(|own| heights[*own].abs() <= FLAT)
                    .collect();
                let count = face.len() as f64;
                let middle: Vector =
                    [0, 1, 2].map(|x| face.iter().map(|own| points[*own][x]).sum::<f64>() / count);
                let one = [0, 1, 2].map(|x| points[i][x] - middle[x]);
                let two = cross(out, one).map(|x| x / length);
                let turn = |own: usize| {
                    let from = [0, 1, 2].map(|x| points[own][x] - middle[x]);
                    dot(from, two).atan2(dot(from, one))
                };
                face.sort_by(|a, b| turn(*a).total_cmp(&turn(*b)));
                found.push(face);
            }
        }
    }
    Some(found)
}

/// What the moment of an atom goes through from cell to cell, if it is a curve about an area:
/// that of a wave with its harmonics, not of waves that have nothing to do with each other.
pub(crate) fn turning(arrow: &Arrow, to_place: impl Fn(Vector) -> Vector) -> Option<Vec<Vector>> {
    let whole = |k: &Vector| k.iter().all(|x| (x - x.round()).abs() < SAME);
    let waves = arrow.waves.iter().filter(|(k, _)| !whole(k));
    let size = |k: &Vector| dot(*k, *k);
    let (base, _) = waves.min_by(|(a, _), (b, _)| size(a).total_cmp(&size(b)))?;
    if whole(&base.map(|x| 2.0 * x)) {
        return None;
    }
    let mut orders = Vec::new();
    for (k, own) in &arrow.waves {
        if whole(k) {
            orders.push((0.0, own));
            continue;
        }
        let order = (dot(*k, *base) / size(base)).round();
        if (0..3).any(|x| (k[x] - order * base[x]).abs() > SAME) {
            return None;
        }
        orders.push((order, own));
    }
    let points: Vec<Vector> = (0..PARTS)
        .map(|part| {
            let turn = TAU * part as f64 / PARTS as f64;
            to_place(std::array::from_fn(|i| {
                let each = orders.iter().map(|(order, own)| {
                    let (sin, cos) = (order * turn).sin_cos();
                    own.real[i] * cos + own.imaginary[i] * sin
                });
                each.sum()
            }))
        })
        .collect();
    let longest = points.iter().map(|own| distance(*own, points[0]));
    let longest = longest.fold(0.0, f64::max);
    let mut area = [0.0; 3];
    for (own, next) in points.iter().zip(points.iter().cycle().skip(1)) {
        let part = cross(*own, *next);
        area = [0, 1, 2].map(|x| area[x] + 0.5 * part[x]);
    }
    (dot(area, area).sqrt() > 1.0e-3 * longest * longest && longest > SAME).then_some(points)
}

#[cfg(test)]
mod tests {
    use braggfit_engine::FourierMoment;

    use super::*;

    fn lengths(half: [Vector; 3]) -> [f64; 3] {
        let mut all = half.map(|own| dot(own, own).sqrt());
        all.sort_by(f64::total_cmp);
        all
    }

    #[test]
    fn half_axes_of_an_oblique_cell_do_not_make_a_round_atom_long() {
        // For γ = 120° the U of a round atom has U12 = U11 / 2.
        let axes = [
            [3.0, 0.0, 0.0],
            [-1.5, 1.5 * 3.0_f64.sqrt(), 0.0],
            [0.0, 0.0, 5.0],
        ];
        let half = ellipsoid(&axes, [0.01, 0.01, 0.01, 0.0, 0.0, 0.005]).unwrap();
        for own in lengths(half) {
            assert!((own - 0.153_817_2).abs() < 1.0e-7, "{own}");
        }
        assert_eq!(ellipsoid(&axes, [0.01, 0.01, -0.01, 0.0, 0.0, 0.0]), None);
    }

    #[test]
    fn half_axes_lie_along_the_vibration() {
        let axes = [[4.0, 0.0, 0.0], [0.0, 4.0, 0.0], [0.0, 0.0, 4.0]];
        // 0.04 along [110], 0.01 along [1-10] and 0.09 along c.
        let half = ellipsoid(&axes, [0.025, 0.025, 0.09, 0.0, 0.0, 0.015]).unwrap();
        for (own, wanted) in lengths(half).into_iter().zip([0.1, 0.2, 0.3]) {
            assert!((own - HALF * wanted).abs() < 1.0e-9);
        }
        let middle = half
            .iter()
            .find(|own| (dot(**own, **own).sqrt() - HALF * 0.2).abs() < 1.0e-9)
            .unwrap();
        assert!((middle[0] - middle[1]).abs() < 1.0e-9 && middle[2].abs() < 1.0e-9);
    }

    #[test]
    fn a_cube_has_six_faces_of_four_corners_and_a_triangle_one() {
        let cube: Vec<Vector> = (0..8)
            .map(|i| [i & 1, i >> 1 & 1, i >> 2].map(f64::from))
            .collect();
        let found = faces(&cube).unwrap();
        assert_eq!(found.len(), 6);
        for face in &found {
            assert_eq!(face.len(), 4);
            for (own, next) in face.iter().zip(face.iter().cycle().skip(1)) {
                assert!((distance(cube[*own], cube[*next]) - 1.0).abs() < 1.0e-9);
            }
        }
        assert_eq!(faces(&cube[..3]).unwrap().len(), 1);
        assert_eq!(faces(&cube[..2]).unwrap().len(), 0);
        assert_eq!(faces(&[[0.0; 3]; 25]), None);
    }

    #[test]
    fn a_helix_goes_round_and_a_sine_wave_does_not() {
        let arrow = |waves: Vec<(Vector, [Vector; 2])>| Arrow {
            site: "A".into(),
            position: [0.0; 3],
            occupancy: 1.0,
            waves: (waves.into_iter())
                .map(|(k, [real, imaginary])| (k, FourierMoment { real, imaginary }))
                .collect(),
        };
        let (k, x, y, none) = ([0.0, 0.0, 0.2], [2.0, 0.0, 0.0], [0.0, 2.0, 0.0], [0.0; 3]);
        let own = |waves| turning(&arrow(waves), |moment| moment);
        let helix = own(vec![(k, [x, y])]).unwrap();
        assert!(helix.iter().all(|at| (dot(*at, *at) - 4.0).abs() < 1.0e-9));
        let cone = own(vec![(k, [x, y]), (none, [[0.0, 0.0, 1.0], none])]).unwrap();
        assert!(cone.iter().all(|at| (at[2] - 1.0).abs() < 1.0e-9));
        assert_eq!(own(vec![(k, [x, none])]), None);
        assert_eq!(own(vec![([0.0, 0.0, 0.5], [x, y])]), None);
        assert_eq!(own(vec![(k, [x, y]), ([0.3, 0.0, 0.0], [x, y])]), None);
    }
}
