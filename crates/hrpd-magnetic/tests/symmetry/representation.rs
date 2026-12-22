use crate::support::{CUBIC, FD3M, HEXAGONAL, IA3D, ORTHORHOMBIC, P3M1, PNMA, cases, group};
use hrpd_magnetic::{Complex64, Operation, Representation, Star};
use std::f64::consts::TAU;

const EXACT: f64 = 1.0e-9;

/// The operation of the little group that a·b is but for a lattice translation, and the phase of
/// that.
fn product(star: &Star, a: &Operation, b: &Operation) -> (usize, Complex64) {
    let rotation: [[i32; 3]; 3] = std::array::from_fn(|i| {
        std::array::from_fn(|j| (0..3).map(|m| a.rotation[i][m] * b.rotation[m][j]).sum())
    });
    let same = star
        .little_group
        .iter()
        .position(|o| o.rotation == rotation)
        .unwrap();
    let turns: f64 = (0..3)
        .map(|i| {
            let moved: f64 = (0..3)
                .map(|m| f64::from(a.rotation[i][m]) * b.translation[m])
                .sum();
            let shift = moved + a.translation[i] - star.little_group[same].translation[i];
            star.arms[0].k[i] * shift
        })
        .sum();
    (same, Complex64::cis(TAU * turns))
}

fn times(n: usize, a: &[Complex64], b: &[Complex64]) -> Vec<Complex64> {
    (0..n * n)
        .map(|at| (0..n).map(|m| a[at / n * n + m] * b[m * n + at % n]).sum())
        .collect()
}

fn assert_close(found: &[Complex64], expected: &[Complex64]) {
    for (a, b) in found.iter().zip(expected) {
        assert!((a - b).norm() < EXACT, "{a} {b}");
    }
}

#[test]
fn matrices_multiply_as_the_operations() {
    for (cell, generators, k) in cases() {
        let star = group(cell, generators).star(k);
        for one in star.representations() {
            let n = one.dimension;
            for (a, first) in star.little_group.iter().zip(&one.matrices) {
                for (b, second) in star.little_group.iter().zip(&one.matrices) {
                    let (same, phase) = product(&star, a, b);
                    let expected: Vec<_> = one.matrices[same].iter().map(|e| phase * e).collect();
                    assert_close(&times(n, first, second), &expected);
                }
                let adjoint: Vec<_> = (0..n * n)
                    .map(|at| first[at % n * n + at / n].conj())
                    .collect();
                let identity: Vec<_> = (0..n * n)
                    .map(|at| Complex64::from(f64::from(u8::from(at / n == at % n))))
                    .collect();
                assert_close(&times(n, first, &adjoint), &identity);
            }
        }
    }
}

/// With the squares of the dimensions adding up to the order, none is missing or reducible.
#[test]
fn characters_are_orthogonal_and_complete() {
    for (cell, generators, k) in cases() {
        let star = group(cell, generators).star(k);
        let all = star.representations();
        let order = star.little_group.len();
        let squares: usize = all.iter().map(|r| r.dimension.pow(2)).sum();
        assert_eq!(squares, order, "{k:?}");
        for (i, first) in all.iter().enumerate() {
            for (j, second) in all.iter().enumerate() {
                let sum: Complex64 = first
                    .characters()
                    .iter()
                    .zip(second.characters())
                    .map(|(a, b)| a.conj() * b)
                    .sum();
                let expected = if i == j { order as f64 } else { 0.0 };
                assert!((sum - expected).norm() < EXACT * order as f64);
            }
        }
    }
}

#[test]
fn dimensions_at_known_points() {
    let third = 1.0 / 3.0;
    let dimensions = |cell, generators: &[&str], k| -> Vec<usize> {
        let star = group(cell, generators).star(k);
        star.representations().iter().map(|r| r.dimension).collect()
    };
    let point_group = dimensions(CUBIC, FD3M, [0.0; 3]);
    assert_eq!(point_group, [1, 1, 1, 1, 2, 2, 3, 3, 3, 3]);
    // At X of the diamond lattice and H of the gyroid all are degenerate.
    assert_eq!(dimensions(CUBIC, FD3M, [0.0, 0.0, 1.0]), [2, 2, 2, 2]);
    assert_eq!(dimensions(CUBIC, IA3D, [0.0, 0.0, 1.0]), [2, 2, 2, 6]);
    assert_eq!(dimensions(CUBIC, FD3M, [0.5; 3]), [1, 1, 1, 1, 2, 2]);
    let turned = [third, third, 0.0];
    assert_eq!(dimensions(HEXAGONAL, P3M1, turned), [1, 1, 2]);
    assert_eq!(dimensions(ORTHORHOMBIC, PNMA, [0.5; 3]), [2, 2]);
}

/// Wave vector (0 1/2 1/2) of Pnma: [Kenzelmann et al., cond-mat/0203070], appendix.
///
/// [Kenzelmann et al., cond-mat/0203070]: https://arxiv.org/abs/cond-mat/0203070
#[test]
fn a_screw_axis_and_glide_planes_on_the_zone_boundary() {
    let star = group(ORTHORHOMBIC, PNMA).star([0.0, 0.5, 0.5]);
    let all = star.representations();
    assert_eq!(all.len(), 2);
    let screw = [[1, 0, 0], [0, -1, 0], [0, 0, -1]];
    let mut of_screw = Vec::new();
    for one in &all {
        assert_eq!(one.dimension, 2);
        for (operation, character) in star.little_group.iter().zip(one.characters()) {
            if operation.rotation == screw {
                of_screw.push(character);
            } else if *operation != star.little_group[0] {
                assert!(character.norm() < EXACT);
            }
        }
    }
    assert!((of_screw[0] + of_screw[1]).norm() < EXACT);
    assert!((of_screw[0].norm() - 2.0).abs() < EXACT);
}

#[test]
fn a_rounded_third_is_a_third() {
    let third = 1.0 / 3.0;
    let given = |c: f64| -> Vec<Representation> {
        group(HEXAGONAL, P3M1).star([c, c, 0.5]).representations()
    };
    for (a, b) in given(0.3333).iter().zip(given(third)) {
        assert_close(&a.characters(), &b.characters());
    }
}
