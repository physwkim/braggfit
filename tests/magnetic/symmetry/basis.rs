use crate::symmetry::support::{
    C2C, CUBIC, FD3M, HEXAGONAL, ORTHORHOMBIC, P3M1, PNMA, cases, group,
};
use braggfit::magnetic::{Amplitudes, Complex64, Operation, Orbit, Quantity, Representation, Star};
use std::f64::consts::TAU;

const EXACT: f64 = 1.0e-9;
/// Tables give roots to the last printed figure or as expressions.
const PUBLISHED: f64 = 1.0e-6;

fn cosine(cell: [f64; 6], i: usize, j: usize) -> f64 {
    if i == j {
        1.0
    } else {
        cell[6 - i - j].to_radians().cos()
    }
}

fn product(cell: [f64; 6], a: &Amplitudes, b: &Amplitudes) -> Complex64 {
    let mut sum = Complex64::ZERO;
    for (a, b) in a.iter().zip(b) {
        for (i, a) in a.iter().enumerate() {
            for (j, b) in b.iter().enumerate() {
                sum += cosine(cell, i, j) * a.conj() * b;
            }
        }
    }
    sum
}

/// The place in the orbit, and the phase of the lattice translation from there to `position`.
fn place(orbit: &Orbit, k: [f64; 3], position: [f64; 3]) -> (usize, Complex64) {
    let found = orbit.positions.iter().enumerate().find_map(|(atom, at)| {
        let cells: [f64; 3] = std::array::from_fn(|a| (position[a] - at[a]).round());
        (0..3)
            .all(|a| (position[a] - at[a] - cells[a]).abs() < 1.0e-6)
            .then(|| {
                let turns: f64 = (0..3).map(|a| k[a] * cells[a]).sum();
                (atom, Complex64::cis(TAU * turns))
            })
    });
    found.unwrap()
}

/// Where the operation takes each atom.
fn places(orbit: &Orbit, k: [f64; 3], operation: &Operation) -> Vec<(usize, Complex64)> {
    let moved = |x: &[f64; 3]| {
        std::array::from_fn(|a| {
            let row = operation.rotation[a].iter().zip(x);
            let turned: f64 = row.map(|(&r, x)| f64::from(r) * x).sum();
            turned + operation.translation[a]
        })
    };
    let positions = orbit.positions.iter();
    positions.map(|x| place(orbit, k, moved(x))).collect()
}

/// The amplitudes after the operation, from its meaning: the moment turns as an axial vector, a
/// displacement as a polar one, and moves with its atom.
fn apply(
    quantity: Quantity,
    cell: [f64; 6],
    operation: &Operation,
    places: &[(usize, Complex64)],
    given: &Amplitudes,
) -> Amplitudes {
    let r = operation.rotation;
    let minor = |i: usize, j: usize| {
        let at = |a: usize, b: usize| r[(i + a) % 3][(j + b) % 3];
        at(1, 1) * at(2, 2) - at(1, 2) * at(2, 1)
    };
    let sign = match quantity {
        Quantity::Moment => f64::from((0..3).map(|j| r[0][j] * minor(0, j)).sum::<i32>()),
        Quantity::Displacement => 1.0,
    };
    let mut after = given.clone();
    for (&(atom, phase), moment) in places.iter().zip(given) {
        after[atom] = std::array::from_fn(|a| {
            let turned: Complex64 = (0..3)
                .map(|b| f64::from(r[a][b]) * cell[a] / cell[b] * moment[b])
                .sum();
            sign * phase * turned
        });
    }
    after
}

fn both(star: &Star) -> impl Iterator<Item = (Representation, Quantity)> {
    let all = star.representations().into_iter();
    all.flat_map(|own| {
        [
            (own.clone(), Quantity::Moment),
            (own, Quantity::Displacement),
        ]
    })
}

#[test]
fn vectors_transform_by_their_representation() {
    for (cell, generators, k) in cases() {
        let star = group(cell, generators).star(k);
        for position in [[0.0; 3], [0.5; 3], [0.12, 0.12, 0.31]] {
            let orbit = &star.orbits(position)[0];
            let places = star.little_group.iter().map(|o| places(orbit, k, o));
            let places: Vec<_> = places.collect();
            for (representation, quantity) in both(&star) {
                for vectors in star.basis_of(quantity, orbit, &representation) {
                    assert_eq!(vectors.len(), representation.dimension);
                    for (o, operation) in star.little_group.iter().enumerate() {
                        for (q, vector) in vectors.iter().enumerate() {
                            let found = apply(quantity, cell, operation, &places[o], vector);
                            let matrix = &representation.matrices[o];
                            assert_sum(&found, &vectors, &matrix[q..]);
                        }
                    }
                }
            }
        }
    }
}

/// `column` starts at the first entry of a column of the matrix, written row by row.
fn assert_sum(found: &Amplitudes, vectors: &[Amplitudes], column: &[Complex64]) {
    for (atom, found) in found.iter().enumerate() {
        for (a, found) in found.iter().enumerate() {
            let entries = column.iter().step_by(vectors.len());
            let expected: Complex64 = entries.zip(vectors).map(|(d, v)| d * v[atom][a]).sum();
            assert!((found - expected).norm() < EXACT);
        }
    }
}

#[test]
fn vectors_are_orthogonal_and_complete() {
    for (cell, generators, k) in cases() {
        let star = group(cell, generators).star(k);
        let centring = match generators {
            _ if generators == FD3M => 4,
            _ if generators.contains(&"x+1/2,y+1/2,z+1/2") => 2,
            _ => 1,
        };
        for position in [[0.0; 3], [0.12, 0.12, 0.31], [0.11, 0.23, 0.37]] {
            let orbits = star.orbits(position);
            let quantities = [Quantity::Moment, Quantity::Displacement];
            let cases = orbits.iter().take(2);
            for (orbit, quantity) in cases.flat_map(|o| quantities.map(|q| (o, q))) {
                let all: Vec<Amplitudes> = star
                    .representations()
                    .iter()
                    .flat_map(|r| star.basis_of(quantity, orbit, r))
                    .flatten()
                    .collect();
                assert_eq!(all.len() * centring, 3 * orbit.positions.len(), "{k:?}");
                for (i, first) in all.iter().enumerate() {
                    for second in &all[..i] {
                        assert!(product(cell, first, second).norm() < EXACT);
                    }
                }
            }
        }
    }
}

/// At k = 0 a shift of the whole crystal is one of the displacements, and on a centre of symmetry
/// what turns a shift over leaves a moment as it is.
#[test]
fn a_displacement_is_odd_where_a_moment_is_even() {
    let star = group(ORTHORHOMBIC, PNMA).star([0.0; 3]);
    let inversion = [[-1, 0, 0], [0, -1, 0], [0, 0, -1]];
    let inverse = star.little_group.iter();
    let inverse = inverse
        .clone()
        .position(|o| o.rotation == inversion)
        .unwrap();
    let orbits = star.orbits([0.0; 3]);
    let mut shifts = Vec::new();
    for (representation, quantity) in both(&star) {
        let found = star.basis_of(quantity, &orbits[0], &representation);
        let parity = representation.characters()[inverse].re;
        let odd = quantity == Quantity::Displacement;
        assert_eq!(found.is_empty(), (parity < 0.0) != odd);
        if odd {
            shifts.extend(found.into_iter().flatten());
        }
    }
    for axis in 0..3 {
        let mut whole = vec![[Complex64::ZERO; 3]; orbits[0].positions.len()];
        whole.iter_mut().for_each(|own| own[axis] = Complex64::ONE);
        let along = shifts.iter().map(|own| {
            product(ORTHORHOMBIC, own, &whole).norm_sqr() / product(ORTHORHOMBIC, own, own).re
        });
        let length = product(ORTHORHOMBIC, &whole, &whole).re;
        assert!((along.sum::<f64>() / length - 1.0).abs() < EXACT);
    }
}

struct Published<'a> {
    cell: [f64; 6],
    k: [f64; 3],
    atoms: &'a [[f64; 3]],
}

type Row = Vec<[Complex64; 3]>;

impl Published<'_> {
    /// For each group of vectors, the representation with that dimension that holds all of them,
    /// and how many times it occurs. The rest of the vectors do not lie in it.
    fn compare(&self, star: &Star, groups: &[(usize, Vec<Row>)]) -> Vec<(usize, usize)> {
        let orbits = star.orbits(self.atoms[0]);
        let orbit = &orbits[0];
        let representations = star.representations();
        let found = groups.iter().map(|(dimension, rows)| {
            let mut matches = Vec::new();
            for (number, representation) in representations.iter().enumerate() {
                let copies = star.basis(orbit, representation);
                let own: Vec<Row> = copies
                    .iter()
                    .flatten()
                    .map(|v| self.listed(orbit, v))
                    .collect();
                let inside = rows.iter().all(|row| self.rest(&own, row) < PUBLISHED);
                if inside && representation.dimension == *dimension {
                    matches.push((number, copies.len()));
                }
            }
            assert_eq!(matches.len(), 1);
            matches[0]
        });
        let found: Vec<_> = found.collect();
        for (i, (number, _)) in found.iter().enumerate() {
            assert!(found[..i].iter().all(|(other, _)| other != number));
        }
        found
    }

    /// Our amplitudes at the published positions, which may be in other cells.
    fn listed(&self, orbit: &Orbit, vector: &Amplitudes) -> Row {
        let amplitude = |&at: &[f64; 3]| {
            let (atom, phase) = place(orbit, self.k, at);
            vector[atom].map(|c| c * phase.conj())
        };
        self.atoms.iter().map(amplitude).collect()
    }

    /// The length of what `row` has outside the space of the orthogonal vectors `own`.
    fn rest(&self, own: &[Row], row: &Row) -> f64 {
        let mut rest = row.clone();
        for vector in own {
            let part = product(self.cell, vector, row) / product(self.cell, vector, vector);
            for (rest, v) in rest.iter_mut().flatten().zip(vector.iter().flatten()) {
                *rest -= part * v;
            }
        }
        product(self.cell, &rest, &rest).re.sqrt()
    }

    fn rank(&self, rows: &[Row]) -> usize {
        let mut independent: Vec<Row> = Vec::new();
        for row in rows {
            let mut rest = row.clone();
            for vector in &independent {
                let part = product(self.cell, vector, &rest) / product(self.cell, vector, vector);
                for (rest, v) in rest.iter_mut().flatten().zip(vector.iter().flatten()) {
                    *rest -= part * v;
                }
            }
            if product(self.cell, &rest, &rest).re > PUBLISHED {
                independent.push(rest);
            }
        }
        independent.len()
    }
}

fn real(rows: &[&[[f64; 3]]]) -> Vec<Row> {
    let row = |row: &&[[f64; 3]]| row.iter().map(|m| m.map(Complex64::from)).collect();
    rows.iter().map(row).collect()
}

/// k = 0: M[N(CN)2]2 in Pnnm, table 1 of [Wills, cond-mat/0109391].
///
/// [Wills, cond-mat/0109391]: https://arxiv.org/abs/cond-mat/0109391
#[test]
fn a_published_table_for_the_centre_of_the_zone() {
    let cell = [6.1, 7.3, 7.5, 90.0, 90.0, 90.0];
    let pnnm = ["-x,-y,z", "-x+1/2,y+1/2,-z+1/2", "-x,-y,-z"];
    let k = [0.0; 3];
    let atoms = &[[0.0; 3], [0.5; 3]];
    let published = Published { cell, k, atoms };
    let [x, y, z] = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    let minus = |v: [f64; 3]| v.map(|c| -c);
    let groups = [
        (1, real(&[&[z, minus(z)]])),
        (1, real(&[&[x, x], &[y, minus(y)]])),
        (1, real(&[&[x, minus(x)], &[y, y]])),
        (1, real(&[&[z, z]])),
    ];
    let found = published.compare(&group(cell, &pnnm).star(k), &groups);
    let times: Vec<usize> = found.iter().map(|f| f.1).collect();
    assert_eq!(times, [1, 2, 2, 1]);
}

/// k = (0 0 1/2): YCu3(OH)6Cl3 in P-3m1, table II of [Zorko et al., 1907.07489], with a
/// representation of two dimensions and complex vectors.
///
/// [Zorko et al., 1907.07489]: https://arxiv.org/abs/1907.07489
#[test]
fn a_published_table_with_complex_vectors_on_the_zone_boundary() {
    let k = [0.0, 0.0, 0.5];
    let half = 0.5;
    let atoms = &[[half; 3], [-half, 0.0, half], [0.0, -half, half]];
    let cell = HEXAGONAL;
    let published = Published { cell, k, atoms };
    let third = 3.0_f64.sqrt().recip();
    let root = 0.75_f64.sqrt();
    let c = Complex64::new;
    let [o, i] = [Complex64::ZERO, Complex64::ONE];
    let [pp, pm, mp, mm] = [
        c(half, root),
        c(half, -root),
        c(-half, root),
        c(-half, -root),
    ];
    let second = real(&[
        &[
            [third, -third, 0.0],
            [third, 2.0 * third, 0.0],
            [-2.0 * third, -third, 0.0],
        ],
        &[[0.0, 0.0, 1.0]; 3],
    ]);
    let fourth = real(&[&[[1.0, 1.0, 0.0], [-1.0, 0.0, 0.0], [0.0, -1.0, 0.0]]]);
    let fifth = vec![
        vec![[i, o, o], [o, mm, o], [pm, pm, o]],
        vec![[o, i, o], [pp, pp, o], [mp, o, o]],
        vec![[o, o, i], [o, o, mm], [o, o, mp]],
        vec![[o, -i, o], [mp, mp, o], [pp, o, o]],
        vec![[-i, o, o], [o, pm, o], [mm, mm, o]],
        vec![[o, o, i], [o, o, mp], [o, o, mm]],
    ];
    assert_eq!(published.rank(&fifth), 6);
    let groups = [(1, second), (1, fourth), (2, fifth)];
    let found = published.compare(&group(cell, P3M1).star(k), &groups);
    let times: Vec<usize> = found.iter().map(|f| f.1).collect();
    assert_eq!(times, [2, 1, 3]);
}

/// k = (0 1/2 1/2): Cs2CoCl4 in Pnma, appendix of [Kenzelmann et al., cond-mat/0203070]. Two
/// representations of two dimensions; atoms 1 and 2 of a pair have their components related as
/// given, and each pair has its own.
///
/// [Kenzelmann et al., cond-mat/0203070]: https://arxiv.org/abs/cond-mat/0203070
#[test]
fn a_published_result_where_the_representations_are_projective() {
    let k = [0.0, 0.5, 0.5];
    let star = group(ORTHORHOMBIC, PNMA).star(k);
    let place = [0.235, 0.25, 0.42];
    let orbits = star.orbits(place);
    assert_eq!(orbits.len(), 1);
    let screw = star
        .little_group
        .iter()
        .find(|o| o.rotation == [[1, 0, 0], [0, -1, 0], [0, 0, -1]])
        .unwrap();
    let places = places(&orbits[0], k, screw);
    for representation in star.representations() {
        let copies = star.basis(&orbits[0], &representation);
        assert_eq!(copies.len(), 3);
        // The screw axis is a number ±1 times a phase, so it ties the atoms of a pair.
        let vectors: Vec<Amplitudes> = copies.into_iter().flatten().collect();
        let of_screw = apply(Quantity::Moment, ORTHORHOMBIC, screw, &places, &vectors[0]);
        let ratio = product(ORTHORHOMBIC, &vectors[0], &of_screw)
            / product(ORTHORHOMBIC, &vectors[0], &vectors[0]);
        assert!((ratio.norm() - 1.0).abs() < EXACT);
        for vector in &vectors {
            let turned = apply(Quantity::Moment, ORTHORHOMBIC, screw, &places, vector);
            for (turned, given) in turned.iter().flatten().zip(vector.iter().flatten()) {
                assert!((turned - ratio * given).norm() < EXACT);
            }
        }
    }
}

/// k = (1/2 1/2 1/2), one of four arms: Gd2Ti2O7 in Fd-3m, table I of [Champion et al.,
/// cond-mat/0105043]. The table also has ψ2 = (-1 -1 0), which is not in the plane across (1 1 1)
/// as its text says, and ψ7 and ψ8, which are not orthogonal to ψ4 and ψ5 of another
/// representation as they must be; they are left out as misprints. Its text gives atoms 3 and 4 in the
/// other order, but the threefold axis takes (1 1 0) on atom 2 to (0 1 1) at (1/2 3/4 1/4).
///
/// [Champion et al., cond-mat/0105043]: https://arxiv.org/abs/cond-mat/0105043
#[test]
fn a_published_table_for_one_of_four_arms() {
    let k = [0.5; 3];
    let cell = CUBIC;
    let star = group(cell, FD3M).star(k);
    assert_eq!(star.arms.len(), 4);
    let alone = Published {
        cell,
        k,
        atoms: &[[0.0; 3]],
    };
    let groups = [
        (1, real(&[&[[1.0, 1.0, 1.0]]])),
        (2, real(&[&[[1.0, 1.0, -2.0]]])),
    ];
    let found = alone.compare(&star, &groups);
    assert_eq!((found[0].1, found[1].1), (1, 1));

    let triangle = Published {
        cell,
        k,
        atoms: &[[0.75, 0.25, 0.5], [0.5, 0.75, 0.25], [0.25, 0.5, 0.75]],
    };
    let [x, y, z] = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    let groups = [
        (
            1,
            real(&[
                &[[1.0, 1.0, 0.0], [0.0, 1.0, 1.0], [1.0, 0.0, 1.0]],
                &[z, x, y],
            ]),
        ),
        (
            1,
            real(&[&[[1.0, -1.0, 0.0], [0.0, 1.0, -1.0], [-1.0, 0.0, 1.0]]]),
        ),
        (2, real(&[&[[0.0; 3], [0.0, -1.0, 1.0], [-1.0, 0.0, 1.0]]])),
    ];
    let found = triangle.compare(&star, &groups);
    let times: Vec<usize> = found.iter().map(|f| f.1).collect();
    assert_eq!(times, [2, 1, 3]);
}

/// Ca3CuNi2(PO4)4, C2/c with two arms: arXiv:0709.2250. The text gives the sites of the first
/// primitive cell and says that Ni and Cu of an arm are parallel there, those of the other arm
/// turned about b. This fixes every sign. Table III says the same if its Ni21 is read at
/// −z + 3/2 (−z + 3/4 is not in the group) and its Ni22 at x, in the cell of the caption.
///
/// The table has moments along a, b and c. Ours are perpendicular and mix a with c, so the test
/// is how the moment of every atom follows from that of the first.
#[test]
fn both_arms_of_ca3cuni2po44() {
    let cell = [17.7, 4.8, 17.8, 90.0, 123.8, 90.0];
    let star = group(cell, C2C).star([0.5, 0.5, 0.0]);
    let twofold = Operation::parse("-x,y,-z+1/2").unwrap();
    let k = star.arms[0].k;
    let other = [-0.5, 0.5, 0.0];
    let odd = star.representations().into_iter().find(|r| {
        let centre = star
            .little_group
            .iter()
            .position(|o| o.rotation[0][0] == -1);
        r.characters()[centre.unwrap()].re < 0.0
    });
    let odd = odd.unwrap();

    let [x, y, z] = [0.62065, 0.53530, 0.96795];
    let nickel = (
        vec![[x, y, z], [-x, 1.0 - y, 1.0 - z]],
        vec![[-x, y, 1.5 - z], [x, 1.0 - y, z - 0.5]],
    );
    let copper = (vec![[0.0, 0.5, 0.0]], vec![[0.0, 0.5, 0.5]]);
    for (own, turned) in [nickel, copper] {
        let orbit = &star.orbits(own[0])[0];
        let copies = star.basis(orbit, &odd);
        assert_eq!(copies.len(), 3);
        for copy in &copies {
            let same = |orbit: &Orbit, amplitudes: &Amplitudes, k, at, expected: [Complex64; 3]| {
                let (atom, phase) = place(orbit, k, at);
                for (found, expected) in amplitudes[atom].iter().zip(expected) {
                    assert!((found * phase - expected).norm() < PUBLISHED, "{at:?}");
                }
            };
            let first = copy[0][0];
            for &at in &own {
                same(orbit, &copy[0], k, at, first);
            }
            let (moved, image) = star.image(&twofold, orbit, &copy[0]);
            for &at in &turned {
                same(&moved, &image, other, at, [-first[0], first[1], -first[2]]);
            }
        }
    }
}

/// The order and the cells of the atoms change nothing of the moments that are possible.
#[test]
fn sublattices_can_be_listed() {
    for (cell, generators, k) in cases() {
        let star = group(cell, generators).star(k);
        let position = [0.13, 0.27, 0.41];
        let plain = star.orbits(position);
        let mut listed: Vec<[f64; 3]> = plain
            .iter()
            .flat_map(|orbit| orbit.positions.clone())
            .collect();
        listed.reverse();
        listed.truncate(listed.len().div_ceil(2));
        for place in &mut listed {
            *place = [place[0] + 1.0, place[1] - 2.0, place[2]];
        }
        let orbits = star.orbits_from(position, &listed).unwrap();
        assert_eq!(orbits.len(), plain.len());
        let first = orbits.iter().flat_map(|orbit| &orbit.positions);
        assert_eq!(
            first.clone().count(),
            plain.iter().map(|o| o.positions.len()).sum::<usize>()
        );
        for place in &listed {
            assert!(
                first
                    .clone()
                    .any(|p| (0..3).all(|a| (p[a] - place[a]).abs() < 1.0e-9))
            );
        }
        for orbit in &orbits {
            for (image, place) in orbit.images.iter().zip(&orbit.positions) {
                for ((row, shift), at) in image.rotation.iter().zip(image.translation).zip(place) {
                    let turned: f64 = row
                        .iter()
                        .zip(position)
                        .map(|(&r, x)| f64::from(r) * x)
                        .sum();
                    assert!((turned + shift - at).abs() < 1.0e-9);
                }
            }
        }
        for one in star.representations() {
            for orbit in &orbits {
                let same = plain.iter().find(|o| {
                    let close = |p: &[f64; 3]| {
                        (0..3).all(|a| {
                            let shift = p[a] - orbit.positions[0][a];
                            (shift - shift.round()).abs() < 1.0e-6
                        })
                    };
                    o.positions.iter().any(close)
                });
                let same = same.unwrap();
                let vectors: Vec<_> = star.basis(same, &one).into_iter().flatten().collect();
                let found: Vec<_> = star.basis(orbit, &one).into_iter().flatten().collect();
                assert_eq!(found.len(), vectors.len());
                for vector in found {
                    // In the order and the cells of `same`.
                    let mut there = vec![[Complex64::ZERO; 3]; vector.len()];
                    for (at, amplitude) in orbit.positions.iter().zip(&vector) {
                        let (atom, phase) = place(same, k, *at);
                        there[atom] = amplitude.map(|c| phase * c);
                    }
                    let parts = vectors.iter().map(|known| {
                        product(cell, known, &there).norm_sqr() / product(cell, known, known).re
                    });
                    let whole = product(cell, &there, &there).re;
                    assert!((parts.sum::<f64>() / whole - 1.0).abs() < EXACT);
                }
            }
        }
        assert!(star.orbits_from(position, &[[0.0; 3]]).is_err());
        assert!(star.orbits_from(position, &[position, position]).is_err());
    }
}
