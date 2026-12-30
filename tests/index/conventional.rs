use braggfit::index::{Conventional, Lattice, System, conventional};

type Matrix = [[f64; 3]; 3];

/// Edges as rows, in Å.
fn vectors([a, b, c, alpha, beta, gamma]: [f64; 6]) -> Matrix {
    let [alpha, beta, gamma] = [alpha, beta, gamma].map(f64::to_radians);
    let x = beta.cos();
    let y = (alpha.cos() - beta.cos() * gamma.cos()) / gamma.sin();
    [
        [a, 0.0, 0.0],
        [b * gamma.cos(), b * gamma.sin(), 0.0],
        [c * x, c * y, c * (1.0 - x * x - y * y).sqrt()],
    ]
}

fn times(a: &Matrix, b: &Matrix) -> Matrix {
    a.map(|row| [0, 1, 2].map(|j| (0..3).map(|i| row[i] * b[i][j]).sum()))
}

fn cell(v: &Matrix) -> [f64; 6] {
    let dot = |i: usize, j: usize| (0..3).map(|n| v[i][n] * v[j][n]).sum::<f64>();
    let length = |i| dot(i, i).sqrt();
    let angle = |i, j| (dot(i, j) / length(i) / length(j)).acos().to_degrees();
    let [a, b, c] = [0, 1, 2].map(length);
    [a, b, c, angle(1, 2), angle(0, 2), angle(0, 1)]
}

fn near(one: [f64; 6], other: [f64; 6], by: f64) {
    let near = one.iter().zip(&other).all(|(a, b)| (a - b).abs() < by);
    assert!(near, "{one:?} is not {other:?}");
}

fn determinant(m: &Matrix) -> f64 {
    let [a, b, c] = m;
    a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
        + a[2] * (b[0] * c[1] - b[1] * c[0])
}

/// What is said of a cell follows from the given one.
fn follows(given: [f64; 6], own: &Conventional) {
    near(
        cell(&times(&own.axes, &vectors(given))),
        own.measured,
        1.0e-5,
    );
    assert!(determinant(&own.axes) > 0.0, "{own:?} is left-handed");
}

const ORTHORHOMBIC: [f64; 6] = [4.1, 6.3, 9.2, 90.0, 90.0, 90.0];
const HEXAGONAL: [f64; 6] = [4.7, 4.7, 13.1, 90.0, 90.0, 120.0];
const TETRAGONAL: [f64; 6] = [3.9, 3.9, 9.4, 90.0, 90.0, 90.0];
const CUBIC: [f64; 6] = [5.4, 5.4, 5.4, 90.0, 90.0, 90.0];
const MONOCLINIC: [f64; 6] = [6.2, 7.9, 9.7, 90.0, 104.0, 90.0];

const LATTICES: [(System, Lattice, [f64; 6]); 14] = [
    (System::Cubic, Lattice::P, CUBIC),
    (System::Cubic, Lattice::I, CUBIC),
    (System::Cubic, Lattice::F, CUBIC),
    (System::Hexagonal, Lattice::P, HEXAGONAL),
    (System::Trigonal, Lattice::R, HEXAGONAL),
    (System::Tetragonal, Lattice::P, TETRAGONAL),
    (System::Tetragonal, Lattice::I, TETRAGONAL),
    (System::Orthorhombic, Lattice::P, ORTHORHOMBIC),
    (System::Orthorhombic, Lattice::C, ORTHORHOMBIC),
    (System::Orthorhombic, Lattice::I, ORTHORHOMBIC),
    (System::Orthorhombic, Lattice::F, ORTHORHOMBIC),
    (System::Monoclinic, Lattice::P, MONOCLINIC),
    (
        System::Monoclinic,
        Lattice::C,
        [11.3, 5.2, 6.8, 90.0, 101.0, 90.0],
    ),
    (
        System::Triclinic,
        Lattice::P,
        [5.1, 6.3, 7.7, 81.0, 75.0, 68.0],
    ),
];

/// Other primitive cells of the same lattice, some far from reduced.
const OTHERS: [Matrix; 4] = [
    [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
    [[1.0, 1.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
    [[1.0, 2.0, 0.0], [0.0, 1.0, 1.0], [1.0, 2.0, 1.0]],
    [[0.0, 1.0, 3.0], [1.0, 0.0, 1.0], [0.0, 0.0, -1.0]],
];

#[test]
fn every_lattice_is_found_from_any_of_its_cells() {
    for (system, lattice, own) in LATTICES {
        let primitive = times(&lattice.primitive(), &vectors(own));
        for other in OTHERS {
            let given = cell(&times(&other, &primitive));
            let found = conventional(given, Lattice::P, 0.5).unwrap();
            let first = &found.cells[0];
            assert_eq!(
                (first.system, first.lattice),
                (system, lattice),
                "{given:?}"
            );
            near(first.cell, own, 1.0e-4);
            assert!(first.off < 1.0e-3, "{first:?}");
            for own in found.cells.iter().chain(&found.monoclinic) {
                follows(given, own);
            }
            let last = found.cells.last().unwrap();
            if system == System::Triclinic {
                near(last.cell, found.reduced, 1.0e-6);
            }
        }
    }
}

#[test]
fn a_centred_cell_with_a_letter_of_its_own_is_accepted() {
    // An F-centred tetragonal cell is an I-centred one, turned by 45°.
    let a = 3.9 * 2f64.sqrt();
    let given = [a, a, 9.4, 90.0, 90.0, 90.0];
    let found = conventional(given, Lattice::F, 0.5).unwrap();
    assert_eq!(found.cells[0].lattice, Lattice::I);
    near(found.cells[0].cell, TETRAGONAL, 1.0e-6);
    follows(given, &found.cells[0]);
}

#[test]
fn a_distorted_cube_goes_down_step_by_step() {
    let given = [5.40, 5.41, 5.46, 90.0, 90.3, 90.0];
    let found = conventional(given, Lattice::P, 2.0).unwrap();
    let systems: Vec<System> = found.cells.iter().map(|own| own.system).collect();
    assert_eq!(systems.first(), Some(&System::Cubic));
    assert!(systems.ends_with(&[System::Monoclinic, System::Triclinic]));
    assert!(found.cells.is_sorted_by(|a, b| a.off >= b.off));
    let cube = &found.cells[0];
    let mean = ((5.40f64.powi(2) + 5.41f64.powi(2) + 5.46f64.powi(2)) / 3.0).sqrt();
    near(cube.cell, [mean, mean, mean, 90.0, 90.0, 90.0], 1.0e-9);
    // A cube has nine two-fold axes, three along its edges and six along diagonals of its faces.
    let of = |lattice| {
        found
            .monoclinic
            .iter()
            .filter(move |own| own.lattice == lattice)
    };
    assert_eq!((of(Lattice::P).count(), of(Lattice::C).count()), (3, 6));
    assert_eq!(of(Lattice::I).count(), 6);
    let strict = conventional(given, Lattice::P, 0.1).unwrap();
    assert_eq!(strict.cells[0].system, System::Monoclinic);
    near(strict.cells[0].cell, given, 1.0e-6);
}

#[test]
fn a_centred_monoclinic_cell_is_given_with_i_too() {
    let given = [11.3, 5.2, 6.8, 90.0, 128.0, 90.0];
    let found = conventional(given, Lattice::C, 0.1).unwrap();
    let [c, i] = found.monoclinic.as_slice() else {
        panic!("{:?}", found.monoclinic)
    };
    assert_eq!((c.lattice, i.lattice), (Lattice::C, Lattice::I));
    assert_eq!(found.cells[0], *c);
    follows(given, i);
    // Both have the two shortest edges that their letter allows; the volume is the same.
    let volume = |[a, b, c, _, beta, _]: [f64; 6]| a * b * c * beta.to_radians().sin();
    assert!((volume(c.cell) - volume(i.cell)).abs() < 1.0e-6);
    assert!((c.cell[1] - i.cell[1]).abs() < 1.0e-9);
    assert!(i.cell[4] >= 90.0);
}

#[test]
fn what_is_no_cell_is_refused() {
    let flat = [5.0, 5.0, 5.0, 120.0, 120.0, 120.0];
    assert!(conventional(flat, Lattice::P, 1.0).is_err());
    assert!(conventional([0.0, 5.0, 5.0, 90.0, 90.0, 90.0], Lattice::P, 1.0).is_err());
    assert!(conventional(CUBIC, Lattice::P, f64::NAN).is_err());
}
