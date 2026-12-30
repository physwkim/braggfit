use crate::intensity::support::factor;
use braggfit::magnetic::{
    Aspherical, Atom, Complex64, Contribution, Displacement, Domain, Mode, ModeModel,
    ModeStructure, Model, Moment, Operation, Reflection, Site, Structure,
};
use std::f64::consts::TAU;

const FOUR: [[i32; 3]; 3] = [[0, -1, 0], [1, 0, 0], [0, 0, 1]];
const STEP: [f64; 3] = [0.07, -0.19, 0.31];

fn parse(texts: &[&str]) -> Vec<Operation> {
    let operations = texts.iter().map(|t| Operation::parse(t).unwrap());
    operations.collect()
}

fn model(cell: [f64; 6], operations: &[&str], waves: &[[f64; 3]]) -> Model {
    let atom = |position, real, imaginary, displacement| Atom {
        position,
        occupancy: 0.9,
        displacement,
        form_factor: factor(20.0),
        moments: vec![Moment { real, imaginary }; waves.len()],
    };
    let flat = Displacement::Anisotropic([0.004, 0.009, 0.006, 0.001, -0.002, 0.0015]);
    let round = Displacement::Isotropic(0.004);
    Model {
        cell,
        operations: parse(operations),
        waves: waves.to_vec(),
        atoms: vec![
            atom([0.11, 0.23, 0.37], [3.1, 1.7, -0.9], [0.4, -1.1, 0.8], flat),
            atom(
                [0.41, 0.13, 0.27],
                [1.2, -0.8, 0.5],
                [-0.3, 0.6, 1.4],
                round,
            ),
        ],
    }
}

fn domains(rotations: &[[[i32; 3]; 3]]) -> Vec<Domain> {
    let mut all = Vec::new();
    for &rotation in rotations {
        for turns_atoms in [false, true] {
            for conjugate in [false, true] {
                all.push(Domain {
                    rotation,
                    turns_atoms,
                    conjugate,
                    amplitudes: 0,
                });
            }
        }
    }
    all
}

fn density(q: [f64; 3]) -> Aspherical {
    Aspherical {
        value: Complex64::new(0.05 * (q[0] - 0.4 * q[1]), 0.03 * q[2]),
        by_index: [Complex64::ZERO; 3],
        by_cell: [Complex64::ZERO; 6],
        by_own: Vec::new(),
    }
}

fn intensity(list: &[Contribution], positions: &[[f64; 3]], multiplicity: u32) -> f64 {
    let mut total = [Complex64::ZERO; 3];
    for own in list {
        let x = positions[own.atom];
        let turns: f64 = (0..3).map(|i| own.turned[i] * x[i]).sum();
        for (total, v) in total.iter_mut().zip(own.vector) {
            *total += v * Complex64::cis(TAU * turns);
        }
    }
    f64::from(multiplicity) * total.iter().map(|v| v.norm_sqr()).sum::<f64>()
}

fn moved(x: [f64; 3]) -> [f64; 3] {
    std::array::from_fn(|i| x[i] + STEP[i])
}

#[track_caller]
fn same(found: f64, expected: f64, largest: f64) {
    assert!(
        (found - expected).abs() < 1.0e-10 * largest,
        "{found} for {expected}"
    );
}

fn largest(list: &[Reflection], of: impl Fn(&Reflection) -> f64) -> f64 {
    let largest = list.iter().map(of).fold(0.0, f64::max);
    assert!(largest > 0.0);
    largest
}

#[test]
fn the_images_add_up_wherever_the_atoms_are() {
    let four = [Domain::FIRST.rotation, FOUR];
    let cases = [
        // A glide behind which the wave is late, and domains that turn it.
        (
            model(
                [5.1, 5.1, 7.3, 90.0, 90.0, 90.0],
                &["x1,x2,x3,x4", "x1+1/2,-x2,x3,x4+1/2"],
                &[[0.31, 0.0, 0.0]],
            ),
            &four[..],
        ),
        // A C-centred cell with a mirror that reverses time.
        (
            model(
                [6.1, 5.3, 7.2, 90.0, 103.0, 90.0],
                &["x+1/2,y+1/2,z", "x,-y,z,-1"],
                &[[0.0; 3], [0.0, 0.0, 0.5]],
            ),
            &four[..1],
        ),
        (
            model(
                [6.1, 5.3, 7.2, 90.0, 103.0, 90.0],
                &["x1+1/2,x2+1/2,x3,x4", "x1,-x2,x3,x4,-1"],
                &[[0.21, 0.0, 0.34]],
            ),
            &four[..1],
        ),
        (
            model(
                [5.1, 6.3, 7.2, 82.0, 97.0, 108.0],
                &["-x,-y,-z,-1"],
                &[[0.0; 3], [0.5, 0.0, 0.5]],
            ),
            &four[..1],
        ),
    ];
    for (model, rotations) in cases {
        let structure = Structure::new(model.clone()).unwrap();
        let mut other = model.clone();
        for atom in &mut other.atoms {
            atom.position = moved(atom.position);
        }
        let other = Structure::new(other).unwrap();
        let own = |atom: usize, q| (atom == 0).then(|| density(q));
        let list = structure.reflections(1.3).unwrap();
        for domain in domains(rotations) {
            let at = |structure: &Structure, reflection: &Reflection| {
                let found = structure.evaluate_turned(reflection, &domain, &[], own);
                found.intensity
            };
            let largest = largest(&list, |reflection| at(&other, reflection));
            for reflection in &list {
                let parts = structure.contributions(reflection, &domain, own);
                for structure in [&structure, &other] {
                    let atoms = &structure.model().atoms;
                    let places: Vec<_> = atoms.iter().map(|atom| atom.position).collect();
                    let found = intensity(&parts, &places, reflection.multiplicity);
                    same(found, at(structure, reflection), largest);
                }
            }
        }
    }
}

#[test]
fn the_images_of_a_site_with_basis_vectors_add_up() {
    let c = Complex64::new;
    let of = |turn: f64, down: f64| {
        vec![
            [c(1.0, 0.0), c(0.2, turn), c(0.3, down)],
            [c(down, 0.4), c(-0.7, 0.1), c(turn, 0.2)],
        ]
    };
    let site = |position, real| Site {
        position,
        occupancy: 0.8,
        displacement: Displacement::Anisotropic([0.004, 0.009, 0.006, 0.001, -0.002, 0.0015]),
        form_factor: factor(20.0),
        images: parse(&["x,y,z", "-x+1/2,y+1/2,-z"]),
        modes: vec![Mode {
            wave: 0,
            amplitudes: of(0.9, 0.5),
            domains: vec![of(-0.9, 0.3)],
            real,
            imaginary: -0.6,
        }],
    };
    let first = [[0.12, 0.27, 0.41], [0.33, 0.04, 0.18]];
    let structure = |positions: [[f64; 3]; 2]| {
        ModeStructure::new(ModeModel {
            cell: [6.1, 5.3, 7.2, 90.0, 103.0, 90.0],
            waves: vec![[0.0, 0.23, 0.0]],
            sites: vec![site(positions[0], 1.1), site(positions[1], -0.4)],
        })
        .unwrap()
    };
    let (given, other) = (structure(first), structure(first.map(moved)));
    let own = |(site, image): (usize, usize), q| (site != image).then(|| density(q));
    let list = given.reflections(1.3).unwrap();
    for amplitudes in [0, 1] {
        let domain = Domain {
            amplitudes,
            ..Domain::FIRST
        };
        let at = |structure: &ModeStructure, reflection: &Reflection| {
            let found = structure.evaluate_turned(reflection, &domain, &[], own);
            found.intensity
        };
        let largest = largest(&list, |reflection| at(&other, reflection));
        for reflection in &list {
            let parts = given.contributions(reflection, &domain, own);
            for (structure, places) in [(&given, first), (&other, first.map(moved))] {
                let found = intensity(&parts, &places, reflection.multiplicity);
                same(found, at(structure, reflection), largest);
            }
        }
    }
}
