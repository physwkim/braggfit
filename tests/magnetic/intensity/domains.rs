use crate::intensity::support::factor;
use braggfit::magnetic::{
    Atom, Displacement, Domain, Model, Moment, Operation, Parameter, Part, Reflection, Structure,
};
use num_complex::Complex64;
use std::f64::consts::TAU;

const CELL: [f64; 6] = [5.1, 5.1, 7.3, 90.0, 90.0, 90.0];
const FOUR: [[i32; 3]; 3] = [[0, -1, 0], [1, 0, 0], [0, 0, 1]];
const WAVE: [f64; 3] = [0.31, 0.0, 0.0];
/// It does not commute with the rotation about c, and the wave is k·a/2 − 1/2 late behind it.
const GLIDE: [&str; 2] = ["x1,x2,x3,x4", "x1+1/2,-x2,x3,x4+1/2"];

fn model(operations: &[&str]) -> Model {
    let atom = |position, real, imaginary, b| Atom {
        position,
        occupancy: 0.9,
        displacement: Displacement::Isotropic(0.004),
        form_factor: factor(b),
        moments: vec![Moment { real, imaginary }],
    };
    let operations = operations.iter().map(|o| Operation::parse(o).unwrap());
    Model {
        cell: CELL,
        operations: operations.collect(),
        waves: vec![WAVE],
        atoms: vec![
            atom([0.11, 0.23, 0.37], [3.1, 1.7, -0.9], [0.4, -1.1, 0.8], 20.0),
            atom([0.41, 0.13, 0.27], [1.2, -0.8, 0.5], [-0.3, 0.6, 1.4], 25.0),
        ],
    }
}

fn domains() -> Vec<Domain> {
    let mut all = Vec::new();
    for turns_atoms in [false, true] {
        for conjugate in [false, true] {
            all.push(Domain {
                rotation: FOUR,
                turns_atoms,
                conjugate,
                amplitudes: 0,
            });
        }
    }
    all
}

fn turned(v: [Complex64; 3]) -> [Complex64; 3] {
    [-v[1], v[0], v[2]]
}

fn reflections() -> Vec<Reflection> {
    let mut all = Vec::new();
    for hkl in [[1, 0, 0], [0, 2, 1], [-1, 1, 2], [2, -1, -1], [0, 1, 0]] {
        all.push(Reflection {
            hkl,
            wave: 0,
            multiplicity: 1,
            spacing: 0.0,
        });
    }
    all
}

/// Every image of every atom written out in the right-angled cell: the glide with the
/// phase of the wave, and the domain before or after it.
fn direct(model: &Model, domain: &Domain, mirrored: bool, hkl: [i32; 3]) -> f64 {
    let q: [f64; 3] = std::array::from_fn(|a| f64::from(hkl[a]) + WAVE[a]);
    let edges = [CELL[0], CELL[1], CELL[2]];
    let along: [f64; 3] = std::array::from_fn(|a| q[a] / edges[a]);
    let square: f64 = along.iter().map(|x| x * x).sum();
    let mut total = [Complex64::ZERO; 3];
    for atom in &model.atoms {
        let given = atom.moments[0];
        let sign = if domain.conjugate { -1.0 } else { 1.0 };
        let mut own: [Complex64; 3] =
            std::array::from_fn(|a| Complex64::new(given.real[a], sign * given.imaginary[a]));
        if !domain.turns_atoms {
            own = turned(own);
        }
        let [x, y, z] = atom.position;
        let mut images = vec![(atom.position, own)];
        if mirrored {
            let late = Complex64::cis(-TAU * (0.5 * WAVE[0] - 0.5));
            // An axial vector.
            let moment = [-own[0] * late, own[1] * late, -own[2] * late];
            images.push(([x + 0.5, -y, z], moment));
        }
        for (mut place, mut moment) in images {
            if domain.turns_atoms {
                place = [-place[1], place[0], place[2]];
                moment = turned(moment);
            }
            let phase: f64 = (0..3).map(|a| q[a] * place[a]).sum();
            let u = match atom.displacement {
                Displacement::Isotropic(u) => u,
                Displacement::Anisotropic(_) => unreachable!(),
            };
            let size = atom.occupancy
                * atom.form_factor.at(0.25 * square).0
                * (-0.5 * TAU * TAU * u * square).exp();
            for a in 0..3 {
                total[a] += size * Complex64::cis(TAU * phase) * moment[a];
            }
        }
    }
    let whole: f64 = total.iter().map(|c| c.norm_sqr()).sum();
    let forward: Complex64 = (0..3).map(|a| along[a] * total[a]).sum();
    (0.5 * braggfit::magnetic::LENGTH_PER_MAGNETON).powi(2) * (whole - forward.norm_sqr() / square)
}

#[test]
fn the_domains_are_the_turned_arrangements() {
    for operations in [&GLIDE[..1], &GLIDE] {
        let model = model(operations);
        let structure = Structure::new(model.clone()).unwrap();
        for domain in domains() {
            assert!(domain.fits(CELL).unwrap());
            for reflection in reflections() {
                let found = structure.evaluate_turned(&reflection, &domain, &[], |_, _| None);
                let expected = direct(&model, &domain, operations.len() > 1, reflection.hkl);
                assert!(
                    (found.intensity - expected).abs() < 1.0e-9 * expected.max(1.0e-3),
                    "{operations:?} {domain:?} {reflection:?}: {} for {expected}",
                    found.intensity
                );
            }
        }
    }
    assert!(
        !domains()[0]
            .fits([5.1, 5.4, 7.3, 90.0, 90.0, 90.0])
            .unwrap()
    );
}

#[test]
fn the_slopes_in_a_domain() {
    let model = model(&GLIDE);
    let structure = Structure::new(model.clone()).unwrap();
    for domain in domains() {
        for (i, parameter) in structure.parameters().iter().enumerate() {
            let moved = |step: f64| {
                let mut model = model.clone();
                match *parameter {
                    // The cell stays one that the rotation keeps.
                    Parameter::Cell(0) => {
                        model.cell[0] += step;
                        model.cell[1] += step;
                    }
                    Parameter::Cell(2) => model.cell[2] += step,
                    Parameter::Cell(_) => {}
                    Parameter::WaveVector { axis, .. } => model.waves[0][axis] += step,
                    Parameter::Atom { atom, part } => {
                        let atom = &mut model.atoms[atom];
                        *match part {
                            Part::Position(a) => &mut atom.position[a],
                            Part::Occupancy => &mut atom.occupancy,
                            Part::Displacement(_) => match &mut atom.displacement {
                                Displacement::Isotropic(u) => u,
                                Displacement::Anisotropic(u) => &mut u[0],
                            },
                            Part::Real { axis, .. } => &mut atom.moments[0].real[axis],
                            Part::Imaginary { axis, .. } => &mut atom.moments[0].imaginary[axis],
                        } += step;
                    }
                }
                Structure::new(model).unwrap()
            };
            if matches!(parameter, Parameter::Cell(1 | 3..)) {
                continue;
            }
            let step = 1.0e-5;
            let [up, down] = [moved(step), moved(-step)];
            for reflection in reflections() {
                let at = |s: &Structure| s.evaluate_turned(&reflection, &domain, &[], |_, _| None);
                let slope = (at(&up).intensity - at(&down).intensity) / (2.0 * step);
                let here = at(&structure);
                let exact = match parameter {
                    Parameter::Cell(0) => here.intensity_by[0] + here.intensity_by[1],
                    _ => here.intensity_by[i],
                };
                assert!(
                    (slope - exact).abs() <= 1.0e-6 * exact.abs().max(here.intensity),
                    "{domain:?} {parameter:?} {reflection:?}: {exact}, by differences {slope}"
                );
            }
        }
    }
}
