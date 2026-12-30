use crate::intensity::support::{factor, halved};
use braggfit::magnetic::{
    Atom, Displacement, Model, Moment, Operation, Parameter, Part, Structure,
};

/// Of the derivative, or of the intensity for a unit change where that is larger.
const TOLERANCE: f64 = 1.0e-6;

fn value(model: &mut Model, parameter: Parameter) -> &mut f64 {
    match parameter {
        Parameter::Cell(i) => &mut model.cell[i],
        Parameter::WaveVector { wave, axis } => &mut model.waves[wave][axis],
        Parameter::Atom { atom, part } => {
            let atom = &mut model.atoms[atom];
            match part {
                Part::Position(a) => &mut atom.position[a],
                Part::Occupancy => &mut atom.occupancy,
                Part::Displacement(c) => match &mut atom.displacement {
                    Displacement::Isotropic(u) => u,
                    Displacement::Anisotropic(u) => &mut u[c],
                },
                Part::Real { wave, axis } => &mut atom.moments[wave].real[axis],
                Part::Imaginary { wave, axis } => &mut atom.moments[wave].imaginary[axis],
            }
        }
    }
}

fn model(cell: [f64; 6], operations: &[&str], waves: &[[f64; 3]]) -> Model {
    let atom = |position: [f64; 3], displacement, turn: f64| Atom {
        position,
        occupancy: 0.8,
        displacement,
        form_factor: factor(22.0),
        moments: (0..waves.len())
            .map(|w| {
                let w = w as f64;
                Moment {
                    real: [1.0 + w, -2.0 * turn, 1.5],
                    imaginary: [0.6 * turn, 0.9, -1.2 - w],
                }
            })
            .collect(),
    };
    Model {
        cell,
        operations: operations
            .iter()
            .map(|o| Operation::parse(o).unwrap())
            .collect(),
        waves: waves.to_vec(),
        atoms: vec![
            atom(
                [0.12, 0.27, 0.41],
                Displacement::Anisotropic([0.012, 0.015, 0.018, 0.002, -0.003, 0.004]),
                1.0,
            ),
            atom([0.39, 0.07, 0.83], Displacement::Isotropic(0.009), -0.7),
        ],
    }
}

fn check(model: &Model, smallest: f64, moves: impl Fn(Parameter) -> bool) {
    let structure = Structure::new(model.clone()).unwrap();
    let list = structure.reflections(smallest).unwrap();
    assert!(list.len() > 10);
    let found: Vec<_> = list.iter().map(|r| structure.evaluate(r)).collect();
    let mut tested = 0;
    for (i, parameter) in structure.parameters().iter().enumerate() {
        if !moves(*parameter) {
            continue;
        }
        tested += 1;
        let size = value(&mut model.clone(), *parameter).abs().max(0.1);
        let step = 2.0e-5 * size;
        let moved = |by: f64| {
            let mut model = model.clone();
            *value(&mut model, *parameter) += by;
            Structure::new(model).unwrap()
        };
        let [up, down] = [moved(step), moved(-step)];
        for (reflection, strength) in list.iter().zip(&found) {
            let [up, down] = [&up, &down].map(|s| s.evaluate(reflection));
            let slope = (up.intensity - down.intensity) / (2.0 * step);
            let exact = strength.intensity_by[i];
            let scale = exact.abs().max(strength.intensity);
            assert!(
                (slope - exact).abs() <= TOLERANCE * scale,
                "{parameter:?} {reflection:?}: {exact} by formula, {slope} by differences"
            );
            let slope = (up.spacing - down.spacing) / (2.0 * step);
            let exact = strength.spacing_by[i];
            assert!((slope - exact).abs() <= TOLERANCE * exact.abs().max(strength.spacing));
        }
    }
    assert!(tested > 20);
}

#[test]
fn every_parameter_of_a_triclinic_structure_with_two_waves() {
    let cell = [5.1, 6.3, 7.2, 82.0, 97.0, 108.0];
    let model = model(cell, &[], &[[0.13, 0.0, 0.31], [0.0; 3]]);
    // Off zero the second wave would have an opposite.
    check(&model, 2.4, |p| {
        !matches!(p, Parameter::WaveVector { wave: 1, .. })
    });
}

#[test]
fn every_parameter_of_a_helix_with_symmetry() {
    let cell = [5.2, 5.2, 7.7, 90.0, 90.0, 90.0];
    let operations = ["-y,x,z+1/2,x4+1/4", "x,-y,-z,-x4,-1"];
    check(&model(cell, &operations, &[[0.0, 0.0, 0.23]]), 2.2, |_| {
        true
    });
}

#[test]
fn every_parameter_in_a_group_with_antitranslations() {
    let cell = [5.4, 5.4, 8.1, 90.0, 90.0, 120.0];
    let operations = ["-y,x-y,z+1/3", "x,y,z+1/2,-1", "-x,-y,-z"];
    let still = |p| !matches!(p, Parameter::WaveVector { .. });
    check(&model(cell, &operations, &[[0.0; 3]]), 1.2, still);
}

#[test]
fn every_parameter_where_an_axis_mixes_edges_of_different_lengths() {
    let still = |p| !matches!(p, Parameter::WaveVector { .. });
    check(&model(halved(), &["x+y,-y,-z"], &[[0.0; 3]]), 1.2, still);
}
