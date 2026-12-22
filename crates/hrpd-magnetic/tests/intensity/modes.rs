use crate::support::{M, Op, V, assert_same, factor, halved, mode_lines, of, powder};
use hrpd_magnetic::{
    Amplitudes, Atom, Complex64, Displacement, Error, Mode, ModeModel, ModeParameter,
    ModeStructure, Model, Moment, Operation, Site, SitePart,
};

const HEXAGONAL: [f64; 6] = [5.4, 5.4, 8.1, 90.0, 90.0, 120.0];
const CUBIC: [f64; 6] = [5.2, 5.2, 5.2, 90.0, 90.0, 90.0];

const ONE: M = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
const THREE: M = [[0.0, -1.0, 0.0], [1.0, -1.0, 0.0], [0.0, 0.0, 1.0]];
const THREE_BACK: M = [[-1.0, 1.0, 0.0], [-1.0, 0.0, 0.0], [0.0, 0.0, 1.0]];

fn parse(texts: &[&str]) -> Vec<Operation> {
    let operations = texts.iter().map(|t| Operation::parse(t).unwrap());
    operations.collect()
}

fn site(position: V, images: &[Operation], modes: Vec<Mode>) -> Site {
    Site {
        position,
        occupancy: 0.9,
        displacement: Displacement::Isotropic(0.01),
        form_factor: factor(20.0),
        images: images.to_vec(),
        modes,
    }
}

fn mode(amplitudes: Amplitudes, coefficient: Complex64) -> Mode {
    Mode {
        wave: 0,
        amplitudes,
        real: coefficient.re,
        imaginary: coefficient.im,
    }
}

/// The same structure from a group and from two modes: positions, tensors and moments turn alike.
#[test]
fn modes_on_the_images_of_an_atom() {
    let third = 1.0 / 3.0;
    let texts = ["x,y,z", "-y,x-y,z+1/3", "-x+y,-x,z+2/3"];
    let rotations = [ONE, THREE, THREE_BACK];
    let ops: Vec<Op> = (0..3)
        .map(|i| Op {
            text: texts[i],
            rotation: rotations[i],
            translation: [0.0, 0.0, third * i as f64],
            time: 1.0,
            index: [0.0; 3],
            sign: 1.0,
            shift: 0.0,
        })
        .collect();
    let position = [0.11, 0.23, 0.37];
    let displacement = Displacement::Anisotropic([0.011, 0.014, 0.017, 0.002, -0.003, 0.004]);
    let [first, second] = [[1.0, -2.0, 0.0], [0.4, 0.0, 1.5]];
    let real = std::array::from_fn(|a| 0.8 * first[a] - 1.3 * second[a]);
    let model = Model {
        cell: HEXAGONAL,
        operations: parse(&texts),
        waves: vec![[0.0; 3]],
        atoms: vec![Atom {
            position,
            occupancy: 0.9,
            displacement,
            form_factor: factor(20.0),
            moments: vec![Moment {
                real,
                imaginary: [0.0; 3],
            }],
        }],
    };
    let expected = powder(&model, &ops, [1; 3], 1.2);
    // a and b are of one length, so the matrices turn the components.
    let images = |m: V| rotations.map(|r| of(&r, m).map(Complex64::from)).to_vec();
    let modes = vec![
        mode(images(first), Complex64::from(0.8)),
        mode(images(second), Complex64::from(-1.3)),
    ];
    let mut site = site(position, &parse(&texts), modes);
    site.displacement = displacement;
    let structure = ModeStructure::new(ModeModel {
        cell: HEXAGONAL,
        waves: vec![[0.0; 3]],
        sites: vec![site],
    })
    .unwrap();
    assert_same(&mode_lines(&structure, 1.2), &expected);
}

fn value(model: &mut ModeModel, parameter: ModeParameter) -> &mut f64 {
    match parameter {
        ModeParameter::Cell(i) => &mut model.cell[i],
        ModeParameter::WaveVector { wave, axis } => &mut model.waves[wave][axis],
        ModeParameter::Site { site, part } => {
            let site = &mut model.sites[site];
            match part {
                SitePart::Position(a) => &mut site.position[a],
                SitePart::Occupancy => &mut site.occupancy,
                SitePart::Displacement(c) => match &mut site.displacement {
                    Displacement::Isotropic(u) => u,
                    Displacement::Anisotropic(u) => &mut u[c],
                },
                SitePart::Real(m) => &mut site.modes[m].real,
                SitePart::Imaginary(m) => &mut site.modes[m].imaginary,
            }
        }
    }
}

/// By central differences of two steps, to 1e-6 of the derivative or of the intensity for a unit
/// change.
#[test]
fn derivatives_by_every_parameter() {
    let c = Complex64::new;
    let first = vec![
        [c(1.0, 0.0), c(0.2, -0.5), c(0.0, 0.3)],
        [c(0.0, 1.0), c(0.7, 0.0), c(-0.4, 0.0)],
    ];
    let second = vec![
        [c(0.0, 0.0), c(1.0, 0.0), c(0.0, 0.0)],
        [c(-1.0, 0.0), c(0.5, 0.5), c(0.1, 0.0)],
    ];
    let place = [0.12, 0.27, 0.41];
    let images = parse(&["x,y,z", "x+y,-y,-z"]);
    let mut one = site(
        place,
        &images,
        vec![
            mode(first.clone(), c(1.1, -0.6)),
            mode(second.clone(), c(0.5, 0.9)),
        ],
    );
    one.displacement = Displacement::Anisotropic([0.012, 0.015, 0.018, 0.002, -0.003, 0.004]);
    let mut two = site(
        [0.39, 0.07, 0.83],
        &images,
        vec![mode(second, c(-0.8, 0.3))],
    );
    two.modes.push(Mode {
        wave: 1,
        ..mode(first, c(0.4, 0.7))
    });
    let model = ModeModel {
        cell: halved(),
        waves: vec![[0.0, 0.0, 0.23], [0.5, 0.0, 0.5]],
        sites: vec![one, two],
    };
    let structure = ModeStructure::new(model.clone()).unwrap();
    let list = structure.reflections(2.2).unwrap();
    assert!(list.len() > 10);
    let found: Vec<_> = list.iter().map(|r| structure.evaluate(r)).collect();
    assert_eq!(structure.parameters().len(), 6 + 6 + 10 + 4 + 5 + 4);
    for (i, &parameter) in structure.parameters().iter().enumerate() {
        if matches!(parameter, ModeParameter::WaveVector { wave: 1, .. }) {
            continue;
        }
        let size = value(&mut model.clone(), parameter).abs().max(0.1);
        let step = 2.0e-5 * size;
        let at = |by: f64| {
            let mut model = model.clone();
            *value(&mut model, parameter) += by;
            let structure = ModeStructure::new(model).unwrap();
            list.iter()
                .map(|r| structure.evaluate(r).intensity)
                .collect::<Vec<f64>>()
        };
        let [a, b, d, e] = [-2.0, -1.0, 1.0, 2.0].map(|n| at(n * step));
        for (r, strength) in found.iter().enumerate() {
            let expected = (8.0 * (d[r] - b[r]) - (e[r] - a[r])) / (12.0 * step);
            let scale = expected.abs().max(strength.intensity / size);
            let error = (strength.intensity_by[i] - expected).abs();
            assert!(error <= 1.0e-6 * scale + 1.0e-9, "{parameter:?} {error}");
        }
    }
}

#[test]
fn coefficients_without_effect_are_not_parameters() {
    let real = vec![[Complex64::ONE, Complex64::ZERO, Complex64::ZERO]];
    let list = |k: V| {
        let modes = vec![mode(real.clone(), Complex64::ONE)];
        let model = ModeModel {
            cell: CUBIC,
            waves: vec![k],
            sites: vec![site([0.0; 3], &parse(&["x,y,z"]), modes)],
        };
        let structure = ModeStructure::new(model).unwrap();
        structure.parameters().len()
    };
    assert_eq!(list([0.0, 0.0, 0.2]), list([0.0, 0.0, 0.5]) + 1);
}

#[test]
fn refuses_modes_that_do_not_fit() {
    let images = parse(&["x,y,z", "-x,-y,-z"]);
    let modes = vec![mode(vec![[Complex64::ONE; 3]], Complex64::ONE)];
    let model = ModeModel {
        cell: CUBIC,
        waves: vec![[0.0; 3]],
        sites: vec![site([0.1; 3], &images, modes)],
    };
    let error = ModeStructure::new(model).err();
    assert_eq!(error, Some(Error::Mode { site: 0, mode: 0 }));
}
