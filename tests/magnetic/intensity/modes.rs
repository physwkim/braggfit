use crate::intensity::support::{
    M, Op, Point, V, assert_same, axes, combine, cross, dot, factor, halved, mode_lines, of,
    powder, reciprocal, scan,
};
use braggfit::magnetic::{
    Amplitudes, Atom, Complex64, Displacement, Domain, Error, Mode, ModeModel, ModeParameter,
    ModeStructure, Model, Moment, Operation, Orbit, Site, SitePart, SpaceGroup, helix, sine_wave,
};
use std::f64::consts::TAU;

const TRICLINIC: [f64; 6] = [5.1, 6.3, 7.2, 82.0, 97.0, 108.0];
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
        domains: Vec::new(),
        real: coefficient.re,
        imaginary: coefficient.im,
    }
}

/// One atom in each of `size` cells, with its moment as a function of the turns k·R.
fn block(cell: [f64; 6], k: V, size: [i32; 3], x: V, moment: impl Fn(f64) -> V) -> Vec<Point> {
    let axes = axes(cell);
    let mut points = Vec::new();
    for h in 0..size[0] {
        for i in 0..size[1] {
            for l in 0..size[2] {
                let r = [h, i, l].map(f64::from);
                points.push(Point {
                    place: combine(&axes, std::array::from_fn(|a| r[a] + x[a])),
                    moment: moment(dot(k, r)),
                    atom: 0,
                    spread: ONE.map(|row| row.map(|u| 0.01 * u)),
                    weight: 0.9,
                });
            }
        }
    }
    points
}

/// The moment 1.7 across `axis` turned about it, by Rodrigues' formula in Cartesian axes.
/// Both hands give one powder pattern here, so the moments are compared as well.
#[test]
fn helices_of_both_hands_and_a_cycloid() {
    let k = [1.0 / 7.0, 0.0, 0.4];
    let size = [7, 1, 5];
    let x = [0.11, 0.23, 0.37];
    let own = axes(TRICLINIC);
    // Along k in the axes a, b, c, and a direction that is not.
    let q = combine(&reciprocal(&own), k);
    let along: V = std::array::from_fn(|i| dot(reciprocal(&own)[i], q));
    for axis in [along, [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]] {
        let normal = combine(&own, axis);
        let normal = normal.map(|c| c / dot(normal, normal).sqrt());
        let start = own[usize::from(axis == [1.0, 0.0, 0.0])];
        let start: V = std::array::from_fn(|c| start[c] - dot(start, normal) * normal[c]);
        let start = start.map(|c| 1.7 * c / dot(start, start).sqrt());
        let phase = 0.13;
        for hand in [1.0, -1.0] {
            let turned = |turns: f64| -> V {
                let (sine, cosine) = (TAU * (hand * turns + phase)).sin_cos();
                let side = cross(normal, start);
                std::array::from_fn(|c| cosine * start[c] + sine * side[c])
            };
            let points = block(TRICLINIC, k, size, x, turned);
            let expected = scan(TRICLINIC, &points, &[factor(20.0)], size, 1.9);

            let mut amplitude = helix(TRICLINIC, axis).unwrap();
            if hand < 0.0 {
                amplitude = amplitude.map(|c| c.conj());
            }
            let coefficient = Complex64::from_polar(1.7, -hand * TAU * phase);
            let model = ModeModel {
                cell: TRICLINIC,
                waves: vec![k],
                sites: vec![site(
                    x,
                    &parse(&["x,y,z"]),
                    vec![mode(vec![amplitude], coefficient)],
                )],
            };
            let structure = ModeStructure::new(model).unwrap();
            let wave = structure.atoms().atoms[0].moments[0];
            let edges = own.map(|edge| dot(edge, edge).sqrt());
            for turns in [0.0, 0.1, 0.37] {
                let (sine, cosine) = (TAU * turns).sin_cos();
                let parts = std::array::from_fn(|a| {
                    (wave.real[a] * cosine + wave.imaginary[a] * sine) / edges[a]
                });
                let found = combine(&own, parts);
                for (found, expected) in found.iter().zip(turned(turns)) {
                    assert!((found - expected).abs() < 1.0e-12);
                }
            }
            assert_same(&mode_lines(&structure, 1.9), &expected);
        }
    }
}

#[test]
fn a_sine_wave() {
    let k = [0.0, 0.3, 0.0];
    let size = [1, 10, 1];
    let x = [0.11, 0.23, 0.37];
    let direction = [1.0, 2.0, -1.0];
    let vector = combine(&axes(TRICLINIC), direction);
    let vector = vector.map(|c| 2.3 * c / dot(vector, vector).sqrt());
    let moment = |turns: f64| vector.map(|c| c * (TAU * (turns + 0.2)).cos());
    let points = block(TRICLINIC, k, size, x, moment);
    let expected = scan(TRICLINIC, &points, &[factor(20.0)], size, 1.6);
    let amplitude = sine_wave(TRICLINIC, direction).unwrap();
    let coefficient = Complex64::from_polar(2.3, -TAU * 0.2);
    let modes = vec![mode(vec![amplitude], coefficient)];
    let model = ModeModel {
        cell: TRICLINIC,
        waves: vec![k],
        sites: vec![site(x, &parse(&["x,y,z"]), modes)],
    };
    let structure = ModeStructure::new(model).unwrap();
    assert_same(&mode_lines(&structure, 1.6), &expected);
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

/// The chirality of the amplitude, along k.
fn chirality(k: V, amplitude: [Complex64; 3]) -> f64 {
    let [re, im] = [amplitude.map(|c| c.re), amplitude.map(|c| c.im)];
    dot(k, cross(re, im))
}

#[test]
fn domains_of_both_chiralities_and_of_every_arm_give_one_powder() {
    let k = [0.0, 0.0, 0.2];
    let group = ["-y,x,z", "z,x,y", "-x,-y,-z"];
    let star = SpaceGroup::new(CUBIC, &parse(&group)).unwrap().star(k);
    assert_eq!(star.arms.len(), 6);
    let screw = helix(CUBIC, k).unwrap();
    assert!((chirality(k, screw) - 0.2).abs() < 1.0e-12);

    // Two atoms with ellipses of different phase, so that single reflections differ.
    let places = [[0.0; 3], [0.3, 0.0, 0.4]];
    let ellipse = [screw[0], 0.6 * screw[1], screw[2]];
    let turned = ellipse.map(|c| c * Complex64::cis(0.7));
    let atoms: Vec<(Orbit, Amplitudes)> = places
        .iter()
        .zip([ellipse, turned])
        .map(|(&position, amplitude)| {
            let orbit = Orbit {
                images: parse(&["x,y,z"]),
                positions: vec![position],
            };
            (orbit, vec![amplitude])
        })
        .collect();
    let powder = |k: V, atoms: &[(Orbit, Amplitudes)]| {
        let sites = atoms.iter().zip(places).map(|((orbit, amplitudes), at)| {
            let modes = vec![mode(amplitudes.clone(), Complex64::from(2.0))];
            site(at, &orbit.images, modes)
        });
        let model = ModeModel {
            cell: CUBIC,
            waves: vec![k],
            sites: sites.collect(),
        };
        mode_lines(&ModeStructure::new(model).unwrap(), 1.3)
    };
    let image = |operation: &Operation| -> Vec<(Orbit, Amplitudes)> {
        let images = atoms.iter().map(|(o, a)| star.image(operation, o, a));
        images.collect()
    };
    let first = powder(k, &atoms);
    for arm in &star.arms {
        assert_same(&powder(arm.k, &image(&arm.operation)), &first);
    }

    let mut opposite = image(&parse(&["-x,-y,-z"])[0]);
    for ((_, amplitudes), (_, given)) in opposite.iter_mut().zip(&atoms) {
        // An inversion does not turn a moment.
        assert_eq!(amplitudes, given);
        amplitudes[0] = amplitudes[0].map(|c| c.conj());
        assert!(chirality(k, amplitudes[0]) < 0.0);
    }
    assert_same(&powder(k, &opposite), &first);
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
    assert_eq!(helix(CUBIC, [0.0; 3]), Err(Error::Direction([0.0; 3])));
}

#[test]
fn a_domain_with_amplitudes_of_its_own_keeps_the_coefficients() {
    let c = Complex64::new;
    let of = |turn: f64, down: f64| -> Amplitudes {
        vec![
            [c(1.0, 0.0), c(0.2, turn), c(0.3, down)],
            [c(down, 0.4), c(-0.7, 0.1), c(turn, 0.2)],
        ]
    };
    let given = [
        [of(0.9, 0.5), of(-0.4, 1.2)],
        [of(-0.9, 0.3), of(0.6, -0.8)],
        [of(0.2, -0.6), of(1.1, 0.7)],
    ];
    let model = |domains: &[[Amplitudes; 2]]| {
        let images = parse(&["x,y,z", "-x,-y,-z"]);
        let modes = [(0, c(1.1, -0.6)), (1, c(0.5, 0.9))].map(|(n, coefficient)| Mode {
            domains: domains[1..].iter().map(|own| own[n].clone()).collect(),
            ..mode(domains[0][n].clone(), coefficient)
        });
        ModeModel {
            cell: CUBIC,
            waves: vec![[0.0, 0.0, 0.23]],
            sites: vec![site([0.12, 0.27, 0.41], &images, modes.to_vec())],
        }
    };
    let all = ModeStructure::new(model(&given)).unwrap();
    let list = all.reflections(1.5).unwrap();
    for turn in [Domain::FIRST.rotation, [[0, -1, 0], [1, 0, 0], [0, 0, 1]]] {
        for (amplitudes, own) in given.iter().enumerate() {
            let alone = ModeStructure::new(model(std::slice::from_ref(own))).unwrap();
            assert_eq!(all.parameters(), alone.parameters());
            for reflection in &list {
                let at = |structure: &ModeStructure, amplitudes| {
                    let domain = Domain {
                        amplitudes,
                        rotation: turn,
                        ..Domain::FIRST
                    };
                    structure.evaluate_turned(reflection, &domain, &[], |_, _| None)
                };
                let (found, expected) = (at(&all, amplitudes), at(&alone, 0));
                assert_eq!(found.intensity, expected.intensity);
                assert_eq!(found.intensity_by, expected.intensity_by);
            }
        }
    }
    let mut short = model(&given);
    short.sites[0].modes[1].domains.pop();
    let error = ModeStructure::new(short).err();
    assert_eq!(error, Some(Error::Mode { site: 0, mode: 1 }));
}
