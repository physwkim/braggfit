use crate::intensity::support::{M, Op, V, assert_same, factor, halved, lines, powder};
use braggfit::magnetic::{Atom, Displacement, Model, Moment, Operation, Structure};

const ONE: M = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
const FOUR: M = [[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]];
const FOUR_BACK: M = [[0.0, 1.0, 0.0], [-1.0, 0.0, 0.0], [0.0, 0.0, 1.0]];
const TWO: M = [[-1.0, 0.0, 0.0], [0.0, -1.0, 0.0], [0.0, 0.0, 1.0]];
const CENTRE: M = [[-1.0, 0.0, 0.0], [0.0, -1.0, 0.0], [0.0, 0.0, -1.0]];
const THREE: M = [[0.0, -1.0, 0.0], [1.0, -1.0, 0.0], [0.0, 0.0, 1.0]];
const THREE_BACK: M = [[-1.0, 1.0, 0.0], [-1.0, 0.0, 0.0], [0.0, 0.0, 1.0]];
const MIRROR: M = [[1.0, 0.0, 0.0], [0.0, -1.0, 0.0], [0.0, 0.0, 1.0]];
const ACROSS: M = [[-1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, -1.0]];

const TRICLINIC: [f64; 6] = [5.1, 6.3, 7.2, 82.0, 97.0, 108.0];
const HEXAGONAL: [f64; 6] = [5.4, 5.4, 8.1, 90.0, 90.0, 120.0];
const TETRAGONAL: [f64; 6] = [5.2, 5.2, 7.7, 90.0, 90.0, 90.0];
const MONOCLINIC: [f64; 6] = [5.3, 6.1, 7.4, 90.0, 104.0, 90.0];

fn op(text: &'static str, rotation: M, translation: V, time: f64) -> Op {
    Op {
        text,
        rotation,
        translation,
        time,
        index: [0.0; 3],
        sign: 1.0,
        shift: 0.0,
    }
}

fn wave(op: Op, index: V, sign: f64, shift: f64) -> Op {
    Op {
        index,
        sign,
        shift,
        ..op
    }
}

fn atom(position: V, displacement: Displacement, real: V, imaginary: V) -> Atom {
    Atom {
        position,
        occupancy: 0.9,
        displacement,
        form_factor: factor(20.0 + 10.0 * position[0]),
        moments: vec![Moment { real, imaginary }],
    }
}

fn two_atoms() -> Vec<Atom> {
    let tensor = [0.011, 0.014, 0.017, 0.002, -0.003, 0.004];
    vec![
        atom(
            [0.11, 0.23, 0.37],
            Displacement::Anisotropic(tensor),
            [1.0, -2.0, 1.5],
            [0.7, 0.4, -2.1],
        ),
        atom(
            [0.43, 0.08, 0.81],
            Displacement::Isotropic(0.008),
            [-0.6, 1.1, 2.2],
            [1.3, -0.9, 0.2],
        ),
    ]
}

fn model(cell: [f64; 6], ops: &[Op], k: V, atoms: Vec<Atom>) -> Model {
    let operations = ops
        .iter()
        .map(|op| Operation::parse(op.text).unwrap())
        .collect();
    Model {
        cell,
        operations,
        waves: vec![k],
        atoms,
    }
}

fn check(cell: [f64; 6], ops: &[Op], k: V, size: [i32; 3], smallest: f64) {
    let model = model(cell, ops, k, two_atoms());
    let expected = powder(&model, ops, size, smallest);
    assert_same(&lines(&Structure::new(model).unwrap(), smallest), &expected);
}

#[test]
fn without_symmetry_or_wave() {
    check(
        TRICLINIC,
        &[op("x,y,z", ONE, [0.0; 3], 1.0)],
        [0.0; 3],
        [1; 3],
        1.1,
    );
}

#[test]
fn commensurate_waves_without_symmetry() {
    let one = [op("x,y,z", ONE, [0.0; 3], 1.0)];
    check(TRICLINIC, &one, [0.5, 0.0, 0.5], [2, 1, 2], 1.7);
    check(TRICLINIC, &one, [0.0, 1.0 / 3.0, 0.25], [1, 3, 4], 2.0);
    check(TRICLINIC, &one, [-0.4, 0.0, 1.2], [5, 1, 5], 2.4);
}

#[test]
fn a_long_period_stands_for_an_incommensurate_wave() {
    let one = [op("x,y,z", ONE, [0.0; 3], 1.0)];
    check(TRICLINIC, &one, [0.0, 34.0 / 89.0, 0.0], [1, 89, 1], 2.6);
}

#[test]
fn a_tetragonal_group_with_time_reversal() {
    // P4'/m' with screw translations, whole group.
    let half = [0.0, 0.0, 0.5];
    let shift = |c: f64| [0.0, 0.0, c];
    let flat: M = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, -1.0]];
    let group = [
        op("x,y,z,+1", ONE, [0.0; 3], 1.0),
        op("-y,x,z+1/2,-1", FOUR, half, -1.0),
        op("-x,-y,z,+1", TWO, [0.0; 3], 1.0),
        op("y,-x,z+1/2,-1", FOUR_BACK, half, -1.0),
        op("-x,-y,-z,-1", CENTRE, [0.0; 3], -1.0),
        op(
            "y,-x,-z+1/2,+1",
            FOUR.map(|r| r.map(|x| -x)),
            shift(0.5),
            1.0,
        ),
        op("x,y,-z,-1", flat, [0.0; 3], -1.0),
        op(
            "-y,x,-z+1/2,+1",
            FOUR_BACK.map(|r| r.map(|x| -x)),
            shift(0.5),
            1.0,
        ),
    ];
    check(TETRAGONAL, &group, [0.0; 3], [1; 3], 1.2);

    // The generators give the same.
    let whole = Structure::new(model(TETRAGONAL, &group, [0.0; 3], two_atoms())).unwrap();
    let few = [group[1], group[4]];
    let few = Structure::new(model(TETRAGONAL, &few, [0.0; 3], two_atoms())).unwrap();
    assert_same(&lines(&few, 1.2), &lines(&whole, 1.2));
}

#[test]
fn a_hexagonal_screw_axis() {
    let third = 1.0 / 3.0;
    let group = [
        op("x,y,z", ONE, [0.0; 3], 1.0),
        op("-y,x-y,z+1/3", THREE, [0.0, 0.0, third], 1.0),
        op("-x+y,-x,z+2/3", THREE_BACK, [0.0, 0.0, 2.0 * third], 1.0),
    ];
    check(HEXAGONAL, &group, [0.0; 3], [1; 3], 1.2);
}

#[test]
fn an_axis_that_mixes_edges_of_different_lengths() {
    let along = [[1.0, 1.0, 0.0], [0.0, -1.0, 0.0], [0.0, 0.0, -1.0]];
    let group = [
        op("x,y,z", ONE, [0.0; 3], 1.0),
        op("x+y,-y,-z", along, [0.0; 3], 1.0),
    ];
    check(halved(), &group, [0.0; 3], [1; 3], 1.2);
}

#[test]
fn an_antitranslation() {
    let group = [
        op("x,y,z", ONE, [0.0; 3], 1.0),
        op("x+1/2,y+1/2,z,-1", ONE, [0.5, 0.5, 0.0], -1.0),
    ];
    check(MONOCLINIC, &group, [0.0; 3], [1; 3], 1.3);
}

#[test]
fn a_helix_that_turns_with_a_threefold_axis() {
    // The fourth coordinate gains a third with the axis; the twofold axis across it reverses it.
    let third = 1.0 / 3.0;
    let two = [[0.0, 1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, -1.0]];
    let two_b = [[-1.0, 0.0, 0.0], [-1.0, 1.0, 0.0], [0.0, 0.0, -1.0]];
    let two_c = [[1.0, -1.0, 0.0], [0.0, -1.0, 0.0], [0.0, 0.0, -1.0]];
    let still = |text, rotation, sign, shift| {
        wave(op(text, rotation, [0.0; 3], 1.0), [0.0; 3], sign, shift)
    };
    let group = [
        still("x,y,z,x4,+1", ONE, 1.0, 0.0),
        still("-y,x-y,z,x4+1/3,+1", THREE, 1.0, third),
        still("-x+y,-x,z,x4+2/3,+1", THREE_BACK, 1.0, 2.0 * third),
        still("y,x,-z,-x4,+1", two, -1.0, 0.0),
        still("-x,-x+y,-z,-x4+1/3,+1", two_b, -1.0, third),
        still("x-y,-y,-z,-x4+2/3,+1", two_c, -1.0, 2.0 * third),
    ];
    check(HEXAGONAL, &group, [0.0, 0.0, 2.0 / 7.0], [1, 1, 7], 2.2);
}

#[test]
fn a_glide_that_moves_the_wave_by_a_reciprocal_vector() {
    // k = (1/2 β 0): the twofold axis along b takes it to itself less (1 0 0).
    let c_glide = [0.0, 0.0, 0.5];
    let group = [
        wave(op("x1,x2,x3,x4", ONE, [0.0; 3], 1.0), [0.0; 3], 1.0, 0.0),
        wave(
            op("-x1,x2,-x3,x4-x1", ACROSS, [0.0; 3], 1.0),
            [-1.0, 0.0, 0.0],
            1.0,
            0.0,
        ),
        wave(
            op("x1,-x2,x3+1/2,-x4+x1", MIRROR, c_glide, 1.0),
            [1.0, 0.0, 0.0],
            -1.0,
            0.0,
        ),
        wave(
            op("-x1,-x2,-x3+1/2,-x4", CENTRE, c_glide, 1.0),
            [0.0; 3],
            -1.0,
            0.0,
        ),
    ];
    check(MONOCLINIC, &group, [0.5, 0.2, 0.0], [2, 5, 1], 2.1);
}

#[test]
fn a_site_on_a_symmetry_element_counts_once() {
    let place = |x: V, m: V| atom(x, Displacement::Isotropic(0.01), m, [0.0; 3]);
    let group = [
        op("x,y,z", ONE, [0.0; 3], 1.0),
        op("-y,x-y,z", THREE, [0.0; 3], 1.0),
        op("-x+y,-x,z", THREE_BACK, [0.0; 3], 1.0),
    ];
    let third = 1.0 / 3.0;
    let special = vec![place([third, 2.0 * third, 0.2], [0.0, 0.0, 3.0])];
    let alone = [op("x,y,z", ONE, [0.0; 3], 1.0)];
    let expected = powder(
        &model(HEXAGONAL, &alone, [0.0; 3], special.clone()),
        &alone,
        [1; 3],
        1.5,
    );
    let found = Structure::new(model(HEXAGONAL, &group, [0.0; 3], special)).unwrap();
    assert_same(&lines(&found, 1.5), &expected);

    let tilted = vec![place([0.0, 0.0, 0.2], [1.0, 0.0, 3.0])];
    let error = Structure::new(model(HEXAGONAL, &group, [0.0; 3], tilted)).err();
    assert_eq!(
        error,
        Some(braggfit::magnetic::Error::Forbidden { atom: 0, wave: 0 })
    );
}

#[test]
fn the_magnetic_cell_and_the_wave_vector_agree() {
    // k = (0 0 1/2) in the small cell; the doubled cell holds two small ones, so four times |F|².
    let ops = [op("x,y,z", ONE, [0.0; 3], 1.0)];
    let small = model(TETRAGONAL, &ops, [0.0, 0.0, 0.5], two_atoms());
    let mut doubled = small.clone();
    doubled.cell[2] *= 2.0;
    doubled.waves = vec![[0.0; 3]];
    doubled.atoms.clear();
    for (cell, sign) in [(0.0, 1.0), (1.0, -1.0)] {
        for atom in &small.atoms {
            let mut atom = atom.clone();
            atom.position[2] = 0.5 * (atom.position[2] + cell);
            atom.moments[0].real = atom.moments[0].real.map(|m| sign * m);
            doubled.atoms.push(atom);
        }
    }
    let small = lines(&Structure::new(small).unwrap(), 1.5);
    let four_times: Vec<_> = small.iter().map(|l| (l.0, 4.0 * l.1)).collect();
    assert_same(&lines(&Structure::new(doubled).unwrap(), 1.5), &four_times);
}

#[test]
fn an_image_describes_the_structure_as_well_as_its_atom() {
    let group = ["-y,x,z+1/2,-1", "-x,-y,-z,-1"].map(|t| Operation::parse(t).unwrap());
    let base = |atoms| Model {
        cell: TETRAGONAL,
        operations: group.to_vec(),
        waves: vec![[0.0; 3]],
        atoms,
    };
    let isotropic = Displacement::Isotropic(0.01);
    let first = atom([0.11, 0.23, 0.37], isotropic, [1.0, -2.0, 1.5], [0.0; 3]);
    // 4' has determinant 1 and reverses time: m goes to (m_y, −m_x, −m_z).
    let image = atom([-0.23, 0.11, 0.87], isotropic, [-2.0, -1.0, -1.5], [0.0; 3]);
    let mut image = image;
    image.form_factor = first.form_factor.clone();
    let list = |atom| lines(&Structure::new(base(vec![atom])).unwrap(), 1.3);
    assert_same(&list(image), &list(first));
}

#[test]
fn a_threefold_site_takes_one_hand_of_a_helix() {
    let third = 1.0 / 3.0;
    let k = [third, third, 2.0 / 7.0];
    let alone = [op("x,y,z", ONE, [0.0; 3], 1.0)];
    // The axis takes k to itself less (0 1 0), and the site to the cell at (-1 -1 0).
    let taken = |text, shift, sign: f64| {
        let turned = op(text, THREE, [0.0; 3], 1.0);
        let axis = [wave(turned, [0.0, -1.0, 0.0], 1.0, shift)];
        // Along a, and at 90° to it.
        let across = sign / 3.0_f64.sqrt();
        let place = [third, 2.0 * third, 0.2];
        let spread = Displacement::Isotropic(0.01);
        let atoms = vec![atom(
            place,
            spread,
            [1.0, 0.0, 0.0],
            [across, 2.0 * across, 0.0],
        )];
        let expected = powder(
            &model(HEXAGONAL, &alone, k, atoms.clone()),
            &alone,
            [3, 3, 7],
            2.5,
        );
        let Ok(found) = Structure::new(model(HEXAGONAL, &axis, k, atoms)) else {
            return false;
        };
        assert_same(&lines(&found, 2.5), &expected);
        true
    };
    let hands = |text, shift| [1.0, -1.0].map(|sign| taken(text, shift, sign));
    let without = hands("-x2,x1-x2,x3,x4-x2", 0.0);
    let with = hands("-x2,x1-x2,x3,x4-x2+1/3", third);
    assert_ne!(without[0], without[1]);
    assert_eq!(with, [without[1], without[0]]);
}
