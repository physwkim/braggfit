use braggfit::magnetic::{
    Error, Model, ModulatedModel, ModulatedStructure, Operation, Period, Reflection, Structure,
};

fn structure(cell: [f64; 6], operations: &[&str], k: [f64; 3]) -> Result<Structure, Error> {
    let operations: Result<_, _> = operations.iter().map(|o| Operation::parse(o)).collect();
    Structure::new(Model {
        cell,
        operations: operations?,
        waves: vec![k],
        atoms: Vec::new(),
    })
}

fn list(cell: [f64; 6], operations: &[&str], k: [f64; 3], d: f64) -> Vec<Reflection> {
    structure(cell, operations, k)
        .unwrap()
        .reflections(d)
        .unwrap()
}

const TETRAGONAL: [f64; 6] = [4.0, 4.0, 6.0, 90.0, 90.0, 90.0];
const FOUR: &[&str] = &["-y,x,z", "x,-y,-z", "-x,-y,-z"];

fn sizes(list: &[Reflection]) -> Vec<([i32; 3], u32)> {
    list.iter().map(|r| (r.hkl, r.multiplicity)).collect()
}

#[test]
fn an_axis_along_q_leaves_no_moment_across_it() {
    // 0 0 1 and 1 0 0 have a twofold axis along q and vanish; 1 0 1 has only a mirror.
    assert_eq!(
        sizes(&list(TETRAGONAL, FOUR, [0.0; 3], 3.3)),
        [([1, 0, 1], 8)]
    );
    let without = list(TETRAGONAL, &["-x,-y,-z"], [0.0; 3], 3.9);
    let mut without = sizes(&without);
    without.sort_unstable();
    assert_eq!(without, [([0, 0, 1], 2), ([0, 1, 0], 2), ([1, 0, 0], 2)]);
}

#[test]
fn an_antitranslation_keeps_the_odd_reflections() {
    let found = list(TETRAGONAL, &["x+1/2,y+1/2,z+1/2,-1"], [0.0; 3], 1.5);
    assert!(!found.is_empty());
    assert!(
        found
            .iter()
            .all(|r| r.hkl.iter().sum::<i32>().rem_euclid(2) == 1)
    );
}

#[test]
fn without_atoms_time_reversal_alone_makes_room_for_moments() {
    let odd = |centring: &str| {
        let model = ModulatedModel {
            cell: TETRAGONAL,
            operations: vec![Operation::parse(centring).unwrap()],
            waves: vec![[0.0, 0.0, 0.21]],
            harmonics: Vec::new(),
            satellites: Vec::new(),
            period: Period::Incommensurate { order: 2 },
            atoms: Vec::new(),
        };
        let found = ModulatedStructure::new(model).unwrap().reflections(1.5);
        let is_odd = |hkl: [i32; 3]| hkl.iter().sum::<i32>().rem_euclid(2) == 1;
        let found = found.unwrap();
        found.iter().filter(|r| is_odd(r.hkl)).count()
    };
    assert!(odd("x+1/2,y+1/2,z+1/2,x4,-1") > 0);
    assert_eq!(odd("x+1/2,y+1/2,z+1/2,x4,1"), 0);
}

#[test]
fn chosen_satellites_are_those_of_the_whole_list() {
    let list = |satellites: &[[i32; 3]]| {
        let model = ModulatedModel {
            cell: TETRAGONAL,
            operations: vec![Operation::parse("-y,x,z,-x5,x4").unwrap()],
            waves: vec![[0.21, 0.0, 0.0], [0.0, 0.21, 0.0]],
            harmonics: vec![[1, 0, 0], [0, 1, 0]],
            satellites: satellites.to_vec(),
            period: Period::Incommensurate { order: 2 },
            atoms: Vec::new(),
        };
        ModulatedStructure::new(model).map(|own| own.reflections(1.5).unwrap())
    };
    let mut all = list(&[]).unwrap();
    all.retain(|r| r.orders.iter().all(|m| *m == 0) || r.orders.map(i32::abs) == [1, 1, 0]);
    let own = list(&[[1, -1, 0]]).unwrap();
    assert!(own.iter().any(|r| r.orders != [0; 3]));
    assert_eq!(own, all);
    assert!(list(&[[2, 1, 0]]).is_err());
}

#[test]
fn a_centring_translation_is_a_phase_of_the_wave() {
    // In superspace x4 = z/5: a wave carried unchanged by the centring needs 1/10 less or none.
    let k = [0.0, 0.0, 0.2];
    let even = list(TETRAGONAL, &["x+1/2,y+1/2,z+1/2,x4"], k, 1.5);
    let odd = list(TETRAGONAL, &["x+1/2,y+1/2,z+1/2,x4+1/2"], k, 1.5);
    let parity = |list: &[Reflection], rest| {
        !list.is_empty()
            && list
                .iter()
                .all(|r| r.hkl.iter().sum::<i32>().rem_euclid(2) == rest)
    };
    assert!(parity(&even, 0) && parity(&odd, 1));
}

#[test]
fn satellites_count_both_signs_of_the_wave_vector() {
    // A helix turns by a quarter with the fourfold axis; a wave that does not has no moment
    // across the axis.
    let operations = &["-y,x,z,x4+1/4", "x,-y,-z,-x4"];
    let found = list(TETRAGONAL, operations, [0.0, 0.0, 0.2], 3.5);
    let nearest: Vec<_> = found.iter().map(|r| (r.hkl[2], r.multiplicity)).collect();
    assert_eq!(nearest, [(0, 2), (-1, 2), (1, 2), (0, 8), (-1, 8)]);
    assert!((found[0].spacing - 30.0).abs() < 1.0e-9);
    assert!((found[1].spacing - 7.5).abs() < 1.0e-9);
    let centred = list(
        TETRAGONAL,
        &["-y,x,z,x4+1/4", "-x,-y,-z,-x4"],
        [0.0, 0.0, 0.2],
        3.5,
    );
    assert!(
        centred.is_empty(),
        "inversion turns a helix into the other hand"
    );
    let still = list(TETRAGONAL, &["-y,x,z", "-x,-y,-z"], [0.0, 0.0, 0.2], 3.5);
    assert!(still.iter().all(|r| r.multiplicity == 8));
}

#[test]
fn a_half_wave_vector_is_its_own_opposite() {
    let found = list(
        TETRAGONAL,
        &["-x,-y,z,-1", "-x,-y,-z"],
        [0.0, 0.0, 0.5],
        3.5,
    );
    let nearest: Vec<_> = found.iter().map(|r| (r.hkl[2], r.multiplicity)).collect();
    assert_eq!(nearest, [(0, 2), (1, 2), (0, 4), (0, 4)]);
}

#[test]
fn refuses_what_does_not_fit() {
    let error = |cell, operations: &[&str], k| structure(cell, operations, k).err().unwrap();
    let zero = [0.0; 3];
    for text in [
        "x,y",
        "x,y,q",
        "x,y,z,2",
        "x,y,y",
        "x,y,z+1/0",
        "x,y,z,x5",
        "x+x4,y,z,x4",
        "",
    ] {
        let found = Operation::parse(text);
        assert_eq!(found, Err(Error::Syntax(text.to_owned())), "{text}");
    }
    assert_eq!(
        error([4.0, 5.0, 6.0, 90.0, 90.0, 90.0], &["-y,x,z"], zero),
        Error::Metric { operation: 0 }
    );
    assert_eq!(
        error([4.0, 5.0, 6.0, 20.0, 90.0, 120.0], &[], zero),
        Error::Cell([4.0, 5.0, 6.0, 20.0, 90.0, 120.0])
    );
    let k = [0.1, 0.0, 0.0];
    assert_eq!(
        error(TETRAGONAL, &["-y,x,z"], k),
        Error::WaveVector { operation: 0, k }
    );
    assert_eq!(
        error(TETRAGONAL, &["x+1/2,y,z"], [0.1234, 0.0, 0.0]),
        Error::Unclosed
    );
    assert_eq!(
        error(TETRAGONAL, &["-x,y,z,x4"], k),
        Error::ExtraCoordinate { operation: 0 }
    );
    assert_eq!(
        error(TETRAGONAL, &["x,y,z,x4,x5"], k),
        Error::ExtraCoordinates {
            operation: 0,
            found: 2,
            expected: 1
        }
    );
    let few = structure(TETRAGONAL, &[], zero).unwrap();
    assert_eq!(few.reflections(0.0).err(), Some(Error::Range(0.0)));
    assert!(few.reflections(1.0e-3).is_err());
    assert!(few.reflections(f64::NAN).is_err());
}

#[test]
fn operations_with_rounded_thirds_close() {
    let cell = [5.0, 5.0, 7.0, 90.0, 90.0, 120.0];
    let found = list(cell, &["-y,x-y,z+0.333"], [0.0; 3], 2.0);
    let axial: Vec<_> = found.iter().filter(|r| r.hkl[..2] == [0, 0]).collect();
    assert!(axial.iter().all(|r| r.hkl[2] % 3 != 0));
    assert!(!axial.is_empty());
}
