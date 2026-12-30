use crate::symmetry::support::{
    C2C, CUBIC, FD3M, HEXAGONAL, IA3D, ORTHORHOMBIC, P3M1, PNMA, group,
};
use braggfit::magnetic::{Error, Operation, SpaceGroup};

const MONOCLINIC: [f64; 6] = [17.7, 4.8, 17.8, 90.0, 123.8, 90.0];

/// Arms, operations of the little group, and the arm of −k. Arms times operations is the order
/// of the point group; the numbers are the multiplicities of the points of the Brillouin zone.
#[test]
fn arms_and_little_groups() {
    let half = 0.5;
    let third = 1.0 / 3.0;
    type Case<'a> = (
        [f64; 6],
        &'a [&'a str],
        [f64; 3],
        usize,
        usize,
        Option<usize>,
    );
    let cases: &[Case] = &[
        (CUBIC, FD3M, [0.0; 3], 1, 48, Some(0)),
        (CUBIC, FD3M, [0.0, 0.0, 1.0], 3, 16, Some(0)),
        (CUBIC, FD3M, [half; 3], 4, 12, Some(0)),
        (CUBIC, FD3M, [half, 0.0, 1.0], 6, 8, None),
        (CUBIC, FD3M, [0.1, 0.23, 0.37], 48, 1, None),
        (CUBIC, IA3D, [0.0, 0.0, 1.0], 1, 48, Some(0)),
        (CUBIC, IA3D, [half; 3], 2, 24, None),
        (HEXAGONAL, P3M1, [0.0, 0.0, half], 1, 12, Some(0)),
        (HEXAGONAL, P3M1, [half, 0.0, 0.0], 3, 4, Some(0)),
        (HEXAGONAL, P3M1, [third, third, 0.0], 2, 6, None),
        (HEXAGONAL, P3M1, [0.3333, 0.3333, 0.0], 2, 6, None),
        (ORTHORHOMBIC, PNMA, [0.0, half, half], 1, 8, Some(0)),
        (ORTHORHOMBIC, PNMA, [0.0, 0.0, 0.23], 2, 4, None),
        (MONOCLINIC, C2C, [half, half, 0.0], 2, 2, Some(0)),
    ];
    for &(cell, generators, k, arms, operations, own) in cases {
        let star = group(cell, generators).star(k);
        assert_eq!(star.arms.len(), arms, "{k:?}");
        assert_eq!(star.little_group.len(), operations, "{k:?}");
        match own {
            Some(arm) => assert_eq!(star.opposite, Some(arm), "{k:?}"),
            None => assert_ne!(star.opposite, Some(0), "{k:?}"),
        }
        assert_eq!(star.arms[0].k, k);
    }
}

#[test]
fn a_polar_group_has_no_arm_for_the_opposite_wave() {
    let star = group(HEXAGONAL, &["-y,x-y,z+1/3"]).star([0.0, 0.0, 0.2]);
    assert_eq!((star.arms.len(), star.opposite), (1, None));
    let star = group(HEXAGONAL, P3M1).star([0.0, 0.0, 0.2]);
    assert_eq!((star.arms.len(), star.opposite), (2, Some(1)));
}

/// The satellites of one reciprocal lattice point are as many as the arms and equally far.
#[test]
fn the_arms_give_satellites_of_one_length() {
    let star = group(CUBIC, FD3M).star([0.5, 0.0, 1.0]);
    for arm in &star.arms {
        let square: f64 = arm.k.iter().map(|c| c * c).sum();
        assert!((square - 1.25).abs() < 1.0e-12);
    }
}

#[test]
fn sites_split_into_the_orbits_of_the_little_group() {
    let sizes = |cell, generators: &[&str], k, position| -> Vec<usize> {
        let star = group(cell, generators).star(k);
        let orbits = star.orbits(position);
        for orbit in &orbits {
            for (image, place) in orbit.images.iter().zip(&orbit.positions) {
                for (a, at) in place.iter().enumerate() {
                    let turned: f64 = (0..3)
                        .map(|b| f64::from(image.rotation[a][b]) * position[b])
                        .sum();
                    assert!((turned + image.translation[a] - at).abs() < 1.0e-12);
                }
            }
        }
        orbits.iter().map(|o| o.positions.len()).collect()
    };
    // Four atoms of the pyrochlore lattice for each point of the face-centred one.
    assert_eq!(sizes(CUBIC, FD3M, [0.5; 3], [0.0; 3]), [4, 12]);
    assert_eq!(sizes(CUBIC, FD3M, [0.0; 3], [0.0; 3]), [16]);
    let chain = [0.0, 0.5, 0.0];
    assert_eq!(sizes(MONOCLINIC, C2C, [0.5, 0.5, 0.0], chain), [2, 2]);
    let place = [0.24, 0.25, 0.42];
    assert_eq!(sizes(ORTHORHOMBIC, PNMA, [0.0, 0.0, 0.23], place), [2, 2]);
}

#[test]
fn refuses_operations_with_time() {
    let operations = ["x,y,-z", "-x,y,z,-1"].map(|o| Operation::parse(o).unwrap());
    let error = SpaceGroup::new(ORTHORHOMBIC, &operations).err();
    assert_eq!(error, Some(Error::Paramagnetic { operation: 1 }));
}
