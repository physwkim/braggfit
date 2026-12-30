use braggfit::index::{Lattice, niggli, same_lattice};

fn close(one: [f64; 6], other: [f64; 6]) {
    let near = one.iter().zip(&other).all(|(a, b)| (a - b).abs() < 1.0e-3);
    assert!(near, "{one:?} is not {other:?}");
}

#[test]
fn a_centred_cell_reduces_to_its_primitive_one() {
    let a = 5.4;
    let half = a / 2f64.sqrt();
    let cubic = [a, a, a, 90.0, 90.0, 90.0];
    close(
        niggli(cubic, Lattice::F),
        [half, half, half, 60.0, 60.0, 60.0],
    );
    let body = a * 3f64.sqrt() / 2.0;
    let angle = (-1f64 / 3.0).acos().to_degrees();
    close(
        niggli(cubic, Lattice::I),
        [body, body, body, angle, angle, angle],
    );
}

#[test]
fn two_settings_of_a_lattice_are_the_same() {
    let cubic = ([5.4, 5.4, 5.4, 90.0, 90.0, 90.0], Lattice::F);
    let half = 5.4 / 2f64.sqrt();
    let tetragonal = ([half, half, 5.4, 90.0, 90.0, 90.0], Lattice::I);
    let primitive = ([half, half, 5.4, 90.0, 90.0, 90.0], Lattice::P);
    assert!(same_lattice(cubic, tetragonal, 1.0e-4));
    assert!(!same_lattice(cubic, primitive, 1.0e-4));
}
