use braggfit::magnetic::{Operation, SpaceGroup};

pub const CUBIC: [f64; 6] = [10.2, 10.2, 10.2, 90.0, 90.0, 90.0];
pub const HEXAGONAL: [f64; 6] = [6.7, 6.7, 5.6, 90.0, 90.0, 120.0];
pub const ORTHORHOMBIC: [f64; 6] = [9.7, 7.4, 13.0, 90.0, 90.0, 90.0];

/// Generators, with the inversion centre at the origin.
pub const FD3M: &[&str] = &[
    "x+1/2,y+1/2,z",
    "x,y+1/2,z+1/2",
    "z,x,y",
    "-x+3/4,-y+1/4,z+1/2",
    "-x+1/4,y+1/2,-z+3/4",
    "y+3/4,x+1/4,-z+1/2",
    "-x,-y,-z",
];
pub const PNMA: &[&str] = &["-x+1/2,-y,z+1/2", "-x,y+1/2,-z", "-x,-y,-z"];
pub const P3M1: &[&str] = &["-y,x-y,z", "y,x,-z", "-x,-y,-z"];
pub const C2C: &[&str] = &["x+1/2,y+1/2,z", "-x,y,-z+1/2", "-x,-y,-z"];
pub const IA3D: &[&str] = &[
    "x+1/2,y+1/2,z+1/2",
    "z,x,y",
    "-x+1/2,-y,z+1/2",
    "-x,y+1/2,-z+1/2",
    "y+3/4,x+1/4,-z+1/4",
    "-x,-y,-z",
];

pub fn group(cell: [f64; 6], generators: &[&str]) -> SpaceGroup {
    let operations: Vec<Operation> = generators
        .iter()
        .map(|o| Operation::parse(o).unwrap())
        .collect();
    SpaceGroup::new(cell, &operations).unwrap()
}

/// Every kind of wave vector: inside the zone and on its boundary, with and without the phases of
/// screw axes and glide planes, and little groups up to the largest.
pub fn cases() -> Vec<([f64; 6], &'static [&'static str], [f64; 3])> {
    let third = 1.0 / 3.0;
    let mut cases = Vec::new();
    for k in [
        [0.0; 3],
        [0.0, 0.0, 1.0],
        [0.5; 3],
        [0.5, 0.0, 1.0],
        [0.0, 0.0, 0.37],
        [0.21; 3],
        [0.1, 0.23, 0.37],
    ] {
        cases.push((CUBIC, FD3M, k));
    }
    for k in [[0.0; 3], [0.0, 0.0, 1.0], [0.5; 3], [0.5, 0.5, 0.0]] {
        cases.push((CUBIC, IA3D, k));
    }
    for k in [
        [0.0, 0.0, 0.5],
        [0.5, 0.0, 0.0],
        [third, third, 0.0],
        [third, third, 0.5],
        [0.0, 0.0, 0.2],
    ] {
        cases.push((HEXAGONAL, P3M1, k));
    }
    for k in [
        [0.0; 3],
        [0.0, 0.5, 0.5],
        [0.5; 3],
        [0.5, 0.0, 0.0],
        [0.0, 0.0, 0.23],
        [0.5, 0.0, 0.23],
    ] {
        cases.push((ORTHORHOMBIC, PNMA, k));
    }
    cases
}
