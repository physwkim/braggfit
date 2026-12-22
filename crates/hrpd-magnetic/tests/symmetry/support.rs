use hrpd_magnetic::{Operation, SpaceGroup};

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
