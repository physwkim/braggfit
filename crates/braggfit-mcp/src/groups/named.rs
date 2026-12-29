//! Which group of the tables some operations are, with what axes and origin.

use braggfit_crystal::{Affine, Rotation, Vector, any_metric};
use moyo::base::{Lattice, MagneticOperation};
use moyo::data::{MagneticHallSymbol, get_magnetic_space_group_type};
use moyo::identify::MagneticSpaceGroup;
use nalgebra::{Matrix3, Vector3};

use super::{EXCHANGED, MAGNETIC, MagneticGroupOf, ONE, Operations, within};

/// The number of the group, and the axes, by columns, and the origin of the tables.
pub type Found = (i32, Matrix3<f64>, Vector);

fn matrix(rotation: &Rotation) -> Matrix3<f64> {
    Matrix3::from_fn(|i, j| f64::from(rotation[i][j]))
}

/// Of the translations without time reversal, by columns; the others have true.
fn primitive(steps: &[(Vector, bool)]) -> Option<Matrix3<f64>> {
    let whole = |v: f64| (v - v.round()).abs() < 1.0e-3;
    let parts = (1..=240).map(f64::from).find(|parts| {
        let mut all = steps.iter().flat_map(|own| own.0);
        all.all(|v| whole(v * parts))
    })?;
    let turning = steps.iter().find(|own| own.1);
    let mut rows: Vec<[i64; 3]> = Vec::new();
    for (step, reverses) in steps {
        let plus = |by: f64, other: Vector| -> [i64; 3] {
            std::array::from_fn(|i| (parts * (step[i] + by * other[i])).round() as i64)
        };
        match turning {
            Some((other, _)) if *reverses => {
                rows.extend([plus(1.0, *other), plus(-1.0, *other)]);
            }
            _ => rows.push(plus(0.0, [0.0; 3])),
        }
    }
    let mut basis = [[0; 3]; 3];
    for (column, made) in basis.iter_mut().enumerate() {
        loop {
            rows.retain(|row| *row != [0; 3]);
            let filled = rows.iter().filter(|row| row[column] != 0);
            let Some(least) = filled.copied().min_by_key(|row| row[column].abs()) else {
                break;
            };
            *made = least;
            let mut reduced = false;
            let mut met = false;
            for row in &mut rows {
                if *row == least && !met {
                    met = true;
                    continue;
                }
                let times = row[column].div_euclid(least[column]);
                reduced |= times != 0;
                for i in 0..3 {
                    row[i] -= times * least[i];
                }
            }
            if !reduced {
                rows.retain(|row| *row != least);
                break;
            }
        }
    }
    Some(Matrix3::from_fn(|i, j| basis[j][i] as f64 / parts))
}

/// Of the translations, those along the axes too, and one operation for each rotation. The cell
/// has its edges as columns.
pub fn identified(
    steps: &[(Vector, bool)],
    turns: &[(Rotation, Vector, bool)],
    cell: &Matrix3<f64>,
) -> Option<Found> {
    // `MagneticSpaceGroup::from_lattice` of moyo 0.15 multiplies the reduction from the wrong
    // side, so the axes are reduced here.
    let basis = primitive(steps)?;
    let lattice = Lattice {
        basis: cell * basis,
    };
    let basis = basis * lattice.minkowski_reduce().ok()?.1.map(f64::from);
    let back = basis.try_inverse()?;
    let turning = steps.iter().find(|own| own.1);
    let mut all = Vec::new();
    for (rotation, shift, reverses) in turns {
        let rotation = (back * matrix(rotation) * basis).map(|v| v.round() as i32);
        for (step, other) in [([0.0; 3], false)].iter().chain(turning) {
            let shift = back * (Vector3::from(*shift) + Vector3::from(*step));
            let shift = shift.map(within);
            all.push(MagneticOperation::new(rotation, shift, reverses != other));
        }
    }
    let found = MagneticSpaceGroup::new(&all, 1.0e-4).ok()?;
    let centring = MagneticHallSymbol::from_uni_number(found.uni_number)?.centering;
    let axes = basis * found.transformation.linear_as_f64();
    let mut axes = axes * centring.linear().map(f64::from);
    let origin = basis * found.transformation.origin_shift;
    let bns = get_magnetic_space_group_type(found.uni_number)?.bns_number;
    if let Some((_, [a, b])) = EXCHANGED.iter().find(|own| own.0 == bns) {
        axes.swap_columns(*a, *b);
    }
    Some((found.uni_number, axes, origin.map(within).into()))
}

/// What the operations are in the tables: the group, and its axes and origin in those they are in.
pub fn known(own: &Operations) -> Option<(&'static MagneticGroupOf, Affine)> {
    let units = ONE.map(|row| (row.map(f64::from), false));
    let steps = own.lattice.iter().map(|own| (own.shift, own.reverses));
    let steps: Vec<_> = units.into_iter().chain(steps).collect();
    let turns = own.turns.iter();
    let turns: Vec<_> = turns
        .map(|own| (own.rotation, own.shift, own.reverses))
        .collect();
    let rotations = own.turns.iter().map(|own| own.rotation).collect();
    let metric = any_metric(&rotations);
    let cell = Matrix3::from_fn(|i, j| metric[i][j]).cholesky()?;
    let (serial, axes, origin) = identified(&steps, &turns, &cell.l().transpose())?;
    let table = Operations::of(serial)?;
    let is = |axes: &Matrix3<f64>, origin: Vector| {
        let rows = std::array::from_fn(|j| std::array::from_fn(|i| axes[(i, j)]));
        axes.determinant() > 0.0 && own.with(&rows, origin).is_ok_and(|own| own.is(&table))
    };
    let (axes, origin) = in_tables(is, || Some((axes, origin)))?;
    let to = Affine {
        linear: std::array::from_fn(|i| std::array::from_fn(|j| axes[(i, j)])),
        shift: origin,
    };
    let group = MAGNETIC.iter().find(|own| own.serial == serial)?;
    Some((group, to))
}

/// Axes and origin for which the operations are those of the tables: the own ones in another order
/// if they do, else those that were found, right-handed again.
pub fn in_tables(
    is: impl Fn(&Matrix3<f64>, Vector) -> bool,
    found: impl FnOnce() -> Option<(Matrix3<f64>, Vector)>,
) -> Option<(Matrix3<f64>, Vector)> {
    if let Some(axes) = proper().into_iter().find(|axes| is(axes, [0.0; 3])) {
        return Some((axes, [0.0; 3]));
    }
    let (axes, origin) = found()?;
    // The glide planes may lie by quarters of an axis elsewhere with the other hand.
    (0..64_u8).find_map(|quarters| {
        let moved = |i: u8| f64::from(quarters >> (2 * i) & 3) / 4.0;
        let shift = axes * Vector3::new(moved(0), moved(1), moved(2));
        let origin: Vector = std::array::from_fn(|i| within(origin[i] + shift[i]));
        let hands = (0..8_u8).map(|way| {
            let sign = |j: usize| if way >> j & 1 == 1 { -1.0 } else { 1.0 };
            Matrix3::from_fn(|i, j| sign(j) * axes[(i, j)])
        });
        let hands = hands.filter(|own| is(own, origin));
        let backward = |own: &Matrix3<f64>| own.iter().filter(|v| **v < 0.0).count();
        Some((hands.min_by_key(backward)?, origin))
    })
}

/// The axes exchanged and turned round, right-handed, with the fewest changes first.
fn proper() -> Vec<Matrix3<f64>> {
    let mut all: Vec<Matrix3<f64>> = Vec::new();
    for order in [
        [0, 1, 2],
        [1, 2, 0],
        [2, 0, 1],
        [1, 0, 2],
        [0, 2, 1],
        [2, 1, 0],
    ] {
        for way in 0..8_u8 {
            let axes = Matrix3::from_fn(|i, j| match (order[j] == i, way >> j & 1) {
                (false, _) => 0.0,
                (true, 0) => 1.0,
                (true, _) => -1.0,
            });
            if axes.determinant() > 0.0 {
                all.push(axes);
            }
        }
    }
    all
}
