//! Which space group of the tables a set of operations is, with what axes and origin, and the
//! Wyckoff positions the tables have for it.

use crate::engine::{centring_vectors, setting_symbol};
use moyo::base::{Operation, Transformation};
use moyo::data::{
    HallSymbolEntry, Setting, arithmetic_crystal_class_entry, hall_symbol_entry,
    iter_wyckoff_positions_from_hall_number,
};
use nalgebra::{Matrix3, Vector3};
use phasesmith_crystallography::{SpaceGroup, SymmetryOperation};
use phasesmith_io::{SpaceGroupInfo, space_group_by_hall_symbol};

use crate::crystal::affine::{Affine, TINY, whole};
use crate::crystal::lattice::{
    self, Matrix, Vector, any_metric, inverse, laue, primitive, product, times,
};
use crate::crystal::{CrystalError, refuse};

/// A setting of the tables.
#[derive(Clone)]
pub struct Known {
    pub info: SpaceGroupInfo,
    entry: HallSymbolEntry,
    /// From coordinates of the setting to those of the group that was asked about.
    pub to: Affine,
}

pub struct Letter {
    pub letter: char,
    pub multiplicity: usize,
    pub site_symmetry: &'static str,
    /// The first position, in coordinates of the setting.
    pub first: Affine,
}

impl Known {
    fn of_hall_number(number: i32, to: Affine) -> Option<Self> {
        let entry = hall_symbol_entry(number)?;
        let info = space_group_by_hall_symbol(entry.hall_symbol).ok()?;
        Some(Self { info, entry, to })
    }

    /// A setting itself.
    pub fn table(info: &SpaceGroupInfo) -> Option<Self> {
        // Not by the Hall symbols, which the two tables write differently for some groups.
        (1..=530)
            .filter_map(|number| Self::of_hall_number(number, Affine::IDENTITY))
            .find(|own| own.info.space_group == info.space_group)
    }

    pub fn symbol(&self) -> String {
        setting_symbol(&self.info)
    }

    /// The point group as the lattice has it, `-42m`, without the letter of the lattice.
    pub fn crystal_class(&self) -> &'static str {
        let own = arithmetic_crystal_class_entry(self.entry.arithmetic_number);
        own.map_or("", |own| {
            own.symbol
                .trim_end_matches(|c: char| c.is_ascii_uppercase())
        })
    }

    pub fn letters(&self) -> Vec<Letter> {
        iter_wyckoff_positions_from_hall_number(self.entry.hall_number)
            .filter_map(|own| {
                Some(Letter {
                    letter: own.letter,
                    multiplicity: own.multiplicity,
                    site_symmetry: own.site_symmetry,
                    first: Affine::from_text(own.coordinates)?,
                })
            })
            .collect()
    }

    /// The position a point is on; `within` is in fractions of the cell of the setting.
    pub fn letter_of(&self, point: Vector, within: f64) -> Option<Letter> {
        let own = self.to.inverse().at(point);
        let orbit: Vec<Vector> = (self.info.space_group.operations().iter())
            .map(|operation| Affine::of(operation).at(own))
            .collect();
        // The general position is the first, then they fall.
        let mut letters = self.letters();
        letters.reverse();
        (letters.into_iter()).find(|letter| {
            let nearest = Nearest::new(&letter.first);
            orbit.iter().any(|x| nearest.passes(*x, within))
        })
    }
}

/// A point, line or plane of positions.
struct Nearest {
    on: Affine,
    /// Onto the directions it runs along.
    along: Matrix,
}

impl Nearest {
    fn new(position: &Affine) -> Self {
        // Gram-Schmidt on the columns.
        let mut base: Vec<Vector> = Vec::new();
        for column in lattice::transposed(&position.linear) {
            let mut left = column;
            for own in &base {
                let on: f64 = (0..3).map(|i| left[i] * own[i]).sum();
                left = std::array::from_fn(|i| left[i] - on * own[i]);
            }
            let size = left.iter().map(|v| v * v).sum::<f64>().sqrt();
            if size > TINY {
                base.push(left.map(|v| v / size));
            }
        }
        let along = std::array::from_fn(|i| {
            std::array::from_fn(|j| base.iter().map(|own| own[i] * own[j]).sum())
        });
        Self {
            on: *position,
            along,
        }
    }

    fn passes(&self, x: Vector, within: f64) -> bool {
        (0..125).any(|number: i32| {
            let cells = [number % 5, number / 5 % 5, number / 25].map(|n| f64::from(n - 2));
            let from: Vector =
                std::array::from_fn(|i| x[i].rem_euclid(1.0) + cells[i] - self.on.shift[i]);
            let on = times(&self.along, from);
            (0..3).all(|i| (from[i] - on[i]).abs() < within)
        })
    }
}

/// Whether the operations of the setting, brought to the coordinates of the group, are the group's.
fn agrees(known: &Known, group: &SpaceGroup) -> bool {
    let back = known.to.inverse();
    let mut lattice = centring_vectors(group);
    lattice.push([0.0; 3]);
    let ours: Vec<Affine> = group.operations().iter().map(Affine::of).collect();
    let theirs = known.info.space_group.operations();
    let size = lattice::determinant(&known.to.linear).abs();
    let as_many = theirs.len() as f64 - size * ours.len() as f64;
    let mut unit = [0, 1, 2].map(|i| Vector::from([0, 1, 2].map(|j| f64::from(u8::from(i == j)))));
    // The steps along the axes of the setting are translations of the group.
    unit = unit.map(|own| times(&known.to.linear, own));
    let translates = unit.iter().all(|step| {
        lattice
            .iter()
            .any(|own| (0..3).all(|i| whole(step[i] - own[i])))
    });
    as_many.abs() < TINY
        && translates
        && theirs.iter().all(|own| {
            let own = known.to.after(&Affine::of(own)).after(&back);
            ours.iter().any(|ours| ours.same_place(&own))
        })
}

/// If the operations are those of a setting of the tables as they are.
pub fn of_table(group: &SpaceGroup) -> Option<Known> {
    (1..=530)
        .filter_map(|number| Known::of_hall_number(number, Affine::IDENTITY))
        .find(|own| agrees(own, group))
}

/// With the axes and origin of the standard setting of the tables.
pub fn identify(group: &SpaceGroup) -> Result<Known, CrystalError> {
    from_shortest(group, &any_metric(&laue(group)))
}

/// The axes and origin that bring a crystal to the standard setting of the tables, in the present
/// ones: a, b, c by rows. A triclinic or monoclinic cell gets the shortest axes that leave the
/// symbol as it is, with an angle β from 90° on.
pub struct Standard {
    pub symbol: String,
    pub number: i32,
    pub axes: Matrix,
    pub origin: Vector,
}

pub fn standard(group: &SpaceGroup, cell: [f64; 6]) -> Result<Standard, CrystalError> {
    let metric = lattice::metric(cell)?;
    let mut known = from_shortest(group, &metric)?;
    if (3..=15).contains(&known.info.number) {
        let mut best = f64::INFINITY;
        let mut to = known.to;
        for number in 0..2 * 5_i32.pow(4) {
            let step = |n: i32| f64::from(number / 2 / 5_i32.pow(n as u32) % 5 - 2);
            let [p, q, r, s] = [0, 1, 2, 3].map(step);
            let b = if number % 2 == 0 { 1.0 } else { -1.0 };
            let linear = [[p, 0.0, q], [0.0, b, 0.0], [r, 0.0, s]];
            if (lattice::determinant(&linear) - 1.0).abs() > TINY {
                continue;
            }
            let own = known.to.after(&Affine {
                linear,
                shift: [0.0; 3],
            });
            let axes = lattice::transposed(&own.linear);
            let [a, _, c, _, beta, _] =
                lattice::cell(&product(&axes, &product(&metric, &own.linear)));
            if a + c > best - 1.0e-6 || beta < 90.0 - 1.0e-6 {
                continue;
            }
            let tried = Known {
                to: own,
                ..known.clone()
            };
            if agrees(&tried, group) {
                best = a + c;
                to = own;
            }
        }
        known.to = to;
    }
    // Several axes can be standard, all permutations in P 2 2 2: then the present ones stay.
    let here = Known {
        to: Affine::IDENTITY,
        ..known.clone()
    };
    let edges = |own: &Affine| {
        let axes = lattice::transposed(&own.linear);
        let [a, b, c, _, beta, _] = lattice::cell(&product(&axes, &product(&metric, &own.linear)));
        (a + b + c, beta)
    };
    let (present, beta) = edges(&here.to);
    let upright = !(3..=15).contains(&known.info.number) || beta > 90.0 - 1.0e-6;
    if upright && present < edges(&known.to).0 + 1.0e-6 && agrees(&here, group) {
        known = here;
    }
    Ok(Standard {
        symbol: known.symbol(),
        number: known.info.number,
        axes: lattice::transposed(&known.to.linear),
        origin: known.to.shift,
    })
}

fn from_shortest(group: &SpaceGroup, metric: &Matrix) -> Result<Known, CrystalError> {
    let basis = primitive(group, metric);
    let mut first: Vec<SymmetryOperation> = Vec::new();
    for own in group.operations() {
        if first.iter().all(|had| had.rotation() != own.rotation()) {
            first.push(*own);
        }
    }
    let to_primitive = inverse(&basis);
    let operations: Vec<Operation> = (first.iter())
        .map(|own| {
            let own = Affine::of(own);
            let turned = product(&to_primitive, &product(&own.linear, &basis));
            Operation::new(
                Matrix3::from_fn(|i, j| turned[i][j].round() as i32),
                Vector3::from(times(&to_primitive, own.shift)),
            )
        })
        .collect();
    // Of the shortest edges already, so that the lattice need not be reduced again.
    let found = moyo::identify::SpaceGroup::new(&operations, Setting::Standard, 1.0e-4).ok();
    let known = found.and_then(|found| {
        let entry = hall_symbol_entry(found.hall_number)?;
        let cell = Transformation::from_linear(entry.centering.linear());
        let linear = found.transformation.linear * cell.linear;
        let linear: Matrix =
            std::array::from_fn(|i| std::array::from_fn(|j| f64::from(linear[(i, j)])));
        let shift = found.transformation.origin_shift_as_array();
        let to = Affine {
            linear: product(&basis, &linear),
            shift: times(&basis, shift).map(tidy),
        };
        Known::of_hall_number(found.hall_number, to)
    });
    match known {
        Some(own) if agrees(&own, group) => Ok(own),
        _ => refuse("the tables have no space group with these operations"),
    }
}

/// An origin found by solving equations is a fraction but for rounding.
fn tidy(v: f64) -> f64 {
    let near = |n: &i32| {
        let own = v * f64::from(*n);
        (own - own.round()).abs() < 1.0e-7
    };
    let own = (1..=648).find(near).map(f64::from);
    let own = own.map_or(v, |n| (v * n).round() / n);
    own.rem_euclid(1.0)
}

#[cfg(test)]
mod tests {
    use super::*;
    use phasesmith_io::space_group_by_number;

    /// Every setting of the tables is found again from its operations alone.
    #[test]
    fn all_settings_are_identified() {
        for number in 1..=530 {
            let own = Known::of_hall_number(number, Affine::IDENTITY).unwrap();
            assert!(agrees(&own, &own.info.space_group));
            let found = identify(&own.info.space_group);
            let found = found.unwrap_or_else(|error| panic!("{number} {}: {error}", own.symbol()));
            assert_eq!(found.info.number, own.info.number, "{number}");
        }
    }

    /// A cell that is far from the usual one comes back to it, with the glide as the tables have it.
    #[test]
    fn a_monoclinic_cell_gets_its_shortest_axes() {
        let metric = lattice::metric([7.0, 9.0, 6.0, 90.0, 97.0, 90.0]).unwrap();
        let group = space_group_by_number(14).unwrap().space_group;
        let texts = |own: &Affine| {
            let back = own.inverse();
            let all = group.operations().iter();
            all.map(|one| back.after(&Affine::of(one)).after(own).text())
                .collect::<Vec<_>>()
        };
        for axes in ["a+c,b,c", "a-2c,b,c", "-a-c,b,a", "c,a,b"] {
            let axes = Affine::from_axes(axes).unwrap();
            let own: Vec<SymmetryOperation> = (texts(&axes).iter())
                .map(|text| crate::engine::parse_operation(text).unwrap())
                .collect();
            let own = crate::engine::space_group(&own).unwrap();
            let turned = product(
                &lattice::transposed(&axes.linear),
                &product(&metric, &axes.linear),
            );
            let found = standard(&own, lattice::cell(&turned)).unwrap();
            assert_eq!(found.number, 14);
            assert!((lattice::determinant(&found.axes) - 1.0).abs() < TINY);
            let there = product(
                &found.axes,
                &product(&turned, &lattice::transposed(&found.axes)),
            );
            let there = lattice::cell(&there);
            let usual = [7.0, 9.0, 6.0, 90.0, 97.0, 90.0];
            let off = there.iter().zip(usual).map(|(a, b)| (a - b).abs());
            assert!(off.fold(0.0, f64::max) < 1.0e-6, "{there:?}");
        }
    }

    /// The orbit of the first position of each letter has as many points as the letter says, and
    /// the letter of a point on it is that one.
    #[test]
    fn positions_have_their_multiplicities() {
        for number in 1..=230 {
            let own = Known::table(&space_group_by_number(number).unwrap()).unwrap();
            for letter in own.letters() {
                let mut orbit: Vec<Affine> = Vec::new();
                for operation in own.info.space_group.operations() {
                    let image = Affine::of(operation).after(&letter.first);
                    if orbit.iter().all(|had| !had.same_place(&image)) {
                        orbit.push(image);
                    }
                }
                let which = format!("{number} {}", letter.letter);
                assert_eq!(orbit.len(), letter.multiplicity, "{which}");
                let point = orbit[orbit.len() - 1].at([0.0873, 0.2191, 0.3407]);
                let found = own.letter_of(point, 1.0e-4);
                let found =
                    found.unwrap_or_else(|| panic!("{which} {point:?} {}", letter.first.text()));
                assert_eq!(found.letter, letter.letter, "{which}");
            }
        }
    }
}
