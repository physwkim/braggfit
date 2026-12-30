use crate::intensity::modulated::{
    check_derivatives, check_sums, general, harmonic, lengths, windowed,
};
use crate::intensity::support::{
    M, V, assert_same, axes, combine, cross, dot, factor, merge, of, reciprocal,
};
use braggfit::magnetic::{
    Complex64, Displacement, Error, Harmonic, LENGTH_PER_MAGNETON, Magnetism, ModulatedAtom,
    ModulatedModel, ModulatedStructure, Operation, Period, Satellite, Vibration, Window,
};
use std::collections::BTreeSet;
use std::f64::consts::{PI, TAU};

/// (x, y) goes to (`rotation`·x + `translation`, `index`·x + `waves`·y + `shift`).
#[derive(Clone, Copy)]
struct Op {
    rotation: M,
    translation: V,
    time: f64,
    index: M,
    waves: M,
    shift: V,
}

const ZERO: M = [[0.0; 3]; 3];
const ONE: M = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];

fn product(a: &M, b: &M) -> M {
    std::array::from_fn(|i| std::array::from_fn(|j| (0..3).map(|m| a[i][m] * b[m][j]).sum()))
}

fn inverse(m: &M) -> M {
    let columns = reciprocal(m);
    std::array::from_fn(|i| std::array::from_fn(|j| columns[j][i]))
}

/// The powers of one operation, which is of this order but for a lattice translation.
fn powers(op: Op, order: usize) -> Vec<Op> {
    let one = Op {
        rotation: ONE,
        translation: [0.0; 3],
        time: 1.0,
        index: ZERO,
        waves: ONE,
        shift: [0.0; 3],
    };
    let next = |old: &Op| {
        let [moved, along, delayed] = [
            of(&op.rotation, old.translation),
            of(&op.index, old.translation),
            of(&op.waves, old.shift),
        ];
        let [a, b] = [
            product(&op.index, &old.rotation),
            product(&op.waves, &old.index),
        ];
        Some(Op {
            rotation: product(&op.rotation, &old.rotation),
            translation: std::array::from_fn(|i| moved[i] + op.translation[i]),
            time: op.time * old.time,
            index: std::array::from_fn(|i| std::array::from_fn(|j| a[i][j] + b[i][j])),
            waves: product(&op.waves, &old.waves),
            shift: std::array::from_fn(|i| along[i] + delayed[i] + op.shift[i]),
        })
    };
    std::iter::successors(Some(one), next).take(order).collect()
}

struct Case {
    text: &'static str,
    ops: Vec<Op>,
    model: ModulatedModel,
    /// Cells after which the waves come back, by axis.
    size: [i32; 3],
}

/// Four of them, the last two weak.
fn waves<T: Copy>(given: &[T], weaker: impl Fn(T) -> T) -> Vec<T> {
    let first = given.iter().copied();
    first.chain(given.iter().map(|w| weaker(*w))).collect()
}

fn rich(turn: f64) -> ModulatedAtom {
    let mut atom = general(turn);
    let half = |w: Harmonic| harmonic(w.sine.map(|c| 0.4 * c), w.cosine.map(|c| -0.3 * c));
    atom.fillings = waves(&atom.fillings, |[c, s]| [0.4 * s, 0.3 * c]);
    atom.shifts = waves(&atom.shifts, half);
    atom.vibrations = waves(&atom.vibrations, |w| Vibration {
        cosine: w.sine.map(|c| 0.5 * c),
        sine: w.cosine.map(|c| -0.4 * c),
    });
    let magnetism = atom.magnetism.as_mut().unwrap();
    magnetism.waves = waves(&magnetism.waves, half);
    atom
}

/// On the fourfold axis: u(x₄, x₅) turned is u(−x₅, x₄).
fn on_the_axis() -> ModulatedAtom {
    ModulatedAtom {
        position: [0.0, 0.0, 0.37],
        occupancy: 0.9,
        displacement: Displacement::Anisotropic([0.01, 0.01, 0.014, 0.0, 0.0, 0.0]),
        fillings: vec![[0.08, 0.0], [0.08, 0.0]],
        shifts: vec![
            harmonic([0.0, 0.0, 0.011], [0.013, 0.004, 0.0]),
            harmonic([0.0, 0.0, 0.011], [-0.004, 0.013, 0.0]),
        ],
        vibrations: vec![
            Vibration {
                cosine: [0.002, 0.001, 0.003, 0.0, 0.0, 0.0],
                sine: [0.0; 6],
            },
            Vibration {
                cosine: [0.001, 0.002, 0.003, 0.0, 0.0, 0.0],
                sine: [0.0; 6],
            },
        ],
        window: None,
        magnetism: Some(Magnetism {
            form_factor: factor(15.0),
            mean: [0.0, 0.0, 0.6],
            waves: vec![
                harmonic([0.0, 0.0, 1.1], [0.0, 1.4, 0.0]),
                harmonic([0.0, 0.0, 1.1], [-1.4, 0.0, 0.0]),
            ],
        }),
    }
}

const PAIRS: [[i32; 3]; 4] = [[1, 0, 0], [0, 1, 0], [1, 1, 0], [1, -1, 0]];

/// A fourfold axis that takes the one wave to the other, less a vector of the lattice.
fn fourfold(order: u32) -> Case {
    let a = 13.0 / 34.0;
    let turn = [[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]];
    Case {
        text: "-y,x,z+1/2,x-x5,-y+x4+1/4,-1",
        ops: powers(
            Op {
                rotation: turn,
                translation: [0.0, 0.0, 0.5],
                time: -1.0,
                index: [[1.0, 0.0, 0.0], [0.0, -1.0, 0.0], [0.0; 3]],
                waves: turn,
                shift: [0.0, 0.25, 0.0],
            },
            4,
        ),
        model: ModulatedModel {
            cell: [5.2, 5.2, 6.1, 90.0, 90.0, 90.0],
            operations: Vec::new(),
            waves: vec![[a, 0.5, 0.0], [0.5, a, 0.0]],
            harmonics: PAIRS.to_vec(),
            satellites: Vec::new(),
            period: Period::Incommensurate { order },
            atoms: vec![rich(1.0)],
        },
        size: [34, 34, 1],
    }
}

/// The same axis without a screw, a time reversal or a change of lattice, with an atom on it.
fn on_a_fourfold(order: u32) -> Case {
    let a = 13.0 / 34.0;
    let turn = [[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]];
    let mut case = fourfold(order);
    case.text = "-y,x,z,-x5,x4";
    case.ops = powers(
        Op {
            rotation: turn,
            translation: [0.0; 3],
            time: 1.0,
            index: ZERO,
            waves: turn,
            shift: [0.0; 3],
        },
        4,
    );
    case.model.waves = vec![[a, 0.0, 0.0], [0.0, a, 0.0]];
    case.model.atoms = vec![rich(1.0), on_the_axis()];
    case
}

/// A threefold axis, under which three waves add up to nothing: two are independent.
fn threefold(order: u32) -> Case {
    let a = 8.0 / 21.0;
    let turn = [[0.0, -1.0, 0.0], [1.0, -1.0, 0.0], [0.0, 0.0, 1.0]];
    let mut atom = general(1.0);
    let third = |w: &Harmonic| harmonic(w.sine, w.cosine.map(|c| -c));
    atom.shifts.push(third(&atom.shifts[1]));
    let magnetism = atom.magnetism.as_mut().unwrap();
    magnetism.waves.push(third(&magnetism.waves[0]));
    Case {
        text: "-y,x-y,z+1/3,-x5,x4-x5+1/3",
        ops: powers(
            Op {
                rotation: turn,
                translation: [0.0, 0.0, 1.0 / 3.0],
                time: 1.0,
                index: ZERO,
                waves: turn,
                shift: [0.0, 1.0 / 3.0, 0.0],
            },
            3,
        ),
        model: ModulatedModel {
            cell: [5.2, 5.2, 6.1, 90.0, 90.0, 120.0],
            operations: Vec::new(),
            waves: vec![[a, 0.0, 0.0], [0.0, a, 0.0]],
            harmonics: vec![[1, 0, 0], [0, 1, 0], [1, -1, 0]],
            satellites: Vec::new(),
            period: Period::Incommensurate { order },
            atoms: vec![atom],
        },
        size: [21, 21, 1],
    }
}

/// Three waves that a threefold axis along the diagonal of a cube takes to each other.
fn cubic(order: u32) -> Case {
    let a = 5.0 / 13.0;
    let turn = [[0.0, 0.0, 1.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]];
    let mut atom = general(1.0);
    atom.fillings = vec![[0.05, -0.04]];
    atom.vibrations.clear();
    for list in [
        &mut atom.shifts,
        &mut atom.magnetism.as_mut().unwrap().waves,
    ] {
        list.truncate(1);
    }
    Case {
        text: "z,x,y,x6,x4,x5",
        ops: powers(
            Op {
                rotation: turn,
                translation: [0.0; 3],
                time: 1.0,
                index: ZERO,
                waves: turn,
                shift: [0.0; 3],
            },
            3,
        ),
        model: ModulatedModel {
            cell: [4.6, 4.6, 4.6, 90.0, 90.0, 90.0],
            operations: Vec::new(),
            waves: vec![[a, 0.0, 0.0], [0.0, a, 0.0], [0.0, 0.0, a]],
            harmonics: vec![[1, 0, 0], [0, 1, 0], [0, 0, 1]],
            satellites: Vec::new(),
            period: Period::Incommensurate { order },
            atoms: vec![atom],
        },
        size: [13; 3],
    }
}

impl Case {
    fn model(&self) -> ModulatedModel {
        ModulatedModel {
            operations: vec![Operation::parse(self.text).unwrap()],
            ..self.model.clone()
        }
    }

    fn structure(&self) -> ModulatedStructure {
        ModulatedStructure::new(self.model()).unwrap()
    }

    /// x₄, x₅ and x₆.
    fn along(&self, r: V) -> V {
        let waves = &self.model.waves;
        std::array::from_fn(|i| waves.get(i).map_or(0.0, |k| dot(*k, r)))
    }

    /// Every atom of the block in Cartesian axes: place, number, weight, U and moment.
    fn block(&self) -> Vec<(V, usize, f64, M, V)> {
        let axes = axes(self.model.cell);
        let stars = reciprocal(&axes);
        let length = |v: V| dot(v, v).sqrt();
        let mut points = Vec::new();
        for (number, atom) in self.model.atoms.iter().enumerate() {
            let image = |op: &Op, x: V| -> V {
                let turned = of(&op.rotation, x);
                std::array::from_fn(|a| turned[a] + op.translation[a])
            };
            let copies = self.ops.iter().filter(|op| {
                let new = image(op, atom.position);
                (0..3).all(|a| ((new[a] - atom.position[a]) % 1.0).abs() < 1.0e-9)
            });
            let copies = copies.count() as f64;
            for op in &self.ops {
                let back = inverse(&op.waves);
                let determinant = dot(op.rotation[0], cross(op.rotation[1], op.rotation[2]));
                let turn = |v: V| {
                    let parts: V = std::array::from_fn(|i| dot(stars[i], v));
                    combine(&axes, of(&op.rotation, parts))
                };
                let columns: M = std::array::from_fn(|i| turn(ONE[i]));
                for n in 0..self.size.iter().product::<i32>() {
                    let [a, b, _] = self.size;
                    let cell = [n % a, n / a % b, n / (a * b)].map(f64::from);
                    let x: V = std::array::from_fn(|i| cell[i] + atom.position[i]);
                    let new = image(op, x);
                    let there = self.along(new);
                    let moved = of(&op.index, x);
                    let rest = std::array::from_fn(|i| there[i] - moved[i] - op.shift[i]);
                    let own = of(&back, rest);
                    // Of every combination of the waves, there: its cosine and its sine.
                    let parts: Vec<(f64, f64)> = (self.model.harmonics.iter())
                        .map(|h| TAU * dot(h.map(f64::from), own))
                        .map(|angle| (angle.cos(), angle.sin()))
                        .collect();
                    let sum = |pairs: Vec<(f64, f64)>| -> f64 {
                        let terms = pairs.iter().zip(&parts);
                        terms.map(|((c, s), own)| c * own.0 + s * own.1).sum()
                    };
                    let of_three = |list: &[Harmonic]| -> V {
                        std::array::from_fn(|a| {
                            sum(list.iter().map(|w| (w.cosine[a], w.sine[a])).collect())
                        })
                    };
                    let shift = of(&op.rotation, of_three(&atom.shifts));
                    let filling = sum(atom.fillings.iter().map(|w| (w[0], w[1])).collect());
                    let mean = match atom.displacement {
                        Displacement::Isotropic(_) => panic!("written for tensors"),
                        Displacement::Anisotropic(u) => u,
                    };
                    let u: [f64; 6] = std::array::from_fn(|c| {
                        let waves = atom.vibrations.iter();
                        mean[c] + sum(waves.map(|w| (w.cosine[c], w.sine[c])).collect())
                    });
                    let full = [[u[0], u[5], u[4]], [u[5], u[1], u[3]], [u[4], u[3], u[2]]];
                    let mut spread = ZERO;
                    for n in 0..9 {
                        let (i, j) = (n / 3, n % 3);
                        let u = full[i][j] * length(stars[i]) * length(stars[j]);
                        let [v, w] = [turn(axes[i]), turn(axes[j])];
                        for (c, line) in spread.iter_mut().enumerate() {
                            for (d, entry) in line.iter_mut().enumerate() {
                                *entry += u * v[c] * w[d];
                            }
                        }
                    }
                    let moment = atom.magnetism.as_ref().map_or([0.0; 3], |m| {
                        let waves = of_three(&m.waves);
                        let along: V =
                            std::array::from_fn(|a| (m.mean[a] + waves[a]) / length(axes[a]));
                        let flat = combine(&axes, along);
                        std::array::from_fn(|c| {
                            let turned: f64 = (0..3).map(|i| columns[i][c] * flat[i]).sum();
                            determinant * op.time * turned
                        })
                    });
                    let place = combine(&axes, std::array::from_fn(|a| new[a] + shift[a]));
                    let weight = (atom.occupancy + filling) / copies;
                    points.push((place, number, weight, spread, moment));
                }
            }
        }
        points
    }

    fn direct(&self, points: &[(V, usize, f64, M, V)], hkl: [i32; 3], orders: [i32; 3]) -> f64 {
        let stars = reciprocal(&axes(self.model.cell));
        let q = combine(&stars, self.vector(hkl, orders));
        let square = dot(q, q);
        let mut nuclear = Complex64::ZERO;
        let mut magnetic = [Complex64::ZERO; 3];
        let factors: Vec<f64> = (self.model.atoms.iter())
            .map(|a| a.magnetism.as_ref().unwrap().form_factor.at(square / 4.0).0)
            .collect();
        for (place, atom, weight, spread, moment) in points {
            let damping = (-2.0 * PI * PI * dot(q, of(spread, q))).exp();
            let wave = weight * damping * Complex64::cis(TAU * dot(q, *place));
            nuclear += lengths(*atom, square / 4.0).0 * wave;
            let along = dot(q, *moment) / square;
            for a in 0..3 {
                magnetic[a] +=
                    LENGTH_PER_MAGNETON * factors[*atom] * (moment[a] - along * q[a]) * wave;
            }
        }
        let magnetic: f64 = magnetic.iter().map(|c| c.norm_sqr()).sum();
        let cells: i32 = self.size.iter().product();
        (nuclear.norm_sqr() + magnetic) / f64::from(cells).powi(2)
    }

    fn vector(&self, hkl: [i32; 3], orders: [i32; 3]) -> V {
        std::array::from_fn(|a| {
            let waves = self.model.waves.iter().zip(orders);
            f64::from(hkl[a]) + waves.map(|(k, m)| f64::from(m) * k[a]).sum::<f64>()
        })
    }

    /// Every reflection by itself, and all lines from every set of indices with the orders that
    /// the list holds.
    fn check(&self, smallest: f64) {
        let structure = self.structure();
        let list = structure.reflections(smallest).unwrap();
        let points = self.block();
        let found: Vec<f64> = (list.iter())
            .map(|r| structure.evaluate(r, lengths).intensity)
            .collect();
        let strongest = found.iter().copied().fold(0.0, f64::max);
        for (r, found) in list.iter().zip(&found) {
            // Without a centre an atom that absorbs makes the two of a Friedel pair differ.
            let pair = [1, -1].map(|sign| {
                self.direct(&points, r.hkl.map(|i| sign * i), r.orders.map(|m| sign * m))
            });
            let expected = 0.5 * (pair[0] + pair[1]) * f64::from(r.multiplicity);
            assert!(
                (found - expected).abs() < 1.0e-9 * expected + 1.0e-11 * strongest,
                "{r:?}: {found} {expected}"
            );
        }
        let mut orders: BTreeSet<[i32; 3]> = BTreeSet::new();
        for r in &list {
            for op in &self.ops {
                let turned: [i32; 3] = std::array::from_fn(|j| {
                    let parts = (0..3).map(|i| f64::from(r.orders[i]) * op.waves[i][j]);
                    parts.sum::<f64>().round() as i32
                });
                orders.extend([turned, turned.map(|m| -m)]);
            }
        }
        let axes = axes(self.model.cell);
        let stars = reciprocal(&axes);
        let mut expected = Vec::new();
        for orders in orders {
            let start = self.vector([0; 3], orders);
            let range = |a: usize| {
                let end = dot(axes[a], axes[a]).sqrt() / smallest;
                (-end - start[a]).floor() as i32..=(end - start[a]).ceil() as i32
            };
            for h in range(0) {
                for k in range(1) {
                    for l in range(2) {
                        let q = combine(&stars, self.vector([h, k, l], orders));
                        let square = dot(q, q);
                        if square > 0.0 && square <= smallest.powi(-2) {
                            expected.push((square, self.direct(&points, [h, k, l], orders)));
                        }
                    }
                }
            }
        }
        let lines = list
            .iter()
            .zip(&found)
            .map(|(r, i)| (r.spacing.powi(-2), *i));
        assert_same(&merge(lines.collect()), &merge(expected));
    }
}

#[test]
fn a_fourfold_axis_that_exchanges_two_waves() {
    fourfold(2).check(2.4);
}

#[test]
fn an_atom_on_the_axis_that_exchanges_two_waves() {
    on_a_fourfold(2).check(2.4);
}

#[test]
fn a_threefold_axis_that_mixes_two_waves() {
    threefold(2).check(2.4);
}

#[test]
fn three_waves_of_a_cube() {
    cubic(2).check(3.0);
}

#[test]
fn derivatives_with_several_waves() {
    for case in [fourfold(2), threefold(2)] {
        check_derivatives(&case.model());
    }
}

#[test]
fn derivatives_with_three_waves() {
    check_derivatives(&cubic(2).model());
}

#[test]
fn the_sums_for_a_search_with_several_waves() {
    for case in [fourfold(1), threefold(1), cubic(1)] {
        let mut from = case.model();
        for atom in &mut from.atoms {
            atom.fillings.fill([0.0; 2]);
            atom.shifts.fill(Harmonic::default());
            atom.vibrations.fill(Vibration::default());
        }
        check_sums(&from, &case.model.atoms);
    }
}

/// The atoms of the whole cell, each with the waves that symmetry gives it, without symmetry.
#[test]
fn the_filled_cell_scatters_as_the_structure() {
    for mut case in [fourfold(1), on_a_fourfold(1), threefold(1), cubic(1)] {
        for atom in &mut case.model.atoms {
            atom.vibrations.clear();
            atom.displacement = Displacement::Isotropic(0.01);
        }
        let structure = case.structure();
        let atoms = structure.filled().into_iter().map(|own| {
            let from = &case.model.atoms[own.atom];
            let atom = ModulatedAtom {
                position: own.position,
                occupancy: own.occupancy,
                fillings: own.fillings,
                shifts: own.shifts,
                magnetism: Some(Magnetism {
                    form_factor: from.magnetism.as_ref().unwrap().form_factor.clone(),
                    mean: own.mean,
                    waves: own.moments,
                }),
                ..from.clone()
            };
            (own.atom, atom)
        });
        let (numbers, atoms): (Vec<_>, Vec<_>) = atoms.unzip();
        let cell = ModulatedStructure::new(ModulatedModel {
            atoms,
            ..case.model.clone()
        });
        let cell = cell.unwrap();
        for r in structure.reflections(2.0).unwrap() {
            let found = cell.evaluate(&r, |i, square| lengths(numbers[i], square));
            let expected = structure.evaluate(&r, lengths);
            let away = (found.intensity - expected.intensity).abs();
            assert!(away < 1.0e-9 * expected.intensity.max(1.0e-3), "{r:?}");
        }
    }
}

/// One atom without symmetry, in a window along this combination of two waves.
fn crenel(along: [i32; 3]) -> ModulatedModel {
    let mut atom = rich(1.0);
    let window = windowed(1.0).window.unwrap();
    atom.window = Some(Window { along, ..window });
    ModulatedModel {
        atoms: vec![atom],
        ..fourfold(2).model
    }
}

fn close(list: impl IntoIterator<Item = (Satellite, f64, f64)>) {
    let list: Vec<_> = list.into_iter().collect();
    let strongest = list.iter().fold(0.0, |most: f64, own| most.max(own.1));
    assert!(strongest > 0.0);
    for (r, expected, found) in list {
        let away = (found - expected).abs();
        assert!(away < 1.0e-9 * strongest, "{r:?}: {found} {expected}");
    }
}

/// By Simpson's rule across the window and equal steps along it.
#[test]
fn a_window_along_a_combination_gives_its_integral() {
    const ACROSS: u32 = 1000;
    const STEPS: u32 = 48;
    for along in [[1, 0, 0], [0, -1, 0], [1, 1, 0], [2, -1, 0]] {
        let mut model = crenel(along);
        let waves = [model.waves[0], model.waves[1]];
        let harmonics = model.harmonics.clone();
        model.atoms[0].magnetism = None;
        let atom = model.atoms[0].clone();
        let window = atom.window.as_ref().unwrap();
        let stars = reciprocal(&axes(model.cell));
        let structure = ModulatedStructure::new(model).unwrap();
        let Displacement::Anisotropic(mean) = atom.displacement else {
            panic!("written for tensors");
        };
        let axis = usize::from(along[0].abs() != 1);
        let list = structure.reflections(1.8).unwrap();
        close(list.into_iter().step_by(9).map(|r| {
            let h: V = std::array::from_fn(|a| {
                let orders = r.orders.map(f64::from);
                f64::from(r.hkl[a]) + orders[0] * waves[0][a] + orders[1] * waves[1][a]
            });
            let long: V = std::array::from_fn(|a| h[a] * dot(stars[a], stars[a]).sqrt());
            let mut sum = Complex64::ZERO;
            for n in 0..(ACROSS + 1) * STEPS {
                let (i, j) = (n / STEPS, n % STEPS);
                let t = 2.0 * f64::from(i) / f64::from(ACROSS) - 1.0;
                let weight = match i {
                    0 | ACROSS => 1.0,
                    i if i % 2 == 1 => 4.0,
                    _ => 2.0,
                };
                let mut x = [0.0; 3];
                x[1 - axis] = f64::from(j) / f64::from(STEPS);
                let rest = window.centre + 0.5 * window.width * t
                    - f64::from(along[1 - axis]) * x[1 - axis];
                x[axis] = rest / f64::from(along[axis]);
                let polynomials = [t, 1.5 * t * t - 0.5, 2.5 * t.powi(3) - 1.5 * t];
                let parts: Vec<(f64, f64)> = (harmonics.iter())
                    .map(|own| (TAU * dot(own.map(f64::from), x)).sin_cos())
                    .collect();
                let mut filling = atom.occupancy;
                for ([c, s], (sin, cos)) in atom.fillings.iter().zip(&parts) {
                    filling += c * cos + s * sin;
                }
                let shift: V = std::array::from_fn(|a| {
                    let waves = (atom.shifts.iter().zip(&parts))
                        .map(|(own, (sin, cos))| own.cosine[a] * cos + own.sine[a] * sin);
                    let within = window.shifts.iter().zip(polynomials);
                    waves.sum::<f64>() + within.map(|(own, p)| own[a] * p).sum::<f64>()
                });
                let u: [f64; 6] = std::array::from_fn(|c| {
                    let waves = (atom.vibrations.iter().zip(&parts))
                        .map(|(own, (sin, cos))| own.cosine[c] * cos + own.sine[c] * sin);
                    let within = window.vibrations.iter().zip(polynomials);
                    mean[c] + waves.sum::<f64>() + within.map(|(own, p)| own[c] * p).sum::<f64>()
                });
                let full = [[u[0], u[5], u[4]], [u[5], u[1], u[3]], [u[4], u[3], u[2]]];
                let damping = (-2.0 * PI * PI * dot(long, of(&full, long))).exp();
                let turns = dot(r.orders.map(f64::from), x) + dot(h, shift);
                sum += weight * filling * damping * Complex64::cis(TAU * turns);
            }
            sum *= window.width / f64::from(3 * ACROSS * STEPS);
            let q = combine(&stars, h);
            let length = lengths(0, dot(q, q) / 4.0).0;
            let expected = (sum * length).norm_sqr() * f64::from(r.multiplicity);
            let found = structure.evaluate(&r, lengths).intensity;
            (r, expected, found)
        }));
    }
}

/// With k₁ + k₂ in the place of k₁, a window along x₄ + x₅ is one along the first wave.
#[test]
fn a_window_along_a_sum_is_one_along_the_wave_of_the_sum() {
    let sum = crenel([1, 1, 0]);
    let mut single = crenel([1, 0, 0]);
    let [first, second] = [single.waves[0], single.waves[1]];
    single.waves[0] = std::array::from_fn(|a| first[a] + second[a]);
    let other = |[m, n, _]: [i32; 3]| [m, n - m, 0];
    single.harmonics = PAIRS.map(other).to_vec();
    single.period = Period::Incommensurate { order: 6 };
    let [sum, single] = [sum, single].map(|model| ModulatedStructure::new(model).unwrap());
    let list = sum.reflections(1.8).unwrap();
    close(list.into_iter().map(|r| {
        let turned = Satellite {
            orders: other(r.orders),
            ..r
        };
        let [a, b] = [(&sum, &r), (&single, &turned)].map(|(s, r)| s.evaluate(r, lengths));
        (r, b.intensity, a.intensity)
    }));
}

/// The four operations take the window to four others, each with a quarter of the atom.
#[test]
fn a_window_that_a_fourfold_axis_moves_is_four_atoms() {
    for (text, shift) in [
        ("-y,x,z,-x5,x4", [0.0; 3]),
        ("-y,x,z,-x5+0.15,x4-0.35", [0.15, -0.35, 0.0]),
    ] {
        let mut case = on_a_fourfold(2);
        case.text = text;
        case.ops = powers(
            Op {
                shift,
                ..case.ops[1]
            },
            4,
        );
        let mut atom = on_the_axis();
        if shift != [0.0; 3] {
            // Its waves are for an axis through the origin of x₄ and x₅.
            atom.fillings.clear();
            atom.shifts.clear();
            atom.vibrations.clear();
            atom.magnetism = None;
        }
        let window = windowed(1.0).window.unwrap();
        let along = [2, 1, 0];
        atom.window = Some(Window { along, ..window });
        let images = case.ops.iter().map(|op| {
            let back = inverse(&op.waves);
            let mut image = atom.clone();
            image.occupancy /= 4.0;
            image
                .fillings
                .iter_mut()
                .flatten()
                .for_each(|part| *part /= 4.0);
            let own = image.window.as_mut().unwrap();
            let turned: V =
                std::array::from_fn(|j| (0..3).map(|i| f64::from(along[i]) * back[i][j]).sum());
            own.along = turned.map(|n| n.round() as i32);
            own.centre += dot(turned, op.shift);
            for shift in &mut own.shifts {
                *shift = of(&op.rotation, *shift);
            }
            for u in &mut own.vibrations {
                let full = [[u[0], u[5], u[4]], [u[5], u[1], u[3]], [u[4], u[3], u[2]]];
                let turned = product(&product(&op.rotation, &full), &inverse(&op.rotation));
                *u = [(0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1)].map(|(i, j)| turned[i][j]);
            }
            image
        });
        let apart = ModulatedStructure::new(ModulatedModel {
            atoms: images.collect(),
            ..case.model.clone()
        });
        let apart = apart.unwrap();
        case.model.atoms = vec![atom.clone()];
        let together = case.structure();
        let list = together.reflections(1.8).unwrap();
        close(list.into_iter().map(|r| {
            let expected = apart.evaluate(&r, |_, square| lengths(0, square));
            let found = together.evaluate(&r, lengths).intensity;
            (r, expected.intensity, found)
        }));
    }
}

/// An atom of its own and one on the axis, each in a window.
fn crenels(order: u32) -> ModulatedModel {
    let mut model = on_a_fourfold(order).model();
    for (atom, along) in model.atoms.iter_mut().zip([[2, -1, 0], [0, 1, 0]]) {
        let window = windowed(1.0).window.unwrap();
        atom.window = Some(Window { along, ..window });
    }
    model
}

#[test]
fn derivatives_with_windows_along_combinations() {
    check_derivatives(&crenels(2));
}

#[test]
fn the_sums_for_a_search_with_windows_along_combinations() {
    let model = crenels(1);
    let mut from = model.clone();
    for atom in &mut from.atoms {
        atom.fillings.fill([0.0; 2]);
        atom.shifts.fill(Harmonic::default());
        atom.vibrations.fill(Vibration::default());
    }
    check_sums(&from, &model.atoms);
}

#[test]
fn what_several_waves_do_not_allow_is_refused() {
    let refused = |change: &dyn Fn(&mut ModulatedModel)| {
        let mut model = on_a_fourfold(1).model();
        change(&mut model);
        ModulatedStructure::new(model).err()
    };
    assert_eq!(refused(&|_| ()), None);
    let axis = |what| Some(Error::Modulation { atom: 1, what });
    let wave = |m: &mut ModulatedModel, by: f64| m.atoms[1].shifts[1].cosine[2] = by;
    assert_eq!(refused(&|m| wave(m, 0.0)), axis("displacement"));
    assert_eq!(
        refused(&|m| m.atoms[1].fillings.truncate(1)),
        axis("occupancy")
    );
    assert_eq!(
        refused(&|m| m.harmonics = vec![[1, 0, 0], [1, 1, 0]]),
        Some(Error::OpenCombinations {
            from: [1, 0, 0],
            to: [0, 1, 0]
        })
    );
    for bad in [[0, 0, 0], [0, 0, 1], [-1, 0, 0]] {
        let found = refused(&|m| m.harmonics[3] = bad);
        assert_eq!(found, Some(Error::Combination(bad)));
    }
    assert_eq!(
        refused(&|m| m.harmonics.truncate(2)),
        Some(Error::Combinations {
            atom: 0,
            found: 4,
            expected: 2
        })
    );
    let fixed = Period::Commensurate { phase: 0.0 };
    let several = |what| Some(Error::SeveralWaves(what));
    assert_eq!(
        refused(&|m| m.period = fixed),
        several("a commensurate structure")
    );
    let window = |along| Window {
        along,
        centre: 0.0,
        width: 0.5,
        shifts: Vec::new(),
        vibrations: Vec::new(),
    };
    let within = |along| refused(&|m| m.atoms[0].window = Some(window(along)));
    for good in [[1, 0, 0], [0, -1, 0], [2, 1, 0]] {
        assert_eq!(within(good), None);
    }
    for bad in [[0, 0, 0], [2, 0, 0], [0, 0, 1], [1, 0, 1]] {
        assert_eq!(within(bad), Some(Error::WindowAlong(bad)));
    }
    assert_eq!(refused(&|m| m.waves.clear()), Some(Error::Waves(0)));
    assert_eq!(
        refused(&|m| m.waves[1] = [0.0, 0.2, 0.0]),
        Some(Error::ExtraCoordinate { operation: 0 })
    );
}
