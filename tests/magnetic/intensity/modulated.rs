use crate::intensity::support::{
    M, Op, V, assert_same, axes, combine, cross, dot, factor, merge, of, reciprocal,
};
use braggfit::magnetic::{
    Aspherical, Atom, Complex64, Displacement, Error, Harmonic, LENGTH_PER_MAGNETON, Magnetism,
    Model, ModulatedAtom, ModulatedModel, ModulatedParameter, ModulatedPart, ModulatedStructure,
    Moment, Operation, Period, Satellite, Shapes, Structure, Term, Vibration, Window,
};
use std::f64::consts::{PI, TAU};

const ONE: M = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];

fn diagonal(d: V) -> M {
    std::array::from_fn(|i| std::array::from_fn(|j| if i == j { d[i] } else { 0.0 }))
}

/// 2/m with k along b: the twofold axis goes with half a period and time reversal.
fn two_over_m() -> Vec<Op> {
    let op = |text, d, time, sign, shift| Op {
        text,
        rotation: diagonal(d),
        translation: [0.0; 3],
        time,
        index: [0.0; 3],
        sign,
        shift,
    };
    vec![
        op("x,y,z,x4", [1.0, 1.0, 1.0], 1.0, 1.0, 0.0),
        op("-x,y,-z,x4+1/2,-1", [-1.0, 1.0, -1.0], -1.0, 1.0, 0.5),
        op("-x,-y,-z,-x4", [-1.0, -1.0, -1.0], 1.0, -1.0, 0.0),
        op("x,-y,z,-x4+1/2,-1", [1.0, -1.0, 1.0], -1.0, -1.0, 0.5),
    ]
}

/// With the inversion alone, which a window can be symmetric under.
fn inversion() -> Vec<Op> {
    let ops = two_over_m().into_iter();
    ops.step_by(2).collect()
}

/// A mirror that takes k = (0, β, 1/2) to itself less c*, a glide by half a period and a centring
/// with half a period.
fn mirror() -> Vec<Op> {
    let op = |text, z, translation, index, shift| Op {
        text,
        rotation: diagonal([1.0, 1.0, z]),
        translation,
        time: 1.0,
        index: [0.0, 0.0, index],
        sign: 1.0,
        shift,
    };
    let half = [0.5, 0.5, 0.0];
    vec![
        op("x,y,z,x4", 1.0, [0.0; 3], 0.0, 0.0),
        op("x,y,-z+1/2,-z+x4+1/4", -1.0, [0.0, 0.0, 0.5], -1.0, 0.25),
        op("x+1/2,y+1/2,z,x4+1/2", 1.0, half, 0.0, 0.5),
        op(
            "x+1/2,y+1/2,-z+1/2,-z+x4+3/4",
            -1.0,
            [0.5, 0.5, 0.5],
            -1.0,
            0.75,
        ),
    ]
}

pub fn harmonic(cosine: V, sine: V) -> Harmonic {
    Harmonic { cosine, sine }
}

/// On a general position, with everything modulated.
pub fn general(turn: f64) -> ModulatedAtom {
    ModulatedAtom {
        position: [0.21, 0.13 * turn, 0.34],
        occupancy: 0.7,
        displacement: Displacement::Anisotropic([0.012, 0.015, 0.018, 0.002, -0.003, 0.004]),
        fillings: vec![[0.12 * turn, -0.08], [0.03, 0.05 * turn]],
        shifts: vec![
            harmonic([0.012, -0.02 * turn, 0.007], [0.005, 0.011, -0.016 * turn]),
            harmonic([-0.004, 0.003, 0.006 * turn], [0.002 * turn, -0.005, 0.001]),
        ],
        vibrations: vec![
            Vibration {
                cosine: [0.004, -0.002, 0.003, 0.001, -0.002 * turn, 0.001],
                sine: [-0.002, 0.003 * turn, 0.001, -0.001, 0.002, 0.003],
            },
            Vibration {
                cosine: [0.001, 0.002, -0.001 * turn, 0.002, 0.001, -0.001],
                sine: [0.002 * turn, -0.001, 0.002, 0.001, -0.001, 0.002],
            },
        ],
        window: None,
        magnetism: Some(Magnetism {
            form_factor: factor(22.0),
            mean: [0.4, 0.9 * turn, -0.6],
            waves: vec![
                harmonic([1.2, -0.5 * turn, 0.8], [0.3, 1.1, -0.9 * turn]),
                harmonic([0.2, 0.3, -0.1 * turn], [-0.2 * turn, 0.1, 0.25]),
            ],
        }),
    }
}

/// With no waves that a window makes nearly the same as the Legendre polynomials in it.
pub fn windowed(turn: f64) -> ModulatedAtom {
    let mut atom = general(turn);
    atom.window = Some(Window {
        along: [1, 0, 0],
        centre: 0.31 * turn,
        width: 0.57,
        shifts: vec![
            [0.011, -0.006 * turn, 0.008],
            [-0.004, 0.007, 0.003 * turn],
            [0.002 * turn, 0.004, -0.005],
        ],
        vibrations: vec![
            [0.002, -0.001, 0.003, 0.001, 0.002 * turn, -0.001],
            [-0.001 * turn, 0.002, 0.001, -0.001, 0.001, 0.002],
        ],
    });
    atom
}

/// On the inversion centre of [`two_over_m`], with all that its symmetry leaves.
fn special() -> ModulatedAtom {
    let zero = [0.0; 3];
    ModulatedAtom {
        position: zero,
        occupancy: 0.9,
        displacement: Displacement::Isotropic(0.009),
        fillings: vec![[0.0, 0.0], [0.07, 0.0]],
        shifts: vec![
            harmonic(zero, [0.014, 0.0, -0.01]),
            harmonic(zero, [0.0, 0.008, 0.0]),
        ],
        vibrations: vec![
            Vibration::default(),
            Vibration {
                cosine: [0.003, 0.0, 0.0, 0.0, 0.0, 0.0],
                sine: [0.0; 6],
            },
        ],
        window: None,
        magnetism: Some(Magnetism {
            form_factor: factor(15.0),
            mean: [0.7, 0.0, -0.3],
            waves: vec![
                harmonic([0.0, 1.9, 0.0], zero),
                harmonic([0.2, 0.0, 0.4], zero),
            ],
        }),
    }
}

/// On the centre of [`inversion`], with a window.
fn special_windowed() -> ModulatedAtom {
    let mut atom = special();
    atom.displacement = Displacement::Anisotropic([0.012, 0.015, 0.018, 0.0, -0.003, 0.0]);
    atom.vibrations = vec![
        Vibration {
            cosine: [0.0, 0.0, 0.0, 0.002, 0.0, 0.003],
            sine: [0.0; 6],
        },
        Vibration {
            cosine: [0.002, -0.001, 0.003, 0.0, 0.002, 0.0],
            sine: [0.0; 6],
        },
    ];
    atom.window = Some(Window {
        along: [1, 0, 0],
        centre: 0.5,
        width: 0.64,
        shifts: vec![[0.01, 0.0, -0.007], [0.0; 3], [0.003, 0.0, 0.004]],
        vibrations: vec![[0.0; 6], [0.002, 0.001, -0.002, 0.0, 0.001, 0.0]],
    });
    atom
}

/// Made up; the first atom absorbs, and the lengths of both fall off as X-ray form factors do.
pub fn lengths(atom: usize, square: f64) -> (Complex64, Complex64) {
    let length = [9.45, -3.7][atom];
    let fall = (-0.8 * square).exp();
    (
        Complex64::new(length * fall, [0.6, 0.0][atom]),
        Complex64::from(-0.8 * length * fall),
    )
}

fn model(
    cell: [f64; 6],
    ops: &[Op],
    wave: V,
    period: Period,
    atoms: Vec<ModulatedAtom>,
) -> ModulatedModel {
    let operations = ops.iter().map(|op| Operation::parse(op.text).unwrap());
    ModulatedModel {
        cell,
        operations: operations.collect(),
        waves: vec![wave],
        harmonics: Vec::new(),
        satellites: Vec::new(),
        period,
        atoms,
    }
}

const MONOCLINIC: [f64; 6] = [5.1, 4.3, 6.2, 90.0, 104.0, 90.0];
const ORTHORHOMBIC: [f64; 6] = [5.3, 4.6, 5.9, 90.0, 90.0, 90.0];

/// The value of a function of x₄, harmonic by harmonic.
fn at(mean: V, waves: &[Harmonic], fourth: f64) -> V {
    std::array::from_fn(|a| {
        let mut sum = mean[a];
        for (i, wave) in waves.iter().enumerate() {
            let angle = TAU * (i + 1) as f64 * fourth;
            sum += wave.cosine[a] * angle.cos() + wave.sine[a] * angle.sin();
        }
        sum
    })
}

/// How much of the atom the window leaves at x₄.
fn share(atom: &ModulatedAtom, fourth: f64) -> f64 {
    let Some(window) = &atom.window else {
        return 1.0;
    };
    let from_start = (fourth - window.centre + window.width / 2.0).rem_euclid(1.0);
    let ends = [0.0, window.width, 1.0];
    match ends.iter().any(|end| (from_start - end).abs() < 1.0e-9) {
        true => 0.5,
        false => f64::from(from_start < window.width),
    }
}

/// The polynomials of the window written out.
fn legendre<const N: usize>(
    atom: &ModulatedAtom,
    fourth: f64,
    list: impl Fn(&Window) -> &Vec<[f64; N]>,
) -> [f64; N] {
    let Some(window) = &atom.window else {
        return [0.0; N];
    };
    let away = (fourth - window.centre + window.width / 2.0).rem_euclid(1.0);
    let t = 2.0 * away / window.width - 1.0;
    let polynomials = [t, 1.5 * t * t - 0.5, 2.5 * t.powi(3) - 1.5 * t];
    std::array::from_fn(|c| {
        let pairs = list(window).iter().zip(&polynomials);
        pairs.map(|(u, p)| u[c] * p).sum()
    })
}

fn displacement(atom: &ModulatedAtom, fourth: f64) -> [f64; 6] {
    let mean = match atom.displacement {
        Displacement::Isotropic(u) => [u, 0.0, 0.0, 0.0, 0.0, 0.0],
        Displacement::Anisotropic(u) => u,
    };
    let within = legendre(atom, fourth, |w| &w.vibrations);
    std::array::from_fn(|c| {
        let mut sum = mean[c] + within[c];
        for (i, wave) in atom.vibrations.iter().enumerate() {
            let angle = TAU * (i + 1) as f64 * fourth;
            sum += wave.cosine[c] * angle.cos() + wave.sine[c] * angle.sin();
        }
        sum
    })
}

struct Point {
    place: V,
    atom: usize,
    weight: f64,
    spread: M,
    moment: V,
}

/// Every atom of `size` cells, from what the operations say of points of superspace.
fn block(model: &ModulatedModel, ops: &[Op], size: [i32; 3], phase: f64) -> Vec<Point> {
    let axes = axes(model.cell);
    let inverse = reciprocal(&axes);
    let edges: V = std::array::from_fn(|i| dot(axes[i], axes[i]).sqrt());
    let mut points = Vec::new();
    for (number, atom) in model.atoms.iter().enumerate() {
        let spread = |fourth: f64| -> M {
            let u = displacement(atom, fourth);
            match atom.displacement {
                Displacement::Isotropic(_) => diagonal([u[0]; 3]),
                Displacement::Anisotropic(_) => {
                    let full = [[u[0], u[5], u[4]], [u[5], u[1], u[3]], [u[4], u[3], u[2]]];
                    let star = |i: usize| dot(inverse[i], inverse[i]).sqrt();
                    let mut sum = [[0.0; 3]; 3];
                    for (i, row) in full.iter().enumerate() {
                        for (j, u) in row.iter().enumerate() {
                            for (c, line) in sum.iter_mut().enumerate() {
                                for (d, entry) in line.iter_mut().enumerate() {
                                    *entry += axes[i][c] * axes[j][d] * u * star(i) * star(j);
                                }
                            }
                        }
                    }
                    sum
                }
            }
        };
        let moved = |op: &Op, x: V| -> V {
            let turned = of(&op.rotation, x);
            std::array::from_fn(|i| turned[i] + op.translation[i])
        };
        let copies = ops.iter().filter(|op| {
            let new = moved(op, atom.position);
            (0..3).all(|i| ((new[i] - atom.position[i]) % 1.0).abs() < 1.0e-9)
        });
        let copies = copies.count() as f64;
        for op in ops {
            let turn = |v: V| {
                let fractional: V = std::array::from_fn(|i| dot(inverse[i], v));
                combine(&axes, of(&op.rotation, fractional))
            };
            let columns: M = std::array::from_fn(|i| turn(ONE[i]));
            let determinant = dot(op.rotation[0], cross(op.rotation[1], op.rotation[2]));
            for n in 0..size[0] * size[1] * size[2] {
                let cell = [n % size[0], n / size[0] % size[1], n / (size[0] * size[1])];
                let x: V = std::array::from_fn(|i| f64::from(cell[i]) + atom.position[i]);
                let new = moved(op, x);
                // The x₄ of the new place, taken back to that of the old one.
                let there = dot(model.waves[0], new) + phase;
                let fourth = op.sign * (there - dot(op.index, x) - op.shift);
                let spread = spread(fourth);
                let turned_spread: M = std::array::from_fn(|c| {
                    std::array::from_fn(|d| {
                        (0..9)
                            .map(|n| columns[n / 3][c] * spread[n / 3][n % 3] * columns[n % 3][d])
                            .sum()
                    })
                });
                let within = legendre(atom, fourth, |w| &w.shifts);
                let shift = of(&op.rotation, at(within, &atom.shifts, fourth));
                let fillings: Vec<Harmonic> = atom
                    .fillings
                    .iter()
                    .map(|[c, s]| harmonic([*c, 0.0, 0.0], [*s, 0.0, 0.0]))
                    .collect();
                let moment = atom.magnetism.as_ref().map_or([0.0; 3], |m| {
                    let along = at(m.mean, &m.waves, fourth);
                    turn(combine(&axes, std::array::from_fn(|i| along[i] / edges[i])))
                });
                points.push(Point {
                    place: combine(&axes, std::array::from_fn(|i| new[i] + shift[i])),
                    atom: number,
                    weight: share(atom, fourth)
                        * at([atom.occupancy, 0.0, 0.0], &fillings, fourth)[0]
                        / copies,
                    spread: turned_spread,
                    moment: moment.map(|m| m * determinant * op.time),
                });
            }
        }
    }
    points
}

fn supercell(
    model: &ModulatedModel,
    ops: &[Op],
    size: [i32; 3],
    phase: f64,
    smallest: f64,
) -> Vec<(f64, f64)> {
    let points = block(model, ops, size, phase);
    let cells: i32 = size.iter().product();
    let axes = axes(model.cell);
    let stars = reciprocal(&axes);
    let ends: [i32; 3] = std::array::from_fn(|i| {
        (dot(axes[i], axes[i]).sqrt() * f64::from(size[i]) / smallest).ceil() as i32
    });
    let mut lines = Vec::new();
    for h in -ends[0]..=ends[0] {
        for k in -ends[1]..=ends[1] {
            for l in -ends[2]..=ends[2] {
                let index = [h, k, l];
                let q = combine(
                    &stars,
                    std::array::from_fn(|i| f64::from(index[i]) / f64::from(size[i])),
                );
                let square = dot(q, q);
                if index == [0; 3] || square > smallest.powi(-2) {
                    continue;
                }
                let mut nuclear = Complex64::ZERO;
                let mut magnetic = [Complex64::ZERO; 3];
                for point in &points {
                    let damping = (-2.0 * PI * PI * dot(q, of(&point.spread, q))).exp();
                    let wave = point.weight * damping * Complex64::cis(TAU * dot(q, point.place));
                    nuclear += lengths(point.atom, square / 4.0).0 * wave;
                    if let Some(m) = &model.atoms[point.atom].magnetism {
                        let along = dot(q, point.moment) / square;
                        let length = LENGTH_PER_MAGNETON * m.form_factor.at(square / 4.0).0;
                        for i in 0..3 {
                            magnetic[i] += length * (point.moment[i] - along * q[i]) * wave;
                        }
                    }
                }
                let magnetic: f64 = magnetic.iter().map(|c| c.norm_sqr()).sum();
                let intensity = nuclear.norm_sqr() + magnetic;
                lines.push((square, intensity / f64::from(cells).powi(2)));
            }
        }
    }
    merge(lines)
}

fn lines(model: &ModulatedModel, smallest: f64) -> Vec<(f64, f64)> {
    let structure = ModulatedStructure::new(model.clone()).unwrap();
    let list = structure.reflections(smallest).unwrap();
    let line = |r: &Satellite| {
        let strength = structure.evaluate(r, lengths);
        assert!((strength.spacing - r.spacing).abs() < 1.0e-12 * r.spacing);
        (strength.spacing.powi(-2), strength.intensity)
    };
    merge(list.iter().map(line).collect())
}

fn check_block(
    cell: [f64; 6],
    ops: &[Op],
    wave: V,
    size: [i32; 3],
    phase: f64,
    atoms: Vec<ModulatedAtom>,
) {
    let model = model(cell, ops, wave, Period::Commensurate { phase }, atoms);
    let expected = supercell(&model, ops, size, phase, 1.9);
    assert_same(&lines(&model, 1.9), &expected);
}

#[test]
fn a_triclinic_supercell() {
    let cell = [5.1, 4.3, 6.2, 82.0, 97.0, 108.0];
    let mut second = general(-0.8);
    second.position = [0.55, 0.71, 0.08];
    check_block(
        cell,
        &two_over_m()[..1],
        [1.0 / 3.0, 0.0, 0.5],
        [3, 1, 2],
        0.13,
        vec![general(1.0), second],
    );
}

#[test]
fn a_supercell_whose_phase_keeps_the_inversion() {
    let atoms = vec![general(1.0), special()];
    let wave = [0.0, 2.0 / 7.0, 0.0];
    check_block(MONOCLINIC, &two_over_m(), wave, [1, 7, 1], 0.0, atoms);
}

#[test]
fn a_supercell_whose_phase_breaks_the_inversion() {
    let atoms = vec![general(1.0), special()];
    let wave = [0.0, 0.25, 0.0];
    check_block(MONOCLINIC, &two_over_m(), wave, [1, 4, 1], 0.03, atoms);
}

#[test]
fn a_supercell_with_a_centring_and_a_turned_wave_vector() {
    let atoms = vec![general(1.0)];
    let wave = [0.0, 0.4, 0.5];
    check_block(ORTHORHOMBIC, &mirror(), wave, [1, 5, 2], 0.07, atoms);
}

#[test]
fn a_supercell_with_windows() {
    let atoms = vec![windowed(1.0), special_windowed()];
    let wave = [0.0, 2.0 / 7.0, 0.0];
    check_block(MONOCLINIC, &inversion(), wave, [1, 7, 1], 0.0, atoms);
    let atoms = vec![windowed(1.0)];
    check_block(MONOCLINIC, &two_over_m(), wave, [1, 7, 1], 0.02, atoms);
    let wave = [0.0, 0.4, 0.5];
    check_block(
        ORTHORHOMBIC,
        &mirror(),
        wave,
        [1, 5, 2],
        0.07,
        vec![windowed(1.0)],
    );
}

#[test]
fn an_atom_on_the_end_of_its_window_counts_half() {
    let atom = |width: f64| {
        let mut atom = general(1.0);
        atom.position = [0.21, 0.0, 0.34];
        atom.window = Some(Window {
            along: [1, 0, 0],
            centre: 0.0,
            width,
            shifts: vec![[0.01, 0.0, 0.0]],
            vibrations: Vec::new(),
        });
        atom
    };
    let ops = &two_over_m()[..1];
    let wave = [0.0, 0.25, 0.0];
    check_block(MONOCLINIC, ops, wave, [1, 4, 1], 0.0, vec![atom(0.5)]);
    // Both ends are at one place, where the displacement jumps.
    let one = |shift: f64| {
        let mut atom = atom(1.0);
        atom.fillings.clear();
        atom.shifts.clear();
        atom.vibrations.clear();
        atom.magnetism = None;
        atom.displacement = Displacement::Isotropic(0.0);
        atom.window.as_mut().unwrap().shifts[0][0] = shift;
        let period = Period::Commensurate { phase: 0.0 };
        ModulatedStructure::new(model(MONOCLINIC, ops, wave, period, vec![atom])).unwrap()
    };
    let shift = 0.03;
    let structure = one(shift);
    for r in structure.reflections(1.5).unwrap() {
        let found = structure.evaluate(&r, |_, _| (Complex64::ONE, Complex64::ZERO));
        let turns = |x4: f64, u: f64| {
            Complex64::cis(TAU * (f64::from(r.orders[0]) * x4 + f64::from(r.hkl[0]) * u))
        };
        let ends = 0.5 * (turns(0.5, shift) + turns(0.5, -shift));
        let sum = turns(0.0, 0.0) + turns(0.25, shift / 2.0) + turns(-0.25, -shift / 2.0) + ends;
        let expected = (0.7 / 4.0 * sum).norm_sqr() * f64::from(r.multiplicity);
        assert!((found.intensity - expected).abs() < 1.0e-12, "{r:?}");
    }
}

/// Order 9 has less than 1e-16 of the intensity of the main reflections here.
const FAR: Period = Period::Incommensurate { order: 9 };

#[test]
fn an_incommensurate_wave_by_a_long_approximant() {
    let atoms = vec![general(1.0), special()];
    let model = model(
        MONOCLINIC,
        &two_over_m(),
        [0.0, 34.0 / 55.0, 0.0],
        FAR,
        atoms,
    );
    let expected = supercell(&model, &two_over_m(), [1, 55, 1], 0.0, 2.3);
    assert_same(&lines(&model, 2.3), &expected);
}

#[test]
fn an_incommensurate_wave_with_a_centring_by_a_long_approximant() {
    let wave = [0.0, 34.0 / 89.0, 0.5];
    let model = model(ORTHORHOMBIC, &mirror(), wave, FAR, vec![general(1.0)]);
    let expected = supercell(&model, &mirror(), [1, 89, 2], 0.0, 2.6);
    assert_same(&lines(&model, 2.6), &expected);
}

/// de Wolff, Acta Cryst. A30 (1974) 777: a sine wave of the positions gives satellite m the
/// amplitude Jₘ(2πH·u).
#[test]
fn a_sine_wave_of_one_atom_gives_bessel_functions() {
    let bessel = |m: i32, x: f64| {
        let mut term = (1..=m).fold(1.0, |t, i| t * x / 2.0 / f64::from(i));
        let mut sum = 0.0;
        for j in 1..60 {
            sum += term;
            term *= -(x * x) / 4.0 / f64::from(j * (j + m));
        }
        sum
    };
    let shift = [0.09, 0.0, 0.04];
    let atom = ModulatedAtom {
        position: [0.3, 0.1, 0.2],
        occupancy: 1.0,
        displacement: Displacement::Isotropic(0.0),
        fillings: Vec::new(),
        shifts: vec![harmonic([0.0; 3], shift)],
        vibrations: Vec::new(),
        window: None,
        magnetism: None,
    };
    let wave = [0.0, 0.2137, 0.0];
    let period = Period::Incommensurate { order: 4 };
    let model = model(MONOCLINIC, &[], wave, period, vec![atom]);
    let structure = ModulatedStructure::new(model).unwrap();
    let list = structure.reflections(1.0).unwrap();
    assert!(list.iter().any(|r| r.orders[0] == 4));
    for r in &list {
        let found = structure.evaluate(r, |_, _| (Complex64::ONE, Complex64::ZERO));
        let h: V = std::array::from_fn(|a| f64::from(r.hkl[a]) + f64::from(r.orders[0]) * wave[a]);
        let expected = bessel(r.orders[0], TAU * dot(h, shift).abs()).powi(2);
        let intensity = found.intensity / f64::from(r.multiplicity);
        assert!(
            (intensity - expected).abs() < 1.0e-12,
            "{r:?} {intensity} {expected}"
        );
    }
}

fn alone(wave: V, atom: ModulatedAtom, order: u32) -> ModulatedStructure {
    let period = Period::Incommensurate { order };
    ModulatedStructure::new(model(MONOCLINIC, &[], wave, period, vec![atom])).unwrap()
}

/// Petříček, van der Lee & Evain, Acta Cryst. A51 (1995) 529: a sawtooth of the width Δ gives
/// satellite m the amplitude Δ·sin(z)/z with z = π(mΔ + 2H·u).
#[test]
fn a_sawtooth_gives_its_integral() {
    let (width, shift) = (0.43, [0.05, 0.0, -0.08]);
    let atom = ModulatedAtom {
        position: [0.3, 0.1, 0.2],
        occupancy: 0.8,
        displacement: Displacement::Isotropic(0.0),
        fillings: Vec::new(),
        shifts: Vec::new(),
        vibrations: Vec::new(),
        window: Some(Window {
            along: [1, 0, 0],
            centre: 0.7,
            width,
            shifts: vec![shift],
            vibrations: Vec::new(),
        }),
        magnetism: None,
    };
    let wave = [0.0, 0.2137, 0.0];
    let structure = alone(wave, atom, 6);
    for r in &structure.reflections(1.0).unwrap() {
        let found = structure.evaluate(r, |_, _| (Complex64::ONE, Complex64::ZERO));
        let along = dot(r.hkl.map(f64::from), shift);
        let z = PI * (f64::from(r.orders[0]) * width + 2.0 * along);
        let part = if z == 0.0 { 1.0 } else { z.sin() / z };
        let expected = (0.8 * width * part).powi(2);
        let intensity = found.intensity / f64::from(r.multiplicity);
        assert!((intensity - expected).abs() < 1.0e-13, "{r:?}");
    }
}

/// By Simpson's rule, which the incommensurate structure does not use.
#[test]
fn a_window_with_everything_in_it_gives_its_integral() {
    let wave = [0.0, 0.2137, 0.0];
    for width in [0.08, 0.57, 1.0] {
        let mut atom = windowed(1.0);
        atom.window.as_mut().unwrap().width = width;
        atom.magnetism = None;
        let structure = alone(wave, atom.clone(), 4);
        let axes = axes(MONOCLINIC);
        let stars = reciprocal(&axes);
        let list = structure.reflections(1.4).unwrap();
        let strongest = list.iter().fold(0.0, |most: f64, r| {
            most.max(structure.evaluate(r, lengths).intensity)
        });
        for r in list.iter().step_by(7) {
            let h: V =
                std::array::from_fn(|a| f64::from(r.hkl[a]) + f64::from(r.orders[0]) * wave[a]);
            let h_star: V = std::array::from_fn(|a| h[a] * dot(stars[a], stars[a]).sqrt());
            let square = dot(combine(&stars, h), combine(&stars, h));
            let mut sum = Complex64::ZERO;
            let steps = 2000;
            for i in 0..=steps {
                // Just inside the ends, so that the helpers find the right one of them.
                let t = (2.0 * f64::from(i) / f64::from(steps) - 1.0) * (1.0 - 1.0e-13);
                let fourth = 0.31 + 0.5 * width * t;
                let weight = match i {
                    0 | 2000 => 1.0,
                    i if i % 2 == 1 => 4.0,
                    _ => 2.0,
                };
                let u = displacement(&atom, fourth);
                let full = [[u[0], u[5], u[4]], [u[5], u[1], u[3]], [u[4], u[3], u[2]]];
                let shift = at(legendre(&atom, fourth, |w| &w.shifts), &atom.shifts, fourth);
                let mut filling = atom.occupancy;
                for (n, [c, s]) in (1..).zip(&atom.fillings) {
                    let angle = TAU * f64::from(n) * fourth;
                    filling += c * angle.cos() + s * angle.sin();
                }
                let damping = (-2.0 * PI * PI * dot(h_star, of(&full, h_star))).exp();
                let turns = f64::from(r.orders[0]) * fourth + dot(h, shift);
                sum += weight * filling * damping * Complex64::cis(TAU * turns);
            }
            sum *= width / f64::from(3 * steps);
            let length = lengths(0, square / 4.0).0;
            let expected = sum.norm_sqr() * length.norm_sqr() * f64::from(r.multiplicity);
            let found = structure.evaluate(r, lengths).intensity;
            assert!(
                (found - expected).abs() < 1.0e-9 * strongest,
                "{width} {r:?}: {found} {expected}"
            );
        }
    }
}

/// On the inversion centre, with a window that it moves.
fn moved_window() -> ModulatedAtom {
    let mut atom = special_windowed();
    let general = windowed(1.0).window.unwrap();
    atom.window = Some(Window {
        along: [1, 0, 0],
        centre: 0.2,
        ..general
    });
    atom
}

#[test]
fn a_window_that_its_site_moves_is_two_atoms_of_half_the_occupancy() {
    let wave = [0.0, 0.2137, 0.0];
    let whole = moved_window();
    let mut one = whole.clone();
    one.occupancy *= 0.5;
    one.fillings.iter_mut().flatten().for_each(|f| *f *= 0.5);
    let mut other = one.clone();
    let window = other.window.as_mut().unwrap();
    window.centre = -0.2;
    // x₄ and the shift change their signs, and Pₙ has that of (−1)ⁿ.
    window
        .shifts
        .iter_mut()
        .skip(1)
        .step_by(2)
        .for_each(|s| *s = s.map(|x| -x));
    window
        .vibrations
        .iter_mut()
        .step_by(2)
        .for_each(|u| *u = u.map(|x| -x));
    let period = Period::Incommensurate { order: 3 };
    let build = |ops: &[Op], atoms| {
        ModulatedStructure::new(model(MONOCLINIC, ops, wave, period, atoms)).unwrap()
    };
    let (together, apart) = (
        build(&inversion(), vec![whole]),
        build(&[], vec![one, other]),
    );
    let same = |_: usize, square: f64| lengths(0, square);
    let list = together.reflections(1.4).unwrap();
    let found: Vec<f64> = list
        .iter()
        .map(|r| together.evaluate(r, same).intensity)
        .collect();
    let strongest = found.iter().copied().fold(0.0, f64::max);
    for (r, found) in list.iter().zip(found) {
        let expected = apart.evaluate(r, same).intensity;
        assert!(
            (found - expected).abs() < 1.0e-9 * strongest,
            "{r:?}: {found} {expected}"
        );
    }
}

#[test]
fn equal_reflections_have_equal_intensity_and_the_rest_none() {
    let along = [0.0, 0.2137, 0.0];
    let turned = [0.0, 0.2137, 0.5];
    let windows = || vec![windowed(1.0), special_windowed()];
    let cases = [
        (
            MONOCLINIC,
            two_over_m(),
            along,
            vec![general(1.0), special()],
        ),
        (ORTHORHOMBIC, mirror(), turned, vec![general(1.0)]),
        (MONOCLINIC, two_over_m(), along, vec![windowed(1.0)]),
        (MONOCLINIC, inversion(), along, windows()),
        (ORTHORHOMBIC, mirror(), turned, vec![windowed(1.0)]),
    ];
    for (cell, ops, wave, atoms) in cases {
        let period = Period::Incommensurate { order: 3 };
        let structure = ModulatedStructure::new(model(cell, &ops, wave, period, atoms)).unwrap();
        let list = structure.reflections(1.8).unwrap();
        let each = |hkl, order| {
            let one = Satellite {
                hkl,
                orders: [order, 0, 0],
                spacing: 0.0,
                multiplicity: 1,
            };
            structure.evaluate(&one, lengths).intensity
        };
        let strongest = list
            .iter()
            .map(|r| each(r.hkl, r.orders[0]))
            .fold(0.0, f64::max);
        let mut listed = std::collections::HashSet::new();
        for r in &list {
            let expected = each(r.hkl, r.orders[0]);
            let h = r.hkl.map(f64::from);
            let mut set = std::collections::HashSet::new();
            for op in &ops {
                let turned: [i32; 3] = std::array::from_fn(|j| {
                    let turned: f64 = (0..3).map(|i| h[i] * op.rotation[i][j]).sum();
                    (turned + f64::from(r.orders[0]) * op.index[j]) as i32
                });
                let order = r.orders[0] * op.sign as i32;
                for sign in [1, -1] {
                    set.insert((turned.map(|i| sign * i), sign * order));
                }
            }
            assert_eq!(set.len() as u32, r.multiplicity);
            for (hkl, order) in set {
                let found = each(hkl, order);
                assert!((found - expected).abs() < 1.0e-9 * expected + 1.0e-12 * strongest);
                assert!(listed.insert((hkl, order)));
            }
        }
        // Down to the same spacing nothing else has an intensity.
        let stars = reciprocal(&axes(cell));
        let mut absent = 0;
        for n in 0..9 * 9 * 9 * 7 {
            let hkl = [n % 9 - 4, n / 9 % 9 - 4, n / 81 % 9 - 4];
            let order = n / 729 - 3;
            let q: V = std::array::from_fn(|a| f64::from(hkl[a]) + f64::from(order) * wave[a]);
            let q = combine(&stars, q);
            let is_far = dot(q, q) > 1.8_f64.powi(-2) || dot(q, q) == 0.0;
            if !is_far && !listed.contains(&(hkl, order)) {
                assert!(each(hkl, order) < 1.0e-12 * strongest);
                absent += 1;
            }
        }
        assert!(absent > 0 || ops.len() == 2);
    }
}

#[test]
fn the_origin_of_the_fourth_coordinate_has_no_effect() {
    let turned = |list: &[Harmonic]| -> Vec<Harmonic> {
        let moved = list.iter().enumerate().map(|(i, h)| {
            let (sine, cosine) = (TAU * (i + 1) as f64 * 0.17).sin_cos();
            harmonic(
                std::array::from_fn(|a| cosine * h.cosine[a] - sine * h.sine[a]),
                std::array::from_fn(|a| sine * h.cosine[a] + cosine * h.sine[a]),
            )
        });
        moved.collect()
    };
    let atoms = |moves: bool| {
        let mut second = windowed(-0.8);
        second.position = [0.55, 0.71, 0.08];
        let mut atoms = vec![general(1.0), second];
        for atom in atoms.iter_mut().filter(|_| moves) {
            atom.shifts = turned(&atom.shifts);
            let as_waves: Vec<Harmonic> = atom
                .fillings
                .iter()
                .map(|f| harmonic([f[0]; 3], [f[1]; 3]))
                .collect();
            atom.fillings = turned(&as_waves)
                .iter()
                .map(|h| [h.cosine[0], h.sine[0]])
                .collect();
            for (i, h) in atom.vibrations.iter_mut().enumerate() {
                let (sine, cosine) = (TAU * (i + 1) as f64 * 0.17).sin_cos();
                *h = Vibration {
                    cosine: std::array::from_fn(|c| cosine * h.cosine[c] - sine * h.sine[c]),
                    sine: std::array::from_fn(|c| sine * h.cosine[c] + cosine * h.sine[c]),
                };
            }
            if let Some(window) = &mut atom.window {
                window.centre += 0.17;
            }
            let magnetism = atom.magnetism.as_mut().unwrap();
            magnetism.waves = turned(&magnetism.waves);
        }
        atoms
    };
    let wave = [0.0, 0.2137, 0.0];
    let period = Period::Incommensurate { order: 3 };
    let [before, after] =
        [false, true].map(|moves| lines(&model(MONOCLINIC, &[], wave, period, atoms(moves)), 2.0));
    assert_same(&after, &before);
}

/// The same moments with the wave counted from the cell and with the wave counted from the atom.
#[test]
fn a_wave_of_moments_alone_is_that_of_a_plain_structure() {
    let k = [0.13, 0.0, 0.31];
    let position = [0.21, 0.13, 0.34];
    let wave = harmonic([1.2, -0.5, 0.8], [0.3, 1.1, -0.9]);
    let cell = [5.1, 4.3, 6.2, 82.0, 97.0, 108.0];
    let atom = ModulatedAtom {
        position,
        fillings: Vec::new(),
        shifts: Vec::new(),
        vibrations: Vec::new(),
        magnetism: Some(Magnetism {
            form_factor: factor(22.0),
            mean: [0.0; 3],
            waves: vec![wave],
        }),
        ..general(1.0)
    };
    let turn = Complex64::cis(-TAU * dot(k, position));
    let turned: [Complex64; 3] =
        std::array::from_fn(|a| Complex64::new(wave.cosine[a], wave.sine[a]) * turn);
    let plain = Atom {
        position,
        occupancy: atom.occupancy,
        displacement: atom.displacement,
        form_factor: factor(22.0),
        moments: vec![Moment {
            real: turned.map(|m| m.re),
            imaginary: turned.map(|m| m.im),
        }],
    };
    let plain = Structure::new(Model {
        cell,
        operations: Vec::new(),
        waves: vec![k],
        atoms: vec![plain],
    })
    .unwrap();
    let period = Period::Incommensurate { order: 2 };
    let structure = ModulatedStructure::new(model(cell, &[], k, period, vec![atom])).unwrap();
    let found: Vec<(f64, f64)> = structure
        .reflections(1.8)
        .unwrap()
        .iter()
        .map(|r| structure.evaluate(r, |_, _| (Complex64::ZERO, Complex64::ZERO)))
        .map(|s| (s.spacing.powi(-2), s.intensity))
        .collect();
    assert_same(
        &merge(found),
        &crate::intensity::support::lines(&plain, 1.8),
    );
}

#[test]
fn what_symmetry_forbids_is_refused() {
    let wave = [0.0, 0.2137, 0.0];
    let period = Period::Incommensurate { order: 1 };
    let build = |atom, wave, period| {
        ModulatedStructure::new(model(MONOCLINIC, &two_over_m(), wave, period, vec![atom])).err()
    };
    assert_eq!(build(special(), wave, period), None);
    let refused = |what| Some(Error::Modulation { atom: 0, what });
    let mut atom = special();
    atom.fillings[0][0] = 0.1;
    assert_eq!(build(atom, wave, period), refused("occupancy"));
    let mut atom = special();
    atom.shifts[0].cosine[0] = 0.01;
    assert_eq!(build(atom, wave, period), refused("displacement"));
    let mut atom = special();
    atom.magnetism.as_mut().unwrap().mean[1] = 0.5;
    assert_eq!(build(atom, wave, period), refused("moment"));
    let mut atom = special();
    atom.vibrations[0].sine[0] = 0.001;
    let u = refused("displacement parameters");
    assert_eq!(build(atom, wave, period), u);
    let change = |change: fn(&mut Window)| {
        let mut atom = special_windowed();
        change(atom.window.as_mut().unwrap());
        let model = model(MONOCLINIC, &inversion(), wave, period, vec![atom]);
        ModulatedStructure::new(model).err()
    };
    assert_eq!(change(|_| ()), None);
    let width = |width| Some(Error::Window { atom: 0, width });
    assert_eq!(change(|w| w.width = 0.0), width(0.0));
    assert_eq!(change(|w| w.width = 1.1), width(1.1));

    let fixed = Period::Commensurate { phase: 0.0 };
    assert_eq!(build(special(), wave, fixed), Some(Error::Fraction(wave)));
    assert_eq!(
        build(special(), [0.1, 0.2, 0.0], period),
        Some(Error::ExtraCoordinate { operation: 1 })
    );
    let mut without = model(MONOCLINIC, &[], wave, period, vec![special()]);
    without.operations = vec![Operation::parse("-x,-y,-z").unwrap()];
    assert_eq!(
        ModulatedStructure::new(without).err(),
        Some(Error::ExtraCoordinates {
            operation: 0,
            found: 0,
            expected: 1
        })
    );
}

fn value(model: &mut ModulatedModel, parameter: ModulatedParameter) -> &mut f64 {
    fn pick(harmonic: &mut Harmonic, term: Term, axis: usize) -> &mut f64 {
        match term {
            Term::Cosine => &mut harmonic.cosine[axis],
            Term::Sine => &mut harmonic.sine[axis],
        }
    }
    let (atom, part) = match parameter {
        ModulatedParameter::Cell(i) => return &mut model.cell[i],
        ModulatedParameter::Wave { wave, axis } => return &mut model.waves[wave][axis],
        ModulatedParameter::Atom { atom, part } => (&mut model.atoms[atom], part),
    };
    match part {
        ModulatedPart::Position(a) => &mut atom.position[a],
        ModulatedPart::Occupancy => &mut atom.occupancy,
        ModulatedPart::Displacement(c) => match &mut atom.displacement {
            Displacement::Isotropic(u) => u,
            Displacement::Anisotropic(u) => &mut u[c],
        },
        ModulatedPart::Filling { harmonic, term } => {
            &mut atom.fillings[harmonic][usize::from(term == Term::Sine)]
        }
        ModulatedPart::Shift {
            harmonic,
            term,
            axis,
        } => pick(&mut atom.shifts[harmonic], term, axis),
        ModulatedPart::Vibration {
            harmonic,
            term,
            component,
        } => {
            let wave = &mut atom.vibrations[harmonic];
            match term {
                Term::Cosine => &mut wave.cosine[component],
                Term::Sine => &mut wave.sine[component],
            }
        }
        ModulatedPart::Centre => &mut atom.window.as_mut().unwrap().centre,
        ModulatedPart::Width => &mut atom.window.as_mut().unwrap().width,
        ModulatedPart::WindowShift { order, axis } => {
            &mut atom.window.as_mut().unwrap().shifts[order][axis]
        }
        ModulatedPart::WindowVibration { order, component } => {
            &mut atom.window.as_mut().unwrap().vibrations[order][component]
        }
        ModulatedPart::MeanMoment(a) => &mut atom.magnetism.as_mut().unwrap().mean[a],
        ModulatedPart::Moment {
            harmonic,
            term,
            axis,
        } => pick(
            &mut atom.magnetism.as_mut().unwrap().waves[harmonic],
            term,
            axis,
        ),
    }
}

/// 1e-6 of the derivative, or of the intensity for a unit change where that is larger.
pub fn check_derivatives(model: &ModulatedModel) {
    let structure = ModulatedStructure::new(model.clone()).unwrap();
    let mut list = structure.reflections(2.2).unwrap();
    list.truncate(25);
    let found: Vec<_> = list
        .iter()
        .map(|r| structure.evaluate(r, lengths))
        .collect();
    let sum = |r: &Satellite| r.orders.iter().map(|m| m.abs()).sum::<i32>();
    assert!(list.iter().any(|r| sum(r) == 0) && list.iter().any(|r| sum(r) > 1));
    let largest = found.iter().map(|s| s.intensity).fold(0.0, f64::max);
    for (i, parameter) in structure.parameters().iter().enumerate() {
        let step = 2.0e-5 * value(&mut model.clone(), *parameter).abs().max(0.1);
        let moved = |by: f64| {
            let mut model = model.clone();
            *value(&mut model, *parameter) += by;
            ModulatedStructure::new(model).unwrap()
        };
        let [up, down] = [moved(step), moved(-step)];
        for (reflection, strength) in list.iter().zip(&found) {
            let [up, down] = [&up, &down].map(|s| s.evaluate(reflection, lengths));
            let slope = (up.intensity - down.intensity) / (2.0 * step);
            let exact = strength.intensity_by[i];
            let scale = exact.abs().max(strength.intensity).max(1.0e-12 * largest);
            assert!(
                (slope - exact).abs() <= 1.0e-6 * scale,
                "{parameter:?} {reflection:?}: {exact} by formula, {slope} by differences"
            );
            let slope = (up.spacing - down.spacing) / (2.0 * step);
            let exact = strength.spacing_by[i];
            assert!((slope - exact).abs() <= 1.0e-6 * exact.abs().max(strength.spacing));
        }
    }
}

#[test]
fn derivatives_of_an_incommensurate_structure() {
    let wave = [0.0, 0.2137, 0.5];
    let period = Period::Incommensurate { order: 2 };
    check_derivatives(&model(
        ORTHORHOMBIC,
        &mirror(),
        wave,
        period,
        vec![general(1.0)],
    ));
}

#[test]
fn derivatives_of_a_triclinic_structure() {
    let cell = [5.1, 4.3, 6.2, 82.0, 97.0, 108.0];
    let mut second = general(-0.8);
    second.position = [0.55, 0.71, 0.08];
    second.displacement = Displacement::Isotropic(0.01);
    let period = Period::Incommensurate { order: 2 };
    let atoms = vec![general(1.0), second];
    check_derivatives(&model(cell, &[], [0.13, 0.21, 0.31], period, atoms));
}

#[test]
fn derivatives_of_a_commensurate_structure() {
    let period = Period::Commensurate { phase: 0.03 };
    let wave = [0.0, 0.25, 0.0];
    let atoms = vec![general(1.0)];
    check_derivatives(&model(MONOCLINIC, &two_over_m(), wave, period, atoms));
}

#[test]
fn derivatives_of_an_incommensurate_structure_with_a_window() {
    let period = Period::Incommensurate { order: 2 };
    let wave = [0.0, 0.2137, 0.5];
    let atoms = vec![windowed(1.0)];
    check_derivatives(&model(ORTHORHOMBIC, &mirror(), wave, period, atoms));
}

#[test]
fn derivatives_with_a_window_that_its_site_moves() {
    let period = Period::Incommensurate { order: 2 };
    let wave = [0.0, 0.2137, 0.0];
    // The inversion leaves only some of the waves, but all that is in the window.
    let atoms = vec![ModulatedAtom {
        fillings: Vec::new(),
        shifts: Vec::new(),
        vibrations: Vec::new(),
        magnetism: None,
        ..moved_window()
    }];
    check_derivatives(&model(MONOCLINIC, &inversion(), wave, period, atoms));
}

#[test]
fn derivatives_of_a_commensurate_structure_with_a_window() {
    let period = Period::Commensurate { phase: 0.03 };
    let wave = [0.0, 0.25, 0.0];
    let atoms = vec![windowed(1.0)];
    check_derivatives(&model(MONOCLINIC, &two_over_m(), wave, period, atoms));
}

/// Peterse & Palm, Acta Cryst. 20 (1966) 147: on a threefold axis U₁₁ = U₂₂ = 2U₁₂ and
/// U₁₃ = U₂₃ = 0.
#[test]
fn a_threefold_axis_ties_the_waves_of_the_tensor() {
    let build = |cosine: [f64; 6]| {
        let mut atom = general(1.0);
        atom.position = [0.0, 0.0, 0.2];
        atom.displacement = Displacement::Anisotropic([0.01, 0.01, 0.02, 0.0, 0.0, 0.005]);
        atom.shifts.clear();
        atom.magnetism = None;
        atom.vibrations = vec![Vibration {
            cosine,
            sine: [0.0; 6],
        }];
        let model = ModulatedModel {
            cell: [5.0, 5.0, 7.0, 90.0, 90.0, 120.0],
            operations: vec![Operation::parse("-y,x-y,z,x4").unwrap()],
            waves: vec![[0.0, 0.0, 0.2137]],
            harmonics: Vec::new(),
            satellites: Vec::new(),
            period: Period::Incommensurate { order: 1 },
            atoms: vec![atom],
        };
        ModulatedStructure::new(model).err()
    };
    assert_eq!(build([0.002, 0.002, 0.003, 0.0, 0.0, 0.001]), None);
    for forbidden in [
        [0.002, 0.002, 0.003, 0.0, 0.0, 0.0],
        [0.002, 0.001, 0.003, 0.0, 0.0, 0.001],
        [0.0, 0.0, 0.0, 0.001, 0.0, 0.0],
    ] {
        let what = "displacement parameters";
        assert_eq!(build(forbidden), Some(Error::Modulation { atom: 0, what }));
    }
}

/// Smooth, complex and without the symmetry of anything.
fn aspherical(atom: usize, q: V) -> Option<Aspherical> {
    let turns = 0.02 * q[0] - 0.05 * q[1] + 0.03 * q[2];
    (atom == 0).then(|| Aspherical {
        value: (1.0 + 0.04 * q[1] * q[2]) * Complex64::cis(TAU * turns),
        by_index: [Complex64::ZERO; 3],
        by_cell: [Complex64::ZERO; 6],
        by_own: Vec::new(),
    })
}

/// 1e-6 of the largest intensity, for the waves of `to` tried in the structure `from`.
pub fn check_sums(from: &ModulatedModel, to: &[ModulatedAtom]) {
    let start = ModulatedStructure::new(from.clone()).unwrap();
    let end = ModulatedStructure::new(ModulatedModel {
        atoms: to.to_vec(),
        ..from.clone()
    });
    let end = end.unwrap();
    let list = end.reflections(1.4).unwrap();
    let shapes = || Shapes {
        counts: &[],
        at: aspherical,
    };
    // Of a second radiation behind those of the first.
    let other = |row: usize| if row < list.len() { 1.0 } else { 0.7 };
    let twice = [&list[..], &list[..]].concat();
    let sums = start.sums(
        &twice,
        |row, atom, square| other(row) * lengths(atom, square).0,
        shapes(),
        |_, atom, q| aspherical(atom, q),
    );
    let atoms: Vec<_> = (0..)
        .zip(to)
        .map(|(i, atom)| sums.of_atom(i, atom))
        .collect();
    let mut found = Vec::new();
    sums.intensities(atoms.iter().map(|own| &**own), &mut found);
    let wanted: Vec<f64> = (twice.iter().enumerate())
        .map(|(row, reflection)| {
            let lengths = |atom, square| {
                let (value, slope) = lengths(atom, square);
                (other(row) * value, slope)
            };
            (end.evaluate_with(reflection, lengths, shapes(), shapes())).intensity
        })
        .collect();
    let largest = wanted.iter().copied().fold(0.0, f64::max);
    for ((reflection, found), wanted) in twice.iter().zip(&found).zip(&wanted) {
        assert!(
            (found - wanted).abs() <= 1.0e-6 * largest,
            "{reflection:?}: {found} for {wanted} of {largest}"
        );
    }
}

#[test]
fn the_sums_for_a_search_give_the_same_intensities() {
    let still = |mut atom: ModulatedAtom| {
        atom.fillings = vec![[0.0; 2]; atom.fillings.len()];
        atom.shifts = vec![harmonic([0.0; 3], [0.0; 3]); atom.shifts.len()];
        atom.vibrations = vec![Vibration::default(); atom.vibrations.len()];
        atom
    };
    let period = Period::Incommensurate { order: 3 };
    let commensurate = Period::Commensurate { phase: 0.03 };
    let slant = [5.1, 4.3, 6.2, 82.0, 97.0, 108.0];
    let mut second = general(-0.8);
    second.position = [0.55, 0.71, 0.08];
    second.displacement = Displacement::Isotropic(0.01);
    second.magnetism = None;
    let cases = [
        (
            slant,
            vec![],
            [0.13, 0.21, 0.31],
            period,
            vec![general(1.0), second],
        ),
        (
            ORTHORHOMBIC,
            mirror(),
            [0.0, 0.2137, 0.5],
            period,
            vec![windowed(1.0)],
        ),
        (
            MONOCLINIC,
            two_over_m(),
            [0.0, 0.2137, 0.0],
            period,
            vec![general(1.0), special()],
        ),
        (
            MONOCLINIC,
            two_over_m(),
            [0.0, 0.25, 0.0],
            commensurate,
            vec![general(1.0)],
        ),
        (
            MONOCLINIC,
            two_over_m(),
            [0.0, 0.25, 0.0],
            commensurate,
            vec![windowed(1.0)],
        ),
    ];
    for (cell, ops, wave, period, atoms) in cases {
        let from = atoms.iter().cloned().map(still).collect();
        check_sums(&model(cell, &ops, wave, period, from), &atoms);
    }
}
