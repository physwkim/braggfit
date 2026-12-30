//! Magnetic phases against a direct sum over the atoms of a supercell.

use std::f64::consts::{PI, TAU};
use std::path::Path;
use std::sync::Arc;

use braggfit::engine::{
    Amount, BasisVector, Component, Control, Experiment, FourierMoment, IntensityList, Kind, Line,
    ListKind, Listed, Listing, Magnetic, MagneticAtom, MagneticFormFactor, MagneticSite, Member,
    Moments, Params, Phase, Quantity, RadialTerm, Radiation, Restraint, Sampling, Setup, Single,
    SmallestMagneticSpacing, SmallestSpacing, State, Status, TermSpec, Weighting, calculate,
    initial_parameters, observed_intensities, rietveld,
};
use braggfit::io::Pattern;

/// γr₀/2 (fm), from the constants of CODATA 2018.
const PER_MAGNETON: f64 = 1.913_042_73 * 2.817_940_326_2 / 2.0;
const LENGTHS: [f64; 3] = [9.4, 2.8, 5.8];
const GAUSSIANS: [[f64; 2]; 3] = [[0.4, 12.0], [0.35, 5.0], [0.27, 0.8]];
const CONSTANT: f64 = -0.02;

fn form_factor() -> MagneticFormFactor {
    MagneticFormFactor::from(vec![RadialTerm {
        weight: 1.0,
        order: 0,
        gaussians: GAUSSIANS,
        constant: CONSTANT,
    }])
}

fn phase(cif: &str) -> Phase {
    let path = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/engine/data")
        .join(cif);
    let mut phase = Phase::from_cif("g", &path).unwrap();
    let lengths = ["Pb1", "S1", "O1"]
        .map(String::from)
        .into_iter()
        .zip(LENGTHS);
    phase.lengths = lengths.map(|(label, b)| (label, [b, 0.0].into())).collect();
    phase
}

fn setup(phase: Phase) -> Setup {
    let two_theta: Vec<f64> = (0..3000).map(|i| 6.0 + 0.02 * f64::from(i)).collect();
    Setup {
        data: Arc::new(Pattern {
            intensity: vec![1.0; two_theta.len()],
            two_theta,
            sigma: None,
        }),
        sampling: Sampling::Point,
        weighting: Some(Weighting::Sqrt),
        lines: vec![Line::sharp(1.8)],
        radiation: Radiation::Neutron,
        axial: None,
        radius_mm: None,
        shape: None,
        phases: vec![phase],
        background_terms: 0,
        background_parts: Vec::new(),
        background_filter: None,
        background_least: None,
        max_iterations: 1,
        terms: Vec::new(),
    }
}

fn pattern(phase: Phase, scale: f64) -> Vec<f64> {
    let name = format!("{}/scale", phase.name);
    let setup = setup(phase);
    let mut params = initial_parameters(&setup).unwrap();
    params.get_mut(&name).unwrap().value = scale;
    params.get_mut("pattern/W").unwrap().value = 0.02;
    // Without Lorentzian tails, which are cut by line: a nuclear and a magnetic one apart.
    for name in ["pattern/X", "pattern/Y"] {
        params.get_mut(name).unwrap().value = 0.0;
    }
    calculate(&setup, &params).unwrap().calculated
}

/// Columns are the cell vectors.
fn vectors([a, b, c, alpha, beta, gamma]: [f64; 6]) -> [[f64; 3]; 3] {
    let [ca, cb, cg] = [alpha, beta, gamma].map(|v: f64| v.to_radians().cos());
    let sg = gamma.to_radians().sin();
    let y = (ca - cb * cg) / sg;
    let z = (1.0 - cb * cb - y * y).sqrt();
    [[a, b * cg, c * cb], [0.0, b * sg, c * y], [0.0, 0.0, c * z]]
}

/// In the cell at `cell`.
fn moment([real, imaginary]: [[f64; 3]; 2], wave: [f64; 3], cell: [i32; 3]) -> [f64; 3] {
    let turns: f64 = (0..3).map(|i| wave[i] * f64::from(cell[i])).sum();
    let (sin, cos) = (TAU * turns).sin_cos();
    std::array::from_fn(|i| real[i] * cos + imaginary[i] * sin)
}

struct Atom {
    site: usize,
    position: [f64; 3],
    occupancy: f64,
    /// U_ij in the order 11, 22, 33, 12, 13, 23.
    tensor: [f64; 6],
    /// Along unit vectors parallel to the axes: real, imaginary.
    moment: [[f64; 3]; 2],
}

/// The same atoms in a cell `multiples` as large, as a list of intensities of a phase in P 1.
fn supercell(
    cell: [f64; 6],
    atoms: &[Atom],
    wave: [f64; 3],
    multiples: [i32; 3],
    nuclear: bool,
) -> Phase {
    let direct = vectors(cell);
    let lengths = [cell[0], cell[1], cell[2]];
    let volume = direct[0][0] * direct[1][1] * direct[2][2];
    // Upper triangular, so that its inverse is written down.
    let inverse = {
        let [[a, b, c], [_, d, e], [_, _, f]] = direct;
        [
            [1.0 / a, -b / (a * d), (b * e - c * d) / volume],
            [0.0, 1.0 / d, -e / (d * f)],
            [0.0, 0.0, 1.0 / f],
        ]
    };
    let cartesian = |moment: [f64; 3]| -> [f64; 3] {
        std::array::from_fn(|i| (0..3).map(|j| direct[i][j] * moment[j] / lengths[j]).sum())
    };
    let mut everything = Vec::new();
    for atom in atoms {
        for l in 0..multiples[0] {
            for m in 0..multiples[1] {
                for n in 0..multiples[2] {
                    let cell = [l, m, n];
                    let place: [f64; 3] =
                        std::array::from_fn(|i| atom.position[i] + f64::from(cell[i]));
                    let moment = cartesian(moment(atom.moment, wave, cell));
                    everything.push((atom, place, moment));
                }
            }
        }
    }
    let shortest = 0.85;
    let most: [i32; 3] =
        std::array::from_fn(|i| (f64::from(multiples[i]) * lengths[i] / shortest).ceil() as i32);
    let mut reflections = Vec::new();
    for h in 0..=most[0] {
        for k in -most[1]..=most[1] {
            for l in -most[2]..=most[2] {
                if (h, k, l) <= (0, 0, 0) {
                    continue;
                }
                let hkl = [h, k, l];
                let parent: [f64; 3] =
                    std::array::from_fn(|i| f64::from(hkl[i]) / f64::from(multiples[i]));
                let q: [f64; 3] =
                    std::array::from_fn(|i| (0..3).map(|j| inverse[j][i] * parent[j]).sum());
                let square: f64 = q.iter().map(|v| v * v).sum();
                if square * shortest * shortest > 1.0 {
                    continue;
                }
                let own: [f64; 3] = std::array::from_fn(|i| {
                    parent[i] * inverse[i].iter().map(|v| v * v).sum::<f64>().sqrt()
                });
                let s = 0.25 * square;
                let form = CONSTANT
                    + (GAUSSIANS.iter())
                        .map(|[a, b]| a * (-b * s).exp())
                        .sum::<f64>();
                let mut waves = [[0.0; 2]; 4];
                for (atom, place, moment) in &everything {
                    let u = &atom.tensor;
                    let exponent = u[0] * own[0] * own[0]
                        + u[1] * own[1] * own[1]
                        + u[2] * own[2] * own[2]
                        + 2.0
                            * (u[3] * own[0] * own[1]
                                + u[4] * own[0] * own[2]
                                + u[5] * own[1] * own[2]);
                    let weight = atom.occupancy * (-2.0 * PI * PI * exponent).exp();
                    let turns: f64 = (0..3).map(|i| parent[i] * place[i]).sum();
                    let (sin, cos) = (TAU * turns).sin_cos();
                    let along: f64 = (0..3).map(|i| moment[i] * q[i]).sum::<f64>() / square;
                    let across = |i: usize| moment[i] - along * q[i];
                    let own = PER_MAGNETON * form;
                    let b = if nuclear { LENGTHS[atom.site] } else { 0.0 };
                    let sizes = [b, own * across(0), own * across(1), own * across(2)];
                    for (wave, size) in waves.iter_mut().zip(sizes) {
                        wave[0] += weight * size * cos;
                        wave[1] += weight * size * sin;
                    }
                }
                let strength: f64 = waves.iter().flatten().map(|v| v * v).sum();
                reflections.push(Listed {
                    hkl,
                    multiplicity: 2,
                    value: 2.0 * strength,
                });
            }
        }
    }
    let large: [f64; 3] = std::array::from_fn(|i| cell[i] * f64::from(multiples[i]));
    let [alpha, beta, gamma] = [cell[3], cell[4], cell[5]];
    let cif = format!(
        "data_h\n_cell_length_a {}\n_cell_length_b {}\n_cell_length_c {}\n\
         _cell_angle_alpha {alpha}\n_cell_angle_beta {beta}\n_cell_angle_gamma {gamma}\n\
         _symmetry_space_group_name_H-M 'P 1'\nloop_\n_atom_site_label\n\
         _atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n\
         S1 S 0 0 0\n",
        large[0], large[1], large[2]
    );
    let mut phase = Phase::from_cif_text("h", cif.into()).unwrap();
    phase.intensities = Some(Listing {
        amount: Amount::Strength,
        reflections,
    });
    phase
}

fn compare(own: &[f64], direct: &[f64]) {
    let largest = direct.iter().copied().fold(0.0, f64::max);
    let worst = own.iter().zip(direct).map(|(a, b)| (a - b).abs());
    let worst = worst.fold(0.0, f64::max) / largest;
    println!("{worst:.1e} of the highest point");
    assert!(largest > 0.0 && worst < 1.0e-6, "{worst:.1e}");
}

const OBLIQUE: [f64; 6] = [5.0, 6.0, 7.0, 82.0, 97.0, 108.0];
const PLACES: [[f64; 3]; 3] = [
    [0.150, 0.220, 0.310],
    [0.400, 0.100, 0.700],
    [0.600, 0.350, 0.120],
];
const TENSORS: [[f64; 6]; 3] = [
    [0.010, 0.014, 0.018, 0.004, 0.002, 0.003],
    [0.012, 0.009, 0.020, 0.001, -0.003, 0.002],
    [0.011, 0.013, 0.010, 0.002, 0.001, -0.002],
];
const MOMENTS: [[[f64; 3]; 2]; 2] = [
    [[1.2, -0.7, 2.1], [0.4, 1.5, -0.3]],
    [[-1.2, 0.7, -2.1], [0.9, -0.2, 0.6]],
];

fn oblique(magnetic: Option<Magnetic>) -> Phase {
    let mut text = std::fs::read_to_string(
        Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/engine/data/oblique.cif"),
    )
    .unwrap();
    text.truncate(text.find("Pb1 0.010").unwrap());
    for (label, tensor) in ["Pb1", "S1", "O1"].iter().zip(TENSORS) {
        text += label;
        for value in tensor {
            text += &format!(" {value}");
        }
        text += "\n";
    }
    let mut read = Phase::from_cif_text("g", text.into()).unwrap();
    read.lengths = phase("oblique.cif").lengths;
    read.magnetic = magnetic;
    read
}

fn atom(name: &str, site: &str, image: &str, [real, imaginary]: [[f64; 3]; 2]) -> MagneticAtom {
    MagneticAtom {
        name: name.into(),
        site: site.into(),
        image: image.into(),
        form_factor: form_factor(),
        multipoles: Vec::new(),
        moments: vec![FourierMoment { real, imaginary }],
        form: braggfit::engine::MomentForm::Components,
    }
}

fn in_oblique(wave: [f64; 3], real: bool, nuclear: bool) -> (Magnetic, Vec<Atom>) {
    let mut moments = MOMENTS;
    if real {
        moments.iter_mut().for_each(|m| m[1] = [0.0; 3]);
    }
    let magnetic = Magnetic {
        nuclear,
        waves: vec![wave],
        operations: Vec::new(),
        moments: Moments::Atoms(vec![
            atom("one", "Pb1", "x,y,z", moments[0]),
            atom("two", "O1", "x,y,z", moments[1]),
        ]),
    };
    let atoms = (0..3).map(|site| Atom {
        site,
        position: PLACES[site],
        occupancy: 1.0,
        tensor: TENSORS[site],
        moment: match site {
            0 => moments[0],
            1 => [[0.0; 3]; 2],
            _ => moments[1],
        },
    });
    (magnetic, atoms.collect())
}

fn matches_the_supercell(wave: [f64; 3], multiples: [i32; 3], nuclear: bool) {
    let real = wave.iter().all(|k| (2.0 * k).fract() == 0.0);
    let (magnetic, atoms) = in_oblique(wave, real, nuclear);
    let cells = f64::from(multiples.iter().product::<i32>());
    let direct = supercell(OBLIQUE, &atoms, wave, multiples, nuclear);
    compare(
        &pattern(oblique(Some(magnetic)), 1.0),
        &pattern(direct, 1.0 / (cells * cells)),
    );
}

#[test]
fn moments_of_the_nuclear_cell_add_to_the_nuclear_lines() {
    matches_the_supercell([0.0; 3], [1; 3], true);
}

#[test]
fn a_wave_on_the_zone_boundary_is_a_doubled_cell() {
    matches_the_supercell([0.5, 0.0, 0.5], [2, 1, 2], true);
}

#[test]
fn a_wave_of_a_third_is_a_tripled_cell() {
    matches_the_supercell([1.0 / 3.0, 0.0, 0.0], [3, 1, 1], true);
}

/// With the wave in a multiple of the cell, the direct sum has every moment of the crystal.
#[test]
fn a_sine_wave_of_amplitude_two_has_a_largest_moment_of_two() {
    for (wave, multiples, most) in [
        ([0.25, 0.0, 0.0], [4, 1, 1], [2.0, 0.0, -2.0, 0.0]),
        ([0.5, 0.0, 0.0], [2, 1, 1], [2.0, -2.0, 2.0, -2.0]),
    ] {
        let (mut magnetic, mut atoms) = in_oblique(wave, true, true);
        let sine = [[0.0, 0.0, 2.0], [0.0; 3]];
        let Moments::Atoms(own) = &mut magnetic.moments else {
            unreachable!()
        };
        own.truncate(1);
        own[0] = atom("one", "Pb1", "x,y,z", sine);
        atoms[0].moment = sine;
        atoms[2].moment = [[0.0; 3]; 2];
        for (cell, most) in (0..).zip(most) {
            assert!((moment(sine, wave, [cell, 0, 0])[2] - most).abs() < 1.0e-12);
        }
        let cells = f64::from(multiples.iter().product::<i32>());
        let setup = setup(oblique(Some(magnetic.clone())));
        let params = initial_parameters(&setup).unwrap();
        assert_eq!(params["g/one/mz"].value, 2.0);
        compare(
            &pattern(oblique(Some(magnetic)), 1.0),
            &pattern(
                supercell(OBLIQUE, &atoms, wave, multiples, true),
                1.0 / (cells * cells),
            ),
        );
    }
}

#[test]
fn a_phase_can_have_its_magnetic_lines_alone() {
    matches_the_supercell([0.0; 3], [1; 3], false);
    matches_the_supercell([0.0, 0.5, 0.0], [1, 2, 1], false);
}

/// The four images in P 2₁2₁2₁ of one atom with its moment, of which the first two operations
/// here reverse time or not.
#[test]
fn an_antiferromagnet_follows_its_magnetic_group() {
    const OPERATIONS: [([f64; 3], [f64; 3]); 4] = [
        ([1.0, 1.0, 1.0], [0.0, 0.0, 0.0]),
        ([-1.0, -1.0, 1.0], [0.5, 0.0, 0.5]),
        ([-1.0, 1.0, -1.0], [0.0, 0.5, 0.5]),
        ([1.0, -1.0, -1.0], [0.5, 0.5, 0.0]),
    ];
    let moment = [1.7, -0.8, 2.4];
    let mut magnetic = phase("general.cif");
    magnetic.set_anisotropic(|_| false).unwrap();
    magnetic.magnetic = Some(Magnetic {
        nuclear: true,
        waves: vec![[0.0; 3]],
        operations: ["-x+1/2,-y,z+1/2,-1", "-x,y+1/2,-z+1/2,1"]
            .map(String::from)
            .to_vec(),
        moments: Moments::Atoms(vec![atom("one", "Pb1", "x,y,z", [moment, [0.0; 3]])]),
    });
    let u = [0.010, 0.008, 0.015];
    let mut atoms = Vec::new();
    for site in 0..3 {
        for ((turn, shift), sign) in OPERATIONS.into_iter().zip([1.0, -1.0, 1.0, -1.0]) {
            atoms.push(Atom {
                site,
                position: std::array::from_fn(|i| turn[i] * PLACES[site][i] + shift[i]),
                occupancy: 1.0,
                tensor: [u[site], u[site], u[site], 0.0, 0.0, 0.0],
                moment: match site {
                    0 => [
                        std::array::from_fn(|i| sign * turn[i] * moment[i]),
                        [0.0; 3],
                    ],
                    _ => [[0.0; 3]; 2],
                },
            });
        }
    }
    let cell = [6.0, 7.0, 8.0, 90.0, 90.0, 90.0];
    compare(
        &pattern(magnetic, 1.0),
        &pattern(supercell(cell, &atoms, [0.0; 3], [1; 3], true), 1.0),
    );
}

/// Of P2₁2₁2₁, whose space group extinguishes h00, 0k0 and 00l of odd index.
fn with_magnetic_axes(wave: [f64; 3], operations: &[&str]) -> Phase {
    let mut magnetic = phase("general.cif");
    let moment = [[1.7, -0.8, 2.4], [0.0; 3]];
    magnetic.magnetic = Some(Magnetic {
        nuclear: true,
        waves: vec![wave],
        operations: operations.iter().map(|text| text.to_string()).collect(),
        moments: Moments::Atoms(vec![atom("one", "Pb1", "x,y,z", moment)]),
    });
    magnetic
}

#[test]
fn a_reflection_of_the_magnetic_structure_alone_has_its_own_place() {
    let own = ["-x+1/2,-y,z+1/2,-1", "-x,y+1/2,-z+1/2,1"];
    let magnetic = with_magnetic_axes([0.0; 3], &own);
    let single = Single::new(0, &magnetic, &[[0, 1, 0]]).unwrap();
    let mut setup = setup(magnetic.clone());
    setup.terms = vec![Arc::new(single)];
    let mut params = initial_parameters(&setup).unwrap();
    let before = calculate(&setup, &params).unwrap().calculated;
    params.get_mut("g/shift_0_1_0").unwrap().value = 0.1;
    let after = calculate(&setup, &params).unwrap().calculated;
    // d = 7 Å; the next reflection is at 17.2°.
    let place = 2.0 * (0.5_f64 * 1.8 / 7.0).asin().to_degrees();
    let changed = |low: f64, high: f64| {
        let points = setup.data.two_theta.iter().zip(before.iter().zip(&after));
        let inside = points.filter(|(x, _)| (low..high).contains(*x));
        inside.map(|(_, (a, b))| (a - b).abs()).fold(0.0, f64::max)
    };
    assert!(changed(place - 0.5, place + 0.5) > 0.0);
    assert!(changed(20.0, 66.0) < 1.0e-3 * changed(place - 0.5, place + 0.5));

    // The magnetic group extinguishes these two as well.
    for hkl in [[1, 0, 0], [0, 0, 1]] {
        let error = Single::new(0, &magnetic, &[hkl]).unwrap_err().to_string();
        assert!(error.contains("is no reflection of this phase"), "{error}");
    }
    let nuclear = phase("general.cif");
    for (phase, hkl) in [(&nuclear, [0, 1, 0]), (&magnetic, [0; 3])] {
        let error = Single::new(0, phase, &[hkl]).unwrap_err().to_string();
        assert!(error.contains("is no reflection of this phase"), "{error}");
    }
    // Along the wave: 0 0 0 + k.
    let shifted = with_magnetic_axes([0.0, 1.0, 0.0], &[]);
    Single::new(0, &shifted, &[[0, 1, 0], [1, 0, 0]]).unwrap();
    // No whole index comes from half a wave.
    let half = with_magnetic_axes([0.0, 0.5, 0.0], &[]);
    Single::new(0, &half, &[[0, 1, 0]]).unwrap_err();
}

#[test]
fn basis_vectors_give_the_same_pattern_as_the_moments_they_add_to() {
    for wave in [[0.0_f64; 3], [0.5, 0.0, 0.5], [0.13, 0.21, 0.0]] {
        let real = (2.0 * wave[0]).fract() == 0.0;
        let (atoms, _) = in_oblique(wave, real, true);
        let Moments::Atoms(own) = &atoms.moments else {
            unreachable!()
        };
        let along = |axis: usize, value: f64, times_i: bool| {
            let mut amplitude = [[0.0; 2]; 3];
            amplitude[axis] = if times_i { [0.0, 1.0] } else { [1.0, 0.0] };
            BasisVector {
                wave: 0,
                amplitudes: vec![amplitude],
                domains: Vec::new(),
                real: value,
                imaginary: 0.0,
            }
        };
        let sites = own.iter().map(|atom| MagneticSite {
            name: atom.name.clone(),
            site: atom.site.clone(),
            images: vec!["x,y,z".into()],
            form_factor: form_factor(),
            multipoles: Vec::new(),
            modes: (0..3)
                .map(|axis| match real {
                    true => along(axis, atom.moments[0].real[axis], false),
                    false => BasisVector {
                        imaginary: atom.moments[0].imaginary[axis],
                        ..along(axis, atom.moments[0].real[axis], false)
                    },
                })
                .collect(),
        });
        let modes = Magnetic {
            moments: Moments::Modes(sites.collect()),
            ..atoms.clone()
        };
        compare(
            &pattern(oblique(Some(modes)), 1.0),
            &pattern(oblique(Some(atoms)), 1.0),
        );
    }
}

fn size_of(atom: &str) -> Quantity {
    Quantity::Moment {
        phase: "g".into(),
        atom: atom.into(),
    }
}

fn slopes_match(quantity: &Quantity, phases: &[Phase], params: &Params) {
    let found = quantity.measure(phases, params).unwrap();
    for (name, param) in params {
        let at = |step: f64| {
            let mut moved = params.clone();
            moved.get_mut(name).unwrap().value += step;
            quantity.measure(phases, &moved).unwrap().value
        };
        let step = 1e-5 * param.value.abs().max(1.0);
        let slope = (at(step) - at(-step)) / (2.0 * step);
        let own = found.by.get(name).copied().unwrap_or(0.0);
        assert!((own - slope).abs() < 1e-7, "{name}: {own} for {slope}");
    }
}

#[test]
fn the_size_of_a_moment_and_its_slopes_are_those_of_its_vector() {
    let (plain, _) = in_oblique([0.5, 0.0, 0.5], true, true);
    let Moments::Atoms(own) = &plain.moments else {
        unreachable!()
    };
    let mut turned = plain.clone();
    if let Moments::Atoms(atoms) = &mut turned.moments {
        atoms
            .iter_mut()
            .for_each(|atom| atom.form = braggfit::engine::MomentForm::Spherical);
    }
    // The first gives 0.75 m, along b and c by i·(−0.75 i).
    let sites = own.iter().map(|atom| {
        let m = atom.moments[0].real;
        let vector = |amplitude: [[f64; 2]; 3], real, imaginary| BasisVector {
            wave: 0,
            amplitudes: vec![amplitude],
            domains: Vec::new(),
            real,
            imaginary,
        };
        MagneticSite {
            name: atom.name.clone(),
            site: atom.site.clone(),
            images: vec!["x,y,z".into()],
            form_factor: form_factor(),
            multipoles: Vec::new(),
            modes: vec![
                vector([[m[0], 0.0], [0.0, m[1]], [0.0, m[2]]], 0.75, -0.75),
                vector([[0.0, 0.0], [0.0, m[1]], [0.0, -m[2]]], 0.0, 0.0),
            ],
        }
    });
    let modes = Magnetic {
        moments: Moments::Modes(sites.collect()),
        ..plain.clone()
    };
    for (magnetic, share) in [(&plain, 1.0), (&turned, 1.0), (&modes, 0.75)] {
        let phases = [oblique(Some(magnetic.clone()))];
        let params = initial_parameters(&setup(phases[0].clone())).unwrap();
        for atom in own {
            let m = atom.moments[0].real;
            let length = |v: &[f64; 3]| v.iter().map(|x| x * x).sum::<f64>().sqrt();
            let axes = vectors(OBLIQUE);
            let along: [f64; 3] =
                std::array::from_fn(|i| (0..3).map(|j| axes[i][j] * m[j] / OBLIQUE[j]).sum());
            let found = size_of(&atom.name).measure(&phases, &params).unwrap();
            assert!((found.value - share * length(&along)).abs() < 1e-9);
            assert!(!found.by.is_empty());
            slopes_match(&size_of(&atom.name), &phases, &params);
        }
    }
    let refused = |magnetic: Option<Magnetic>, atom: &str, why: &str| {
        let phases = [oblique(magnetic)];
        let params = initial_parameters(&setup(phases[0].clone())).unwrap();
        let error = size_of(atom).measure(&phases, &params).unwrap_err();
        assert!(error.to_string().contains(why), "{error}");
    };
    refused(None, "one", "no magnetic structure");
    refused(Some(plain), "three", "no magnetic atom three");
}

#[test]
fn the_size_of_a_moment_with_waves_is_the_root_mean_square_over_the_cells() {
    let (mut plain, _) = in_oblique([0.25, 0.0, 0.0], false, true);
    plain
        .waves
        .extend([[0.0, 1.0 / 3.0, 0.0], [0.5, 0.0, 0.0], [0.0; 3]]);
    let further = [
        ([0.3, -0.7, 0.2], [0.9, 0.1, -0.4]),
        ([0.6, 0.2, 0.5], [0.0; 3]),
        ([-0.4, 0.8, 0.1], [0.0; 3]),
    ];
    let further = further.map(|(real, imaginary)| FourierMoment { real, imaginary });
    let Moments::Atoms(atoms) = &mut plain.moments else {
        unreachable!()
    };
    (atoms.iter_mut()).for_each(|atom| atom.moments.extend(further));
    let own = atoms.clone();
    let mut turned = plain.clone();
    if let Moments::Atoms(atoms) = &mut turned.moments {
        (atoms.iter_mut()).for_each(|atom| atom.form = braggfit::engine::MomentForm::Spherical);
    }
    // Each amplitude M as (0.6 + 0.8 i)·(0.6 − 0.8 i) M.
    let sites = own.iter().map(|atom| MagneticSite {
        name: atom.name.clone(),
        site: atom.site.clone(),
        images: vec!["x,y,z".into()],
        form_factor: form_factor(),
        multipoles: Vec::new(),
        modes: (atom.moments.iter().enumerate())
            .map(|(wave, m)| {
                // One coefficient is enough where k is its own opposite.
                let [c, s] = if wave < 2 { [0.6, 0.8] } else { [1.0, 0.0] };
                BasisVector {
                    wave,
                    amplitudes: vec![std::array::from_fn(|i| {
                        let (re, im) = (m.real[i], m.imaginary[i]);
                        [c * re + s * im, c * im - s * re]
                    })],
                    domains: Vec::new(),
                    real: c,
                    imaginary: s,
                }
            })
            .collect(),
    });
    let modes = Magnetic {
        moments: Moments::Modes(sites.collect()),
        ..plain.clone()
    };
    let axes = vectors(OBLIQUE);
    for magnetic in [&plain, &turned, &modes] {
        let phases = [oblique(Some(magnetic.clone()))];
        let params = initial_parameters(&setup(phases[0].clone())).unwrap();
        for atom in &own {
            let mut squares = 0.0;
            for cell in 0..12 {
                let place = [f64::from(cell % 4), f64::from(cell / 4), 0.0];
                let mut moment = [0.0; 3];
                for (k, own) in plain.waves.iter().zip(&atom.moments) {
                    let turn = std::f64::consts::TAU * (k[0] * place[0] + k[1] * place[1]);
                    for (i, m) in moment.iter_mut().enumerate() {
                        *m += (0..3)
                            .map(|j| {
                                let along =
                                    own.real[j] * turn.cos() + own.imaginary[j] * turn.sin();
                                along * axes[i][j] / OBLIQUE[j]
                            })
                            .sum::<f64>();
                    }
                }
                squares += moment.iter().map(|m| m * m).sum::<f64>() / 12.0;
            }
            let found = size_of(&atom.name).measure(&phases, &params).unwrap();
            assert!(
                (found.value - squares.sqrt()).abs() < 1e-9,
                "{}",
                found.value
            );
            slopes_match(&size_of(&atom.name), &phases, &params);
            for (w, own) in atom.moments.iter().enumerate() {
                let part = |wave| Quantity::RealPart {
                    phase: "g".into(),
                    atom: atom.name.clone(),
                    wave,
                };
                let along: [f64; 3] = std::array::from_fn(|i| {
                    (0..3).map(|j| axes[i][j] * own.real[j] / OBLIQUE[j]).sum()
                });
                let length = along.iter().map(|v| v * v).sum::<f64>().sqrt();
                let found = part(w + 1).measure(&phases, &params).unwrap().value;
                assert!((found - length).abs() < 1e-9, "{found} {length}");
                slopes_match(&part(w + 1), &phases, &params);
                for none in [0, 5] {
                    assert!(part(none).measure(&phases, &params).is_err());
                }
            }
        }
    }
}

#[test]
fn a_moment_is_held_at_the_size_of_its_restraint() {
    let (magnetic, _) = in_oblique([0.0; 3], true, true);
    let mut setup = setup(oblique(Some(magnetic)));
    let mut params = initial_parameters(&setup).unwrap();
    params.get_mut("pattern/W").unwrap().value = 0.02;
    let mut data = (*setup.data).clone();
    data.intensity = calculate(&setup, &params).unwrap().calculated;
    setup.data = Arc::new(data);
    setup.max_iterations = 40;
    for (name, param) in &mut params {
        param.state = match name.starts_with("g/one/m") {
            true => State::Free {
                min: None,
                max: None,
            },
            false => State::Fixed,
        };
    }
    let mut experiment = Experiment::from(setup);
    let phases = experiment.patterns[0].setup.phases.clone();
    let before = size_of("one").measure(&phases, &params).unwrap().value;
    let target = 1.02 * before;
    experiment.restraints = vec![Restraint {
        quantity: size_of("one"),
        target,
        sigma: 1e-6,
    }];
    let refined = rietveld(&experiment, &params, &Control::default()).unwrap();
    assert!((refined.restraints[0].value - target).abs() < 1e-5);
}

#[test]
fn a_magnetic_structure_is_for_neutrons() {
    let (magnetic, _) = in_oblique([0.0; 3], true, true);
    let mut setup = setup(oblique(Some(magnetic)));
    setup.radiation = Radiation::XRay { polarization: 0.5 };
    let mut bare = setup.phases[0].clone();
    bare.magnetic.as_mut().unwrap().moments = Moments::Atoms(Vec::new());
    for (mut phase, lebail, refused) in [
        (setup.phases[0].clone(), false, true),
        (setup.phases[0].clone(), true, true),
        (bare.clone(), false, true),
        (bare, true, false),
    ] {
        phase.lebail = lebail;
        setup.phases[0] = phase;
        match initial_parameters(&setup) {
            Ok(_) => assert!(!refused),
            Err(error) => assert!(
                refused && error.to_string().contains("for neutrons alone"),
                "{error}"
            ),
        }
    }
}

#[test]
fn a_changed_field_of_a_phase_shows_in_its_fields() {
    let (magnetic, _) = in_oblique([0.0; 3], true, true);
    let (bare, own) = (oblique(None).fields(), oblique(Some(magnetic)).fields());
    let changed = bare.iter().zip(&own).filter(|(bare, own)| bare != own);
    let changed: Vec<&str> = changed.map(|(_, own)| own.0).collect();
    assert_eq!(changed, ["magnetic"]);
}

/// d and hkl of the reflections in each pattern.
fn listed(experiment: &Experiment, params: &Params) -> Vec<Vec<(f64, [f64; 3])>> {
    let observed = observed_intensities(experiment, params, &[]).unwrap();
    let lists = observed.into_iter().map(|own| own.reflections);
    lists
        .map(|own| own.into_iter().map(|r| (r.d, r.hkl)).collect())
        .collect()
}

#[test]
fn a_smallest_spacing_is_for_one_pattern_and_for_satellites_too() {
    let phase = with_magnetic_axes([0.0, 0.5, 0.0], &[]);
    let limit = 2.99;
    let mut short = setup(phase.clone());
    short.terms = vec![Arc::new(SmallestSpacing::new(0, &phase, limit).unwrap())];
    let member = |name: &str, setup| Member {
        name: name.into(),
        weight: 1.0,
        setup,
    };
    let experiment = Experiment {
        patterns: vec![member("all", setup(phase.clone())), member("short", short)],
        restraints: Vec::new(),
        restraints_by_chi2: false,
        bodies: Vec::new(),
    };
    let mut params = initial_parameters(&experiment).unwrap();
    let lists = listed(&experiment, &params);
    let above: Vec<_> = (lists[0].iter().copied())
        .filter(|(d, _)| *d >= limit)
        .collect();
    assert!(above.len() < lists[0].len());
    assert_eq!(lists[1], above);
    let is_satellite = |(_, hkl): &(f64, [f64; 3])| hkl[1].fract() != 0.0;
    assert!(above.iter().any(is_satellite) && !above.iter().all(is_satellite));

    // The cell of the phase decides, whatever the refined one is.
    params.get_mut("g/a").unwrap().value *= 0.98;
    params.get_mut("g/b").unwrap().value *= 0.98;
    params.get_mut("g/c").unwrap().value *= 0.98;
    let moved = &listed(&experiment, &params)[1];
    let indices = |list: &[(f64, [f64; 3])]| list.iter().map(|(_, hkl)| *hkl).collect::<Vec<_>>();
    assert_eq!(indices(moved), indices(&above));

    for d in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert!(SmallestSpacing::new(0, &phase, d).is_err(), "{d}");
    }
}

#[test]
fn moments_can_have_a_smallest_spacing_of_their_own() {
    let limit = 2.99;
    let own = ["-x+1/2,-y,z+1/2,-1", "-x,y+1/2,-z+1/2,1"];
    for phase in [
        with_magnetic_axes([0.0; 3], &own),
        with_magnetic_axes([0.0, 0.5, 0.0], &[]),
    ] {
        let pattern = |terms: Vec<Arc<dyn braggfit::engine::Term>>, phase: &Phase| {
            let mut setup = setup(phase.clone());
            setup.terms = terms;
            let mut params = initial_parameters(&setup).unwrap();
            // The one it starts from is fitted to the data.
            params.get_mut("g/scale").unwrap().value = 1.0;
            // Without Lorentzian tails, as in `pattern`.
            for name in ["pattern/X", "pattern/Y"] {
                params.get_mut(name).unwrap().value = 0.0;
            }
            calculate(&setup, &params).unwrap().calculated
        };
        let mut nuclei = phase.clone();
        nuclei.magnetic = None;
        let mut moments = phase.clone();
        moments.magnetic.as_mut().unwrap().nuclear = false;
        let all = SmallestSpacing::new(0, &phase, limit).unwrap();
        let magnetic = SmallestMagneticSpacing::new(0, &phase, limit).unwrap();
        let [cut, nuclei, moments] = [
            pattern(vec![Arc::new(magnetic)], &phase),
            pattern(Vec::new(), &nuclei),
            pattern(vec![Arc::new(all)], &moments),
        ];
        assert_ne!(cut, pattern(Vec::new(), &phase));
        assert_ne!(cut, nuclei);
        let highest = cut.iter().copied().fold(0.0, f64::max);
        for ((cut, nuclei), moments) in cut.iter().zip(&nuclei).zip(&moments) {
            assert!((cut - nuclei - moments).abs() < 1.0e-9 * highest);
        }
        assert!(SmallestMagneticSpacing::new(0, &phase, 0.0).is_err());
        let mut bare = phase;
        bare.magnetic = None;
        assert!(SmallestMagneticSpacing::new(0, &bare, limit).is_err());
    }
}

/// The intensity goes with the square of the moment and has no slope where there is none.
#[test]
fn a_moment_that_starts_at_nothing_is_found() {
    let own = ["-x+1/2,-y,z+1/2,-1", "-x,y+1/2,-z+1/2,1"];
    let mut setup = setup(with_magnetic_axes([0.0; 3], &own));
    setup.max_iterations = 100;
    let mut params = initial_parameters(&setup).unwrap();
    params.get_mut("pattern/W").unwrap().value = 0.02;
    let names: Vec<String> = params
        .iter()
        .filter(|(name, param)| name.starts_with("g/one/") && param.value != 0.0)
        .map(|(name, _)| name.clone())
        .collect();
    assert_eq!(names.len(), 3, "{names:?}");
    let y = calculate(&setup, &params).unwrap().calculated;
    let highest = y.iter().copied().fold(0.0, f64::max);
    let data = Arc::make_mut(&mut setup.data);
    data.sigma = Some(y.iter().map(|y| (y + 0.01 * highest).sqrt()).collect());
    data.intensity = y;
    let mut free = |name: &str, value: f64| -> f64 {
        let param = params.get_mut(name).unwrap();
        param.state = State::Free {
            min: None,
            max: None,
        };
        std::mem::replace(&mut param.value, value)
    };
    let scale = free("g/scale", 1.1);
    let moments: Vec<f64> = names.iter().map(|name| free(name, 0.0)).collect();
    let outcome = rietveld(&setup, &params, &Control::default()).unwrap();
    assert_eq!(outcome.status, Status::Converged);
    // Which of two opposite signs is not to be told.
    for (name, truth) in names
        .iter()
        .zip(moments)
        .chain([(&"g/scale".into(), scale)])
    {
        let own = outcome.values.iter().find(|own| own.name == *name).unwrap();
        let off = (own.value.abs() - truth.abs()).abs() / own.esd.unwrap();
        assert!(off < 0.01, "{name}: {} for {truth}, {off} esd", own.value);
    }
}

/// The satellites have 1.25 times their calculated intensity, so that R is 0.25 / 1.25.
#[test]
fn nuclear_and_magnetic_reflections_have_r_values_of_their_own() {
    let phase = with_magnetic_axes([0.0, 0.5, 0.0], &[]);
    let mut alone = phase.clone();
    alone.magnetic.as_mut().unwrap().nuclear = false;
    let mut setup = setup(phase);
    let mut params = initial_parameters(&setup).unwrap();
    params.get_mut("pattern/W").unwrap().value = 1.0e-3;
    let mut magnetic = setup.clone();
    magnetic.phases = vec![alone];
    let own = calculate(&magnetic, &params).unwrap().calculated;
    let mut data = Pattern::clone(&setup.data);
    data.intensity = calculate(&setup, &params).unwrap().calculated;
    for (y, own) in data.intensity.iter_mut().zip(own) {
        *y += 0.25 * own;
    }
    setup.data = Arc::new(data);
    let found = observed_intensities(&setup, &params, &[])
        .unwrap()
        .remove(0);
    let own = &found.phases[0];
    let low = |hkl: [f64; 3]| {
        let mut all = found.reflections.iter();
        all.find(|own| own.hkl.map(f64::abs) == hkl).unwrap()
    };
    let (main, satellite) = (low([1.0, 1.0, 0.0]), low([0.0, 0.5, 0.0]));
    assert!(!main.magnetic && satellite.magnetic);
    assert!((satellite.observed.unwrap() / satellite.calculated - 1.25).abs() < 1.0e-3);
    // Where lines overlap, the partition brings some of the misfit to the others.
    let (nuclear, magnetic) = (own.nuclear.unwrap(), own.magnetic.unwrap());
    assert!(nuclear < 0.05 && nuclear < own.bragg.unwrap(), "{own:?}");
    assert!((0.1..=0.2 + 1.0e-6).contains(&magnetic), "{own:?}");
    assert_eq!(own.purely_magnetic, None);
    assert!(found.reflections.iter().all(|own| !own.mixed));
}

#[test]
fn a_magnetic_reflection_without_a_nuclear_one_is_purely_magnetic() {
    let own = ["-x+1/2,-y,z+1/2,-1", "-x,y+1/2,-z+1/2,1"];
    let mut setup = setup(with_magnetic_axes([0.0; 3], &own));
    let params = initial_parameters(&setup).unwrap();
    let mut data = Pattern::clone(&setup.data);
    data.intensity = calculate(&setup, &params).unwrap().calculated;
    data.intensity.iter_mut().for_each(|y| *y *= 1.25);
    setup.data = Arc::new(data);
    let found = observed_intensities(&setup, &params, &[])
        .unwrap()
        .remove(0);
    let kinds = |hkl: [f64; 3]| -> Vec<(bool, bool)> {
        let own = found
            .reflections
            .iter()
            .filter(|own| own.hkl.map(f64::abs) == hkl);
        own.map(|own| (own.magnetic, own.mixed)).collect()
    };
    assert_eq!(kinds([0.0, 1.0, 0.0]), [(true, false)]);
    assert_eq!(kinds([1.0, 1.0, 0.0]), [(false, true), (true, true)]);
    let own = &found.phases[0];
    for r in [own.bragg, own.nuclear, own.magnetic, own.purely_magnetic] {
        assert!((r.unwrap() - 0.2).abs() < 1.0e-3, "{own:?}");
    }
}

#[test]
fn the_kinds_of_a_list_have_r_values_of_their_own() {
    let of = |satellite: i32| Component {
        hkl: [1, 2, 1],
        satellite,
        ..Component::default()
    };
    let list = |observations: Vec<Vec<Component>>| {
        let mut setup = setup(with_magnetic_axes([0.0, 0.5, 0.0], &[]));
        let numbers: Vec<f64> = (1..=observations.len()).map(|n| n as f64).collect();
        setup.data = Arc::new(Pattern {
            intensity: vec![1.0; numbers.len()],
            sigma: Some(vec![1.0; numbers.len()]),
            two_theta: numbers,
        });
        let list = TermSpec::Intensities(IntensityList {
            kind: ListKind::Crystal,
            half_wavelength: false,
            domain_scales: false,
            weights: Vec::new(),
            flipping: None,
            observations: Arc::new(observations),
        });
        setup.terms = vec![list.build(&setup.phases).unwrap()];
        setup
    };
    let kinds = |observations, times: &[f64]| {
        let mut setup = list(observations);
        let params = initial_parameters(&setup).unwrap();
        let mut data = Pattern::clone(&setup.data);
        let calculated = calculate(&setup, &params).unwrap().calculated;
        data.intensity = calculated
            .iter()
            .zip(times)
            .map(|(y, times)| y * times)
            .collect();
        setup.data = Arc::new(data);
        observed_intensities(&setup, &params, &[])
            .unwrap()
            .remove(0)
            .kinds
    };
    let found = kinds(
        vec![vec![of(0)], vec![of(1)], vec![of(0), of(1)], vec![of(-1)]],
        &[1.0, 1.25, 2.0, 1.25],
    );
    let expected = [
        (Kind::Nuclear, 1, 0.0),
        (Kind::Magnetic, 2, 0.2),
        (Kind::Mixed, 1, 0.5),
    ];
    assert_eq!(found.len(), expected.len());
    for (own, (kind, observations, misfit)) in found.iter().zip(expected) {
        assert_eq!((own.kind, own.observations), (kind, observations));
        let of_f = 1.0 - f64::sqrt(1.0 - misfit);
        for (own, expected) in [
            (own.squares, misfit),
            (own.weighted, misfit),
            (own.amplitudes, of_f),
        ] {
            assert!((own.unwrap() - expected).abs() < 1.0e-9, "{found:?}");
        }
    }
    assert!(kinds(vec![vec![of(0)]; 2], &[1.0; 2]).is_empty());
}
