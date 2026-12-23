//! Atoms spread over spheres, against atoms put there one by one.

use std::f64::consts::{PI, TAU};
use std::fmt::Write as _;
use std::sync::Arc;

use hrpd_engine::*;
use hrpd_io::Pattern;

const X_RAYS: Radiation = Radiation::XRay { polarization: 0.5 };
const OBLIQUE: [f64; 6] = [9.0, 10.0, 11.0, 80.0, 95.0, 105.0];
const CUBE: [f64; 6] = [14.0, 14.0, 14.0, 90.0, 90.0, 90.0];

fn phase(cell: [f64; 6], group: &str, atoms: &[(String, &str, [f64; 3], f64)]) -> Phase {
    let [a, b, c, alpha, beta, gamma] = cell;
    let mut text = format!(
        "data_g\n_cell_length_a {a}\n_cell_length_b {b}\n_cell_length_c {c}\n\
         _cell_angle_alpha {alpha}\n_cell_angle_beta {beta}\n_cell_angle_gamma {gamma}\n\
         _symmetry_space_group_name_H-M '{group}'\nloop_\n_atom_site_label\n\
         _atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n\
         _atom_site_occupancy\n_atom_site_U_iso_or_equiv\n"
    );
    for (label, element, [x, y, z], occupancy) in atoms {
        writeln!(text, "{label} {element} {x} {y} {z} {occupancy} 0.01").unwrap();
    }
    Phase::from_cif_text("g", text.into()).unwrap()
}

fn setup(phase: Phase, radiation: Radiation, highest: f64) -> Setup {
    let two_theta: Vec<f64> = (0..1000).map(|i| 4.0 + highest * f64::from(i)).collect();
    Setup {
        data: Arc::new(Pattern {
            intensity: vec![100.0; two_theta.len()],
            sigma: None,
            two_theta,
        }),
        sampling: Sampling::Point,
        weighting: Some(Weighting::Sqrt),
        lines: vec![Line::sharp(1.3)],
        radiation,
        axial: None,
        radius_mm: None,
        shape: None,
        phases: vec![phase],
        background_terms: 1,
        background_parts: Vec::new(),
        background_filter: None,
        max_iterations: 30,
        terms: Vec::new(),
    }
}

fn params(setup: &Setup, set: &[(&str, f64)]) -> Params {
    let mut params = initial_parameters(setup).unwrap();
    params.get_mut("pattern/W").unwrap().value = 0.01;
    params.get_mut("g/scale").unwrap().value = 1.0;
    for (name, value) in set {
        params.get_mut(*name).unwrap().value = *value;
    }
    params
}

fn agree(shell: &[f64], atoms: &[f64], within: f64) {
    let largest = atoms.iter().copied().fold(0.0, f64::max);
    for (i, (shell, atoms)) in shell.iter().zip(atoms).enumerate() {
        assert!(
            (shell - atoms).abs() < within * largest,
            "point {i}: {shell} and {atoms}"
        );
    }
}

/// Nodes and weights of the midpoints over z are not exact, those of Gauss are.
fn gauss(n: usize) -> Vec<(f64, f64)> {
    (0..n)
        .map(|i| {
            let mut x = (PI * (i as f64 + 0.75) / (n as f64 + 0.5)).cos();
            let mut slope = 0.0;
            for _ in 0..50 {
                let (mut p, mut before) = (x, 1.0);
                for k in 2..=n {
                    let k = k as f64;
                    (p, before) = (((2.0 * k - 1.0) * x * p - (k - 1.0) * before) / k, p);
                }
                slope = n as f64 * (x * p - before) / (x * x - 1.0);
                x -= p / slope;
            }
            (x, 2.0 / ((1.0 - x * x) * slope * slope))
        })
        .collect()
}

#[test]
fn a_shell_scatters_as_the_atoms_on_it() {
    let radius = 2.6;
    let centre = [0.2, 0.3, 0.45];
    let [one, more, third] = [0.25, -0.2, 0.15];
    // Harmonics with the mean square 1, z along c and x towards a.
    let density = |[x, y, z]: [f64; 3]| {
        1.0 + 3.0_f64.sqrt() * (one * z + more * x + third * y)
            + 0.1 * 7.0_f64.sqrt() * (5.0 * z * z * z - 3.0 * z) / 2.0
            + 0.2 * 15.0_f64.sqrt() * x * z
    };
    let [a, b, c, alpha, beta, gamma] = OBLIQUE;
    let [alpha, beta, gamma] = [alpha, beta, gamma].map(f64::to_radians);
    // Columns of the matrix from fractions to Å, with c along z and a in the plane of z and x.
    let a = [a * beta.sin(), 0.0, a * beta.cos()];
    let by = (gamma.cos() - alpha.cos() * beta.cos()) / beta.sin();
    let bz = alpha.cos();
    let b = [b * by, b * (1.0 - by * by - bz * bz).sqrt(), b * bz];
    let other = ("S1".to_owned(), "S", [0.7, 0.8, 0.1], 1.0);
    let mut atoms = vec![other.clone()];
    for (i, (z, weight)) in gauss(16).into_iter().enumerate() {
        for j in 0..32 {
            let (sin, cos) = (TAU * f64::from(j) / 32.0).sin_cos();
            let across = (1.0 - z * z).sqrt();
            let n = [across * cos, across * sin, z];
            let y = radius * n[1] / b[1];
            let x = (radius * n[0] - y * b[0]) / a[0];
            let z = (radius * n[2] - x * a[2] - y * b[2]) / c;
            atoms.push((
                format!("C{i}_{j}"),
                "C",
                [centre[0] + x, centre[1] + y, centre[2] + z],
                12.0 * density(n) * weight / 64.0,
            ));
        }
    }
    for radiation in [X_RAYS, Radiation::Neutron] {
        let single = setup(phase(OBLIQUE, "P 1", &atoms), radiation, 0.05);
        let single = calculate(&single, &params(&single, &[])).unwrap();
        let shell = ("C1".to_owned(), "C", centre, 12.0);
        let mut shell = phase(OBLIQUE, "P 1", &[other.clone(), shell]);
        shell.shells = [("C1".to_owned(), Shell { radius, order: 3 })].into();
        let shell = setup(shell, radiation, 0.05);
        let set = [
            ("g/C1/shell_1_0", one),
            ("g/C1/shell_1_1+", more),
            ("g/C1/shell_1_1-", third),
            ("g/C1/shell_2_1+", 0.2),
            ("g/C1/shell_3_0", 0.1),
        ];
        let shell = calculate(&shell, &params(&shell, &set)).unwrap();
        agree(&shell.calculated, &single.calculated, 1.0e-6);
    }
}

/// The mean of a cubic harmonic over the corners of an octahedron is its value along an axis.
#[test]
fn the_symmetry_of_the_site_picks_the_harmonics() {
    let radius = 1.2;
    let corner = |label: &str, xyz| (label.to_owned(), "C", xyz, 1.0);
    let atoms = setup(
        phase(
            CUBE,
            "F m -3 m",
            &[corner("C1", [radius / CUBE[0], 0.0, 0.0])],
        ),
        X_RAYS,
        0.015,
    );
    let mut centre = corner("C1", [0.0; 3]);
    centre.3 = 6.0;
    let mut shell = phase(CUBE, "F m -3 m", &[centre]);
    shell.shells = [("C1".to_owned(), Shell { radius, order: 7 })].into();
    let shell = setup(shell, X_RAYS, 0.015);
    let set = [
        ("g/C1/shell_4_0", 21.0_f64.sqrt() / 2.0),
        ("g/C1/shell_6_0", 26.0_f64.sqrt() / 4.0),
    ];
    let start = params(&shell, &set);
    let own = start.keys().filter(|name| name.contains("/shell_"));
    assert_eq!(
        own.collect::<Vec<_>>(),
        ["g/C1/shell_4_0", "g/C1/shell_6_0"]
    );
    let atoms = calculate(&atoms, &params(&atoms, &[])).unwrap();
    let shell = calculate(&shell, &start).unwrap();
    agree(&shell.calculated, &atoms.calculated, 2.0e-4);
}

fn sphere(radius: f64, order: usize) -> Setup {
    let atom = |label: &str, element, xyz, n| (label.to_owned(), element, xyz, n);
    let mut own = phase(
        CUBE,
        "F m -3 m",
        &[
            atom("C1", "C", [0.0; 3], 60.0),
            atom("K1", "K", [0.25; 3], 1.0),
        ],
    );
    own.shells = [("C1".to_owned(), Shell { radius, order })].into();
    setup(own, X_RAYS, 0.08)
}

#[test]
fn the_radius_and_the_harmonics_are_found_again() {
    let mut setup = sphere(3.4, 6);
    let set = [
        ("g/scale", 1.0e-3),
        ("g/C1/radius", 3.55),
        ("g/C1/shell_6_0", 0.3),
        ("pattern/background/0", 50.0),
    ];
    let truth = params(&setup, &set);
    Arc::make_mut(&mut setup.data).intensity = calculate(&setup, &truth).unwrap().calculated;
    let mut start = params(&setup, &set[..1]);
    for name in ["g/scale", "g/C1/radius", "g/C1/shell_4_0", "g/C1/shell_6_0"] {
        start.get_mut(name).unwrap().state = State::Free {
            min: None,
            max: None,
        };
    }
    start.get_mut("pattern/background/0").unwrap().value = 50.0;
    let outcome = rietveld(&setup, &start, &Control::default()).unwrap();
    let found = |name: &str| (outcome.values.iter().find(|own| own.name == name)).unwrap();
    for (name, wanted) in [
        ("g/scale", 1.0e-3),
        ("g/C1/radius", 3.55),
        ("g/C1/shell_4_0", 0.0),
        ("g/C1/shell_6_0", 0.3),
    ] {
        let own = found(name).value;
        assert!((own - wanted).abs() < 1.0e-5, "{name} {own}");
    }
}

#[test]
fn what_is_no_shell_is_refused() {
    let refused = |change: &dyn Fn(&mut Phase)| {
        let mut setup = sphere(3.5, 0);
        change(&mut setup.phases[0]);
        initial_parameters(&setup).unwrap_err().to_string()
    };
    let with = |label: &str, radius: f64, order: usize| {
        let shells = [(label.to_owned(), Shell { radius, order })];
        refused(&|phase| phase.shells = shells.clone().into())
    };
    for (message, wanted) in [
        (with("Q", 3.5, 0), "g/Q"),
        (with("C1", -3.5, 0), "a radius from zero up"),
        (with("C1", f64::NAN, 0), "a radius from zero up"),
        (with("C1", 3.5, 21), "at most 20"),
    ] {
        assert!(message.contains(wanted), "{message}");
    }
}

#[test]
fn a_density_below_zero_is_told() {
    let warned = |c: f64| {
        let setup = sphere(3.5, 6);
        let mut params = params(&setup, &[("g/C1/shell_6_0", c)]);
        params.get_mut("g/scale").unwrap().state = State::Free {
            min: None,
            max: None,
        };
        let warnings = rietveld(&setup, &params, &Control::default())
            .unwrap()
            .warnings;
        warnings
            .iter()
            .any(|own| own.contains("g/C1: the density on the shell"))
    };
    assert!(warned(1.5));
    assert!(!warned(0.1));
}
