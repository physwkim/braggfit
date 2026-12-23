use std::sync::Arc;

use hrpd_engine::{
    Density, EngineError, Line, MapKind, Params, Peak, Phase, Radiation, Sampling, Setup,
    Synthesis, calculate, density, initial_parameters,
};
use hrpd_io::Pattern;

type Atom = (&'static str, [f64; 3], f64);

const ONE: &[&str] = &["x,y,z"];
/// P 21 21 21
const SCREWS: &[&str] = &[
    "x,y,z",
    "-x+1/2,-y,z+1/2",
    "-x,y+1/2,-z+1/2",
    "x+1/2,-y+1/2,-z",
];
const ATOMS: [Atom; 3] = [
    ("Mn1", [0.12, 0.23, 0.31], 9.0),
    ("Si1", [0.41, 0.08, 0.72], 6.0),
    ("O1", [0.70, 0.55, 0.14], 5.0),
];

fn phase(cell: [f64; 6], operations: &[&str], atoms: &[Atom], u: f64) -> Phase {
    let mut text = String::from("data_g\n");
    let names = ["length_a", "length_b", "length_c"];
    let angles = ["angle_alpha", "angle_beta", "angle_gamma"];
    for (name, value) in names.iter().chain(&angles).zip(cell) {
        text += &format!("_cell_{name} {value}\n");
    }
    text += "loop_\n_symmetry_equiv_pos_as_xyz\n";
    for operation in operations {
        text += &format!("'{operation}'\n");
    }
    text += "loop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n\
             _atom_site_fract_y\n_atom_site_fract_z\n_atom_site_occupancy\n\
             _atom_site_U_iso_or_equiv\n";
    for (label, [x, y, z], _) in atoms {
        let kind = label.trim_end_matches('1');
        text += &format!("{label} {kind} {x} {y} {z} 1.0 {u}\n");
    }
    let mut phase = Phase::from_cif_text("g", text.into()).unwrap();
    let lengths = atoms
        .iter()
        .map(|(label, _, b)| ((*label).to_owned(), (*b).into()));
    phase.lengths = lengths.collect();
    phase
}

/// With data that are the calculated pattern.
fn made(phase: Phase, wavelength: f64) -> (Setup, Params) {
    let two_theta: Vec<f64> = (0..7750).map(|i| 5.0 + 0.02 * f64::from(i)).collect();
    let mut setup = Setup {
        data: Arc::new(Pattern {
            intensity: vec![1.0; two_theta.len()],
            sigma: None,
            two_theta,
        }),
        sampling: Sampling::Point,
        weighting: None,
        lines: vec![Line::sharp(wavelength)],
        radiation: Radiation::Neutron,
        axial: None,
        radius_mm: None,
        shape: None,
        phases: vec![phase],
        background_terms: 1,
        background_parts: Vec::new(),
        background_filter: None,
        max_iterations: 10,
        terms: Vec::new(),
    };
    let mut truth = initial_parameters(&setup).unwrap();
    for (name, value) in [
        ("pattern/W", 1.0e-2),
        ("pattern/X", 0.0),
        ("pattern/background/0", 100.0),
        ("g/scale", 1.0),
    ] {
        truth.get_mut(name).unwrap().value = value;
    }
    Arc::make_mut(&mut setup.data).intensity = calculate(&setup, &truth).unwrap().calculated;
    (setup, truth)
}

fn map(setup: &Setup, params: &Params, wanted: Synthesis) -> Result<Density, EngineError> {
    density(setup, params, &[], ["pattern", "g"], &wanted)
}

fn of(kind: MapKind) -> Synthesis {
    Synthesis {
        kind,
        ..Synthesis::default()
    }
}

fn metric([a, b, c, alpha, beta, gamma]: [f64; 6]) -> [[f64; 3]; 3] {
    let cos = |angle: f64| angle.to_radians().cos();
    let (ab, ac, bc) = (a * b * cos(gamma), a * c * cos(beta), b * c * cos(alpha));
    [[a * a, ab, ac], [ab, b * b, bc], [ac, bc, c * c]]
}

fn length(m: [[f64; 3]; 3], v: [f64; 3]) -> f64 {
    let square = (0..9).map(|n| v[n / 3] * m[n / 3][n % 3] * v[n % 3]);
    square.sum::<f64>().sqrt()
}

fn near(peak: &Peak, xyz: [f64; 3], within: f64) {
    let way = |i: usize| (peak.xyz[i] - xyz[i] + 0.5).rem_euclid(1.0) - 0.5;
    assert!((0..3).all(|i| way(i).abs() < within), "{peak:?} {xyz:?}");
}

/// Nuclei that move by a normal distribution are normal distributions in the map, wherever the
/// series is carried so far that nothing is left of the amplitudes.
#[test]
fn the_calculated_density_is_that_of_the_atoms() {
    let cell = [4.0, 5.0, 6.0, 80.0, 95.0, 105.0];
    let u = 0.2;
    let (setup, params) = made(phase(cell, ONE, &ATOMS, u), 1.0);
    let found = map(&setup, &params, of(MapKind::Calculated)).unwrap();
    assert_eq!(found.unit, "fm");
    let m = metric(cell);
    let highest = 9.0 / (std::f64::consts::TAU * u).powf(1.5);
    let [nx, ny, nz] = found.size;
    assert_eq!(found.values.len(), nx * ny * nz);
    for n in (0..found.values.len()).step_by(97) {
        let at = [n % nx, n / nx % ny, n / nx / ny];
        let at: [f64; 3] = std::array::from_fn(|i| at[i] as f64 / found.size[i] as f64);
        let mut expected = 0.0;
        for (_, xyz, b) in ATOMS {
            for cells in 0..125 {
                let step = [cells % 5, cells / 5 % 5, cells / 25].map(|s| f64::from(s) - 2.0);
                let r = length(m, std::array::from_fn(|i| at[i] - xyz[i] + step[i]));
                let width = std::f64::consts::TAU * u;
                expected += b * width.powf(-1.5) * (-r * r / (2.0 * u)).exp();
            }
        }
        let value = f64::from(found.values[n]);
        assert!(
            (value - expected).abs() < 1.0e-3 * highest,
            "{at:?} {value} {expected}"
        );
    }
    let volume = {
        let [a, b, c] = m;
        let minor = |i: usize, j: usize| b[i] * c[j] - b[j] * c[i];
        (a[0] * minor(1, 2) - a[1] * minor(0, 2) + a[2] * minor(0, 1)).sqrt()
    };
    assert!((found.mean - 20.0 / volume).abs() < 1.0e-9);
    let count = found.values.len() as f64;
    let squares = found
        .values
        .iter()
        .map(|v| (f64::from(*v) - found.mean).powi(2));
    let rms = (squares.sum::<f64>() / count).sqrt();
    assert!(
        (found.rms / rms - 1.0).abs() < 1.0e-4,
        "{} {rms}",
        found.rms
    );
}

#[test]
fn a_peak_is_at_each_atom_and_counts_once_for_all_equivalents() {
    let cell = [6.1, 7.3, 8.9, 90.0, 90.0, 90.0];
    let (setup, params) = made(phase(cell, SCREWS, &ATOMS, 0.03), 1.0);
    for kind in [MapKind::Calculated, MapKind::Observed, MapKind::Double] {
        let wanted = Synthesis {
            peaks: 3,
            ..of(kind)
        };
        let found = map(&setup, &params, wanted).unwrap();
        assert_eq!(found.peaks.len(), 3);
        for (peak, (label, xyz, _)) in found.peaks.iter().zip(ATOMS) {
            near(peak, xyz, 0.005);
            let (nearest, distance) = peak.nearest.as_ref().unwrap();
            assert!(nearest == label && *distance < 0.03, "{peak:?}");
        }
    }
    let nothing = map(&setup, &params, of(MapKind::Difference)).unwrap();
    assert_eq!(nothing.mean, 0.0);
    assert!(nothing.values.iter().all(|v| v.abs() < 1.0e-6));
}

#[test]
fn the_difference_shows_an_atom_the_model_lacks_and_one_it_has_too_much() {
    let cell = [6.1, 7.3, 8.9, 90.0, 90.0, 90.0];
    let (full, _) = made(phase(cell, SCREWS, &ATOMS, 0.01), 1.54);
    let (mut without, params) = made(phase(cell, SCREWS, &ATOMS[..2], 0.01), 1.54);
    let less = std::mem::replace(&mut without.data, full.data.clone());
    let found = map(&without, &params, of(MapKind::Difference)).unwrap();
    let first = &found.peaks[0];
    assert!(
        first.height > 0.0 && first.sigmas > 5.0,
        "{:?}",
        found.peaks
    );
    let distance = SCREWS.iter().enumerate().map(|(n, _)| {
        let [x, y, z] = ATOMS[2].1;
        let image = [
            [x, y, z],
            [0.5 - x, -y, z + 0.5],
            [-x, y + 0.5, 0.5 - z],
            [x + 0.5, 0.5 - y, -z],
        ][n];
        let way = |i: usize| (first.xyz[i] - image[i] + 0.5).rem_euclid(1.0) - 0.5;
        length(metric(cell), std::array::from_fn(way))
    });
    let distance = distance.fold(f64::INFINITY, f64::min);
    assert!(distance < 0.1, "{distance} {:?}", found.peaks);

    let (mut full, params) = made(phase(cell, SCREWS, &ATOMS, 0.01), 1.54);
    full.data = less;
    let found = map(&full, &params, of(MapKind::Difference)).unwrap();
    let first = &found.peaks[0];
    let (label, distance) = first.nearest.as_ref().unwrap();
    assert!(
        first.height < 0.0 && label == "O1" && *distance < 0.1,
        "{first:?}"
    );
}

#[test]
fn a_map_says_what_it_cannot_be_made_of() {
    let cell = [6.1, 7.3, 8.9, 90.0, 90.0, 90.0];
    let (mut setup, params) = made(phase(cell, SCREWS, &ATOMS, 0.01), 1.54);
    let refused = |wanted: Synthesis| map(&setup, &params, wanted).unwrap_err().to_string();
    let coarse = Synthesis {
        step: Some(1.0),
        ..Synthesis::default()
    };
    assert!(refused(coarse).contains("a quarter of the smallest d"));
    let fine = Synthesis {
        step: Some(0.001),
        ..Synthesis::default()
    };
    assert!(refused(fine).contains("points"));
    let none = Synthesis {
        d_min: Some(50.0),
        ..Synthesis::default()
    };
    assert!(refused(none).contains("no reflection"));
    let wanted = Synthesis {
        d_min: Some(1.5),
        ..Synthesis::default()
    };
    assert!(map(&setup, &params, wanted).unwrap().d[0] >= 1.5);
    assert_eq!(map(&setup, &params, wanted).unwrap().unmeasured, 0);
    let mut late = setup.clone();
    let data = Arc::make_mut(&mut late.data);
    // (0 1 1), at 15.7°, is the only one there.
    let first = data.two_theta.iter().position(|x| *x > 17.0).unwrap();
    data.two_theta.drain(..first);
    data.intensity.drain(..first);
    assert_eq!(map(&late, &params, wanted).unwrap().unmeasured, 1);
    let named = density(&setup, &params, &[], ["pattern", "h"], &wanted);
    assert!(
        named
            .unwrap_err()
            .to_string()
            .contains("no phase is named h")
    );
    setup.phases[0].lebail = true;
    let fitted = initial_parameters(&setup).unwrap();
    assert!(map(&setup, &fitted, wanted).is_err());
}
