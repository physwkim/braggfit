use std::sync::Arc;

use braggfit::engine::{
    Amount, Amplitude, Coefficients, Density, EngineError, Extracted, FourierMoment, Line, Listed,
    Listing, Magnetic, MagneticAtom, MagneticFormFactor, MapKind, Moments, Params, Peak, Phase,
    Plane, RadialTerm, Radiation, Reflection, Sampling, Setup, Synthesis, Weighting, calculate,
    density, given_density, initial_parameters, observed_intensities, read_density,
};
use braggfit::io::Pattern;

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
    if atoms.is_empty() {
        return Phase::from_cif_text("g", text.into()).unwrap();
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
        background_least: None,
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

/// The density of [`ATOMS`] with the mean square displacement `u`, at a point of the first cell.
fn normal(m: [[f64; 3]; 3], u: f64, at: [f64; 3]) -> f64 {
    let mut sum = 0.0;
    for (_, xyz, b) in ATOMS {
        for cells in 0..125 {
            let step = [cells % 5, cells / 5 % 5, cells / 25].map(|s| f64::from(s) - 2.0);
            let r = length(m, std::array::from_fn(|i| at[i] - xyz[i] + step[i]));
            let width = std::f64::consts::TAU * u;
            sum += b * width.powf(-1.5) * (-r * r / (2.0 * u)).exp();
        }
    }
    sum
}

/// Of the four atoms that the screws make of each, summed by hand; the data are the calculated
/// pattern, so that the observed amplitudes are the calculated ones.
#[test]
fn the_amplitudes_are_those_of_the_whole_cell() {
    let atoms = [
        ("Mn1", [0.12, 0.23, 0.31], -3.7),
        ("Si1", [0.41, 0.08, 0.72], 4.1),
        ("O1", [0.70, 0.55, 0.14], 5.8),
    ];
    let (cell, u) = ([5.0, 6.0, 7.0, 90.0, 90.0, 90.0], 0.01);
    let (mut setup, params) = made(phase(cell, SCREWS, &atoms, u), 1.2);
    assert!(
        map(&setup, &params, of(MapKind::Observed))
            .unwrap()
            .amplitudes()
            .all(|own| own.esd.is_none())
    );
    let data = Arc::make_mut(&mut setup.data);
    data.sigma = Some(data.intensity.iter().map(|y| y.sqrt()).collect());
    let found = map(&setup, &params, of(MapKind::Observed)).unwrap();
    let [up, down] = found.scattering;
    assert!((up - 4.0 * 9.9).abs() < 1.0e-9 && (down + 4.0 * 3.7).abs() < 1.0e-9);
    let mut seen = std::collections::HashSet::new();
    for own in found.amplitudes() {
        assert!(seen.insert(own.hkl) && !seen.contains(&own.hkl.map(|h| -h)));
        let [h, k, l] = own.hkl.map(f64::from);
        let inverse = (h / 5.0).powi(2) + (k / 6.0).powi(2) + (l / 7.0).powi(2);
        let motion = (-2.0 * std::f64::consts::PI.powi(2) * u * inverse).exp();
        let mut sum = [0.0; 2];
        for (_, [x, y, z], b) in atoms {
            for [x, y, z] in [
                [x, y, z],
                [0.5 - x, -y, z + 0.5],
                [-x, y + 0.5, 0.5 - z],
                [x + 0.5, 0.5 - y, -z],
            ] {
                let angle = std::f64::consts::TAU * (h * x + k * y + l * z);
                sum[0] += b * motion * angle.cos();
                sum[1] += b * motion * angle.sin();
            }
        }
        let away = (0..2).map(|i| (own.factor[i] - sum[i]).abs());
        assert!(away.fold(0.0, f64::max) < 2.0e-2, "{own:?} {sum:?}");
        assert!(own.esd.unwrap() > 0.0, "{own:?}");
    }
    assert!(seen.contains(&[1, 1, 1]) || seen.contains(&[-1, -1, -1]));
    // Two of the four kinds of h k l are equivalent to h k l only by the screws.
    let has = |hkl: [i32; 3]| seen.contains(&hkl) || seen.contains(&hkl.map(|h| -h));
    assert!(has([1, 1, 1]) && has([-1, 1, 1]) && has([1, -1, 1]) && has([1, 1, -1]));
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
        let expected = normal(m, u, at);
        let value = f64::from(found.values[n]);
        assert!(
            (value - expected).abs() < 1.0e-3 * highest,
            "{at:?} {value} {expected}"
        );
    }
    assert!((found.mean - 20.0 / volume(m)).abs() < 1.0e-9);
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
fn a_section_is_the_density_in_its_plane() {
    let cell = [4.0, 5.0, 6.0, 80.0, 95.0, 105.0];
    let u = 0.2;
    let (setup, params) = made(phase(cell, ONE, &ATOMS, u), 1.0);
    let found = map(&setup, &params, of(MapKind::Calculated)).unwrap();
    let m = metric(cell);
    let highest = 9.0 / (std::f64::consts::TAU * u).powf(1.5);
    let inside = |xyz: [f64; 3]| xyz.map(|x| x.rem_euclid(1.0));
    let mut seen = 0;
    for hkl in [
        [1, 0, 0],
        [0, 0, -2],
        [1, 1, 0],
        [1, -2, 3],
        [2, 4, 0],
        [0, 3, 2],
    ] {
        // Through the first atom.
        let height: f64 = (0..3).map(|i| f64::from(hkl[i]) * ATOMS[0].1[i]).sum();
        let own = found.section(Plane { hkl, height }, 0.3).unwrap();
        let [wide, high] = own.size;
        assert_eq!(own.values.len(), wide * high);
        for n in (0..own.values.len()).step_by(83) {
            let at = [n % wide, n / wide];
            let at: [f64; 2] = std::array::from_fn(|i| own.corner[i] + at[i] as f64 * own.step[i]);
            assert_eq!(own.near(at), own.values[n]);
            let xyz = own.fractional(at);
            let on: f64 = (0..3).map(|i| f64::from(hkl[i]) * xyz[i]).sum();
            assert!((on - height).abs() < 1.0e-9, "{hkl:?} {on} {height}");
            let (value, expected) = (f64::from(own.values[n]), normal(m, u, inside(xyz)));
            assert!(
                (value - expected).abs() < 1.0e-3 * highest,
                "{hkl:?} {xyz:?} {value} {expected}"
            );
        }
        // The picture is to scale and seen against hkl.
        let [a, b] = own.drawn;
        let axes = own.axes.map(|v| v.map(f64::from));
        assert!((length(m, axes[0]) - a[0]).abs() < 1.0e-9 && a[1] == 0.0);
        assert!((length(m, axes[1]) - b[0].hypot(b[1])).abs() < 1.0e-9);
        let [u1, v1] = own.axes;
        let normal_of =
            |i: usize| u1[(i + 1) % 3] * v1[(i + 2) % 3] - u1[(i + 2) % 3] * v1[(i + 1) % 3];
        let turned: i32 = (0..3).map(|i| normal_of(i) * hkl[i]).sum();
        assert!(turned > 0, "{hkl:?} {:?}", own.axes);
        // A cell of the plane holds one lattice point.
        let common = [2, 3, 4, 5].into_iter().rev();
        let common = { common }.find(|n| hkl.iter().all(|h| h % n == 0));
        let whole = std::array::from_fn(|i| normal_of(i) * common.unwrap_or(1));
        assert_eq!(whole, hkl);

        let marks: Vec<_> = own.atoms.iter().filter(|a| a.label == "Mn1").collect();
        assert!(!marks.is_empty(), "{hkl:?}");
        for mark in marks.iter().filter(|mark| mark.above.abs() < 1.0e-9) {
            let xyz = own.fractional(mark.at);
            let way = (0..3).map(|i| xyz[i] - ATOMS[0].1[i]);
            assert!({ way }.all(|way| (way - way.round()).abs() < 1.0e-9));
            seen += 1;
        }
        for mark in &own.atoms {
            assert!(mark.above.abs() <= 0.3);
        }

        let level = 0.5 * highest;
        let lines = own.contours(level);
        assert!(!lines.is_empty());
        for at in lines.iter().flatten() {
            let value = normal(m, u, inside(own.fractional(*at)));
            assert!(
                (value / level - 1.0).abs() < 0.02,
                "{hkl:?} {at:?} {value} {level}"
            );
        }
    }
    assert!(seen >= 6);
    let refused = found.section(
        Plane {
            hkl: [0; 3],
            height: 0.5,
        },
        0.3,
    );
    assert!(refused.unwrap_err().to_string().contains("not all 0"));
}

fn volume([a, b, c]: [[f64; 3]; 3]) -> f64 {
    let minor = |i: usize, j: usize| b[i] * c[j] - b[j] * c[i];
    (a[0] * minor(1, 2) - a[1] * minor(0, 2) + a[2] * minor(0, 1)).sqrt()
}

/// ∫ρ(x) ρ(x + u) dx of the same atoms: for each pair a normal distribution of twice the variance
/// about its vector, of which F(000)² / V is left out.
#[test]
fn a_patterson_map_is_the_density_with_itself() {
    let cell = [4.0, 5.0, 6.0, 80.0, 95.0, 105.0];
    let u = 0.1;
    let (setup, params) = made(phase(cell, ONE, &ATOMS, u), 1.0);
    let m = metric(cell);
    let width = 2.0 * std::f64::consts::TAU * u;
    let highest = (81.0 + 36.0 + 25.0) / width.powf(1.5);
    for kind in [MapKind::PattersonCalculated, MapKind::Patterson] {
        let found = map(&setup, &params, of(kind)).unwrap();
        assert_eq!((found.unit, found.mean), ("fm²", 0.0));
        let [nx, ny, _] = found.size;
        for n in (0..found.values.len()).step_by(997) {
            let at = [n % nx, n / nx % ny, n / nx / ny];
            let at: [f64; 3] = std::array::from_fn(|i| at[i] as f64 / found.size[i] as f64);
            let mut expected = -400.0 / volume(m);
            for pair in 0..9 {
                let [(_, from, a), (_, to, b)] = [ATOMS[pair / 3], ATOMS[pair % 3]];
                for cells in 0..343 {
                    let step = [cells % 7, cells / 7 % 7, cells / 49].map(|s| f64::from(s) - 3.0);
                    let way = std::array::from_fn(|i| at[i] - to[i] + from[i] + step[i]);
                    let r = length(m, way);
                    expected += a * b * width.powf(-1.5) * (-r * r / (4.0 * u)).exp();
                }
            }
            let value = f64::from(found.values[n]);
            assert!(
                (value - expected).abs() < 1.0e-3 * highest,
                "{at:?} {value} {expected}"
            );
        }
    }
}

#[test]
fn a_peak_of_a_patterson_map_is_a_vector_between_atoms() {
    let cell = [6.1, 7.3, 8.9, 90.0, 90.0, 90.0];
    let (setup, params) = made(phase(cell, SCREWS, &ATOMS, 0.01), 1.0);
    let wanted = Synthesis {
        peaks: 8,
        ..of(MapKind::Patterson)
    };
    let found = map(&setup, &params, wanted).unwrap();
    let origin = &found.peaks[0];
    assert_eq!(origin.nearest.as_ref().unwrap().0, "origin");
    assert!(origin.length.unwrap() < 1.0e-6);
    let Some(harker) = (found.peaks.iter()).find(|peak| {
        let (pair, distance) = peak.nearest.as_ref().unwrap();
        pair == "Mn1–Mn1" && *distance < 0.05
    }) else {
        panic!("{:?}", found.peaks);
    };
    let [x, y, z] = ATOMS[0].1;
    let lengths = [
        [0.5 - 2.0 * x, -2.0 * y, 0.5],
        [-2.0 * x, 0.5, 0.5 - 2.0 * z],
        [0.5, 0.5 - 2.0 * y, -2.0 * z],
    ];
    let lengths = lengths.map(|way| length(metric(cell), way.map(|x| x - x.round())));
    let own = harker.length.unwrap();
    assert!(
        lengths.iter().any(|each| (each - own).abs() < 0.05),
        "{harker:?} {lengths:?}"
    );
}

/// They are F² up to the scale of the phase, which a Patterson map does without and which the atoms
/// give to the others.
#[test]
fn intensities_of_a_le_bail_fit_give_maps() {
    let cell = [6.1, 7.3, 8.9, 90.0, 90.0, 90.0];
    let (mut setup, params) = made(phase(cell, SCREWS, &ATOMS, 0.01), 1.54);
    let list = observed_intensities(&setup, &params, &[]).unwrap();
    let extracted = list[0].reflections.iter().map(|r| {
        let factor = 0.5 * r.multiplicity as f64;
        Extracted {
            phase: r.phase.clone(),
            hkl: r.hkl,
            multiplicity: r.multiplicity,
            cause: braggfit::engine::Cause::Nuclear,
            position: r.position,
            width: 0.1,
            voigt: None,
            area: 3.0 * factor * r.squared.unwrap(),
            esd: None,
            held: false,
            factor,
            covariances: Vec::new(),
        }
    });
    let extracted = [extracted.collect::<Vec<_>>()];
    let modelled = map(&setup, &params, of(MapKind::PattersonCalculated)).unwrap();
    let (fitted, fitted_params) = (setup.clone(), params);
    setup.phases[0].lebail = true;
    let params = initial_parameters(&setup).unwrap();
    let ask = |kind| density(&setup, &params, &extracted, ["pattern", "g"], &of(kind));
    let found = ask(MapKind::Patterson).unwrap();
    assert_eq!(found.unit, "arb.");
    assert_eq!((found.size, found.d), (modelled.size, modelled.d));
    for (a, b) in found.values.iter().zip(&modelled.values) {
        assert!((a - 3.0 * b).abs() < 1.0e-5 * modelled.values[0], "{a} {b}");
    }
    for kind in [MapKind::Observed, MapKind::Calculated] {
        let found = ask(kind).unwrap();
        assert_eq!(found.unit, "fm");
        let modelled = map(&fitted, &fitted_params, of(kind)).unwrap();
        for (a, b) in found.values.iter().zip(&modelled.values) {
            assert!(
                (a - b).abs() < 1.0e-5 * modelled.peaks[0].height as f32,
                "{a} {b}"
            );
        }
    }
    // An atom that the structure lacks is where the data have it.
    let mut ask = |atoms: &[Atom]| {
        setup.phases = vec![phase(cell, SCREWS, atoms, 0.01)];
        setup.phases[0].lebail = true;
        let params = initial_parameters(&setup).unwrap();
        let wanted = of(MapKind::Difference);
        density(&setup, &params, &extracted, ["pattern", "g"], &wanted)
    };
    let found = ask(&ATOMS[..2]).unwrap();
    let highest = found.peaks.iter().find(|peak| peak.sigmas > 0.0).unwrap();
    let [x, y, z] = ATOMS[2].1;
    let images = [
        [x, y, z],
        [0.5 - x, -y, z + 0.5],
        [-x, y + 0.5, 0.5 - z],
        [x + 0.5, 0.5 - y, -z],
    ];
    let ways = images.map(|image| {
        let way: [f64; 3] = std::array::from_fn(|i| highest.xyz[i] - image[i]);
        length(metric(cell), way.map(|x| x - x.round()))
    });
    assert!(ways.iter().any(|way| *way < 0.1), "{:?}", found.peaks);
    let refused = ask(&[]);
    let refused = refused.unwrap_err().to_string();
    assert!(refused.contains("only a Patterson map"), "{refused}");
}

/// A satellite at (0 0 1/2), or a magnetic reflection at the place of a nuclear one, tells
/// nothing of the nuclei.
#[test]
fn extracted_magnetic_intensities_are_not_in_the_map() {
    let cell = [6.1, 7.3, 8.9, 90.0, 90.0, 90.0];
    for wave in [[0.0; 3], [0.0, 0.0, 0.5]] {
        let mut magnetic = phase(cell, ONE, &ATOMS, 0.01);
        magnetic.magnetic = Some(Magnetic {
            nuclear: true,
            waves: vec![wave],
            operations: Vec::new(),
            moments: Moments::Atoms(vec![MagneticAtom {
                name: "m".into(),
                site: "Mn1".into(),
                image: "x,y,z".into(),
                form_factor: MagneticFormFactor::from(vec![RadialTerm {
                    weight: 1.0,
                    order: 0,
                    gaussians: [[1.0, 11.0], [0.0; 2], [0.0; 2]],
                    constant: 0.0,
                }]),
                multipoles: Vec::new(),
                moments: vec![FourierMoment {
                    real: [1.0, 2.0, 3.0],
                    imaginary: [0.0; 3],
                }],
                form: braggfit::engine::MomentForm::Components,
            }]),
        });
        let (mut setup, params) = made(magnetic, 1.54);
        let list = observed_intensities(&setup, &params, &[]).unwrap();
        let extracted = |with: bool| {
            let own = list[0].reflections.iter().filter(|r| with || !r.magnetic);
            let own = own.map(|r| Extracted {
                phase: r.phase.clone(),
                hkl: r.hkl,
                multiplicity: r.multiplicity,
                cause: braggfit::engine::Cause::Nuclear,
                position: r.position,
                width: 0.1,
                voigt: None,
                area: match r.magnetic {
                    true => 500.0,
                    false => r.multiplicity as f64 * r.squared.unwrap(),
                },
                esd: None,
                held: false,
                factor: r.multiplicity as f64,
                covariances: Vec::new(),
            });
            [own.collect::<Vec<_>>()]
        };
        let (all, nuclear) = (extracted(true), extracted(false));
        assert!(all[0].len() > nuclear[0].len());
        setup.phases[0].lebail = true;
        let params = initial_parameters(&setup).unwrap();
        for kind in [MapKind::Patterson, MapKind::Observed] {
            let ask = |list: &[Vec<Extracted>]| {
                density(&setup, &params, list, ["pattern", "g"], &of(kind)).unwrap()
            };
            assert_eq!(ask(&all).values, ask(&nuclear).values, "{wave:?} {kind:?}");
        }
    }
}

#[test]
fn a_list_of_strengths_in_the_place_of_the_atoms_gives_a_patterson_map() {
    let cell = [6.1, 7.3, 8.9, 90.0, 90.0, 90.0];
    let (mut setup, params) = made(phase(cell, SCREWS, &ATOMS, 0.01), 1.54);
    let list = observed_intensities(&setup, &params, &[]).unwrap();
    let modelled = map(&setup, &params, of(MapKind::PattersonCalculated)).unwrap();
    let reflections = list[0].reflections.iter().map(|r| Listed {
        hkl: r.hkl.map(|h| h as i32),
        multiplicity: r.multiplicity as u32,
        value: r.multiplicity as f64 * r.squared.unwrap(),
    });
    setup.phases[0].intensities = Some(Listing {
        amount: Amount::Strength,
        reflections: reflections.collect(),
    });
    let mut own = initial_parameters(&setup).unwrap();
    for (name, param) in &mut own {
        param.value = params[name].value;
    }
    for kind in [MapKind::Patterson, MapKind::PattersonCalculated] {
        let found = map(&setup, &own, of(kind)).unwrap();
        assert_eq!((found.unit, found.size), ("arb.", modelled.size));
        for (a, b) in found.values.iter().zip(&modelled.values) {
            assert!((a - b).abs() < 1.0e-4 * modelled.values[0], "{a} {b}");
        }
    }
    let refused = map(&setup, &own, of(MapKind::Observed)).unwrap_err();
    assert!(refused.to_string().contains("ask for a Patterson map"));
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
fn weak_reflections_and_those_of_a_large_d_stay_out() {
    let cell = [6.1, 7.3, 8.9, 90.0, 90.0, 90.0];
    let (mut setup, params) = made(phase(cell, SCREWS, &ATOMS, 0.01), 1.54);
    let strong = Synthesis {
        sigmas: Some(500.0),
        ..of(MapKind::Observed)
    };
    setup.weighting = Some(Weighting::Unit);
    let refused = map(&setup, &params, strong).unwrap_err().to_string();
    assert!(refused.contains("uncertainties"), "{refused}");
    setup.weighting = Some(Weighting::Sqrt);
    let all = map(&setup, &params, of(MapKind::Observed)).unwrap();
    let found = map(&setup, &params, strong).unwrap();
    let list = &observed_intensities(&setup, &params, &[]).unwrap()[0].reflections;
    let is_strong = |r: &&Reflection| {
        let (squared, esd) = (r.squared_observed().unwrap(), r.squared_esd().unwrap());
        squared.sqrt() >= 500.0 * ((squared + esd).sqrt() - squared.sqrt())
    };
    let known = list
        .iter()
        .filter(|r| r.measured >= 0.5 && r.squared != Some(0.0));
    let known: Vec<_> = known.filter(is_strong).collect();
    assert_eq!(found.reflections, known.len());
    assert!(found.weak > 0);
    assert_eq!(found.weak + found.reflections, all.reflections);

    let near = Synthesis {
        d_max: Some(3.0),
        ..of(MapKind::Observed)
    };
    let near = map(&setup, &params, near).unwrap();
    assert!(near.d[1] <= 3.0 && near.d[0] == all.d[0]);
    assert!(
        near.amplitudes()
            .all(|own| all.amplitudes().any(|whole| whole == own))
    );
    for wrong in [Some(-1.0), Some(f64::NAN)] {
        let wrong = Synthesis {
            sigmas: wrong,
            ..Synthesis::default()
        };
        assert!(map(&setup, &params, wrong).is_err());
    }
}

/// The whole sphere of a map with its F(000), and one of each set of equivalent ones, give the
/// map again; those of another origin do not have the symmetry of the group.
#[test]
fn given_coefficients_make_the_map_they_are_of() {
    let cell = [6.1, 7.3, 8.9, 90.0, 90.0, 90.0];
    let (setup, params) = made(phase(cell, SCREWS, &ATOMS, 0.01), 1.54);
    let made = map(&setup, &params, of(MapKind::Calculated)).unwrap();
    let volume: f64 = cell[..3].iter().product();
    let sphere: Vec<_> = made.amplitudes().collect();
    let given = |list: Vec<Amplitude>, wanted: Synthesis| {
        let whole = made.mean * volume;
        let given = Coefficients { list, whole };
        given_density(&setup, &params, "g", &given, &wanted)
    };
    let positive = |own: &Amplitude| own.hkl.iter().all(|h| *h >= 0);
    let unique: Vec<_> = sphere.iter().copied().filter(positive).collect();
    for list in [sphere.clone(), unique.clone()] {
        let own = given(list, Synthesis::default()).unwrap();
        assert_eq!((own.kind, own.size), (MapKind::Given, made.size));
        assert!((own.mean - made.mean).abs() < 1.0e-9);
        let mut values = own.values.iter().zip(&made.values);
        assert!(values.all(|(a, b)| f64::from((a - b).abs()) < 1.0e-5 * made.rms));
        for (a, b) in own.peaks.iter().zip(&made.peaks).take(ATOMS.len()) {
            assert_eq!(a.nearest.as_ref().unwrap().0, b.nearest.as_ref().unwrap().0);
            assert!((a.height - b.height).abs() < 1.0e-4 * b.height.abs());
        }
    }
    let near = Synthesis {
        d_min: Some(1.0),
        d_max: Some(3.0),
        ..Synthesis::default()
    };
    let near = given(unique.clone(), near).unwrap();
    assert!(near.d[0] >= 1.0 && near.d[1] <= 3.0 && near.reflections < unique.len());

    let moved = sphere.iter().map(|own| {
        let angle = -std::f64::consts::TAU * (0.13 * f64::from(own.hkl[0]));
        let ([a, b], (sin, cos)) = (own.factor, angle.sin_cos());
        let factor = [a * cos - b * sin, a * sin + b * cos];
        Amplitude { factor, ..*own }
    });
    let refused = given(moved.collect(), Synthesis::default()).unwrap_err();
    assert!(refused.to_string().contains("origin"), "{refused}");
    let bare = |own: &Amplitude| Amplitude { esd: None, ..*own };
    let strong = Synthesis {
        sigmas: Some(3.0),
        ..Synthesis::default()
    };
    assert!(given(sphere.iter().map(bare).collect(), strong).is_err());
    let below = |own: &Amplitude| Amplitude {
        esd: Some(-1.0),
        ..*own
    };
    let refused = given(sphere.iter().map(below).collect(), Synthesis::default());
    let refused = refused.map(|own| own.reflections).unwrap_err().to_string();
    assert!(refused.contains("uncertainty"), "{refused}");
    assert!(given(Vec::new(), Synthesis::default()).is_err());
    assert!(map(&setup, &params, of(MapKind::Given)).is_err());
}

/// A map with its values alone has the peaks it had, and is refused in another cell or setting.
#[test]
fn a_map_that_is_read_has_its_peaks_again() {
    let cell = [6.1, 7.3, 8.9, 90.0, 90.0, 90.0];
    let (setup, params) = made(phase(cell, SCREWS, &ATOMS, 0.01), 1.54);
    let made = map(&setup, &params, of(MapKind::Calculated)).unwrap();
    let whole = braggfit::io::Volume {
        cell,
        size: made.size,
        values: made.values.clone(),
    };
    let read = |map: &braggfit::io::Volume, wanted: Synthesis| {
        read_density(&setup, &params, "g", map, &wanted).map_err(|error| error.to_string())
    };
    let own = read(&whole, Synthesis::default()).unwrap();
    assert_eq!((own.kind, own.size), (MapKind::Given, made.size));
    assert_eq!(own.values, made.values);
    assert!((own.mean - made.mean).abs() < 1.0e-5 * made.rms);
    assert!((own.rms / made.rms - 1.0).abs() < 1.0e-5);
    for (a, b) in own.peaks.iter().zip(&made.peaks).take(ATOMS.len()) {
        assert_eq!(a.nearest.as_ref().unwrap().0, b.nearest.as_ref().unwrap().0);
        assert!((a.height - b.height).abs() < 1.0e-2 * b.height.abs());
    }
    for own in own.amplitudes() {
        let same = made.amplitudes().find(|other| other.hkl == own.hkl);
        let same = same.map_or([0.0; 2], |same| same.factor);
        let far = (own.factor[0] - same[0]).hypot(own.factor[1] - same[1]);
        assert!(far < 1.0e-4 * made.rms * cell[..3].iter().product::<f64>());
    }

    let mut moved = whole.clone();
    let [nx, ny, nz] = whole.size;
    for (i, value) in moved.values.iter_mut().enumerate() {
        let [x, y, z] = [i % nx, i / nx % ny, i / (nx * ny)];
        *value = whole.values[(z % nz * ny + y) * nx + (x + nx / 7) % nx];
    }
    let mut wider = whole.clone();
    wider.cell[1] *= 1.002;
    let mut flat = whole.clone();
    flat.values.fill(0.3);
    let mut short = whole.clone();
    short.values.pop();
    for (map, told) in [
        (moved, "origin"),
        (wider, "another cell"),
        (flat, "the same everywhere"),
        (short, "size"),
    ] {
        let refused = read(&map, Synthesis::default()).unwrap_err();
        assert!(refused.contains(told), "{refused}");
    }
    let cut = Synthesis {
        d_min: Some(1.0),
        ..Synthesis::default()
    };
    assert!(read(&whole, cut).unwrap_err().contains("no limits of d"));
    let vectors = read(&whole, of(MapKind::Patterson)).unwrap_err();
    assert!(vectors.contains("Patterson"));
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
