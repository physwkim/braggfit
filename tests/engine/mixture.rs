//! Phases whose intensities a fit extracts beside phases that have them from their structure.

use std::path::Path;
use std::sync::Arc;

use braggfit::engine::*;
use braggfit::io::Pattern;

const CELL: f64 = 5.4649;
const TRUTH: [(&str, f64); 7] = [
    ("main/a", CELL),
    ("main/scale", 2.0e-3),
    ("main/Ca1/uiso", 0.006),
    ("main/F1/uiso", 0.011),
    ("other/a", 4.1569),
    ("pattern/W", 6.0e-3),
    ("pattern/background/0", 200.0),
];

fn phase(name: &str, file: &str) -> Phase {
    let folder = Path::new(env!("CARGO_MANIFEST_DIR"));
    Phase::from_cif(name, &folder.join(file)).unwrap()
}

/// Fluorite and a fifth as much LaB6, whose reflections overlap it in part.
fn made(noise: Option<u64>) -> (Setup, Params) {
    let two_theta: Vec<f64> = (0..5000).map(|i| 20.0 + 0.02 * f64::from(i)).collect();
    let mut setup = Setup {
        data: Arc::new(Pattern {
            intensity: vec![1.0; two_theta.len()],
            sigma: None,
            two_theta,
        }),
        sampling: Sampling::Point,
        weighting: Some(Weighting::Sqrt),
        lines: vec![Line::sharp(1.5406)],
        radiation: Radiation::XRay { polarization: 0.5 },
        axial: None,
        radius_mm: None,
        shape: None,
        phases: vec![
            phase("main", "tests/engine/data/fluorite.cif"),
            phase("other", "examples/LaB6.cif"),
        ],
        background_terms: 1,
        background_parts: Vec::new(),
        background_filter: None,
        background_least: None,
        max_iterations: 40,
        terms: Vec::new(),
    };
    let mut params = initial_parameters(&setup).unwrap();
    for (name, value) in TRUTH {
        params.get_mut(name).unwrap().value = value;
    }
    params.get_mut("other/scale").unwrap().value = 1.0e-4;
    let mut y = calculate(&setup, &params).unwrap().calculated;
    let sigma: Vec<f64> = y.iter().map(|y| y.sqrt()).collect();
    if let Some(seed) = noise {
        let mut state = seed;
        let mut uniform = || {
            // SplitMix64.
            state = state.wrapping_add(0x9e37_79b9_7f4a_7c15);
            let mut z = state;
            z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
            ((z ^ (z >> 31)) >> 11) as f64 / (1u64 << 53) as f64
        };
        for (y, sigma) in y.iter_mut().zip(&sigma) {
            *y += sigma * ((0..12).map(|_| uniform()).sum::<f64>() - 6.0);
        }
    }
    let data = Arc::make_mut(&mut setup.data);
    (data.intensity, data.sigma) = (y, Some(sigma));
    (setup, params)
}

/// Off the truth, with all of it refined.
fn start(params: &Params) -> Params {
    let mut start = params.clone();
    for (name, value) in TRUTH {
        let param = start.get_mut(name).unwrap();
        param.value = value * if name.ends_with("/a") { 1.0003 } else { 1.1 };
        param.state = State::Free {
            min: None,
            max: None,
        };
    }
    start
}

fn free(params: &mut Params, name: &str) {
    params.get_mut(name).unwrap().state = State::Free {
        min: None,
        max: None,
    };
}

fn value(outcome: &Outcome, name: &str) -> (f64, f64) {
    let own = outcome.values.iter().find(|own| own.name == name).unwrap();
    (own.value, own.esd.unwrap())
}

#[test]
fn a_mixture_recovers_the_truth() {
    let (mut setup, truth) = made(None);
    setup.phases[1].lebail = true;
    let outcome = rietveld(&setup, &start(&truth), &Control::default()).unwrap();
    assert_eq!(outcome.status, Status::Converged);
    for (name, wanted) in TRUTH {
        let (found, esd) = value(&outcome, name);
        assert!(
            (found - wanted).abs() < 1.0e-2 * esd,
            "{name} {found} {wanted} {esd}"
        );
    }
    let extracted = &outcome.patterns[0].extracted;
    assert!(extracted.len() > 10);
    assert!(extracted.iter().all(|own| own.phase == "other"));
    assert!(outcome.patterns[0].fractions.is_empty());

    // Of what the data have, the main phase's share is that of its structure.
    let shares =
        observed_intensities(&setup, &outcome.params, std::slice::from_ref(extracted)).unwrap();
    assert!(shares[0].reflections.iter().all(|own| own.phase == "main"));
    let within = shares[0]
        .reflections
        .iter()
        .filter(|own| own.position < 119.0);
    for own in within {
        let off = (own.observed.unwrap() - own.calculated).abs();
        assert!(off < 1.0e-3 * own.calculated.max(1.0), "{:?}", own.hkl);
    }
}

#[test]
fn a_mixture_is_as_wrong_as_its_esds_say() {
    let mut squares = [0.0; TRUTH.len()];
    const SEEDS: u64 = 24;
    for seed in 0..SEEDS {
        let (mut setup, truth) = made(Some(seed));
        setup.phases[1].lebail = true;
        let outcome = rietveld(&setup, &start(&truth), &Control::default()).unwrap();
        assert_eq!(outcome.status, Status::Converged, "{seed}");
        for (sum, (name, wanted)) in squares.iter_mut().zip(TRUTH) {
            let (found, esd) = value(&outcome, name);
            *sum += ((found - wanted) / esd).powi(2) / SEEDS as f64;
        }
    }
    // χ² of 24 between its 0.1 and 99.9 percent points.
    assert!(
        squares.iter().all(|s| (0.36..2.14).contains(s)),
        "{squares:?}"
    );
}

/// The esds of two fractions that sum to 1 are the same, and what repeats of the data spread by.
#[test]
fn weight_fractions_spread_as_their_esds_say() {
    let of = |setup: &Setup, params: &Params| {
        let outcome = rietveld(setup, params, &Control::default()).unwrap();
        assert_eq!(outcome.status, Status::Converged);
        outcome.patterns[0].fractions.clone()
    };
    const SEEDS: u64 = 40;
    let (setup, truth) = made(None);
    let mut start = start(&truth);
    free(&mut start, "other/scale");
    let wanted = of(&setup, &start);
    let mut square = 0.0;
    for seed in 0..SEEDS {
        let (setup, _) = made(Some(100 + seed));
        let found = of(&setup, &start);
        let [main, other] = &found[..] else {
            panic!("{found:?}")
        };
        let (esd, same) = (main.esd.unwrap(), other.esd.unwrap());
        assert!((main.value + other.value - 1.0).abs() < 1.0e-12);
        assert!((esd / same - 1.0).abs() < 1.0e-6, "{esd} {same}");
        assert!((esd / wanted[0].esd.unwrap() - 1.0).abs() < 0.1);
        square += ((main.value - wanted[0].value) / esd).powi(2) / SEEDS as f64;
    }
    // χ² of 40 between its 0.1 and 99.9 percent points.
    assert!((0.44..1.84).contains(&square), "{square}");
}

#[test]
fn all_phases_extracted_are_a_le_bail_fit() {
    let (mut setup, truth) = made(Some(7));
    let mut params = truth.clone();
    for name in ["main/a", "other/a", "pattern/W", "pattern/background/0"] {
        free(&mut params, name);
    }
    let wanted = lebail(&setup, &params, &Control::default()).unwrap();
    for phase in &mut setup.phases {
        phase.lebail = true;
    }
    for found in [
        lebail(&setup, &params, &Control::default()).unwrap(),
        rietveld(&setup, &params, &Control::default()).unwrap(),
    ] {
        assert_eq!(found.patterns[0].calculated, wanted.patterns[0].calculated);
        assert_eq!(found.warnings, wanted.warnings);
    }
}

#[test]
fn what_the_intensities_take_up_is_refused_for_the_extracted_phase_alone() {
    let (mut setup, truth) = made(None);
    setup.phases[1].lebail = true;
    let mut refused = Vec::new();
    for name in [
        "other/scale",
        "other/La/uiso",
        "other/B/x",
        "main/scale",
        "main/F1/occ",
    ] {
        let mut params = truth.clone();
        free(&mut params, name);
        if let Err(error) = rietveld(&setup, &params, &Control::default()) {
            assert!(error.to_string().contains(name), "{error}");
            refused.push(name);
        }
    }
    assert_eq!(refused, ["other/scale", "other/La/uiso", "other/B/x"]);

    let alone = calculate(&setup, &truth).unwrap();
    assert!(
        alone
            .warnings
            .iter()
            .any(|text| text.starts_with("other: its intensities"))
    );
    let error = observed_intensities(&setup, &truth, &[]).unwrap_err();
    assert!(error.to_string().contains("other"), "{error}");
}

/// The phase is known by its cell and its satellites only.
#[test]
fn an_extracted_phase_has_satellites_without_atoms() {
    let bare = |name: &str| {
        let text = format!(
            "data_o\n_cell_length_a 4.1\n_cell_length_b 4.1\n_cell_length_c 6.3\n\
             _cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 90\n\
             _symmetry_space_group_name_H-M '{name}'\n"
        );
        Phase::from_cif_text("other", text.into()).unwrap()
    };
    let magnetic = Magnetic {
        nuclear: true,
        waves: vec![[0.0, 0.0, 0.31]],
        operations: Vec::new(),
        moments: Moments::Atoms(Vec::new()),
    };
    let modulated = Modulated {
        operations: Vec::new(),
        wave: [0.0, 0.0, 0.31],
        further_waves: Vec::new(),
        harmonics: Vec::new(),
        satellites: Vec::new(),
        period: Period::Incommensurate { order: 2 },
        atoms: Vec::new(),
    };
    let (mut setup, _) = made(None);
    setup.lines = vec![Line::sharp(1.8)];
    let xray = Radiation::XRay { polarization: 0.5 };
    for (radiation, scale, of_moments) in [
        (Radiation::Neutron, 0.02, true),
        (Radiation::Neutron, 0.02, false),
        (xray, 2.0e-3, true),
    ] {
        setup.radiation = radiation;
        let mut other = bare("P 1");
        other.lebail = true;
        match of_moments {
            true => other.magnetic = Some(magnetic.clone()),
            false => other.modulated = Some(modulated.clone()),
        }
        setup.phases[1] = other;
        let mut params = initial_parameters(&setup).unwrap();
        params.get_mut("main/scale").unwrap().value = scale;
        params.get_mut("pattern/W").unwrap().value = 6.0e-3;
        params.get_mut("pattern/background/0").unwrap().value = 200.0;
        // Peaks where the satellites of (0 0 1) and (1 0 0) are.
        let mut y = calculate(&setup, &params).unwrap().calculated;
        let wave: f64 = 0.31;
        let inverse = [
            (1.0 + wave) / 6.3,
            (1.0 - wave) / 6.3,
            (4.1f64.powi(-2) + (wave / 6.3).powi(2)).sqrt(),
        ];
        let data = Arc::make_mut(&mut setup.data);
        for one in inverse {
            let at = 2.0 * (0.9 * one).asin().to_degrees();
            for (x, y) in data.two_theta.iter().zip(&mut y) {
                *y += 900.0 * (-((x - at) / 0.05).powi(2)).exp();
            }
        }
        data.sigma = Some(y.iter().map(|y| y.sqrt()).collect());
        data.intensity = y;
        let mut names = vec!["main/scale", "main/a"];
        let wave = params.keys().find(|name| name.starts_with("other/k"));
        let wave = wave.cloned();
        names.extend(wave.as_deref());
        for name in names {
            free(&mut params, name);
        }
        let outcome = rietveld(&setup, &params, &Control::default()).unwrap();
        let extracted = &outcome.patterns[0].extracted;
        let strong = extracted.iter().filter(|own| own.area > 20.0);
        let strong: Vec<_> = strong.map(|own| own.hkl).collect();
        assert!(!strong.is_empty(), "{of_moments}");
        assert!(strong.iter().all(|hkl| hkl[2].fract() != 0.0), "{strong:?}");
    }
}

/// The areas of a Le Bail fit of satellites alone.
fn satellites(radiation: Radiation, phase: &Phase, change: impl Fn(&mut Params)) -> Vec<Extracted> {
    let two_theta: Vec<f64> = (0..2500).map(|i| 5.0 + 0.03 * f64::from(i)).collect();
    let (mut setup, _) = made(None);
    setup.data = Arc::new(Pattern {
        intensity: vec![10.0; two_theta.len()],
        two_theta,
        sigma: None,
    });
    setup.radiation = radiation;
    setup.lines = vec![Line::sharp(1.8)];
    setup.max_iterations = 2;
    setup.phases = vec![phase.clone()];
    let mut params = initial_parameters(&setup).unwrap();
    change(&mut params);
    let outcome = rietveld(&setup, &params, &Control::default()).unwrap();
    outcome.patterns[0].extracted.clone()
}

/// Equivalent satellites lie at one place for as long as the refinement keeps the wave on its axis.
#[test]
fn equivalent_satellites_share_an_area_unless_a_refined_wave_parts_them() {
    let bare = |cell: &str, name: &str| {
        let text = format!("data_o\n{cell}_symmetry_space_group_name_H-M '{name}'\n");
        let mut phase = Phase::from_cif_text("o", text.into()).unwrap();
        phase.lebail = true;
        phase
    };
    let cell = |a: f64, c: f64, gamma: f64| {
        format!(
            "_cell_length_a {a}\n_cell_length_b {a}\n_cell_length_c {c}\n\
             _cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma {gamma}\n"
        )
    };
    let wave = |phase: &mut Phase, k: [f64; 3]| {
        phase.magnetic = Some(Magnetic {
            nuclear: false,
            waves: vec![k],
            operations: Vec::new(),
            moments: Moments::Atoms(Vec::new()),
        });
    };
    let places = |areas: &[Extracted]| {
        let places = areas
            .iter()
            .map(|own| (own.position * 1.0e6).round() as i64);
        places.collect::<std::collections::BTreeSet<_>>().len()
    };
    let free = |params: &mut Params, name: &str| {
        params.get_mut(name).unwrap().state = State::Free {
            min: None,
            max: None,
        };
    };

    let mut hexagonal = bare(&cell(5.0, 8.0, 120.0), "P 6 2 2");
    wave(&mut hexagonal, [0.0, 0.0, 0.31]);
    let areas = satellites(Radiation::Neutron, &hexagonal, |params| {
        free(params, "o/kz")
    });
    assert_eq!((areas.len(), places(&areas)), (50, 50));

    let mut tetragonal = bare(&cell(5.0, 8.0, 90.0), "P 4 2 2");
    wave(&mut tetragonal, [0.31, 0.31, 0.0]);
    let still = satellites(Radiation::Neutron, &tetragonal, |_| {}).len();
    let tied = satellites(Radiation::Neutron, &tetragonal, |params| {
        free(params, "o/kx");
        params.get_mut("o/ky").unwrap().state = State::Tied(Formula::parse("o/kx").unwrap());
    });
    assert_eq!(tied.len(), still);
    let apart = satellites(Radiation::Neutron, &tetragonal, |params| {
        free(params, "o/kx")
    });
    assert!(apart.len() > still, "{} and {still}", apart.len());

    // Orders 1 and −1 of a wave that is its own opposite.
    let triclinic = "_cell_length_a 5\n_cell_length_b 5.5\n_cell_length_c 8\n\
                     _cell_angle_alpha 88\n_cell_angle_beta 93\n_cell_angle_gamma 97\n";
    let mut own = bare(triclinic, "P -1");
    own.modulated = Some(Modulated {
        operations: vec!["-x1,-x2,-x3,-x4".into()],
        wave: [0.5, 0.0, 0.5],
        further_waves: Vec::new(),
        harmonics: Vec::new(),
        satellites: Vec::new(),
        period: Period::Incommensurate { order: 1 },
        atoms: Vec::new(),
    });
    let areas = satellites(Radiation::Neutron, &own, |_| {});
    assert_eq!(areas.len(), places(&areas));
}

/// To X-rays a wave without moments is that of a modulation: the same corrections, and nothing of
/// a magnetic form factor or of neutrons.
#[test]
fn x_rays_extract_the_satellites_of_a_wave_without_moments() {
    let text = "data_o\n_cell_length_a 5\n_cell_length_b 5.5\n_cell_length_c 8\n\
                _cell_angle_alpha 88\n_cell_angle_beta 93\n_cell_angle_gamma 97\n\
                _symmetry_space_group_name_H-M 'P 1'\n";
    let mut phase = Phase::from_cif_text("o", text.into()).unwrap();
    phase.lebail = true;
    let wave = [0.0, 0.0, 0.31];
    let (mut magnetic, mut modulated) = (phase.clone(), phase);
    let of_waves = |nuclear: bool| Magnetic {
        nuclear,
        waves: vec![wave],
        operations: Vec::new(),
        moments: Moments::Atoms(Vec::new()),
    };
    magnetic.magnetic = Some(of_waves(true));
    modulated.modulated = Some(Modulated {
        operations: Vec::new(),
        wave,
        further_waves: Vec::new(),
        harmonics: Vec::new(),
        satellites: Vec::new(),
        period: Period::Incommensurate { order: 1 },
        atoms: Vec::new(),
    });
    let xray = Radiation::XRay { polarization: 0.5 };
    let extract = |phase: &Phase| {
        let mut areas = satellites(xray, phase, |_| {});
        areas.sort_by(|a, b| a.position.total_cmp(&b.position));
        areas
    };
    let (own, other) = (extract(&magnetic), extract(&modulated));
    assert_eq!(own.len(), other.len());
    for (own, other) in own.iter().zip(&other) {
        assert_eq!(own.multiplicity, other.multiplicity);
        for (a, b) in [
            (own.position, other.position),
            (own.width, other.width),
            (own.factor, other.factor),
            (own.area, other.area),
        ] {
            assert!((a - b).abs() <= 1.0e-6 * a.abs(), "{own:?} {other:?}");
        }
    }
    magnetic.magnetic = Some(of_waves(false));
    let alone = extract(&magnetic);
    assert!(alone.iter().all(|own| own.hkl[2].fract() != 0.0));
    let satellites = own.iter().filter(|own| own.hkl[2].fract() != 0.0);
    assert_eq!(alone.len(), satellites.count());
}

/// A wave without moments belongs to the centred lattice: G + k with h + k + l even in G.
#[test]
fn satellites_without_moments_keep_the_centring_of_the_lattice() {
    let phase = |name: &str, wave: [f64; 3], operations: &[&str]| {
        let text = format!(
            "data_o\n_cell_length_a 5\n_cell_length_b 5.5\n_cell_length_c 8\n\
             _cell_angle_alpha 88\n_cell_angle_beta 93\n_cell_angle_gamma 97\n\
             _symmetry_space_group_name_H-M '{name}'\n"
        );
        let mut phase = Phase::from_cif_text("o", text.into()).unwrap();
        phase.lebail = true;
        phase.magnetic = Some(Magnetic {
            nuclear: false,
            waves: vec![wave],
            operations: operations.iter().map(|&own| own.into()).collect(),
            moments: Moments::Atoms(Vec::new()),
        });
        phase
    };
    let own = [0.5, 0.0, 0.5];
    // The third is its own opposite in the cell and not in the lattice.
    for wave in [own, [0.13, 0.0, 0.0], [0.5, 0.0, 0.0], [0.0; 3]] {
        let areas = satellites(Radiation::Neutron, &phase("I -1", wave, &[]), |_| {});
        assert!(areas.len() > 20, "{wave:?}: {}", areas.len());
        for hkl in areas.iter().map(|area| area.hkl) {
            let is_of_lattice = |sign: f64| {
                let sum: f64 = (0..3).map(|i| hkl[i] - sign * wave[i]).sum();
                (0.5 * sum - (0.5 * sum).round()).abs() < 1.0e-6
            };
            assert!(is_of_lattice(1.0) || is_of_lattice(-1.0), "{hkl:?}");
        }
    }
    let count = |name: &str, operations: &[&str]| {
        satellites(Radiation::Neutron, &phase(name, own, operations), |_| {}).len()
    };
    let given = count("I -1", &["x+1/2,y+1/2,z+1/2,-1"]);
    assert_eq!(count("I -1", &[]), given);
    // There k and -k are apart, and the cell of the lattice has half the volume.
    let half = [0.5, 0.0, 0.0];
    let areas = |name: &str| satellites(Radiation::Neutron, &phase(name, half, &[]), |_| {}).len();
    assert_eq!(areas("I -1"), areas("P -1"));
    // The other sign puts them where G has h + k + l odd.
    let other = count("I -1", &["x+1/2,y+1/2,z+1/2,1"]);
    assert_eq!(given + other, count("P -1", &[]));
}
