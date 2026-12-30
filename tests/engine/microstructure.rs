//! Size, strain, shifts and texture refine together through the public [`Term`]s.

use std::path::Path;
use std::sync::Arc;

use braggfit::engine::*;
use braggfit::io::Pattern;

#[test]
fn microstructure_and_texture_refine() {
    let cif = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/engine/data/general.cif");
    let phase = Phase::from_cif("g", &cif).unwrap();
    let rule = HklRule::new([0, 0, 1], 2, 1).unwrap();
    let terms: Vec<Arc<dyn Term>> = vec![
        Arc::new(Strain::new(0, &phase, 1.0e-3, 0.3).unwrap()),
        Arc::new(
            Size::new(
                0,
                &phase,
                800.0,
                0.5,
                SizeShape::Harmonics(0),
                &[ExtraSize::Rule(rule)],
            )
            .unwrap(),
        ),
        Arc::new(HklShifts::new(0, &phase, &[HklShift::Rule(rule)]).unwrap()),
        Arc::new(Harmonics::new(0, &phase, 2, TextureAxis::ScatteringVector).unwrap()),
    ];
    let two_theta: Vec<f64> = (0..2000).map(|i| 15.0 + 0.03 * f64::from(i)).collect();
    let mut setup = Setup {
        data: Arc::new(Pattern {
            intensity: vec![10.0; two_theta.len()],
            two_theta,
            sigma: None,
        }),
        sampling: Sampling::Point,
        weighting: Some(Weighting::Sqrt),
        lines: vec![Line::sharp(1.1)],
        radiation: Radiation::XRay { polarization: 0.5 },
        axial: None,
        radius_mm: None,
        shape: None,
        phases: vec![phase],
        background_terms: 1,
        background_parts: Vec::new(),
        background_filter: None,
        background_least: None,
        max_iterations: 100,
        terms,
    };
    let mut truth = initial_parameters(&setup).unwrap();
    let isotropic = truth.clone();
    let strain = |name: &str| isotropic[name].value;
    let moved = [
        ("g/scale", 1.0, 0.05),
        ("g/a", truth["g/a"].value, 0.001),
        ("g/s400", 1.3 * strain("g/s400"), 0.2 * strain("g/s400")),
        ("g/s004", 0.8 * strain("g/s004"), -0.2 * strain("g/s004")),
        ("g/size_0_0", 1.5, 0.3),
        ("g/size_rule1", 1.0, -0.3),
        ("g/shift_rule1", 0.05, 0.02),
        ("g/texture_2_0", 0.2, -0.1),
    ];
    let mut start = truth.clone();
    for (name, value, by) in moved {
        truth.get_mut(name).unwrap().value = value;
        let param = start.get_mut(name).unwrap();
        param.value = value + by;
        param.state = State::Free {
            min: None,
            max: None,
        };
    }
    Arc::make_mut(&mut setup.data).intensity = calculate(&setup, &truth).unwrap().calculated;

    let outcome = rietveld(&setup, &start, &Control::default()).unwrap();
    assert_eq!(outcome.status, Status::Converged);
    for (name, value, by) in moved {
        let off = outcome.params[name].value - value;
        println!("{name} {off:.1e}");
        assert!(off.abs() < 1e-3 * by.abs(), "{name} {off:e}");
    }
    assert!(outcome.warnings.is_empty(), "{:?}", outcome.warnings);
    let [
        Texture {
            phase,
            distribution,
        },
    ] = &outcome.patterns[0].textures[..]
    else {
        panic!("one phase has a texture");
    };
    assert_eq!(phase, "g");
    // Functions of mean square 1 add their squares.
    assert!((distribution.index - 1.04).abs() < 1e-4, "{distribution:?}");

    truth.get_mut("g/texture_2_0").unwrap().value = 1.5;
    let warnings = calculate(&setup, &truth).unwrap().warnings;
    assert_eq!(warnings.len(), 1, "{warnings:?}");
    assert!(warnings[0].starts_with("g: the orientation distribution"));
}

/// With σ₁ = σ₂ = σ₃ and all correlations -1/2 the variance of 1/d² is 0 along 1 1 1.
#[test]
fn a_correlated_strain_refines_at_the_border_of_its_conditions() {
    let cif = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/engine/data/general.cif");
    let phase = Phase::from_cif("g", &cif).unwrap();
    let component = |i: usize| StrainComponent {
        form: std::array::from_fn(|j| f64::from(i == j)),
        start: 5.0e-5,
    };
    let components = [0, 1, 2].map(component);
    let two_theta: Vec<f64> = (0..2000).map(|i| 15.0 + 0.03 * f64::from(i)).collect();
    let mut setup = Setup {
        data: Arc::new(Pattern {
            intensity: vec![10.0; two_theta.len()],
            two_theta,
            sigma: None,
        }),
        sampling: Sampling::Point,
        weighting: Some(Weighting::Sqrt),
        lines: vec![Line::sharp(1.1)],
        radiation: Radiation::XRay { polarization: 0.5 },
        axial: None,
        radius_mm: None,
        shape: None,
        terms: vec![Arc::new(
            CorrelatedStrain::new(0, &phase, &components, 0.0).unwrap(),
        )],
        phases: vec![phase],
        background_terms: 1,
        background_parts: Vec::new(),
        background_filter: None,
        background_least: None,
        max_iterations: 100,
    };
    let names = ["1", "2", "3", "1_2", "1_3", "2_3"].map(|n| format!("g/strain{n}"));
    let mut truth = initial_parameters(&setup).unwrap();
    truth.get_mut("pattern/background/0").unwrap().value = 100.0;
    let mut start = truth.clone();
    for (i, name) in names.iter().enumerate() {
        truth.get_mut(name).unwrap().value = if i < 3 { 0.6 } else { -0.5 };
        let param = start.get_mut(name).unwrap();
        param.value = [0.4, 0.8, 0.5, 0.2, -0.3, 0.0][i];
        param.state = State::Free {
            min: None,
            max: None,
        };
    }
    let exact = calculate(&setup, &truth).unwrap().calculated;
    // Half the runs pull the correlations beyond the border.
    for sign in [0.0, 1.0, -1.0] {
        let wave = |(i, y): (usize, &f64)| y + sign * 0.3 * y.sqrt() * (0.7 * i as f64).sin();
        Arc::make_mut(&mut setup.data).intensity = exact.iter().enumerate().map(wave).collect();
        let outcome = rietveld(&setup, &start, &Control::default()).unwrap();
        assert_eq!(outcome.status, Status::Converged, "{sign}");
        for name in &names {
            let off = outcome.params[name].value - truth[name].value;
            println!("{sign} {name} {off:.1e}");
            assert!(
                off.abs() < if sign == 0.0 { 1e-3 } else { 0.1 },
                "{name} {off:e}"
            );
        }
    }

    for (name, value, what) in [
        ("g/strain1_2", 1.1, "above the upper limit 1"),
        ("g/strain1", -0.1, "below the lower limit 0"),
        ("g/strain1_2", -0.9, "negative along"),
    ] {
        let mut params = truth.clone();
        params.get_mut(name).unwrap().value = value;
        let error = calculate(&setup, &params).unwrap_err().to_string();
        assert!(error.contains(what), "{error}");
    }
}

/// Σ S h^H k^K l^L below zero along a, which W makes up for.
#[test]
fn a_gaussian_strain_may_take_from_the_other_widths() {
    let cif = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/engine/data/general.cif");
    let phase = Phase::from_cif("g", &cif).unwrap();
    let two_theta: Vec<f64> = (0..2000).map(|i| 15.0 + 0.03 * f64::from(i)).collect();
    let mut setup = Setup {
        data: Arc::new(Pattern {
            intensity: vec![10.0; two_theta.len()],
            two_theta,
            sigma: None,
        }),
        sampling: Sampling::Point,
        weighting: Some(Weighting::Sqrt),
        lines: vec![Line::sharp(1.1)],
        radiation: Radiation::XRay { polarization: 0.5 },
        axial: None,
        radius_mm: None,
        shape: None,
        terms: vec![Arc::new(Strain::new(0, &phase, 5.0e-4, 0.0).unwrap())],
        phases: vec![phase],
        background_terms: 1,
        background_parts: Vec::new(),
        background_filter: None,
        background_least: None,
        max_iterations: 100,
    };
    let mut start = initial_parameters(&setup).unwrap();
    start.get_mut("pattern/background/0").unwrap().value = 100.0;
    start.get_mut("pattern/W").unwrap().value = 0.04;
    let mut truth = start.clone();
    let along_a = "g/s400";
    truth.get_mut(along_a).unwrap().value *= -0.5;
    let exact = calculate(&setup, &truth).unwrap();
    let is_told = |warnings: &[String]| {
        let own = warnings
            .iter()
            .filter(|w| w.contains("variance is negative"));
        own.count()
    };
    assert_eq!(is_told(&exact.warnings), 1, "{:?}", exact.warnings);
    assert_eq!(is_told(&calculate(&setup, &start).unwrap().warnings), 0);

    Arc::make_mut(&mut setup.data).intensity = exact.calculated;
    for name in [along_a, "pattern/W"] {
        start.get_mut(name).unwrap().state = State::Free {
            min: None,
            max: None,
        };
    }
    let outcome = rietveld(&setup, &start, &Control::default()).unwrap();
    assert_eq!(outcome.status, Status::Converged);
    for name in [along_a, "pattern/W"] {
        let (found, real) = (outcome.params[name].value, truth[name].value);
        assert!((found / real - 1.0).abs() < 1.0e-3, "{name} {found} {real}");
    }

    let refused = |change: &dyn Fn(&mut Params)| {
        let mut params = truth.clone();
        change(&mut params);
        calculate(&setup, &params).unwrap_err().to_string()
    };
    let error = refused(&|params| params.get_mut("g/strain_mixing").unwrap().value = 0.1);
    assert!(
        error.contains("strain variance is negative along"),
        "{error}"
    );
    let free = State::Free {
        min: None,
        max: None,
    };
    let error = refused(&|params| params.get_mut("g/strain_mixing").unwrap().state = free.clone());
    assert!(
        error.contains("strain variance is negative along"),
        "{error}"
    );
    let error = refused(&|params| params.get_mut("pattern/W").unwrap().value = 1.0e-4);
    assert!(error.contains("Gaussian variance"), "{error}");
}

/// A powder of one heavy and one light atom, whose peaks are broad from its size alone.
fn sized(group: &str, cell: [f64; 6], shape: SizeShape) -> Setup {
    let [a, b, c, alpha, beta, gamma] = cell;
    let cif = format!(
        "data_s\n_cell_length_a {a}\n_cell_length_b {b}\n_cell_length_c {c}\n\
         _cell_angle_alpha {alpha}\n_cell_angle_beta {beta}\n_cell_angle_gamma {gamma}\n\
         _symmetry_space_group_name_H-M '{group}'\nloop_\n_atom_site_label\n\
         _atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n\
         _atom_site_occupancy\n_atom_site_U_iso_or_equiv\n\
         Pb1 Pb 0 0 0 1.0 0.010\nO1 O 0.13 0.27 0.41 1.0 0.010\n"
    );
    let phase = Phase::from_cif_text("s", cif.into()).unwrap();
    let size = Size::new(0, &phase, 300.0, 1.0, shape, &[]).unwrap();
    let two_theta: Vec<f64> = (0..3500).map(|i| 10.0 + 0.02 * f64::from(i)).collect();
    Setup {
        data: Arc::new(Pattern {
            intensity: vec![10.0; two_theta.len()],
            two_theta,
            sigma: None,
        }),
        sampling: Sampling::Point,
        weighting: Some(Weighting::Sqrt),
        lines: vec![Line::sharp(1.1)],
        radiation: Radiation::XRay { polarization: 0.5 },
        axial: None,
        radius_mm: None,
        shape: None,
        phases: vec![phase],
        background_terms: 1,
        background_parts: Vec::new(),
        background_filter: None,
        background_least: None,
        max_iterations: 100,
        terms: vec![Arc::new(size)],
    }
}

/// Coefficients of the size.
fn sizes(params: &Params) -> impl Iterator<Item = &str> {
    let sizes = params
        .keys()
        .filter_map(|name| name.strip_prefix("s/size_"));
    sizes.filter(|name| *name != "mixing")
}

const HEXAGONAL: [f64; 6] = [4.0, 4.0, 6.3, 90.0, 90.0, 120.0];
const TETRAGONAL: [f64; 6] = [4.0, 4.0, 6.3, 90.0, 90.0, 90.0];

/// Every Laue class, with the degrees that FullProf's size models 15 to 22 take in it (manual,
/// line 36) and the harmonics there.
#[test]
fn a_size_by_harmonics_refines_in_every_laue_class() {
    // The twofold axes along a or between a and b.
    let (along, between) = (
        "0_0 2_0 4_0 4_3- 6_0 6_3- 6_6+",
        "0_0 2_0 4_0 4_3+ 6_0 6_3+ 6_6+",
    );
    for (group, cell, order, harmonics) in [
        (
            "P -1",
            [4.0, 4.7, 5.9, 84.0, 98.0, 106.0],
            2,
            "0_0 2_0 2_1+ 2_1- 2_2+ 2_2-",
        ),
        (
            "P 1 2/m 1",
            [4.0, 4.7, 5.9, 90.0, 107.0, 90.0],
            4,
            "0_0 2_0 2_2+ 2_2- 4_0 4_2+ 4_2- 4_4+ 4_4-",
        ),
        (
            "P 1 1 2/m",
            [4.0, 4.7, 5.9, 90.0, 90.0, 107.0],
            4,
            "0_0 2_0 2_2+ 2_2- 4_0 4_2+ 4_2- 4_4+ 4_4-",
        ),
        (
            "P m m m",
            [4.0, 4.7, 5.9, 90.0, 90.0, 90.0],
            4,
            "0_0 2_0 2_2+ 4_0 4_2+ 4_4+",
        ),
        (
            "P 4/m",
            TETRAGONAL,
            6,
            "0_0 2_0 4_0 4_4+ 4_4- 6_0 6_4+ 6_4-",
        ),
        ("P 4/m m m", TETRAGONAL, 6, "0_0 2_0 4_0 4_4+ 6_0 6_4+"),
        ("P -3", HEXAGONAL, 4, "0_0 2_0 4_0 4_3+ 4_3-"),
        ("R -3 H", HEXAGONAL, 4, "0_0 2_0 4_0 4_3+ 4_3-"),
        ("P -3 m 1", HEXAGONAL, 6, along),
        ("P -3 1 m", HEXAGONAL, 6, between),
        ("R -3 m H", HEXAGONAL, 6, along),
        ("R -3 m R", [4.6, 4.6, 4.6, 68.0, 68.0, 68.0], 6, between),
        ("P 6/m", HEXAGONAL, 6, "0_0 2_0 4_0 6_0 6_6+ 6_6-"),
        ("P 6/m m m", HEXAGONAL, 6, "0_0 2_0 4_0 6_0 6_6+"),
        (
            "P m -3",
            [4.6, 4.6, 4.6, 90.0, 90.0, 90.0],
            8,
            "0_0 4_0 6_0 6_2+ 8_0",
        ),
        (
            "P m -3 m",
            [4.6, 4.6, 4.6, 90.0, 90.0, 90.0],
            8,
            "0_0 4_0 6_0 8_0",
        ),
    ] {
        let mut setup = sized(group, cell, SizeShape::Harmonics(order));
        let isotropic = initial_parameters(&setup).unwrap();
        let names: Vec<&str> = sizes(&isotropic).collect();
        assert_eq!(names.join(" "), harmonics, "{group}");
        let mean = isotropic["s/size_0_0"].value;
        let (mut truth, mut start) = (isotropic.clone(), isotropic.clone());
        for (i, name) in names.iter().enumerate() {
            let name = format!("s/size_{name}");
            let sign = if i % 2 == 0 { 1.0 } else { -1.0 };
            truth.get_mut(&name).unwrap().value += sign * mean * (0.04 + 0.01 * i as f64);
            start.get_mut(&name).unwrap().state = State::Free {
                min: None,
                max: None,
            };
        }
        Arc::make_mut(&mut setup.data).intensity = calculate(&setup, &truth).unwrap().calculated;
        let outcome = rietveld(&setup, &start, &Control::default()).unwrap();
        assert_eq!(
            outcome.status,
            Status::Converged,
            "{group}: {:?}",
            outcome.warnings
        );
        for name in names {
            let name = format!("s/size_{name}");
            let off = outcome.params[&name].value - truth[&name].value;
            assert!(off.abs() < 1e-4 * mean, "{group} {name}: {off:e}");
        }
    }
}

/// The quadratic form of h, k and l is the harmonics of degree 0 and 2, calculated another way.
#[test]
fn a_quadratic_size_is_found_by_harmonics() {
    for (group, cell, changes) in [
        (
            "P -1",
            [4.0, 4.7, 5.9, 84.0, 98.0, 106.0],
            &[("200", 1.3), ("020", 0.8), ("110", 1.5), ("011", 0.6)][..],
        ),
        (
            "P 1 2/m 1",
            [4.0, 4.7, 5.9, 90.0, 107.0, 90.0],
            &[("200", 1.3), ("101", 0.7)],
        ),
        (
            "P m m m",
            [4.0, 4.7, 5.9, 90.0, 90.0, 90.0],
            &[("200", 1.3), ("002", 0.8)],
        ),
        ("P -3", HEXAGONAL, &[("002", 1.4)]),
        ("P 4/m m m", TETRAGONAL, &[("002", 1.4)]),
    ] {
        let form = sized(group, cell, SizeShape::Quadratic);
        let mut truth = initial_parameters(&form).unwrap();
        for (name, factor) in changes {
            truth.get_mut(&format!("s/size_{name}")).unwrap().value *= factor;
        }
        let intensity = calculate(&form, &truth).unwrap().calculated;
        let mut setup = sized(group, cell, SizeShape::Harmonics(2));
        let mut start = initial_parameters(&setup).unwrap();
        Arc::make_mut(&mut setup.data).intensity = intensity;
        for (name, param) in &mut start {
            if name.starts_with("s/size_") && name != "s/size_mixing" {
                param.state = State::Free {
                    min: None,
                    max: None,
                };
            }
        }
        let outcome = rietveld(&setup, &start, &Control::default()).unwrap();
        assert_eq!(outcome.status, Status::Converged, "{group}");
        let rwp = outcome.factors.rwp;
        assert!(rwp < 1e-5, "{group}: {rwp:e}");
    }
}

/// Over times of flight a quadratic size is found by harmonics, and three uncorrelated deviations
/// of the coefficients of 1/d² by the h⁴, k⁴ and l⁴ of Stephens.
#[test]
fn sizes_and_strains_by_direction_agree_over_times() {
    let cell = [4.0, 4.7, 5.9, 90.0, 90.0, 90.0];
    let over_times = |own: &dyn Fn(&Phase) -> Arc<dyn Term>| {
        let mut setup = sized("P m m m", cell, SizeShape::Harmonics(0));
        let bank = TimeOfFlight::new(90.0, 5000.0, PulseShape::BackToBack);
        let bank = TermSpec::TimeOfFlight(bank).build(&setup.phases).unwrap();
        setup.terms = vec![bank, own(&setup.phases[0])];
        setup.lines = vec![Line::sharp(1.0)];
        setup.radiation = Radiation::Neutron;
        let times: Vec<f64> = (0..3000).map(|i| 5000.0 + 6.0 * f64::from(i)).collect();
        setup.data = Arc::new(Pattern {
            intensity: vec![10.0; times.len()],
            two_theta: times,
            sigma: None,
        });
        setup
    };
    let size = |shape: SizeShape| {
        over_times(&|phase| Arc::new(Size::new(0, phase, 300.0, 1.0, shape, &[]).unwrap()))
    };
    let component = |i: usize| StrainComponent {
        form: std::array::from_fn(|j| f64::from(i == j)),
        start: 2.0e-4,
    };
    let components = [0, 1, 2].map(component);
    let correlated =
        over_times(&|phase| Arc::new(CorrelatedStrain::new(0, phase, &components, 0.0).unwrap()));
    let stephens = over_times(&|phase| Arc::new(Strain::new(0, phase, 1.0e-3, 0.0).unwrap()));
    for (made, mut fitted, changes) in [
        (
            size(SizeShape::Quadratic),
            size(SizeShape::Harmonics(2)),
            [("s/size_200", 1.5), ("s/size_002", 0.7)],
        ),
        (
            correlated,
            stephens,
            [("s/strain1", 1.5), ("s/strain3", 0.7)],
        ),
    ] {
        let mut truth = initial_parameters(&made).unwrap();
        truth.get_mut("s/scale").unwrap().value = 10.0;
        let even = calculate(&made, &truth).unwrap().calculated;
        for (name, factor) in changes {
            truth.get_mut(name).unwrap().value *= factor;
        }
        let intensity = calculate(&made, &truth).unwrap().calculated;
        let most = even.iter().fold(0.0_f64, |most, y| most.max(*y));
        let moved = even.iter().zip(&intensity).map(|(a, b)| (a - b).abs());
        assert!(moved.fold(0.0, f64::max) > 0.02 * most, "{}", changes[0].0);
        Arc::make_mut(&mut fitted.data).intensity = intensity;
        let mut start = initial_parameters(&fitted).unwrap();
        for name in ["s/scale", "pattern/background/0"] {
            start.get_mut(name).unwrap().value = truth[name].value;
        }
        for (name, param) in &mut start {
            let own = name.starts_with("s/size_") || name.starts_with("s/s");
            let fixed = name.ends_with("_mixing") || name == "s/scale";
            if own && !fixed {
                param.state = State::Free {
                    min: None,
                    max: None,
                };
            }
        }
        let outcome = rietveld(&fitted, &start, &Control::default()).unwrap();
        assert_eq!(outcome.status, Status::Converged, "{}", changes[0].0);
        let rwp = outcome.factors.rwp;
        assert!(rwp < 1e-5, "{}: {rwp:e}", changes[0].0);
    }
}

/// Table 1 of Thompson, Reilly & Hastings (1987): Γ² = {A + [B l⁴ + C (h²l² + k²l²) + D h²k²] / N²}
/// tan² θ in degrees, of which B and C are below 0.
#[test]
fn the_strain_of_lanthanum_nickel_has_parts_below_zero() {
    let laws = [
        StrainLaw::Uniform,
        StrainLaw::L4,
        StrainLaw::H2l2K2l2,
        StrainLaw::H2k2,
    ];
    let table = [1.83, -1.80, -2.60, 1.60];
    let cell = [5.017, 5.017, 3.982, 90.0, 90.0, 120.0];
    let mut setup = sized("P 6/m m m", cell, SizeShape::Harmonics(0));
    let parts = laws.map(|law| DirectedPart { law, start: 1.5e-3 });
    let strain = DirectedStrain::new(0, &setup.phases[0], &parts, 0.0).unwrap();
    setup.terms = vec![Arc::new(strain)];
    // Γ² = 8 ln 2 (2 tan θ)² of the variance of Δd/d
    let gain = 1.0e8 / (32.0 * std::f64::consts::LN_2 * 1.0_f64.to_degrees().powi(2));
    let mut start = initial_parameters(&setup).unwrap();
    start.get_mut("pattern/background/0").unwrap().value = 100.0;
    let mut truth = start.clone();
    let names = [1, 2, 3, 4].map(|i| format!("s/strain_variance{i}"));
    for (name, value) in names.iter().zip(table) {
        truth.get_mut(name).unwrap().value = gain * value;
        start.get_mut(name).unwrap().state = State::Free {
            min: None,
            max: None,
        };
    }
    let exact = calculate(&setup, &truth).unwrap();
    let of_phase = observed_intensities(&setup, &truth, &[]).unwrap().remove(0);
    let mut own = of_phase.reflections.iter();
    let basal = own.find(|r| r.hkl.map(f64::abs) == [0.0, 0.0, 2.0]);
    // 0.03 is what A and B leave.
    let deviation = (0.03 / (32.0 * std::f64::consts::LN_2)).sqrt().to_radians();
    let expected = 0.5 * (2.0 * std::f64::consts::PI).sqrt() * deviation;
    let found = basal.unwrap().strain.unwrap();
    assert!(
        (found / expected - 1.0).abs() < 1.0e-6,
        "{found} {expected}"
    );

    Arc::make_mut(&mut setup.data).intensity = exact.calculated;
    let outcome = rietveld(&setup, &start, &Control::default()).unwrap();
    assert_eq!(outcome.status, Status::Converged);
    for (name, value) in names.iter().zip(table) {
        let found = outcome.params[name].value / gain;
        assert!((found / value - 1.0).abs() < 1.0e-3, "{name} {found}");
    }

    let refused = |name: &str, value: f64| {
        let mut params = truth.clone();
        params.get_mut(name).unwrap().value = gain * value;
        calculate(&setup, &params).unwrap_err().to_string()
    };
    let error = refused(&names[1], -1.9);
    assert!(error.contains("negative along [0, 0, -1]"), "{error}");
    refused(&names[0], -0.1);
}
