//! Size, strain, shifts and texture refine together through the public [`Term`]s.

use std::path::Path;
use std::sync::Arc;

use hrpd_engine::*;
use hrpd_io::Pattern;

#[test]
fn microstructure_and_texture_refine() {
    let cif = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/general.cif");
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
    let cif = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/general.cif");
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
    let cif = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/general.cif");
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
