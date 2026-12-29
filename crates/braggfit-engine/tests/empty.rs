//! Inputs that lack something: an answer or an error that says what, never a panic.

#[path = "../../braggfit-io/tests/support/scratch.rs"]
mod scratch;

use std::sync::Arc;

use braggfit_engine::*;
use braggfit_io::Pattern;

/// Silicon-like peaks at 28.4° and 47.3° between `low` and `high`.
fn setup(low: f64, high: f64) -> Setup {
    let two_theta: Vec<f64> = (0..5000)
        .map(|i| 20.0 + 0.01 * f64::from(i))
        .filter(|x| (low..high).contains(x))
        .collect();
    Setup {
        data: Arc::new(Pattern {
            intensity: vec![100.0; two_theta.len()],
            two_theta,
            sigma: None,
        }),
        sampling: Sampling::Point,
        weighting: Some(Weighting::Unit),
        lines: vec![Line::sharp(1.5406)],
        radiation: Radiation::XRay { polarization: 0.5 },
        axial: None,
        radius_mm: None,
        shape: None,
        phases: vec![cif(low, high, true)],
        background_terms: 1,
        background_parts: Vec::new(),
        background_filter: None,
        background_least: None,
        max_iterations: 5,
        terms: Vec::new(),
    }
}

fn cif(low: f64, high: f64, atoms: bool) -> Phase {
    let text = include_str!("data/oxide.cif")
        .replace("TI", "Ti")
        .replace("OXYGEN", "O");
    let text = match atoms {
        true => &text,
        false => text.split("loop_").next().unwrap(),
    };
    let file = scratch::folder().join(format!("{low}-{high}-{atoms}.cif"));
    std::fs::write(&file, text).unwrap();
    Phase::from_cif("oxide", &file).unwrap()
}

fn free(params: &mut Params, names: &[&str]) {
    for name in names {
        params.get_mut(*name).unwrap().state = State::Free {
            min: None,
            max: None,
        };
    }
}

#[test]
fn a_phase_without_atoms_serves_a_le_bail_fit_alone() {
    let full = setup(25.0, 60.0);
    let mut params = initial_parameters(&full).unwrap();
    params.get_mut("oxide/scale").unwrap().value = 1.0;
    params.get_mut("pattern/background/0").unwrap().value = 10.0;
    let mut data = full.clone();
    let intensity = calculate(&full, &params).unwrap().calculated;
    Arc::make_mut(&mut data.data).intensity = intensity;
    let bare = Setup {
        phases: vec![cif(25.0, 60.0, false)],
        ..data.clone()
    };

    let mut own = initial_parameters(&bare).unwrap();
    free(&mut own, &["oxide/a", "pattern/background/0"]);
    let found = lebail(&bare, &own, &Control::default()).unwrap();
    let mut params = initial_parameters(&data).unwrap();
    free(&mut params, &["oxide/a", "pattern/background/0"]);
    let expected = lebail(&data, &params, &Control::default()).unwrap();
    assert_eq!(
        found.patterns[0].calculated,
        expected.patterns[0].calculated
    );

    let errors = [
        calculate(&bare, &own).unwrap_err(),
        calculate_all(&bare, &own).unwrap_err(),
        rietveld(&bare, &own, &Control::default()).unwrap_err(),
    ];
    for error in errors {
        let text = error.to_string();
        assert!(text.contains("oxide has no atoms"), "{text}");
    }
}

/// What each of the three calculations says of a pattern.
fn tried(setup: &Setup, free_names: &[&str]) -> Result<[Result<(), String>; 3], String> {
    let text = |error: EngineError| error.to_string();
    let mut params = initial_parameters(setup).map_err(text)?;
    free(&mut params, free_names);
    let control = Control::default();
    Ok([
        calculate(setup, &params).map(drop).map_err(text),
        rietveld(setup, &params, &control).map(drop).map_err(text),
        lebail(setup, &params, &control).map(drop).map_err(text),
    ])
}

#[test]
fn a_pattern_that_lacks_something_is_an_error_that_says_what() {
    let points = "a pattern needs at least two points in its range";
    let full = setup(25.0, 60.0);
    let lines = Setup {
        lines: Vec::new(),
        ..full
    };
    for (setup, expected) in [
        (setup(10.0, 11.0), points),
        (setup(30.0, 30.005), points),
        (lines, "a pattern needs at least a wavelength"),
    ] {
        assert_eq!(tried(&setup, &[]).unwrap_err(), expected);
    }
}

#[test]
fn a_pattern_without_lines_or_counts_or_background_is_calculated() {
    let background = ["pattern/background/0"];
    let gap = setup(26.0, 30.0);
    let bins = Setup {
        sampling: Sampling::Bins { width: 0.01 },
        ..gap.clone()
    };
    let mut zeros = setup(25.0, 60.0);
    Arc::make_mut(&mut zeros.data).intensity.fill(0.0);
    let sqrt = Setup {
        weighting: Some(Weighting::Sqrt),
        ..zeros.clone()
    };
    for setup in [&setup(30.0, 30.015), &gap, &bins, &zeros, &sqrt] {
        assert_eq!(tried(setup, &background).unwrap(), [Ok(()), Ok(()), Ok(())]);
    }
    let [calculated, rietveld, _] = tried(&gap, &[]).unwrap();
    assert_eq!(calculated, Ok(()));
    assert_eq!(rietveld, Err("no free parameter".into()));
    let bare = Setup {
        background_terms: 0,
        ..setup(25.0, 60.0)
    };
    assert_eq!(
        tried(&bare, &["oxide/scale"]).unwrap()[..2],
        [Ok(()), Ok(())]
    );
}

/// A pattern without a phase from `low` to `high` with a background of 40 + 3x, x from -1 to 1.
fn bare(low: f64, high: f64, terms: &[TermSpec]) -> Setup {
    let step = (high - low) / 1000.0;
    let places: Vec<f64> = (0..=1000).map(|i| low + step * f64::from(i)).collect();
    let mut setup = Setup {
        phases: Vec::new(),
        background_terms: 2,
        ..setup(25.0, 60.0)
    };
    setup.data = Arc::new(Pattern {
        intensity: (0..=1000)
            .map(|i| 40.0 + 3.0 * (f64::from(i) / 500.0 - 1.0))
            .collect(),
        two_theta: places,
        sigma: None,
    });
    if matches!(terms, [TermSpec::TimeOfFlight(_)]) {
        setup.radiation = Radiation::Neutron;
    }
    setup.terms = terms.iter().map(|term| term.build(&[]).unwrap()).collect();
    setup
}

#[test]
fn the_background_of_a_pattern_without_a_phase_is_refined() {
    let bank = TimeOfFlight::new(90.0, 5000.0, PulseShape::BackToBack);
    let angles = bare(20.0, 80.0, &[]);
    let times = bare(4000.0, 20000.0, &[TermSpec::TimeOfFlight(bank)]);
    let detector = TermSpec::EnergyDispersive(EnergyDispersive::new(14.0));
    let energies = bare(20.0, 90.0, &[detector]);
    let background = ["pattern/background/0", "pattern/background/1"];
    for setup in [angles, times, energies] {
        let mut params = initial_parameters(&setup).unwrap();
        free(&mut params, &background);
        assert_eq!(calculate(&setup, &params).unwrap().calculated.len(), 1001);
        for fit in [rietveld, lebail] {
            let found = fit(&setup, &params, &Control::default()).unwrap();
            for (name, expected) in background.iter().zip([40.0, 3.0]) {
                let value = found.params[*name].value;
                assert!((value - expected).abs() < 1e-6, "{name} {value}");
            }
            let own = &found.patterns[0];
            assert!(own.phases.is_empty() && own.fractions.is_empty());
            assert!(own.factors.rwp < 1e-6);
        }
        let own = observed_intensities(&setup, &params, &[]).unwrap();
        assert!(own[0].phases.is_empty());
    }
}

#[test]
fn a_list_of_intensities_without_a_phase_is_refused() {
    let list = IntensityList {
        kind: ListKind::Crystal,
        half_wavelength: false,
        domain_scales: false,
        weights: Vec::new(),
        observations: Arc::new(vec![vec![Component::default()]; 2]),
        flipping: None,
    };
    let error = TermSpec::Intensities(list).build(&[]).err().unwrap();
    let wanted = "intensity 1 is of phase 0, which is missing";
    assert!(error.to_string().contains(wanted), "{error}");
}
