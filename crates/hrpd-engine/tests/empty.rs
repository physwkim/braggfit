//! Inputs that lack something: an answer or an error that says what, never a panic.

use std::path::Path;
use std::sync::Arc;

use hrpd_engine::*;
use hrpd_io::Pattern;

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
    let file = Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("{low}-{high}-{atoms}.cif"));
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
    let points = "a pattern needs at least two points in its 2θ range";
    let full = setup(25.0, 60.0);
    let lines = Setup {
        lines: Vec::new(),
        ..full.clone()
    };
    let phases = Setup {
        phases: Vec::new(),
        ..full
    };
    for (setup, expected) in [
        (setup(10.0, 11.0), points),
        (setup(30.0, 30.005), points),
        (lines, "a pattern needs at least a wavelength"),
        (phases, "a pattern needs at least a phase"),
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
