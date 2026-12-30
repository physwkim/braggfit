use std::path::Path;
use std::sync::Arc;

use braggfit::engine::*;
use braggfit::io::Pattern;

fn setup() -> Setup {
    let two_theta: Vec<f64> = (0..3000).map(|i| 15.0 + 0.02 * f64::from(i)).collect();
    let cif = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/engine/data/general.cif");
    Setup {
        data: Arc::new(Pattern {
            intensity: vec![10.0; two_theta.len()],
            two_theta,
            sigma: None,
        }),
        sampling: Sampling::Point,
        weighting: Some(Weighting::Sqrt),
        lines: vec![Line::sharp(1.0)],
        radiation: Radiation::XRay { polarization: 0.5 },
        axial: None,
        radius_mm: None,
        shape: None,
        phases: vec![Phase::from_cif("g", &cif).unwrap()],
        background_terms: 1,
        background_parts: Vec::new(),
        background_filter: None,
        background_least: None,
        max_iterations: 100,
        terms: Vec::new(),
    }
}

#[test]
fn one_coordinate_stays_fixed_while_the_others_refine() {
    let mut setup = setup();
    let mut truth = initial_parameters(&setup).unwrap();
    truth.get_mut("g/scale").unwrap().value = 1.0;
    truth.get_mut("pattern/background/0").unwrap().value = 20.0;
    Arc::make_mut(&mut setup.data).intensity = calculate(&setup, &truth).unwrap().calculated;

    let mut start = truth.clone();
    start.get_mut("g/Pb1/x").unwrap().value += 0.004;
    start.get_mut("g/Pb1/z").unwrap().value -= 0.004;
    for name in ["g/Pb1/x", "g/Pb1/z", "g/scale"] {
        start.get_mut(name).unwrap().state = State::Free {
            min: None,
            max: None,
        };
    }
    let outcome = rietveld(&setup, &start, &Control::default()).unwrap();
    assert_eq!(outcome.status, Status::Converged);
    let value = |name: &str| outcome.params[name].value;
    assert_eq!(value("g/Pb1/y"), truth["g/Pb1/y"].value);
    assert!((value("g/Pb1/x") - truth["g/Pb1/x"].value).abs() < 1e-6);
    assert!((value("g/Pb1/z") - truth["g/Pb1/z"].value).abs() < 1e-6);
}

/// Within the lattice bounds a line of this cell reaches 2θ = 180°, where its area has no limit
/// and its tail would lie over all of the data.
#[test]
fn a_line_near_180_degrees_does_not_disturb_the_cell() {
    let mut setup = setup();
    let mut truth = initial_parameters(&setup).unwrap();
    truth.get_mut("g/a").unwrap().value = 6.0;
    truth.get_mut("g/scale").unwrap().value = 1.0;
    truth.get_mut("pattern/background/0").unwrap().value = 20.0;
    let pattern = |a: f64| {
        let mut params = truth.clone();
        params.get_mut("g/a").unwrap().value = a;
        calculate(&setup, &params).unwrap().calculated
    };
    let height = pattern(6.0).into_iter().fold(0.0, f64::max);
    // The point furthest from any peak follows the cell smoothly.
    let quiet = |a: f64| pattern(a).into_iter().fold(f64::INFINITY, f64::min);
    let values: Vec<f64> = (-50..=50)
        .map(|i| quiet(6.0 + 1e-4 * f64::from(i)))
        .collect();
    let jump = values
        .windows(2)
        .map(|w| (w[1] - w[0]).abs())
        .fold(0.0, f64::max);
    println!("jump {:.1e} of {height:.1}", jump / height);
    assert!(jump < 1e-4 * height);

    Arc::make_mut(&mut setup.data).intensity = pattern(6.0);
    let mut start = truth.clone();
    for (name, by) in [("g/a", 0.004), ("g/scale", 0.05)] {
        let param = start.get_mut(name).unwrap();
        param.value += by;
        param.state = State::Free {
            min: None,
            max: None,
        };
    }
    let outcome = rietveld(&setup, &start, &Control::default()).unwrap();
    assert_eq!(outcome.status, Status::Converged);
    let off = outcome.params["g/a"].value - 6.0;
    assert!(off.abs() < 1e-7, "{off:e}");
}
