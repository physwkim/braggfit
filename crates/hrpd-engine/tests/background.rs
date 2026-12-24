use std::path::Path;
use std::sync::Arc;

use hrpd_engine::{
    Background, Control, Debye, Hump, Humps, Interpolation, Line, Measured, Params, Phase, Points,
    Radiation, Sampling, Setup, Sides, State, Status, calculate, initial_parameters, rietveld,
};
use hrpd_io::Pattern;

/// The highest peak has 3000 counts.
const SCALE: f64 = 1.0e-4;
const FREE: State = State::Free {
    min: None,
    max: None,
};

fn setup(parts: Vec<Arc<dyn Background>>, filter: Option<usize>) -> Setup {
    let cif = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/LaB6.cif");
    let two_theta: Vec<f64> = (0..4000).map(|i| 8.0 + 0.01 * f64::from(i)).collect();
    Setup {
        data: Arc::new(Pattern {
            intensity: vec![100.0; two_theta.len()],
            sigma: Some(vec![1.0; two_theta.len()]),
            two_theta,
        }),
        sampling: Sampling::Point,
        weighting: None,
        lines: vec![Line::sharp(0.62)],
        radiation: Radiation::XRay { polarization: 1.0 },
        axial: None,
        radius_mm: None,
        shape: None,
        phases: vec![Phase::from_cif("g", &cif).unwrap()],
        background_terms: 1,
        background_parts: parts,
        background_filter: filter,
        max_iterations: 50,
        terms: Vec::new(),
    }
}

fn file(two_theta: impl Iterator<Item = f64>) -> Arc<dyn Background> {
    let two_theta: Vec<f64> = two_theta.collect();
    Arc::new(
        Measured::new(Pattern {
            intensity: two_theta.iter().map(|x| 40.0 * (0.1 * x).cos()).collect(),
            two_theta,
            sigma: None,
        })
        .unwrap(),
    )
}

fn measure(setup: &mut Setup, truth: &Params) {
    let calculated = calculate(setup, truth).unwrap().calculated;
    Arc::make_mut(&mut setup.data).intensity = calculated;
}

#[test]
fn every_part_of_a_background_is_found_again() {
    let points: Vec<[f64; 2]> = (0..5).map(|i| [8.0 + 10.0 * f64::from(i), 0.0]).collect();
    let mut setup = setup(
        vec![
            Arc::new(Points::new(&points, Interpolation::Spline).unwrap()),
            Arc::new(Debye::new(0.62, &[3.0]).unwrap()),
            file((0..100).map(|i| 0.5 * f64::from(i))),
        ],
        None,
    );
    let mut truth = initial_parameters(&setup).unwrap();
    for (name, value) in [
        ("g/scale", SCALE),
        ("pattern/background/0", 0.0),
        ("pattern/background/point1", 300.0),
        ("pattern/background/point2", 200.0),
        ("pattern/background/point3", 150.0),
        ("pattern/background/point4", 180.0),
        ("pattern/background/point5", 120.0),
        ("pattern/background/debye1", 500.0),
        ("pattern/background/distance1", 3.1),
        ("pattern/background/file_scale", 1.0),
    ] {
        truth.get_mut(name).unwrap().value = value;
    }
    measure(&mut setup, &truth);
    let mut start = truth.clone();
    for name in truth
        .keys()
        .filter(|name| name.contains("/point") || name.contains("/debye"))
        .map(String::as_str)
        .chain(["g/scale", "pattern/background/distance1"])
    {
        let param = start.get_mut(name).unwrap();
        param.value *= 1.02;
        param.state = FREE;
    }
    let outcome = rietveld(&setup, &start, &Control::default()).unwrap();
    assert_eq!(outcome.status, Status::Converged);
    for (name, param) in &truth {
        let found = outcome.params[name].value;
        let near = 1.0e-4 * param.value.abs().max(1.0e-9);
        println!("{name}: {found} for {}", param.value);
        assert!((found - param.value).abs() <= near);
    }
}

#[test]
fn broad_peaks_are_found_again() {
    let whole = Hump {
        position: 14.0,
        area: 1500.0,
        fwhm: Sides::Both(5.0),
        eta: Sides::Both(0.4),
    };
    let uneven = Hump {
        position: 31.0,
        area: 2500.0,
        fwhm: Sides::Each([4.0, 8.0]),
        eta: Sides::Each([0.3, 0.7]),
    };
    let mut setup = setup(vec![Arc::new(Humps::new(&[whole, uneven]).unwrap())], None);
    let mut truth = initial_parameters(&setup).unwrap();
    truth.get_mut("g/scale").unwrap().value = SCALE;
    truth.get_mut("pattern/background/0").unwrap().value = 100.0;
    measure(&mut setup, &truth);
    let mut start = truth.clone();
    let own = |name: &str| name.starts_with("pattern/background/") || name == "g/scale";
    for (name, param) in start.iter_mut().filter(|(name, _)| own(name)) {
        param.value *= if name.contains("position") { 1.03 } else { 1.2 };
        param.state = FREE;
    }
    let outcome = rietveld(&setup, &start, &Control::default()).unwrap();
    assert_eq!(outcome.status, Status::Converged);
    for (name, param) in truth.iter().filter(|(name, _)| own(name)) {
        let found = outcome.params[name].value;
        println!("{name}: {found} for {}", param.value);
        assert!((found / param.value - 1.0).abs() < 1.0e-4);
    }
}

#[test]
fn the_filter_takes_a_hump_that_a_polynomial_cannot() {
    let scale = |filter| {
        let mut setup = setup(Vec::new(), None);
        let mut truth = initial_parameters(&setup).unwrap();
        truth.get_mut("g/scale").unwrap().value = SCALE;
        measure(&mut setup, &truth);
        println!(
            "{:?}",
            setup.data.intensity.iter().fold(0.0f64, |m, v| m.max(*v))
        );
        setup.background_filter = filter;
        let data = Arc::make_mut(&mut setup.data);
        for (x, y) in data.two_theta.iter().zip(&mut data.intensity) {
            *y += 300.0 * (-((x - 15.0) / 6.0).powi(2)).exp();
        }
        let mut params = truth.clone();
        params.get_mut("g/scale").unwrap().state = FREE;
        if filter.is_none() {
            params.get_mut("pattern/background/0").unwrap().state = FREE;
        }
        let outcome = rietveld(&setup, &params, &Control::default()).unwrap();
        assert_eq!(outcome.status, Status::Converged);
        let rwp = outcome.factors.rwp;
        (outcome.params["g/scale"].value, rwp, setup, params)
    };
    let (without, worse, ..) = scale(None);
    let (with, better, setup, mut params) = scale(Some(200));
    println!("{without} {with}, Rwp {worse} {better}");
    assert!((with / SCALE - 1.0).abs() < 0.01, "{with}");
    assert!((without / SCALE - 1.0).abs() > 0.02, "{without}");
    assert!(better < 0.1 * worse);

    // The filter already holds what the first two polynomials could add.
    params.get_mut("pattern/background/0").unwrap().state = FREE;
    let outcome = rietveld(&setup, &params, &Control::default()).unwrap();
    assert_eq!(outcome.status, Status::Converged);
    let held = format!("{:?}", outcome.warnings);
    assert!(held.contains("pattern/background/0 is held at"), "{held}");
    let scale = outcome.params["g/scale"].value;
    assert!((scale / with - 1.0).abs() < 1.0e-6, "{scale} {with}");
}

#[test]
fn a_filter_needs_even_steps_and_a_window_within_the_data() {
    for (window, moved, right) in [
        (2, 0.0, false),
        (3, 0.0, true),
        (3999, 0.0, true),
        (4000, 0.0, false),
        (200, 0.0005, true),
        (200, 0.002, false),
    ] {
        let mut setup = setup(Vec::new(), Some(window));
        Arc::make_mut(&mut setup.data).two_theta[1000] += moved;
        let made = initial_parameters(&setup);
        assert_eq!(made.is_ok(), right, "{window} {moved}: {made:?}");
    }
}

#[test]
fn a_part_that_ends_within_the_data_is_reported() {
    for (first, count) in [(8.0, 1), (7.0, 0)] {
        let part = file((0..100).map(|i| first + 0.01 + 0.5 * f64::from(i)));
        let setup = setup(vec![part], None);
        let params = initial_parameters(&setup).unwrap();
        let warnings = calculate(&setup, &params).unwrap().warnings;
        assert_eq!(warnings.len(), count, "{warnings:?}");
    }
}
