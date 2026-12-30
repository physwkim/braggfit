//! Parameters that start where the calculated pattern has no slope in them.

use std::path::Path;
use std::sync::Arc;

use braggfit::engine::*;
use braggfit::io::Pattern;

const FREE: [(&str, f64); 6] = [
    ("main/a", 5.4649),
    ("main/scale", 2.0e-3),
    ("main/Ca1/uiso", 0.006),
    ("main/F1/uiso", 0.011),
    ("pattern/W", 6.0e-3),
    ("pattern/background/0", 200.0),
];

/// Fluorite whose texture along [111] leaves the mean over equivalents without a slope at r = 1.
fn made(r: f64) -> (Setup, Params) {
    let two_theta: Vec<f64> = (0..5000).map(|i| 20.0 + 0.02 * f64::from(i)).collect();
    let folder = Path::new(env!("CARGO_MANIFEST_DIR"));
    let phase = Phase::from_cif("main", &folder.join("tests/engine/data/fluorite.cif")).unwrap();
    let march = March::new(0, &phase, [1, 1, 1], TextureAxis::ScatteringVector, 1.0).unwrap();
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
        phases: vec![phase],
        background_terms: 1,
        background_parts: Vec::new(),
        background_filter: None,
        background_least: None,
        max_iterations: 60,
        terms: vec![Arc::new(march)],
    };
    let mut truth = initial_parameters(&setup).unwrap();
    for (name, value) in FREE.into_iter().chain([("main/march", r)]) {
        truth.get_mut(name).unwrap().value = value;
    }
    let mut y = calculate(&setup, &truth).unwrap().calculated;
    let sigma: Vec<f64> = y.iter().map(|y| y.sqrt()).collect();
    // Ripples that no parameter follows, so that χ² is not 0.
    for (i, (y, sigma)) in y.iter_mut().zip(&sigma).enumerate() {
        *y += sigma * (1.7 * i as f64).sin();
    }
    let data = Arc::make_mut(&mut setup.data);
    (data.intensity, data.sigma) = (y, Some(sigma));
    for (name, value) in FREE {
        let by = if name.ends_with("/a") { 1.0003 } else { 1.1 };
        set(&mut truth, name, value * by);
    }
    set(&mut truth, "main/march", 1.0);
    (setup, truth)
}

fn set(params: &mut Params, name: &str, value: f64) {
    let param = params.get_mut(name).unwrap();
    param.value = value;
    param.state = State::Free {
        min: None,
        max: None,
    };
}

fn found<'a>(outcome: &'a Outcome, name: &str) -> &'a Value {
    outcome.values.iter().find(|own| own.name == name).unwrap()
}

#[test]
fn a_texture_that_starts_without_a_slope_is_found_on_either_side() {
    for r in [0.6, 0.9, 1.15, 1.6] {
        let (setup, start) = made(r);
        let outcome = rietveld(&setup, &start, &Control::default()).unwrap();
        assert_eq!(outcome.status, Status::Converged, "{r}");
        for (name, wanted) in FREE.into_iter().chain([("main/march", r)]) {
            let own = found(&outcome, name);
            let esd = own.esd.unwrap();
            assert!(
                (own.value - wanted).abs() < 0.5 * esd,
                "{r}: {name} {} {wanted} {esd}",
                own.value
            );
            assert!(!own.at_bound, "{r}: {name}");
        }
        assert!(outcome.warnings.iter().all(|w| !w.contains("no slope")));
    }
}

#[test]
fn a_texture_that_belongs_where_it_has_no_slope_stops_no_other() {
    let (mut setup, start) = made(1.0);
    let without = {
        let mut fixed = start.clone();
        fixed.get_mut("main/march").unwrap().state = State::Fixed;
        rietveld(&setup, &fixed, &Control::default()).unwrap()
    };
    Arc::make_mut(&mut setup.data).intensity = without.patterns[0].calculated.clone();
    let outcome = rietveld(&setup, &start, &Control::default()).unwrap();
    assert_eq!(outcome.status, Status::Converged);
    for (name, _) in FREE {
        let (own, wanted) = (found(&outcome, name), without.params[name].value);
        assert!(
            (own.value - wanted).abs() < 0.01 * own.esd.unwrap(),
            "{name}"
        );
    }
    let march = found(&outcome, "main/march");
    assert_eq!((march.value, march.esd, march.at_bound), (1.0, None, false));
    let told = outcome.warnings.iter().find(|w| w.contains("no slope"));
    assert!(told.unwrap().starts_with("main/march stays at 1"));
}

#[test]
fn one_step_moves_the_others_and_names_the_one_without_a_slope() {
    let (mut setup, start) = made(1.6);
    setup.max_iterations = 1;
    let outcome = rietveld(&setup, &start, &Control::default()).unwrap();
    assert_eq!(outcome.iterations, 1);
    assert!(outcome.values.iter().all(|own| !own.at_bound));
    assert_ne!(
        outcome.params["main/scale"].value,
        start["main/scale"].value
    );
    assert_eq!(outcome.params["main/march"].value, 1.0);
    let told = |w: &String| w.starts_with("main/march stays at 1");
    assert!(outcome.warnings.iter().any(told), "{:?}", outcome.warnings);
}

/// The others need more than ten steps to come to rest from a width ten times too large.
#[test]
fn a_texture_leaves_its_start_before_the_others_have_come_to_rest() {
    let (mut setup, mut start) = made(1.6);
    set(&mut start, "pattern/W", 0.06);
    setup.max_iterations = 10;
    let outcome = rietveld(&setup, &start, &Control::default()).unwrap();
    let r = outcome.params["main/march"].value;
    assert!((r - 1.6).abs() < 0.03, "{r}");
}

#[test]
fn a_fit_out_of_steps_names_the_better_value() {
    let (mut setup, mut start) = made(1.6);
    set(&mut start, "pattern/W", 0.06);
    setup.max_iterations = 3;
    let outcome = rietveld(&setup, &start, &Control::default()).unwrap();
    assert_eq!(outcome.params["main/march"].value, 1.0);
    let told = |w: &String| w.starts_with("main/march fits better at 1.");
    assert!(outcome.warnings.iter().any(told), "{:?}", outcome.warnings);
}
