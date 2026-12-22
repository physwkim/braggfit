//! One test per boundary of what a parameter can be.

use std::path::Path;

use hrpd_engine::*;
use hrpd_io::Pattern;

const FREE: State = State::Free {
    min: None,
    max: None,
};

/// Noise-free data of the general crystal at 1 Å, and the values that made them.
fn exact() -> (Setup, Params) {
    let two_theta: Vec<f64> = (0..2000).map(|i| 12.0 + 0.02 * f64::from(i)).collect();
    let cif = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/general.cif");
    let mut setup = Setup {
        data: Pattern {
            intensity: vec![10.0; two_theta.len()],
            two_theta,
            sigma: None,
        },
        sampling: Sampling::Point,
        weighting: Some(Weighting::Sqrt),
        lines: vec![Line::sharp(1.0)],
        polarization: 0.5,
        axial: None,
        radius_mm: None,
        phases: vec![Phase::from_cif("g", &cif).unwrap()],
        background_terms: 1,
        max_iterations: 100,
    };
    let mut truth = initial_parameters(&setup).unwrap();
    truth.get_mut("g/scale").unwrap().value = 0.01;
    truth.get_mut("g/Pb1/uiso").unwrap().value = 0.012;
    truth.get_mut("pattern/background/0").unwrap().value = 20.0;
    setup.data.intensity = calculate(&setup, &truth).unwrap().calculated;
    (setup, truth)
}

fn start(truth: &Params, changes: &[(&str, f64, State)]) -> Params {
    let mut params = truth.clone();
    for (name, value, state) in changes {
        *params.get_mut(*name).unwrap() = Param {
            value: *value,
            state: state.clone(),
        };
    }
    params
}

fn fit(setup: &Setup, params: &Params) -> Outcome {
    let outcome = rietveld(setup, params, &Cancel::default()).unwrap();
    assert_eq!(outcome.status, Status::Converged);
    outcome
}

fn result<'a>(outcome: &'a Outcome, name: &str) -> &'a Value {
    outcome.values.iter().find(|v| v.name == name).unwrap()
}

fn bounds(min: f64, max: f64) -> State {
    State::Free {
        min: Some(min),
        max: Some(max),
    }
}

#[test]
fn bounds_that_do_not_bind_change_nothing() {
    let (setup, truth) = exact();
    let run = |uiso, x| {
        let changes = [
            ("g/scale", 0.011, FREE),
            ("g/Pb1/uiso", 0.008, uiso),
            ("pattern/X", 0.012, x),
        ];
        fit(&setup, &start(&truth, &changes))
    };
    let (free, bounded) = (run(FREE, FREE), run(bounds(0.0, 0.05), bounds(0.001, 0.05)));
    for name in ["g/scale", "g/Pb1/uiso", "pattern/X"] {
        let (free, bounded) = (result(&free, name), result(&bounded, name));
        let esd = free.esd.unwrap();
        assert!(
            (free.value - truth[name].value).abs() < 0.01 * esd,
            "{name}"
        );
        assert!((free.value - bounded.value).abs() < 0.01 * esd, "{name}");
        assert!((bounded.esd.unwrap() / esd - 1.0).abs() < 1e-3, "{name}");
        assert!(!bounded.at_bound);
    }
}

/// The rest of the fit must be the one with the parameter fixed at its bound. `pattern/X` also
/// takes part in the condition that all widths are positive.
#[test]
fn a_parameter_stops_at_its_bound() {
    let (setup, truth) = exact();
    for (name, bound, free) in [
        ("g/Pb1/uiso", 0.010, bounds(0.0, 0.010)),
        ("pattern/X", 0.011, bounds(0.011, 0.05)),
    ] {
        let begin = if name == "pattern/X" { 0.02 } else { 0.005 };
        let run = |value, state| {
            let changes = [
                ("g/scale", 0.011, FREE),
                ("pattern/W", 0.0012, FREE),
                (name, value, state),
            ];
            fit(&setup, &start(&truth, &changes))
        };
        let (stopped, fixed) = (run(begin, free), run(bound, State::Fixed));
        let held = result(&stopped, name);
        assert_eq!((held.value, held.at_bound), (bound, true));
        assert!(held.esd.is_none());
        for other in ["g/scale", "pattern/W"] {
            let (a, b) = (result(&stopped, other), result(&fixed, other));
            assert!((a.value - b.value).abs() < 0.01 * b.esd.unwrap(), "{other}");
            assert!((a.esd.unwrap() / b.esd.unwrap() - 1.0).abs() < 1e-3);
        }
    }
}

#[test]
fn bounds_without_the_start_value_are_rejected() {
    let (setup, truth) = exact();
    for state in [bounds(0.1, 0.2), bounds(0.05, 0.0), bounds(f64::NAN, 1.0)] {
        let params = start(&truth, &[("g/Pb1/uiso", 0.012, state)]);
        for method in [rietveld, lebail] {
            let error = method(&setup, &params, &Cancel::default()).unwrap_err();
            assert!(error.to_string().contains("g/Pb1/uiso starts at 0.012"));
        }
    }
}
