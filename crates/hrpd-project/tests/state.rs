use std::path::Path;
use std::sync::Arc;

use hrpd_engine::{
    Cancel, EngineError, Formula, Line, Phase, Radiation, Sampling, Setup, State, Status, Weighting,
};
use hrpd_io::Pattern;
use hrpd_project::{Command, Method, Project};

fn project(max_iterations: usize) -> Project {
    let two_theta: Vec<f64> = (0..2000).map(|i| 15.0 + 0.02 * f64::from(i)).collect();
    let cif = Path::new(env!("CARGO_MANIFEST_DIR")).join("../hrpd-engine/tests/data/general.cif");
    let mut setup = Setup {
        data: Pattern {
            intensity: vec![1.0; two_theta.len()],
            two_theta,
            sigma: None,
        },
        sampling: Sampling::Point,
        weighting: None,
        lines: vec![Line::sharp(1.0)],
        radiation: Radiation::XRay { polarization: 0.5 },
        axial: None,
        radius_mm: None,
        phases: vec![Phase::from_cif("g", &cif).unwrap()],
        background_terms: 2,
        max_iterations,
        terms: Vec::new(),
    };
    let mut truth = hrpd_engine::initial_parameters(&setup).unwrap();
    truth.get_mut("g/scale").unwrap().value = 2.0;
    truth.get_mut("pattern/background/0").unwrap().value = 50.0;
    setup.data.intensity = hrpd_engine::calculate(&setup, &truth).unwrap().calculated;
    let mut project = Project::new(setup).unwrap();
    for name in ["g/scale", "pattern/background/0"] {
        project
            .apply(Command::SetState {
                name: name.into(),
                state: State::Free {
                    min: None,
                    max: None,
                },
            })
            .unwrap();
    }
    project
}

#[test]
fn refinement_needs_a_weighting_when_the_data_have_no_sigma() {
    for method in [Method::Rietveld, Method::LeBail] {
        let mut project = project(50);
        let before = project.snapshot();
        let error = project.refine(method, &Cancel::default()).unwrap_err();
        assert!(matches!(error, EngineError::NoWeighting));
        assert!(Arc::ptr_eq(&before, &project.snapshot()));
    }
}

#[test]
fn cancelled_refinement_changes_nothing() {
    let mut project = project(50);
    project
        .apply(Command::SetWeighting(Weighting::Sqrt))
        .unwrap();
    let before = project.snapshot();
    let cancel = Cancel::default();
    cancel.cancel();
    if let Ok(outcome) = project.refine(Method::Rietveld, &cancel) {
        assert_eq!(outcome.status, Status::Cancelled);
    }
    assert!(Arc::ptr_eq(&before, &project.snapshot()));
}

#[test]
fn only_a_converged_refinement_is_committed() {
    for (max_iterations, converges) in [(1, false), (100, true)] {
        let mut project = project(max_iterations);
        project
            .apply(Command::SetWeighting(Weighting::Sqrt))
            .unwrap();
        let before = project.snapshot();
        let outcome = project
            .refine(Method::Rietveld, &Cancel::default())
            .unwrap();
        assert_eq!(
            outcome.status == Status::Converged,
            converges,
            "{outcome:?}"
        );
        assert_eq!(Arc::ptr_eq(&before, &project.snapshot()), !converges);
    }
}

#[test]
fn a_rejected_command_changes_nothing() {
    let mut project = project(50);
    let before = project.snapshot();
    let set = |name: &str| Command::Set {
        name: name.into(),
        value: 1.0,
    };
    let tie = |name: &str, formula| Command::SetState {
        name: name.into(),
        state: State::Tied(Formula::parse(formula).unwrap()),
    };
    for (command, message) in [
        (set("g/nothing"), "unknown parameter g/nothing"),
        (set("g/alpha"), "g/alpha is fixed at 90 by symmetry"),
        (tie("g/nothing", "g/a"), "unknown parameter g/nothing"),
        (tie("g/a", "2 * {g/nothing}"), "unknown parameter g/nothing"),
        (tie("g/a", "g/alpha"), "g/alpha is fixed at 90 by symmetry"),
        (tie("g/a", "g/a"), "ties form a cycle: g/a → g/a"),
    ] {
        let error = project.apply(command).unwrap_err().to_string();
        assert!(error.starts_with(message), "{error}");
        assert!(Arc::ptr_eq(&before, &project.snapshot()));
    }
    project.apply(tie("g/a", "g/b")).unwrap();
    let error = project.apply(tie("g/b", "g/a")).unwrap_err();
    assert!(error.to_string().starts_with("ties form a cycle"));
}
