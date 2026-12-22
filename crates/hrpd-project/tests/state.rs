mod common;

use std::sync::Arc;

use hrpd_engine::{EngineError, Experiment, Formula, Member, State, Status};
use hrpd_project::{Command, End, Method, Project};

use common::{project, refine, setup, sqrt};

#[test]
fn refinement_needs_a_weighting_when_the_data_have_no_sigma() {
    for method in [Method::Rietveld, Method::LeBail] {
        let project = project(50);
        let before = project.snapshot();
        let End::Failed(reason) = refine(&project, method) else {
            panic!("refined without a weighting");
        };
        assert_eq!(reason, EngineError::NoWeighting.to_string());
        assert!(Arc::ptr_eq(&before, &project.snapshot()));
    }
}

#[test]
fn only_a_converged_refinement_is_committed() {
    for (max_iterations, converges) in [(1, false), (100, true)] {
        let project = project(max_iterations);
        project.execute(sqrt()).unwrap();
        let before = project.snapshot();
        let End::Refined { outcome, committed } = refine(&project, Method::Rietveld) else {
            panic!("no result");
        };
        assert_eq!(
            outcome.status == Status::Converged,
            converges,
            "{outcome:?}"
        );
        let current = project.snapshot();
        assert_eq!(Arc::ptr_eq(&before, &current), !converges);
        assert_eq!(
            committed.is_some_and(|c| Arc::ptr_eq(&c, &current)),
            converges
        );
    }
}

#[test]
fn a_rejected_command_changes_nothing() {
    let project = project(50);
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
        let error = project.execute(command).unwrap_err().to_string();
        assert!(error.starts_with(message), "{error}");
        assert!(Arc::ptr_eq(&before, &project.snapshot()));
    }
    project.execute(tie("g/a", "g/b")).unwrap();
    let error = project.execute(tie("g/b", "g/a")).unwrap_err();
    assert!(error.to_string().starts_with("ties form a cycle"));
}

#[test]
fn a_pattern_gets_its_own_cell_and_gives_it_back() {
    let member = |name: &str| Member {
        name: name.into(),
        weight: 1.0,
        setup: setup(50),
    };
    let project = Project::new(Experiment {
        patterns: vec![member("one"), member("two")],
    })
    .unwrap();
    let shared = project.snapshot().params["g/a"].value;
    let own = |value| Command::Set {
        name: "two/g/a".into(),
        value,
    };
    let share = |name: &str| Command::Share { name: name.into() };
    assert!(project.execute(share("two/g/a")).is_err());
    project.execute(own(shared + 0.1)).unwrap();
    let snapshot = project.snapshot();
    assert_eq!(snapshot.params["g/a"].value, shared);
    assert_eq!(snapshot.params["two/g/a"].value, shared + 0.1);
    let tie = Command::SetState {
        name: "g/b".into(),
        state: State::Tied(Formula::parse("two/g/a").unwrap()),
    };
    project.execute(tie).unwrap();
    assert!(project.execute(share("two/g/a")).is_err(), "g/b needs it");
    let fixed = Command::SetState {
        name: "g/b".into(),
        state: State::Fixed,
    };
    project.execute(fixed).unwrap();
    project.execute(share("two/g/a")).unwrap();
    assert!(!project.snapshot().params.contains_key("two/g/a"));
    for name in ["g/a", "two/g/scale", "two/zero"] {
        assert!(project.execute(share(name)).is_err(), "{name}");
    }
    let weight = |weight| Command::SetWeight {
        pattern: "two".into(),
        weight,
    };
    assert!(project.execute(weight(0.0)).is_err());
    project.execute(weight(2.0)).unwrap();
    assert_eq!(project.snapshot().experiment.patterns[1].weight, 2.0);
}
