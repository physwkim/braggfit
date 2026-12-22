mod common;

use std::collections::BTreeMap;
use std::path::Path;
use std::sync::Arc;

use hrpd_engine::{Body, Experiment, Formula, Member, Quantity, State};
use hrpd_project::search::Found;
use hrpd_project::{Command, End, Job, Method, Project, ProjectError, Search, Solved};
use hrpd_search::{Contact, Options};

use common::{project, refine, setup, sqrt};

const TRUTH: [(&str, [f64; 3]); 3] = [
    ("Pb1", [0.15, 0.22, 0.31]),
    ("S1", [0.4, 0.1, 0.7]),
    ("O1", [0.6, 0.35, 0.12]),
];
/// Å from Pb1 to the nearest image of O1 in the true structure.
const LEAD_OXYGEN: f64 = 3.045;

fn set(project: &Project, name: &str, value: f64) {
    let name = name.into();
    project.execute(Command::Set { name, value }).unwrap();
}

fn free(project: &Project, name: &str) {
    let state = State::Free {
        min: None,
        max: None,
    };
    let name = name.into();
    project.execute(Command::SetState { name, state }).unwrap();
}

/// Ready for a Le Bail fit, every atom at a wrong place.
fn unsolved() -> Project {
    let project = project(50);
    project.execute(sqrt()).unwrap();
    let (name, state) = ("g/scale".into(), State::Fixed);
    project.execute(Command::SetState { name, state }).unwrap();
    for (i, (label, _)) in TRUTH.iter().enumerate() {
        for (axis, start) in ["x", "y", "z"].into_iter().zip([0.07, 0.31, 0.44]) {
            set(
                &project,
                &format!("g/{label}/{axis}"),
                start + 0.1 * i as f64,
            );
        }
    }
    project
}

fn options(runs: usize) -> Options {
    Options {
        runs,
        cycles: 40,
        ..Options::default()
    }
}

fn start(project: &Project, search: Search) -> Result<Arc<Job>, ProjectError> {
    let reply = project.execute(Command::Search(Box::new(search)))?;
    Ok(Arc::clone(reply.job().unwrap()))
}

fn found(project: &Project, search: Search) -> Arc<Found> {
    match start(project, search).unwrap().wait().end.unwrap() {
        End::Search {
            cancelled: false,
            found,
        } => found,
        other => panic!("{other:?}"),
    }
}

fn unexplained(project: &Project) -> f64 {
    free(project, "g/scale");
    match refine(project, Method::Rietveld) {
        End::Refined {
            outcome,
            committed: Some(_),
        } => outcome.factors.unexplained,
        other => panic!("{other:?}"),
    }
}

#[test]
fn a_solution_is_taken_over_in_one_step_and_back() {
    let project = unsolved();
    set(&project, "g/scale", 0.01);
    let before = project.snapshot();
    let job = start(
        &project,
        Search {
            options: options(6),
            ..Search::default()
        },
    )
    .unwrap();
    assert!(!job.wait_beyond(0).runs.is_empty());
    let status = job.wait();
    assert_eq!((status.runs.len(), status.run_count), (6, 6));
    let Some(End::Search {
        cancelled: false,
        found,
    }) = status.end
    else {
        panic!("{:?}", status.end);
    };
    assert!(Arc::ptr_eq(&project.snapshot(), &before));
    assert_eq!(found.runs.len(), 6);
    assert!(found.factors.as_ref().unwrap().unexplained < 0.01);
    let runs: usize = found.candidates.iter().map(|c| c.runs.len()).sum();
    assert_eq!(runs, 6);
    let best = &found.candidates[0];
    assert!(best.runs.len() >= 4, "{found:?}");
    assert_eq!(best.solved.values.len(), 9);
    assert_eq!(best.solved.restraints, None);

    project
        .execute(Command::TakeSolution(best.solved.clone()))
        .unwrap();
    let taken = project.snapshot();
    assert_eq!(taken.revision, before.revision + 1);
    for (name, value) in &best.solved.values {
        assert_eq!(taken.params[name].value, *value);
        assert_eq!(taken.params[name].state, before.params[name].state);
    }
    let revision = before.revision;
    project.execute(Command::Restore { revision }).unwrap();
    let back = project.snapshot();
    assert_eq!(back.params, before.params);
    assert!(Arc::ptr_eq(&back.experiment, &before.experiment));

    project
        .execute(Command::TakeSolution(best.solved.clone()))
        .unwrap();
    let scale = || project.snapshot().params["g/scale"].value;
    let taken = scale();
    let left = unexplained(&project);
    assert!(left < 0.01, "{left}");
    assert!((taken / scale() - 1.0).abs() < 0.05, "{taken} {}", scale());
}

#[test]
fn every_pattern_gets_its_scale_but_for_a_tied_one() {
    let member = |name: &str, factor: f64| {
        let mut setup = setup(1);
        for y in &mut Arc::make_mut(&mut setup.data).intensity {
            *y *= factor;
        }
        Member {
            name: name.into(),
            weight: 1.0,
            setup,
        }
    };
    let project = Project::new(Experiment {
        patterns: vec![member("a", 1.0), member("b", 3.0), member("c", 1.0)],
        restraints: Vec::new(),
        bodies: Vec::new(),
    })
    .unwrap();
    let scales = || {
        let snapshot = project.snapshot();
        ["a/g/scale", "b/g/scale", "c/g/scale"].map(|name| snapshot.params[name].value)
    };
    let truth = scales();
    set(&project, "a/g/scale", 0.01);
    set(&project, "b/g/scale", 0.01);
    let (name, formula) = ("c/g/scale".into(), Formula::parse("2 * {a/g/scale}"));
    let state = State::Tied(formula.unwrap());
    project.execute(Command::SetState { name, state }).unwrap();
    let solved = Solved {
        values: BTreeMap::from([("g/Pb1/x".into(), TRUTH[0].1[0])]),
        bodies: None,
        restraints: None,
    };
    project.execute(Command::TakeSolution(solved)).unwrap();
    let state = &project.snapshot().params["c/g/scale"].state;
    assert!(matches!(state, State::Tied(_)));
    for (taken, truth) in scales().into_iter().zip(truth) {
        assert!((taken / truth - 1.0).abs() < 1.0e-6, "{taken} {truth}");
    }
}

#[test]
fn bodies_and_contacts_come_with_the_solution() {
    let project = unsolved();
    let of_truth = Project::new(setup(1)).unwrap().snapshot();
    let phase = &of_truth.experiment.patterns[0].setup.phases[0];
    let body = Body::from_atoms("so", phase, &["S1", "O1"], [0.3, 0.3, 0.3], ["O1", "Pb1"]);
    let bodies = vec![body.unwrap()];
    let before = project.snapshot();
    let found = found(
        &project,
        Search {
            bodies: Some(bodies.clone()),
            contacts: vec![Contact::Nearest {
                atom: "Pb1".into(),
                to: vec!["O1".into()],
                number: 1,
                distance: LEAD_OXYGEN,
                sigma: 0.1,
            }],
            options: options(4),
            ..Search::default()
        },
    );
    assert!(project.snapshot().experiment.bodies.is_empty());
    let solved = &found.candidates[0].solved;
    assert!(solved.values.contains_key("g/so/theta"));
    project
        .execute(Command::TakeSolution(solved.clone()))
        .unwrap();
    let taken = project.snapshot();
    assert_eq!(taken.revision, before.revision + 1);
    assert_eq!(taken.experiment.bodies, bodies);
    let [restraint] = &taken.experiment.restraints[..] else {
        panic!("{:?}", taken.experiment.restraints);
    };
    assert!(matches!(restraint.quantity, Quantity::Distance { .. }));
    assert_eq!(restraint.target, LEAD_OXYGEN);
    for (label, xyz) in &found.candidates[0].atoms {
        for (axis, value) in ["x", "y", "z"].iter().zip(xyz) {
            let off = taken.params[&format!("g/{label}/{axis}")].value - value;
            assert!((off - off.round()).abs() < 1.0e-9);
        }
    }
    let left = unexplained(&project);
    assert!(left < 0.01, "{left}");

    let revision = before.revision;
    project.execute(Command::Restore { revision }).unwrap();
    let back = project.snapshot();
    assert!(Arc::ptr_eq(&back.experiment, &before.experiment));
    assert_eq!(back.params, before.params);
}

#[test]
fn a_list_of_intensities_takes_the_place_of_the_fit() {
    let project = unsolved();
    let path = Path::new(env!("CARGO_TARGET_TMPDIR")).join("search.int");
    std::fs::write(
        &path,
        "made up\n(3i4,2f12.3)\n1.0 0 0\n   0   2   0      10.0  1.0\n",
    )
    .unwrap();
    let search = |path: &Path| Search {
        intensities: Some(path.into()),
        options: options(1),
        ..Search::default()
    };
    let few = found(&project, search(&path));
    assert_eq!((few.observed, few.factors.is_none()), (1, true));
    let missing = start(&project, search(Path::new("/nowhere/a.int"))).unwrap();
    let end = missing.wait().end;
    assert!(
        matches!(&end, Some(End::Failed(reason)) if reason.contains("/nowhere/a.int")),
        "{end:?}"
    );
}

#[test]
fn a_cancelled_search_keeps_the_runs_that_were_done() {
    let project = unsolved();
    let search = Search {
        options: Options {
            threads: 1,
            ..options(1000)
        },
        ..Search::default()
    };
    let job = start(&project, search).unwrap();
    assert!(!job.wait_beyond(0).runs.is_empty());
    project.execute(Command::Cancel { id: job.id() }).unwrap();
    let Some(End::Search {
        cancelled: true,
        found,
    }) = job.wait().end
    else {
        panic!("not cancelled");
    };
    assert!((1..1000).contains(&found.runs.len()));
    assert!(!found.candidates.is_empty());
}

#[test]
fn what_cannot_be_searched_or_taken_is_refused() {
    let project = unsolved();
    let limits = |name: &str| Search {
        limits: [(name.to_owned(), [0.0, 0.5])].into(),
        ..Search::default()
    };
    let refused = |search, reason: &str| {
        let error = start(&project, search).unwrap_err().to_string();
        assert!(error.contains(reason), "{error}");
    };
    let named = |phase: Option<&str>, pattern: Option<&str>| Search {
        phase: phase.map(Into::into),
        pattern: pattern.map(Into::into),
        ..Search::default()
    };
    refused(named(Some("h"), None), "no phase is named h");
    refused(named(None, Some("other")), "no pattern is named other");
    refused(limits("g/scale"), "g/scale is no position parameter of g");
    let state = State::Tied(Formula::parse("{g/S1/x}").unwrap());
    let name = "g/O1/x".into();
    project.execute(Command::SetState { name, state }).unwrap();
    refused(limits("g/O1/x"), "g/O1/x is tied to");

    let before = project.snapshot();
    for (name, value, reason) in [
        ("g/O1/x", 0.1, "is tied to"),
        ("g/S1/x", f64::NAN, "cannot be"),
        ("g/none/x", 0.1, "g/none/x"),
    ] {
        let solved = Solved {
            values: BTreeMap::from([("g/Pb1/x".into(), 0.4), (name.into(), value)]),
            bodies: None,
            restraints: None,
        };
        let error = project.execute(Command::TakeSolution(solved)).unwrap_err();
        assert!(error.to_string().contains(reason), "{error}");
    }
    assert!(Arc::ptr_eq(&project.snapshot(), &before));
}
