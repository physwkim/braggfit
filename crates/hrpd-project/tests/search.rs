mod common;

use std::collections::BTreeMap;
use std::path::Path;
use std::sync::Arc;

use hrpd_engine::{
    Body, Experiment, Formula, Image, IntensityFormat, ListFile, ListKind, Member, Quantity,
    Restraint, Setup, State, TermSpec, TextureAxis, Weighting,
};
use hrpd_project::search::{Beside, Found, SearchMoments};
use hrpd_project::{
    Caller, Command, End, Job, Kind, Method, Project, ProjectError, Reply, Search, Solved,
};
use hrpd_search::{Around, Contact, Cost, HeldSum, Options, Overlap, Scale, Start};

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
    assert!(found.patterns[0].factors.as_ref().unwrap().unexplained < 0.01);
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
fn the_second_solution_can_be_taken_after_the_first_was_refined() {
    let project = unsolved();
    // Too short to end at the same structure.
    let search = Search {
        options: Options {
            cycles: 1,
            ..options(4)
        },
        ..Search::default()
    };
    let job = start(&project, search.clone()).unwrap().id();
    let solution = |index: usize| {
        let Reply::Job(status) = project.execute(Command::Job { id: job }).unwrap() else {
            panic!("not a job");
        };
        match status.end {
            Some(End::Search { found, .. }) => found.candidates[index].solved.clone(),
            other => panic!("{other:?}"),
        }
    };
    let _ = project.last(Kind::Search).unwrap().wait();
    let take = |solved: Solved| project.execute(Command::TakeSolution(solved)).unwrap();
    take(solution(0));
    free(&project, "g/scale");
    refine(&project, Method::Rietveld);
    assert_eq!(project.last(Kind::Search).unwrap().id(), job);
    let second = solution(1);
    assert_ne!(second, solution(0));
    take(second.clone());
    let now = project.snapshot();
    for (name, value) in &second.values {
        assert_eq!(now.params[name].value, *value, "{name}");
    }

    let next = start(&project, search).unwrap();
    let _ = next.wait();
    let gone = project.execute(Command::Job { id: job });
    assert!(matches!(gone, Err(ProjectError::NoJob(_))), "{gone:?}");
    assert_eq!(project.last(Kind::Search).unwrap().id(), next.id());
    project
        .take_over(Caller::default(), &unsolved(), false)
        .unwrap();
    assert!(project.last(Kind::Search).is_none());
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
        restraints_by_chi2: false,
        bodies: Vec::new(),
    })
    .unwrap();
    let scales = || {
        let snapshot = project.snapshot();
        ["a/g/scale", "b/g/scale", "c/g/scale"].map(|name| snapshot.params[name].value)
    };
    let mut truth = scales();
    truth[2] = 2.0 * truth[0];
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

/// The pattern of the structure with its crystals along \[001\], and a phase of `r` without the
/// positions.
fn oriented(r: f64) -> Project {
    let march = |r: f64| TermSpec::March {
        phase: 0,
        direction: [0, 0, 1],
        axis: TextureAxis::ScatteringVector,
        r,
    };
    let mut setup = setup(20);
    setup.terms = vec![march(0.66).build(&setup.phases).unwrap()];
    let mut truth = hrpd_engine::initial_parameters(&setup).unwrap();
    truth.get_mut("g/scale").unwrap().value = 2.0;
    truth.get_mut("pattern/background/0").unwrap().value = 50.0;
    let calculated = hrpd_engine::calculate(&setup, &truth).unwrap().calculated;
    Arc::make_mut(&mut setup.data).intensity = calculated;
    setup.terms = vec![march(r).build(&setup.phases).unwrap()];
    let project = Project::new(setup).unwrap();
    project.execute(sqrt()).unwrap();
    for (label, _) in TRUTH {
        for (axis, value) in [("x", 0.02), ("y", 0.03), ("z", 0.04)] {
            set(&project, &format!("g/{label}/{axis}"), value);
        }
    }
    set(&project, "g/scale", 2.0);
    set(&project, "pattern/background/0", 50.0);
    free(&project, "g/scale");
    project
}

#[test]
fn oriented_crystals_are_searched_with_their_known_share() {
    let left = |r: f64, profile: bool| {
        let project = oriented(r);
        let search = Search {
            options: options(6),
            profile,
            ..Search::default()
        };
        let solved = found(&project, search).candidates[0].solved.clone();
        project.execute(Command::TakeSolution(solved)).unwrap();
        assert_eq!(project.snapshot().params["g/march"].value, r);
        unexplained(&project)
    };
    for profile in [false, true] {
        let (known, none) = (left(0.66, profile), left(1.0, profile));
        assert!(known < 0.01, "{profile}: {known}");
        assert!(none > 0.05, "{profile}: {none}");
    }
}

#[test]
fn a_tied_position_follows_in_the_search_and_after_it() {
    let project = unsolved();
    let tied = State::Tied(Formula::parse("2 * {g/O1/y}").unwrap());
    let state = Command::SetState {
        name: "g/S1/z".into(),
        state: tied.clone(),
    };
    project.execute(state).unwrap();
    let found = found(
        &project,
        Search {
            options: options(8),
            ..Search::default()
        },
    );
    let solved = found.candidates[0].solved.clone();
    assert!(!solved.values.contains_key("g/S1/z"));
    project.execute(Command::TakeSolution(solved)).unwrap();
    let params = project.snapshot().params.clone();
    assert_eq!(params["g/S1/z"].state, tied);
    let twice = 2.0 * params["g/O1/y"].value;
    assert!((params["g/S1/z"].value - twice).abs() < 1.0e-9);
    let left = unexplained(&project);
    assert!(left < 0.01, "{left}");
}

#[test]
fn the_amplitude_that_positions_are_tied_to_is_searched() {
    let mut own = setup(50);
    let mode = TermSpec::ModeAmplitudes {
        phase: 0,
        names: vec!["Q1".into()],
    };
    own.terms.push(mode.build(&own.phases).unwrap());
    let project = Project::new(own).unwrap();
    project.execute(sqrt()).unwrap();
    let execute = |name: &str, state| {
        let name = name.into();
        project.execute(Command::SetState { name, state }).unwrap();
    };
    let amplitude = "g/amplitude_Q1";
    for (name, tie) in [
        ("g/Pb1/x", "0.05 + 0.2 * {g/amplitude_Q1}"),
        ("g/S1/z", "0.8 - 0.2 * {g/amplitude_Q1}"),
    ] {
        execute(name, State::Tied(Formula::parse(tie).unwrap()));
    }
    let others = (TRUTH.iter())
        .flat_map(|(label, _)| ["x", "y", "z"].map(|axis| format!("g/{label}/{axis}")))
        .filter(|name| !["g/Pb1/x", "g/S1/z"].contains(&&**name));
    let search = Search {
        fixed: others.collect(),
        options: options(2),
        ..Search::default()
    };
    set(&project, amplitude, -0.9);
    execute(
        amplitude,
        State::Free {
            min: None,
            max: None,
        },
    );
    let refused = start(&project, search.clone()).err().unwrap().to_string();
    assert!(refused.contains(amplitude), "{refused}");
    execute(
        amplitude,
        State::Free {
            min: Some(-1.0),
            max: Some(1.0),
        },
    );
    let found = found(&project, search);
    let solved = found.candidates[0].solved.clone();
    assert!((solved.values[amplitude] - 0.5).abs() < 0.02);
    project.execute(Command::TakeSolution(solved)).unwrap();
    let left = unexplained(&project);
    assert!(left < 0.01, "{left}");
}

#[test]
fn the_list_of_a_le_bail_fit_leads_to_the_structure() {
    let folder = Path::new(env!("CARGO_TARGET_TMPDIR")).join("overlap-list");
    std::fs::create_dir_all(&folder).unwrap();
    let project = unsolved();
    let refused = project.snapshot().overlap_list("pattern", "g").unwrap_err();
    assert!(refused.contains("comes from a Le Bail fit"), "{refused}");
    free(&project, "g/scale");
    refine(&project, Method::LeBail);
    let text = project.snapshot().overlap_list("pattern", "g").unwrap();
    assert!(text.contains("-1.0"), "{text}");

    let kept = folder.join("p.h5");
    let save = Command::Save { path: kept.clone() };
    project.execute(save).unwrap();
    let opened = Project::open(&kept).unwrap().snapshot();
    assert_eq!(opened.overlap_list("pattern", "g").unwrap(), text);

    let list = folder.join("g.int");
    std::fs::write(&list, text).unwrap();
    let search = Search {
        intensities: Some(list),
        options: options(6),
        ..Search::default()
    };
    let solved = found(&project, search).candidates[0].solved.clone();
    project.execute(Command::TakeSolution(solved)).unwrap();
    let left = unexplained(&project);
    assert!(left < 0.01, "{left}");
}

#[test]
fn a_search_around_a_near_start_stays_there() {
    let project = unsolved();
    let start = |label: &str, axis: usize| {
        let (_, xyz) = TRUTH.iter().find(|(own, _)| *own == label).unwrap();
        xyz[axis] + 0.02
    };
    let each = || {
        TRUTH.iter().flat_map(|(label, _)| {
            ["x", "y", "z"]
                .iter()
                .enumerate()
                .map(move |(axis, name)| (format!("g/{label}/{name}"), *label, axis))
        })
    };
    for (name, label, axis) in each() {
        set(&project, &name, start(label, axis));
    }
    let search = Search {
        around: Some(Around {
            distance: 0.4,
            angle: 30.0,
        }),
        options: options(2),
        ..Search::default()
    };
    let edges = project.snapshot().experiment.patterns[0].setup.phases[0].cell();
    let found = found(&project, search);
    for run in &found.runs {
        for (name, label, axis) in each() {
            // The true place itself, and none that is as good by symmetry.
            let off = (run.values[&name] - start(label, axis)) * edges[axis];
            assert!(off.abs() < 0.4 + 1.0e-9, "{name}: {off}");
            let off = (run.values[&name] - start(label, axis) + 0.02) * edges[axis];
            assert!(off.abs() < 0.05, "{name}: {off}");
        }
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
    let [body] = &taken.experiment.bodies[..] else {
        panic!("{:?}", taken.experiment.bodies);
    };
    assert_eq!(
        (&body.name, &body.atoms),
        (&bodies[0].name, &bodies[0].atoms)
    );
    assert_eq!(body.angles[0], solved.values["g/so/theta"]);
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

fn oxygen_at(image: &str, target: f64) -> Restraint {
    Restraint {
        quantity: Quantity::Distance {
            phase: "g".into(),
            atoms: ["Pb1", image].map(|text| Image::parse(text).unwrap()),
        },
        target,
        sigma: 0.1,
    }
}

fn restraints(project: &Project) -> Vec<Restraint> {
    project.snapshot().experiment.restraints.clone()
}

fn restrain(project: &Project, all: &[Restraint]) {
    let all = Command::SetRestraints(all.to_vec());
    project.execute(all).unwrap();
}

#[test]
fn restraints_from_elsewhere_stay_with_a_solution() {
    let project = unsolved();
    let sum = |target| Restraint {
        quantity: Quantity::Sum(vec![(1.0, "g/Pb1/x".into())]),
        target,
        sigma: 0.1,
    };
    let [before, during] = [sum(0.1), sum(0.2)];
    restrain(&project, std::slice::from_ref(&before));
    let search = Search {
        contacts: vec![Contact::Nearest {
            atom: "Pb1".into(),
            to: vec!["O1".into()],
            number: 1,
            distance: LEAD_OXYGEN,
            sigma: 0.1,
        }],
        options: options(1),
        ..Search::default()
    };
    let found = found(&project, search);
    let solved = &found.candidates[0].solved;
    let [contact] = &solved.restraints.as_ref().unwrap()[..] else {
        panic!("{:?}", solved.restraints);
    };

    let far = oxygen_at("O1 x+3,y,z", 9.0);
    let mut reversed = contact.clone();
    let Quantity::Distance { atoms, .. } = &mut reversed.quantity else {
        panic!("{contact:?}");
    };
    // The rotations of 2₁2₁2₁ are their own inverses, and diagonal.
    let there = atoms[1].clone();
    let mut back = Image::new("Pb1");
    back.rotation = there.rotation;
    back.translation = std::array::from_fn(|i| {
        let along = there.rotation[i][i] as f64;
        -along * there.translation[i]
    });
    *atoms = [Image::new("O1"), back];
    reversed.target = 1.0;
    let own = [before, during, far, reversed];
    restrain(&project, &own);
    let revision = project.snapshot().revision;
    let take = |solved: &Solved| {
        let solved = Command::TakeSolution(solved.clone());
        project.execute(solved).unwrap();
        restraints(&project)
    };
    let mut wanted = own[..3].to_vec();
    wanted.push(contact.clone());
    assert_eq!(take(solved), wanted);
    project.execute(Command::Restore { revision }).unwrap();
    assert_eq!(restraints(&project), own);
}

#[test]
fn the_contacts_of_a_solution_go_with_the_next_one() {
    let project = unsolved();
    let user = oxygen_at("O1 x+3,y,z", 9.0);
    restrain(&project, std::slice::from_ref(&user));
    let solved = |image: Option<&str>| Solved {
        values: BTreeMap::from([("g/Pb1/x".into(), 0.15)]),
        bodies: None,
        restraints: image.map(|image| vec![oxygen_at(image, LEAD_OXYGEN)]),
    };
    let take = |image: Option<&str>| {
        let solved = Command::TakeSolution(solved(image));
        project.execute(solved).unwrap();
        restraints(&project)
    };
    let [first, second] = ["O1 x-1,y,z", "O1 x,y-1,z"].map(|image| oxygen_at(image, LEAD_OXYGEN));
    assert_eq!(take(Some("O1 x-1,y,z")), [user.clone(), first.clone()]);
    let taken = project.snapshot().revision;
    set(&project, "g/Pb1/y", 0.3);
    assert_eq!(take(Some("O1 x,y-1,z")), [user.clone(), second]);
    assert_eq!(take(None), std::slice::from_ref(&user));

    let revision = taken;
    project.execute(Command::Restore { revision }).unwrap();
    assert_eq!(restraints(&project), [user.clone(), first]);
    assert_eq!(take(None), [user]);
}

#[test]
fn the_cell_and_the_zero_of_the_fit_come_with_the_solution() {
    let project = unsolved();
    let truth = project.snapshot().params["g/a"].value;
    set(&project, "g/a", truth + 0.002);
    for name in ["g/a", "pattern/zero"] {
        free(&project, name);
    }
    let before = project.snapshot();
    let found = found(
        &project,
        Search {
            options: options(1),
            ..Search::default()
        },
    );
    let solved = &found.candidates[0].solved;
    assert_eq!(solved.values.len(), 11);
    assert_eq!(found.candidates[0].cell[0], solved.values["g/a"]);
    project
        .execute(Command::TakeSolution(solved.clone()))
        .unwrap();
    let taken = project.snapshot();
    assert_eq!(taken.revision, before.revision + 1);
    let a = &taken.params["g/a"];
    assert!((a.value - truth).abs() < 2.0e-4, "{} {truth}", a.value);
    assert_eq!(a.state, before.params["g/a"].state);
    let zero = taken.params["pattern/zero"].value;
    assert_eq!(zero, solved.values["pattern/zero"]);
    assert_eq!(taken.params["g/b"], before.params["g/b"]);
    let background = "pattern/background/0";
    assert_eq!(taken.params[background], before.params[background]);
    let revision = before.revision;
    project.execute(Command::Restore { revision }).unwrap();
    assert_eq!(project.snapshot().params, before.params);
}

#[test]
fn a_list_of_intensities_takes_the_place_of_the_fit() {
    let project = unsolved();
    let path = Path::new(env!("CARGO_TARGET_TMPDIR")).join("search.int");
    std::fs::write(
        &path,
        "made up\n(3i4,2f12.3)\n1.0 0 0\n   0   2   0      10.0  1.0\n   \
         0   4   0       5.0  1.0\n",
    )
    .unwrap();
    let search = |path: &Path| Search {
        intensities: Some(path.into()),
        options: options(1),
        ..Search::default()
    };
    let few = found(&project, search(&path));
    assert_eq!(
        (few.observed(), few.patterns[0].factors.is_none()),
        (2, true)
    );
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
    let joined = |name: &str| Search {
        periodic: vec!["g/S1/x".into(), name.into()],
        ..limits("g/S1/x")
    };
    refused(
        joined("g/O1/x"),
        "g/O1/x is periodic between limits, but has none",
    );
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

/// Loads a list of a twinned crystal into the pattern, with the intensities of the true structure
/// and `half` of λ/2, and puts the atoms elsewhere. `own` is before the names of the pattern.
fn list_of_a_crystal(
    project: &Project,
    pattern: &str,
    own: &str,
    half: f64,
    scales: bool,
) -> usize {
    let path = Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join(format!("search-{pattern}-{half}-{scales}.hkl"));
    let load = |text: String| {
        std::fs::write(&path, text).unwrap();
        let list = Command::LoadIntensityList {
            pattern: pattern.into(),
            path: path.clone(),
            list: ListFile {
                twins: vec![[[0.0, 1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, -1.0]]],
                half_wavelength: half > 0.0,
                domain_scales: scales,
                flipping: None,
                ..ListFile::new(IntensityFormat::Columns)
            },
            wavelength: None,
        };
        project.execute(list).unwrap();
        match scales {
            true => {
                // Loading a list fits the first.
                let first = project.snapshot().params[&format!("{own}g/scale")].value;
                set(project, &format!("{own}g/scale2"), 3.0 * first);
            }
            false => set(project, &format!("{own}g/twin2"), 0.2),
        }
        if half > 0.0 {
            let own = if own.is_empty() { "pattern/" } else { own };
            set(project, &format!("{own}half_wavelength"), half);
        }
    };
    let indices = (0..64).map(|i| format!("{} {} {}", i / 16, i / 4 % 4, i % 4 + 1));
    let lines: Vec<String> = indices.collect();
    load(lines.iter().map(|hkl| format!("{hkl} 1 1\n")).collect());
    let now = project.snapshot();
    let values = hrpd_engine::calculate_all(&*now.experiment, &now.params).unwrap();
    let member = now
        .experiment
        .patterns
        .iter()
        .position(|m| m.name == pattern);
    let values = values[member.unwrap()].calculated.iter().zip(&lines);
    load(
        values
            .map(|(value, hkl)| format!("{hkl} {value:.6} 1\n"))
            .collect(),
    );
    for (label, _) in TRUTH {
        for axis in ["x", "y", "z"] {
            set(project, &format!("g/{label}/{axis}"), 0.07);
        }
    }
    lines.len()
}

fn explained(project: &Project, search: Search, count: usize) -> Arc<Found> {
    let options = options(4);
    let found = found(project, Search { options, ..search });
    assert_eq!(
        (found.observed(), found.patterns[0].factors.is_none()),
        (count, true)
    );
    let cost = found.candidates[0].cost;
    assert!(cost < 1.0e-2, "{cost}");
    found
}

#[test]
fn a_project_with_a_list_of_a_crystal_is_searched_from_it() {
    for (half, scales) in [(0.3, false), (0.0, true)] {
        let project = project(50);
        let count = list_of_a_crystal(&project, "pattern", "", half, scales);
        let needs = Search::default().needs_fit(&project.snapshot()).unwrap();
        assert!(!needs);
        let found = explained(&project, Search::default(), count);
        let solved = found.candidates[0].solved.clone();
        project.execute(Command::TakeSolution(solved)).unwrap();
        let left = unexplained(&project);
        assert!(left < 1.0e-3, "{left}");
    }
}

#[test]
fn equal_intensities_count_alike_whatever_their_errors() {
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR"));
    let ends = |project: &Project, file: Option<&Path>, equal: bool| {
        let search = Search {
            intensities: file.map(Into::into),
            overlap: Overlap {
                equal,
                ..Overlap::default()
            },
            options: options(1),
            ..Search::default()
        };
        found(project, search).candidates[0].solved.values.clone()
    };
    let values = |i: i32| f64::from(i * 7 % 11 + 1);
    let hkl = |i: i32| [i / 9, i / 3 % 3, i % 3 + 1];

    let own = |name: &str, sigma: fn(i32) -> f64| {
        let project = project(50);
        let path = dir.join(name);
        let line = |i| {
            let [h, k, l] = hkl(i);
            format!("{h} {k} {l} {} {}\n", values(i), sigma(i))
        };
        std::fs::write(&path, (0..27).map(line).collect::<String>()).unwrap();
        let list = Command::LoadIntensityList {
            pattern: "pattern".into(),
            path,
            list: ListFile::new(IntensityFormat::Columns),
            wavelength: None,
        };
        project.execute(list).unwrap();
        project
    };
    let [even, uneven] = [
        own("search-even.hkl", |_| 1.0),
        own("search-uneven.hkl", |i| 0.01 + f64::from(i)),
    ];
    assert_eq!(ends(&even, None, true), ends(&uneven, None, true));
    assert_ne!(ends(&even, None, false), ends(&uneven, None, false));

    let file = |name: &str, sigma: fn(i32) -> f64| {
        let path = dir.join(name);
        let line = |i| {
            let [h, k, l] = hkl(i);
            format!("{h:4}{k:4}{l:4}{:12.3}{:12.3}\n", values(i), sigma(i))
        };
        let lines: String = (0..27).map(line).collect();
        std::fs::write(&path, format!("made up\n(3i4,2f12.3)\n1.0 0 0\n{lines}")).unwrap();
        path
    };
    let project = unsolved();
    let [even, uneven] = [
        file("search-even.int", |_| 1.0),
        file("search-uneven.int", |i| 0.01 + f64::from(i)),
    ];
    let ends = |path: &Path, equal| ends(&project, Some(path), equal);
    assert_eq!(ends(&even, true), ends(&uneven, true));
    assert_ne!(ends(&even, false), ends(&uneven, false));
}

#[test]
fn a_list_of_a_white_beam_is_searched_with_its_transmission() {
    let project = project(50);
    let path = Path::new(env!("CARGO_TARGET_TMPDIR")).join("search-white.hkl");
    let rows: Vec<_> = (0..64)
        .map(|i| {
            let transmission = [0.9, 0.3, 0.6][i % 3];
            ([i / 16, i / 4 % 4, i % 4 + 1], transmission)
        })
        .collect();
    let load = |values: &[f64]| {
        let mut text = "t\n(3i4,2f12.4,i3,4f9.4)\n0\n".to_owned();
        for (([h, k, l], transmission), value) in rows.iter().zip(values) {
            text += &format!("{h:4}{k:4}{l:4}{value:12.4}{:12.4}{:3}", 1.0, 1);
            text += &format!("{:9.4}{:9.4}{transmission:9.4}{:9.4}\n", 1.2, 40.0, 0.1);
        }
        std::fs::write(&path, text).unwrap();
        let list = Command::LoadIntensityList {
            pattern: "pattern".into(),
            path: path.clone(),
            list: ListFile {
                transmission: true,
                ..ListFile::new(IntensityFormat::White)
            },
            wavelength: None,
        };
        project.execute(list).unwrap();
    };
    load(&vec![1.0; rows.len()]);
    set(&project, "g/scale", 1.0);
    let now = project.snapshot();
    let values = hrpd_engine::calculate_all(&*now.experiment, &now.params).unwrap();
    load(&values[0].calculated);
    for (label, _) in TRUTH {
        for axis in ["x", "y", "z"] {
            set(&project, &format!("g/{label}/{axis}"), 0.07);
        }
    }
    explained(&project, Search::default(), rows.len());
}

#[test]
fn a_list_beside_a_pattern_is_searched_and_the_pattern_is_not() {
    let member = |name: &str| Member {
        name: name.into(),
        weight: 1.0,
        setup: Setup {
            weighting: Some(Weighting::Sqrt),
            ..setup(50)
        },
    };
    let project = Project::new(Experiment {
        patterns: vec![member("angles"), member("crystal")],
        restraints: Vec::new(),
        restraints_by_chi2: false,
        bodies: Vec::new(),
    })
    .unwrap();
    let count = list_of_a_crystal(&project, "crystal", "crystal/", 0.0, false);
    let of = |pattern: &str| Search {
        pattern: Some(pattern.into()),
        ..Search::default()
    };
    explained(&project, of("crystal"), count);
    let found = found(&project, of("angles"));
    let fit = found.patterns[0].factors.as_ref().unwrap();
    assert!(fit.unexplained < 0.01, "{fit:?}");
}

#[test]
fn a_powder_and_a_crystal_are_searched_for_one_structure() {
    let member = |name: &str| Member {
        name: name.into(),
        weight: 1.0,
        setup: Setup {
            weighting: Some(Weighting::Sqrt),
            ..setup(50)
        },
    };
    let project = Project::new(Experiment {
        patterns: vec![member("angles"), member("crystal"), member("again")],
        restraints: Vec::new(),
        restraints_by_chi2: false,
        bodies: Vec::new(),
    })
    .unwrap();
    let count = list_of_a_crystal(&project, "crystal", "crystal/", 0.0, false);
    let a = project.snapshot().params["g/a"].value;
    let all = project.snapshot().params.clone();
    for (name, _) in all.iter().filter(|(name, _)| name.ends_with("/zero")) {
        set(&project, name, 0.01);
        free(&project, name);
    }
    for (label, _) in TRUTH {
        for axis in ["x", "y", "z"] {
            set(&project, &format!("g/{label}/{axis}"), 0.21);
        }
    }
    // Only the powder that the fit is to be of has a cell of its own.
    set(&project, "again/g/a", a + 0.002);
    free(&project, "again/g/a");
    let of = |first: &str, second: Beside| Search {
        pattern: Some(first.into()),
        beside: vec![second],
        options: options(4),
        ..Search::default()
    };
    let lost = project.snapshot().params.clone();
    let profile = |name: &str| Beside {
        profile: true,
        weight: 0.5,
        ..Beside::new(name)
    };
    for (search, order) in [
        (of("angles", Beside::new("crystal")), ["angles", "crystal"]),
        (of("crystal", profile("angles")), ["crystal", "angles"]),
        (of("again", Beside::new("crystal")), ["again", "crystal"]),
    ] {
        assert!(search.needs_fit(&project.snapshot()).unwrap());
        let found = found(&project, search);
        let told: Vec<&str> = found.patterns.iter().map(|own| &*own.pattern).collect();
        assert_eq!(told, order);
        for own in &found.patterns {
            let of_list = own.pattern == "crystal";
            assert_eq!(own.factors.is_none(), of_list);
            assert!(!of_list || own.observed == count);
        }
        let best = &found.candidates[0];
        // A Le Bail fit shares out what overlaps, so that the powder never agrees fully.
        let misfits = &found.runs[best.runs[0]].misfits;
        let of_crystal = order.iter().position(|name| *name == "crystal").unwrap();
        assert!(misfits[of_crystal] < 5.0e-3, "{order:?}: {misfits:?}");
        assert!(misfits[1 - of_crystal] < 4.0e-2, "{order:?}: {misfits:?}");
        // Both parts of the one fit give their zero, by the names of the project.
        for (name, start) in [("angles/zero", 0.0), ("again/zero", 0.0), ("again/g/a", a)] {
            let fitted = best.solved.values[name];
            assert!((fitted - start).abs() < 1.0e-3, "{name}: {fitted}");
        }
        project
            .execute(Command::TakeSolution(best.solved.clone()))
            .unwrap();
        for (name, own) in &lost {
            if name.starts_with("g/") && ["x", "y", "z"].contains(&&name[name.len() - 1..]) {
                set(&project, name, own.value);
            }
        }
    }

    // Beside a fit of one pattern alone, whose parameters have other names.
    let two = Project::new(Experiment {
        patterns: vec![member("angles"), member("crystal")],
        restraints: Vec::new(),
        restraints_by_chi2: false,
        bodies: Vec::new(),
    })
    .unwrap();
    list_of_a_crystal(&two, "crystal", "crystal/", 0.0, false);
    set(&two, "angles/zero", 0.01);
    free(&two, "angles/zero");
    set(&two, "angles/g/a", a + 0.002);
    free(&two, "angles/g/a");
    let found = self::found(&two, of("angles", Beside::new("crystal")));
    let values = &found.candidates[0].solved.values;
    assert!(values["angles/zero"].abs() < 1.0e-3, "{values:?}");
    assert!((values["angles/g/a"] - a).abs() < 1.0e-3, "{values:?}");
    assert!(found.candidates[0].cost < 2.0e-2);
}

#[test]
fn patterns_that_say_nothing_of_the_structure_are_refused() {
    let member = |name: &str| Member {
        name: name.into(),
        weight: 1.0,
        setup: setup(1),
    };
    let project = Project::new(Experiment {
        patterns: vec![member("one"), member("two")],
        restraints: Vec::new(),
        restraints_by_chi2: false,
        bodies: Vec::new(),
    })
    .unwrap();
    let refused = |pattern: Option<&str>, beside: Vec<Beside>, reason: &str| {
        let search = Search {
            pattern: pattern.map(Into::into),
            beside,
            ..Search::default()
        };
        let error = start(&project, search).unwrap_err().to_string();
        assert!(error.contains(reason), "{error}");
    };
    let one = Some("one");
    let two = || Beside::new("two");
    refused(
        None,
        vec![two()],
        "name the pattern of the search, and in `beside`",
    );
    refused(one, vec![Beside::new("three")], "no pattern is named three");
    refused(one, vec![Beside::new("one")], "one is twice in one search");
    refused(one, vec![two(), two()], "two is twice in one search");
    for weight in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        let own = Beside { weight, ..two() };
        refused(one, vec![own], "the weight of two is a number above 0");
    }
    let own = Beside {
        points: Some("points".into()),
        ..two()
    };
    refused(one, vec![own], "two: `points` counts the reflections");
}

#[test]
fn a_list_of_a_powder_is_refused_with_what_to_do() {
    let project = project(1);
    let path = Path::new(env!("CARGO_TARGET_TMPDIR")).join("search-powder.hkl");
    std::fs::write(&path, "1 0 1 25 1\n0 2 1 36 2\n").unwrap();
    let list = Command::LoadIntensityList {
        pattern: "pattern".into(),
        path,
        list: ListFile {
            kind: Some(ListKind::Powder),
            ..ListFile::new(IntensityFormat::Columns)
        },
        wavelength: None,
    };
    project.execute(list).unwrap();
    let error = start(&project, Search::default()).unwrap_err().to_string();
    assert!(error.contains("name a file in `intensities`"), "{error}");
}

#[test]
fn a_refinement_of_nothing_but_zeros_is_refused() {
    let mut experiment = (*project(1).snapshot().experiment).clone();
    let blank = &mut experiment.patterns[0];
    std::sync::Arc::make_mut(&mut blank.setup.data)
        .intensity
        .fill(0.0);
    let project = Project::new(experiment).unwrap();
    let method = Method::Rietveld;
    let error = project.execute(Command::Refine { method }).unwrap_err();
    assert!(error.to_string().contains("load its data file first"));
    let path = Path::new(env!("CARGO_TARGET_TMPDIR")).join("zeros.json");
    project.execute(Command::Save { path }).unwrap();
    (project.execute(Command::Calculate { revision: None })).unwrap();
}

#[test]
fn without_data_a_list_is_searched_and_the_rest_is_refused() {
    let bare = Project::without_data((*project(1).snapshot().experiment).clone()).unwrap();
    let path = Path::new(env!("CARGO_TARGET_TMPDIR")).join("search-bare.hkl");
    std::fs::write(&path, "1 0 1 25 1\n0 2 1 36 2\n1 1 1 9 1\n").unwrap();
    let before = bare.snapshot();
    assert!(!before.has_data() && before.measured("pattern").is_none());

    let commands = [
        Command::Calculate { revision: None },
        Command::Refine {
            method: Method::Rietveld,
        },
        Command::Save {
            path: path.with_extension("json"),
        },
        Command::SetExcluded {
            pattern: "pattern".into(),
            regions: vec![[20.0, 30.0]],
        },
        Command::LoadIntensityList {
            pattern: "pattern".into(),
            path: path.clone(),
            list: ListFile::new(IntensityFormat::Columns),
            wavelength: None,
        },
    ];
    for command in commands {
        let what = format!("{command:?}");
        let error = bare.execute(command).unwrap_err().to_string();
        assert!(
            error.contains("there are none: add [data]"),
            "{what}: {error}"
        );
    }
    let error = start(&bare, Search::default()).unwrap_err().to_string();
    assert!(error.contains("a search without a list"), "{error}");
    assert!(!path.with_extension("json").exists());
    assert!(Arc::ptr_eq(&bare.snapshot(), &before));

    let few = path.with_file_name("search-bare.int");
    let text = "made up\n(3i4,2f8.2)\n1.0 0 0\n   1   0   1   25.00    1.00\n   \
                0   2   1   36.00    1.00\n   1   1   1    9.00    1.00\n";
    std::fs::write(&few, text).unwrap();
    let search = Search {
        intensities: Some(few),
        options: options(1),
        ..Search::default()
    };
    let solved = found(&bare, search).candidates[0].solved.clone();
    bare.execute(Command::TakeSolution(solved)).unwrap();
    let taken = bare.snapshot();
    assert_ne!(taken.params, before.params);
    assert!(!taken.has_data());
}

#[test]
fn a_list_with_partial_structure_factors_is_refused_with_what_to_do() {
    let project = project(1);
    let path = Path::new(env!("CARGO_TARGET_TMPDIR")).join("search-partial.int");
    let text = "made up\n(3i4,2f8.2,2f8.3)\n1 0 0\n   \
                1   0   1   25.00    1.00   0.500  -0.250\n   \
                0   2   1   36.00    1.00   0.000   0.000\n";
    std::fs::write(&path, text).unwrap();
    let load = |partial| Command::LoadIntensityList {
        pattern: "pattern".into(),
        path: path.clone(),
        list: ListFile {
            partial,
            ..ListFile::new(IntensityFormat::Fullprof)
        },
        wavelength: None,
    };
    project.execute(load(Some(1.0))).unwrap();
    let job = start(&project, Search::default()).unwrap();
    let End::Failed(error) = job.wait().end.unwrap() else {
        panic!("searched");
    };
    assert!(error.contains("partial structure factors"), "{error}");
    assert!(error.contains("name a file in `intensities`"), "{error}");

    project.execute(load(None)).unwrap();
    let search = Search {
        options: options(1),
        ..Search::default()
    };
    assert_eq!(found(&project, search).observed(), 2);
}

#[test]
fn a_history_has_data_throughout_or_nowhere() {
    let full = project(1);
    let without = || Project::without_data((*full.snapshot().experiment).clone()).unwrap();
    let import =
        |into: &Project, other: &Project| into.import(Caller::default(), "a.pcr".into(), other);
    let path = Path::new(env!("CARGO_TARGET_TMPDIR")).join("search-imported.json");
    let save = |project: &Project| project.execute(Command::Save { path: path.clone() });
    let bare = without();
    for (into, other) in [(&bare, &full), (&full, &bare)] {
        let before = into.snapshot();
        let error = import(into, other).unwrap_err().to_string();
        assert!(
            error.contains("import into an empty or a saved project"),
            "{error}"
        );
        assert!(Arc::ptr_eq(&into.snapshot(), &before));
    }

    import(&bare, &without()).unwrap();
    let _ = std::fs::remove_file(&path);
    assert!(save(&bare).is_err() && !path.exists());

    let empty = Project::new(Experiment {
        patterns: Vec::new(),
        restraints: Vec::new(),
        restraints_by_chi2: false,
        bodies: Vec::new(),
    });
    for into in [empty.unwrap(), full] {
        import(&into, &project(2)).unwrap();
        save(&into).unwrap();
        let again = Project::open(&path).unwrap();
        let history = |of: &Project| match of.execute(Command::History).unwrap() {
            Reply::History(history) => history,
            _ => panic!(),
        };
        let (kept, had) = (history(&again), history(&into));
        assert_eq!(kept.len(), had.len());
        for (kept, had) in kept.iter().zip(&had) {
            assert_eq!(kept.params, had.params);
            assert_eq!(kept.measured("pattern"), had.measured("pattern"));
        }
    }
}

#[test]
fn a_structure_is_found_from_the_whole_profile() {
    let project = unsolved();
    set(&project, "g/scale", 0.01);
    let whole = Search {
        profile: true,
        options: options(6),
        ..Search::default()
    };
    let found = found(&project, whole.clone());
    let best = &found.candidates[0];
    assert!(best.runs.len() >= 4, "{found:?}");
    assert!(best.cost < 1.0e-3, "{}", best.cost);
    let taken = Command::TakeSolution(best.solved.clone());
    project.execute(taken).unwrap();
    let left = unexplained(&project);
    assert!(left < 0.01, "{left}");

    let overlap = Overlap {
        within: 0.5,
        ..Overlap::default()
    };
    let other = Search {
        overlap,
        ..whole.clone()
    };
    let listed = Search {
        intensities: Some("few.int".into()),
        ..whole
    };
    for (search, reason) in [(other, "no use for"), (listed, "has no profile")] {
        let error = start(&project, search).unwrap_err().to_string();
        assert!(error.contains(reason), "{error}");
    }
}

/// The atoms as they are, in the search that `change` makes of one step of nothing.
fn as_they_are(project: &Project, change: impl Fn(&mut Search)) -> Arc<Found> {
    let mut search = Search {
        options: Options {
            runs: 1,
            cycles: 1,
            temperatures: 1,
            first_temperature: Some(0.0),
            start: Start::Present,
            ..Options::default()
        },
        ..Search::default()
    };
    change(&mut search);
    found(project, search)
}

fn put_right(project: &Project) {
    for (label, xyz) in TRUTH {
        for (axis, value) in ["x", "y", "z"].into_iter().zip(xyz) {
            set(project, &format!("g/{label}/{axis}"), value);
        }
    }
}

#[test]
fn the_scale_of_the_project_is_kept_for_lists_and_for_a_fit() {
    for (half, scales) in [(0.3, false), (0.0, true)] {
        let project = project(50);
        list_of_a_crystal(&project, "pattern", "", half, scales);
        put_right(&project);
        let now = project.snapshot();
        let made = hrpd_engine::calculate_all(&*now.experiment, &now.params).unwrap();
        let data = &now.experiment.patterns[0].setup.data.intensity;
        let by = data.iter().sum::<f64>() / made[0].calculated.iter().sum::<f64>();
        for name in ["g/scale", "g/scale2"] {
            if let Some(own) = now.params.get(name) {
                set(&project, name, by * own.value);
            }
        }
        for cost in [Cost::Squares, Cost::Absolute] {
            let kept = |search: &mut Search| {
                search.scale = Some(Scale::Kept);
                search.cost = Some(cost);
            };
            let there = as_they_are(&project, kept).candidates[0].cost;
            assert!(there < 1.0e-3, "{there} {scales} {cost:?}");
        }
        let first = project.snapshot().params["g/scale"].value;
        set(&project, "g/scale", 2.0 * first);
        if scales {
            let second = project.snapshot().params["g/scale2"].value;
            set(&project, "g/scale2", 2.0 * second);
        }
        let far = as_they_are(&project, |search| search.scale = Some(Scale::Kept));
        assert!(far.candidates[0].cost > 0.1);
        let fitted = as_they_are(&project, |search| search.scale = Some(Scale::Fitted));
        assert!(fitted.candidates[0].cost < 1.0e-3);
    }

    let project = project(50);
    project.execute(sqrt()).unwrap();
    let (name, state) = ("g/scale".into(), State::Fixed);
    project.execute(Command::SetState { name, state }).unwrap();
    let true_scale = project.snapshot().params["g/scale"].value;
    let at = |by: f64| {
        set(&project, "g/scale", by * true_scale);
        let found = as_they_are(&project, |search| search.scale = Some(Scale::Kept));
        found.candidates[0].cost
    };
    let [right, wrong] = [at(1.0), at(1.5)];
    assert!(right < 0.02 && wrong > 0.1, "{right} {wrong}");
}

#[test]
fn the_first_of_a_list_are_searched_and_sums_come_with_the_solution() {
    let project = project(50);
    let count = list_of_a_crystal(&project, "pattern", "", 0.0, false);
    let first = |n: usize| Overlap {
        first: std::num::NonZeroUsize::new(n),
        ..Overlap::default()
    };
    let all = as_they_are(&project, |search| search.overlap = first(count + 5));
    assert_eq!(all.observed(), count);

    // The lattice of the sums is that of the true structure.
    let held = HeldSum {
        sum: [("g/Pb1/x".to_owned(), 1.0), ("g/O1/x".to_owned(), 1.0)].into(),
        value: 0.75,
        sigma: 1.0e-3,
    };
    let search = Search {
        overlap: first(40),
        limits: [
            ("g/Pb1/x".to_owned(), [0.05, 0.25]),
            ("g/O1/x".to_owned(), [0.5, 0.7]),
        ]
        .into(),
        options: Options {
            contact_weight: 1.0,
            sums: vec![held],
            ..options(2)
        },
        ..Search::default()
    };
    let found = found(&project, search);
    assert_eq!(found.observed(), 40);
    let solved = found.candidates[0].solved.clone();
    let taken = |times: usize| {
        for _ in 0..times {
            let solved = solved.clone();
            project.execute(Command::TakeSolution(solved)).unwrap();
        }
        let now = project.snapshot();
        let sum = now.params["g/Pb1/x"].value + now.params["g/O1/x"].value;
        assert!((sum - 0.75).abs() < 5.0e-3, "{sum}");
        let kept = restraints(&project);
        assert_eq!(kept.len(), 1, "{kept:?}");
        assert!(matches!(&kept[0].quantity, Quantity::Sum(terms) if terms.len() == 2));
    };
    taken(1);
    taken(1);
}

#[test]
fn settings_that_say_nothing_are_refused() {
    let project = unsolved();
    let refused = |change: &dyn Fn(&mut Search)| {
        let mut search = Search::default();
        change(&mut search);
        start(&project, search).unwrap_err().to_string()
    };
    let absolute = refused(&|search| {
        search.profile = true;
        search.cost = Some(Cost::Absolute);
    });
    assert!(absolute.contains("compared by squares"), "{absolute}");
    let below = refused(&|search| search.options.first_temperature = Some(-1.0));
    assert!(below.contains("temperature"), "{below}");
    let twice = refused(&|search| {
        search.moments = Some(SearchMoments::default());
        search.scale = Some(Scale::Kept);
    });
    assert!(twice.contains("is in `moments`"), "{twice}");
}

#[test]
fn a_coordinate_that_a_pattern_has_of_its_own_is_refused() {
    let member = |name: &str| Member {
        name: name.into(),
        weight: 1.0,
        setup: setup(1),
    };
    let project = Project::new(Experiment {
        patterns: vec![member("one"), member("two")],
        restraints: Vec::new(),
        restraints_by_chi2: false,
        bodies: Vec::new(),
    })
    .unwrap();
    set(&project, "two/g/O1/x", 0.3);
    let of = |pattern: &str| Search {
        pattern: Some(pattern.into()),
        ..Search::default()
    };
    let error = start(&project, of("two")).unwrap_err().to_string();
    assert!(error.contains("share two/g/O1/x first"), "{error}");
    let job = start(&project, of("one")).unwrap();
    job.cancel();
    let _ = job.wait();
}
