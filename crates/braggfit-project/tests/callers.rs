//! Several callers of one project: who did what, and a change that comes too late.

mod common;
#[path = "../../braggfit-io/tests/support/scratch.rs"]
mod scratch;

use std::path::{Path, PathBuf};
use std::sync::{Arc, Barrier};

use braggfit_engine::{
    Background, BackgroundSpec, Debye, Line, Radiation, State, Status, TermSpec,
};
use braggfit_project::beside::{Seen, Target, model_set_since};
use braggfit_project::{
    Author, Caller, Command, End, Method, Origin, Project, ProjectError, RWP_FACTOR, Reply,
    Sequence, Start,
};

use common::{project, refine, setup, sqrt};

fn ai(base: u64) -> Caller {
    Caller {
        author: Author::Ai,
        base: Some(base),
        threads: 0,
    }
}

fn scale(value: f64) -> Command {
    Command::Set {
        name: "g/scale".into(),
        value,
    }
}

fn file(name: &str) -> PathBuf {
    let directory = scratch::folder().join("callers");
    std::fs::create_dir_all(&directory).unwrap();
    directory.join(name)
}

fn stale(result: Result<impl std::fmt::Debug, ProjectError>, base: u64, current: u64) {
    match result {
        Err(ProjectError::Stale {
            base: b,
            current: c,
        }) => assert_eq!((b, c), (base, current)),
        other => panic!("{other:?}"),
    }
}

#[test]
fn nothing_happens_on_a_base_that_is_not_current() {
    let project = project(50);
    let path = file("stale.json");
    project
        .execute(Command::Save { path: path.clone() })
        .unwrap();
    let now = project.snapshot().revision;
    let sequence = Sequence {
        method: Method::Rietveld,
        pattern: None,
        files: vec![path.clone()],
        others: Vec::new(),
        frames: None,
        start: Start::Last,
        rwp_factor: RWP_FACTOR,
        x_axis: None,
        table: None,
        cycles: false,
    };
    for base in [now - 1, now + 1] {
        for command in [
            scale(1.0),
            Command::Restore { revision: 0 },
            Command::Refine {
                method: Method::Rietveld,
            },
            Command::Sequence(sequence.clone()),
            Command::Open { path: path.clone() },
        ] {
            stale(project.execute_as(ai(base), command), base, now);
        }
        stale(
            project.take_over(ai(base), &project.clone(), true),
            base,
            now,
        );
        let other = Project::new(setup(5)).unwrap();
        stale(project.import(ai(base), path.clone(), &other), base, now);
    }
    assert_eq!(project.snapshot().revision, now);
    assert!(project.execute(Command::Job { id: 1 }).is_err(), "no job");
    project.execute_as(ai(now), scale(1.0)).unwrap();
}

#[test]
fn of_two_changes_of_one_revision_exactly_one_happens() {
    let project = project(50);
    for round in 0..200 {
        let base = project.snapshot().revision;
        let gate = Arc::new(Barrier::new(2));
        let callers = [1.0, 2.0].map(|value| {
            let (project, gate) = (project.clone(), Arc::clone(&gate));
            std::thread::spawn(move || {
                gate.wait();
                project.execute_as(ai(base), scale(value)).map(|_| value)
            })
        });
        let results = callers.map(|caller| caller.join().unwrap());
        let won: Vec<f64> = results.iter().flatten().copied().collect();
        assert_eq!(won.len(), 1, "round {round}: {results:?}");
        let now = project.snapshot();
        assert_eq!(
            (now.revision, now.params["g/scale"].value),
            (base + 1, won[0])
        );
        for lost in results.into_iter().filter(Result::is_err) {
            stale(lost, base, base + 1);
        }
    }
}

#[test]
fn of_several_changes_all_happen_or_none() {
    let project = project(50);
    let base = project.snapshot().revision;
    let unknown = Command::Set {
        name: "g/nothing".into(),
        value: 1.0,
    };
    assert!(project.change(ai(base), vec![scale(3.0), unknown]).is_err());
    assert!(
        project
            .change(ai(base), vec![scale(3.0), Command::History])
            .is_err()
    );
    assert_eq!(project.snapshot().revision, base);
    let last = project
        .change(ai(base), vec![scale(3.0), scale(4.0)])
        .unwrap();
    assert_eq!(
        (last.revision, last.params["g/scale"].value),
        (base + 2, 4.0)
    );
}

#[test]
fn each_snapshot_names_its_author_even_after_a_refinement_and_a_reload() {
    let project = project(50);
    let people = project.snapshot().revision;
    project.execute_as(ai(people), sqrt()).unwrap();
    let method = Method::Rietveld;
    let started = project.execute_as(ai(people + 1), Command::Refine { method });
    let Some(End::Refined {
        committed: Some(_), ..
    }) = started.unwrap().job().unwrap().wait().end
    else {
        panic!("not refined");
    };
    refine(&project, method);
    project.execute(scale(1.0)).unwrap();
    let path = file("authors.json");
    project
        .execute(Command::Save { path: path.clone() })
        .unwrap();
    for project in [project, Project::open(&path).unwrap()] {
        let Reply::History(history) = project.execute(Command::History).unwrap() else {
            unreachable!();
        };
        let authors: Vec<Author> = history.iter().map(|s| s.author).collect();
        let mut expected = vec![Author::Human; people as usize + 1];
        expected.extend([Author::Ai, Author::Ai, Author::Human, Author::Human]);
        assert_eq!(authors, expected);
    }
}

#[test]
fn an_open_project_has_the_numbers_of_its_file_and_refuses_those_of_another() {
    let project = project(50);
    project.execute(Command::Restore { revision: 1 }).unwrap();
    let path = file("numbers.json");
    project
        .execute(Command::Save { path: path.clone() })
        .unwrap();
    let old = project.snapshot();
    let base = old.revision;
    let open = || Command::Open { path: path.clone() };
    let before = project.seen_in(old.opening);
    before.execute_as(ai(base), open()).unwrap();
    let now = project.snapshot();
    assert_eq!((now.revision, &now.origin), (base, &old.origin));
    assert_ne!(now.opening, old.opening);
    let unknown = |done: Result<Reply, ProjectError>| matches!(done, Err(ProjectError::Replaced(n)) if n == base);
    assert!(unknown(before.execute_as(ai(base), scale(1.0))));
    assert!(unknown(before.execute_as(ai(base), open())));
    let refine = Command::Refine {
        method: Method::Rietveld,
    };
    assert!(unknown(before.execute_as(ai(base), refine)));
    let show = Command::Show {
        revision: Some(base),
    };
    assert!(unknown(before.execute(show.clone())));
    before.execute(Command::Show { revision: None }).unwrap();
    assert!(project.snapshot().revision == base, "nothing was changed");

    let after = project.seen_in(now.opening);
    after.execute(show).unwrap();
    after.execute_as(ai(base), scale(1.0)).unwrap();
    let next = project.snapshot();
    assert_eq!((next.revision, next.opening), (base + 1, now.opening));
    let again = file("numbers-again.json");
    after
        .execute(Command::Restore { revision: base })
        .and_then(|_| {
            project.execute(Command::Save {
                path: again.clone(),
            })
        })
        .unwrap();
    project.execute(Command::Open { path: again }).unwrap();
    let last = project.snapshot();
    assert_eq!(last.revision, base + 2);
    assert_eq!(
        last.origin,
        Origin::Changed(Command::Restore { revision: base })
    );
}

#[test]
fn a_refinement_is_not_that_of_the_same_number_in_another_project() {
    let project = project(50);
    let fixed = Command::SetState {
        name: "g/scale".into(),
        state: State::Fixed,
    };
    project.execute(sqrt()).unwrap();
    project.execute(fixed).unwrap();
    let refine = Command::Refine {
        method: Method::LeBail,
    };
    let path = file("before-the-fit.json");
    project
        .execute(Command::Save { path: path.clone() })
        .unwrap();
    let Reply::Started(job) = project.execute(refine).unwrap() else {
        unreachable!();
    };
    let _ = job.wait();
    let revision = project.snapshot().revision;
    assert!(project.refinement_of(revision).is_some());
    project.execute(Command::Open { path }).unwrap();
    project.execute(scale(1.0)).unwrap();
    assert_eq!(project.snapshot().revision, revision);
    assert!(project.refinement_of(revision).is_none());
}

#[test]
fn data_are_replaced_and_a_phase_is_added_with_the_rest_kept() {
    let project = project(50);
    project.execute(scale(1.7)).unwrap();
    let path = file("data.xye");
    std::fs::write(&path, "10 1 1\n20 2 1\n30 3 1\n40 4 1\n").unwrap();
    let load = |pattern: &str, min| Command::LoadData {
        pattern: pattern.into(),
        path: path.clone(),
        layout: None,
        frame: None,
        min,
        max: Some(35.0),
        time_of_flight: None,
    };
    assert!(project.execute(load("other", None)).is_err());
    let error = project.execute(load("pattern", Some(25.0))).unwrap_err();
    assert!(error.to_string().contains("no data in this range"));
    project.execute(load("pattern", Some(15.0))).unwrap();
    let now = project.snapshot();
    let data = &now.experiment.patterns[0].setup.data;
    assert_eq!(data.two_theta, [20.0, 30.0]);
    assert_eq!(now.params["g/scale"].value, 1.7);

    let cif =
        Path::new(env!("CARGO_MANIFEST_DIR")).join("../braggfit-engine/tests/data/general.cif");
    let add = |name: &str| Command::AddPhase {
        name: name.into(),
        path: cif.clone(),
    };
    assert!(project.execute(add("g")).is_err());
    project.execute(add("h")).unwrap();
    let after = project.snapshot();
    let scale = &after.params["h/scale"].state;
    assert!(matches!(scale, State::Free { .. }), "{scale:?}");
    assert!(now.params.iter().all(|(name, p)| after.params[name] == *p));
    assert_eq!(now.experiment.patterns[0].setup.phases.len(), 1);
}

#[test]
fn the_iteration_limit_and_the_radiation_are_changed_and_checked() {
    let project = project(1);
    project.execute(sqrt()).unwrap();
    project.execute(scale(1.0)).unwrap();
    let limit = |max_iterations| Command::SetMaxIterations {
        pattern: "pattern".into(),
        max_iterations,
    };
    let radiation = |radiation| Command::SetRadiation {
        pattern: "pattern".into(),
        radiation,
    };
    let x_ray = |polarization| radiation(Radiation::XRay { polarization });
    let before = project.snapshot().revision;
    for refused in [limit(0), x_ray(-0.1), x_ray(1.1), x_ray(f64::NAN)] {
        assert!(project.execute(refused).is_err());
    }
    assert_eq!(project.snapshot().revision, before);
    match refine(&project, Method::Rietveld) {
        End::Refined { outcome, committed } => {
            assert!(matches!(outcome.status, Status::NotConverged(_)));
            assert!(committed.is_none());
        }
        other => panic!("{other:?}"),
    }
    assert_eq!(project.job().unwrap().status().method, Method::Rietveld);
    project.execute(limit(50)).unwrap();
    assert!(matches!(
        refine(&project, Method::Rietveld),
        End::Refined {
            committed: Some(_),
            ..
        }
    ));
    let polarized = |project: &Project| {
        let snapshot = project.snapshot();
        braggfit_engine::calculate_all(&*snapshot.experiment, &snapshot.params).unwrap()[0]
            .calculated
            .clone()
    };
    let curve = polarized(&project);
    for accepted in [
        x_ray(0.0),
        x_ray(1.0),
        radiation(Radiation::Neutron),
        radiation(Radiation::Electron),
    ] {
        project.execute(accepted).unwrap();
        assert_ne!(polarized(&project), curve);
    }
}

#[test]
fn changed_lines_act_as_those_of_a_new_project() {
    let of = |lines: &[Line]| {
        let mut setup = setup(50);
        setup.lines = lines.to_vec();
        let debye = Debye::new(setup.wavelength(), &[1.6]).unwrap();
        setup.background_parts = vec![Arc::new(debye) as Arc<dyn Background>];
        let project = Project::new(setup).unwrap();
        project.execute(scale(2.0)).unwrap();
        let name = "pattern/background/debye1".into();
        project.execute(Command::Set { name, value: 9.0 }).unwrap();
        project
    };
    let curve = |project: &Project| {
        let snapshot = project.snapshot();
        let curves = braggfit_engine::calculate_all(&*snapshot.experiment, &snapshot.params);
        curves.unwrap()[0].calculated.clone()
    };
    let line = |wavelength, weight, width| Line {
        wavelength,
        weight,
        width,
    };
    let set = |lines: &[Line]| Command::SetLines {
        pattern: "pattern".into(),
        lines: lines.to_vec(),
    };
    let one = [Line::sharp(1.0)];
    let two = [line(1.02, 1.0, 0.0), line(1.0225, 0.5, 5.0e-4)];
    let project = of(&one);
    let start = project.snapshot();
    let first = curve(&project);

    project.execute(set(&two)).unwrap();
    let now = project.snapshot();
    assert_eq!(now.params, start.params);
    assert_eq!(curve(&project), curve(&of(&two)));
    assert_ne!(curve(&project), first);
    let parts = &now.experiment.patterns[0].setup.background_parts;
    assert!(matches!(
        parts[0].spec(),
        Some(BackgroundSpec::Debye { wavelength, .. }) if wavelength == 1.02
    ));

    let refinable = Command::SetTerms {
        pattern: "pattern".into(),
        terms: vec![TermSpec::Wavelength],
    };
    project.execute(refinable).unwrap();
    let state = State::Free {
        min: None,
        max: None,
    };
    let freed = Command::SetState {
        name: "pattern/wavelength".into(),
        state: state.clone(),
    };
    project.execute(freed).unwrap();
    project.execute(set(&one)).unwrap();
    let wavelength = &project.snapshot().params["pattern/wavelength"];
    assert_eq!((wavelength.value, &wavelength.state), (1.0, &state));
    project.execute(set(&two)).unwrap();
    let now = project.snapshot();

    for refused in [
        &[][..],
        &[Line::sharp(0.0)],
        &[Line::sharp(f64::INFINITY)],
        &[line(1.0, 0.0, 0.0)],
        &[line(1.0, f64::NAN, 0.0)],
        &[line(1.0, 1.0, -1.0e-4)],
        &[one[0], line(1.0, 1.0, f64::NAN)],
    ] {
        assert!(project.execute(set(refused)).is_err(), "{refused:?}");
    }
    assert_eq!(project.snapshot().revision, now.revision);

    let path = file("lines.json");
    project
        .execute(Command::Save { path: path.clone() })
        .unwrap();
    let opened = Project::open(&path).unwrap();
    assert_eq!(opened.snapshot().origin, now.origin);
    assert_eq!(curve(&opened), curve(&project));

    let revision = start.revision;
    project.execute(Command::Restore { revision }).unwrap();
    assert_eq!(curve(&project), first);
}

#[test]
fn every_change_and_the_end_of_a_job_are_announced() {
    let project = project(50);
    let changes = project.changes();
    let news = || std::iter::from_fn(|| changes.try_recv().ok()).count();
    assert!(project.job().is_none());
    project.execute(sqrt()).unwrap();
    project
        .change(ai(project.snapshot().revision), vec![scale(1.0)])
        .unwrap();
    assert_eq!(news(), 2);
    assert!(project.execute(scale(f64::NAN)).is_err());
    project.execute(Command::History).unwrap();
    assert_eq!(news(), 0);
    let revision = project.snapshot().revision;
    refine(&project, Method::Rietveld);
    for what in ["start", "snapshot", "end"] {
        let wait = changes.recv_timeout(std::time::Duration::from_secs(600));
        wait.unwrap_or_else(|error| panic!("{what}: {error}"));
    }
    assert_eq!(news(), 0);
    assert_eq!(project.snapshot().revision, revision + 1);
    let other = self::project(50);
    project.take_over(ai(revision + 1), &other, true).unwrap();
    assert_eq!(news(), 1);
    drop(project);
    assert!(changes.recv().is_err());
}

#[test]
fn an_ai_opens_another_project_only_when_nothing_is_lost() {
    let (project, other) = (project(50), self::project(60));
    let path = file("unsaved.json");
    let open = || Command::Open { path: path.clone() };
    let current = || project.snapshot().revision;
    project
        .execute(Command::Save { path: path.clone() })
        .unwrap();
    assert!(!project.unsaved());
    assert!(!Project::open(&path).unwrap().unsaved());
    project.execute(scale(2.0)).unwrap();
    assert!(project.unsaved());
    let revision = current();
    let refused = |result: Result<Reply, ProjectError>, attended: bool| match result {
        Err(ProjectError::Unsaved(r)) if !attended => assert_eq!(r, revision),
        Err(ProjectError::Attended(r)) if attended => assert_eq!(r, revision),
        other => panic!("{other:?}"),
    };
    let take = |discard| {
        let taken = project.take_over(ai(revision), &other, discard);
        taken.map(Reply::Snapshot)
    };
    refused(project.execute_as(ai(revision), open()), false);
    refused(take(false), false);
    project.attend();
    refused(project.execute_as(ai(revision), open()), true);
    refused(take(false), true);
    refused(take(true), true);
    assert_eq!(current(), revision);

    project
        .execute(Command::Save { path: path.clone() })
        .unwrap();
    assert!(!project.unsaved());
    take(false).unwrap();
    assert!(!project.unsaved());
    project.execute(scale(3.0)).unwrap();
    project.execute(open()).unwrap();
    assert!(!project.unsaved());

    let headless = self::project(50);
    headless.execute(scale(2.0)).unwrap();
    let base = headless.snapshot().revision;
    headless.take_over(ai(base), &other, true).unwrap();
}

#[test]
fn the_call_that_started_the_last_job_outlasts_questions_about_it() {
    let project = project(50);
    let ask = |times: usize| {
        for _ in 0..times {
            project.call_ended(project.called("job_status", ""), Ok(()));
        }
    };
    let jobs = || -> Vec<_> {
        let calls = project.beside().calls;
        calls.iter().filter_map(|call| call.job).collect()
    };
    for job in [1, 2] {
        let number = project.called("refine", "");
        project.call_started(number, job);
        project.call_ended(number, Ok(()));
    }
    ask(200);
    assert_eq!(jobs(), [2]);
    let calls = project.beside().calls;
    assert_eq!(calls.len(), 50);
    assert!(calls.iter().is_sorted_by_key(|call| call.number));
    assert_eq!(calls[1].number + 48, calls[49].number);
    project.call_started(project.called("refine", ""), 3);
    ask(1);
    assert_eq!(jobs(), [3]);
}

#[test]
fn what_changed_since_a_person_last_did_something_is_known() {
    let project = project(50);
    let since = || {
        let touched = project.beside().touched;
        let revision = Some(touched);
        let Reply::Snapshot(before) = project.execute(Command::Show { revision }).unwrap() else {
            panic!("no snapshot");
        };
        let now = project.snapshot();
        let names: Vec<String> = now.parameters_since(&before).into_iter().collect();
        let Reply::History(history) = project.execute(Command::History).unwrap() else {
            panic!("no history");
        };
        (names, model_set_since(&history, touched))
    };
    project.execute(sqrt()).unwrap();
    let base = || project.snapshot().revision;
    assert_eq!(since(), (vec![], false));
    let free = |name: &str| Command::SetState {
        name: name.into(),
        state: State::Free {
            min: None,
            max: None,
        },
    };
    project
        .change(ai(base()), vec![scale(7.0), free("g/scale")])
        .unwrap();
    assert_eq!(since(), (vec!["g/scale".into()], false));
    let request = Command::Refine {
        method: Method::Rietveld,
    };
    let started = project.execute_as(ai(base()), request).unwrap();
    let job = started.job().unwrap();
    assert_eq!(job.author(), Author::Ai);
    let end = job.wait().end;
    assert!(
        matches!(
            end,
            Some(End::Refined {
                committed: Some(_),
                ..
            })
        ),
        "{end:?}"
    );
    let both = || vec!["g/scale".into(), "pattern/background/0".into()];
    assert_eq!(since(), (both(), false));
    project
        .change(
            ai(base()),
            vec![Command::SetWeighting {
                pattern: "pattern".into(),
                weighting: braggfit_engine::Weighting::Unit,
            }],
        )
        .unwrap();
    assert_eq!(since(), (both(), true));

    let revision = project.beside().touched;
    project.execute(Command::Restore { revision }).unwrap();
    let axial = Command::SetAxial {
        pattern: "pattern".into(),
        axial: Some([0.01, 0.02]),
    };
    project.execute(axial).unwrap();
    let set = Command::Set {
        name: "pattern/S_L".into(),
        value: 0.03,
    };
    project.change(ai(base()), vec![set]).unwrap();
    assert_eq!(since(), (vec!["pattern/S_L".into()], false));
    project.execute(Command::Restore { revision }).unwrap();
    assert_eq!(project.beside().touched, base());
    assert_eq!(since(), (vec![], false));
}

#[test]
fn an_ai_that_may_only_read_changes_nothing_and_points() {
    let project = project(50);
    let base = project.snapshot().revision;
    project.set_read_only(true);
    let save = Command::Save {
        path: file("never.json"),
    };
    for command in [scale(2.0), Command::Undo, Command::Cancel { id: 1 }, save] {
        let refused = project.execute_as(ai(base), command);
        assert!(matches!(refused, Err(ProjectError::ReadOnly)));
    }
    assert!(!file("never.json").exists());
    let point = || Command::Point {
        target: Target::Parameter("g/scale".into()),
        words: "too low".into(),
    };
    assert!(project.execute_as(ai(base), point()).is_err());
    let seen = Seen {
        step: "Data".into(),
        pattern: None,
        range: None,
        parameter: None,
        notation: "names".into(),
    };
    project.execute(Command::Focus(seen)).unwrap();
    project.execute_as(ai(base), point()).unwrap();
    assert_eq!(project.beside().pointed.unwrap().words, "too low");
    assert_eq!(project.snapshot().revision, base);
    project.execute(scale(2.0)).unwrap();
}
