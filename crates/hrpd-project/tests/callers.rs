//! Several callers of one project: who did what, and a change that comes too late.

mod common;

use std::path::{Path, PathBuf};
use std::sync::{Arc, Barrier};

use hrpd_engine::State;
use hrpd_project::{
    Author, Caller, Command, End, Method, Origin, Project, ProjectError, Reply, Sequence, Start,
};

use common::{project, refine, setup, sqrt};

fn ai(base: u64) -> Caller {
    Caller {
        author: Author::Ai,
        base: Some(base),
    }
}

fn scale(value: f64) -> Command {
    Command::Set {
        name: "g/scale".into(),
        value,
    }
}

fn file(name: &str) -> PathBuf {
    let directory = Path::new(env!("CARGO_TARGET_TMPDIR")).join("callers");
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
        start: Start::Last,
        table: None,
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
        stale(project.take_over(ai(base), &project.clone()), base, now);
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
fn a_revision_number_is_not_given_again_after_an_open() {
    let project = project(50);
    project.execute(Command::Restore { revision: 1 }).unwrap();
    let path = file("numbers.json");
    project
        .execute(Command::Save { path: path.clone() })
        .unwrap();
    let old = project.snapshot().revision;
    project
        .execute_as(ai(old), Command::Open { path: path.clone() })
        .unwrap();
    let now = project.snapshot();
    assert_eq!(now.revision, 2 * old + 1);
    let first = old + 1;
    assert_eq!(
        now.origin,
        Origin::Changed(Command::Restore {
            revision: first + 1
        })
    );
    stale(project.execute_as(ai(old), scale(1.0)), old, now.revision);
    assert!(matches!(
        project.execute(Command::Restore { revision: old }),
        Err(ProjectError::NoRevision(_))
    ));
    let again = file("numbers-again.json");
    project
        .execute(Command::Save {
            path: again.clone(),
        })
        .unwrap();
    let [a, b] = [path, again].map(|path| std::fs::read(path).unwrap());
    assert!(a == b, "a file counts from 0 whatever the project did");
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
        min,
        max: Some(35.0),
    };
    assert!(project.execute(load("other", None)).is_err());
    let error = project.execute(load("pattern", Some(25.0))).unwrap_err();
    assert!(error.to_string().contains("no data in this 2θ range"));
    project.execute(load("pattern", Some(15.0))).unwrap();
    let now = project.snapshot();
    let data = &now.experiment.patterns[0].setup.data;
    assert_eq!(data.two_theta, [20.0, 30.0]);
    assert_eq!(now.params["g/scale"].value, 1.7);

    let cif = Path::new(env!("CARGO_MANIFEST_DIR")).join("../hrpd-engine/tests/data/general.cif");
    let add = |name: &str| Command::AddPhase {
        name: name.into(),
        path: cif.clone(),
    };
    assert!(project.execute(add("g")).is_err());
    project.execute(add("h")).unwrap();
    let after = project.snapshot();
    assert_eq!(after.params["h/scale"].state, State::Fixed);
    assert!(now.params.iter().all(|(name, p)| after.params[name] == *p));
    assert_eq!(now.experiment.patterns[0].setup.phases.len(), 1);
}
