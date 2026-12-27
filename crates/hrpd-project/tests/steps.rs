//! One call is one step, and undo and redo move along the steps.

mod common;
#[path = "../../hrpd-io/tests/support/scratch.rs"]
mod scratch;

use std::path::PathBuf;
use std::sync::Arc;

use hrpd_engine::State;
use hrpd_project::steps::{Steps, last_freed, lineage, steps};
use hrpd_project::{Caller, Command, Method, Origin, Project, Reply, Snapshot};

use common::{project, refine, setup, sqrt};

fn set(name: &str, value: f64) -> Command {
    Command::Set {
        name: name.into(),
        value,
    }
}

fn free(name: &str) -> Command {
    Command::SetState {
        name: name.into(),
        state: State::Free {
            min: None,
            max: None,
        },
    }
}

fn new() -> Project {
    Project::new(setup(50)).unwrap()
}

fn history(project: &Project) -> Vec<Arc<Snapshot>> {
    match project.execute(Command::History).unwrap() {
        Reply::History(history) => history,
        other => panic!("{other:?}"),
    }
}

fn change(project: &Project, commands: &[Command]) -> u64 {
    let made = project.change(Caller::default(), commands.to_vec());
    made.unwrap().revision
}

/// What `command` made current, as the revision whose state it is.
fn went(project: &Project, command: Command) -> u64 {
    project.execute(command).unwrap();
    let now = project.snapshot();
    let to = now.origin.back_to().unwrap();
    let history = history(project);
    let then = history.iter().find(|s| s.revision == to).unwrap();
    assert_eq!(now.params, then.params);
    assert!(Arc::ptr_eq(&now.experiment, &then.experiment));
    assert_eq!(now.fit.is_some(), then.fit.is_some());
    to
}

fn refused(project: &Project, command: Command, reason: &str) {
    let before = project.snapshot();
    let error = project.execute(command).unwrap_err().to_string();
    assert_eq!(error, reason);
    assert!(Arc::ptr_eq(&before, &project.snapshot()));
}

#[test]
fn changes_made_together_are_undone_together() {
    let project = new();
    let start = project.snapshot();
    let three = [set("g/scale", 2.0), free("g/scale"), sqrt()];
    let last = change(&project, &three);
    assert_eq!(last, start.revision + 3);
    let marks: Vec<bool> = history(&project).iter().map(|s| s.same_step).collect();
    assert_eq!(marks, [false, false, true, true]);
    assert_eq!(went(&project, Command::Undo), start.revision);
    refused(&project, Command::Undo, "there is nothing to undo");
    assert_eq!(went(&project, Command::Redo), last);
    refused(&project, Command::Redo, "there is nothing to redo");
}

#[test]
fn undo_goes_on_to_the_start_and_a_change_ends_the_way_forward() {
    let project = new();
    let a = change(&project, &[set("g/scale", 2.0)]);
    let b = change(&project, &[set("g/scale", 3.0)]);
    assert_eq!(went(&project, Command::Undo), a);
    assert_eq!(went(&project, Command::Undo), 0);
    assert_eq!(went(&project, Command::Redo), a);
    assert_eq!(went(&project, Command::Redo), b);
    assert_eq!(went(&project, Command::Undo), a);
    let c = change(&project, &[set("g/scale", 4.0)]);
    refused(&project, Command::Redo, "there is nothing to redo");
    assert_eq!(went(&project, Command::Undo), a);
    assert_eq!(went(&project, Command::Undo), 0);
    assert_eq!(went(&project, Command::Redo), a);
    assert_eq!(went(&project, Command::Redo), c);
}

#[test]
fn going_back_to_a_snapshot_is_a_step_of_its_own() {
    let project = new();
    change(&project, &[set("g/scale", 2.0)]);
    let b = change(&project, &[set("g/scale", 3.0)]);
    let back = change(&project, &[Command::Restore { revision: 0 }]);
    assert_eq!(went(&project, Command::Undo), b);
    assert_eq!(went(&project, Command::Redo), back);
}

#[test]
fn an_undone_refinement_does_not_lead_to_the_state_before_it() {
    let project = project(50);
    let freed = change(&project, &[free("g/scale"), sqrt()]);
    refine(&project, Method::Rietveld);
    let refined = project.snapshot();
    assert!(matches!(refined.origin, Origin::Refined { .. }));
    let all = [0, 1, 2, 3, 4, 5];
    assert_eq!((freed, refined.revision), (4, 5));
    let line = |project: &Project| -> Vec<u64> {
        let history = history(project);
        lineage(&history).iter().rev().map(|s| s.revision).collect()
    };
    assert_eq!(line(&project), all);
    assert_eq!(went(&project, Command::Undo), freed);
    assert_eq!(line(&project), all[..5]);
    assert_eq!(went(&project, Command::Redo), refined.revision);
    assert_eq!(line(&project), all);
}

#[test]
fn the_last_freed_are_those_of_the_last_step_that_freed_any() {
    let project = new();
    let names: Vec<String> = project.snapshot().params.keys().cloned().collect();
    let [a, b, c] = [&names[0], &names[1], &names[2]];
    let fixed = |name: &str| Command::SetState {
        name: name.into(),
        state: State::Fixed,
    };
    change(&project, &[fixed(a), fixed(b), fixed(c)]);
    change(&project, &[free(a)]);
    change(&project, &[free(b), set(a, 1.5), free(c)]);
    let freed = || last_freed(&history(&project));
    assert_eq!(freed(), [b.clone(), c.clone()]);
    change(&project, &[fixed(b)]);
    assert_eq!(freed(), std::slice::from_ref(c));
    change(&project, &[fixed(c)]);
    assert_eq!(freed(), std::slice::from_ref(a));
}

#[test]
fn a_file_keeps_the_steps() {
    let directory = scratch::folder().join("steps");
    std::fs::create_dir_all(&directory).unwrap();
    let project = new();
    change(&project, &[free("g/scale"), sqrt()]);
    let b = change(&project, &[set("g/scale", 3.0), set("g/scale", 4.0)]);
    went(&project, Command::Undo);
    let expected = Steps {
        at: 2,
        undo: Some(0),
        redo: Some(b),
    };
    assert_eq!(steps(&history(&project)), expected);
    for name in ["steps.json", "steps.h5"] {
        let path: PathBuf = directory.join(name);
        project
            .execute(Command::Save { path: path.clone() })
            .unwrap();
        let opened = Project::open(&path).unwrap();
        assert_eq!(steps(&history(&opened)), expected);
        // A project that already has a history gives the snapshots of the file its own numbers.
        project.execute(Command::Open { path }).unwrap();
        let first = history(&project)[0].revision;
        assert!(first > 0);
        assert_eq!(went(&project, Command::Redo), first + b);
        let open = Command::Open {
            path: directory.join("steps.json"),
        };
        project.execute(open).unwrap();
    }
    if let Some(to) = std::env::var_os("HRPD_TEST_KEEP") {
        std::fs::copy(directory.join("steps.json"), to).unwrap();
    }
}
