//! A second project whose snapshots have the numbers of those of the first.

use std::path::{Path, PathBuf};

use braggfit::engine::State;
use braggfit::gui::session::{Action, Session, SnapshotId, Subject};
use braggfit::project::{Author, Command, Method, Project};
use egui_kittest::kittest::Queryable as _;
use serde_json::{Value, json};

use crate::common::{Client, filled, folder, save, setup, until};
use crate::screen::{SIZES, Screen};

/// Freed, moved and refined, which makes three snapshots after the start.
fn first(folder: &Path) -> PathBuf {
    let mut project = Project::new(filled(setup(1500, 1.0))).unwrap();
    let free = State::Free {
        min: None,
        max: None,
    };
    let name = String::from("g/scale");
    project
        .execute(Command::SetState { name, state: free })
        .unwrap();
    put(&mut project, "g/scale", 1.3);
    let method = Method::Rietveld;
    project.execute(Command::Refine { method }).unwrap();
    let _ = project.job().unwrap().wait();
    saved(&project, folder.join("first.h5"))
}

/// As many changes, none of them a refinement.
fn second(folder: &Path, changes: u64) -> PathBuf {
    let mut project = Project::new(filled(setup(1200, 1.0))).unwrap();
    for change in 1..=changes {
        put(&mut project, "g/a", 6.0 + 0.01 * change as f64);
    }
    saved(&project, folder.join("second.h5"))
}

fn put(project: &mut Project, name: &str, value: f64) {
    let name = name.into();
    project.execute(Command::Set { name, value }).unwrap();
}

fn saved(project: &Project, path: PathBuf) -> PathBuf {
    save(project, &path);
    path
}

fn a(session: &Session) -> f64 {
    session.view().snapshot.params["g/a"].value
}

fn change(value: f64) -> Action {
    let name = "g/a".into();
    Action::Change(vec![Command::Set { name, value }])
}

/// What shows the first project before the second is opened.
fn looked_at(screen: &mut Screen) -> SnapshotId {
    let geometry = Action::Geometry { reach: 3.0 };
    let now = screen.session().view().now();
    screen.session().send(geometry, now, Subject::Window);
    screen.until("distances", |s| s.session().place().geometry.is_some());
    screen.click("All parameters");
    screen.drawer("History");
    screen.settle();
    screen.click("snapshot 1");
    screen.click("Overlay");
    screen.settle();
    assert!(screen.sees("Snapshot 1"));
    assert!(screen.harness.state().plot.other.is_some());
    now
}

/// Nothing in the window is of the first project, whose last snapshot was `old`.
fn all_of_the_second(screen: &mut Screen, old: SnapshotId) {
    screen.settle();
    let view = screen.session().view().clone();
    let now = view.now();
    assert_eq!(now.revision, old.revision, "the numbers do not coincide");
    assert_ne!(now, old);

    let plot = &screen.harness.state().plot;
    assert_eq!(plot.data.two_theta.len(), 1200);
    assert!(plot.other.is_none() && plot.no_other.is_none());
    assert!(!screen.sees("End the overlay"));
    assert!(screen.sees(&format!("Snapshot {}", now.revision)));
    assert!(screen.session().place().geometry.is_none());
    let shown = a(screen.session()).to_string();
    screen.typed("filter", "g/a");
    screen.settle();
    let field = screen.node("g/a value").value();
    assert_eq!(field.as_deref(), Some(shown.as_str()));
    assert_eq!(view.lines.len() as u64, now.revision + 1);
    assert!(view.refinement.is_none());
    screen.drawer("Result");
    screen.settle();
    assert!(screen.sees("Nothing was refined yet."));
}

/// Nothing named in the first project reaches the second or the file of the first.
fn refuses_the_first(screen: &mut Screen, old: SnapshotId, file: &Path) {
    let kept = std::fs::read(file).unwrap();
    let before = screen.session().view().now();
    let back = Action::Change(vec![Command::Restore { revision: 1 }]);
    for action in [change(5.0), back, Action::Save(file.into())] {
        screen.session().send(action, old, Subject::Window);
        screen.until("refusal", |s| {
            !s.session().pending() && s.sees("not applied: another project was opened meanwhile")
        });
        screen.click("Dismiss");
    }
    assert_eq!(screen.session().view().now(), before);
    assert!(std::fs::read(file).unwrap() == kept);
}

#[test]
fn the_window_opens_one_with_the_same_numbers() {
    let folder = folder("second-window");
    let file = first(&folder);
    let mut screen = Screen::opened("", &file, SIZES[0]);
    let old = looked_at(&mut screen);
    screen.pick(&second(&folder, old.revision));
    screen.click("Open…");
    screen.until("the second", |s| {
        s.session().view().project() != old.opening
    });
    all_of_the_second(&mut screen, old);
    refuses_the_first(&mut screen, old, &file);

    // One step back, within the second.
    let now = screen.session().view().now();
    screen.session().send(Action::Undo, now, Subject::Window);
    let before = 6.0 + 0.01 * (old.revision - 1) as f64;
    screen.until("one back", |s| a(s.session()) == before);
}

#[test]
fn a_client_opens_one_with_the_same_numbers() {
    let folder = folder("second-client");
    let file = first(&folder);
    let mut screen = Screen::opened("", &file, SIZES[0]);
    screen.tool("AI client");
    screen.click("Let an AI client in");
    screen.until("server", |s| s.session().place().server.is_some());
    let client = Client::new(screen.session().place().server.as_ref().unwrap());
    let seen = client.call("view_state", json!({})).unwrap();
    let base = seen["revision"].as_u64().unwrap();
    let set = |base: u64, changes: Value| {
        let asked = json!({ "base_revision": base, "changes": changes });
        client.call("set_parameters", asked).unwrap();
    };
    set(
        base,
        json!([{ "name": "g/a", "value": 7.25 }, { "name": "g/scale", "value": 1.5 }]),
    );
    screen.until("count", |s| s.sees("AI changed 2 parameters since"));
    let old = looked_at(&mut screen);
    let path = second(&folder, old.revision);
    let asked = json!({ "path": path, "base_revision": old.revision, "discard_unsaved": true });
    // What the client did is not in a file, which is for the person to say.
    let words = client.call("open_project", asked.clone()).unwrap_err();
    assert!(words.contains("let the person open"), "{words}");
    let kept = folder.join("kept.h5");
    let save = Action::Save(kept.clone());
    screen.session().send(save, old, Subject::Window);
    screen.until("saved", |s| !s.session().unsaved());
    client.call("open_project", asked).unwrap();
    screen.until("the second", |s| {
        s.session().view().project() != old.opening
    });
    all_of_the_second(&mut screen, old);
    assert!(screen.session().view().theirs.is_none());
    assert_eq!(screen.harness.query_all_by_label("AI").count(), 0);
    refuses_the_first(&mut screen, old, &kept);

    // Counted from the start of the second, and taken back to it.
    let own = a(screen.session());
    set(old.revision, json!([{ "name": "g/a", "value": 6.5 }]));
    screen.until("count", |s| s.sees("AI changed 1 parameter since"));
    screen.click("Undo AI changes");
    until("undone", || {
        screen.session().view().theirs.is_none().then_some(())
    });
    assert_eq!(a(screen.session()), own);
    assert_eq!(screen.session().view().snapshot.author, Author::Human);
}
