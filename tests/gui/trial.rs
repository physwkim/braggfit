//! A cell that is moved by hand with its reflections under the curves.

use std::sync::Arc;

use braggfit::gui::session::{Action, Session, Subject};
use braggfit::project::compare::Trial;
use braggfit::project::index::{Lattice, System};
use braggfit::project::{AddCell, Command};
use serde_json::{Value, json};

use crate::common::{Client, folder, save, until};
use crate::screen::{SIZES, Screen};
use crate::waves::measured;

const PHASE: &str = "tetragonal";

fn near() -> Command {
    Command::AddCell(Box::new(AddCell {
        name: PHASE.into(),
        cell: Trial {
            system: System::Tetragonal,
            lattice: Lattice::P,
            cell: [5.72, 5.72, 7.4, 90.0, 90.0, 90.0],
            zero: 0.0,
        },
        group: Some("P 4/m m m".into()),
        pattern: None,
    }))
}

fn by_client(path: &std::path::Path, asked: Value) -> Value {
    let folder = path.parent().unwrap().to_owned();
    let session = Session::start(folder, Arc::new(braggfit::cli::read), None, || {}).unwrap();
    session.send(Action::Serve(0), session.view().now(), Subject::Window);
    let client = Client::looking(&until("server", || session.place().server.clone()));
    let opened = client.call("open_project", json!({ "path": path, "base_revision": 0 }));
    opened.unwrap();
    client.call("trial_cell", asked).unwrap()
}

fn places(screen: &Screen) -> Vec<Value> {
    let row = screen.harness.state().plot.trial.as_ref().unwrap();
    (row.marks.iter())
        .map(|own| json!({ "hkl": own.hkl, "d": own.d, "at": own.two_theta }))
        .collect()
}

#[test]
fn the_reflections_follow_the_cell_until_the_phase_takes_it() {
    let path = folder("trial").join("p.json");
    save(&measured(near()), &path);
    let mut screen = Screen::opened("trial", &path, SIZES[0]);
    screen.picture("trial-before");
    screen.tool("Trial cell");
    screen.settle();
    screen.click("source of the trial cell");
    screen.settle();
    screen.take(PHASE);
    screen.settle();
    let revision = screen.session().view().snapshot.revision;
    let first = places(&screen);
    let theirs = by_client(&path, json!({ "phase": PHASE, "most": 9999 }));
    assert_eq!(theirs["free"], json!(["a", "c"]));
    assert_eq!(theirs["reflections"], json!(first));
    let told = |own: &Value| {
        let all = own["peaks"].as_array().unwrap().len();
        let explained = &own["explained"];
        format!("{explained} of {all} peaks have a reflection within half their width")
    };
    assert!(screen.sees(&told(&theirs)), "{}", screen.names());

    screen.enter("trial a", "5.6");
    screen.settle();
    let moved = places(&screen);
    assert_ne!(moved, first);
    let asked = json!({ "phase": PHASE, "constants": { "a": 5.6 }, "most": 9999 });
    let better = by_client(&path, asked);
    assert_eq!(better["cell"], json!([5.6, 5.6, 7.4, 90.0, 90.0, 90.0]));
    assert_eq!(better["reflections"], json!(moved));
    assert!(better["explained"].as_u64() > theirs["explained"].as_u64());
    assert!(screen.sees(&told(&better)), "{}", screen.names());
    screen.picture("trial-moved");
    assert_eq!(screen.session().view().snapshot.revision, revision);

    screen.click("Give the phase this cell");
    screen.settle();
    let snapshot = screen.session().view().snapshot.clone();
    assert_eq!(snapshot.revision, revision + 2);
    let a = snapshot.params.get(&format!("{PHASE}/a")).unwrap().value;
    assert_eq!(a, 5.6);
    assert_eq!(places(&screen), moved);
}

#[test]
fn a_typed_cell_becomes_a_phase_for_a_fit() {
    let path = folder("trial-typed").join("p.json");
    save(&measured(near()), &path);
    let mut screen = Screen::opened("trial-typed", &path, SIZES[0]);
    screen.tool("Trial cell");
    screen.settle();
    screen.typed("space group of the trial cell", "P 4/m");
    screen.settle();
    assert!(!screen.names().contains("slider of b"));
    for (field, value) in [("trial a", "5.6"), ("trial c", "7.4")] {
        screen.enter(field, value);
    }
    screen.settle();
    assert!(!places(&screen).is_empty());
    screen.typed("space group of the trial cell", "P 99");
    screen.settle();
    assert!(screen.sees("no space group \"P 99\" is known"));
    assert!(screen.harness.state().plot.trial.is_none());
    screen.typed("space group of the trial cell", "P 4/m");
    screen.settle();
    screen.click("Le Bail fit");
    screen.until("the fit", |s| {
        let view = s.session().view();
        let phases = &view.snapshot.experiment.patterns[0].setup.phases;
        view.running().is_none() && phases.iter().any(|own| own.name == "trial")
    });
}
