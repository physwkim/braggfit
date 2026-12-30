//! The conventional cells of a lattice in the window.

use std::sync::Arc;

use braggfit::gui::session::{Action, Session, Subject};
use braggfit::project::compare::Trial;
use braggfit::project::index::{Lattice, System};
use braggfit::project::{AddCell, ChangeAxes, Command, Project};
use serde_json::{Value, json};

use crate::common::{Client, folder, project, save, until};
use crate::screen::{SIZES, Screen};
use crate::waves::measured;

/// The tetragonal cell 5.6 5.6 7.4 with c - a in the place of c.
fn oblique() -> Command {
    let c = 5.6_f64.hypot(7.4);
    let beta = 90.0 + (5.6_f64 / 7.4).atan().to_degrees();
    Command::AddCell(Box::new(AddCell {
        name: "oblique".into(),
        cell: Trial {
            system: System::Monoclinic,
            lattice: Lattice::P,
            cell: [5.6, 5.6, c, 90.0, beta, 90.0],
            zero: 0.0,
        },
        group: None,
        pattern: None,
    }))
}

fn client(path: &std::path::Path) -> (Session, Client) {
    let folder = path.parent().unwrap().to_owned();
    let session = Session::start(folder, Arc::new(braggfit::cli::read), None, || {}).unwrap();
    session.send(Action::Serve(0), session.view().now(), Subject::Window);
    let client = Client::looking(&until("server", || session.place().server.clone()));
    let opened = client.call("open_project", json!({ "path": path, "base_revision": 0 }));
    opened.unwrap();
    (session, client)
}

fn by_client(path: &std::path::Path) -> Value {
    let (_session, client) = client(path);
    client.call("conventional_cell", json!({})).unwrap()
}

#[test]
fn a_phase_with_atoms_goes_to_the_usual_cell() {
    let path = folder("lattice-atoms").join("p.json");
    let odd = project(2500);
    odd.execute(Command::ChangeAxes(Box::new(ChangeAxes {
        phase: "g".into(),
        axes: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [1.0, 0.0, 1.0]],
        origin: [0.0; 3],
    })))
    .unwrap();
    save(&odd, &path);
    let mut screen = Screen::opened("lattice-atoms", &path, SIZES[0]);
    screen.tool("Conventional cell");
    screen.settle();
    screen.click("source of the lattice");
    screen.settle();
    screen.take("g");
    screen.settle();
    screen.click("Find the cells");
    screen.until("cells", |s| s.sees("Reduced cell of Niggli"));
    screen.settle();
    assert!(screen.sees("g with its atoms, to the axes of cell 1"));
    screen.picture("lattice-move");
    let before = screen.session().view().snapshot.revision;
    screen.click("Move the phase");
    screen.until("the new axes", |s| {
        s.session().view().snapshot.revision > before
    });
    screen.until("the cells of the new axes", |s| {
        s.sees("g has the axes of cell 1")
    });
    screen.settle();
    screen.picture("lattice-moved");
    let ours = screen.session().view().snapshot.params.clone();

    let (_session, client) = client(&path);
    let theirs = client.call("conventional_cell", json!({})).unwrap();
    let base = client.call("view_state", json!({})).unwrap()["revision"].clone();
    let turn = json!({ "base_revision": base, "phase": "g", "axes": theirs["cells"][0]["axes"] });
    client.call("change_axes", turn).unwrap();
    let there = path.with_file_name("theirs.json");
    let saved = json!({ "kind": "project", "path": there });
    client.call("export", saved).unwrap();
    assert_eq!(ours, Project::open(&there).unwrap().snapshot().params);
}

#[test]
fn a_phase_in_an_odd_cell_is_fitted_in_the_usual_one() {
    let path = folder("lattice").join("p.json");
    save(&measured(oblique()), &path);
    let mut screen = Screen::opened("lattice", &path, SIZES[0]);
    screen.picture("lattice-before");
    screen.tool("Conventional cell");
    screen.settle();
    screen.click("source of the lattice");
    screen.settle();
    screen.take("oblique");
    screen.settle();
    screen.click("Find the cells");
    screen.until("cells", |s| s.sees("Reduced cell of Niggli"));
    screen.settle();
    screen.picture("lattice-found");

    let theirs = by_client(&path);
    let first = &theirs["cells"][0];
    assert_eq!(first["system"], "tetragonal");
    assert_eq!(first["constants"], json!([5.6, 5.6, 7.4, 90.0, 90.0, 90.0]));
    assert!(screen.sees("Cell 1, tetragonal P"));
    assert!(screen.sees("a 5.6000  b 5.6000  c 7.4000 Å"));
    for key in ["axes", "coordinates"] {
        assert!(screen.sees(first[key].as_str().unwrap()), "{first}");
    }

    let before = screen.session().view().snapshot.revision;
    screen.click("Le Bail fit");
    screen.until("the fit", |s| {
        let view = s.session().view();
        view.running().is_none() && view.snapshot.revision > before + 1
    });
    let snapshot = screen.session().view().snapshot.clone();
    let phases = &snapshot.experiment.patterns[0].setup.phases;
    let own = phases
        .iter()
        .find(|own| own.name == "conventional")
        .unwrap();
    let cell = own.cell();
    assert!(
        (cell[0] - 5.6).abs() < 0.01 && cell[0] == cell[1],
        "{cell:?}"
    );
    assert!((cell[2] - 7.4).abs() < 0.01, "{cell:?}");
}

#[test]
fn a_typed_cell_needs_no_project() {
    let mut screen = Screen::sized("lattice-typed", None, SIZES[0]);
    screen.tool("Conventional cell");
    screen.typed("cell of the lattice", "3.98808 3.98808 3.98808 60 60 60");
    screen.settle();
    screen.click("Find the cells");
    screen.until("cells", |s| s.sees("Cell 1, cubic F"));
    screen.settle();
    assert!(screen.sees("a 5.6400  b 5.6400  c 5.6400 Å"));
    assert!(!screen.sees("Le Bail fit"));
    screen.picture("lattice-typed");
}

#[test]
fn the_atoms_of_a_phase_are_displaced_in_a_supercell() {
    let path = folder("lattice-disorder").join("p.json");
    let made = project(2500);
    let a = made.snapshot().params["g/a"].value;
    save(&made, &path);
    let mut screen = Screen::opened("lattice-disorder", &path, SIZES[0]);
    screen.tool("Conventional cell");
    screen.settle();
    screen.click("source of the lattice");
    screen.settle();
    screen.take("g");
    screen.settle();
    screen.enter("supercell of random displacements", "2 1");
    screen.click("Displace at random");
    screen.until("the reason", |s| s.sees("is no supercell"));
    screen.enter("supercell of random displacements", "2 1 1");
    let before = screen.session().view().snapshot.revision;
    screen.click("Displace at random");
    screen.until("the supercell", |s| {
        s.session().view().snapshot.revision > before
    });
    let now = screen.session().view().snapshot.clone();
    assert!((now.params["g/a"].value - 2.0 * a).abs() < 1.0e-9);
}

#[test]
fn a_phase_becomes_a_stack_of_layers() {
    let path = folder("lattice-layers").join("p.json");
    save(&project(2500), &path);
    let mut screen = Screen::opened("lattice-layers", &path, SIZES[0]);
    screen.tool("Conventional cell");
    screen.settle();
    screen.click("source of the lattice");
    screen.settle();
    screen.take("g");
    screen.settle();
    screen.enter("atoms that mark the layers", "Pb");
    let before = screen.session().view().snapshot.revision;
    screen.click("Make layers");
    screen.until("the layers", |s| {
        s.session().view().snapshot.revision > before
    });
    let now = screen.session().view().snapshot.clone();
    let phase = &now.experiment.patterns[0].setup.phases[0];
    assert!(phase.faults.is_some());
}

#[test]
fn a_phase_goes_to_the_standard_setting_and_back() {
    let path = folder("lattice-standard").join("p.json");
    let odd = project(2500);
    let there = odd.snapshot();
    odd.execute(Command::ChangeAxes(Box::new(ChangeAxes {
        phase: "g".into(),
        axes: [[0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]],
        origin: [0.25, 0.0, 0.0],
    })))
    .unwrap();
    save(&odd, &path);
    let mut screen = Screen::opened("lattice-standard", &path, SIZES[0]);
    screen.tool("Conventional cell");
    screen.settle();
    screen.click("source of the lattice");
    screen.settle();
    screen.take("g");
    screen.settle();
    screen.click("g to its standard setting");
    let before = screen.session().view().snapshot.revision;
    screen.until("the standard setting", |s| {
        s.session().view().snapshot.revision > before
    });
    let now = screen.session().view().snapshot.clone();
    // The cell is that of before, and the pattern has not changed at all.
    for name in ["g/a", "g/b", "g/c"] {
        let [own, first] = [&now.params, &there.params].map(|all| all[name].value);
        assert!((own - first).abs() < 1.0e-9, "{name}: {own}");
    }
    let [own, first] = [&now, &there].map(|own| {
        let setup = &own.experiment.patterns[0].setup;
        braggfit::engine::calculate(setup, &own.params)
            .unwrap()
            .calculated
    });
    let highest = first.iter().copied().fold(0.0, f64::max);
    for (own, first) in own.iter().zip(&first) {
        assert!((own - first).abs() < 1.0e-9 * highest, "{own} {first}");
    }
    screen.settle();
    screen.click("g to its standard setting");
    screen.until("the refusal", |s| s.sees("in the standard setting already"));
    screen.picture("lattice-standard");
}
