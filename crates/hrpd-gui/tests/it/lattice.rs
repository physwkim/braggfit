//! The conventional cells of a lattice in the window.

use std::sync::Arc;

use hrpd_gui::session::{Action, Session, Subject};
use hrpd_project::compare::Trial;
use hrpd_project::index::{Lattice, System};
use hrpd_project::{AddCell, Command};
use serde_json::{Value, json};

use crate::common::{Client, folder, save, until};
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

fn by_client(path: &std::path::Path) -> Value {
    let folder = path.parent().unwrap().to_owned();
    let session = Session::start(folder, Arc::new(hrpd_cli::read), None, || {}).unwrap();
    session.send(Action::Serve(0), 0, Subject::Window);
    let client = Client::new(&until("server", || session.place().server.clone()));
    let opened = client.call("open_project", json!({ "path": path, "base_revision": 0 }));
    opened.unwrap();
    client.call("conventional_cell", json!({})).unwrap()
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
