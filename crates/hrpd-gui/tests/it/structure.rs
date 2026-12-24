//! The structure in 3D.

use std::sync::Arc;

use egui::Pos2;
use hrpd_engine::{Phase, State};
use hrpd_gui::session::{Action, Subject};
use hrpd_gui::window::Side;
use hrpd_gui::window::structure::Solid;
use hrpd_mcp::structure::{best, placed, structure};
use hrpd_project::groups::Group;
use hrpd_project::{Command, Project};
use serde_json::json;

use crate::common::{Client, filled, folder, project, save, setup};
use crate::pictures::{SMALL, no_clash};
use crate::screen::{SIZES, Screen};
use crate::search::{few, quick, search};

const PEROVSKITE: &str = "data_p
_cell_length_a 4.0
_cell_length_b 4.0
_cell_length_c 4.0
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 90
_symmetry_space_group_name_H-M 'P m -3 m'
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
_atom_site_occupancy
_atom_site_U_iso_or_equiv
Ba1 Ba 0 0 0 1 0.01
Ti1 Ti 0.5 0.5 0.5 1 0.01
O1 O 0.5 0.5 0 1 0.01
";

fn solid(screen: &Screen) -> &Solid {
    &screen.harness.state().solid
}

fn length(screen: &Screen) -> Option<f64> {
    Some(solid(screen).structure()?.cell[0])
}

fn opened(name: &str) -> Screen {
    let mut setup = setup(600, 1.0);
    setup.phases = vec![Phase::from_cif_text("p", Arc::from(PEROVSKITE)).unwrap()];
    let mut truth = hrpd_engine::initial_parameters(&setup).unwrap();
    truth.get_mut("p/scale").unwrap().value = 2.0;
    truth.get_mut("p/a").unwrap().value = 4.0008;
    Arc::make_mut(&mut setup.data).intensity = hrpd_engine::calculate(&setup, &truth)
        .unwrap()
        .calculated
        .iter()
        .map(|y| y + 50.0)
        .collect();
    let path = folder(name).join("p.json");
    save(&Project::new(setup).unwrap(), &path);
    let mut screen = Screen::opened(name, &path, SIZES[0]);
    screen.harness.state_mut().side = Side::Step(Group::Atoms);
    screen
}

fn turn(screen: &mut Screen) {
    screen.click("Structure");
    screen.until("structure", |s| solid(s).structure().is_some());
    screen.harness.run_steps(3);
}

fn press(screen: &mut Screen, at: Pos2) {
    let button = |pressed| egui::Event::PointerButton {
        pos: at,
        button: egui::PointerButton::Primary,
        pressed,
        modifiers: egui::Modifiers::NONE,
    };
    screen.harness.event(egui::Event::PointerMoved(at));
    screen.harness.step();
    screen.harness.event(button(true));
    screen.harness.step();
    screen.harness.event(button(false));
    screen.harness.run_steps(3);
}

#[test]
fn a_click_names_the_atom_in_front_and_its_neighbours() {
    let mut screen = opened("solid");
    screen.picture("solid-before");
    turn(&mut screen);
    screen.picture("solid");
    let middle = screen.node("structure in 3D").rect().center();
    for (axis, front) in [("a", 0), ("b", 1), ("c*", 2)] {
        screen.click(axis);
        screen.picture(&format!("solid-{axis}"));
        press(&mut screen, middle);
        let solid = solid(&screen);
        let ball = &solid.structure().unwrap().balls[solid.picked().expect(axis)];
        let mut place = [0.5; 3];
        place[front] = 1.0;
        assert_eq!((ball.label.as_str(), ball.position), ("O1", place));
    }
    assert!(screen.sees("O1 (O)"));
    assert!(screen.sees("Ti1  2.0000 Å  × 2"));
    assert!(screen.sees("Ba1  2.8284 Å  × 4"));
    no_clash(&screen);
    screen.picture("solid-picked");
    press(&mut screen, middle + egui::vec2(-190.0, 0.0));
    assert_eq!(solid(&screen).picked(), None);

    screen.harness.set_size(SMALL.into());
    screen.click("Reset view");
    screen.harness.run_steps(4);
    no_clash(&screen);
    screen.picture("solid-small");
}

#[test]
fn it_follows_the_model_and_undo() {
    let mut screen = opened("solid-follows");
    turn(&mut screen);
    let before = length(&screen).unwrap();
    let middle = screen.node("structure in 3D").rect().center();
    screen.click("c");
    press(&mut screen, middle);
    let picked = solid(&screen).picked();
    assert!(picked.is_some());
    let set = Command::Set {
        name: "p/a".into(),
        value: 4.1,
    };
    let base = screen.session().view().snapshot.revision;
    let session = screen.session();
    session.send(Action::Change(vec![set]), base, Subject::Window);
    screen.until("new length", |s| length(s) == Some(4.1));
    assert!(screen.sees("Ti1  2.0500 Å  × 2"));
    assert_eq!(solid(&screen).picked(), picked);
    screen.click("Undo");
    screen.until("old length", |s| length(s) == Some(before));
    screen.settle();
    screen.click("refine step 5 Cell");
    screen.until("free cell", |s| {
        let params = &s.session().view().snapshot.params;
        matches!(params["p/a"].state, State::Free { .. })
    });
    screen.settle();
    screen.click("Refine");
    screen.until("refined length", |s| {
        let now = s.session().view().snapshot.params["p/a"].value;
        s.session().view().running().is_none() && now != before && length(s) == Some(now)
    });
}

#[test]
fn the_best_run_of_a_search_is_drawn_in_the_place_of_the_model() {
    let folder = folder("solid-search");
    let (path, list) = (folder.join("p.json"), folder.join("few.int"));
    std::fs::write(&list, few()).unwrap();
    save(&project(600), &path);
    let mut screen = Screen::opened("", &path, SIZES[0]);
    turn(&mut screen);
    let model = solid(&screen).structure().unwrap().clone();
    assert!(!screen.sees("Best run"));
    quick(&mut screen, &list);
    let job = search(&mut screen);
    assert_eq!(solid(&screen).structure(), Some(&model));
    screen.click("Best run");
    let own = placed(&job.snapshot, &best(&job).unwrap().values, None).unwrap();
    let own = structure(&own, None).unwrap();
    assert_ne!(own, model);
    screen.until("best run", |s| solid(s).structure() == Some(&own));
    screen.picture("solid-search");
    screen.click("Best run");
    screen.until("model", |s| solid(s).structure() == Some(&model));
}

#[test]
fn a_client_gets_the_atoms_of_the_window_and_a_picture() {
    let path = folder("solid-client").join("p.json");
    save(&Project::new(filled(setup(300, 1.0))).unwrap(), &path);
    let mut screen = Screen::opened("solid-client", &path, SIZES[1]);
    turn(&mut screen);
    screen.tool("AI client");
    screen.click("Let an AI client in");
    screen.until("server", |s| s.session().place().server.is_some());
    let client = Client::new(screen.session().place().server.as_ref().unwrap());
    let label = solid(&screen).structure().unwrap().balls[0].label.clone();
    let asked = json!({ "along": "b*", "width": 400, "height": 300, "around": label });
    let content = client.content("structure", asked).unwrap();
    let told: serde_json::Value =
        serde_json::from_str(content[0]["text"].as_str().unwrap()).unwrap();
    let own = solid(&screen)
        .structure()
        .unwrap()
        .told(Some(&label))
        .unwrap();
    assert_eq!(told, serde_json::to_value(&own).unwrap());
    assert_eq!(content[1]["mimeType"], "image/png");
    // The first bytes of the size in a PNG of 400 by 300.
    let start = content[1]["data"].as_str().unwrap();
    assert!(
        start.starts_with("iVBORw0KGgoAAAANSUhEUgAAAZAAAAEs"),
        "{}",
        &start[..40]
    );
}
