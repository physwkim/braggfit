//! The structure in 3D.

use std::sync::Arc;

use egui::Pos2;
use hrpd_engine::{
    FourierMoment, Magnetic, MagneticAtom, MagneticFormFactor, Moments, Phase, RadialTerm,
    Radiation, State,
};
use hrpd_gui::session::{Action, Subject};
use hrpd_gui::window::Side;
use hrpd_gui::window::structure::Solid;
use hrpd_mcp::structure::{Choice, Structure, best, placed, structure};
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
    let phase = Phase::from_cif_text("p", Arc::from(PEROVSKITE)).unwrap();
    with(name, phase)
}

fn with(name: &str, phase: Phase) -> Screen {
    let mut setup = setup(600, 1.0);
    if phase.magnetic.is_some() {
        setup.radiation = Radiation::Neutron;
    }
    setup.phases = vec![phase];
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
    let own = structure(&own, &Choice::default()).unwrap();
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
        .told(&Choice::default(), Some(&label))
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

    screen.click("bonds Pb-S");
    screen.click("polyhedra of Pb");
    screen.typed("cells along a", "2");
    screen.typed("ball size", "0.5");
    screen.until("cells", |s| {
        solid(s).structure().unwrap().cells == [2, 1, 1]
    });
    let asked = json!({
        "around": label, "without_bonds": [["S", "Pb"]], "polyhedra": ["Pb"],
        "cells": [2, 1, 1], "ball_size": 0.5,
    });
    let content = client.content("structure", asked).unwrap();
    let told: serde_json::Value =
        serde_json::from_str(content[0]["text"].as_str().unwrap()).unwrap();
    let choice = Choice {
        without: vec![["Pb".into(), "S".into()]],
        cells: Some([2, 1, 1]),
        size: 0.5,
        polyhedra: vec!["Pb".into()],
        ..Choice::default()
    };
    let shown = solid(&screen).structure().unwrap();
    assert!(!shown.polyhedra.is_empty() && shown.bonds.is_empty());
    let own = shown.told(&choice, Some(&label)).unwrap();
    assert_eq!(told, serde_json::to_value(&own).unwrap());
}

/// Pixels of the picture that are not paper, from the left, the right, the top and the bottom.
fn margins(screen: &mut Screen) -> [f32; 4] {
    // The picture shows the pointer too.
    screen.harness.hover_at(Pos2::ZERO);
    screen.settle();
    let rect = screen.node("structure in 3D").rect();
    let image = screen.harness.render().unwrap();
    let [left, right, top, bottom] =
        [rect.left(), rect.right(), rect.top(), rect.bottom()].map(|x| x as u32);
    let paper = *image.get_pixel(left + 3, top + 3);
    let mut found = [u32::MAX, 0, u32::MAX, 0];
    for y in top + 2..bottom - 2 {
        for x in left + 2..right - 2 {
            if *image.get_pixel(x, y) != paper {
                found[0] = found[0].min(x);
                found[1] = found[1].max(x);
                found[2] = found[2].min(y);
                found[3] = found[3].max(y);
            }
        }
    }
    [
        found[0] - left,
        right - found[1],
        found[2] - top,
        bottom - found[3],
    ]
    .map(|x| x as f32)
}

/// Whether the structure touches two sides of its area that face each other, but for an edge.
fn fills(screen: &mut Screen) {
    let [left, right, top, bottom] = margins(screen);
    let wide = left.max(right) < 45.0;
    let high = top.max(bottom) < 45.0;
    assert!(wide || high, "{left} {right} {top} {bottom}");
    assert!(
        [left, right, top, bottom].iter().all(|own| *own > 4.0),
        "{left} {right} {top} {bottom}"
    );
}

fn drawn(screen: &mut Screen, what: &str, done: impl Fn(&Structure) -> bool) {
    screen.until(what, |s| solid(s).structure().is_some_and(&done));
    screen.harness.run_steps(3);
}

#[test]
fn the_structure_fills_its_area_and_has_what_the_list_beside_it_says() {
    let mut screen = opened("solid-list");
    turn(&mut screen);
    screen.picture("solid-fit");
    fills(&mut screen);
    screen.click("a");
    fills(&mut screen);
    screen.click("Reset view");

    screen.click("bonds Ba-O");
    drawn(&mut screen, "no Ba-O", |own| own.bonds.len() == 6);
    assert!(!solid(&screen).structure().unwrap().pairs[0].drawn);
    screen.picture("solid-pairs");

    screen.click("polyhedra of Ti");
    drawn(&mut screen, "octahedron", |own| own.polyhedra.len() == 1);
    screen.picture("solid-polyhedra");
    // The faces are no obstacle to a click on the atom within them.
    screen.click("a");
    let middle = screen.node("structure in 3D").rect().center();
    press(&mut screen, middle);
    assert!(screen.sees("O1 (O)"));

    screen.click("Reset view");
    screen.typed("ball size", "0.4");
    drawn(&mut screen, "small balls", |own| own.balls[0].reach() < 0.4);
    screen.picture("solid-size");
    screen.typed("cells along a", "2");
    screen.typed("cells along b", "2");
    drawn(&mut screen, "four cells", |own| own.cells == [2, 2, 1]);
    fills(&mut screen);
    assert_eq!(solid(&screen).structure().unwrap().polyhedra.len(), 4);
    no_clash(&screen);
    screen.picture("solid-cells");
    screen.click("bonds Ba-O");
    drawn(&mut screen, "Ba-O again", |own| own.pairs[0].drawn);
}

#[test]
fn moments_envelopes_ellipsoids_and_shared_places_are_drawn() {
    let text = PEROVSKITE.replace("'P m -3 m'", "'P 4/m m m'").replace(
        "Ba1 Ba 0 0 0 1 0.01\nTi1 Ti 0.5 0.5 0.5 1 0.01\nO1 O 0.5 0.5 0 1 0.01\n",
        "Ba1 Ba 0 0 0 0.6 0.01\nSr1 Sr 0 0 0 0.3 0.01\nMn1 Mn 0.5 0.5 0.5 1 0.01\n\
         O1 O 0.5 0.5 0 1 0.01\nO2 O 0.5 0 0.5 1 0.01\n\
         loop_\n_atom_site_aniso_label\n_atom_site_aniso_U_11\n_atom_site_aniso_U_22\n\
         _atom_site_aniso_U_33\n_atom_site_aniso_U_23\n_atom_site_aniso_U_13\n\
         _atom_site_aniso_U_12\nO1 0.03 0.03 0.006 0 0 0\nO2 0.03 0.006 0.02 0 0 0\n",
    );
    let mut phase = Phase::from_cif_text("p", Arc::from(text)).unwrap();
    phase.magnetic = Some(Magnetic {
        nuclear: true,
        waves: vec![[0.0, 0.0, 0.125]],
        operations: Vec::new(),
        moments: Moments::Atoms(vec![MagneticAtom {
            name: "m".into(),
            site: "Mn1".into(),
            image: "x,y,z".into(),
            multipoles: Vec::new(),
            form_factor: MagneticFormFactor::from(vec![RadialTerm {
                weight: 1.0,
                order: 0,
                gaussians: [[1.0, 8.0], [0.0; 2], [0.0; 2]],
                constant: 0.0,
            }]),
            moments: vec![FourierMoment {
                real: [3.0, 0.0, 0.0],
                imaginary: [0.0, 3.0, 0.0],
            }],
            spherical: false,
        }]),
    });
    let mut screen = with("solid-moments", phase);
    turn(&mut screen);
    let own = solid(&screen).structure().unwrap();
    assert_eq!((own.cells, own.pointers.len()), ([1, 1, 8], 8));
    screen.picture("solid-long");
    fills(&mut screen);
    screen.click("bonds Ba-O");
    screen.click("Envelopes");
    drawn(&mut screen, "envelopes", |own| own.envelopes.len() == 8);
    screen.picture("solid-helix");

    screen.typed("cells along c", "1");
    screen.click("Ellipsoids 50 %");
    drawn(&mut screen, "ellipsoids", |own| {
        own.cells == [1; 3] && own.balls[0].reach() < 0.3
    });
    screen.picture("solid-ellipsoids");
    screen.click("Ellipsoids 50 %");
    screen.click("Envelopes");
    screen.click("Moments");
    drawn(&mut screen, "no moments", |own| own.pointers.is_empty());
    screen.click("c");
    screen.picture("solid-shared");
    let middle = screen.node("structure in 3D").rect().center();
    press(&mut screen, middle);
    assert!(screen.sees("O1 (O)"));
    no_clash(&screen);
}
