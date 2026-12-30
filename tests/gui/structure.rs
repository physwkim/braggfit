//! The structure in 3D.

use std::sync::Arc;

use braggfit::engine::{
    Component, FourierMoment, IntensityList, ListKind, Magnetic, MagneticAtom, MagneticDomain,
    MagneticFormFactor, MapKind, Moments, Phase, RadialTerm, Radiation, State, Synthesis, TermSpec,
};
use braggfit::gui::scene::shells;
use braggfit::gui::session::{Action, Subject};
use braggfit::gui::window::Side;
use braggfit::gui::window::structure::Solid;
use braggfit::io::Pattern;
use braggfit::mcp::density::density;
use braggfit::mcp::landscape::Asked;
use braggfit::mcp::structure::{Choice, Part, Structure, Volume, best, placed, structure};
use braggfit::project::groups::Group;
use braggfit::project::{Command, Project};
use egui::Pos2;
use egui_kittest::kittest::Queryable;
use serde_json::json;

use crate::common::{Client, filled, folder, project, save, setup};
use crate::pictures::{SMALL, no_clash};
use crate::screen::{SIZES, Screen};
use crate::search::{few, quick, search};

pub const PEROVSKITE: &str = "data_p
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

pub fn opened(name: &str) -> Screen {
    let phase = Phase::from_cif_text("p", Arc::from(PEROVSKITE)).unwrap();
    with(name, phase)
}

pub fn with(name: &str, phase: Phase) -> Screen {
    let path = folder(name).join("p.json");
    save(&measured(phase), &path);
    let mut screen = Screen::opened(name, &path, SIZES[0]);
    screen.harness.state_mut().side = Side::Step(Group::Atoms);
    screen
}

pub fn measured(phase: Phase) -> Project {
    let mut setup = setup(600, 1.0);
    if phase.magnetic.is_some() {
        setup.radiation = Radiation::Neutron;
    }
    setup.phases = vec![phase];
    let mut truth = braggfit::engine::initial_parameters(&setup).unwrap();
    truth.get_mut("p/scale").unwrap().value = 2.0;
    truth.get_mut("p/a").unwrap().value = 4.0008;
    Arc::make_mut(&mut setup.data).intensity = braggfit::engine::calculate(&setup, &truth)
        .unwrap()
        .calculated
        .iter()
        .map(|y| y + 50.0)
        .collect();
    Project::new(setup).unwrap()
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
    let base = screen.session().view().now();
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
        solid(s).structure().unwrap().cells() == Some([2, 1, 1])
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
        part: Some(Part::Cells([2, 1, 1])),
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
    let size = |own: &Structure| own.balls[0].reach();
    let before = size(solid(&screen).structure().unwrap());
    drawn(&mut screen, "small", |own| size(own) < 0.6 * before);
    drawn(&mut screen, "small balls", |own| own.balls[0].reach() < 0.4);
    screen.picture("solid-size");
    screen.typed("cells along a", "2");
    screen.typed("cells along b", "2");
    drawn(&mut screen, "four cells", |own| {
        own.cells() == Some([2, 2, 1])
    });
    fills(&mut screen);
    assert_eq!(solid(&screen).structure().unwrap().polyhedra.len(), 4);
    no_clash(&screen);
    screen.picture("solid-cells");
    screen.click("bonds Ba-O");
    drawn(&mut screen, "Ba-O again", |own| own.pairs[0].drawn);
}

/// 3 μ_B in the plane of a and b, an eighth of a turn from cell to cell along c.
fn helix(site: &str) -> Magnetic {
    Magnetic {
        nuclear: true,
        waves: vec![[0.0, 0.0, 0.125]],
        operations: Vec::new(),
        moments: Moments::Atoms(vec![MagneticAtom {
            name: "m".into(),
            site: site.into(),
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
            form: braggfit::engine::MomentForm::Components,
        }]),
    }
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
    phase.magnetic = Some(helix("Mn1"));
    let mut screen = with("solid-moments", phase);
    turn(&mut screen);
    let own = solid(&screen).structure().unwrap();
    assert_eq!((own.cells(), own.pointers.len()), (Some([1, 1, 8]), 8));
    screen.picture("solid-long");
    fills(&mut screen);
    screen.click("bonds Ba-O");
    screen.click("Envelopes");
    drawn(&mut screen, "envelopes", |own| own.envelopes.len() == 8);
    screen.picture("solid-helix");

    screen.typed("cells along c", "1");
    screen.click("Ellipsoids 50 %");
    drawn(&mut screen, "ellipsoids", |own| {
        own.cells() == Some([1; 3]) && own.balls[0].reach() < 0.3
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

    screen.reach("Envelopes in the drawing");
    screen.click("Envelopes in the drawing");
    let path = folder("solid-drawing").join("helix.fst");
    screen.pick(&path);
    screen.reach("Export a drawing…");
    screen.click("Export a drawing…");
    screen.until("drawing", |_| path.exists());
    screen.picture("drawing-envelopes");
    let text = std::fs::read_to_string(&path).unwrap();
    assert!(text.contains(" GROUP ENVELOP ENVELOPCOL "), "{text}");
}

#[test]
fn a_magnetic_domain_is_drawn() {
    let mut phase = Phase::from_cif_text("p", Arc::from(PEROVSKITE)).unwrap();
    phase.magnetic = Some(helix("Ti1"));
    let mut setup = setup(200, 1.0);
    setup.radiation = Radiation::Neutron;
    setup.phases = vec![phase];
    setup.data = Arc::new(Pattern {
        intensity: vec![1.0; 27],
        two_theta: (1..=27).map(f64::from).collect(),
        sigma: None,
    });
    setup.background_terms = 0;
    let one = |n: i32| {
        vec![Component {
            hkl: [n % 3, n / 3 % 3, 1 + n / 9],
            ..Component::default()
        }]
    };
    let list = TermSpec::Intensities(IntensityList {
        kind: ListKind::Crystal,
        half_wavelength: false,
        domain_scales: false,
        weights: Vec::new(),
        flipping: None,
        observations: Arc::new((0..27).map(one).collect()),
    });
    let domains = TermSpec::MagneticDomains {
        phase: 0,
        domains: vec![MagneticDomain {
            conjugate: true,
            ..MagneticDomain::FIRST
        }],
    };
    setup.terms = [list, domains]
        .map(|own| own.build(&setup.phases).unwrap())
        .to_vec();
    let path = folder("solid-domains").join("p.json");
    save(&Project::new(setup).unwrap(), &path);
    let mut screen = Screen::opened("solid-domains", &path, SIZES[0]);
    screen.harness.state_mut().side = Side::Step(Group::Atoms);
    let mut texts = Vec::new();
    for domain in ["", "2"] {
        screen.reach("domain of the drawing");
        screen.typed("domain of the drawing", domain);
        let path = folder(&format!("solid-domain{domain}")).join("helix.fst");
        screen.pick(&path);
        screen.reach("Export a drawing…");
        screen.click("Export a drawing…");
        screen.until("drawing of the domain", |_| path.exists());
        texts.push(std::fs::read_to_string(&path).unwrap());
    }
    screen.picture("drawing-domain");
    assert_ne!(texts[0], texts[1]);
}

/// How many pixels of a picture have about this color, however light is on it.
fn hued(image: &image::RgbaImage, is: impl Fn([i32; 3]) -> bool) -> usize {
    let pixels = image.pixels();
    let all = pixels.map(|own| [0, 1, 2].map(|i| i32::from(own.0[i])));
    all.filter(|own| is(*own)).count()
}

fn yellow([r, g, b]: [i32; 3]) -> bool {
    r > 150 && g > 140 && b < g - 50 && (r - g).abs() < 45
}

fn blue([r, g, b]: [i32; 3]) -> bool {
    b > 140 && b > r + 50 && g > r + 20
}

#[test]
fn a_map_has_its_surface_in_the_picture_that_is_saved_and_a_client_gets() {
    let mut screen = opened("solid-map");
    turn(&mut screen);
    let size = |own: &Structure| own.balls[0].reach();
    let whole = size(solid(&screen).structure().unwrap());
    screen.click("surface of");
    screen.settle();
    screen.click("Fourier map");
    screen.settle();
    screen.reach("Calculate Fo − Fc");
    screen.click("Calculate Fo − Fc");
    drawn(&mut screen, "surface", |own| own.surface.is_some());
    screen.picture("solid-difference");
    let own = solid(&screen).structure().unwrap().surface.clone().unwrap();
    assert!(own.map.both() && !own.about.is_empty());

    let set = screen.session().view().now();
    let map = Synthesis {
        kind: MapKind::Observed,
        ..Synthesis::default()
    };
    let action = Action::Density {
        pattern: "pattern".into(),
        phase: "p".into(),
        synthesis: map,
    };
    screen.session().send(action, set, Subject::Window);
    drawn(&mut screen, "atoms", |now| {
        let now = now.surface.as_ref();
        now.is_some_and(|now| now.map.title != own.map.title)
    });
    let small = size(solid(&screen).structure().unwrap());
    assert!((small / whole - 0.35).abs() < 1e-9);
    screen.reach("level of the surface");
    screen.picture("solid-observed");
    let usual = solid(&screen).structure().unwrap().surface.clone().unwrap();
    let level = (usual.level * 0.5 * 100.0).round() / 100.0;
    screen.typed("level of the surface", &level.to_string());
    drawn(&mut screen, "level", |now| {
        now.surface.as_ref().unwrap().level == level
    });
    screen.reach("Usual level");

    screen.reach("From … to …");
    screen.click("From … to …");
    screen.settle();
    screen.reach("a from");
    screen.typed("a from", "-0.5");
    screen.typed("a to", "0.5");
    drawn(&mut screen, "range", |now| now.range[0] == [-0.5, 0.5]);
    screen.reach("direction of view");
    screen.typed("direction of view", "1 1 1");
    screen.click("[uvw]");
    screen.settle();
    screen.picture("solid-map-range");
    fills(&mut screen);

    let path = folder("solid-map").join("saved.png");
    screen.pick(&path);
    screen.click("Save picture…");
    screen.until("file", |_| path.exists());
    screen.settle();
    let saved = image::open(&path).unwrap().to_rgba8();
    let area = screen.node("structure in 3D").rect().size();
    assert_eq!(saved.width(), (2.0 * area.x).round() as u32);
    assert!(hued(&saved, yellow) > 2000);

    screen.tool("AI client");
    screen.click("Let an AI client in");
    screen.until("server", |s| s.session().place().server.is_some());
    let client = Client::new(screen.session().place().server.as_ref().unwrap());
    let asked = json!({
        "range": [[-0.5, 0.5], [0, 1], [0, 1]], "direction": [1, 1, 1],
        "surface": { "density": { "kind": "observed" }, "level": level },
    });
    let content = client.content("structure", asked.clone()).unwrap();
    let told: serde_json::Value =
        serde_json::from_str(content[0]["text"].as_str().unwrap()).unwrap();
    let shown = solid(&screen).structure().unwrap();
    let choice = Choice {
        part: Some(Part::Range(shown.range)),
        size: 0.35,
        ..Choice::default()
    };
    let own = serde_json::to_value(shown.told(&choice, None).unwrap()).unwrap();
    assert_eq!(told, own);

    let write = json!({ "kind": "picture", "path": "seen.png", "structure": asked });
    let told = client.call("export", write).unwrap();
    assert_eq!(told["shows"]["surface"], own["surface"], "{told}");
    let seen = image::open(told["path"].as_str().unwrap())
        .unwrap()
        .to_rgba8();
    assert_eq!(seen.dimensions(), (900, 700));
    assert!(hued(&seen, yellow) > 2000);
    let landscape = json!({ "ion": "Li+", "charges": {}, "pairs": [] });
    let maps = json!({ "density": {}, "valence_map": landscape });
    for (asked, why) in [
        (
            json!({ "cells": [2, 1, 1], "range": [[0, 1], [0, 1], [0, 1]] }),
            "not both",
        ),
        (
            json!({ "along": "a", "direction": [1, 1, 0] }),
            "one of along",
        ),
        (json!({ "direction": [0, 0, 0] }), "0"),
        (json!({ "surface": maps }), "not of both"),
    ] {
        let refused = client.call("structure", asked.clone()).unwrap_err();
        assert!(refused.contains(why), "{refused}");
        let write = json!({ "kind": "picture", "path": "no.png", "structure": asked });
        assert_eq!(client.call("export", write).unwrap_err(), refused);
    }
    for write in [
        json!({ "kind": "picture", "path": "no.jpg" }),
        json!({ "kind": "picture", "path": "no.png", "revision": 0 }),
        json!({ "kind": "cif", "path": "no.cif", "structure": {} }),
    ] {
        client.call("export", write).unwrap_err();
    }
    // A difference can have a surface on each side of 0.
    let low = json!({
        "kind": "picture", "path": "low.png",
        "structure": { "surface": { "density": { "kind": "difference" } } },
    });
    let told = client.call("export", low).unwrap();
    let seen = image::open(told["path"].as_str().unwrap())
        .unwrap()
        .to_rgba8();
    let sides = told["shows"]["surface"]["drawn_at"]
        .as_array()
        .unwrap()
        .len();
    assert!(sides < 2 || hued(&seen, blue) > 100, "{told}");
}

#[test]
fn too_many_cells_leave_the_picture_and_the_way_back() {
    let mut screen = opened("solid-many");
    turn(&mut screen);
    for axis in ["a", "b", "c"] {
        screen.typed(&format!("cells along {axis}"), "20");
    }
    screen.until("reason", |s| s.sees("can be drawn"));
    screen.typed("cells along a", "1");
    screen.typed("cells along b", "1");
    drawn(&mut screen, "fewer", |own| own.cells() == Some([1, 1, 20]));
    assert!(!screen.sees("can be drawn"));
}

#[test]
fn a_surface_goes_around_its_atom_in_an_oblique_cell_and_across_its_faces() {
    let text = PEROVSKITE
        .replace("_a 4.0", "_a 4.6")
        .replace("_beta 90", "_beta 112")
        .replace("P m -3 m", "P 1");
    // One atom near a corner, so that its surface goes on in the next cells.
    let text = &text[..text.find("Ba1").unwrap()];
    let text = format!("{text}Pb1 Pb 0.98 0.3 0.05 1 0.02\n");
    let mut setup = setup(600, 1.0);
    setup.phases = vec![Phase::from_cif_text("p", Arc::from(text)).unwrap()];
    let project = Project::new(setup).unwrap();
    let map = Synthesis {
        kind: MapKind::Calculated,
        ..Synthesis::default()
    };
    let map = density(&project, None, None, Some("p"), map).unwrap();
    let phase = placed(&project.snapshot(), &Default::default(), Some("p")).unwrap();
    let choice = Choice {
        part: Some(Part::Range([[0.5, 1.5], [0.0, 1.0], [-0.5, 0.5]])),
        ..Choice::default()
    };
    let mut found = structure(&phase, &choice).unwrap();
    let volume = Arc::new(Volume::of_density(&map));
    let level = 0.5 * volume.highest;
    found.draw(Arc::clone(&volume), Some(level)).unwrap();
    let middle = found.balls[0].place.map(|x| x as f32);
    let shells = shells(&found).unwrap();
    let shell = &shells[0];
    assert!(shell.positions.len() > 50);
    for (at, out) in shell.positions.iter().zip(&shell.normals) {
        let from: Vec<f32> = at.iter().zip(middle).map(|(a, b)| a - b).collect();
        let far = from.iter().map(|x| x * x).sum::<f32>().sqrt();
        assert!((0.1..0.9).contains(&far), "{far} Å from the atom");
        let along: f32 = from.iter().zip(out).map(|(a, b)| a * b).sum();
        assert!(along > 0.7 * far, "{along} of {far}");
    }

    // Between points of the grid and in the next cell the values are those of the map.
    let cut = volume.cut([[0.0, 1.0], [0.0, 1.0], [0.0, 1.0]]).unwrap();
    let next = volume.cut([[1.0, 2.0], [0.0, 1.0], [-1.0, 0.0]]).unwrap();
    assert_eq!(cut.values, next.values);
    let whole = cut.along.each_ref().map(Vec::len);
    assert_eq!(cut.values.len(), whole.iter().product::<usize>());
    assert_eq!(cut.values[0], *cut.values.last().unwrap());
    let part = volume
        .cut([[0.013, 0.517], [0.2, 0.7], [0.31, 0.9]])
        .unwrap();
    for own in &part.along {
        assert!(own.windows(2).all(|pair| pair[0] < pair[1]), "{own:?}");
    }
    assert!(volume.cut([[0.0, 90.0]; 3]).unwrap_err().contains("fewer"));
}

#[test]
fn what_an_ion_meets_has_its_surface_where_it_can_go_on() {
    let mut screen = opened("solid-ways");
    let pairs = ["Li+ O2- 1.466 0.37"].map(String::from).to_vec();
    let charges = [("Ba", 2), ("Ti", 4), ("O", -2)].map(|(own, z)| (own.to_owned(), z));
    let asked = Asked {
        ion: "Li+".into(),
        charges: charges.into(),
        pairs,
        ..Asked::default()
    };
    let now = screen.session().view().now();
    let action = Action::ValenceMap(Box::new(asked));
    screen.session().send(action, now, Subject::Window);
    screen.until("map", |s| s.session().place().landscape.is_some());
    turn(&mut screen);
    screen.click("surface of");
    screen.settle();
    screen.click("bond valence map");
    drawn(&mut screen, "surface", |own| own.surface.is_some());
    screen.reach("ball size");
    let size = |own: &Structure| own.balls[0].reach();
    let small = size(solid(&screen).structure().unwrap()) / 0.35;
    let is = |own: &Structure, wanted: f64| (size(own) / small - wanted).abs() < 1e-9;
    screen.click("surface of");
    screen.settle();
    screen.click("none");
    drawn(&mut screen, "whole balls", |own| is(own, 1.0));
    screen.typed("ball size", "0.5");
    drawn(&mut screen, "chosen balls", |own| is(own, 0.5));
    screen.click("surface of");
    screen.settle();
    screen.click("bond valence map");
    drawn(&mut screen, "surface again", |own| own.surface.is_some());
    assert!(is(solid(&screen).structure().unwrap(), 0.5));
    screen.picture("solid-ways");
    let place = screen.session().place();
    let found = &place.landscape.as_ref().unwrap().found;
    let own = solid(&screen).structure().unwrap().surface.clone().unwrap();
    assert_eq!(
        own.level,
        found.lowest + found.directions[0].max(found.above)
    );
    assert_eq!(own.levels().collect::<Vec<_>>(), [own.level]);
}

/// A fit that takes seconds and does not start at its end.
pub fn slow_project() -> Project {
    let mut setup = setup(4_000, 1.0);
    let phase = |i| Phase::from_cif_text(&format!("p{i}"), Arc::from(PEROVSKITE)).unwrap();
    setup.phases = (0..2).map(phase).collect();
    setup.background_terms = 1000;
    setup.max_iterations = 200;
    let mut truth = braggfit::engine::initial_parameters(&setup).unwrap();
    truth.get_mut("pattern/background/0").unwrap().value = 50.0;
    for i in 0..2 {
        truth.get_mut(&format!("p{i}/scale")).unwrap().value = 2.0;
        truth.get_mut(&format!("p{i}/a")).unwrap().value = 4.001 + 0.004 * f64::from(i);
    }
    Arc::make_mut(&mut setup.data).intensity = braggfit::engine::calculate(&setup, &truth)
        .unwrap()
        .calculated;
    let project = Project::new(setup).unwrap();
    let names = project
        .snapshot()
        .params
        .keys()
        .cloned()
        .collect::<Vec<_>>();
    for name in names {
        if name.ends_with("/a") || name.ends_with("/u_iso") || name.contains("/background/") {
            let state = State::Free {
                min: None,
                max: None,
            };
            project.execute(Command::SetState { name, state }).unwrap();
        }
    }
    project
}

fn slow(name: &str) -> Screen {
    let path = folder(name).join("p.json");
    save(&slow_project(), &path);
    Screen::opened(name, &path, SIZES[0])
}

#[test]
fn a_running_series_is_followed_from_file_to_file() {
    let mut screen = slow("series-live");
    let folder = folder("series-live-files");
    let start = screen.session().view().snapshot.clone();
    let data = &start.experiment.patterns[0].setup.data;
    let files: Vec<_> = (1..=3)
        .map(|i| {
            let line = |(x, y): (&f64, &f64)| format!("{x} {} 1\n", y * f64::from(i));
            let lines: String = data
                .two_theta
                .iter()
                .zip(&data.intensity)
                .map(line)
                .collect();
            let path = folder.join(format!("{i}.xye"));
            std::fs::write(&path, lines).unwrap();
            path
        })
        .collect();
    screen.tool("AI client");
    screen.click("Let an AI client in");
    screen.until("server", |s| s.session().place().server.is_some());
    let client = Client::new(screen.session().place().server.as_ref().unwrap());
    screen.drawer("Series");
    screen.picks.lock().unwrap().push(files);
    screen.click("Choose files…");
    screen.until("files", |s| s.sees("3 chosen"));
    screen.click("Refine all files");
    let at = |s: &Screen| s.session().shown().and_then(|shown| shown.wanted.step);
    screen.until("a step of the second file", |s| {
        at(s).is_some_and(|at| at.file == Some(2))
    });
    let shown = screen.session().shown().unwrap();
    let first = |snapshot: &braggfit::project::Snapshot| {
        snapshot.experiment.patterns[0].setup.data.intensity[0]
    };
    assert!((first(&shown.snapshot) / first(&start) - 2.0).abs() < 1e-6);
    let setup = &shown.values.experiment.patterns[0].setup;
    let there = braggfit::engine::calculate(setup, &shown.values.params);
    let drawn = &shown.curves.as_ref().unwrap()[0].calculated;
    assert_eq!(*drawn, there.unwrap().calculated);
    screen.harness.run_steps(2);
    assert!(screen.sees("of the series, step"));
    let id = at(&screen).unwrap().job;
    let write = json!({ "kind": "plot", "path": "live.svg", "plot": { "job": id } });
    let written = client.call("export", write).unwrap();
    let svg = std::fs::read_to_string(written["path"].as_str().unwrap()).unwrap();
    assert!(svg.contains(&format!("job {id}, RUNNING, file ")));
    screen.picture("series-live");

    screen.click("Cancel");
    screen.settle();
    let shown = screen.session().shown().unwrap();
    assert_eq!(shown.wanted.step, None);
    assert_eq!(first(&shown.snapshot), first(&start));
    assert_eq!(shown.values.params, start.params);
}

#[test]
fn a_running_fit_is_followed_and_a_stopped_one_goes_back_to_the_model() {
    let mut screen = slow("solid-live");
    turn(&mut screen);
    let model = solid(&screen).structure().unwrap().clone();
    let start = screen.session().view().snapshot.clone();
    screen.tool("AI client");
    screen.click("Let an AI client in");
    screen.until("server", |s| s.session().place().server.is_some());
    let client = Client::new(screen.session().place().server.as_ref().unwrap());
    screen.click("Refine");
    screen.until("a step beyond the start", |s| {
        let shown = s.session().shown().unwrap();
        shown.wanted.step.is_some() && shown.values.params["p0/a"].value != model.cell[0]
    });
    let shown = screen.session().shown().unwrap();
    let values = &shown.values;
    assert_eq!(
        (shown.snapshot.revision, values.revision),
        (start.revision, start.revision)
    );
    let there = braggfit::engine::calculate(&values.experiment.patterns[0].setup, &values.params);
    let drawn = &shown.curves.as_ref().unwrap()[0].calculated;
    assert_eq!(*drawn, there.unwrap().calculated);
    screen.until("the cell of a step", |s| length(s) != Some(model.cell[0]));
    assert!(screen.sees("of the running fit"));
    let id = shown.wanted.step.unwrap().job;
    let told = client
        .call("structure", json!({ "phase": "p0", "running": true }))
        .unwrap();
    assert_ne!(told["cell"][0], model.cell[0], "{told}");
    let write = json!({ "kind": "plot", "path": "live.svg", "plot": { "job": id } });
    let written = client.call("export", write).unwrap();
    let svg = std::fs::read_to_string(written["path"].as_str().unwrap()).unwrap();
    assert!(svg.contains(&format!("job {id}, RUNNING, step ")));
    screen.harness.hover_at(egui::Pos2::ZERO);
    screen.picture("solid-live");
    screen.click("Pattern");
    assert!(screen.sees("of the running fit"));
    screen.picture("pattern-live");
    screen.click("Structure");

    screen.click("Cancel");
    screen.settle();
    let shown = screen.session().shown().unwrap();
    assert_eq!(shown.wanted.step, None);
    assert_eq!(shown.values.params, start.params);
    screen.until("model", |s| solid(s).structure() == Some(&model));
    assert!(!screen.sees("of the running fit"));
    assert_eq!(screen.session().view().snapshot.revision, start.revision);
    let refused = client.call("structure", json!({ "phase": "p0", "running": true }));
    assert_eq!(refused.unwrap_err(), "no refinement is running");
}

/// Glycol about a centre of symmetry, of which the list has a half.
const GLYCOL: &str = "data_p
_cell_length_a 8
_cell_length_b 8
_cell_length_c 8
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 90
_symmetry_space_group_name_H-M 'P -1'
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
_atom_site_occupancy
_atom_site_U_iso_or_equiv
C1 C 0.5875 0.5375 0.5 1 0.01
O1 O 0.675 0.3875 0.525 1 0.01
H1 H 0.7875 0.4 0.5625 1 0.01
";

/// Clicks where the picture has the atom of the list, looked at along c*.
fn press_atom(screen: &mut Screen, label: &str) {
    let area = screen.node("structure in 3D").rect();
    let mut places: Vec<[f32; 2]> = (-12..=12)
        .flat_map(|x| (-12..=12).map(move |y| [x as f32 * 12.0, y as f32 * 12.0]))
        .collect();
    let far = |own: &[f32; 2]| own[0].hypot(own[1]);
    places.sort_by(|a, b| far(a).total_cmp(&far(b)));
    for place in places {
        press(screen, area.center() + egui::Vec2::from(place));
        let own = solid(screen);
        let structure = own.structure().unwrap();
        let is = own
            .picked()
            .is_some_and(|ball| structure.image(&structure.balls[ball]).to_string() == label);
        if is {
            return;
        }
    }
    panic!("no {label} in the picture");
}

#[test]
fn atoms_chosen_in_the_picture_become_a_z_matrix_and_a_rigid_body() {
    let phase = Phase::from_cif_text("p", Arc::from(GLYCOL)).unwrap();
    let mut screen = with("fragment", phase);
    turn(&mut screen);
    screen.click("c*");
    press_atom(&mut screen, "C1");
    screen.click("Add to fragment");
    screen.harness.run_steps(2);
    assert!(screen.sees("1 atom chosen"));
    screen.click("Take out of fragment");
    screen.harness.run_steps(2);
    assert!(!screen.sees("atom chosen"));
    screen.click("Whole molecule");
    screen.harness.run_steps(3);
    assert!(screen.sees("6 atoms chosen"));
    no_clash(&screen);
    screen.click_button("Z-matrix");
    screen.harness.run_steps(3);
    assert!(screen.sees("Z-matrix, 6 atoms"));
    screen.picture("fragment");

    // Again out of it and into it, by the key.
    let shift = |screen: &mut Screen, modifiers| {
        let event = egui::Event::ModifiersChanged(modifiers);
        screen.harness.event(event);
        screen.harness.step();
    };
    let at = screen.harness.ctx.pointer_latest_pos().unwrap();
    press_atom(&mut screen, "O1");
    let there = screen.harness.ctx.pointer_latest_pos().unwrap();
    assert_ne!(at, there);
    let chosen = |screen: &Screen| screen.harness.state().fragment.chosen().len();
    for count in [5, 6] {
        shift(&mut screen, egui::Modifiers::SHIFT);
        press(&mut screen, there);
        shift(&mut screen, egui::Modifiers::NONE);
        assert_eq!(chosen(&screen), count);
    }

    let mut found = Vec::new();
    for hydrogens in [true, false] {
        if !hydrogens {
            screen.click("Without hydrogen");
            screen.harness.run_steps(2);
            assert!(screen.sees("Z-matrix, 4 atoms"));
        }
        let own = screen.harness.state().fragment.found().unwrap();
        found.push(serde_json::to_value(own).unwrap());
    }
    screen.click("Without hydrogen");
    screen.harness.run_steps(2);
    let atoms = screen.harness.state().fragment.chosen();
    let revision = screen.session().view().snapshot.revision;
    screen.typed("name of the body of the fragment", "glycol");
    screen.click("Add to the model");
    screen.settle();
    let snapshot = Arc::clone(&screen.session().view().snapshot);
    let bodies = &snapshot.experiment.bodies;
    assert_eq!((bodies.len(), bodies[0].name.as_str()), (1, "glycol"));
    let phase = placed(&snapshot, &Default::default(), Some("p")).unwrap();
    let sites = phase.sites();
    let oxygen = sites.iter().find(|own| own.label == "O1").unwrap();
    for (own, there) in oxygen.xyz.into_iter().zip([0.675, 0.3875, 0.525]) {
        assert!((own - there).abs() < 1.0e-6, "{own}");
    }

    screen.tool("AI client");
    screen.click("Let an AI client in");
    screen.until("server", |s| s.session().place().server.is_some());
    let client = Client::looking(screen.session().place().server.as_ref().unwrap());
    for (own, hydrogens) in found.iter().zip([true, false]) {
        let asked = json!({
            "revision": revision, "atoms": atoms, "without_hydrogens": !hydrogens, "body": "molecule",
        });
        let content = client.content("fragment", asked).unwrap();
        let told: serde_json::Value =
            serde_json::from_str(content[0]["text"].as_str().unwrap()).unwrap();
        assert_eq!(told, *own);
    }
}

#[test]
fn a_long_count_leaves_the_names_of_the_steps() {
    let mut screen = slow("long-count");
    screen.settle();
    let left = |text: &str| screen.harness.get_by_label(text).rect().left();
    assert_eq!(left("3 Scale, bkg"), left("1 Data"));
}

#[test]
fn a_cancelled_run_is_no_failure() {
    let mut screen = slow("cancelled");
    screen.click("Refine");
    screen.until("step", |s| {
        s.session().shown().unwrap().wanted.step.is_some()
    });
    screen.click("Cancel");
    screen.until("end", |s| s.sees("Cancelled — result not applied"));
    screen.settle();
    screen.drawer("Result");
    assert!(screen.sees("· rejected run: Rwp "));
    assert!(screen.sees("Show the refinement that was not kept"));
    for text in ["Not converged", "problem", "Problems", "Fix the last freed"] {
        assert!(!screen.sees(text), "{text}");
    }
    screen.picture("cancelled");
}
