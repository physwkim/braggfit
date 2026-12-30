//! The steps of a refinement on the left, and what they open.

use braggfit::engine::State;
use braggfit::gui::steps::{NUMBERED, words};
use braggfit::gui::window::{Drawer, Side};
use braggfit::project::groups::Group;
use egui::accesskit::Role;
use egui::{Key, Modifiers};
use egui_kittest::kittest::Queryable as _;
use serde_json::json;

use crate::common::{Client, cif, folder, many_phases, project, save, two_patterns};
use crate::reach::{changes, enters};
use crate::screen::{SIZES, Screen};

pub fn press(screen: &mut Screen, key: Key) {
    screen.harness.key_press_modifiers(Modifiers::COMMAND, key);
    screen.harness.run_steps(3);
}

fn refined(screen: &Screen) -> Vec<String> {
    let params = &screen.session().view().snapshot.params;
    let refined = params
        .iter()
        .filter(|(_, param)| matches!(param.state, State::Free { .. }));
    refined.map(|(name, _)| name.clone()).collect()
}

#[test]
fn a_step_lists_what_the_tool_lists() {
    let path = folder("lists").join("p.json");
    save(&two_patterns(300), &path);
    let mut screen = Screen::opened("lists", &path, SIZES[1]);
    screen.tool("AI client");
    screen.click("Let an AI client in");
    screen.until("server", |s| s.session().place().server.is_some());
    let client = Client::new(screen.session().place().server.as_ref().unwrap());
    let all: Vec<String> = {
        let params = &screen.session().view().snapshot.params;
        params.keys().cloned().collect()
    };
    let mut seen = Vec::new();
    for group in Group::ALL {
        let listed = client.call("list_parameters", json!({ "group": group }));
        let listed = listed.unwrap()["parameters"].clone();
        let names = listed.as_array().unwrap().iter();
        let names: Vec<String> = names
            .map(|row| row["name"].as_str().unwrap().to_owned())
            .collect();
        if group == Group::More && names.is_empty() {
            continue;
        }
        screen.click(words(group).0);
        for name in &all {
            let label = format!("refine {name}");
            let row = screen.harness.query_by_label(&label).is_some();
            assert_eq!(row, names.contains(name), "{name} in {group:?}");
        }
        seen.extend(names);
    }
    seen.sort();
    assert_eq!(seen, all);
}

#[test]
fn the_box_of_a_step_refines_and_fixes_it() {
    let path = folder("box").join("p.json");
    save(&project(300), &path);
    let mut screen = Screen::opened("box", &path, SIZES[0]);
    screen.click("refine step 5 Cell");
    screen.until("cell", |s| !refined(s).is_empty());
    assert_eq!(refined(&screen), ["g/a", "g/b", "g/c"]);
    // The step shown stays: the box is no choice of it.
    assert_eq!(screen.harness.state().side, Side::Step(Group::Data));

    // Of the atoms those that a first refinement takes, not the occupancies.
    screen.click("refine step 7 Atoms");
    screen.until("atoms", |s| refined(s).len() > 3);
    let atoms = refined(&screen);
    assert!(atoms.contains(&"g/Pb1/x".to_owned()), "{atoms:?}");
    assert!(
        !atoms.iter().any(|name| name.ends_with("/occ")),
        "{atoms:?}"
    );

    screen.click("refine step 5 Cell");
    screen.until("fixed", |s| !refined(s).contains(&"g/a".to_owned()));
    assert_eq!(refined(&screen).len(), atoms.len() - 3);

    // One click is one step back, however many it changed.
    press(&mut screen, Key::Z);
    screen.until("undone", |s| refined(s) == atoms);
    press(&mut screen, Key::Z);
    screen.until("undone", |s| refined(s) == ["g/a", "g/b", "g/c"]);
}

/// The dash of the box alone does not say that something was left fixed, nor what.
#[test]
fn a_step_says_what_its_box_leaves_out() {
    let path = folder("left").join("p.json");
    save(&project(300), &path);
    let mut screen = Screen::opened("left", &path, SIZES[0]);
    screen.click("refine step 7 Atoms");
    screen.until("atoms", |s| !refined(s).is_empty());
    let step = {
        let rows = &screen.session().view().rows;
        braggfit::gui::steps::Step::of(rows, Group::Atoms)
    };
    assert!(!step.left.is_empty());
    let count = format!("{}/{}", step.refined, step.rows.len());
    assert!(screen.sees(&count), "{}", screen.names());
    screen.picture("left-list");
    screen.click("7 Atoms");
    screen.until("the step", |s| s.sees("The box of the step leaves out"));
    screen.picture("left-step");
}

#[test]
fn only_what_is_there_is_ticked() {
    let ticks = |screen: &Screen| screen.harness.query_all_by_label("✔").count();
    assert_eq!(ticks(&Screen::new("empty", None)), 0);
    let path = folder("ticks").join("p.json");
    save(&project(300), &path);
    assert_eq!(ticks(&Screen::opened("ticks", &path, SIZES[0])), 2);
}

#[test]
fn keys_choose_steps_and_open_the_drawer() {
    let path = folder("keys").join("p.json");
    save(&project(300), &path);
    let mut screen = Screen::opened("keys", &path, SIZES[0]);
    let keys = [
        Key::Num1,
        Key::Num2,
        Key::Num3,
        Key::Num4,
        Key::Num5,
        Key::Num6,
        Key::Num7,
    ];
    screen.click("Close the side");
    screen.harness.run_steps(3);
    assert!(screen.harness.query_by_label("Load data…").is_none());
    screen.picture("folded");
    for (key, group) in keys.into_iter().zip(NUMBERED) {
        press(&mut screen, key);
        assert_eq!(screen.harness.state().side, Side::Step(group));
        assert!(screen.sees(words(group).1));
    }
    // A step chosen opens what was folded.
    assert!(screen.harness.query_by_label("Close the side").is_some());

    let opened = |screen: &Screen| screen.harness.state().drawer_open;
    assert!(!opened(&screen));
    press(&mut screen, Key::J);
    assert!(opened(&screen) && screen.sees("Nothing was refined yet."));
    screen.click("History");
    assert_eq!(screen.harness.state().drawer, Drawer::History);
    let height = |screen: &Screen| {
        let node = screen
            .harness
            .get_by_role_and_label(Role::Button, "History");
        node.rect().top()
    };
    let before = height(&screen);
    screen.harness.run_steps(30);
    assert_eq!(height(&screen), before);
    screen.click("History");
    assert!(!opened(&screen));
    press(&mut screen, Key::J);
    assert!(opened(&screen) && screen.sees("Changes since"));
}

#[test]
fn a_phase_is_added_from_the_steps() {
    let path = folder("add").join("p.json");
    save(&project(300), &path);
    let mut screen = Screen::opened("add", &path, SIZES[0]);
    let phases = |s: &Screen| {
        let snapshot = &s.session().view().snapshot;
        snapshot.experiment.patterns[0].setup.phases.len()
    };
    assert_eq!(phases(&screen), 1);
    screen.pick(&cif());
    screen.click("+ Phase");
    screen.until("phase", |s| phases(s) == 2);
}

#[test]
fn the_model_stays_in_sight_below_many_parameters() {
    let path = folder("many").join("p.json");
    save(&many_phases(300, 40), &path);
    for size in SIZES {
        let mut screen = Screen::opened("many", &path, size);
        screen.click("3 Scale, bkg");
        screen.harness.run_steps(3);
        let label = "Add part";
        let bottom = screen.node(label).rect().bottom();
        assert!(bottom < size[1], "{bottom}");
        screen.picture("many-scales");
    }
}

#[test]
fn the_curves_keep_their_height_above_the_open_lower_part() {
    let path = folder("low").join("p.json");
    save(&project(2000), &path);
    let mut screen = Screen::opened("low", &path, [960.0, 600.0]);
    for part in ["Result", "History", "Series"] {
        screen.drawer(part);
        let height = screen.node(part).rect().top() - screen.node("observed").rect().top();
        assert!(height > 310.0, "{height} above {part}");
    }
    screen.node("Refine all files").scroll_to_me();
    screen.harness.run_steps(20);
    let button = screen.node("Refine all files").rect();
    assert!(button.bottom() < 600.0, "{button}");
}

/// Steps 1 and 2 have what every refinement needs. The rest is under Tools, and in its step from
/// when it is used.
#[test]
fn a_step_shows_what_is_used() {
    let folder = folder("used-start");
    let path = folder.join("start.json");
    save(&two_patterns(600), &path);
    let mut screen = Screen::opened("used", &path, SIZES[0]);
    screen.click("1 Data");
    screen.harness.run_steps(3);
    for text in [
        "Load data…",
        "Load instrument…",
        "wavelengths (Å)",
        "weighting",
    ] {
        assert!(screen.sees(text), "{text}:\n{}", screen.names());
    }
    for text in ["times of flight", "energies", "list of", "Add correction"] {
        assert!(!screen.sees(text), "{text}:\n{}", screen.names());
    }
    screen.click("2 Phases");
    screen.until("the structure", |s| s.sees(" operation"));
    screen.picture("step-phases");
    for text in ["space group", "Pb1", "occupancy", "Add from CIF…"] {
        assert!(screen.sees(text), "{text}:\n{}", screen.names());
    }
    for text in [
        "scattering curve",
        "Make body",
        "Modulation of",
        "Magnetic",
        "µm",
    ] {
        assert!(!screen.sees(text), "{text}:\n{}", screen.names());
    }

    screen.tool("Corrections");
    changes(&mut screen, "correction", |s| {
        s.click("Add correction");
        s.take("March-Dollase");
    });
    screen.click("1 Data");
    screen.until("in its step", |s| s.sees("Remove March-Dollase"));
    screen.tool("Restraints");
    enters(&mut screen, "add restraint", "g: Pb1 - O1 = 2.5 +- 0.02");
    screen.click("2 Phases");
    screen.until("in its step", |s| s.sees("Remove restraint 1"));
}

/// B of the whole phase and the wavelength of the second line, added, found in their steps with
/// what they are, and freed there.
#[test]
fn an_overall_b_and_the_wavelength_of_a_line_stand_in_their_steps() {
    let path = folder("overall").join("p.json");
    save(&project(300), &path);
    let mut screen = Screen::opened("overall", &path, SIZES[0]);
    screen.click("1 Data");
    enters(&mut screen, "another line pattern: line", "1.0025, 0.5");
    screen.tool("Corrections");
    for kind in [
        "Overall B of a phase",
        "Wavelength of another line",
        "Intensity of another line",
    ] {
        changes(&mut screen, "correction", |s| {
            s.reach("Add correction");
            s.click("Add correction");
            s.take(kind);
        });
    }
    screen.settle();
    screen.picture("overall-corrections");
    for (step, name, about) in [
        ("7 Atoms", "g/b_overall", "FullProf: Bov"),
        ("1 Data", "pattern/wavelength2", "this emission line alone"),
        ("1 Data", "pattern/ratio2", "over that of the first"),
    ] {
        screen.click(step);
        let label = format!("refine {name}");
        changes(&mut screen, "state", |s| s.click(&label));
        assert!(refined(&screen).contains(&name.to_owned()));
        let shown = screen.harness.query_all_by_label(name).next().unwrap();
        shown.hover();
        screen.until("what it is", |s| s.sees(about));
        screen.picture(&format!("overall-{}", &step[2..]));
    }
}
