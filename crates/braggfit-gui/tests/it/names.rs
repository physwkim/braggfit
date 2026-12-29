//! The names and values of other programs, the explanations, and finding things by any name.

use braggfit_engine::State;
use braggfit_gui::notation::Notation;
use braggfit_gui::table::{Only, filter};
use braggfit_gui::window::{Drawer, Side};
use braggfit_project::groups::Group;
use egui::Key;
use egui::accesskit::Toggled;
use egui_kittest::kittest::{NodeT as _, Queryable as _};
use serde_json::{Value, json};

use crate::common::{Client, folder, project, save, two_patterns};
use crate::pictures::no_clash;
use crate::screen::{SIZES, Screen};
use crate::steps::press;

fn choose(screen: &mut Screen, from: Notation, to: &str) {
    screen.click_button(&format!("Notation: {}", from.word()));
    screen.click(to);
    screen.harness.key_press(Key::Escape);
    screen.harness.run_steps(3);
}

fn key(screen: &mut Screen, key: Key) {
    screen.harness.key_press(key);
    screen.harness.run_steps(3);
}

/// Types into the field of Find, which has the focus.
fn look_for(screen: &mut Screen, text: &str) {
    press(screen, Key::K);
    screen.node("find").type_text(text);
    screen.harness.run_steps(3);
}

fn chosen(screen: &Screen, label: &str) -> bool {
    screen.node(label).accesskit_node().toggled() == Some(Toggled::True)
}

fn shown(screen: &Screen, label: &str) -> f64 {
    let text = screen.node(label).value().unwrap();
    let text = text.split('(').next().unwrap();
    text.trim().parse().unwrap()
}

fn param(screen: &Screen, name: &str) -> (f64, State) {
    let view = screen.session().view();
    let param = &view.snapshot.params[name];
    (param.value, param.state.clone())
}

#[test]
fn a_pcr_file_is_shown_with_its_own_numbers() {
    let source = std::path::Path::new(env!("CARGO_MANIFEST_DIR"));
    let source = source.join("../braggfit-pcr/tests/data/two-phases.pcr");
    let folder = folder("pcr");
    std::fs::copy(source, folder.join("model.pcr")).unwrap();
    let counts = "100 ".repeat(6001);
    std::fs::write(folder.join("some.dat"), format!("10 0.02 130\n{counts}\n")).unwrap();
    let mut screen = Screen::new("pcr-names", None);
    screen.pick(&folder.join("model.pcr"));
    screen.click("Import");
    screen.click("FullProf PCR…");
    screen.until("form", |s| s.sees("Import a FullProf PCR file"));
    screen.pick(&folder.join("some.dat"));
    screen.click("Choose data…");
    screen.until("data", |s| s.sees("some.dat"));
    screen.click("Import file");
    screen.until("import", |s| s.sees("Notes"));
    screen.click("Close the notes");
    screen.settle();
    choose(&mut screen, Notation::BraggFit, "FullProf");
    let view = screen.session().view();
    let of = |last: &str| {
        let mut names = view.snapshot.params.keys();
        let name = names.find(|name| name.ends_with(last)).unwrap();
        name.rsplit_once('/').unwrap().0.to_owned()
    };
    let widths = of("/U");
    let mut atoms = view.snapshot.params.keys();
    let atom = atoms.find(|name| name.ends_with("uiso") && name.contains("Zr"));
    let atom = atom.unwrap().strip_suffix("/uiso").unwrap();
    screen.click("6 Widths");
    // The numbers of the file.
    for (last, value) in [
        ("U", 0.012),
        ("V", -0.01),
        ("W", 0.009),
        ("X", 0.05),
        ("Y", 0.04),
    ] {
        let there = shown(&screen, &format!("{widths}/{last} value"));
        assert!((there - value).abs() < 1e-6, "{last}: {there}");
    }
    screen.click("7 Atoms");
    let there = shown(&screen, &format!("{atom}/Biso value"));
    assert!((there - 0.4).abs() < 1e-6, "{there}");
}

#[test]
fn values_and_limits_come_back_from_every_notation() {
    let path = folder("round").join("p.json");
    save(&two_patterns(300), &path);
    let mut screen = Screen::opened("round", &path, SIZES[0]);
    let view = screen.session().view();
    let named = |last: &str| {
        let mut names = view.snapshot.params.keys();
        names.find(|name| name.ends_with(last)).unwrap().clone()
    };
    let mut before = Notation::BraggFit;
    for notation in Notation::ALL {
        if notation != before {
            choose(&mut screen, before, notation.word());
        }
        before = notation;
        for (step, last, value) in [
            ("6 Widths", "/U", 0.0123),
            ("6 Widths", "/X", 0.0456),
            ("7 Atoms", "/uiso", 0.0078),
        ] {
            screen.click(step);
            let name = named(last);
            let other = notation.of(&screen.session().view().snapshot.experiment, &name);
            let typed = other.value(value);
            screen.enter(&format!("{} value", other.name), &format!("{typed}"));
            screen.until("value", |s| (param(s, &name).0 - value).abs() < 1e-12);
            screen.settle();
            let limits = format!("{} to {}", other.value(0.001), other.value(0.25));
            screen.enter(&format!("{} limits", other.name), &limits);
            screen.until("limits", |s| match param(s, &name).1 {
                State::Free {
                    min: Some(min),
                    max: Some(max),
                } => (min - 0.001).abs() < 1e-12 && (max - 0.25).abs() < 1e-12,
                _ => false,
            });
            screen.settle();
            // What is shown again gives the same when it is entered as it is.
            let revision = screen.session().view().snapshot.revision;
            let field = format!("{} limits", other.name);
            screen.click(&field);
            key(&mut screen, Key::Enter);
            screen.settle();
            let after = screen.session().view().snapshot.revision;
            assert_eq!(after, revision, "{field}");
            // For the next notation to have something to change.
            for _ in 0..2 {
                screen.click_button("Undo");
                screen.settle();
            }
        }
    }
}

#[test]
fn an_ai_client_reads_the_same_in_every_notation() {
    let path = folder("client").join("p.json");
    save(&project(300), &path);
    let mut screen = Screen::opened("client", &path, SIZES[1]);
    screen.tool("AI client");
    screen.click("Let an AI client in");
    screen.until("server", |s| s.session().place().server.is_some());
    let client = Client::new(screen.session().place().server.as_ref().unwrap());
    screen.click("refine step 3 Scale, bkg");
    screen.settle();
    screen.click_button("Refine");
    screen.until("result", |s| {
        let view = s.session().view();
        view.job.is_some() && view.running().is_none()
    });
    screen.settle();
    let read = || -> Vec<Value> {
        let call = |tool| client.call(tool, json!({})).unwrap();
        vec![call("list_parameters"), call("get_result")]
    };
    let first = read();
    assert_eq!(first[0]["units"], braggfit_project::units::NOTE);
    choose(&mut screen, Notation::BraggFit, "FullProf");
    assert_eq!(read(), first);
    choose(&mut screen, Notation::FullProf, "GSAS-II");
    assert_eq!(read(), first);
}

#[test]
fn a_filter_knows_the_other_names() {
    let project = two_patterns(300);
    let path = folder("filter").join("p.json");
    save(&project, &path);
    let screen = Screen::opened("filter", &path, SIZES[1]);
    let view = screen.session().view();
    let experiment = &view.snapshot.experiment;
    let found = |text: &str, notation| -> Vec<&str> {
        let found = filter(&view.rows, text, Only::All, experiment, notation);
        found.iter().map(|at| &*view.rows[*at].name).collect()
    };
    for notation in Notation::ALL {
        let biso = found("biso", notation);
        assert!(!biso.is_empty());
        assert!(biso.iter().all(|name| name.ends_with("uiso")), "{biso:?}");
        assert_eq!(found("UISO", notation), biso);
    }
}

#[test]
fn a_name_is_found_with_the_keys() {
    let path = folder("find").join("p.json");
    save(&two_patterns(300), &path);
    let mut screen = Screen::opened("find", &path, SIZES[0]);
    look_for(&mut screen, "biso");
    screen.picture("find-biso");
    // The commands that have to do with it come first.
    let view = screen.session().view();
    let uiso = view.rows.iter().find(|row| row.name.ends_with("uiso"));
    let uiso = uiso.unwrap().name.clone();
    let label = format!("go to {}", uiso.replace('/', " ▸ "));
    for _ in 0..12 {
        if chosen(&screen, &label) {
            break;
        }
        key(&mut screen, Key::ArrowDown);
    }
    assert!(chosen(&screen, &label));
    key(&mut screen, Key::Enter);
    assert!(screen.harness.query_by_label("find").is_none());
    assert_eq!(screen.harness.state().side, Side::Step(Group::Atoms));
    assert!(screen.sees(&format!("{uiso} value")));
    screen.picture("found-biso");

    look_for(&mut screen, "gof");
    key(&mut screen, Key::Enter);
    assert!(screen.harness.state().drawer == Drawer::Result);
    assert!(screen.harness.state().drawer_open);

    look_for(&mut screen, "lattice");
    key(&mut screen, Key::Enter);
    assert_eq!(screen.harness.state().side, Side::Step(Group::Cell));

    look_for(&mut screen, "zzz");
    assert!(screen.sees("Nothing has that name."));
    key(&mut screen, Key::Escape);
    assert!(screen.harness.query_by_label("find").is_none());
}

#[test]
fn a_found_row_far_down_comes_into_sight() {
    let path = folder("far").join("p.json");
    save(&crate::common::many_phases(300, 40), &path);
    let mut screen = Screen::opened("far", &path, SIZES[0]);
    let view = screen.session().view();
    let last = view.rows.iter().rfind(|row| row.group == Group::Scale);
    let last = last.unwrap().name.clone();
    screen.click("3 Scale, bkg");
    assert!(!screen.sees(&format!("{last} value")));
    look_for(&mut screen, &last);
    key(&mut screen, Key::Enter);
    screen.harness.run_steps(3);
    assert!(screen.sees(&format!("{last} value")), "{last}");
    screen.picture("found-far");
}

#[test]
fn the_choices_are_there_the_next_time() {
    let path = folder("kept").join("p.json");
    save(&project(300), &path);
    let mut screen = Screen::opened("kept", &path, SIZES[0]);
    choose(&mut screen, Notation::BraggFit, "FullProf");
    screen.click_button("Notation: FullProf");
    screen.click("한국어");
    key(&mut screen, Key::Escape);
    drop(screen);

    let mut screen = Screen::opened("kept", &path, SIZES[0]);
    assert!(screen.sees("Notation: FullProf"));
    screen.click("7 Atoms");
    let view = screen.session().view();
    let uiso = view.rows.iter().find(|row| row.name.ends_with("uiso"));
    let name = uiso.unwrap().name.replace("uiso", "Biso");
    let label = screen.harness.query_all_by_label(&name).next().unwrap();
    label.hover();
    screen.harness.run_steps(60);
    screen.picture("korean");
    drop(screen);

    let settings = path.parent().unwrap().join("settings/window.json");
    std::fs::write(&settings, "{ half").unwrap();
    let screen = Screen::opened("kept", &path, SIZES[0]);
    assert!(screen.sees("Notation: BraggFit"));
    assert!(screen.sees("the usual settings are used"));
    drop(screen);

    let old = r#"{ "notation": "Hrpd", "language": "Korean", "wavelength": null }"#;
    std::fs::write(&settings, old).unwrap();
    let screen = Screen::opened("kept", &path, SIZES[0]);
    assert!(screen.sees("Notation: BraggFit"));
    assert!(!screen.sees("the usual settings are used"));
}

#[test]
fn pictures_in_other_notations() {
    let path = folder("drawn").join("p.json");
    save(&two_patterns(300), &path);
    for size in SIZES {
        let mut screen = Screen::opened("drawn", &path, size);
        let now = match screen.sees("Notation: BraggFit") {
            true => Notation::BraggFit,
            false => Notation::Gsas,
        };
        choose(&mut screen, now, "FullProf");
        screen.click_button("Notation: FullProf");
        screen.picture("notation-menu");
        key(&mut screen, Key::Escape);
        for (step, name) in [("6 Widths", "widths"), ("7 Atoms", "atoms")] {
            screen.click(step);
            no_clash(&screen);
            screen.picture(&format!("fullprof-{name}"));
        }
        screen.click("refine step 6 Widths");
        screen.settle();
        screen.click_button("Refine");
        screen.until("result", |s| {
            let view = s.session().view();
            view.job.is_some() && view.running().is_none()
        });
        screen.drawer("Result");
        no_clash(&screen);
        screen.picture("fullprof-result");
        choose(&mut screen, Notation::FullProf, "GSAS-II");
        screen.click("6 Widths");
        screen.picture("gsas-widths");
        press(&mut screen, Key::K);
        screen.picture("find-empty");
    }
}
