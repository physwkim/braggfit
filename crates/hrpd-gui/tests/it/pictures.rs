//! Pictures of every panel, to be looked at.

use hrpd_gui::window::Tab;
use hrpd_project::{Command, Method};

use crate::common::{folder, many_phases, project, save, two_patterns};
use crate::screen::{SIZES, Screen};

const TABS: [(Tab, &str); 6] = [
    (Tab::Parameters, "parameters"),
    (Tab::Model, "model"),
    (Tab::Result, "result"),
    (Tab::History, "history"),
    (Tab::Sequence, "sequence"),
    (Tab::Ai, "ai"),
];

#[test]
fn an_empty_project() {
    for size in SIZES {
        let mut screen = Screen::sized("empty", None, size);
        screen.settle();
        for (tab, name) in TABS {
            screen.harness.state_mut().tab = tab;
            screen.harness.step();
            screen.harness.step();
            screen.picture(&format!("empty-{name}"));
        }
    }
}

#[test]
fn every_panel_with_two_patterns() {
    let folder = folder("two");
    let path = folder.join("two.json");
    let project = two_patterns(3000);
    for name in ["first/g/scale", "second/g/scale", "g/a"] {
        let state = hrpd_engine::State::Free {
            min: None,
            max: None,
        };
        let name = name.into();
        project.execute(Command::SetState { name, state }).unwrap();
    }
    let method = Method::Rietveld;
    project.execute(Command::Refine { method }).unwrap();
    let _ = project.job().unwrap().wait();
    save(&project, &path);
    for size in SIZES {
        let mut screen = Screen::opened("two", &path, size);
        for (tab, name) in TABS {
            screen.harness.state_mut().tab = tab;
            screen.harness.step();
            screen.harness.step();
            screen.picture(&format!("two-{name}"));
        }
    }
}

#[test]
fn excluded_regions() {
    let folder = folder("excluded");
    let path = folder.join("p.json");
    let project = project(3000);
    let pattern = project.snapshot().experiment.patterns[0].name.clone();
    let regions = vec![[21.0, 25.0], [24.0, 30.5], [40.0, 40.0]];
    let command = Command::SetExcluded { pattern, regions };
    project.execute(command).unwrap();
    save(&project, &path);
    for size in SIZES {
        let mut screen = Screen::opened("excluded", &path, size);
        screen.click("Model");
        screen.picture("excluded");
        screen.harness.state_mut().plot.zoom(20.0, 32.0);
        screen.harness.run_steps(3);
        screen.picture("excluded-close");
    }
}

#[test]
fn a_long_parameter_list() {
    let path = folder("long").join("long.json");
    save(&many_phases(500, 40), &path);
    for size in SIZES {
        let mut screen = Screen::opened("long", &path, size);
        screen.picture("long");
        screen.typed("filter", "p3*/a");
        assert!(screen.sees("10 of "));
        screen.picture("long-filtered");
    }
}

#[test]
fn an_error() {
    let path = folder("error").join("one.json");
    save(&project(2000), &path);
    for size in SIZES {
        let mut screen = Screen::opened("error", &path, size);
        screen.enter("g/a value", "abc");
        screen.enter("g/scale limits", "= 2 * {nothing/here}");
        screen.until("answer", |s| s.sees("nothing/here"));
        screen.picture("error");
    }
}
