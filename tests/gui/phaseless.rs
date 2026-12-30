//! The window with a pattern that has no phase.

use braggfit::engine::State;
use braggfit::gui::steps::NUMBERED;
use braggfit::gui::window::{Part, Side};
use braggfit::project::groups::Group;
use braggfit::project::{Command, Method, Project};

use crate::common::{folder, project, save};
use crate::screen::{SIZES, Screen};

#[test]
fn every_part_is_drawn_without_a_phase() {
    let mut setup = project(1500).snapshot().experiment.patterns[0]
        .setup
        .clone();
    setup.phases.clear();
    let bare = Project::new(setup).unwrap();
    let state = State::Free {
        min: None,
        max: None,
    };
    let name = "pattern/background/0".into();
    bare.execute(Command::SetState { name, state }).unwrap();
    let method = Method::Rietveld;
    bare.execute(Command::Refine { method }).unwrap();
    let done = bare.job().unwrap().wait();
    assert!(done.end.is_some());
    let path = folder("phaseless").join("p.json");
    save(&bare, &path);
    let mut screen = Screen::opened("phaseless", &path, SIZES[0]);
    let sides = (NUMBERED.map(Side::Step).into_iter())
        .chain(Part::TOOLS.map(Side::Part))
        .chain([
            Side::All,
            Side::Search,
            Side::Peaks,
            Side::Index,
            Side::Waves,
            Side::Ai,
        ]);
    for side in sides {
        screen.harness.state_mut().side = side;
        screen.settle();
        if matches!(side, Side::Step(Group::Phases)) {
            screen.picture("phaseless");
        }
    }
    for drawer in ["Result", "History", "Series"] {
        screen.drawer(drawer);
        screen.settle();
    }
    for example in braggfit::mcp::view::corrections() {
        if example.get("correlated_strain").is_none() && example.get("single").is_none() {
            continue;
        }
        screen.harness.state_mut().side = Side::Part(Part::Corrections);
        screen.settle();
        screen.click("Add correction");
        screen.take(&braggfit::gui::model::example_name(&example));
        screen.until("the refusal", |s| s.sees("phase 0, which is missing"));
    }
}
