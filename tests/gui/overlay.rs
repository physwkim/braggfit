//! The curves of two snapshots in one plot.

use braggfit::engine::State;
use braggfit::project::{Command, Method, Project};
use egui_kittest::kittest::Queryable as _;
use serde_json::json;

use crate::common::{Client, folder, project, save};
use crate::screen::{SIZES, Screen};

/// The last snapshot is of a refinement, the one before it is lower and displaced.
fn refined() -> Project {
    let project = project(3000);
    for name in ["g/scale", "g/a", "pattern/background/0"] {
        let (name, state) = (
            name.into(),
            State::Free {
                min: None,
                max: None,
            },
        );
        project.execute(Command::SetState { name, state }).unwrap();
    }
    for (name, value) in [("g/a", 6.008), ("g/scale", 1.2)] {
        let name = name.into();
        project.execute(Command::Set { name, value }).unwrap();
    }
    let method = Method::Rietveld;
    project.execute(Command::Refine { method }).unwrap();
    let _ = project.job().unwrap().wait();
    project
}

#[test]
fn two_snapshots_are_laid_over_each_other() {
    let folder = folder("overlay");
    let path = folder.join("p.json");
    save(&refined(), &path);
    let mut screen = Screen::opened("overlay", &path, SIZES[0]);
    screen.harness.state_mut().plot.zoom(33.0, 36.5);
    screen.drawer("History");
    screen.settle();
    screen.picture("history-two");

    let lines = &screen.session().view().lines;
    let [.., before, last] = &lines[..] else {
        panic!("{}", lines.len());
    };
    let (before, last) = (before.revision, last.revision);
    screen.click("Overlay");
    screen.settle();
    screen.picture("overlay");
    assert!(screen.sees(&format!("Overlaid with snapshot {before}")));
    let plot = &screen.harness.state().plot;
    let (id, other) = plot.other.as_ref().unwrap();
    assert_eq!(id.revision, before);
    let own = plot.data.calculated.as_ref().unwrap();
    let other = other.calculated.as_ref().unwrap();
    let highest = |curve: &[f64]| curve.iter().copied().fold(0.0, f64::max);
    let ratio = highest(&own.calculated) / highest(&other.calculated);
    assert!((1.5..2.1).contains(&ratio), "{ratio}");

    let (min, max) = plot.range();
    let (low, high) = plot.heights().unwrap();
    screen.pick(&folder.join("window.svg"));
    screen.click("Export");
    screen.click("Plot image…");
    screen.until("picture", |s| s.sees("wrote"));
    screen.tool("AI client");
    screen.click("Let an AI client in");
    screen.until("server", |s| s.session().place().server.is_some());
    let client = Client::new(screen.session().place().server.as_ref().unwrap());
    let same = json!({
        "min": min, "max": max, "intensities": [low, high], "against": before,
    });
    let asked = json!({ "kind": "plot", "path": "tool.svg", "plot": same });
    client.call("export", asked).unwrap();
    let read = |file: &str| std::fs::read_to_string(folder.join(file)).unwrap();
    let drawn = read("window.svg");
    assert!(drawn == read("tool.svg"));
    let title = format!("snapshot {last} against snapshot {before}");
    assert!(drawn.contains(&title), "{title}");

    screen.click("End the overlay");
    screen.settle();
    assert!(screen.harness.state().plot.other.is_none());
    assert!(
        (screen.harness)
            .query_all_by_label("End the overlay")
            .next()
            .is_none()
    );
}
