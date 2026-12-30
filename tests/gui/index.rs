//! The search for a cell in the window.

use std::path::Path;
use std::sync::Arc;

use braggfit::gui::session::{Action, Session, Subject};
use braggfit::gui::window::Side;
use braggfit::io::Pattern;
use braggfit::project::{End, Project};
use serde_json::{Value, json};

use crate::cell::counts;
use crate::common::{Client, folder, save, setup, until};
use crate::screen::{SIZES, Screen};

const CELL: [f64; 6] = [6.60, 6.60, 5.98, 90.0, 90.0, 90.0];
const FOREIGN: f64 = 24.9;

fn measured() -> Project {
    let mut setup = setup(6000, 1.0);
    setup.phases.clear();
    let two_theta = setup.data.two_theta.clone();
    let body = |hkl: [i32; 3]| hkl.iter().sum::<i32>() % 2 == 0;
    setup.data = Arc::new(Pattern {
        intensity: counts(&two_theta, CELL, body, 0.03, &[FOREIGN]),
        two_theta,
        sigma: None,
    });
    Project::new(setup).unwrap()
}

/// What a client gets from the same file: the cells, their comparison, the cell of the fit and the
/// peaks that the first cell leaves.
fn by_client(input: &Path) -> [Value; 4] {
    let folder = input.parent().unwrap().to_owned();
    let session = Session::start(folder, Arc::new(braggfit::cli::read), None, || {}).unwrap();
    session.send(Action::Serve(0), session.view().now(), Subject::Window);
    let client = Client::looking(&until("server", || session.place().server.clone()));
    let opened = client.call("open_project", json!({ "path": input, "base_revision": 0 }));
    let base = opened.unwrap()["revision"].clone();
    let found = client.call("find_peaks", json!({ "base_revision": base }));
    let base = found.unwrap()["revision"].clone();
    let started = client.call("index", json!({ "base_revision": base }));
    let job = started.unwrap()["job"].clone();
    let ended = |job: &Value, key: &str| {
        until(key, || {
            let status = client.call("job_status", json!({ "job": job })).unwrap();
            assert_ne!(status["state"], "failed", "{status}");
            (!status[key].is_null()).then_some(status)
        })
    };
    let found = ended(&job, "cells");
    let started = client.call("compare_cells", json!({ "base_revision": base }));
    let compared = ended(&started.unwrap()["job"], "candidates");
    let added = client.call("add_cell", json!({ "base_revision": base, "name": "new" }));
    let base = added.unwrap()["revision"].clone();
    let fit = json!({ "base_revision": base, "method": "le_bail" });
    let started = client.call("refine", fit);
    let job = started.unwrap()["job"].clone();
    let done = until("fit", || {
        let status = client.call("job_status", json!({ "job": job })).unwrap();
        (status["state"] != "running").then_some(status)
    });
    assert_eq!(done["state"], "converged", "{done}");
    let fitted = client.call("get_result", json!({})).unwrap();
    let base = client.call("list_peaks", json!({})).unwrap()["revision"].clone();
    let rest = json!({ "base_revision": base, "change": { "rest": { "job": found["job"] } } });
    let rest = client.call("edit_peaks", rest).unwrap();
    [found, compared, fitted, rest]
}

#[test]
fn a_cell_is_found_and_marks_the_peaks() {
    let path = folder("index").join("p.json");
    save(&measured(), &path);
    let mut screen = Screen::opened("index", &path, SIZES[0]);
    screen.tool("Cell from the peaks");
    screen.settle();
    assert!(screen.sees("Find the peaks first."));
    screen.click("Show the peaks");
    screen.settle();
    assert_eq!(screen.harness.state().side, Side::Peaks);
    screen.click("Find the peaks");
    let count = |s: &Screen| s.session().view().snapshot.peaks("pattern").len();
    screen.until("peaks", |s| count(s) > 10);
    let before = screen.session().view().snapshot.revision;

    screen.tool("Cell from the peaks");
    screen.settle();
    screen.typed("cell lines", "many");
    screen.click("Look for the cell");
    screen.settle();
    assert!(screen.sees("⚠ “many” is not a whole number"));
    screen.typed("cell lines", "20");
    screen.click("What is known of the cell");
    screen.settle();
    screen.typed("cell weight g/mol", "200");
    screen.click("Look for the cell");
    screen.settle();
    assert!(screen.sees("⚠ weight and density go together"));
    screen.typed("cell weight g/mol", "");
    screen.typed("cell longest a, b, c Å", "7, 7, 6.5");
    screen.typed("cell try only", "6.61 6.61 5.97 90 90");
    screen.click("Look for the cell");
    screen.settle();
    assert!(screen.sees("⚠ “6.61 6.61 5.97 90 90”: a cell is a, b, c, α, β, γ"));
    screen.typed("cell try only", "6.61 6.61 5.97 90 90 90");
    screen.click("Look for the cell");
    screen.until("the given cell", |s| {
        let view = s.session().view();
        view.indexed().is_some_and(|found| found.cells.len() == 1)
    });
    screen.settle();
    screen.picture("index-known");
    screen.typed("cell try only", "");
    let file = path.with_file_name("found.sum");
    let line =
        "20 60.1 260.8 1.00 P ONE/log 1Jan20 02:40:54 Tet__1 6.61 6.61 5.97 90 90 90 oxide\n";
    std::fs::write(&file, "nothing\n").unwrap();
    screen.pick(&file);
    screen.click("From .sum…");
    screen.settle();
    assert!(!screen.names().contains("6.61 6.61 5.97"));
    std::fs::write(&file, line).unwrap();
    screen.pick(&file);
    screen.click("From .sum…");
    screen.settle();
    screen.picture("index-summary");
    let job = |s: &Screen| s.session().view().index.as_ref().map(|job| job.id);
    let last = job(&screen);
    screen.click("Look for the cell");
    screen.until("the cell of the summary", |s| {
        let found = s.session().view().indexed().map(|found| found.cells.len());
        job(s) != last && found == Some(1)
    });
    screen.typed("cell try only", "");
    screen.typed("cell known zones", "6.60 5.98");
    screen.click("Look for the cell");
    screen.settle();
    assert!(screen.sees("⚠ “6.60 5.98”: a zone is two spacings and the angle between"));
    screen.typed("cell known zones", "6.60 5.98 90");
    screen.click("trial");
    screen.click("dichotomy");
    screen.click("zones");
    screen.click("Look for the cell");
    screen.until("zones", |s| {
        let view = s.session().view();
        (view.indexed()).is_some_and(|found| !found.zones.is_empty())
    });
    screen.settle();
    screen.click("Zones: 1");
    screen.settle();
    screen.picture("index-zones");
    screen.click("trial");
    screen.click("dichotomy");
    screen.click("zones");
    screen.typed("cell known zones", "");
    screen.typed("cell longest a, b, c Å", "");
    screen.click("What is known of the cell");
    screen.click("Look for the cell");
    screen.until("cells", |s| {
        let view = s.session().view();
        (view.indexed()).is_some_and(|found| !found.cells[0].methods.is_empty())
    });
    screen.settle();
    screen.picture("index");

    let view = screen.session().view().clone();
    let found = view.indexed().unwrap();
    let best = &found.cells[0];
    for (own, known) in best.cell.iter().zip(CELL) {
        assert!((own - known).abs() < 0.01, "{:?}", best.cell);
    }
    assert_eq!(view.snapshot.revision, before);
    let [theirs, compared, fitted, rest] = by_client(&path);
    assert_eq!(theirs["cells"].as_array().unwrap().len(), found.cells.len());
    assert_eq!(theirs["cells"][0]["constants"], json!(best.cell));
    let marks = &screen.harness.state().plot.peaks;
    let left: Vec<f64> = marks.iter().filter(|m| !m.used).map(|m| m.at).collect();
    assert_eq!(left.len(), 1, "{left:?}");
    assert!((left[0] - FOREIGN).abs() < 0.01, "{left:?}");
    assert!(screen.sees("Cell 1"));

    screen.click("Compare the cells");
    screen.until("comparison", |s| {
        let view = s.session().view();
        view.compared().is_some_and(|job| job.end.is_some())
    });
    screen.settle();
    screen.picture("compare");
    let view = screen.session().view().clone();
    assert_eq!(view.snapshot.revision, before);
    let Some(End::Compare { compared: own, .. }) = &view.compared().unwrap().end else {
        panic!("the end of a comparison");
    };
    let first = &own.candidates[0];
    let theirs = &compared["candidates"][0];
    assert_eq!(theirs["behind"], json!(first.behind));
    assert_eq!(theirs["groups"][0]["hall"], json!(first.groups[0].hall));
    assert!(first.groups.iter().any(|own| own.symbol == "I 4/m m m"));

    screen.typed("phase of the cell", "new");
    screen.click("Le Bail fit");
    let ended = |s: &Screen| s.session().view().refinement.as_ref()?.end.clone();
    screen.until("fit", |s| ended(s).is_some());
    screen.settle();
    screen.picture("le-bail");
    let Some(End::Refined { outcome, committed }) = ended(&screen) else {
        panic!("the end of a refinement");
    };
    assert!(committed.is_some());
    let theirs = fitted["patterns"][0]["factors"]["rwp_percent"]
        .as_f64()
        .unwrap();
    assert!(
        (theirs - 100.0 * outcome.factors.rwp).abs() < 1.0e-6,
        "{fitted}"
    );
    let view = screen.session().view().clone();
    for (name, known) in [("new/a", CELL[0]), ("new/c", CELL[2])] {
        let own = view.snapshot.params[name].value;
        assert!((own - known).abs() < 0.001, "{name} {own}");
    }

    screen.click("Go on with the rest");
    let used = |s: &Screen| -> Vec<bool> {
        let peaks = s.session().view().snapshot.peaks("pattern").to_vec();
        peaks.iter().map(|peak| peak.used).collect()
    };
    screen.until("rest", |s| used(s).contains(&false));
    screen.settle();
    screen.picture("rest");
    let theirs = rest["peaks"].as_array().unwrap().iter();
    let theirs: Vec<bool> = theirs.map(|p| p["used"].as_bool().unwrap()).collect();
    assert_eq!(used(&screen), theirs);
    assert_eq!(theirs.iter().filter(|used| **used).count(), 1);
    let marks = screen.harness.state().plot.peaks.iter();
    assert_eq!(marks.map(|mark| mark.used).collect::<Vec<_>>(), theirs);
}

#[test]
fn a_plain_list_gives_a_cell_without_peaks() {
    let path = folder("index-list").join("p.json");
    save(&measured(), &path);
    let mut screen = Screen::opened("index-list", &path, SIZES[0]);
    screen.tool("Cell from the peaks");
    screen.settle();
    screen.click("A list of places instead");
    screen.settle();
    screen.click("2θ °");
    screen.settle();
    let angles = "21.357\n30.384\n37.441\n43.506\n48.956\n53.988\n63.217\n67.546";
    screen.typed("list of places", angles);
    screen.click("Look for the cell");
    screen.settle();
    assert!(screen.sees("⚠ angles need a wavelength"));
    screen.typed("list wavelength Å", "1.5406");
    screen.typed("list error", "0.01");
    screen.click("Look for the cell");
    screen.until("the cell of the list", |s| {
        let view = s.session().view();
        view.indexed().is_some_and(|found| !found.cells.is_empty())
    });
    screen.settle();
    screen.picture("index-list");
    let view = screen.session().view().clone();
    let found = view.indexed().unwrap();
    assert_eq!(found.pattern, None);
    let cell = &found.cells[0];
    assert!((cell.cell[0] - 4.157).abs() < 0.001, "{:?}", cell.cell);
    assert!(!screen.sees("Compare the cells"));
}
