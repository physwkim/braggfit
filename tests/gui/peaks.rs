//! The list of the peaks in the window.

use std::path::Path;
use std::sync::Arc;

use braggfit::engine::{Experiment, Line};
use braggfit::gui::session::{Action, Session, Subject};
use braggfit::gui::window::Side;
use braggfit::io::Pattern;
use braggfit::project::Project;
use braggfit::project::peaks::Listed;
use egui::pos2;
use serde_json::json;

use crate::common::{Client, folder, save, setup, until};
use crate::screen::{SIZES, Screen};

/// Peaks of 0.1° on a level, with a scatter that is the same in every run.
fn measured(places: &[f64]) -> Project {
    let mut setup = setup(3000, 1.0);
    setup.phases.clear();
    let two_theta = setup.data.two_theta.clone();
    let count = |(i, at): (usize, &f64)| {
        let top = |place: &f64| 3000.0 * (-((at - place) / 0.06).powi(2)).exp();
        90.0 + (i * 37 % 11) as f64 + places.iter().map(top).sum::<f64>()
    };
    setup.data = Arc::new(Pattern {
        intensity: two_theta.iter().enumerate().map(count).collect(),
        two_theta,
        sigma: None,
    });
    Project::new(setup).unwrap()
}

fn listed(screen: &Screen) -> Vec<Listed> {
    let snapshot = &screen.session().view().snapshot;
    snapshot.peaks("pattern").to_vec()
}

fn by_client(input: &Path) -> Vec<Listed> {
    let folder = input.parent().unwrap().to_owned();
    let session = Session::start(folder, Arc::new(braggfit::cli::read), None, || {}).unwrap();
    session.send(Action::Serve(0), session.view().now(), Subject::Window);
    let client = Client::looking(&until("server", || session.place().server.clone()));
    let opened = client.call("open_project", json!({ "path": input, "base_revision": 0 }));
    let revision = opened.unwrap()["revision"].clone();
    let find = json!({ "base_revision": revision, "significance": 8.0 });
    client.call("find_peaks", find).unwrap();
    until("the list", || {
        let peaks = session.view().snapshot.peaks("pattern").to_vec();
        (!peaks.is_empty()).then_some(peaks)
    })
}

/// Clicks between the top and the bottom of the curves at a place on their axis.
fn click_in_curves(screen: &mut Screen, place: f64) {
    let plot = &screen.harness.state().plot;
    let ((from, to), area) = (plot.range(), plot.areas[0]);
    let along = ((place - from) / (to - from)) as f32;
    let at = pos2(area.left() + along * area.width(), area.center().y);
    screen.harness.hover_at(at);
    screen.harness.step();
    screen.harness.drag_at(at);
    screen.harness.step();
    screen.harness.drop_at(at);
    screen.harness.run_steps(3);
}

#[test]
fn peaks_are_found_changed_and_exported() {
    let truth = [20.0, 28.3, 35.02, 47.7, 61.4];
    let path = folder("peaks").join("p.json");
    save(&measured(&truth), &path);
    let mut screen = Screen::opened("peaks", &path, SIZES[0]);
    screen.tool("Peaks of the pattern");
    screen.settle();
    assert!(screen.sees("No peaks yet."));

    screen.typed("peak stands out by", "8");
    screen.click("Find the peaks");
    screen.until("peaks", |s| listed(s).len() == 5);
    screen.settle();
    assert_eq!(listed(&screen), by_client(&path));
    for (own, place) in listed(&screen).iter().zip(truth) {
        assert!((own.peak.at - place).abs() < 1e-3, "{own:?}");
    }
    assert!(screen.sees("5 peaks, 5 used"));

    screen.click("Polynomial");
    screen.typed("smoothing points", "6");
    assert!(screen.sees("⚠ a parabola is fitted to an odd number of points, from 5 to 501"));
    screen.typed("smoothing points", "9");
    screen.settle();
    assert!(screen.sees("—\u{a0}smoothed"));
    screen.picture("peaks-smoothed");
    let plain = listed(&screen);
    let revision = screen.session().view().snapshot.revision;
    screen.click("Find the peaks");
    screen.until("peaks", |s| s.session().view().snapshot.revision > revision);
    screen.settle();
    assert_eq!(listed(&screen).len(), 5);
    for (now, own) in listed(&screen).iter().zip(&plain) {
        assert!((now.peak.at - own.peak.at).abs() < 1e-3, "{now:?}");
    }
    screen.click("None");
    screen.settle();
    assert!(!screen.sees("—\u{a0}smoothed"));

    screen.click("Use peak 2");
    screen.until("not used", |s| !listed(s)[1].used);
    screen.click("Remove peak 5");
    screen.until("removal", |s| listed(s).len() == 4);
    screen.enter("Place of peak 1", "20.01");
    screen.until("place", |s| listed(s)[0].by_hand);
    assert_eq!(listed(&screen)[0].peak.at, 20.01);

    screen.click_button("peaks");
    click_in_curves(&mut screen, 61.4);
    screen.until("a new peak", |s| listed(s).len() == 5);
    assert!((listed(&screen)[4].peak.at - 61.4).abs() < 1e-3);
    screen.settle();
    let before = listed(&screen);
    click_in_curves(&mut screen, 47.7);
    screen.settle();
    assert_eq!(listed(&screen), before);
    screen.picture("peaks");

    let shift = |on| {
        egui::Event::ModifiersChanged(match on {
            true => egui::Modifiers::SHIFT,
            false => egui::Modifiers::NONE,
        })
    };
    screen.harness.event(shift(true));
    click_in_curves(&mut screen, 35.02);
    screen.harness.event(shift(false));
    screen.until("removal in the curves", |s| listed(s).len() == 4);
    assert!(
        listed(&screen)
            .iter()
            .all(|own| own.peak.at != before[2].peak.at)
    );

    let file = path.with_file_name("list.txt");
    screen.pick(&file);
    screen.click("Export…");
    screen.until("the file", |_| file.exists());
    let text = std::fs::read_to_string(&file).unwrap();
    let snapshot = &screen.session().view().snapshot;
    assert_eq!(text, braggfit::mcp::peaks::text(snapshot, None).unwrap());
    let file = path.with_file_name("list.ito");
    screen.pick(&file);
    screen.click("Export…");
    screen.until("the input of ITO", |_| file.exists());
    let input = std::fs::read_to_string(&file).unwrap();
    assert!(input.ends_with("\n0\nEND\n"), "{input}");

    screen.click("Clear");
    screen.until("nothing", |s| listed(s).is_empty());
    screen.click("Undo");
    screen.until("undo", |s| listed(s).len() == 4);

    screen.harness.state_mut().side = Side::All;
    screen.settle();
    let state = screen.harness.state();
    assert!(state.plot.peaks.is_empty());
    assert_eq!(state.plot.drag, braggfit::gui::plot::Drag::Zoom);
}

#[test]
fn the_other_lines_of_a_chosen_peak_are_in_the_curves() {
    let path = folder("emission").join("p.json");
    let flat = measured(&[40.0]).snapshot();
    let mut experiment = Experiment::clone(&flat.experiment);
    experiment.patterns[0].setup.lines = vec![Line::sharp(1.5405929)];
    save(&Project::new(experiment).unwrap(), &path);
    let mut screen = Screen::opened("emission", &path, SIZES[0]);
    screen.tool("Peaks of the pattern");
    screen.click("Find the peaks");
    screen.until("a peak", |s| listed(s).len() == 1);
    screen.click("Show other lines");
    screen.typed("more wavelengths", "0.77, x");
    assert!(screen.sees("⚠"));
    screen.typed("more wavelengths", "0.77");
    screen.click_button("peaks");
    click_in_curves(&mut screen, 40.0);
    screen.settle();
    let names: Vec<_> = (screen.harness.state().plot.emissions.iter())
        .map(|line| line.name.clone())
        .collect();
    assert_eq!(names, ["Cu Kα2", "Cu Kβ", "W Lα", "0.77 Å"]);
    screen.enter("Error of peak 1", "0.2");
    screen.until("an error", |s| listed(s)[0].within == Some(0.2));
    screen.settle();
    assert!(screen.sees("typed; nothing for that of the fit"));
    screen.picture("other-lines");
    screen.enter("Error of peak 1", "");
    screen.until("no error", |s| listed(s)[0].within.is_none());
}
