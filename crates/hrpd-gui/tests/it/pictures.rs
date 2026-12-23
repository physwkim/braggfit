//! Pictures of every panel, to be looked at.

use std::path::Path;

use egui::{Rect, pos2};
use egui_kittest::Harness;
use hrpd_gui::plot::{colors, draw_marks};
use hrpd_gui::window::{Part, Side};
use hrpd_mcp::view::{Added, Mark, MarkRow, Scattering};
use hrpd_project::groups::Group;
use hrpd_project::{Command, Method};

use crate::common::{folder, many_phases, project, save, two_patterns};
use crate::screen::{SIZES, Screen};

/// The smallest window that is still to be of use.
pub const SMALL: [f32; 2] = [960.0, 600.0];

/// egui writes over the window where two parts of it have the same id.
pub fn no_clash(screen: &Screen) {
    for clipped in &screen.harness.output().shapes {
        if let egui::Shape::Text(text) = &clipped.shape {
            let text = text.galley.text();
            assert!(!text.contains(" use of "), "{text}");
        }
    }
}

/// Draws each step, each tool and each part of the drawer.
fn panels(screen: &mut Screen, name: &str) {
    let steps = Group::ALL.map(|group| (Side::Step(group), format!("{group:?}")));
    let others = [
        (Side::All, "all"),
        (Side::Search, "search"),
        (Side::Ai, "ai"),
    ];
    let others = others.map(|(side, word)| (side, word.to_owned()));
    let parts = Part::TOOLS.map(|part| (Side::Part(part), format!("tool-{part:?}")));
    for (side, word) in steps.into_iter().chain(others).chain(parts) {
        screen.harness.state_mut().side = side;
        screen.harness.run_steps(3);
        no_clash(screen);
        screen.picture(&format!("{name}-{}", word.to_lowercase()));
    }
    screen.harness.state_mut().side = Side::Step(Group::Cell);
    for part in ["Result", "History", "Series"] {
        screen.drawer(part);
        no_clash(screen);
        screen.picture(&format!("{name}-{}", part.to_lowercase()));
    }
}

#[test]
fn an_empty_project() {
    for size in SIZES.into_iter().chain([SMALL]) {
        let mut screen = Screen::sized("empty", None, size);
        screen.settle();
        panels(&mut screen, "empty");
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
    for size in SIZES.into_iter().chain([SMALL]) {
        let mut screen = Screen::opened("two", &path, size);
        panels(&mut screen, "two");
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
        screen.click("1 Data");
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
        screen.click("All parameters");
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
        screen.click("All parameters");
        screen.enter("g/a value", "abc");
        screen.enter("g/scale limits", "= 2 * {nothing/here}");
        screen.until("answer", |s| s.sees("nothing/here"));
        screen.picture("error");
    }
}

#[test]
fn magnetic_marks_stand_apart_from_nuclear_ones() {
    let mark = |two_theta: f64, added| Mark {
        two_theta,
        hkl: [1, 0, 0],
        added,
        d: 1.0,
    };
    let row = |phase: &str, scattering, marks| MarkRow {
        phase: phase.into(),
        scattering,
        marks,
    };
    let rows = vec![
        row(
            "oxide",
            Scattering::Nuclear,
            vec![mark(20.0, Added::Nothing)],
        ),
        row(
            "oxide",
            Scattering::Magnetic,
            vec![mark(60.0, Added::Wave(0))],
        ),
        row(
            "a long name",
            Scattering::Satellites,
            vec![mark(80.0, Added::Order(1))],
        ),
    ];
    for dark in [false, true] {
        let colors = colors(dark);
        let (ink, magnetic) = (colors.ink, colors.magnetic);
        let rows = rows.clone();
        let mut harness = Harness::builder()
            .with_size([300.0, 60.0])
            .build_ui(move |ui| {
                let strip = Rect::from_min_max(pos2(100.0, 3.0), pos2(200.0, 57.0));
                ui.painter()
                    .rect_filled(ui.ctx().content_rect(), 0.0, colors.surface);
                let to_x = |angle: f64| 100.5 + angle as f32;
                draw_marks(ui, strip, &rows, (0.0, 100.0), to_x, &colors);
            });
        harness.run();
        let image = harness.render().unwrap();
        let folder = Path::new(env!("CARGO_TARGET_TMPDIR")).join("hrpd-gui/pictures");
        std::fs::create_dir_all(&folder).unwrap();
        image
            .save(folder.join(format!("marks-{dark}.png")))
            .unwrap();
        for (x, row, color) in [(120, 0, ink), (160, 1, magnetic), (180, 2, magnetic)] {
            for other in 0..3 {
                let there = image.get_pixel(x, 13 + 16 * other).0 == color.to_array();
                assert_eq!(there, other == row, "{x}, line {other}, dark {dark}");
            }
        }
    }
}
