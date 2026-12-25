//! A pattern made into other data or integrated, in the window.

use hrpd_io::Pattern;
use hrpd_project::change::{Change, Source};

use crate::common::{folder, until};
use crate::pictures::no_clash;
use crate::screen::{SIZES, Screen};

/// A peak of height 900 at 12 on a level of 100.
fn hill() -> String {
    let point = |i: u32| {
        let x = 10.0 + 0.02 * f64::from(i);
        let height = 900.0 * (-(x - 12.0f64).powi(2) / 0.08).exp();
        format!("{x:.2} {:.1} 5\n", 100.0 + height)
    };
    (0..200).map(point).collect()
}

#[test]
fn the_slope_of_a_file_is_drawn_and_written() {
    let folder = folder("change-files");
    let file = folder.join("hill.xye");
    std::fs::write(&file, hill()).unwrap();

    let mut screen = Screen::sized("change", None, SIZES[0]);
    screen.tool("Pattern operations");
    screen.settle();
    screen.picks.lock().unwrap().push(vec![file.clone()]);
    screen.click("a file…");
    screen.until("the slope", |s| s.sees("they share points"));
    screen.enter("points of the parabola", "6");
    screen.settle();
    screen.settle();
    no_clash(&screen);
    screen.picture("change-slope");

    let slope = folder.join("slope.xye");
    screen.picks.lock().unwrap().push(vec![slope.clone()]);
    screen.reach("Write data…");
    screen.click("Write data…");
    let written = until("the file", || {
        screen.settle();
        std::fs::read_to_string(&slope)
            .ok()
            .filter(|text| !text.is_empty())
    });
    let source = Source::read(&file, None).unwrap();
    let made = Change::Derivative { points: 7 }.run(&source).unwrap();
    assert_eq!(written, made.file(&slope).unwrap());
    assert_eq!(Pattern::parse(&written).unwrap().two_theta.len(), 200);
}

#[test]
fn the_area_between_two_places_of_a_file_is_shown_with_its_background() {
    let folder = folder("area-files");
    let file = folder.join("hill.xye");
    std::fs::write(&file, hill()).unwrap();
    let mut screen = Screen::sized("area", None, SIZES[0]);
    screen.tool("Pattern operations");
    screen.settle();
    screen.picks.lock().unwrap().push(vec![file]);
    screen.click("a file…");
    screen.click("Area between limits");
    screen.until("the area", |s| s.sees("net area"));
    screen.enter("from of the integral", "10.9");
    screen.enter("to of the integral", "13.1");
    screen.settle();
    // 900 √(0.08 π) of the peak, and 2.2 × 100 below it.
    screen.until("the background", |s| s.sees("220("));
    assert!(screen.sees("451("));
    no_clash(&screen);
    screen.picture("change-area");
    screen.enter("to of the integral", "x");
    screen.settle();
    assert!(screen.sees("x is no place"));
}

#[test]
fn a_file_is_put_over_another_axis() {
    let folder = folder("axis-files");
    let file = folder.join("hill.xye");
    std::fs::write(&file, hill()).unwrap();
    let mut screen = Screen::sized("axis", None, SIZES[0]);
    screen.tool("Pattern operations");
    screen.settle();
    screen.picks.lock().unwrap().push(vec![file.clone()]);
    screen.click("a file…");
    screen.click("Another axis");
    screen.until("what is needed", |s| s.sees("angle:wavelength"));
    screen.enter("constants of the file", "1.5");
    screen.settle();
    screen.click("Q of the result");
    screen.until("the points", |s| s.sees("the intensities are as they were"));
    screen.settle();
    no_clash(&screen);
    screen.picture("change-axis");
    let moved = folder.join("q.xye");
    screen.picks.lock().unwrap().push(vec![moved.clone()]);
    screen.reach("Write data…");
    screen.click("Write data…");
    let written = until("the file", || {
        screen.settle();
        let text = std::fs::read_to_string(&moved).ok();
        text.filter(|text| !text.is_empty())
    });
    assert!(
        written.contains("# q_per_angstrom observed sigma"),
        "{written}"
    );
}
