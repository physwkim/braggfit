//! A pattern made into other data or integrated, in the window.

use braggfit::io::Pattern;
use braggfit::project::change::{Change, Source};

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

#[test]
fn a_file_is_divided_by_the_efficiency_made_of_another() {
    let folder = folder("efficiency-files");
    let [file, own, even] = ["hill.xye", "own.xye", "even.xye"].map(|name| folder.join(name));
    std::fs::write(&file, hill()).unwrap();
    let mut screen = Screen::sized("efficiency", None, SIZES[0]);
    screen.tool("Pattern operations");
    screen.settle();
    let write = |screen: &mut Screen, path: &std::path::Path| {
        screen.settle();
        screen.picks.lock().unwrap().push(vec![path.to_owned()]);
        screen.reach("Write data…");
        screen.click("Write data…");
        until("the file", || {
            screen.settle();
            let text = std::fs::read_to_string(path).ok();
            text.filter(|text| !text.is_empty())
        })
    };
    screen.picks.lock().unwrap().push(vec![file.clone()]);
    screen.click("a file…");
    screen.click("Detector efficiency");
    screen.click("Make it from these points");
    screen.until("the points", |s| s.sees("not of the smoothed curve"));
    let made = write(&mut screen, &own);
    assert!(made.contains("# x efficiency sigma"), "{made}");
    screen.picks.lock().unwrap().push(vec![own.clone()]);
    screen.click("an efficiency file…");
    screen.until("the new points", |s| {
        s.sees("own.xye") && !s.sees("not of the smoothed curve")
    });
    no_clash(&screen);
    screen.picture("change-efficiency");
    let made = write(&mut screen, &even);
    assert!(
        made.contains("# hill.xye by the efficiency of own.xye"),
        "{made}"
    );
}

#[test]
fn a_column_of_a_file_is_moved_and_brought_to_steps() {
    let folder = folder("adjust-files");
    let file = folder.join("many.dat");
    let lines = hill().replace(" 5\n", " 5 7\n");
    std::fs::write(&file, lines).unwrap();
    let mut screen = Screen::sized("adjust", None, SIZES[0]);
    screen.tool("Pattern operations");
    screen.settle();
    screen.picks.lock().unwrap().push(vec![file]);
    screen.click("a file…");
    screen.until("the refusal", |s| s.sees("expected 2 or 3 columns"));
    screen.enter("read as of the file", "columns:1,2,4");
    screen.click("Shift, scale, steps");
    screen.enter("places + of the result", "0.5");
    screen.enter("step of the result", "0.1");
    screen.enter("parts of the background", "10");
    screen.until("the points", |s| s.sees("the background counts as exact"));
    no_clash(&screen);
    screen.picture("change-adjust");
    let made = folder.join("even.xye");
    screen.picks.lock().unwrap().push(vec![made.clone()]);
    screen.reach("Write data…");
    screen.click("Write data…");
    let written = until("the file", || {
        screen.settle();
        let text = std::fs::read_to_string(&made).ok();
        text.filter(|text| !text.is_empty())
    });
    assert!(
        written.starts_with("# many.dat (columns:1,2,4): places + 0.5, less a background"),
        "{written}"
    );
    let pattern = Pattern::parse(&written).unwrap();
    assert!((pattern.two_theta[1] - 10.6).abs() < 1.0e-9);
    screen.enter("step of the result", "x");
    screen.settle();
    assert!(screen.sees("step: x is no number"));
}
