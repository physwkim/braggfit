//! A pattern made into other data, in the window.

use hrpd_io::Pattern;
use hrpd_project::change::{Change, Source};

use crate::common::{folder, until};
use crate::pictures::no_clash;
use crate::screen::{SIZES, Screen};

#[test]
fn the_slope_of_a_file_is_drawn_and_written() {
    let folder = folder("change-files");
    let hill = |i: u32| {
        let x = 10.0 + 0.02 * f64::from(i);
        let height = 900.0 * (-(x - 12.0f64).powi(2) / 0.08).exp();
        format!("{x:.2} {:.1} 5\n", 100.0 + height)
    };
    let file = folder.join("hill.xye");
    std::fs::write(&file, (0..200).map(hill).collect::<String>()).unwrap();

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
