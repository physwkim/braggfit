//! Size and strain from the list of peaks, in the window.

use std::sync::Arc;

use braggfit::io::Pattern;
use braggfit::project::peaks::Search;
use braggfit::project::williamson_hall::{Kind, WilliamsonHall};
use braggfit::project::{Command, Project};

use crate::common::{folder, save, setup, until};
use crate::pictures::no_clash;
use crate::screen::{SIZES, Screen};

/// Lorentz functions that widen by size and strain, and their list.
fn measured() -> Project {
    let mut setup = setup(6000, 1.0);
    setup.phases.clear();
    let two_theta = setup.data.two_theta.clone();
    let count = |(i, at): (usize, &f64)| {
        let peak = |n: i32| {
            let place = 18.0 + 5.3 * f64::from(n);
            let theta = (0.5 * place).to_radians();
            let fwhm = 0.06 / theta.cos() + 0.12 * theta.tan();
            4000.0 / (1.0 + ((at - place) / (0.5 * fwhm)).powi(2))
        };
        90.0 + (i * 37 % 11) as f64 + (0..11).map(peak).sum::<f64>()
    };
    setup.data = Arc::new(Pattern {
        intensity: two_theta.iter().enumerate().map(count).collect(),
        two_theta,
        sigma: None,
    });
    let project = Project::new(setup).unwrap();
    let find = Command::FindPeaks {
        pattern: "pattern".into(),
        search: Search {
            significance: 8.0,
            ..Search::default()
        },
    };
    project.execute(find).unwrap();
    project
}

#[test]
fn size_and_strain_of_the_list_are_drawn_and_written() {
    let path = folder("breadths").join("p.json");
    let project = measured();
    save(&project, &path);
    let theirs = WilliamsonHall::of(&project.snapshot(), "pattern", false).unwrap();
    let mut screen = Screen::opened("breadths", &path, SIZES[0]);
    screen.tool("Size and strain");
    screen.settle();
    assert!(screen.sees("11 peaks in use"), "{}", screen.names());
    screen.click("Draw the line");
    screen.until("the line", |s| s.sees("chi² of the line"));
    for (kind, title) in Kind::ALL
        .into_iter()
        .zip(["Williamson-Hall", "Average of size and strain"])
    {
        screen.click(title);
        screen.settle();
        let own = theirs.specimen(kind);
        for [value, esd] in [own.size.unwrap(), own.strain.unwrap()] {
            let told = braggfit::project::numbers::with_esd(value, Some(esd));
            assert!(screen.sees(&told), "{told}: {}", screen.names());
        }
        no_clash(&screen);
        screen.picture(match kind {
            Kind::WilliamsonHall => "williamson-hall",
            Kind::Average => "williamson-hall-average",
        });
    }

    let file = path.with_file_name("points.ass");
    screen.picks.lock().unwrap().push(vec![file.clone()]);
    screen.reach("Write a file…");
    screen.click("Write a file…");
    let written = until("the file", || {
        screen.settle();
        let text = std::fs::read_to_string(&file).ok();
        text.filter(|text| !text.is_empty())
    });
    assert_eq!(written, theirs.file(&file).unwrap());

    screen.reach("Take off the instrument");
    screen.click("Take off the instrument");
    screen.settle();
    assert!(!screen.sees("chi² of the line"));
    screen.click("Draw the line");
    screen.until("the second line", |s| s.sees("must come from a standard"));
}
