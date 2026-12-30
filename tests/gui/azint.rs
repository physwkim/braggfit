//! The frames of an area detector in the window.

use braggfit::project::End;

use crate::common::{folder, input};
use crate::nxazint::Azint;
use crate::pictures::no_clash;
use crate::screen::Screen;

#[test]
fn a_new_refinement_one_frame_after_another_and_a_series_of_all() {
    let there = folder("azint");
    input(&there);
    let data = braggfit::io::Pattern::read(&there.join("data.xye")).unwrap();
    let times = |factor: f64| data.intensity.iter().map(|y| factor * y).collect();
    let mut file = Azint::new(data.two_theta.clone(), [1.0, 1.1, 1.2].map(times).to_vec());
    file.wavelength = Some(1.2);
    file.temperature = Some(vec![300.0, 290.0, 280.5]);
    let path = there.join("frames.h5");
    file.write(&path);

    let mut screen = Screen::new("azint-window", None);
    screen
        .harness
        .key_press_modifiers(egui::Modifiers::COMMAND, egui::Key::N);
    screen.until("form", |s| s.sees("New refinement"));
    let no_data = there.join("text.h5");
    std::fs::write(&no_data, "no numbers").unwrap();
    screen.pick(&no_data);
    screen.click("Choose data files…");
    screen.until("a refusal", |s| s.sees("⚠ not read"));
    screen.picture("azint-not-read");
    no_clash(&screen);
    screen.click("Remove text.h5");
    screen.pick(&path);
    screen.click("Choose data files…");
    screen.until("data", |s| s.sees("without σ"));
    screen.until("what the file does not say", |s| s.sees("Missing: weights"));
    assert!(screen.sees("of 3; Series refines the others one by one"));
    assert!(screen.sees("from the data file"));
    screen.picture("azint-new");
    no_clash(&screen);
    screen.click("Remove frames.h5");
    screen.until("nothing from the file", |s| {
        s.sees("Missing: data or a structure, wavelength, radiation, polarization, sampling")
    });

    screen.pick(&path);
    screen.click("Choose data files…");
    screen.until("data", |s| s.sees("without σ"));
    screen.pick(&there.join("g.cif"));
    screen.click("Choose CIF files…");
    screen.until("structure", |s| s.sees("Remove g.cif"));
    screen.click("weights");
    screen.click("the same for every point");
    screen.typed("Frame of the data files", "2");
    screen.click("Create");
    screen.until("project", |s| !s.session().view().rows.is_empty());
    screen.settle();
    let first = |screen: &Screen| {
        let snapshot = screen.session().view().snapshot.clone();
        snapshot.experiment.patterns[0].setup.data.intensity[0]
    };
    assert!((first(&screen) / file.frames[1][0] - 1.0).abs() < 1e-6);

    screen.click("Data");
    screen.pick(&path);
    screen.click("Load data…");
    screen.until("a choice", |s| s.sees("the file has 3 frames"));
    screen.settle();
    screen.enter("frame of new data", "3");
    screen.pick(&path);
    screen.click("Load data…");
    screen.until("other data", |s| {
        (first(s) / file.frames[2][0] - 1.0).abs() < 1e-6
    });
    screen.settle();

    screen.drawer("Series");
    screen.pick(&path);
    screen.click("Choose files…");
    screen.until("files", |s| s.sees("1 chosen"));
    screen.enter("frames of the series", "some");
    screen.until("a refusal", |s| s.sees("2 to 9"));
    screen.enter("frames of the series", "1 to 3 by 2");
    screen.click("Refine all files");
    screen.until("series", |s| {
        let view = s.session().view();
        matches!(
            view.job.as_ref().and_then(|job| job.end.as_ref()),
            Some(End::Sequence { .. })
        )
    });
    screen.settle();
    screen.picture("azint-series");
    assert!(screen.sees("2 of 2 frames done, 2 accepted"));
    assert!(screen.sees("frames.h5 #3"));
    screen.click("what to plot against");
    screen.click("sample/temperature (K)");
    screen.settle();
    screen.picture("azint-temperature");
    no_clash(&screen);

    screen.click("Side by side");
    screen.until("patterns", |s| s.sees("Combine"));
    screen.settle();
    let new = there.join("both.h5");
    screen.pick(&new);
    screen.click("Mean");
    screen.click("Write data…");
    screen.until("the file", |s| s.sees("mean of frames.h5 frame 1"));
    screen.settle();
    screen.picture("azint-combined");
    let offered = screen.offered.lock().unwrap().clone().unwrap();
    assert!(offered.ends_with("-combined.h5"), "{offered}");
    let kept = braggfit::io::Loaded::read(&new, None)
        .unwrap()
        .azint
        .unwrap();
    assert_eq!(kept.wavelength, Some(1.2));
    let temperature = &kept.values[0];
    assert_eq!(temperature.0.name, "sample/temperature");
    assert_eq!(temperature.1, 290.25);
}
