//! A pattern of times of flight.

use hrpd_engine::Sampling;
use hrpd_gui::window::Tab;

use crate::common::{folder, save, times};
use crate::screen::{SIZES, Screen};

/// Nothing on the screen speaks of angles.
#[track_caller]
fn of_times(screen: &Screen) {
    for text in ["°", "2θ"] {
        assert!(!screen.sees(text), "{text}");
    }
}

#[test]
fn a_pattern_of_times_of_flight_is_one_everywhere() {
    for size in SIZES {
        let path = folder("times").join("times.json");
        save(&times(), &path);
        let mut screen = Screen::opened("times", &path, size);
        of_times(&screen);
        let middle = egui::pos2(size[0] * 0.3, size[1] * 0.4);
        screen.harness.hover_at(middle);
        screen.harness.run_steps(4);
        let readout = screen.harness.state().plot.readout.clone();
        assert!(readout.starts_with("time "), "{readout}");
        assert!(!readout.contains(['°', 'θ']), "{readout}");
        let number = |text: &str| -> f64 { text.split(' ').next().unwrap().parse().unwrap() };
        let time = number(readout.strip_prefix("time ").unwrap());
        let (_, d) = readout.split_once("   d ").unwrap();
        assert!((number(d) - time / 5000.0).abs() < 2.0e-5, "{readout}");
        let (_, nearest) = readout.split_once("nearest ").unwrap();
        assert!(nearest.ends_with(" µs"), "{readout}");
        screen.picture("times");

        screen.click("Model");
        assert!(screen.sees("2100 points, time 8000 to "));
        for gone in ["wavelengths", "radius (mm)", "axial divergence", "widths"] {
            assert!(!screen.sees(gone), "{gone}");
        }
        let revision = |s: &Screen| s.session().view().snapshot.revision;
        for (field, text) in [
            ("exclude pattern: excluded", "15000 to 15300"),
            ("bin width (µs) pattern: sampling", "4"),
        ] {
            let before = revision(&screen);
            screen.reach(field);
            screen.enter(field, text);
            screen.until(field, |s| revision(s) > before);
        }
        let before = revision(&screen);
        screen.reach("Add part");
        screen.click("Add part");
        screen.click("points");
        screen.until("nodes", |s| revision(s) > before);
        let snapshot = std::sync::Arc::clone(&screen.session().view().snapshot);
        let setup = &snapshot.experiment.patterns[0].setup;
        assert_eq!(setup.sampling, Sampling::Bins { width: 4.0 });
        let nodes = setup.background_parts[0].range().unwrap();
        let data = &setup.data.two_theta;
        assert_eq!(nodes, [data[0], data[data.len() - 1]]);
        screen.settle();
        assert!(screen.sees("excluded (µs)"));
        of_times(&screen);
        screen.picture("times-background");
        screen.reach("Load data…");
        screen.settle();
        of_times(&screen);
        screen.picture("times-model");
        screen.reach("Remove time of flight");
        screen.settle();
        of_times(&screen);
        screen.picture("times-bank");
        screen.reach("Parameters of g");
        of_times(&screen);

        screen.click("Parameters");
        screen.reach("refine g/scale");
        screen.click("refine g/scale");
        screen.click("Refine");
        screen.settle();
        screen.harness.state_mut().tab = Tab::Result;
        screen.until("result", |s| s.sees("Where the misfit is"));
        screen.settle();
        assert!(screen.sees(" µs"));
        of_times(&screen);
        screen.picture("times-result");
        screen.click("History");
        assert!(screen.sees("pattern is in bins of width 4"));
        of_times(&screen);
    }
}
