//! A pattern that is a list of integrated intensities.

use hrpd_gui::window::Tab;

use crate::common::{folder, project, save};
use crate::list;
use crate::screen::{SIZES, Screen};

/// Nothing on the screen speaks of angles, a background or a region of one.
#[track_caller]
fn of_a_list(screen: &Screen) {
    for text in ["°", "2θ", "background", "drag"] {
        assert!(!screen.sees(text), "{text}");
    }
}

#[test]
fn a_list_is_plotted_against_what_is_calculated() {
    for size in SIZES {
        let folder = folder("list");
        let (path, file) = (folder.join("list.json"), folder.join("list.txt"));
        let project = project(60);
        list::write(&project, &file);
        project.execute(list::load(&file)).unwrap();
        save(&project, &path);
        let mut screen = Screen::opened("list", &path, size);
        of_a_list(&screen);
        let whole = |s: &Screen| {
            let data = &s.harness.state().plot.data;
            assert!(data.is_against());
            assert!(data.two_theta.is_sorted());
            (data.two_theta[0], *data.two_theta.last().unwrap())
        };
        let before = whole(&screen);
        screen.click("√ scale");
        screen.settle();
        let root = whole(&screen);
        assert!((root.1 - before.1.sqrt()).abs() < 1.0e-9 * root.1);
        screen
            .harness
            .hover_at(egui::pos2(size[0] * 0.3, size[1] * 0.3));
        screen.harness.run_steps(4);
        let readout = screen.harness.state().plot.readout.clone();
        assert!(readout.starts_with("reflection "), "{readout}");
        assert!(readout.contains(" ("), "{readout}");
        assert!(readout.contains("calculated "), "{readout}");

        screen.click("Parameters");
        screen.reach("refine g/scale");
        screen.click("refine g/scale");
        screen.click("Refine");
        screen.settle();
        screen.harness.state_mut().tab = Tab::Result;
        screen.until("result", |s| s.sees("Where the misfit is"));
        screen.settle();
        of_a_list(&screen);
        assert!(screen.sees("R(F) %"));
        screen.picture("list-result");
        screen.click("√ scale");
        screen.settle();
        screen.picture("list-linear");

        screen.click("Model");
        screen.settle();
        of_a_list(&screen);
        screen.picture("list-model");
        for text in ["Load data…", "Remove intensities"] {
            assert!(!screen.sees(text), "{text}");
        }
    }
}
