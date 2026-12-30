//! A pattern that is a list of integrated intensities.

use braggfit::engine::{IntensityList, Setup, State, TermSpec, Weighting};

use crate::common::{folder, project, save};
use crate::list;
use crate::reach::{changes, chooses, enters, load_list, loads, moments};
use crate::screen::{SIZES, Screen};
use crate::search::search;

fn setup(screen: &Screen) -> Setup {
    let snapshot = &screen.session().view().snapshot;
    snapshot.experiment.patterns[0].setup.clone()
}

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

        screen.click("All parameters");
        assert!(matches!(
            screen.session().view().snapshot.params["g/scale"].state,
            State::Free { .. }
        ));
        screen.click("Refine");
        screen.settle();
        screen.drawer("Result");
        screen.until("result", |s| s.sees("Worst regions"));
        screen.settle();
        of_a_list(&screen);
        assert!(screen.sees("R(F) %"));
        screen.picture("list-result");
        screen.click("√ scale");
        screen.settle();
        screen.picture("list-linear");
        for name in ["merged.txt", "merged.int"] {
            let path = folder.join(name);
            screen.pick(&path);
            screen.click("Export");
            screen.click("Merged reflections of g in pattern…");
            screen.until(name, |s| s.sees(name));
            let text = std::fs::read_to_string(&path).unwrap();
            assert!(text.contains("120 observations, 120 unique"), "{text}");
        }

        screen.click("1 Data");
        screen.settle();
        of_a_list(&screen);
        screen.picture("list-model");
        for text in ["Load data…", "Remove intensities"] {
            assert!(!screen.sees(text), "{text}");
        }

        screen.tool("Search for a structure");
        screen.settle();
        screen.click("More about the search");
        screen.until("the rest of the form", |s| {
            s.sees("the list that the pattern is")
        });
        for (field, text) in [("runs", "1"), ("cycles", "1"), ("temperatures", "2")] {
            let field = format!("{field} of the search");
            screen.reach(&field);
            screen.typed(&field, text);
        }
        search(&mut screen);
        screen.until("solution", |s| s.sees("120 intensities of the list"));
    }
}

#[test]
fn a_list_is_loaded_refined_undone_and_reopened() {
    for size in SIZES {
        let folder = folder("loaded-list");
        let (path, file) = (folder.join("start.json"), folder.join("list.txt"));
        let project = project(60);
        list::write(&project, &file);
        save(&project, &path);
        let mut screen = Screen::opened("loaded-list", &path, size);
        screen.click("1 Data");
        load_list(&mut screen, "columns h k l F² σ", None, &file);
        screen.settle();
        of_a_list(&screen);
        screen.picture("list-form");

        chooses(&mut screen, "weighting pattern: weighting", "SHELX");
        enters(&mut screen, "a pattern: weights/shelx/a", "0.02");
        let weights = setup(&screen).weighting;
        assert!(matches!(weights, Some(Weighting::Shelx { a, .. }) if a == 0.02));
        chooses(&mut screen, "Add correction", "Extinction, anisotropic");
        screen.settle();
        screen.picture("list-corrections");
        let specs = |s: &Screen| {
            let terms = setup(s).terms;
            terms
                .iter()
                .filter_map(|term| term.spec())
                .collect::<Vec<_>>()
        };
        assert!(matches!(
            specs(&screen)[..],
            [TermSpec::Intensities(_), TermSpec::Extinction { .. }]
        ));

        screen.click("All parameters");
        assert!(
            screen
                .session()
                .view()
                .snapshot
                .params
                .contains_key("g/extinction11")
        );
        enters(&mut screen, "g/scale value", "1.9");
        assert!(matches!(
            screen.session().view().snapshot.params["g/scale"].state,
            State::Free { .. }
        ));
        let before = screen.session().view().snapshot.clone();
        changes(&mut screen, "refinement", |s| s.click("Refine"));
        let refined = screen.session().view().snapshot.clone();
        assert!((refined.params["g/scale"].value - 2.0).abs() < 0.05);

        let saved = folder.join("saved.h5");
        screen.pick(&saved);
        screen.click("Save as…");
        screen.until("file", |s| !s.session().unsaved());
        screen.drawer("History");
        changes(&mut screen, "undo", |s| {
            s.click(&format!("snapshot {}", before.revision));
            s.click("Go back to it");
        });
        assert_eq!(screen.session().view().snapshot.params, before.params);

        let screen = Screen::opened("loaded-list-again", &saved, size);
        let again = &screen.session().view().snapshot;
        assert_eq!(again.params, refined.params);
        assert_eq!(specs(&screen).len(), 2);
        of_a_list(&screen);
    }
}

#[test]
fn the_kinds_of_reflections_of_a_list_have_r_values() {
    let project = list::of_kinds(crate::common::setup(60, 1.0));
    let path = folder("kinds").join("p.json");
    save(&project, &path);
    let mut screen = Screen::opened("kinds", &path, SIZES[0]);
    screen.click("Refine");
    screen.drawer("Result");
    screen.until("kinds", |s| s.sees("Reflections of pattern"));
    for text in ["nuclear", "magnetic", "mixed", "R(F²) %", "20.00", "50.00"] {
        assert!(screen.sees(text), "{text}");
    }
    screen.settle();
    screen.picture("list-kinds");
}

#[test]
fn the_beam_of_flipping_ratios_is_typed_and_changed() {
    let folder = folder("flipping-ratios");
    let (path, file) = (folder.join("start.json"), folder.join("list.txt"));
    save(&project(60), &path);
    std::fs::write(&file, "1 1 1 1.2 0.01\n2 1 1 0.9 0.01\n").unwrap();
    let mut screen = Screen::opened("flipping-ratios", &path, SIZES[0]);
    screen.click("1 Data");
    chooses(&mut screen, "radiation pattern: radiation", "neutrons");
    moments(&mut screen, "0 0 0");
    screen.reach("Load a list of intensities…");
    screen.click("Load a list of intensities…");
    screen.settle();
    screen.reach("format of the list");
    screen.click("format of the list");
    screen.click("columns h k l F² σ");
    screen.settle();
    assert!(!screen.sees("field along a, b, c"));
    let tick = "flipping ratios of a polarized beam";
    screen.reach(tick);
    screen.click(tick);
    screen.settle();
    for (field, text) in [
        ("field along a, b, c of the list", "0 1 0"),
        ("polarization of the list", "0.95"),
        ("flipper of the list", "0.98"),
    ] {
        screen.reach(field);
        screen.typed(field, text);
    }
    screen.settle();
    screen.picture("flipping-ratios-form");
    loads(&mut screen, "Choose the list…", &file);
    let beam = |screen: &Screen| {
        let list = IntensityList::of(&setup(screen)).unwrap().clone();
        list.flipping
    };
    let loaded = beam(&screen).unwrap();
    assert_eq!(loaded.field, [0.0, 1.0, 0.0]);
    assert_eq!((loaded.polarization, loaded.flipper), (0.95, 0.98));
    let name = screen.session().view().snapshot.experiment.patterns[0]
        .name
        .clone();
    let of = |field: &str| format!("{name}: correction 1/intensities/flipping/{field}");
    let polarization = format!("polarization {}", of("polarization"));
    enters(&mut screen, &polarization, "0.9");
    enters(
        &mut screen,
        &format!("field along a, b, c {}", of("field")),
        "0 0 1",
    );
    let changed = beam(&screen).unwrap();
    assert_eq!(
        (changed.polarization, changed.field),
        (0.9, [0.0, 0.0, 1.0])
    );
    screen.reach("No flipping ratios");
    screen.settle();
    screen.picture("flipping-ratios");
    changes(&mut screen, "no beam", |s| s.click("No flipping ratios"));
    assert_eq!(beam(&screen), None);
    changes(&mut screen, "a beam", |s| {
        s.reach("Flipping ratios");
        s.click("Flipping ratios");
    });
    assert_eq!(beam(&screen).unwrap().field, [0.0, 0.0, 1.0]);
}

#[test]
fn the_form_of_a_list_takes_a_weight_and_a_limit_by_phase() {
    let folder = folder("weights-of-a-list");
    let (path, file) = (folder.join("start.json"), folder.join("list.txt"));
    save(&project(60), &path);
    std::fs::write(&file, "1 1 1 25 1\n1 2 1 4 2\n2 1 1 36 1\n").unwrap();
    let mut screen = Screen::opened("weights-of-a-list", &path, SIZES[0]);
    screen.click("1 Data");
    screen.reach("Load a list of intensities…");
    screen.click("Load a list of intensities…");
    screen.settle();
    screen.reach("format of the list");
    screen.click("format of the list");
    screen.click("columns h k l F² σ");
    screen.settle();
    for (field, text) in [
        ("weakest I/σ of the list", "g 3"),
        ("weights of phases of the list", "g 4"),
    ] {
        screen.reach(field);
        screen.typed(field, text);
    }
    screen.picture("weights-of-a-list");
    loads(&mut screen, "Choose the list…", &file);
    let own = setup(&screen);
    assert_eq!(own.data.intensity, [25.0, 36.0]);
    assert_eq!(IntensityList::of(&own).unwrap().weights, [4.0]);
}
