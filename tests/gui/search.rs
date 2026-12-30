//! The search for a structure, from the form to the refined model.

use std::path::{Path, PathBuf};
use std::sync::Arc;

use braggfit::engine::{
    Component, Experiment, Extinction, ExtinctionModel, IntensityList, ListKind, Member, State,
    TermSpec, calculate, parameters,
};
use braggfit::io::Pattern;
use braggfit::project::{Command, End, JobStatus, Origin, Project};

use crate::common::{folder, project, save};
use crate::screen::{SIZES, Screen};

pub fn few() -> String {
    let lines = (1..5).flat_map(|h| (0..5).map(move |k| (h, k)));
    let lines = lines.map(|(h, k)| format!("{h:4}{k:4}{:4}{:8.2}{:8.2}\n", 1, 10 + 3 * h * k, 1.0));
    let lines: String = lines.collect();
    format!("made up\n(3i4,2f8.2)\n1.0 0 0\n{lines}")
}

/// Runs a search of so few steps that it finds nothing true.
pub fn quick(screen: &mut Screen, list: &Path) {
    screen.harness.state_mut().side = braggfit::gui::window::Side::Search;
    screen.harness.run_steps(3);
    if !screen.sees("Choose a list…") {
        screen.click("More about the search");
        screen.until("the rest of the form", |s| s.sees("Choose a list…"));
        screen.harness.run_steps(20);
    }
    screen.pick(list);
    screen.reach("Choose a list…");
    screen.click("Choose a list…");
    let file = list.file_name().unwrap().to_string_lossy().into_owned();
    screen.until("list", |s| s.sees(&file));
    for (field, text) in [("runs", "1"), ("cycles", "1"), ("temperatures", "2")] {
        let field = format!("{field} of the search");
        screen.reach(&field);
        screen.typed(&field, text);
    }
}

fn start(screen: &mut Screen) {
    screen.reach("Start the search");
    screen.click("Start the search");
}

pub fn ended(screen: &mut Screen) -> JobStatus {
    let done = |s: &Screen| {
        let job = s.session().view().job.clone();
        job.filter(|job| matches!(job.end, Some(End::Search { .. })))
    };
    screen.until("solution", |s| done(s).is_some());
    screen.settle();
    done(screen).unwrap()
}

pub fn search(screen: &mut Screen) -> JobStatus {
    start(screen);
    ended(screen)
}

fn click(screen: &mut Screen, button: &str) {
    let before = screen.session().view().snapshot.revision;
    screen.reach(button);
    screen.click(button);
    screen.until(button, |s| s.session().view().snapshot.revision > before);
    screen.settle();
}

fn refines(screen: &mut Screen, act: impl FnOnce(&mut Screen)) -> f64 {
    let before = screen.session().view().job.as_ref().map(|job| job.id);
    act(screen);
    screen.until("refinement", |s| {
        let job = s.session().view().job.clone();
        job.is_some_and(|job| Some(job.id) != before && job.end.is_some())
    });
    screen.settle();
    let view = screen.session().view();
    let Origin::Refined { report, .. } = &view.snapshot.origin else {
        panic!("{:?}", view.job.as_ref().map(|job| &job.end));
    };
    report.factors.chi2
}

fn curves(screen: &Screen) -> Vec<Vec<f64>> {
    let shown = screen.session().shown().unwrap();
    let curves = shown.curves.as_ref().unwrap();
    curves.iter().map(|one| one.calculated.clone()).collect()
}

fn example(name: &str) -> PathBuf {
    let folder = folder(name);
    let examples = Path::new(env!("CARGO_MANIFEST_DIR")).join("examples");
    for file in [
        "search.toml",
        "search.cif",
        "search.xy",
        "moments.toml",
        "moments.cif",
        "moments.xy",
    ] {
        std::fs::copy(examples.join(file), folder.join(file)).unwrap();
    }
    folder.join("search.toml")
}

fn pictures(screen: &mut Screen, name: &str) {
    for size in SIZES {
        screen.harness.set_size(size.into());
        screen.harness.run_steps(4);
        screen.picture(name);
    }
    screen.harness.set_size(SIZES[0].into());
    screen.harness.run_steps(4);
}

/// With `[search]` replaced by one of few steps from a list beside the input.
fn asking(name: &str, more: &str) -> PathBuf {
    let input = example(name);
    std::fs::write(input.with_file_name("few.int"), few()).unwrap();
    let text = std::fs::read_to_string(&input).unwrap();
    let options = "options = { runs = 1, cycles = 1, temperatures = 2 }";
    let asked = format!("intensities = \"few.int\"\n{options}\n{more}");
    std::fs::write(&input, text.replace("options = { runs = 10 }", &asked)).unwrap();
    input
}

#[test]
fn the_search_of_an_input_fills_the_form() {
    let more = "bodies = []\nfixed = [\"sulfate/Pb/x\", \"sulfate/Pn/y\"]\n\
                limits = { \"sulfate/Pb/z\" = [0.1, 0.6] }\n";
    let input = asking("search-asked", more);
    for size in SIZES {
        let mut screen = Screen::opened("", &input, size);
        let note = "[search]: sulfate/Pn/y is not a position of the phase";
        screen.until("note", |s| s.sees(note));
        screen.tool("Search for a structure");
        screen.settle();
        screen.click("More about the search");
        screen.until("the rest of the form", |s| s.sees("few.int"));
        screen.harness.run_steps(20);
        assert!(screen.sees("every atom is moved for itself, as the input file says"));
        screen.picture("search-asked");
        assert!(search(&mut screen).end.is_some());
        assert!(screen.sees("20 intensities of the list"));

        let saved = input.with_file_name("saved.json");
        save(&braggfit::cli::open(&input).unwrap().1, &saved);
        screen.pick(&saved);
        screen.click("Open…");
        screen.until("no list", |s| s.sees("the Le Bail fit of the pattern"));
        assert!(!screen.sees("few.int"));
    }
}

#[test]
fn the_example_is_solved_and_refined_in_the_window() {
    let mut screen = Screen::opened("", &example("search"), SIZES[0]);
    screen.click("method");
    screen.click("Le Bail");
    for step in 1..=3 {
        refines(&mut screen, |s| {
            s.click("Stages");
            s.click_part(&format!("{step}: "));
        });
    }
    let snapshot = screen.session().view().snapshot.clone();
    let member = &snapshot.experiment.patterns[0];
    let (pattern, phase) = (&member.name, &member.setup.phases[0].name);
    let list = folder("search-overlapping").join("list.int");
    screen.pick(&list);
    screen.click("Export");
    screen.settle();
    screen.picture("search-export");
    screen.click(&format!("Overlapping intensities: {phase} in {pattern}…"));
    screen.until("the list", |_| list.exists());
    let written = std::fs::read_to_string(&list).unwrap();
    assert_eq!(written, snapshot.overlap_list(pattern, phase).unwrap());
    screen.tool("Search for a structure");
    screen.harness.run_steps(3);
    pictures(&mut screen, "search-form");
    screen.click("More about the search");
    screen.harness.run_steps(20);
    pictures(&mut screen, "search-more");
    screen.typed("runs of the search", "2");
    // Side by side the two may end within one frame.
    screen.reach("threads of the search");
    screen.typed("threads of the search", "1");
    // Its [search] has the first distance.
    screen.reach("length of distance 1");
    assert!(!screen.sees("length of distance 2"));
    screen.reach("Add a least distance");
    screen.click("Add a least distance");
    screen.harness.run_steps(3);
    for list in ["atom of distance 2", "other atom of distance 2"] {
        screen.reach(list);
        screen.click(list);
        screen.click("S");
    }
    screen.typed("length of distance 2", "3");
    pictures(&mut screen, "search-distance");
    screen.reach("More about the search");
    screen.click("More about the search");
    screen.harness.run_steps(20);

    let before = screen.session().view().snapshot.clone();
    let fitted = curves(&screen);
    start(&mut screen);
    screen.until("run", |s| s.sees("1 of 2 runs done"));
    assert_eq!(curves(&screen), fitted);
    screen.picture("search-running");
    let job = ended(&mut screen);
    assert_eq!(curves(&screen), fitted);
    let Some(End::Search { found, .. }) = &job.end else {
        unreachable!();
    };
    assert_eq!(found.candidates[0].runs.len(), 2);
    assert!(!screen.sees("a single run ended"));
    assert!(screen.sees("2 of 2"));
    assert_eq!(screen.session().view().snapshot.params, before.params);
    pictures(&mut screen, "search-solutions");

    click(&mut screen, "Take over solution 1");
    let taken = screen.session().view().snapshot.clone();
    assert_ne!(taken.params, before.params);
    assert!(screen.sees("Free the 9 positions"));
    pictures(&mut screen, "search-taken");
    screen.drawer("History");
    screen.harness.run_steps(3);
    screen.click(&before.revision.to_string());
    screen.harness.run_steps(3);
    click(&mut screen, "Go back to it");
    assert_eq!(screen.session().view().snapshot.params, before.params);
    screen.tool("Search for a structure");
    screen.harness.run_steps(3);
    assert!(!screen.sees("Free the 9 positions"));
    click(&mut screen, "Take over solution 1");
    assert_eq!(screen.session().view().snapshot.params, taken.params);

    screen.click("method");
    screen.click("Rietveld");
    let free = |screen: &mut Screen, name: &str| {
        screen.click("All parameters");
        screen.harness.run_steps(3);
        screen.enter("filter", name);
        let label = format!("refine {name}");
        click(screen, &label);
    };
    free(&mut screen, "sulfate/scale");
    refines(&mut screen, |s| s.click("Refine"));
    screen.tool("Search for a structure");
    screen.harness.run_steps(3);
    // The solutions stay in sight after a refinement.
    assert!(screen.sees("Take over solution 1"));
    click(&mut screen, "Free the 9 positions");
    assert!(!screen.sees("Free the 9 positions"));
    refines(&mut screen, |s| s.click("Refine"));
    free(&mut screen, "sulfate/Pb/uiso");
    let chi2 = refines(&mut screen, |s| s.click("Refine"));
    assert!(chi2 < 1.1, "{chi2}");

    screen.tool("Search for a structure");
    screen.harness.run_steps(3);
    click(&mut screen, "Take over solution 1");
    let again = screen.session().view().snapshot.clone();
    for (name, value) in &found.candidates[0].solved.values {
        assert_eq!(again.params[name].value, *value, "{name}");
    }
}

#[test]
fn the_moments_of_the_example_are_searched_in_the_window() {
    let input = example("search-moments").with_file_name("moments.toml");
    let mut screen = Screen::opened("", &input, SIZES[0]);
    screen.click("method");
    screen.click("Le Bail");
    for step in 1..=2 {
        refines(&mut screen, |s| {
            s.click("Stages");
            s.click_part(&format!("{step}: "));
        });
    }
    screen.tool("Search for a structure");
    screen.settle();
    screen.click("More about the search");
    screen.until("the rest of the form", |s| {
        s.sees("largest moment of the search")
    });
    screen.harness.run_steps(20);
    assert!(!screen.sees("Choose a list…") && !screen.sees("Add an angle"));
    pictures(&mut screen, "search-moments");
    screen.reach("range of A/one/mx");
    screen.typed("range of A/one/mx", "-2 to 2");
    screen.reach("Add one or the other");
    screen.click("Add one or the other");
    screen.settle();
    pictures(&mut screen, "search-moments-pairs");
    screen.reach("Remove pair 1");
    screen.click("Remove pair 1");
    let job = search(&mut screen);
    let Some(End::Search { found, .. }) = &job.end else {
        unreachable!();
    };
    assert!(!found.candidates[0].moments.is_empty());
    pictures(&mut screen, "search-moments-found");
    click(&mut screen, "Take over solution 1");
    let free = "Free the 6 components of the moments";
    assert!(screen.sees(free));
    pictures(&mut screen, "search-moments-taken");
    click(&mut screen, free);
    assert!(!screen.sees(free));
    screen.click("method");
    screen.click("Rietveld");
    let chi2 = refines(&mut screen, |s| s.click("Refine"));
    assert!(chi2 < 1.1, "{chi2}");
}

#[test]
fn atoms_and_moments_are_searched_together_in_the_window() {
    let input = example("search-both").with_file_name("moments.toml");
    let mut screen = Screen::opened("", &input, SIZES[0]);
    screen.click("method");
    screen.click("Le Bail");
    refines(&mut screen, |s| {
        s.click("Stages");
        s.click_part("1: ");
    });
    screen.tool("Search for a structure");
    screen.settle();
    screen.click("both together");
    screen.click("More about the search");
    screen.until("the rest of the form", |s| {
        s.sees("largest moment of the search")
    });
    screen.harness.run_steps(20);
    assert!(!screen.sees("Choose a list…") && screen.sees("Add an angle"));
    pictures(&mut screen, "search-both");
    screen.reach("runs of the search");
    screen.typed("runs of the search", "1");
    let job = search(&mut screen);
    let Some(End::Search { found, .. }) = &job.end else {
        unreachable!();
    };
    let one = &found.candidates[0];
    assert!(!one.moments.is_empty() && !one.atoms.is_empty());
    assert!(screen.sees("spread Å") && screen.sees("largest μB"));
    pictures(&mut screen, "search-both-found");
    click(&mut screen, "Take over solution 1");
    assert!(screen.sees("positions and components of the moments"));
    pictures(&mut screen, "search-both-taken");
}

#[test]
fn a_search_says_what_is_wrong_with_it() {
    let folder = folder("few");
    let path = folder.join("p.json");
    let list = folder.join("few.int");
    std::fs::write(&list, few()).unwrap();
    save(&project(600), &path);
    let mut screen = Screen::opened("", &path, SIZES[0]);
    quick(&mut screen, &list);
    screen.reach("runs of the search");
    screen.typed("runs of the search", "none");
    start(&mut screen);
    screen.until("reason", |s| s.sees("runs: “none” is not a whole number"));
    assert!(screen.session().view().job.is_none());
    screen.reach("runs of the search");
    screen.typed("runs of the search", "1");
    search(&mut screen);
    screen.until("warning", |s| s.sees("a single run ended at the best"));
    assert!(screen.sees("20 intensities of the list"));

    // What only the project can refuse comes back too.
    let range = "range of g/Pb1/x";
    screen.reach(range);
    screen.typed(range, "0.5 to 0.1");
    start(&mut screen);
    screen.until("refusal", |s| s.sees("the limits of g/Pb1/x leave no room"));
    screen.reach(range);
    screen.typed(range, "");

    // A number that no search is done with before the test is.
    screen.reach("runs of the search");
    screen.typed("runs of the search", "1000000");
    start(&mut screen);
    screen.until("progress", |s| s.sees("lowest cost"));
    screen.reach("Stop the search");
    screen.click("Stop the search");
    ended(&mut screen);
    screen.until("words", |s| s.sees("⚠ stopped after"));

    // Another project has no solution of this one.
    screen.pick(&path);
    screen.click("Open…");
    screen.until("nothing", |s| s.sees("Nothing was searched yet."));
}

#[test]
fn an_input_without_data_is_searched_in_the_window() {
    let input = asking("search-bare", "");
    let text = std::fs::read_to_string(&input).unwrap();
    let (before, rest) = text.split_once("[data]").unwrap();
    let (_, after) = rest.split_once("[instrument]").unwrap();
    std::fs::write(&input, format!("{before}[instrument]{after}")).unwrap();
    let none = "there are none: add [data]";
    for size in SIZES {
        let mut screen = Screen::opened("", &input, size);
        screen.until("no curves", |s| s.sees(none));
        screen.click("1 Data");
        screen.settle();
        screen.reach("data in use");
        assert!(!screen.sees("points, 2θ") && !screen.sees("excluded (°)"));
        screen.picture("search-bare");
        screen.tool("Search for a structure");
        screen.settle();
        assert!(search(&mut screen).end.is_some());
        assert!(screen.sees("20 intensities of the list"));
        click(&mut screen, "Take over solution 1");
        assert!(!screen.session().view().snapshot.has_data());
    }
}

#[test]
fn a_range_whose_ends_join_is_set_and_searched() {
    let mut screen = Screen::opened("", &asking("search-joined", ""), SIZES[0]);
    screen.tool("Search for a structure");
    screen.harness.run_steps(3);
    screen.click("More about the search");
    screen.harness.run_steps(20);
    let tick = "join the limits of sulfate/so4/chi";
    assert!(!screen.sees(tick));
    let range = "range of sulfate/so4/chi";
    screen.reach(range);
    screen.typed(range, "0 to 120");
    screen.harness.run_steps(3);
    screen.reach(tick);
    screen.click(tick);
    pictures(&mut screen, "search-joined");
    let job = search(&mut screen);
    let Some(End::Search { found, .. }) = &job.end else {
        panic!("{:?}", job.end);
    };
    let chi = found.runs[0].values["sulfate/so4/chi"];
    assert!((0.0..=120.0).contains(&chi), "{chi}");
}

#[test]
fn a_search_near_the_start_shows_and_keeps_its_ranges() {
    let mut screen = Screen::opened("", &asking("search-near", ""), SIZES[0]);
    screen.tool("Search for a structure");
    screen.harness.run_steps(3);
    screen.click("More about the search");
    screen.harness.run_steps(20);
    screen.reach("distance from the start");
    screen.typed("distance from the start", "0.4");
    screen.typed("angle from the start", "20");
    screen.harness.run_steps(3);
    pictures(&mut screen, "search-near");
    let start = screen.session().view().snapshot.params.clone();
    let job = search(&mut screen);
    let Some(End::Search { found, .. }) = &job.end else {
        panic!("{:?}", job.end);
    };
    let values = &found.runs[0].values;
    let off = |name: &str| (values[name] - start[name].value).abs();
    for name in ["theta", "phi", "chi"].map(|name| format!("sulfate/so4/{name}")) {
        assert!(off(&name) <= 20.0 + 1.0e-9, "{name}: {}", off(&name));
    }
    assert!(off("sulfate/Pb/x") < 0.1);
}

#[test]
fn every_kind_of_known_geometry_is_typed_and_searched_with() {
    let mut screen = Screen::opened("", &example("search"), SIZES[0]);
    screen.tool("Search for a structure");
    screen.harness.run_steps(3);
    screen.click("More about the search");
    screen.harness.run_steps(20);
    let choose = |screen: &mut Screen, list: &str, atom: &str| {
        screen.reach(list);
        screen.click(list);
        screen.take(atom);
        screen.harness.run_steps(3);
    };
    for button in [
        "Add an angle",
        "Add a torsion",
        "Add a coordination number",
        "Add bond valence sums",
        "Add the repulsion of ions",
    ] {
        screen.reach(button);
        screen.click(button);
        screen.harness.run_steps(3);
    }
    for (place, atom) in ["O1", "S", "O2"].into_iter().enumerate() {
        choose(&mut screen, &format!("atom {} of angle 2", place + 1), atom);
    }
    for (place, atom) in ["O1", "S", "O2", "Pb"].into_iter().enumerate() {
        choose(
            &mut screen,
            &format!("atom {} of torsion 3", place + 1),
            atom,
        );
    }
    choose(&mut screen, "atom of coordination 4", "Pb");
    let table = folder("known").join("table.cif");
    let text = "data_x\nloop_\n_valence_param_atom_1\n_valence_param_atom_1_valence\n\
                _valence_param_atom_2\n_valence_param_atom_2_valence\n_valence_param_Ro\n\
                _valence_param_B\nPb 2 O -2 2.1 0.37\nS 6 O -2 1.6 0.37\n";
    std::fs::write(&table, text).unwrap();
    for (field, text) in [
        ("degrees of angle 2", "109.5"),
        ("degrees of torsion 3", "-60"),
        ("neighbours of coordination 4", "O1 O2 O3 O4"),
        ("charges of valences 5", "Pb=2, S=6, O=-2"),
        ("charges of repulsion 6", "Pb=2, S=6, O=-2"),
        ("length of repulsion 6", "3.4"),
        ("torsions of the search", "0"),
        ("angles of the search", "2"),
        ("first temperature of the search", "0.3"),
        ("runs of the search", "1"),
        ("cycles of the search", "2"),
        ("temperatures of the search", "2"),
    ] {
        screen.reach(field);
        screen.typed(field, text);
    }
    screen.reach("Choose a table…");
    screen.pick(&table);
    screen.click("Choose a table…");
    screen.until("table", |s| s.sees("table.cif"));
    screen.click("No table");
    screen.settle();
    assert!(!screen.sees("table.cif"));
    screen.pick(&table);
    screen.click("Choose a table…");
    screen.until("table", |s| s.sees("table.cif"));
    pictures(&mut screen, "search-known");
    screen.reach("Start the search");
    screen.click("Start the search");
    screen.until("search", |s| {
        s.session()
            .view()
            .search
            .as_ref()
            .is_some_and(|job| job.end.is_some())
    });
    let job = screen.session().view().search.clone().unwrap();
    assert!(matches!(job.end, Some(End::Search { .. })), "{:?}", job.end);
}

#[test]
fn how_a_run_anneals_is_typed_and_searched_with() {
    let input = asking("search-runs", "");
    let mut screen = Screen::opened("", &input, SIZES[0]);
    screen.tool("Search for a structure");
    screen.settle();
    screen.click("More about the search");
    screen.until("the rest of the form", |s| s.sees("few.int"));
    screen.harness.run_steps(20);
    let choose = |screen: &mut Screen, list: &str, words: &str| {
        screen.reach(list);
        screen.click(list);
        screen.take(words);
        screen.harness.run_steps(3);
    };
    for button in ["Add a held sum", "Add a first step"] {
        screen.reach(button);
        screen.click(button);
        screen.harness.run_steps(3);
    }
    choose(
        &mut screen,
        "each run of the search",
        "anneals from the present values",
    );
    choose(
        &mut screen,
        "compared by of the search",
        "R, whatever the errors",
    );
    choose(&mut screen, "scale of the search", "that of the project");
    screen.reach("parameter of first step 1");
    screen.click("parameter of first step 1");
    screen.harness.run_steps(3);
    screen.click_button("sulfate/Pb/x");
    for (field, text) in [
        ("terms of held sum 1", "1 sulfate/Pb/x + -1 sulfate/so4/x"),
        ("value of held sum 1", "0.1"),
        ("tolerance of held sum 1", "0.01"),
        ("first intensities of the search", "12"),
        ("last step of the search", "0.002"),
        ("least taken of the search", "0.05"),
        ("size of first step 1", "0.03"),
    ] {
        screen.reach(field);
        screen.typed(field, text);
    }
    pictures(&mut screen, "search-annealing");
    let ended = search(&mut screen).end;
    let Some(End::Search { found, .. }) = ended else {
        panic!("{ended:?}");
    };
    assert_eq!(found.observed(), 12);
    let held = found.candidates[0].solved.restraints.iter().flatten();
    let held: Vec<String> = held.map(braggfit::mcp::restraints::text).collect();
    assert_eq!(
        held,
        ["sum: 1 sulfate/Pb/x + -1 sulfate/so4/x = 0.1 ± 0.01"]
    );

    choose(
        &mut screen,
        "each run of the search",
        "draws at random, refines the best",
    );
    screen.reach("structures of the search");
    screen.typed("structures of the search", "20");
    assert!(!screen.sees("Add a first step"));
    screen.picture("search-random");
    let ended = search(&mut screen).end;
    assert!(matches!(ended, Some(End::Search { .. })), "{ended:?}");
}

/// The powder of the example as waves of position and occupancy make it, and a project of it in
/// which they are 0.
fn waves_lost(input: &Path) {
    let folder = input.parent().unwrap();
    let write = |shift: [[f64; 3]; 2], share: [f64; 2], more: &str| {
        let text = format!(
            "[data]\nfile = \"waves.xy\"\nsampling = \"point\"\nweighting = \"sqrt\"\n\
             [instrument]\nradiation = \"neutron\"\nwavelength = 1.8\n\
             [model]\nbackground_terms = 1\n\
             [[phase]]\nname = \"A\"\ncif = \"moments.cif\"\n\
             lengths = {{ Mn1 = -3.73, O1 = 5.803 }}\n\
             [phase.modulated]\nwave = [0.13, 0.21, 0.37]\n\
             period = {{ incommensurate = {{ order = 1 }} }}\n\
             operations = [\"-x1,-x2,-x3,-x4\"]\n\
             [[phase.modulated.atoms]]\nsite = \"Mn1\"\n\
             position = [{{ cosine = {:?}, sine = {:?} }}]\n\
             [[phase.modulated.atoms]]\nsite = \"O1\"\noccupancy = [{share:?}]\n{more}",
            shift[0], shift[1]
        );
        std::fs::write(input, text).unwrap();
    };
    let points = |values: &mut dyn FnMut() -> f64| {
        let lines = (0..900).map(|i| format!("{:.2} {:.4}\n", 6.0 + 0.05 * f64::from(i), values()));
        std::fs::write(folder.join("waves.xy"), lines.collect::<String>()).unwrap();
    };
    points(&mut || 1.0);
    let values = "[parameters]\n\"pattern/background/0\" = { value = 100 }\n";
    write(
        [[0.021, -0.034, 0.012], [-0.015, 0.008, 0.027]],
        [-0.21, 0.14],
        &format!("{values}\"A/scale\" = {{ value = 3 }}\n"),
    );
    let made = braggfit::cli::open(input).unwrap().1.snapshot();
    let setup = &made.experiment.patterns[0].setup;
    let made = braggfit::engine::calculate(setup, &made.params).unwrap();
    let mut made = made.calculated.into_iter();
    points(&mut || made.next().unwrap());
    let search = "[search]\noptions = { runs = 4, cycles = 60 }\n[search.waves]\noccupancy = 0.4\n";
    write([[0.0; 3]; 2], [0.0; 2], &format!("{search}{values}"));
}

#[test]
fn the_waves_of_a_modulated_phase_are_searched_in_the_window() {
    let input = example("search-waves");
    waves_lost(&input);
    let mut screen = Screen::opened("", &input, SIZES[0]);
    screen.tool("Search for a structure");
    screen.settle();
    screen.click("More about the search");
    let largest = "largest shift of the search";
    screen.until("the rest of the form", |s| s.sees(largest));
    screen.harness.run_steps(20);
    pictures(&mut screen, "search-waves");
    screen.reach("range of A/O1/occ_c1");
    screen.typed("range of A/O1/occ_c1", "-0.3 to 0.3");
    let job = search(&mut screen);
    let Some(End::Search { found, .. }) = &job.end else {
        unreachable!();
    };
    let names: Vec<&str> = found.candidates[0]
        .moments
        .iter()
        .map(|own| &*own.name)
        .collect();
    assert_eq!(names, ["Mn1", "O1"]);
    pictures(&mut screen, "search-waves-found");
    click(&mut screen, "Take over solution 1");
    let free = "Free the 8 coefficients of the waves";
    assert!(screen.sees(free));
    pictures(&mut screen, "search-waves-taken");
    let value = |name: &str| screen.session().view().snapshot.params[name].value;
    let share = value("A/O1/occ_c1");
    assert!((share.abs() - 0.21).abs() < 0.01, "{share}");
    click(&mut screen, free);
    assert!(!screen.sees(free));
}

/// The list of a crystal of the example with a right-angled cell, in two domains turned about b,
/// the second with the share given, and a moment of its own along each axis.
fn two_domains(share: f64) -> PathBuf {
    let folder = folder("domains");
    let cif = std::fs::read_to_string(example("moments").with_file_name("moments.cif")).unwrap();
    let cif = cif.replace("alpha 82", "alpha 90");
    let cif = cif.replace("beta 97", "beta 90");
    std::fs::write(folder.join("a.cif"), cif.replace("gamma 108", "gamma 90")).unwrap();
    let list = |values: &mut dyn FnMut() -> f64| {
        let hkls = (-3..4).flat_map(|h| (-3..4).map(move |k| (h, k)));
        let hkls = hkls.flat_map(|(h, k)| (0..4).map(move |l| (h, k, l)));
        let lines = hkls.filter(|hkl| *hkl != (0, 0, 0)).map(|(h, k, l)| {
            let value = values();
            format!("{h} {k} {l} {value:.4} {:.4}\n", 0.01 * value + 0.01)
        });
        std::fs::write(folder.join("a.hkl"), lines.collect::<String>()).unwrap();
    };
    let input = folder.join("a.toml");
    let write = |moment: [f64; 3], share: f64| {
        let text = format!(
            "[data]\nfile = \"a.hkl\"\n[data.intensities]\nformat = \"columns\"\n\
             [instrument]\nradiation = \"neutron\"\nwavelength = 1.0\n\
             [[phase]]\nname = \"A\"\ncif = \"a.cif\"\nlengths = {{ Mn1 = -3.73, O1 = 5.803 }}\n\
             magnetic_domains = [{{ rotation = [[-1, 0, 0], [0, 1, 0], [0, 0, -1]] }}]\n\
             [phase.magnetic]\nnuclear = true\nwaves = [[0, 0, 0]]\n\
             [[phase.magnetic.moments.atoms]]\nname = \"one\"\nsite = \"Mn1\"\n\
             moments = [{{ real = {moment:?} }}]\n\
             form_factor = {{ table = [[0, 1], [0.5, 0.4], [2, 0.02]] }}\n\
             [parameters]\n\"A/scale\" = {{ value = 1 }}\n\
             \"A/domain2\" = {{ value = {share} }}\n"
        );
        std::fs::write(&input, text).unwrap();
    };
    list(&mut || 1.0);
    write([1.2, -0.7, 2.1], share);
    let made = braggfit::cli::open(&input).unwrap().1.snapshot();
    let setup = &made.experiment.patterns[0].setup;
    let made = braggfit::engine::calculate(setup, &made.params).unwrap();
    let mut made = made.calculated.into_iter();
    list(&mut || made.next().unwrap());
    write([0.0; 3], 0.5);
    input
}

#[test]
fn shares_of_domains_are_searched_in_the_window() {
    let mut screen = Screen::opened("", &two_domains(0.3), SIZES[0]);
    screen.tool("Search for a structure");
    screen.settle();
    screen.click("magnetic moments");
    screen.click("More about the search");
    let shares = "shares of the magnetic domains";
    screen.until("the rest of the form", |s| s.sees(shares));
    screen.harness.run_steps(20);
    assert!(!screen.sees("range of A/domain2"));
    screen.reach(shares);
    screen.click(shares);
    screen.settle();
    screen.reach("range of A/domain2");
    pictures(&mut screen, "search-domains");
    let job = search(&mut screen);
    let Some(End::Search { found, .. }) = &job.end else {
        unreachable!();
    };
    assert_eq!(found.candidates[0].moments.last().unwrap().name, "domain2");
    pictures(&mut screen, "search-domains-found");
    click(&mut screen, "Take over solution 1");
    let share = screen.session().view().snapshot.params["A/domain2"].value;
    let off = (share - 0.3).abs().min((share - 0.7).abs());
    assert!(off < 1.0e-3, "{share}");
}

/// The powder of the example, and a crystal of the structure behind it.
fn powder_and_crystal() -> PathBuf {
    let input = example("powder-and-crystal");
    let folder = input.parent().unwrap();
    let text = std::fs::read_to_string(&input).unwrap();
    let text = text
        .replace("[data]", "[[pattern]]\nname = \"powder\"\n[pattern.data]")
        .replace("[instrument]", "[pattern.instrument]")
        .replace("[[instrument.line]]", "[[pattern.instrument.line]]")
        .replace("\"pattern/", "\"powder/");
    let (text, _) = text.split_once("[[stage]]").unwrap();
    let crystal = "[[pattern]]\nname = \"crystal\"\n[pattern.data]\nfile = \"one.hkl\"\n\
                   intensities = { format = \"columns\" }\n[pattern.instrument]\n\
                   wavelength = 0.71\npolarization = 0.5\n";
    let write = |values: &mut dyn FnMut() -> f64| {
        let hkls = (0..6).flat_map(|h| (0..7).map(move |k| (h, k)));
        let hkls = hkls.flat_map(|(h, k)| (0..5).map(move |l| (h, k, l)));
        // Those that no screw axis forbids.
        let hkls = hkls.filter(|(h, k, l)| {
            let lone = [(h, k, l), (k, h, l), (l, h, k)];
            *h + *k + *l > 0
                && !lone
                    .iter()
                    .any(|(own, a, b)| **a + **b == 0 && **own % 2 == 1)
        });
        let lines = hkls.map(|(h, k, l)| {
            let value = values();
            format!("{h} {k} {l} {value:.4} {:.4}\n", 0.02 * value + 1.0)
        });
        std::fs::write(folder.join("one.hkl"), lines.collect::<String>()).unwrap();
    };
    write(&mut || 1.0);
    let cif = folder.join("search.cif");
    let unsolved = std::fs::read_to_string(&cif).unwrap();
    let (head, _) = unsolved.split_once("Pb Pb ").unwrap();
    let atoms = "Pb Pb 0.7479 0.3427 0.2009 1.0 0.01\nS  S  0.0148 0.3741 0.2429 1.0 0.01\n\
                 O1 O  0.0310 0.5061 0.4024 1.0 0.02\nO2 O  0.0855 0.4138 0.0024 1.0 0.02\n\
                 O3 O  0.8151 0.3278 0.2261 1.0 0.02\nO4 O  0.1278 0.2487 0.3408 1.0 0.02\n";
    std::fs::write(&cif, format!("{head}{atoms}")).unwrap();
    let phase = "[[phase]]\nname = \"sulfate\"\ncif = \"search.cif\"\nanomalous = \"table\"\n";
    let made = folder.join("made.toml");
    std::fs::write(&made, format!("{crystal}{phase}")).unwrap();
    let made = braggfit::cli::open(&made).unwrap().1.snapshot();
    let setup = &made.experiment.patterns[0].setup;
    let made = braggfit::engine::calculate(setup, &made.params).unwrap();
    let mut made = made.calculated.into_iter();
    write(&mut || made.next().unwrap());
    std::fs::write(&cif, unsolved).unwrap();
    std::fs::write(
        &input,
        text.replace("[model]", &format!("{crystal}[model]")),
    )
    .unwrap();
    input
}

#[test]
fn a_le_bail_fit_beside_a_crystal_shows_that_it_is_left_out() {
    let mut screen = Screen::opened("", &powder_and_crystal(), SIZES[0]);
    screen.click("method");
    screen.click("Le Bail");
    let before = screen.session().view().snapshot.params["crystal/sulfate/scale"].value;
    refines(&mut screen, |s| s.click("Refine"));
    let after = screen.session().view().snapshot.params["crystal/sulfate/scale"].value;
    assert_eq!(before, after);
    screen.click_part("1 note");
    screen.until("the note", |s| {
        s.sees("crystal is left out of the Le Bail fit")
    });
    assert!(screen.session().shown().unwrap().curves.is_ok());
    pictures(&mut screen, "lebail-beside-crystal");
    screen.click("pattern");
    screen.click("crystal");
    screen.settle();
    pictures(&mut screen, "lebail-beside-the-crystal");
}

#[test]
fn a_powder_and_a_crystal_are_searched_together_in_the_window() {
    let mut screen = Screen::opened("", &powder_and_crystal(), SIZES[0]);
    screen.tool("Search for a structure");
    screen.settle();
    assert!(!screen.sees("weight of crystal"));
    screen.click("search together with crystal");
    screen.settle();
    screen.typed("weight of crystal", "0.5");
    screen.click("More about the search");
    screen.until("the rest of the form", |s| s.sees("Intensities of crystal"));
    screen.harness.run_steps(20);
    screen.reach("runs of the search");
    screen.typed("runs of the search", "3");
    screen.reach("overlap of crystal");
    pictures(&mut screen, "search-together-more");
    screen.reach("More about the search");
    screen.click("More about the search");
    screen.until("the form", |s| !s.sees("Intensities of crystal"));
    screen.harness.run_steps(20);
    screen.reach("weight of crystal");
    pictures(&mut screen, "search-together");
    let job = search(&mut screen);
    let Some(End::Search { found, .. }) = &job.end else {
        unreachable!();
    };
    let weights = found
        .patterns
        .iter()
        .map(|own| (own.pattern.as_str(), own.weight));
    assert_eq!(
        weights.collect::<Vec<_>>(),
        [("powder", 1.0), ("crystal", 0.5)]
    );
    let best: Vec<(&str, f64)> = found.misfits(&found.candidates[0]).collect();
    assert!(best[1].0 == "crystal" && best[1].1 < 1.0e-2, "{best:?}");
    pictures(&mut screen, "search-together-found");
    click(&mut screen, "Take over solution 1");
}

/// Two crystals of the phase of `input`, each with its own extinction.
fn two_crystals(input: &Path) -> Project {
    let (_, read) = braggfit::cli::open(input).unwrap();
    let snapshot = read.snapshot();
    let hkls = (0..=2).flat_map(|h| (-2..=2).flat_map(move |k| (1..=2).map(move |l| [h, k, l])));
    let one = |hkl| Component {
        hkl,
        ..Component::default()
    };
    let observations: Vec<_> = hkls.map(|hkl| vec![one(hkl)]).collect();
    let count = observations.len();
    let list = TermSpec::Intensities(IntensityList {
        weights: Vec::new(),
        kind: ListKind::Crystal,
        half_wavelength: false,
        domain_scales: false,
        flipping: None,
        observations: Arc::new(observations),
    });
    let of = |(name, extinction): (&str, f64)| {
        let mut own = snapshot.experiment.patterns[0].setup.clone();
        let law = Extinction::new(0, &own.phases[0], ExtinctionModel::Empirical, 0.0);
        own.terms = vec![list.build(&own.phases).unwrap(), Arc::new(law)];
        (own.background_terms, own.weighting) = (0, None);
        let data = |intensity: Vec<f64>| Pattern {
            two_theta: (1..=count).map(|n| n as f64).collect(),
            sigma: Some(intensity.iter().map(|v| 0.01 * v + 0.01).collect()),
            intensity,
        };
        own.data = Arc::new(data(vec![1.0; count]));
        let mut truth = parameters(&own).unwrap();
        truth.get_mut("A/scale").unwrap().value = 3.0;
        truth.get_mut("A/extinction").unwrap().value = extinction;
        truth.get_mut("A/one/mx").unwrap().value = 2.0;
        truth.get_mut("A/two/mz").unwrap().value = -1.5;
        own.data = Arc::new(data(calculate(&own, &truth).unwrap().calculated));
        Member {
            name: name.into(),
            weight: 1.0,
            setup: own,
        }
    };
    let project = Project::new(Experiment {
        patterns: [("small", 0.1), ("large", 0.5)].map(of).into(),
        restraints: Vec::new(),
        restraints_by_chi2: false,
        bodies: Vec::new(),
    })
    .unwrap();
    for name in ["small/A/extinction", "large/A/extinction"] {
        let (min, max) = (Some(0.0), Some(2.0));
        let state = State::Free { min, max };
        let name = name.into();
        project.execute(Command::SetState { name, state }).unwrap();
    }
    project
}

#[test]
fn the_extinction_of_each_crystal_is_searched_in_the_window() {
    let input = example("search-crystals").with_file_name("moments.toml");
    let path = input.with_file_name("crystals.json");
    save(&two_crystals(&input), &path);
    let mut screen = Screen::opened("", &path, SIZES[0]);
    screen.tool("Search for a structure");
    screen.settle();
    screen.click("both together");
    screen.reach("search together with large");
    screen.click("search together with large");
    screen.click("More about the search");
    screen.until("the rest of the form", |s| {
        s.sees("range of large/A/extinction")
    });
    screen.reach("runs of the search");
    screen.typed("runs of the search", "1");
    screen.reach("range of large/A/extinction");
    assert!(screen.sees("range of small/A/extinction"));
    pictures(&mut screen, "search-crystals");
    let job = search(&mut screen);
    let Some(End::Search { found, .. }) = &job.end else {
        unreachable!();
    };
    let one = &found.candidates[0];
    let names: Vec<&str> = one.moments.iter().map(|own| &*own.name).collect();
    assert_eq!(
        names,
        ["one", "two", "large/extinction", "small/extinction"]
    );
    pictures(&mut screen, "search-crystals-found");
}
