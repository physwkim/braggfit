//! A new refinement in the window.

use std::path::{Path, PathBuf};

use braggfit::engine::{Experiment, Sampling, TimeOfFlight};
use braggfit::project::create::Instrument;
use braggfit::project::{Project, Simulation, Steps};
use egui::{Key, Modifiers};
use serde_json::json;

use crate::common::{Client, cif, folder, input, save, setup, times};
use crate::nxazint::Azint;
use crate::pictures::{SMALL, no_clash};
use crate::screen::{SIZES, Screen};

fn first(screen: &Screen) -> (f64, usize) {
    let shown = screen.session().shown().unwrap();
    let rwp = shown
        .judged
        .as_ref()
        .unwrap()
        .as_ref()
        .unwrap()
        .factors
        .rwp_percent;
    (rwp, screen.session().view().snapshot.params.len())
}

fn refined(screen: &mut Screen) -> (f64, usize) {
    screen.click("Refine");
    screen.until("result", |s| {
        s.session().view().snapshot.fit.is_some()
            && (s.session().shown()).is_some_and(|shown| shown.judged.is_some())
    });
    first(screen)
}

fn by_key(screen: &mut Screen) {
    screen
        .harness
        .key_press_modifiers(Modifiers::COMMAND, Key::N);
    screen.until("form", |s| s.sees("New refinement"));
}

fn files(screen: &mut Screen, folder: &Path) {
    screen.pick(&folder.join("data.xye"));
    screen.click("Choose data files…");
    screen.until("data", |s| s.sees("2500 points, 12.00–61.98°, with σ"));
    screen.pick(&folder.join("g.cif"));
    screen.click("Choose CIF files…");
    screen.until("structure", |s| s.sees("Remove g.cif"));
}

fn experiment(screen: &Screen) -> std::sync::Arc<Experiment> {
    std::sync::Arc::clone(&screen.session().view().snapshot.experiment)
}

#[test]
fn it_refines_as_an_input_of_the_same_content_does() {
    let there = folder("same");
    input(&there);
    let mut screen = Screen::new("new", None);
    screen.picture("new-nothing-open");
    by_key(&mut screen);
    screen.until("what is missing", |s| {
        s.sees("Missing: data or a structure, wavelength, radiation, polarization, sampling")
    });
    screen.picture("new-empty");
    no_clash(&screen);
    files(&mut screen, &there);
    screen.typed("Wavelength", "1.2");
    screen.typed("Instrument name", "made up");
    screen.click("X-rays");
    screen.click("Fraction");
    screen.typed("Polarized fraction", "0.5");
    screen.click("the intensity at its 2θ");
    screen.click("Flat plate");
    screen.typed("Detector radius", "600");
    screen.until("nothing needed", |s| !s.sees("Missing:"));
    assert!(screen.sees("the asymmetry of the peaks at low angles is not calculated"));
    screen.picture("new-filled");
    // A click beside the form loses nothing of it.
    screen.click("All parameters");
    assert!(screen.sees("Do not create"));
    no_clash(&screen);

    let kept = there.join("made up");
    screen.pick(&kept);
    screen.click("Save instrument…");
    let kept = there.join("made up.json");
    screen.until("kept", |_| kept.exists());
    let instrument = Instrument::read(&kept).unwrap();
    assert_eq!(
        (instrument.radius_mm, instrument.axial),
        (Some(600.0), None)
    );

    screen.click("Create");
    screen.until("project", |s| !s.session().view().rows.is_empty());
    screen.settle();
    assert!(!screen.sees("Do not create"));
    assert!(screen.sees("the axial divergence is not known"));
    assert!(screen.session().unsaved(), "no file holds it");
    assert_eq!(screen.session().file(), None);
    assert_eq!(experiment(&screen).patterns[0].setup.radius_mm, Some(600.0));
    screen.picture("new-created");
    let free = screen.session().view();
    let free = free.snapshot.params.iter();
    let free = free
        .filter(|(_, param)| matches!(param.state, braggfit::engine::State::Free { .. }))
        .map(|(name, _)| name);
    assert!(free.clone().count() > 2);
    assert!(
        free.clone()
            .all(|name| name == "g/scale" || name.starts_with("pattern/background/"))
    );
    // Those of the input are not estimated.
    let [w, x] = ["W", "X"].map(|own| {
        let params = &screen.session().view().snapshot.params;
        params[&format!("pattern/{own}")].value
    });
    let by_form = refined(&mut screen);
    drop(screen);

    let same = there.join("same.toml");
    let text = format!(
        "[data]\nfile = \"data.xye\"\nsampling = \"point\"\n\
                [instrument]\nwavelength = 1.2\npolarization = 0.5\nradius_mm = 600\n\
                [specimen.plate]\n[[phase]]\nname = \"g\"\ncif = \"g.cif\"\n\
                [parameters]\n\"g/scale\" = {{ refine = true }}\n\
                \"pattern/background/*\" = {{ refine = true }}\n\
                \"pattern/W\" = {w}\n\"pattern/X\" = {x}\n"
    );
    std::fs::write(&same, text).unwrap();
    let mut screen = Screen::new("input", Some(&same)).ready();
    let by_input = refined(&mut screen);
    assert_eq!(by_form, by_input);
}

#[test]
fn a_model_without_data_is_made_and_simulated() {
    let there = folder("bare");
    input(&there);
    let mut screen = Screen::new("bare-window", None);
    by_key(&mut screen);
    screen.pick(&there.join("g.cif"));
    screen.click("Choose CIF files…");
    screen.until("structure", |s| {
        s.sees("Missing: wavelength, radiation, polarization")
    });
    screen.typed("Wavelength", "1.2");
    screen.click("X-rays");
    screen.click("Monochromator");
    screen.typed("Monochromator 2θ (°)", "26.6");
    screen.typed("Mosaic share", "0.8");
    screen.until("nothing needed", |s| !s.sees("Missing:"));
    screen.picture("new-bare");
    no_clash(&screen);
    screen.click("Create");
    screen.until("project", |s| !s.session().view().rows.is_empty());
    screen.settle();
    assert!(!screen.session().view().snapshot.has_data());

    screen.tool("Simulated data");
    screen.click("Write data for pattern…");
    screen.until("steps", |s| s.sees("as there are no data"));
    for (field, text) in [("from", "10"), ("to", "40"), ("step", "0.02")] {
        screen.typed(&format!("{field} of the simulation"), text);
    }
    screen.settle();
    screen.picture("simulated-bare");
    no_clash(&screen);
    let made = there.join("made.xye");
    screen.pick(&made);
    screen.click("Write data for pattern…");
    screen.until("simulated data", |s| s.sees("made.xye"));

    let bare = there.join("bare.toml");
    let text = "[instrument]\nwavelength = 1.2\n\
                polarization = { monochromator = 26.6, mosaic = 0.8 }\n\
                [[phase]]\nname = \"g\"\ncif = \"g.cif\"\n";
    std::fs::write(&bare, text).unwrap();
    let project = braggfit::cli::read(braggfit::mcp::Source::File(&bare))
        .unwrap()
        .project;
    let asked = Simulation {
        seed: 1,
        counts: None,
        steps: Some(Steps {
            from: 10.0,
            to: 40.0,
            step: 0.02,
        }),
    };
    let same = braggfit::mcp::simulate::simulated(&project, None, None, asked).unwrap();
    assert_eq!(std::fs::read_to_string(made).unwrap(), same.text());
}

#[test]
fn the_bin_width_comes_from_the_data_and_is_checked_while_it_is_typed() {
    let there = folder("bins");
    input(&there);
    let mut screen = Screen::new("bins-window", None);
    by_key(&mut screen);
    files(&mut screen, &there);
    // Neither is chosen for whoever measured in steps.
    screen.until("data", |s| s.sees("Missing:"));
    screen.settle();
    assert!(!screen.sees("Bin width (°)") && !screen.sees("the step of the data"));
    screen.click("the mean of a bin");
    screen.until("step", |s| s.sees("the step of the data"));
    for label in ["X-ray tube", "Cu Kα1 + Kα2", "Fraction"] {
        screen.click(label);
    }
    screen.typed("Polarized fraction", "0.5");
    screen.until("nothing needed", |s| !s.sees("Missing:") && !s.sees("⚠"));
    screen.typed("Bin width (°)", "0.05");
    screen.until("refusal", |s| {
        s.sees("a bin width of 0.05 ° does not fit points 0.020000 ° apart")
    });
    assert!(!screen.sees("the step of the data"));
    screen.settle();
    screen.picture("bins-too-wide");
    no_clash(&screen);
    screen.click("Create");
    screen.settle();
    assert!(screen.sees("New refinement"));
    screen.typed("Bin width (°)", "0.005");
    screen.until("remark", |s| {
        s.sees("0.005000 °, is below the step of the data")
    });
    screen.settle();
    screen.picture("bins-narrow");
    no_clash(&screen);
    screen.typed("Bin width (°)", "");
    screen.click("the intensity at its 2θ");
    screen.click("the mean of a bin");
    screen.until("step", |s| s.sees("the step of the data"));
    screen.click("Create");
    screen.until("project", |s| !s.session().view().rows.is_empty());
    assert_eq!(
        experiment(&screen).patterns[0].setup.sampling,
        Sampling::Bins { width: 0.02 }
    );
}

#[test]
fn a_file_without_bins_after_one_with_them_leaves_the_sampling_open() {
    let there = folder("bins-gone");
    input(&there);
    let axis: Vec<f64> = (0..500).map(|i| 12.0 + f64::from(i) / 64.0).collect();
    let frames = vec![vec![1.0; axis.len()]];
    Azint::new(axis, frames).write(&there.join("bins.h5"));
    let mut screen = Screen::new("bins-gone-window", None);
    by_key(&mut screen);
    screen.pick(&there.join("bins.h5"));
    screen.click("Choose data files…");
    screen.until("bins", |s| s.sees("Bin width (°)"));
    screen.click("Remove bins.h5");
    files(&mut screen, &there);
    screen.settle();
    assert!(!screen.sees("Bin width (°)"));
}

#[test]
fn a_saved_instrument_is_picked_again_with_its_gaps() {
    let there = folder("again");
    input(&there);
    let mut screen = Screen::new("again-window", None);
    let home = |screen: &Screen| screen.session().place().folder.join("settings/instruments");
    by_key(&mut screen);
    files(&mut screen, &there);
    screen.until("none yet", |s| s.sees("None saved yet"));
    screen.click("Neutrons");
    assert!(!screen.sees("Data are corrected"), "neutrons have none");
    screen.typed("S/L", "0.01");
    screen.until("half", |s| s.sees("give both S/L and H/L"));
    screen.typed("S/L", "");
    std::fs::create_dir_all(home(&screen)).unwrap();
    let kept: PathBuf = home(&screen).join("half known.json");
    screen.pick(&kept);
    screen.click("Save instrument…");
    screen.until("kept", |s| s.sees("Choose a saved one"));
    assert_eq!(Instrument::read(&kept).unwrap().name, "half known");
    screen.click("Do not create");

    by_key(&mut screen);
    screen.click("Choose a saved one");
    screen.click("half known");
    screen.until("read", |s| {
        s.sees("Missing: data or a structure, wavelength, sampling")
    });
    screen.picture("new-instrument-picked");

    // A file that is something else says so and changes nothing.
    let other = there.join("other.json");
    std::fs::write(&other, "{ \"radius\": 3 }").unwrap();
    screen.pick(&other);
    screen.click("From file…");
    screen.until("reason", |s| s.sees("not the values of an instrument"));
    assert!(screen.sees("Missing: data or a structure, wavelength, sampling"));
}

#[test]
fn the_last_wavelength_is_offered_and_not_filled_in() {
    let there = folder("last");
    let path = input(&there);
    std::fs::create_dir_all(there.join("settings")).unwrap();
    let settings = "{ \"wavelength\": 1.2 }";
    std::fs::write(there.join("settings/window.json"), settings).unwrap();
    let mut screen = Screen::new("last", Some(&path)).ready();
    screen.click("New…");
    screen.until("form", |s| s.sees("Use 1.2 of last time"));
    assert!(screen.sees("Missing: data or a structure, wavelength"));
    screen.click("Use 1.2 of last time");
    screen.until("filled", |s| {
        s.sees("Missing: data or a structure, radiation")
    });
}

#[test]
fn a_change_that_is_not_saved_is_asked_about_and_a_refusal_changes_nothing() {
    let there = folder("asked");
    let path = input(&there);
    let mut screen = Screen::new("asked", Some(&path)).ready();
    screen.click("refine step 4 Zero");
    screen.until("change", |s| s.session().unsaved());
    let before = screen.session().view().snapshot.revision;
    screen.click("New…");
    screen.until("question", |s| s.sees("Start a new refinement?"));
    screen.click("Do not save");
    screen.until("form", |s| s.sees("New refinement"));
    files(&mut screen, &there);
    // One with an error in it: the form stays and says why.
    std::fs::write(there.join("g.cif"), "nothing").unwrap();
    screen.typed("Wavelength", "1.2");
    assert!(screen.sees("X-ray tube"));
    screen.click("Neutrons");
    screen.settle();
    assert!(!screen.sees("X-ray tube"), "neutrons come from no tube");
    screen.click("the intensity at its 2θ");
    screen.click("Create");
    screen.until("reason", |s| s.sees("g.cif"));
    screen.until("reason", |s| s.sees("⚠"));
    assert!(screen.sees("Do not create"));
    assert_eq!(screen.session().view().snapshot.revision, before);
}

#[test]
fn the_form_fits_a_small_window() {
    for size in [SMALL, SIZES[1]] {
        let there = folder(&format!("small-{}", size[0]));
        input(&there);
        let mut screen = Screen::sized("small", Some(&there.join("p.toml")), size).ready();
        by_key(&mut screen);
        files(&mut screen, &there);
        screen.picture("new-form");
        no_clash(&screen);
        assert!(screen.sees("Do not create"));
    }
}

const INSTPRM: &str = "#GSAS-II instrument parameter file\nType:PXC\nBank:1.0\nLam:1.2\n\
    Zero:0.01\nPolariz.:0.5\nU:20.0\nV:-10.0\nW:30.0\nX:1.0\nY:2.0\nZ:0.5\nSH/L:0.004\n\
    Azimuth:0.0\n";
const IRF: &str = "Made up\n0.002 0 0.001 0.01 0.02 0\n0.002 0 0.001 0.01 0.02 0\n";

fn value(screen: &Screen, name: &str) -> f64 {
    let view = screen.session().view();
    let mut own = (view.snapshot.params.iter()).filter(|(own, _)| own.ends_with(name));
    let found = own.next().unwrap().1.value;
    assert!(own.all(|(_, param)| param.value == found), "{name}");
    found
}

#[test]
fn an_instrument_of_another_program_fills_the_form() {
    let there = folder("instprm");
    input(&there);
    let file = there.join("made up.instprm");
    std::fs::write(&file, INSTPRM).unwrap();
    let irf = there.join("made.irf");
    std::fs::write(&irf, IRF).unwrap();
    let mut screen = Screen::new("instprm-window", None);
    by_key(&mut screen);
    files(&mut screen, &there);
    screen.pick(&irf);
    screen.click("From file…");
    screen.until("what the file does not say", |s| {
        s.sees("Missing: wavelength, radiation, polarization, sampling, Res")
    });
    screen.picture("new-irf");
    no_clash(&screen);

    screen.pick(&file);
    screen.click("From file…");
    screen.until("read", |s| s.sees("Missing: sampling"));
    assert!(screen.sees("from the file of the instrument"));
    assert!(screen.sees("U 0.002   V -0.001   W 0.003   X 0.01   Y 0.02"));
    screen.click("the intensity at its 2θ");
    screen.until("nothing needed", |s| !s.sees("Missing:"));
    screen.picture("new-instprm");
    no_clash(&screen);
    screen.click("Remove the zero");
    screen.click("Create");
    screen.until("project", |s| !s.session().view().rows.is_empty());
    screen.settle();
    let setup = &experiment(&screen).patterns[0].setup;
    assert_eq!(setup.lines[0].wavelength, 1.2);
    for (name, expected) in [("/U", 0.002), ("/W", 0.003), ("/Y", 0.02), ("/zero", 0.0)] {
        assert_eq!(value(&screen, name), expected, "{name}");
    }
}

#[test]
fn an_instrument_goes_onto_the_pattern_that_is_shown() {
    let there = folder("onto");
    let path = input(&there);
    let file = there.join("made.instprm");
    std::fs::write(&file, INSTPRM).unwrap();
    let irf = there.join("made.irf");
    std::fs::write(&irf, IRF).unwrap();
    let mut screen = Screen::new("onto-window", Some(&path)).ready();
    let now = |screen: &Screen| {
        let setup = &experiment(screen).patterns[0].setup;
        let params = &screen.session().view().snapshot.params;
        format!("{:?} {params:?}", (&setup.lines, &setup.radiation))
    };
    let before = now(&screen);
    let import = |screen: &mut Screen, file: &Path| {
        screen.pick(file);
        screen.click("Import");
        screen.click("Instrument (.instprm, .prm, .irf)…");
        screen.until("question", |s| s.sees("Import the values of an instrument"));
    };
    import(&mut screen, &file);
    screen.until("notes", |s| s.sees("Z = 0.5"));
    screen.picture("onto-instprm");
    no_clash(&screen);
    screen.click("Import values");
    screen.until("values", |s| !s.sees("Do not import"));
    assert_eq!(value(&screen, "/U"), 0.002);
    assert_eq!(value(&screen, "/zero"), 0.01);
    screen.click("Undo");
    screen.until("before", |s| value(s, "/zero") == 0.0);
    assert!(now(&screen) == before, "one undo");

    import(&mut screen, &irf);
    screen.click("Import values");
    assert!(screen.sees("Do not import"), "Res is not chosen");
    screen.click("Res of the file");
    screen.click("1: U V W, and X tan θ + Y / cos θ");
    screen.click("Import values");
    screen.until("resolution", |s| {
        format!("{:?}", experiment(s).patterns[0].setup).contains("ResolutionFile")
    });
    assert_eq!(value(&screen, "/U"), 0.0);
}

#[test]
fn a_file_in_the_wrong_place_is_named_where_it_was_chosen() {
    let there = folder("misplaced");
    input(&there);
    let mut screen = Screen::new("misplaced-window", None);
    by_key(&mut screen);
    screen.pick(&there.join("data.xye"));
    screen.click("Choose CIF files…");
    screen.until("reason", |s| s.sees("expected a data_ block"));
    assert!(screen.sees("Remove data.xye"));
    screen.pick(&there.join("g.cif"));
    screen.click("Choose data files…");
    screen.until("reason", |s| s.sees("this is a CIF"));
    let old = there.join("11bm.prm");
    let times =
        "INS   BANK      1\nINS   HTYPE   PNTR\nINS  1 ICONS   5000.00      0.00      0.00\n";
    std::fs::write(&old, times).unwrap();
    screen.pick(&old);
    screen.click("From file…");
    let words = "11bm.prm: it is for times of flight";
    screen.until("reason", |s| s.sees(words));
    assert!(!screen.sees("PhaseSmith") && !screen.sees(&there.display().to_string()));
    screen.settle();
    screen.picture("misplaced");
    // The form goes on without that file and with what was typed.
    for label in ["X-ray tube", "Cu Kα1 + Kα2", "the intensity at its 2θ"] {
        screen.click(label);
    }
    screen.click("Fraction");
    screen.typed("Polarized fraction", "0.5");
    screen.pick(&old);
    screen.click("From file…");
    screen.settle();
    screen.click("Remove the file of the instrument");
    screen.click("Remove g.cif");
    screen.click("Remove data.xye");
    files(&mut screen, &there);
    assert!(!screen.sees("Missing:"));
    screen.click("Create");
    screen.until("project", |s| !s.session().view().rows.is_empty());
    let lines = &experiment(&screen).patterns[0].setup.lines;
    let lines: Vec<f64> = lines.iter().map(|line| line.wavelength).collect();
    assert_eq!(lines, [1.5405929, 1.5444274]);
}

#[test]
fn what_a_cif_has_wrong_is_said_when_it_is_added_and_when_a_project_is_opened() {
    let there = folder("cif");
    let path = there.join("p.json");
    save(&Project::new(setup(300, 1.0)).unwrap(), &path);
    let mut screen = Screen::opened("cif-notes", &path, SIZES[0]);
    let text = std::fs::read_to_string(cif()).unwrap();
    let add = |screen: &mut Screen, row: &str| {
        let own = there.join("added.cif");
        std::fs::write(&own, format!("{}\n{row}\n", text.trim_end())).unwrap();
        screen.click("+ Phase");
        screen.settle();
        screen.reach("Add from CIF…");
        screen.pick(&own);
        screen.click("Add from CIF…");
    };
    add(&mut screen, "Z1 O 0.1 0.6 0.1 -0.5 0.01");
    screen.until("reason", |s| s.sees("Z1 O 0.1 0.6 0.1 -0.5"));
    add(&mut screen, "Z1 O 0.1 0.6 0.1 1 -0.003");
    let below = "Z1 has a displacement below zero in the file";
    screen.until("note", |s| s.sees(&format!("phase2: {below}")));
    assert!(!screen.sees("phase2: phase2:"));
    screen.settle();
    screen.picture("cif-note");
    screen.click("Close the notes");

    // As a version saved it that lost the atom without a word.
    let read = std::fs::read_to_string(&path).unwrap();
    let mut saved: serde_json::Value = serde_json::from_str(&read).unwrap();
    let whole = saved["cifs"][0].as_str().unwrap().trim_end().to_owned();
    saved["cifs"][0] = format!("{whole}\nZ1 O 0.1 0.6 0.1 1 -0.003\n").into();
    let lost = there.join("lost.json");
    std::fs::write(&lost, saved.to_string()).unwrap();
    let mut screen = Screen::opened("cif-lost", &lost, SIZES[0]);
    screen.until("lost atom", |s| s.sees("Z1 O 0.1"));
    screen.settle();
    screen.picture("cif-lost");

    screen.tool("AI client");
    screen.click("Let an AI client in");
    screen.until("server", |s| s.session().place().server.is_some());
    let client = Client::looking(screen.session().place().server.as_ref().unwrap());
    let base = screen.session().view().snapshot.revision;
    let asked = json!({ "path": "lost.json", "base_revision": base });
    let told = client.call("open_project", asked).unwrap();
    assert!(
        told["notes"].to_string().contains("Z1 O 0.1"),
        "{}",
        told["notes"]
    );
}

#[test]
fn an_instrument_file_of_gsas_goes_onto_a_bank() {
    let there = folder("bank");
    let project = times();
    let path = there.join("bank.toml");
    save(&project, &path);
    let file = there.join("bank.prm");
    let text = "INS   BANK      1\nINS   HTYPE   PNTR\n\
                INS  1 ICONS   5100.00     -2.00      4.00\nINS  1BNKPAR    1.0000    -80.00\n";
    std::fs::write(&file, text).unwrap();
    let mut screen = Screen::new("bank-window", Some(&path)).ready();
    screen.pick(&file);
    screen.click("Load instrument…");
    screen.until("question", |s| s.sees("Import the values of an instrument"));
    screen.click("Import values");
    screen.until("values", |s| !s.sees("Do not import"));
    assert_eq!(value(&screen, "/difC"), 5100.0);
    let setup = &experiment(&screen).patterns[0].setup;
    assert_eq!(TimeOfFlight::of(setup).unwrap().two_theta, 80.0);
}

#[test]
fn a_cif_opens_for_its_distances() {
    let there = folder("cif_alone");
    let path = there.join("alone.cif");
    std::fs::copy(cif(), &path).unwrap();
    let mut screen = Screen::sized("cif_alone", Some(&path), SIZES[0]).ready();
    assert_eq!(
        screen.session().view().snapshot.experiment.patterns[0]
            .setup
            .phases[0]
            .name,
        "alone"
    );
    screen.reach("Calculate distances and angles");
    screen.click("Calculate distances and angles");
    screen.until("distances", |s| s.session().place().geometry.is_some());
    screen.picture("cif-alone");
    no_clash(&screen);
}
