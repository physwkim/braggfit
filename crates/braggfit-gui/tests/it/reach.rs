//! Every command of the project has a way in through the window.

use std::collections::BTreeSet;
use std::path::{Path, PathBuf};

use braggfit_engine::{BackgroundSpec, PeakShape, Radiation, Sampling, TermSpec};
use braggfit_gui::corrections;
use braggfit_gui::forms::kind;
use braggfit_gui::model::{example_name, shape_name};
use braggfit_gui::session::Session;
use braggfit_mcp::conventional::{ConventionalCell, constants, conventional_cell};
use braggfit_mcp::view::{self, Axis};
use braggfit_project::index::{Conventional, System};
use braggfit_project::{Command, End, Origin};
use egui_kittest::kittest::Queryable as _;
use serde::de::DeserializeOwned;
use serde_json::{Value, json};

use crate::common::{folder, save, two_patterns};
use crate::screen::{SIZES, Screen, press};
use crate::search::{few, quick, search};
use crate::setup::assert_every_field_was_changed;

fn commands() -> BTreeSet<String> {
    variants::<Command>(json!("no such"))
}

/// The names of all variants, as serde lists them for `other`, which does not exist.
fn variants<T: DeserializeOwned>(other: Value) -> BTreeSet<String> {
    let error = serde_json::from_value::<T>(other).err().unwrap();
    let error = error.to_string();
    let (_, names) = error.split_once("expected one of").unwrap();
    let names = names.split('`').skip(1).step_by(2);
    names.map(str::to_owned).collect()
}

/// What `every_command_of_the_indexing_has_a_widget` reaches, on data of its own.
const INDEXING: [&str; 7] = [
    "add_cell",
    "compare",
    "index",
    "load_data",
    "edit_peaks",
    "find_peaks",
    "waves",
];

/// The commands that made the snapshots of the project.
fn changed(screen: &Screen) -> BTreeSet<String> {
    let history = &screen.session().view().history;
    let commands = history.iter().filter_map(|own| match &own.origin {
        Origin::Changed(command) => Some(json!(command)),
        _ => None,
    });
    let names =
        commands.flat_map(|own| own.as_object().unwrap().keys().cloned().collect::<Vec<_>>());
    names.collect()
}

fn revision(session: &Session) -> u64 {
    session.view().snapshot.revision
}

/// Does something in the window and waits for the snapshot that it makes.
pub fn changes(screen: &mut Screen, what: &str, act: impl FnOnce(&mut Screen)) {
    let before = revision(screen.session());
    act(screen);
    screen.until(what, |s| {
        revision(s.session()) > before && !s.session().pending()
    });
    screen.harness.run_steps(3);
}

pub fn enters(screen: &mut Screen, field: &str, text: &str) {
    changes(screen, field, |s| {
        s.reach(field);
        s.enter(field, text);
    });
}

/// Opens a menu or a list and takes something in it.
pub fn chooses(screen: &mut Screen, list: &str, item: &str) {
    changes(screen, item, |s| {
        s.reach(list);
        s.click(list);
        s.take(item);
    });
}

pub fn loads(screen: &mut Screen, button: &str, file: &Path) {
    changes(screen, button, |s| {
        s.reach(button);
        s.pick(file);
        s.click(button);
    });
}

fn from_menu(screen: &mut Screen, parameter: &str, item: &str) {
    changes(screen, item, |s| {
        s.enter("filter", parameter);
        let at = s.node(parameter).rect();
        press(&mut s.harness, at, egui::PointerButton::Secondary);
        s.harness.run_steps(2);
        s.click(item);
    });
}

fn saved(folder: &Path) -> PathBuf {
    let path = folder.join("two.json");
    save(&two_patterns(600), &path);
    path
}

fn load_energies(screen: &mut Screen, file: &Path) {
    screen.reach("Load energies…");
    screen.click("Load energies…");
    screen.settle();
    screen.enter("angle of the detector", "14");
    loads(screen, "Choose the energies…", file);
}

fn load_pairs(screen: &mut Screen, file: &Path) {
    screen.reach("Load G(r)…");
    screen.click("Load G(r)…");
    screen.settle();
    loads(screen, "Choose the G(r)…", file);
}

pub fn load_list(screen: &mut Screen, format: &str, phase: Option<&str>, file: &Path) {
    let button = "Load a list of intensities…";
    screen.reach(button);
    screen.click(button);
    screen.settle();
    screen.reach("format of the list");
    screen.click("format of the list");
    screen.click(format);
    screen.settle();
    if let Some(phase) = phase {
        screen.click("phase of the list");
        screen.click_button(phase);
        screen.settle();
    }
    loads(screen, "Choose the list…", file);
}

pub fn body(screen: &mut Screen) {
    for (field, text) in [
        ("name", "so"),
        ("atoms", "S1 O1"),
        ("centre", "S1"),
        ("first axis to", "O1"),
        ("second towards", "Pb1"),
    ] {
        let field = format!("{field} of the new body");
        screen.reach(&field);
        screen.typed(&field, text);
    }
    changes(screen, "body", |s| {
        s.reach("Make body");
        s.click("Make body");
    });
}

const RESOLUTION: &str = "Made up\n0.02 0 0.01 0.01 0.02 0\n0.02 0 0.01 0.01 0.02 0\n";
const CURVE: &str = "O1: gaussians 7 10 + 1";
const AXIAL: &str = "axial divergence first: axial";
const ANOMALOUS: &str = "f′ and f″ first/g: anomalous";
const PAIR: &str = "f′ f″ of an atom first/g: f′ f″";
const WIDTHS: &str = "widths first/g: widths";
const LE_BAIL: &str = "intensities from first/g: intensities from";
const PARTICLES: &str = "particles (µm) first: particles";
const SPHERE: &str = "sphere or body first/g: sphere";
const LENGTH: &str = "scattering length first/g: length";

/// A moment on one atom of the phase g, which has neutrons.
pub fn magnetic(screen: &mut Screen) {
    moments(screen, "0 0 1/2");
}

/// Moments of the phase g with the wave vector `k`.
pub fn moments(screen: &mut Screen, k: &str) {
    screen.settle();
    screen.reach("Magnetic structure of g");
    screen.click("Magnetic structure of g");
    screen.reach("wave vector k g");
    screen.typed("wave vector k g", k);
    enters(
        screen,
        "moment of an atom g: moment of an atom",
        "Pb1: 0 1 0",
    );
}

/// A wave of the occupancy of an atom of the phase g.
fn first_wave(screen: &mut Screen) {
    screen.settle();
    screen.reach("Modulation of g");
    let k = "wave vector k of the waves of g";
    screen.reach(k);
    screen.typed(k, "0 0 0.31");
    screen.reach("From the space group g");
    screen.click("From the space group g");
    let add = |s: &mut Screen| {
        s.reach("Add wave g");
        s.click("Add wave g");
    };
    changes(screen, "wave", add);
}

/// The first wave, and away again to make room for a moment.
fn modulated(screen: &mut Screen) {
    first_wave(screen);
    enters(screen, "satellites to order g: satellite order", "2");
    let remove = "Remove the modulation of g";
    changes(screen, "removal", |s| {
        s.reach(remove);
        s.click(remove);
    });
}

const VALENCES: &str = "data_made
loop_
_valence_param_atom_1
_valence_param_atom_1_valence
_valence_param_atom_2
_valence_param_atom_2_valence
_valence_param_Ro
_valence_param_B
_valence_param_ref_id
Pb 2 O -2 2.112 0.37 made
";

#[test]
fn every_command_of_the_indexing_has_a_widget() {
    let folder = folder("indexing");
    let mut screen = Screen::opened("indexing", &saved(&folder), SIZES[1]);
    let mut reached = BTreeSet::new();
    screen.click("1 Data");
    let sharp = folder.join("sharp.xy");
    let two_theta: Vec<f64> = (0..9000).map(|i| 15.0 + 0.005 * f64::from(i)).collect();
    let cell = [6.1, 6.1, 6.1, 90.0, 90.0, 90.0];
    let counts = crate::cell::counts(&two_theta, cell, |_| true, 0.0, &[]);
    let points = two_theta.iter().zip(counts);
    let points: String = points.map(|(at, y)| format!("{at:.3} {y}\n")).collect();
    std::fs::write(&sharp, points).unwrap();
    loads(&mut screen, "Load data…", &sharp);
    screen.tool("Peaks of the pattern");
    changes(&mut screen, "peaks", |s| s.click("Find the peaks"));
    changes(&mut screen, "unused", |s| s.click("Use peak 1"));
    screen.tool("Cell from the peaks");
    screen.settle();
    for system in System::ALL.into_iter().skip(1) {
        screen.click(braggfit_mcp::cells::system(system));
    }
    screen.click("Look for the cell");
    screen.until("cells", |s| s.session().view().indexed().is_some());
    reached.insert("index".into());
    screen.click("Compare the cells");
    screen.until("comparison", |s| {
        let view = s.session().view();
        view.compared().is_some_and(|job| job.end.is_some())
    });
    reached.insert("compare".into());
    screen.tool("Propagation vector");
    screen.settle();
    // The other kinds take half a minute, and the tests of the search have them.
    screen.click("kinds of vectors");
    screen.settle();
    screen.click("special points");
    screen.settle();
    screen.click("Look for the vector");
    screen.until("vectors", |s| s.session().view().vectors().is_some());
    reached.insert("waves".into());
    screen.tool("Cell from the peaks");
    screen.settle();
    changes(&mut screen, "cell", |s| {
        s.typed("phase of the cell", "found");
        s.click("Le Bail fit");
    });
    screen.until("fit", |s| s.session().view().running().is_none());
    let there = |s: &Screen| s.session().view().snapshot.params.contains_key("found/a");
    assert!(there(&screen));
    reached.insert("add_cell".into());
    while there(&screen) {
        changes(&mut screen, "undo", |s| s.click("Undo"));
    }
    reached.extend(changed(&screen));
    assert_eq!(reached, INDEXING.map(str::to_owned).into());
}

#[test]
fn every_command_has_a_widget() {
    let folder = folder("every");
    let path = saved(&folder);
    let write = |name: &str, text: &str| {
        let path = folder.join(name);
        std::fs::write(&path, text).unwrap();
        path
    };
    let lines = (0..600).map(|i| {
        let at = 10.0 + 0.1 * f64::from(i);
        let peak = 500.0 * (-((at - 40.0) / 0.3).powi(2)).exp();
        format!("{at} {} 1.0\n", 5.0 + peak)
    });
    let data = write("data.xye", &lines.collect::<String>());
    let resolution = write("made.irf", RESOLUTION);
    let list = write("made.int", "title\ntitle\n1 1 1 8 120.5\n");
    let cif =
        Path::new(env!("CARGO_MANIFEST_DIR")).join("../braggfit-engine/tests/data/general.cif");

    let mut screen = Screen::opened("every", &path, SIZES[1]);
    let mut reached: BTreeSet<String> = ["open", "calculate"].map(str::to_owned).into();
    screen.click("All parameters");
    assert!(screen.sees("g/a"));
    reached.insert("show".into());

    enters(&mut screen, "g/a value", "6.01");
    changes(&mut screen, "state", |s| s.click("refine g/a"));
    from_menu(&mut screen, "g/a", "Give second a value of its own");
    from_menu(
        &mut screen,
        "second/g/a",
        "Share the value of the others again",
    );

    screen.drawer("History");
    reached.insert("history".into());
    changes(&mut screen, "revert", |s| {
        s.click("snapshot 1");
        s.click("Go back to it");
    });
    for (button, command) in [("Undo", "undo"), ("Redo", "redo")] {
        changes(&mut screen, command, |s| s.click(button));
        reached.insert(command.into());
    }
    screen.click("All parameters");
    changes(&mut screen, "state", |s| {
        s.enter("filter", "g/a");
        s.click("refine g/a");
    });

    screen.settle();
    screen.click("Refine");
    screen.until("refinement", |s| {
        let job = s.session().view().job.clone();
        job.is_some_and(|job| matches!(job.end, Some(End::Refined { .. })))
    });
    reached.insert("refine".into());

    let table = folder.join("difference.txt");
    screen.pick(&table);
    screen.click("Export");
    screen.click("Resonance in first against second…");
    screen.until("difference", |s| s.sees("difference.txt"));
    let title = "# what resonant scattering changes in first, against second\n";
    let text = std::fs::read_to_string(&table).unwrap();
    assert!(text.starts_with(title), "{text}");
    reached.insert("contrast".into());

    screen.drawer("Series");
    let series = folder.join("series.xye");
    std::fs::copy(&data, &series).unwrap();
    screen.picks.lock().unwrap().push(vec![series; 500]);
    screen.click("Choose files…");
    screen.until("files", |s| s.sees("500 chosen"));
    let further = folder.join("further.xye");
    std::fs::copy(&data, &further).unwrap();
    screen
        .picks
        .lock()
        .unwrap()
        .push(vec![further.clone(); 500]);
    screen.click("files of second");
    screen.until("more files", |s| s.sees("keeps its data").eq(&false));
    screen.click("keep those of every file");
    screen.click("Refine all files");
    screen.until("progress", |s| {
        let job = s.session().view().job.clone();
        s.harness.query_by_label("Cancel").is_some() && job.is_some_and(|job| job.tally().done > 0)
    });
    reached.extend(["sequence", "job"].map(str::to_owned));
    screen.click("Cancel");
    screen.until("cancellation", |s| {
        let job = s.session().view().job.clone();
        job.is_some_and(|job| {
            matches!(
                job.end,
                Some(End::Sequence {
                    cancelled: true,
                    ..
                })
            )
        })
    });
    let job = screen.session().view().job.clone().unwrap();
    assert_eq!(job.files[0].others[0].path, further);
    reached.insert("cancel".into());
    let first = screen.harness.query_all_by_label("series.xye").next();
    let at = first.unwrap().rect();
    screen.press(at);
    screen.until("file", |s| s.sees("File 1 of the series"));
    reached.insert("open_file".into());
    let steps = folder.join("steps.txt");
    screen.pick(&steps);
    screen.take("Iterations of file 1 in first…");
    screen.until("iterations", |_| steps.exists());
    let table = folder.join("series.csv");
    screen.pick(&table);
    screen.click("Save table…");
    screen.until("table", |_| table.exists());
    reached.insert("write_table".into());

    let few = write("few.int", &few());
    quick(&mut screen, &few);
    search(&mut screen);
    reached.insert("search".into());
    changes(&mut screen, "solution", |s| {
        s.reach("Take over solution 1");
        s.click("Take over solution 1");
    });

    screen.click("1 Data");
    enters(&mut screen, "weight first: weight", "2");
    enters(&mut screen, "most iterations first: iterations", "3");
    enters(&mut screen, "polarization first: polarization", "0.9");
    let monochromator = "monochromator 2θ (°) first: monochromator";
    enters(&mut screen, monochromator, "26.6 0.8");
    let radiation = screen.session().view().snapshot.experiment.patterns[0]
        .setup
        .radiation;
    let Radiation::XRay { polarization } = radiation else {
        panic!("{radiation:?}")
    };
    assert!((polarization - 0.550_153).abs() < 1e-6, "{polarization}");
    screen.picture("reach-monochromator");
    // Off again before the excluded region, which it refuses.
    let filter = "Fourier filter first: background filter";
    enters(&mut screen, filter, "100");
    enters(&mut screen, filter, "");
    enters(&mut screen, "least value first: background least", "0");
    enters(&mut screen, "exclude first: excluded", "20 to 21");
    enters(&mut screen, "another line first: line", "1.0025, 0.5");
    chooses(
        &mut screen,
        "weighting first: weighting",
        "likelihood of counts",
    );
    enters(&mut screen, AXIAL, "0.01 0.02");
    enters(&mut screen, AXIAL, "");
    chooses(&mut screen, "shape first: shape", "gaussian");
    chooses(&mut screen, "shape first/g: shape", "gaussian");
    enters(&mut screen, "polynomial terms first: background terms", "3");
    let radius = "radius (mm) first: radius";
    enters(&mut screen, radius, "217.5");
    let bins = "bin width (°) first: sampling";
    enters(&mut screen, bins, "0.02");
    screen.reach(bins);
    screen.settle();
    screen.picture("sampling");
    let setup = &screen.session().view().snapshot.experiment.patterns[0].setup;
    assert_eq!(setup.radius_mm, Some(217.5));
    assert_eq!(setup.sampling, Sampling::Bins { width: 0.02 });
    enters(&mut screen, radius, "");
    enters(&mut screen, bins, "");
    changes(&mut screen, "correction", |s| {
        s.reach("Add correction");
        s.click("Add correction");
        let example = &braggfit_mcp::view::corrections()[0];
        s.click(&braggfit_gui::model::example_name(example));
    });
    loads(&mut screen, "Load resolution file…", &resolution);
    loads(&mut screen, "Load measured background…", &data);
    loads(&mut screen, "Load data…", &data);
    changes(&mut screen, "intensities", |s| {
        s.reach("Load intensities…");
        s.pick(&list);
        s.click("Load intensities…");
        s.click("areas");
    });
    changes(&mut screen, "atoms", |s| {
        s.reach("Use the atoms");
        s.click("Use the atoms");
    });
    screen.tool("Conventional cell");
    screen.settle();
    screen.click("source of the lattice");
    screen.settle();
    screen.take("g of first");
    screen.settle();
    screen.click("Find the cells");
    screen.until("cells", |s| s.sees("Reduced cell of Niggli"));
    screen.settle();
    let asked = ConventionalCell {
        pattern: Some("first".into()),
        ..ConventionalCell::default()
    };
    let snapshot = screen.session().view().snapshot.clone();
    let found = conventional_cell(&asked, || Ok(snapshot)).unwrap().found;
    let other = |own: &&Conventional| own.axes[0][0].abs() < 0.5;
    let other = found.monoclinic.iter().find(other).unwrap();
    screen.click(&constants(&other.cell).join(" "));
    screen.settle();
    screen.click("g to its standard setting");
    screen.until("the refusal", |s| s.sees("standard setting already"));
    screen.picture("lattice-standard");
    changes(&mut screen, "axes", |s| s.click("Move the phase"));
    changes(&mut screen, "undo", |s| s.click("Undo"));
    reached.insert("change_axes".into());
    screen.tool("Space groups");
    screen.settle();
    screen.click("Magnetic groups");
    screen.settle();
    screen.typed("index of the groups", "8");
    screen.click("Subgroups of g");
    screen.until("the subgroups", |s| s.sees("subgroups of g"));
    screen.settle();
    screen.click("P1");
    screen.settle();
    changes(&mut screen, "lower_symmetry", |s| s.click("Write g in it"));
    changes(&mut screen, "undo", |s| s.click("Undo"));
    reached.insert("lower_symmetry".into());
    screen.tool("Conventional cell");
    screen.settle();
    screen.enter("atoms that mark the layers", "Pb");
    changes(&mut screen, "stack_layers", |s| s.click("Make layers"));
    changes(&mut screen, "undo", |s| s.click("Undo"));
    reached.insert("stack_layers".into());
    screen.click("1 Data");
    let symmetry = "symmetry instead g: symmetry";
    enters(&mut screen, symmetry, "x,y,z; -x,y+1/2,-z");
    let curve = "scattering curve first/g: scattering";
    enters(&mut screen, curve, CURVE);
    enters(&mut screen, SPHERE, "O1: 0.4 2");
    changes(&mut screen, "spheres", |s| {
        s.reach("Remove sphere of O1 in g");
        s.click("Remove sphere of O1 in g");
    });
    chooses(&mut screen, ANOMALOUS, "from the table");
    enters(&mut screen, PAIR, "Pb1: -4 8.5");
    chooses(&mut screen, WIDTHS, "own ones, added to those");
    chooses(&mut screen, LE_BAIL, "the data, by Le Bail");
    let own = |label: &str, what: &str| format!("{label} first/g: {what}");
    enters(&mut screen, &own("only from", "extracted from"), "20 to 60");
    let kind = own("reflections", "reflections");
    chooses(&mut screen, &kind, "main ones");
    let listed = own("only these", "reflections listed");
    enters(&mut screen, &listed, "1 0 0; 1 1 0");
    enters(
        &mut screen,
        &own("held areas", "held areas"),
        "1 0 0: 25.5; 1 1 0: 3",
    );
    enters(
        &mut screen,
        &own("starting areas", "starting areas"),
        "1 0 0: 2; 1 1 0: 1",
    );
    enters(
        &mut screen,
        &own("overlaps alike", "overlaps alike"),
        "0.3 and 1.4",
    );
    let now = std::sync::Arc::clone(&screen.session().view().snapshot);
    let extraction = &now.experiment.patterns[0].setup.phases[0].extraction;
    assert_eq!(extraction.region, Some([20.0, 60.0]));
    assert_eq!(extraction.only, Some(braggfit_engine::Part::Main));
    assert_eq!(extraction.listed, [[1.0, 0.0, 0.0], [1.0, 1.0, 0.0]]);
    assert_eq!(extraction.held.len(), 2);
    assert_eq!(extraction.start[0].area, 2.0);
    assert_eq!(
        extraction.overlap.map(|own| own.tie),
        Some(braggfit_engine::Tie::Spread(1.4))
    );
    chooses(&mut screen, LE_BAIL, "its structure");
    enters(&mut screen, PARTICLES, "g: 28");
    enters(&mut screen, PARTICLES, "");
    chooses(&mut screen, "radiation first: radiation", "neutrons");
    enters(&mut screen, "symmetry instead g: symmetry", "x,y,z");
    changes(&mut screen, "layers", |s| {
        s.reach("Layers with faults of g");
        s.click("Layers with faults of g");
    });
    let shown = "transitions 2 probability g: faults 1/stack_of_layers/transitions/1/probability";
    enters(&mut screen, shown, "0.1");
    let now = std::sync::Arc::clone(&screen.session().view().snapshot);
    assert_eq!(now.params["g/stacking_2_probability"].value, 0.1);
    screen.picture("faults");
    changes(&mut screen, "perfect crystal", |s| {
        s.reach("Remove stack of layers");
        s.click("Remove stack of layers");
    });
    enters(&mut screen, "symmetry instead g: symmetry", "");
    enters(&mut screen, LENGTH, "O1: 5 - 2i");
    modulated(&mut screen);
    magnetic(&mut screen);
    let sum = "sum: 1 g/Pb1/x + 1 g/S1/x = 0.55 ± 0.01";
    enters(&mut screen, "add restraint", sum);
    changes(&mut screen, "restraints by χ²", |s| {
        let words = "weighted by the reduced χ² of the patterns, as FullProf does";
        s.reach(words);
        s.click(words);
    });
    body(&mut screen);
    screen.reach("Calculate distances and angles");
    screen.click("Calculate distances and angles");
    screen.until("distances", |s| s.session().place().geometry.is_some());
    reached.insert("geometry".into());
    screen.reach("longest distance");
    screen.typed("longest distance", "4.5");
    let before = screen.session().view().snapshot.experiment.restraints.len();
    screen.reach("Restrain to the present values");
    screen.click("Restrain to the present values");
    screen.until("restraints", |s| {
        s.session().view().snapshot.experiment.restraints.len() > before
    });
    reached.insert("restraints".into());
    screen.click("Undo");
    screen.until("undone", |s| {
        s.session().view().snapshot.experiment.restraints.len() == before
    });
    screen.reach("centre of the polyhedra");
    screen.typed("centre of the polyhedra", "Pb");
    screen.typed("step (Å) of the polyhedra", "0.1");
    screen.reach("Calculate polyhedra");
    screen.click("Calculate polyhedra");
    screen.until("polyhedra", |s| s.session().place().polyhedra.is_some());
    reached.insert("polyhedra".into());
    screen.settle();
    let shown = screen.session().place().polyhedra.clone().unwrap();
    assert!(!shown.spread.is_empty());
    screen.picture("polyhedra");
    let drawn = folder.join("drawn.vesta");
    screen.pick(&drawn);
    screen.reach("Export a drawing…");
    screen.click("Export a drawing…");
    screen.until("drawing", |_| drawn.exists());
    let text = std::fs::read_to_string(&drawn).unwrap();
    assert!(text.contains("\nSBOND\n 1 Pb "), "{text}");
    screen.reach("corners of the polyhedra");
    screen.typed("corners of the polyhedra", "O");
    let shape = folder.join("lead.dat");
    screen.pick(&shape);
    screen.reach("Export for SHAPE…");
    screen.click("Export for SHAPE…");
    screen.until("input of SHAPE", |_| shape.exists());
    let text = std::fs::read_to_string(&shape).unwrap();
    assert!(text.contains("\nPb1\nPb "), "{text}");
    let table = write("valences.cif", VALENCES);
    screen.pick(&table);
    screen.reach("Table of bond valences…");
    screen.click("Table of bond valences…");
    screen.settle();
    for (field, text) in [
        ("charges of the bonds", "Pb=2, S=6, O=-2"),
        ("pairs of the bonds", "S6+ O2- 1.624"),
    ] {
        screen.reach(field);
        screen.typed(field, text);
    }
    screen.reach("Find the charges");
    screen.click("Find the charges");
    screen.until("charges", |s| s.session().place().charges.is_some());
    reached.insert("charges".into());
    screen.settle();
    screen.reach("take charges 1");
    screen.picture("charges");
    screen.click("take charges 1");
    screen.settle();
    assert!(screen.sees("O=-2, Pb=2, S=6"));
    screen.reach("Calculate bond valence sums");
    screen.click("Calculate bond valence sums");
    screen.until("sums", |s| s.session().place().valences.is_some());
    screen.settle();
    assert!(screen.sees("over the atoms of the list"));
    screen.picture("valences");
    reached.insert("valences".into());
    screen.reach("ion of the map");
    screen.typed("ion of the map", "Pb2+");
    screen.reach("pairs of the bonds");
    screen.typed("pairs of the bonds", "Pb2+ O2- 2.112");
    screen.reach("Calculate valence map");
    screen.click("Calculate valence map");
    screen.until("valence map", |s| s.session().place().landscape.is_some());
    screen.settle();
    screen.reach("Export valence map…");
    screen.picture("valence-map");
    reached.insert("valence_map".into());
    let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("../braggfit-engine/tests/data");
    screen.pick_all(&[&data.join("fluorite.cif"), &data.join("zincite.cif")]);
    screen.reach("Structures to look at…");
    screen.click("Structures to look at…");
    screen.settle();
    screen.reach("Look at the structures");
    screen.click("Look at the structures");
    screen.until("survey", |s| {
        let survey = &s.session().view().survey;
        survey.as_ref().is_some_and(|job| job.end.is_some())
    });
    reached.insert("survey".into());
    screen.settle();
    let table = folder.join("survey.csv");
    screen.pick(&table);
    screen.reach("Export the survey…");
    screen.picture("survey");
    screen.click("Export the survey…");
    screen.until("table", |_| table.exists());
    let text = std::fs::read_to_string(&table).unwrap();
    assert_eq!(text.lines().count(), 3, "{text}");
    // Made up.
    let ions = "Pb2+ 0.13 1.2 9\nS6+ 0.1 0.3 4\nO2- 0.2 1.4\n";
    let ions = write("ions.txt", ions);
    screen.pick(&ions);
    screen.reach("Table of bond valences…");
    screen.click("Table of bond valences…");
    screen.settle();
    screen.reach("screening of the map");
    screen.typed("screening of the map", "0.7");
    screen.reach("energy, with what is lacking from the ions of the table");
    screen.click("energy, with what is lacking from the ions of the table");
    screen.reach("Calculate valence map");
    screen.click("Calculate valence map");
    screen.until("energy", |s| {
        let shown = s.session().place().landscape.clone();
        shown.is_some_and(|own| own.found.unit == "eV")
    });
    let map = folder.join("valence-map.txt");
    screen.pick(&map);
    screen.reach("Export valence map…");
    screen.click("Export valence map…");
    screen.until("valence map", |s| s.sees("valence-map.txt"));
    let found = screen.session().place().landscape.clone().unwrap();
    assert_eq!(std::fs::read_to_string(&map).unwrap(), found.text());
    let map = folder.join("valence-map.grd");
    screen.pick(&map);
    screen.reach("Export valence map…");
    screen.click("Export valence map…");
    screen.until("text map", |s| s.sees("valence-map.grd"));
    screen.reach("map of the drawing");
    screen.typed("map of the drawing", "valence-map.grd");
    let drawn = folder.join("with-map.vesta");
    screen.pick(&drawn);
    screen.reach("Export a drawing…");
    screen.click("Export a drawing…");
    screen.until("drawing with its map", |s| s.sees("its surface at"));
    let text = std::fs::read_to_string(&drawn).unwrap();
    assert!(text.contains("\n+1.000000 valence-map.grd\n"), "{text}");
    screen.drawer("Result");
    screen.reach("Density");
    screen.click("Density");
    screen.settle();
    screen.reach("Calculate map");
    screen.click("Calculate map");
    screen.until("map", |s| s.session().place().density.is_some());
    reached.insert("density".into());
    let table = folder.join("reflections.txt");
    screen.pick(&table);
    screen.click("Export");
    screen.click("Reflections of first…");
    screen.until("reflections", |s| s.sees("reflections.txt"));
    assert!(table.exists());
    reached.insert("reflections".into());
    let made = folder.join("simulated.xye");
    screen.pick(&made);
    screen.tool("Simulated data");
    screen.typed("seed of the simulation", "5");
    screen.typed("highest counts of the simulation", "2000");
    screen.settle();
    screen.picture("simulated");
    screen.click("Write data for first…");
    screen.until("simulated data", |s| s.sees("simulated.xye"));
    let title = "# simulated data of first, seed 5, 2000 counts at the highest point\n";
    let text = std::fs::read_to_string(&made).unwrap();
    assert!(text.starts_with(title), "{}", text.lines().next().unwrap());
    reached.insert("simulate".into());
    let made = folder.join("simulated.hkl");
    screen.pick(&made);
    for (field, text) in [
        ("lowest 2θ", "5"),
        ("highest 2θ", "30"),
        ("strongest counts", "10000"),
    ] {
        screen.typed(&format!("{field} of the simulation"), text);
    }
    screen.reach("Write reflections for first…");
    screen.click("Write reflections for first…");
    screen.until("simulated crystal", |s| s.sees("simulated.hkl"));
    let text = std::fs::read_to_string(&made).unwrap();
    assert!(
        text.starts_with("# simulated F² of a crystal of first, 2θ from 5° to 30°, seed 1"),
        "{}",
        text.lines().next().unwrap()
    );
    reached.insert("simulate_crystal".into());
    screen.click("Result");
    loads(&mut screen, "Add from CIF…", &cif);
    screen.click("pattern");
    screen.click("second");
    screen.settle();
    let lines = (0..600).map(|i| format!("{:.2} 5\n", 20.0 + 0.1 * f64::from(i)));
    let energies = write("energies.xy", &lines.collect::<String>());
    load_energies(&mut screen, &energies);

    let session = screen.session();
    assert_every_field_was_changed(&session.view().history);
    screen.click("pattern");
    screen.click("first");
    screen.settle();
    let list = write("list.txt", "1 0 0 25 1\n0 1 0 36 2\n");
    load_list(&mut screen, "columns h k l F² σ", Some("phase2"), &list);
    reached.extend(changed(&screen));

    // G(r) takes no magnetic structure, which the project has by now.
    let lines = (0..600).map(|i| format!("{:.2} 0.1\n", 1.0 + 0.02 * f64::from(i)));
    let distances = write("distances.xy", &lines.collect::<String>());
    let mut other = Screen::opened("every", &saved(&folder), SIZES[1]);
    other.click("1 Data");
    load_pairs(&mut other, &distances);
    reached.insert("load_pairs".into());

    let copy = folder.join("copy.h5");
    screen.pick(&copy);
    screen.click("Save as…");
    screen.until("file", |s| !s.session().unsaved());
    assert!(copy.exists());
    reached.insert("save".into());
    assert!(screen.session().view().beside.seen.is_some());
    reached.insert("focus".into());
    // What only an AI sends.
    reached.insert("point".into());
    // `times_of_flight_are_loaded_with_their_bank_in_one_step` does, on data of its own.
    reached.insert("take_calibration".into());
    reached.extend(INDEXING.map(str::to_owned));
    assert_eq!(reached, commands());
}

/// The model of the first pattern as it is now, for its kinds of corrections, shape and background.
fn kinds(screen: &Screen) -> [BTreeSet<String>; 3] {
    let setup = &screen.session().view().snapshot.experiment.patterns[0].setup;
    let kinds = |specs: Vec<Value>| specs.iter().map(|spec| kind(spec).to_owned()).collect();
    let terms = setup.terms.iter().map(|term| json!(term.spec()));
    let parts = setup.background_parts.iter().map(|part| json!(part.spec()));
    let shape = json!(setup.shape)["name"].as_str().map(str::to_owned);
    [
        kinds(terms.collect()),
        shape.into_iter().collect(),
        kinds(parts.collect()),
    ]
}

#[test]
fn every_correction_shape_and_background_has_a_widget() {
    let folder = folder("kinds");
    let path = saved(&folder);
    let resolution = folder.join("made.irf");
    std::fs::write(&resolution, RESOLUTION).unwrap();
    let data = folder.join("made.xy");
    std::fs::write(&data, "10 5\n80 5\n").unwrap();
    let mut screen = Screen::opened("kinds", &path, SIZES[0]);
    screen.click("1 Data");
    enters(&mut screen, "another line first: line", "1.0025, 0.5");
    chooses(&mut screen, "radiation first: radiation", "neutrons");
    magnetic(&mut screen);

    let mut reached: [BTreeSet<String>; 3] = Default::default();
    let mut note = |screen: &Screen| {
        for (all, now) in reached.iter_mut().zip(kinds(screen)) {
            all.extend(now);
        }
    };
    let title = |kind: &str| match corrections::named(&json!({ kind: {} })) {
        Some(named) => named.title.to_owned(),
        None => kind.replace('_', " "),
    };
    let removes = |screen: &mut Screen, kind: &str| {
        let label = format!("Remove {}", title(kind));
        changes(screen, "removal", |s| {
            s.reach(&label);
            s.click(&label);
        });
    };
    for (button, examples) in [
        ("Add correction", view::corrections()),
        ("Add part", view::background_parts()),
    ] {
        for example in examples {
            let kind = kind(&example);
            // These come with their data; an anisotropic extinction needs a crystal, magnetic domains a list,
            // satellites a modulated phase.
            let of_crystal = example["extinction"]["model"] == "anisotropic";
            if matches!(
                kind,
                "time_of_flight"
                    | "energy_dispersive"
                    | "pair_distribution"
                    | "phase_zero"
                    | "debye_over_time"
                    | "debye_over_energy"
                    | "magnetic_domains"
                    | "smallest_satellite_spacing"
            ) || of_crystal
            {
                continue;
            }
            let needed = match kind {
                "line_absorption" => Some("capillary"),
                "line_thickness" => Some("transmission"),
                _ => None,
            };
            let needed = needed.map(|needed| {
                let is_it = |example: &Value| example.get(needed).is_some();
                view::corrections().into_iter().find(is_it).unwrap()
            });
            if let Some(needed) = &needed {
                chooses(&mut screen, button, &example_name(needed));
            }
            chooses(&mut screen, button, &example_name(&example));
            note(&screen);
            if matches!(kind, "single" | "march" | "line_widths") {
                screen.reach(&format!("Remove {}", title(kind)));
                screen.settle();
                screen.picture(&format!("correction-{kind}"));
            }
            if kind == "hkl_factors" {
                let field = "only these first: correction 1/hkl_factors/only_listed";
                chooses(&mut screen, field, "true");
                note(&screen);
                screen.picture("correction-hkl_factors");
            }
            removes(&mut screen, kind);
            if let Some(needed) = &needed {
                removes(
                    &mut screen,
                    needed.as_object().unwrap().keys().next().unwrap(),
                );
            }
        }
    }
    for (button, file, kind) in [
        ("Load resolution file…", &resolution, "resolution_file"),
        ("Load measured background…", &data, "measured"),
    ] {
        loads(&mut screen, button, file);
        note(&screen);
        removes(&mut screen, kind);
    }
    for shape in view::shapes() {
        chooses(&mut screen, "shape first: shape", &shape_name(&shape));
        note(&screen);
        if shape["asymmetry"].is_array() && shape["name"] == "thompson_cox_hastings" {
            enters(&mut screen, AXIAL, "0.01 0.02");
            screen.reach(AXIAL);
            screen.settle();
            screen.picture("axial");
            enters(&mut screen, AXIAL, "");
        }
    }
    for shape in view::diverging_shapes() {
        chooses(&mut screen, "shape first/g: shape", &shape_name(&shape));
        let own = &screen.session().view().snapshot.experiment.patterns[0]
            .setup
            .phases[0]
            .shape;
        assert_eq!(json!(own), shape);
    }
    chooses(&mut screen, "shape first/g: shape", "that of the pattern");

    let lines = (0..600).map(|i| format!("{:.3} 5\n", 8000.0 * 1.001f64.powi(i)));
    let file = folder.join("times.xy");
    std::fs::write(&file, lines.collect::<String>()).unwrap();
    screen.reach("Load times of flight…");
    screen.click("Load times of flight…");
    screen.settle();
    screen.enter("angle of the bank", "90");
    screen.enter("difC of the bank", "5000");
    loads(&mut screen, "Choose the times…", &file);
    chooses(&mut screen, "Add part", "debye over time");
    chooses(&mut screen, "Add correction", "Shift of one phase");
    note(&screen);
    let mut screen = Screen::opened("kinds", &path, SIZES[0]);
    screen.click("1 Data");
    let lines = (0..600).map(|i| format!("{:.2} 5\n", 20.0 + 0.1 * f64::from(i)));
    let file = folder.join("energies.xy");
    std::fs::write(&file, lines.collect::<String>()).unwrap();
    load_energies(&mut screen, &file);
    chooses(&mut screen, "Add part", "debye over energy");
    note(&screen);
    for shape in view::shapes_by(Axis::Energy) {
        chooses(&mut screen, "shape first: shape", &shape_name(&shape));
        let own = &screen.session().view().snapshot.experiment.patterns[0].setup;
        assert_eq!(json!(own.shape)["name"], shape["name"]);
    }
    let mut screen = Screen::opened("kinds", &path, SIZES[0]);
    screen.click("1 Data");
    let lines = (0..600).map(|i| format!("{:.2} 0.1\n", 1.0 + 0.02 * f64::from(i)));
    let file = folder.join("distances.xy");
    std::fs::write(&file, lines.collect::<String>()).unwrap();
    load_pairs(&mut screen, &file);
    note(&screen);
    let mut screen = Screen::opened("kinds", &path, SIZES[0]);
    screen.click("1 Data");
    first_wave(&mut screen);
    let spacing = "Leave out small d of the satellites";
    chooses(&mut screen, "Add correction", spacing);
    note(&screen);
    let file = folder.join("list.txt");
    std::fs::write(&file, "1 0 0 25 1\n0 1 0 36 2\n").unwrap();
    let mut screen = Screen::opened("kinds", &path, SIZES[0]);
    screen.click("1 Data");
    chooses(&mut screen, "radiation first: radiation", "neutrons");
    magnetic(&mut screen);
    load_list(&mut screen, "columns h k l F² σ", None, &file);
    chooses(&mut screen, "Add correction", "Magnetic domains");
    note(&screen);
    assert_eq!(
        reached,
        [
            variants::<TermSpec>(json!("no such")),
            variants::<PeakShape>(json!({ "name": "no such" })),
            variants::<BackgroundSpec>(json!("no such")),
        ]
    );
}

#[test]
fn a_body_a_curve_and_distances_are_shown() {
    for size in SIZES {
        let folder = folder("atoms");
        let mut screen = Screen::opened("atoms", &saved(&folder), size);
        screen.click("1 Data");
        let curve = "scattering curve first/g: scattering";
        enters(&mut screen, curve, CURVE);
        let snapshot = std::sync::Arc::clone(&screen.session().view().snapshot);
        let phase = |i: usize| &snapshot.experiment.patterns[i].setup.phases[0];
        assert_eq!(phase(0).form_factors.len(), 1);
        assert_eq!(phase(1).form_factors.len(), 0);
        enters(&mut screen, SPHERE, "O1: 0.4 2");
        let now = std::sync::Arc::clone(&screen.session().view().snapshot);
        let shells = |i: usize| &now.experiment.patterns[i].setup.phases[0].shells;
        for i in [0, 1] {
            let (radius, order) = (0.4, 2);
            assert_eq!(
                shells(i)["O1"],
                braggfit_engine::Shell { radius, order }.into()
            );
        }
        assert_eq!(now.params["g/O1/radius"].value, 0.4);
        changes(&mut screen, "spheres", |s| {
            s.reach("Remove sphere of O1 in g");
            s.click("Remove sphere of O1 in g");
        });
        screen.reach("Remove curve of O1 in g");
        screen.settle();
        screen.picture("curve");

        // A body that cannot be is refused, and what was typed stays.
        let before = revision(screen.session());
        screen.reach("Make body");
        screen.click("Make body");
        screen.until("refusal", |s| s.sees("body"));
        screen.settle();
        assert_eq!(revision(screen.session()), before);
        body(&mut screen);
        let snapshot = std::sync::Arc::clone(&screen.session().view().snapshot);
        assert_eq!(snapshot.experiment.bodies[0].name, "so");
        screen.reach("longest distance");
        screen.typed("longest distance", "4");
        screen.click("Calculate distances and angles");
        screen.until("distances", |s| s.session().place().geometry.is_some());
        let geometry = screen.session().place().geometry.clone().unwrap();
        assert_eq!(geometry.revision, snapshot.revision);
        assert!(!geometry.found.is_empty());
        screen.reach("Remove body g/so");
        screen.settle();
        screen.picture("body");
        screen.reach("Calculate distances and angles");
        screen.settle();
        screen.picture("distances");

        changes(&mut screen, "removal", |s| {
            s.reach("Remove body g/so");
            s.click("Remove body g/so");
        });
        assert!(
            screen
                .session()
                .view()
                .snapshot
                .experiment
                .bodies
                .is_empty()
        );
        screen.tool("Distances, angles and bond valences");
        assert!(screen.sees("the project has changed since"));
        changes(&mut screen, "removal", |s| {
            s.reach("Remove curve of O1 in g");
            s.click("Remove curve of O1 in g");
        });
        screen.drawer("History");
        assert!(screen.sees("no scattering curves for g in first"));
        screen.settle();
        screen.picture("history-atoms");
    }
}

#[test]
fn a_phase_takes_anomalous_scattering_widths_and_a_particle_size() {
    for size in SIZES {
        let folder = folder("phase");
        let mut screen = Screen::opened("phase", &saved(&folder), size);
        screen.click("1 Data");
        let phase = |screen: &Screen| {
            let snapshot = &screen.session().view().snapshot;
            snapshot.experiment.patterns[0].setup.phases[0].clone()
        };
        chooses(&mut screen, ANOMALOUS, "from the table");
        enters(&mut screen, PAIR, "Pb1: -4 8.5");
        let now = phase(&screen).anomalous;
        assert!(now.table);
        assert_eq!(now.sites, [("Pb1".to_owned(), vec![[-4.0, 8.5]])].into());
        chooses(&mut screen, WIDTHS, "own ones, added to those");
        assert!(phase(&screen).own_widths);
        assert!(
            screen
                .session()
                .view()
                .snapshot
                .params
                .contains_key("first/g/X")
        );
        chooses(&mut screen, LE_BAIL, "the data, by Le Bail");
        assert!(phase(&screen).lebail);
        enters(&mut screen, PARTICLES, "g: 28");
        assert_eq!(phase(&screen).particle_um, Some(28.0));
        screen.settle();
        screen.picture("particles");

        let before = revision(screen.session());
        for (field, text, reason) in [
            (PAIR, "Q: 1 1", "not an atom"),
            (PARTICLES, "g: 28, k: 5", "no phase is named k"),
            (PARTICLES, "28", "is not of the form"),
        ] {
            screen.reach(field);
            screen.enter(field, text);
            screen.until("refusal", |s| s.sees(reason));
        }
        assert_eq!(revision(screen.session()), before);
        screen.reach("Remove f′ and f″ of Pb1 in g");
        screen.settle();
        screen.picture("anomalous");
        changes(&mut screen, "removal", |s| {
            s.click("Remove f′ and f″ of Pb1 in g");
        });
        assert!(phase(&screen).anomalous.sites.is_empty());
        chooses(&mut screen, WIDTHS, "those of the pattern");
        chooses(&mut screen, "radiation first: radiation", "neutrons");
        enters(&mut screen, PARTICLES, "");
        assert_eq!(phase(&screen).particle_um, None);
        screen.drawer("History");
        for words in [
            "f′ and f″ for Pb1 of g in first, the others from the table",
            "own widths for g in first",
            "particles in first: g 28 µm",
        ] {
            assert!(screen.sees(words), "{words}");
        }
    }
}

#[test]
fn a_length_with_an_imaginary_part_is_given_and_taken_back() {
    for size in SIZES {
        let folder = folder("lengths");
        let mut screen = Screen::opened("lengths", &saved(&folder), size);
        screen.click("1 Data");
        chooses(&mut screen, "radiation first: radiation", "neutrons");
        enters(&mut screen, LENGTH, "Pb1: 9.4");
        enters(&mut screen, LENGTH, "O1: 5.8 - 1.25i");
        let lengths = |screen: &Screen| {
            let snapshot = &screen.session().view().snapshot;
            snapshot.experiment.patterns[0].setup.phases[0]
                .lengths
                .clone()
        };
        let both = [
            ("O1".to_owned(), [5.8, -1.25].into()),
            ("Pb1".to_owned(), 9.4.into()),
        ];
        assert_eq!(lengths(&screen), both.into());

        let before = revision(screen.session());
        screen.enter(LENGTH, "Q: 1");
        screen.until("refusal", |s| s.sees("not an atom"));
        assert_eq!(revision(screen.session()), before);
        screen.reach("Remove length of O1 in g");
        screen.settle();
        screen.picture("lengths");
        changes(&mut screen, "removal", |s| {
            s.click("Remove length of O1 in g");
        });
        assert_eq!(lengths(&screen), [("Pb1".to_owned(), 9.4.into())].into());
        screen.drawer("History");
        assert!(screen.sees("scattering lengths for O1, Pb1 of g in first"));
    }
}
