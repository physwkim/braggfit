//! What a model can be given besides its parameters, set as a person does it.

use hrpd_engine::{
    BackgroundSpec, Part, Phase, PulseShape, Quantity, Setup, TermSpec, TimeOfFlight, Weighting,
};
use hrpd_project::Command;

use crate::common::{folder, project, save, times, two_patterns};
use crate::reach::{changes, chooses, enters, magnetic};
use crate::screen::{SIZES, Screen};

const SIZE: [f32; 2] = SIZES[0];

fn setup(screen: &Screen) -> Setup {
    let snapshot = &screen.session().view().snapshot;
    snapshot.experiment.patterns[0].setup.clone()
}

fn phase(screen: &Screen) -> Phase {
    setup(screen).phases[0].clone()
}

/// The project of two patterns, with the parts of the model open.
fn opened(name: &str) -> Screen {
    let path = folder(name).join("start.json");
    save(&two_patterns(600), &path);
    let mut screen = Screen::opened(name, &path, SIZE);
    screen.click("1 Data");
    screen
}

fn pictured(screen: &mut Screen, at: &str, name: &str) {
    screen.reach(at);
    screen.settle();
    screen.picture(name);
}

#[test]
fn a_background_has_a_least_value_and_inverse_powers() {
    let mut screen = opened("settings-background");
    chooses(&mut screen, "Add part", "inverse");
    let inverse = |s: &Screen| match setup(s).background_parts[0].spec() {
        Some(BackgroundSpec::Inverse { at, terms }) => (at, terms),
        other => panic!("{other:?}"),
    };
    assert_eq!(inverse(&screen), (15.0, 3));
    let at = "at first: background 1/inverse/at";
    enters(&mut screen, at, "12");
    enters(&mut screen, "terms first: background 1/inverse/terms", "2");
    assert_eq!(inverse(&screen), (12.0, 2));
    let least = "least value first: background least";
    enters(&mut screen, least, "0.5");
    assert_eq!(setup(&screen).background_least, Some(0.5));
    pictured(&mut screen, at, "settings-background");
    enters(&mut screen, least, "");
    assert_eq!(setup(&screen).background_least, None);
}

#[test]
fn the_magnetic_reflections_alone_are_extracted() {
    let mut screen = opened("settings-extraction");
    chooses(&mut screen, "radiation first: radiation", "neutrons");
    magnetic(&mut screen);
    let from = "intensities from first/g: intensities from";
    chooses(&mut screen, from, "the data, by Le Bail");
    let kind = "reflections first/g: reflections";
    chooses(&mut screen, kind, "magnetic ones, joined ones too");
    assert_eq!(phase(&screen).extraction.only, Some(Part::Magnetic));
    pictured(&mut screen, kind, "settings-extraction");
}

#[test]
fn the_size_of_a_moment_is_restrained() {
    let mut screen = opened("settings-moment");
    chooses(&mut screen, "radiation first: radiation", "neutrons");
    magnetic(&mut screen);
    enters(&mut screen, "add restraint", "g: moment Pb1 = 4 ± 0.1");
    let snapshot = screen.session().view().snapshot.clone();
    let held = &snapshot.experiment.restraints[0];
    let of = |phase: &str, atom: &str| phase == "g" && atom == "Pb1";
    assert!(matches!(&held.quantity, Quantity::Moment { phase, atom } if of(phase, atom)));
    assert_eq!((held.target, held.sigma), (4.0, 0.1));
    pictured(&mut screen, "add restraint", "settings-moment");
}

#[test]
fn the_menu_of_corrections_is_sorted_and_explained() {
    let mut screen = opened("settings-corrections");
    screen.reach("Add correction");
    screen.click("Add correction");
    for heading in ["Specimen and beam", "Preferred orientation"] {
        screen.until(heading, |s| s.sees(heading));
    }
    assert!(!screen.sees("march"));
    screen.node("March-Dollase").scroll_to_me();
    screen.harness.run_steps(20);
    screen.node("March-Dollase").hover();
    screen.until("explanation", |s| s.sees("platelets or needles"));
    screen.picture("corrections");
    screen.take("March-Dollase");
    screen.until("texture", |s| s.sees("Remove March-Dollase"));
    screen.reach("March-Dollase");
    screen.node("March-Dollase").hover();
    screen.until("name in a file", |s| s.sees("march in a project file"));
    pictured(&mut screen, "Remove March-Dollase", "correction-named");
}

#[test]
fn a_strain_is_given_as_harmonics() {
    let mut screen = opened("settings-strain");
    chooses(&mut screen, "Add correction", "Strain, spherical harmonics");
    let field = "highest order first: correction 1/harmonic_strain/order";
    enters(&mut screen, field, "2");
    let terms = setup(&screen).terms;
    let Some(TermSpec::HarmonicStrain { order, .. }) = terms[0].spec() else {
        panic!("{:?}", terms[0].spec());
    };
    assert_eq!(order, 2);
    let snapshot = screen.session().view().snapshot.clone();
    let names: Vec<_> = snapshot
        .params
        .keys()
        .filter(|n| n.contains("strain"))
        .collect();
    assert_eq!(
        names,
        [
            "first/g/strain_0_0",
            "first/g/strain_2_0",
            "first/g/strain_2_2+",
            "first/g/strain_mixing",
        ]
    );
    pictured(&mut screen, field, "settings-strain");
}

#[test]
fn a_pattern_is_weighted_as_by_shelx() {
    let mut screen = opened("settings-weights");
    chooses(&mut screen, "weighting first: weighting", "SHELX");
    let a = "a first: weights/shelx/a";
    enters(&mut screen, a, "0.05");
    let weights = setup(&screen).weighting;
    assert!(matches!(weights, Some(Weighting::Shelx { a, .. }) if a == 0.05));
    assert!(screen.sees("d first: weights/shelx/d"));
    assert!(!screen.sees("c first: weights/shelx/c") && !screen.sees("e first: weights/shelx/e"));
    pictured(&mut screen, a, "settings-weights");
}

#[test]
fn the_widths_of_a_pattern_are_written_as_a_resolution_file() {
    let folder = folder("settings-widths");
    for (name, project, res) in [("angles", project(600), 1), ("times", times(), 5)] {
        let path = folder.join(format!("{name}.json"));
        save(&project, &path);
        let mut screen = Screen::opened("settings-widths", &path, SIZE);
        let made = folder.join(format!("{name}.irf"));
        screen.pick(&made);
        screen.click("Export");
        screen.settle();
        screen.picture("settings-widths");
        screen.click("Widths of pattern…");
        screen.until("widths", |s| s.sees(&format!("{name}.irf")));
        let load = Command::LoadResolution {
            pattern: "pattern".into(),
            path: made,
            res,
            bank: 0,
            wavelengths: None,
        };
        project.execute(load).unwrap();
    }
}

#[test]
fn a_bank_has_symmetric_peaks_and_keeps_its_values_at_another_angle() {
    let path = folder("settings-times").join("start.json");
    let project = times();
    save(&project, &path);
    let mut screen = Screen::opened("settings-times", &path, SIZE);
    screen.click("1 Data");
    let bank = |s: &Screen| TimeOfFlight::of(&setup(s)).unwrap();
    let field = |what: &str| format!("{what} pattern: correction 1/time_of_flight/{what}");
    chooses(&mut screen, &field("pulse"), "symmetric");
    assert_eq!(bank(&screen).pulse, PulseShape::Symmetric);
    let snapshot = screen.session().view().snapshot.clone();
    assert!(!snapshot.params.contains_key("pattern/alpha1"));

    let zero = |s: &Screen| s.session().view().snapshot.params["pattern/zero"].value;
    screen.click("All parameters");
    changes(&mut screen, "zero", |s| {
        s.enter("filter", "pattern/zero");
        s.enter("pattern/zero value", "7");
    });
    assert_eq!(zero(&screen), 7.0);
    screen.click("1 Data");
    enters(
        &mut screen,
        "detector angle (deg) pattern: correction 1/time_of_flight/two_theta",
        "120",
    );
    assert_eq!((bank(&screen).two_theta, zero(&screen)), (120.0, 7.0));
    pictured(&mut screen, &field("pulse"), "settings-times");
}
