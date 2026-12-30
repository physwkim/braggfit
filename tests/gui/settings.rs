//! What a model can be given besides its parameters, set as a person does it.

use braggfit::engine::{
    BackgroundSpec, ExtraSize, HklRule, HklShift, ListedSize, Part, Phase, PulseShape, Quantity,
    Setup, TermSpec, TimeOfFlight, Weighting,
};
use braggfit::project::Command;
use serde_json::json;

use crate::common::{folder, project, save, times, two_patterns};
use crate::reach::{body, changes, chooses, enters, magnetic};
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
    for (list, chosen) in [
        ("kind of the restraint", "real part of a wave of a moment"),
        ("atom of the restraint", "Pb1"),
    ] {
        screen.reach(list);
        screen.click(list);
        screen.take(chosen);
    }
    for (field, text) in [("wave", "1"), ("value (μB)", "3"), ("σ (μB)", "0.1")] {
        let field = format!("{field} of the restraint");
        screen.reach(&field);
        screen.typed(&field, text);
    }
    let before = screen.session().view().snapshot.revision;
    screen.reach("Add restraint");
    screen.click("Add restraint");
    screen.until("the restraint", |s| {
        s.session().view().snapshot.revision > before
    });
    let snapshot = screen.session().view().snapshot.clone();
    let part = &snapshot.experiment.restraints[1].quantity;
    assert!(
        matches!(part, Quantity::RealPart { phase, atom, wave: 1 } if of(phase, atom)),
        "{part:?}"
    );
    pictured(&mut screen, "add restraint", "settings-moment");
}

#[test]
fn a_restraint_is_picked_and_its_numbers_are_changed() {
    let mut screen = opened("settings-restraint");
    screen.reach("kind of the restraint");
    let atoms = "to atom, symmetry of the restraint";
    screen.typed(atoms, "1-x,y,z");
    screen.typed("value (Å) of the restraint", "2.5");
    changes(&mut screen, "restraint", |s| s.click("Add restraint"));
    let held = |screen: &Screen| {
        screen
            .session()
            .view()
            .snapshot
            .experiment
            .restraints
            .clone()
    };
    assert!(matches!(&held(&screen)[0].quantity, Quantity::Distance { phase, .. } if phase == "g"));
    assert_eq!(
        (held(&screen)[0].target, held(&screen)[0].sigma),
        (2.5, 0.02)
    );
    enters(&mut screen, "value of restraint 1", "2.6");
    enters(&mut screen, "σ of restraint 1", "0.01");
    assert_eq!(
        (held(&screen)[0].target, held(&screen)[0].sigma),
        (2.6, 0.01)
    );
    screen.reach("kind of the restraint");
    screen.click("kind of the restraint");
    screen.take("torsion angle");
    screen.settle();
    pictured(&mut screen, "add restraint", "settings-restraint");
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

#[test]
fn rules_of_a_size_come_and_go_one_by_one() {
    let mut screen = opened("settings-size");
    chooses(
        &mut screen,
        "Add correction",
        "Size of the crystallites, quadratic",
    );
    let extra = |screen: &Screen| match setup(screen).terms[0].spec() {
        Some(TermSpec::Size { extra, .. }) => extra,
        other => panic!("{other:?}"),
    };
    let listed = |signs| {
        let rule = HklRule::new([0, 1, 0], 3, 2).unwrap();
        ExtraSize::Listed(ListedSize::new(rule, signs).unwrap())
    };
    for _ in 0..extra(&screen).len() {
        let remove = "Remove part 1 first: correction 1";
        changes(&mut screen, remove, |s| {
            s.reach(remove);
            s.click(remove);
        });
    }
    assert_eq!(extra(&screen), []);
    let add = "Add part first: correction 1";
    chooses(&mut screen, add, "rule of hkl as FullProf lists it");
    chooses(&mut screen, add, "needles");
    chooses(&mut screen, add, "all satellites");
    let place = "first: correction 1/size/extra/0/listed";
    enters(
        &mut screen,
        &format!("n1 n2 n3 {place}/coefficients"),
        "0 1 0",
    );
    enters(&mut screen, &format!("n4 {place}/modulus"), "3");
    enters(&mut screen, &format!("n5 {place}/remainder"), "2");
    let needles = ExtraSize::Needle([0, 0, 1]);
    assert_eq!(
        extra(&screen),
        [listed(None), needles, ExtraSize::Satellites]
    );
    let signs = format!("signs {place}/signs");
    enters(&mut screen, &signs, "1 0 -1");
    assert_eq!(
        extra(&screen),
        [listed(Some([1, 0, -1])), needles, ExtraSize::Satellites]
    );
    enters(&mut screen, &signs, "");
    assert_eq!(
        extra(&screen),
        [listed(None), needles, ExtraSize::Satellites]
    );
    let params = &screen.session().view().snapshot.params;
    assert!(
        params.contains_key("first/g/size_rule1"),
        "{:?}",
        params.keys()
    );
    pictured(&mut screen, add, "settings-size");
}

#[test]
fn a_shift_by_a_listed_form_is_added() {
    let mut screen = opened("settings-shift");
    chooses(&mut screen, "Add correction", "Shifts by direction or rule");
    let shifts = |screen: &Screen| match setup(screen).terms[0].spec() {
        Some(TermSpec::HklShifts { shifts, .. }) => shifts,
        other => panic!("{other:?}"),
    };
    let count = shifts(&screen).len();
    let add = "Add shift first: correction 1";
    chooses(&mut screen, add, "squares of hkl as FullProf lists it");
    let field = format!("six factors first: correction 1/hkl_shifts/shifts/{count}/listed_form");
    enters(&mut screen, &field, "0 0 1 0 0 2");
    assert_eq!(shifts(&screen).len(), count + 1);
    assert_eq!(
        shifts(&screen)[count],
        HklShift::ListedForm([0, 0, 1, 0, 0, 2])
    );
}

#[test]
fn an_asymmetry_leaves_the_numbers_of_a_shape() {
    let mut screen = opened("settings-asymmetry");
    let shape = "shape first: shape";
    for (name, field, text) in [
        ("triple pseudo voigt", "offset first: shape/offset", "0.004"),
        ("numerical", "angles first: shape/angles", "20 100"),
    ] {
        chooses(&mut screen, shape, name);
        enters(&mut screen, field, text);
        let before = json!(setup(&screen).shape);
        chooses(&mut screen, shape, &format!("{name}, asymmetric"));
        enters(
            &mut screen,
            "asymmetry below first: shape/asymmetry_below",
            "50",
        );
        let mut after = json!(setup(&screen).shape);
        assert_eq!(after["asymmetry_below"], 50.0);
        assert!(after["asymmetry"].is_array());
        pictured(&mut screen, shape, &format!("asymmetry-{}", &name[..3]));
        for field in ["asymmetry", "asymmetry_below"] {
            after.as_object_mut().unwrap().remove(field);
        }
        assert_eq!(after, before);
    }
}

#[test]
fn a_plate_with_a_rough_surface_has_a_mu_r() {
    let mut screen = opened("settings-rough");
    chooses(&mut screen, "Add correction", "Rough surface, Suortti");
    changes(&mut screen, "μR", |s| {
        s.reach("Add μR");
        s.click("Add μR");
    });
    enters(&mut screen, "μR first: correction 2/capillary/mu_r", "0.4");
    let specs: Vec<_> = setup(&screen)
        .terms
        .iter()
        .filter_map(|t| t.spec())
        .collect();
    assert!(matches!(
        specs[..],
        [
            TermSpec::Roughness { .. },
            TermSpec::Capillary { mu_r: 0.4 }
        ]
    ));
    assert!(!screen.sees("Add μR"));
    assert!(screen.sees("μR of the plate"));
    assert!(!screen.sees("Absorption in a capillary"));
    pictured(
        &mut screen,
        "μR first: correction 2/capillary/mu_r",
        "settings-rough",
    );
}

#[test]
fn atoms_of_a_moving_body_get_a_u_of_their_own() {
    let mut screen = opened("settings-body");
    let whole = "moves as a whole (T, L and S)";
    screen.reach(whole);
    screen.click(whole);
    body(&mut screen);
    let field = "own U (Å²) body g/so";
    let u = |s: &Screen| {
        let snapshot = s.session().view().snapshot.clone();
        let own = snapshot.experiment.bodies[0].tls.clone().unwrap().uiso;
        let now = |label: &String| snapshot.params[&format!("g/so/{label}/uiso")].value;
        own.iter()
            .map(|(label, u)| (label.clone(), *u, now(label)))
            .collect::<Vec<_>>()
    };
    enters(&mut screen, field, "O1: 0.005");
    assert_eq!(u(&screen), [("O1".to_owned(), 0.005, 0.005)]);
    enters(&mut screen, field, "O1: 0.007");
    assert_eq!(u(&screen), [("O1".to_owned(), 0.007, 0.007)]);
    // One that the body has not is refused.
    let before = screen.session().view().snapshot.revision;
    screen.enter(field, "Pb1: 0.01");
    screen.until("refusal", |s| s.sees("is not in it"));
    assert_eq!(screen.session().view().snapshot.revision, before);
    pictured(&mut screen, field, "settings-body");
    enters(&mut screen, field, "");
    assert_eq!(u(&screen), []);
}
