//! Times of flight loaded into a pattern of angles.

mod common;

use std::path::{Path, PathBuf};

use hrpd_engine::{
    BackgroundSpec, BeamAbsorption, Experiment, Formula, Line, Member, PulseShape, Radiation,
    Sampling, State, TermSpec, TextureAxis, TimeOfFlight,
};
use hrpd_project::calibration::offered;
use hrpd_project::groups::{Group, group};
use hrpd_project::instrument::{Choice, Given};
use hrpd_project::resolution::file_of_pattern;
use hrpd_project::{Author, Caller, Command, Method, Project, Snapshot, VERSION};

use common::{project, refine, setup, sqrt};

fn write(name: &str, step: f64) -> PathBuf {
    let path = Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("times-{name}"));
    let times = (0..900).map(|i| step * 1000.0 * 1.001f64.powi(i));
    let lines: String = times.map(|time| format!("{time:.3} 7\n")).collect();
    std::fs::write(&path, lines).unwrap();
    path
}

fn load(pattern: &str, path: &Path, bank: Option<TimeOfFlight>) -> Command {
    Command::LoadData {
        pattern: pattern.into(),
        path: path.to_owned(),
        layout: None,
        frame: None,
        min: None,
        max: None,
        time_of_flight: bank,
    }
}

fn bank(dif_c: f64) -> TimeOfFlight {
    TimeOfFlight::new(90.0, dif_c, PulseShape::BackToBack)
}

fn set(project: &Project, name: &str, value: f64) {
    let name = name.into();
    project.execute(Command::Set { name, value }).unwrap();
}

/// The model can be calculated with exactly the parameters it has.
fn calculates(now: &Snapshot) {
    let wanted = hrpd_engine::initial_parameters(&*now.experiment).unwrap();
    assert!(wanted.keys().eq(now.params.keys()), "{:?}", now.params);
    hrpd_engine::calculate_all(&*now.experiment, &now.params).unwrap();
}

#[test]
fn every_constant_of_a_bank_has_a_unit_that_follows_its_pulse() {
    let path = write("units.xy", 4.0);
    for (pulse, rise) in [
        (PulseShape::BackToBack, "1/us"),
        (PulseShape::IkedaCarpenter, "us"),
        (PulseShape::Crossover, "us"),
        (PulseShape::Symmetric, ""),
    ] {
        let project = project(50);
        let own = TimeOfFlight {
            absorption: Some(BeamAbsorption::Cylinder {
                mu_r: 0.1,
                per_angstrom: 0.2,
                smallest: None,
            }),
            ..TimeOfFlight::new(90.0, 4000.0, pulse)
        };
        project.execute(load("pattern", &path, Some(own))).unwrap();
        let own_widths = Command::SetOwnWidths {
            pattern: "pattern".into(),
            phase: "g".into(),
            own_widths: true,
        };
        project.execute(own_widths).unwrap();
        let now = project.snapshot();
        let unit = |name: &str| hrpd_project::units::unit(&now.experiment, name);
        for name in now.params.keys() {
            assert!(unit(name).is_some(), "{pulse:?} {name}");
        }
        for owner in ["pattern", "g"] {
            assert_eq!(unit(&format!("{owner}/muR_per_A")), Some("1/angstrom"));
            let name = match pulse {
                PulseShape::Symmetric => continue,
                PulseShape::Crossover => format!("{owner}/alpha0_e"),
                _ => format!("{owner}/alpha0"),
            };
            assert_eq!(unit(&name), Some(rise), "{pulse:?}");
        }
    }
}

#[test]
fn a_pattern_of_angles_becomes_one_of_times_in_one_step() {
    let project = project(50);
    let pattern = || "pattern".to_owned();
    let march = TermSpec::March {
        phase: 0,
        direction: [0, 0, 1],
        axis: TextureAxis::ScatteringVector,
        r: 0.9,
    };
    let offset = TermSpec::Offset { radius_mm: 200.0 };
    for command in [
        Command::SetTerms {
            pattern: pattern(),
            terms: vec![offset, march.clone()],
        },
        Command::SetAxial {
            pattern: pattern(),
            axial: Some([0.01, 0.01]),
        },
        Command::SetRadius {
            pattern: pattern(),
            radius_mm: Some(200.0),
        },
        Command::SetLines {
            pattern: pattern(),
            lines: vec![Line::sharp(1.5), Line::sharp(1.6)],
        },
        Command::SetSampling {
            pattern: pattern(),
            sampling: Sampling::Bins { width: 0.02 },
        },
        Command::SetOwnWidths {
            pattern: pattern(),
            phase: "g".into(),
            own_widths: true,
        },
        Command::SetExcluded {
            pattern: pattern(),
            regions: vec![[20.0, 21.0]],
        },
    ] {
        project.execute(command).unwrap();
    }
    for (name, value) in [("g/a", 6.01), ("g/S1/x", 0.41), ("pattern/zero", 0.02)] {
        set(&project, name, value);
    }
    let before = project.snapshot();
    let march_name = (before.params.keys())
        .find(|name| name.starts_with("g/") && before.params[*name].value == 0.9)
        .unwrap()
        .clone();
    set(&project, &march_name, 0.8);
    let before = project.snapshot();

    let path = write("one", 10.0);
    project
        .execute(load("pattern", &path, Some(bank(5000.0))))
        .unwrap();
    let now = project.snapshot();
    calculates(&now);
    let setup = &now.experiment.patterns[0].setup;
    assert_eq!(setup.radiation, Radiation::Neutron);
    assert_eq!(TimeOfFlight::of(setup), Some(bank(5000.0)));
    assert_eq!(setup.terms.len(), 2);
    assert_eq!(setup.data.two_theta.len(), 900);
    assert!(now.excluded("pattern").is_empty());
    for (name, value) in [("g/a", 6.01), ("g/S1/x", 0.41), (&*march_name, 0.8)] {
        assert_eq!(now.params[name].value, value, "{name}");
    }
    assert_eq!(now.params["pattern/difC"].value, 5000.0);
    assert_eq!(now.params["pattern/zero"].value, 0.0);
    let scale = &now.params["g/scale"].state;
    assert!(matches!(scale, State::Free { .. }), "{scale:?}");
    project.execute(sqrt()).unwrap();
    project
        .execute(Command::SetState {
            name: "pattern/background/0".into(),
            state: State::Free {
                min: None,
                max: None,
            },
        })
        .unwrap();
    set(&project, "g/scale", 0.0);
    refine(&project, Method::Rietveld);
    let fitted = project.snapshot().params["pattern/background/0"].value;
    assert!((fitted - 7.0).abs() < 1e-3, "{fitted}");

    // Another bank takes the place of the first.
    set(&project, "pattern/difC", 5003.0);
    project
        .execute(load("pattern", &path, Some(bank(4000.0))))
        .unwrap();
    let other = project.snapshot();
    calculates(&other);
    assert_eq!(other.params["pattern/difC"].value, 4000.0);
    assert_eq!(other.experiment.patterns[0].setup.terms.len(), 2);
    // Without one it stays, with its values, and so do the widths of a phase.
    set(&project, "pattern/difC", 4003.0);
    assert!(!other.params.contains_key("g/sigma1"));
    let own_widths = Command::SetOwnWidths {
        pattern: pattern(),
        phase: "g".into(),
        own_widths: true,
    };
    project.execute(own_widths).unwrap();
    set(&project, "g/sigma1", 30.0);
    set(&project, "g/alpha1", 0.2);
    project.execute(load("pattern", &path, None)).unwrap();
    let again = project.snapshot();
    calculates(&again);
    assert!(!again.params.contains_key("g/U") && !again.params.contains_key("g/difC"));
    for (name, value, unit) in [
        ("g/sigma1", 30.0, Some("us^2/angstrom^2")),
        ("g/alpha1", 0.2, Some("angstrom/us")),
    ] {
        assert_eq!(again.params[name].value, value);
        assert_eq!(hrpd_project::units::unit(&again.experiment, name), unit);
    }
    for name in again.params.keys() {
        let last = name.rsplit('/').next().unwrap();
        let of_line = ["sigma", "gamma", "alpha", "beta"].iter();
        let of_line = of_line
            .clone()
            .any(|start| last.starts_with(start) && last != *start);
        if of_line {
            assert_eq!(group(&again.experiment, name), Group::Widths, "{name}");
        }
    }
    assert_eq!(again.params["pattern/difC"].value, 4003.0);

    let file = Path::new(env!("CARGO_TARGET_TMPDIR")).join("times-one.json");
    let _ = std::fs::remove_file(&file);
    project
        .execute(Command::Save { path: file.clone() })
        .unwrap();
    let opened = Project::open(&file).unwrap().snapshot();
    assert_eq!(opened.params, again.params);
    let revision = before.revision;
    project.execute(Command::Restore { revision }).unwrap();
    assert_eq!(project.snapshot().params, before.params);
}

#[test]
fn a_pattern_of_several_becomes_one_of_times_and_leaves_the_others() {
    let member = |name: &str| Member {
        name: name.into(),
        setup: setup(20),
        weight: 1.0,
    };
    let experiment = Experiment {
        patterns: vec![member("first"), member("second")],
        restraints: Vec::new(),
        bodies: Vec::new(),
    };
    let project = Project::new(experiment).unwrap();
    for (name, value) in [("g/a", 6.01), ("first/zero", 0.02), ("first/g/scale", 3.0)] {
        set(&project, name, value);
    }
    let path = write("two", 10.0);
    project
        .execute(load("second", &path, Some(bank(5000.0))))
        .unwrap();
    let now = project.snapshot();
    calculates(&now);
    for (name, value) in [
        ("g/a", 6.01),
        ("first/zero", 0.02),
        ("first/g/scale", 3.0),
        ("second/difC", 5000.0),
    ] {
        assert_eq!(now.params[name].value, value, "{name}");
    }
    assert!(TimeOfFlight::of(&now.experiment.patterns[0].setup).is_none());
    let own_widths = |pattern: &str| Command::SetOwnWidths {
        pattern: pattern.into(),
        phase: "g".into(),
        own_widths: true,
    };
    project.execute(own_widths("first")).unwrap();
    project.execute(own_widths("second")).unwrap();
    let both = project.snapshot();
    calculates(&both);
    for name in ["first/g/U", "second/g/sigma1", "second/g/beta0"] {
        assert_eq!(both.params[name].value, 0.0);
    }
}

#[test]
fn times_and_their_bank_come_together() {
    let project = project(50);
    let before = project.snapshot();
    let path = write("refused", 10.0);
    let error = project.execute(load("pattern", &path, None)).unwrap_err();
    assert!(error.to_string().contains("not angles"), "{error}");
    let alone = Command::SetTerms {
        pattern: "pattern".into(),
        terms: vec![TermSpec::TimeOfFlight(bank(5000.0))],
    };
    let error = project.execute(alone).unwrap_err();
    assert!(error.to_string().contains("are angles"), "{error}");
    let wrong = load("pattern", &path, Some(bank(-1.0)));
    let error = project.execute(wrong).unwrap_err();
    assert!(error.to_string().contains("difC"), "{error}");
    assert!(std::sync::Arc::ptr_eq(&before, &project.snapshot()));
}

#[test]
fn another_pulse_goes_with_single_reflections_in_times() {
    let project = project(50);
    let path = write("pulse", 10.0);
    project
        .execute(load("pattern", &path, Some(bank(5000.0))))
        .unwrap();
    let terms = |pulse| {
        let single = TermSpec::Single {
            phase: 0,
            reflections: vec![[1, 1, 1]],
            of_axis: true,
            pulse: true,
        };
        let bank = TermSpec::TimeOfFlight(TimeOfFlight::new(90.0, 5000.0, pulse));
        Command::SetTerms {
            pattern: "pattern".into(),
            terms: vec![bank, single],
        }
    };
    for pulse in [PulseShape::BackToBack, PulseShape::IkedaCarpenter] {
        project.execute(terms(pulse)).unwrap();
        calculates(&project.snapshot());
    }
    let refused = project.execute(terms(PulseShape::Symmetric)).unwrap_err();
    assert!(refused.to_string().contains("whose pulse has them"));
}

#[test]
fn an_older_file_keeps_a_width_under_its_new_name() {
    let project = project(50);
    let path = write("renamed", 10.0);
    project
        .execute(load("pattern", &path, Some(bank(5000.0))))
        .unwrap();
    set(&project, "pattern/sigma_over_d2", 0.3);
    let tie = Formula::parse("{pattern/sigma_over_d2} * 2").unwrap();
    let tie = Command::SetState {
        name: "pattern/sigma0".into(),
        state: State::Tied(tie),
    };
    project.execute(tie).unwrap();
    let file = path.with_extension("json");
    let save = Command::Save { path: file.clone() };
    project.execute(save).unwrap();
    let text = std::fs::read_to_string(&file).unwrap();
    let version = |number| format!("\"format_version\":{number},");
    let old = text
        .replacen(&version(VERSION), &version(30), 1)
        .replace("sigma_over_d2", "sigmaQ");
    assert_ne!(old, text);
    std::fs::write(&file, old).unwrap();
    let opened = Project::open(&file).unwrap().snapshot();
    assert_eq!(opened.params, project.snapshot().params);
}

#[test]
fn a_bank_takes_a_resolution_file_over_times() {
    let project = project(50);
    let path = write("filed", 10.0);
    let written = |name: &str, text: &str| {
        let path = path.with_file_name(name);
        std::fs::write(&path, text).unwrap();
        path
    };
    let flight = "Made up\nTWOTH 90\nSIGMA 0 4000 0\nGAMMA 0 0 0\nALFBE 0 0.05 1 0\n";
    let flight = written("times-flight.irf", flight);
    let angles = written("times-angles.irf", "Law\n0.02 0 0.01 0.01 0.02 0\n");
    let resolution = |path: &Path, res: i32| Command::LoadResolution {
        pattern: "pattern".into(),
        path: path.to_owned(),
        res,
        bank: 0,
        wavelengths: None,
    };
    let is_filed = || {
        let now = project.snapshot();
        let terms = now.experiment.patterns[0].setup.terms.iter();
        let mut specs = terms.filter_map(|term| term.spec());
        specs.any(|spec| matches!(spec, TermSpec::ResolutionFile { .. }))
    };
    assert!(project.execute(resolution(&flight, 5)).is_err());
    let times = load("pattern", &path, Some(bank(5000.0)));
    // One in degrees does not stay with times.
    project.execute(resolution(&angles, 1)).unwrap();
    project.execute(times).unwrap();
    assert!(!is_filed());
    assert!(project.execute(resolution(&angles, 1)).is_err());

    let highest = |project: &Project| {
        let now = project.snapshot();
        let all = hrpd_engine::calculate_all(&*now.experiment, &now.params).unwrap();
        all[0].calculated.iter().copied().fold(0.0, f64::max)
    };
    let sharp = highest(&project);
    project.execute(resolution(&flight, 5)).unwrap();
    calculates(&project.snapshot());
    let broad = highest(&project);
    assert!(broad < 0.9 * sharp, "{broad} {sharp}");

    let file = path.with_extension("json");
    let save = Command::Save { path: file.clone() };
    project.execute(save).unwrap();
    assert_eq!(highest(&Project::open(&file).unwrap()), broad);
}

#[test]
fn a_bank_written_to_a_resolution_file_gives_the_same_peaks() {
    let project = project(50);
    let path = write("written", 10.0);
    let times = load("pattern", &path, Some(bank(5000.0)));
    project.execute(times).unwrap();
    let values = [
        ("zero", 3.0),
        ("difA", -0.5),
        ("sigma1", 4000.0),
        ("gamma1", 20.0),
        ("alpha1", 0.3),
        ("beta0", 0.05),
        ("beta1", 0.02),
    ];
    let names = |project: &Project| {
        let now = project.snapshot();
        Vec::from_iter(now.params.keys().cloned())
    };
    for (name, value) in values {
        let name = format!("pattern/{name}");
        assert!(
            names(&project).contains(&name),
            "{name}: {:?}",
            names(&project)
        );
        set(&project, &name, value);
    }
    let calculated = || {
        let now = project.snapshot();
        let all = hrpd_engine::calculate_all(&*now.experiment, &now.params).unwrap();
        all[0].calculated.clone()
    };
    let before = calculated();
    let file = path.with_file_name("times-written.irf");
    std::fs::write(
        &file,
        file_of_pattern(&project.snapshot(), "pattern").unwrap(),
    )
    .unwrap();
    for (name, _) in values {
        set(&project, &format!("pattern/{name}"), 0.0);
    }
    let loaded = Command::LoadResolution {
        pattern: "pattern".into(),
        path: file,
        res: 5,
        bank: 0,
        wavelengths: None,
    };
    project.execute(loaded).unwrap();
    let take = Command::TakeCalibration {
        pattern: "pattern".into(),
        refined: false,
    };
    project.execute(take).unwrap();
    let highest = before.iter().copied().fold(0.0, f64::max);
    for (own, other) in calculated().iter().zip(&before) {
        assert!((own - other).abs() < 2e-3 * highest, "{own} for {other}");
    }

    let other = TimeOfFlight::new(90.0, 5000.0, PulseShape::IkedaCarpenter);
    let times = load("pattern", &path, Some(other));
    let single = common::project(50);
    single.execute(times).unwrap();
    assert!(file_of_pattern(&single.snapshot(), "pattern").is_err());
}

#[test]
fn the_calibration_of_a_resolution_file_is_offered_and_taken_when_asked() {
    let project = project(50);
    let path = write("calibrated", 10.0);
    let times = load("pattern", &path, Some(bank(5000.0)));
    project.execute(times).unwrap();
    let take = |refined| {
        project.execute(Command::TakeCalibration {
            pattern: "pattern".into(),
            refined,
        })
    };
    assert!(take(true).is_err());
    let flight = "Made up\nZD2TOF 1.5 5001 -0.25\nTWOTH 91\nSIGMA 0 4 0\nGAMMA 0 0 0\n\
                  ALFBE 0 0.05 1 0\n";
    let file = path.with_file_name("times-calibrated.irf");
    std::fs::write(&file, flight).unwrap();
    let loaded = Command::LoadResolution {
        pattern: "pattern".into(),
        path: file,
        res: 5,
        bank: 0,
        wavelengths: None,
    };
    project.execute(loaded).unwrap();
    set(&project, "pattern/difB", 2.0);
    let own = |name: &str| project.snapshot().params[&format!("pattern/{name}")].value;
    let all = || ["zero", "difC", "difA"].map(own);
    assert_eq!(all(), [0.0, 5000.0, 0.0]);
    let offer = offered(&project.snapshot(), "pattern").unwrap();
    assert_eq!(offer.two_theta, Some([91.0, 90.0]));
    assert_eq!(offer.values.len(), 3);

    let state = |state| Command::SetState {
        name: "pattern/difC".into(),
        state,
    };
    let free = State::Free {
        min: None,
        max: None,
    };
    project.execute(state(free.clone())).unwrap();
    let error = take(false).unwrap_err().to_string();
    assert!(error.contains("pattern/difC"), "{error}");
    assert_eq!(all(), [0.0, 5000.0, 0.0]);

    take(true).unwrap();
    let now = project.snapshot();
    assert_eq!(all(), [1.5, 5001.0, -0.25]);
    assert_eq!(own("difB"), 2.0);
    assert_eq!(now.params["pattern/difC"].state, free);
    let bank = TimeOfFlight::of(&now.experiment.patterns[0].setup).unwrap();
    assert_eq!((bank.two_theta, bank.dif_c), (91.0, 5001.0));
    assert_eq!(now.notes().len(), 4, "{:?}", now.notes());
    assert_eq!(offered(&now, "pattern"), None);
}

#[test]
fn a_bank_at_another_angle_keeps_its_values_and_its_file() {
    let project = project(50);
    let path = write("turned", 10.0);
    project
        .execute(load("pattern", &path, Some(bank(5000.0))))
        .unwrap();
    let file = path.with_file_name("times-turned.irf");
    std::fs::write(
        &file,
        "Made up\nSIGMA 0 4 0\nGAMMA 0 0 0\nALFBE 0 0.05 1 0\n",
    )
    .unwrap();
    project
        .execute(Command::LoadResolution {
            pattern: "pattern".into(),
            path: file,
            res: 5,
            bank: 0,
            wavelengths: None,
        })
        .unwrap();
    set(&project, "pattern/zero", 7.0);
    let background = |part| Command::SetBackground {
        pattern: "pattern".into(),
        terms: 1,
        parts: vec![part],
        filter: None,
        least: None,
    };
    let distances = vec![1.6];
    let over_angles = BackgroundSpec::Debye {
        wavelength: 1.5,
        distances: distances.clone(),
    };
    let error = project.execute(background(over_angles)).unwrap_err();
    let error = error.to_string();
    assert!(
        error.contains("a Debye background over angles in a pattern over times of flight"),
        "{error}"
    );
    let over_times = |dif_c| BackgroundSpec::DebyeOverTime {
        dif_c,
        distances: distances.clone(),
    };
    project.execute(background(over_times(5000.0))).unwrap();
    set(&project, "pattern/background/debye1", 3.0);
    let terms = &project.snapshot().experiment.patterns[0].setup.terms;
    let mut terms: Vec<_> = terms.iter().map(|term| term.spec().unwrap()).collect();
    for term in &mut terms {
        if let TermSpec::TimeOfFlight(bank) = term {
            (bank.two_theta, bank.dif_c) = (120.0, 5100.0);
        }
    }
    project
        .execute(Command::SetTerms {
            pattern: "pattern".into(),
            terms,
        })
        .unwrap();
    let now = project.snapshot();
    assert_eq!(now.params["pattern/zero"].value, 7.0);
    let dif_c = now.params["pattern/difC"].value;
    let parts = &now.experiment.patterns[0].setup.background_parts;
    assert_eq!(parts[0].spec(), Some(over_times(dif_c)));
    assert_eq!(now.params["pattern/background/debye1"].value, 3.0);
}

#[test]
fn a_bank_with_another_pulse_keeps_its_calibration() {
    let project = project(50);
    let path = write("pulse", 10.0);
    project
        .execute(load("pattern", &path, Some(bank(5000.0))))
        .unwrap();
    for (name, value) in [("difA", -3.0), ("sigma1", 40.0), ("alpha1", 0.5)] {
        set(&project, &format!("pattern/{name}"), value);
    }
    let pulses = |pulse| {
        let mut changed = bank(5000.0);
        changed.pulse = pulse;
        let terms = vec![TermSpec::TimeOfFlight(changed)];
        let pattern = "pattern".into();
        project
            .execute(Command::SetTerms { pattern, terms })
            .unwrap();
        project.snapshot().params.clone()
    };
    for pulse in [PulseShape::Symmetric, PulseShape::IkedaCarpenter] {
        let params = pulses(pulse);
        assert_eq!(params["pattern/difA"].value, -3.0);
        assert_eq!(params["pattern/sigma1"].value, 40.0);
        // One name, another meaning.
        assert!(params.get("pattern/alpha1").is_none_or(|p| p.value != 0.5));
    }
}

#[test]
fn a_bank_of_an_instrument_file_of_gsas_goes_onto_a_pattern_of_times() {
    let folder = Path::new(env!("CARGO_TARGET_TMPDIR"));
    let file = folder.join("times-old.PRM");
    let bank_of = |kind: i32| {
        let text = format!(
            "INS   BANK      1\nINS   HTYPE   PNTR\n\
             INS  1 ICONS   5100.00     -2.00      4.00\n\
             INS  1BNKPAR    1.0000    -80.00\n\
             INS  1I ITYP    4    0.5000   40.0000     12345\n\
             INS  1ICOFF1   0.100000E+02   0.200000E+03   0.300000E+02   0.100000E+01\n\
             INS  1PRCF1{kind:>6}    7   0.00500\n\
             INS  1PRCF11   0.150000E+01   0.200000E+01   0.250000E+02   0.400000E+02\n\
             INS  1PRCF12   0.500000E+01   0.600000E+01   0.700000E+01\n"
        );
        std::fs::write(&file, text).unwrap();
        Given::read(&file, Choice::default()).unwrap()
    };
    let project = project(50);
    let given = bank_of(3);
    let refused = given.commands(&project.snapshot(), "pattern").unwrap_err();
    assert!(refused.contains("as those of a bank first"), "{refused}");
    let data = write("old.xy", 4.0);
    project
        .execute(load("pattern", &data, Some(bank(5000.0))))
        .unwrap();
    set(&project, "pattern/betaQ", 0.5);
    let ai = Caller {
        author: Author::Ai,
        base: None,
    };
    for (kind, of_pulse) in [
        (
            3,
            [
                ("alpha1", 1.5),
                ("beta0", 2.0),
                ("beta1", 25.0),
                ("betaQ", 0.0),
                ("sigma0", 40.0),
            ],
        ),
        (
            2,
            [
                ("alpha0", 1.5),
                ("alpha1", 2.0),
                ("beta0", 25.0),
                ("kappa", 40.0),
                ("sigma0", 5.0),
            ],
        ),
        (
            3,
            [
                ("alpha1", 1.5),
                ("beta0", 2.0),
                ("beta1", 25.0),
                ("betaQ", 0.0),
                ("sigma0", 40.0),
            ],
        ),
    ] {
        let given = bank_of(kind);
        let commands = given.commands(&project.snapshot(), "pattern").unwrap();
        project.change(ai, commands).unwrap();
        let now = project.snapshot();
        let own = [
            ("difC", 5100.0),
            ("difA", -2.0),
            ("zero", 4.0),
            ("difB", 0.0),
        ];
        for (name, value) in own.into_iter().chain(of_pulse) {
            assert_eq!(
                now.params[&format!("pattern/{name}")].value,
                value,
                "{name}"
            );
        }
        let bank = TimeOfFlight::of(&now.experiment.patterns[0].setup).unwrap();
        assert_eq!(bank.two_theta, 80.0);
        assert!(bank.spectrum.is_some());
        calculates(&now);
    }
    let angles = "INS   BANK      1\nINS   HTYPE   PNCR\nINS  1 ICONS  1.900000\n";
    std::fs::write(&file, angles).unwrap();
    let given = Given::read(&file, Choice::default()).unwrap();
    assert!(given.commands(&project.snapshot(), "pattern").is_err());
}
