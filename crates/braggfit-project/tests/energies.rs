//! X-ray energies loaded into a pattern of angles.

mod common;
#[path = "../../braggfit-io/tests/support/scratch.rs"]
mod scratch;

use std::path::{Path, PathBuf};

use braggfit_engine::{
    DirectedPart, EnergyDispersive, PeakShape, PulseShape, Radiation, Sampling, State, StrainLaw,
    Symmetric, TermSpec, TimeOfFlight,
};
use braggfit_project::{Command, Method, Project};

use common::{project, refine, sqrt};

fn write(name: &str, first: f64) -> PathBuf {
    let path = scratch::folder().join(format!("energies-{name}"));
    let lines: String = (0..500)
        .map(|i| format!("{:.2} 7\n", first + 0.02 * f64::from(i)))
        .collect();
    std::fs::write(&path, lines).unwrap();
    path
}

fn energies(path: &Path, detector: &EnergyDispersive) -> Command {
    Command::LoadEnergies {
        pattern: "pattern".into(),
        path: path.to_owned(),
        layout: None,
        min: Some(14.0),
        max: None,
        detector: detector.clone(),
    }
}

fn data(path: &Path, bank: Option<TimeOfFlight>) -> Command {
    Command::LoadData {
        pattern: "pattern".into(),
        path: path.to_owned(),
        layout: None,
        frame: None,
        min: None,
        max: None,
        time_of_flight: bank,
    }
}

fn detector_of(project: &Project) -> Option<EnergyDispersive> {
    EnergyDispersive::of(&project.snapshot().experiment.patterns[0].setup)
}

fn calculates(project: &Project) {
    let now = project.snapshot();
    let wanted = braggfit_engine::initial_parameters(&*now.experiment).unwrap();
    assert!(wanted.keys().eq(now.params.keys()), "{:?}", now.params);
    braggfit_engine::calculate_all(&*now.experiment, &now.params).unwrap();
}

#[test]
fn a_pattern_becomes_one_of_energies_and_back_one_of_times() {
    let project = project(50);
    let strain = TermSpec::Strain {
        phase: 0,
        strain: 1.0e-3,
        mixing: 0.4,
    };
    let set = |name: &str, value| {
        let name = name.into();
        project.execute(Command::Set { name, value }).unwrap();
    };
    project
        .execute(Command::SetTerms {
            pattern: "pattern".into(),
            terms: vec![TermSpec::Offset { radius_mm: 200.0 }, strain.clone()],
        })
        .unwrap();
    set("g/a", 6.01);
    let (first, second) = (write("one", 12.0), write("two", 15.0));
    let detector = EnergyDispersive::new(14.0);
    project.execute(energies(&first, &detector)).unwrap();
    calculates(&project);
    let now = project.snapshot();
    let setup = &now.experiment.patterns[0].setup;
    assert_eq!(setup.data.two_theta[0], 14.0);
    assert!(matches!(setup.radiation, Radiation::XRay { .. }));
    let specs: Vec<_> = setup.terms.iter().filter_map(|term| term.spec()).collect();
    assert_eq!(
        specs,
        [TermSpec::EnergyDispersive(detector.clone()), strain]
    );
    assert_eq!(now.params["g/a"].value, 6.01);
    assert_eq!(now.params["pattern/gain"].value, 1.0);

    set("pattern/gain", 1.001);
    let sampling = Sampling::Bins { width: 0.02 };
    project
        .execute(Command::SetSampling {
            pattern: "pattern".into(),
            sampling,
        })
        .unwrap();
    project.execute(data(&second, None)).unwrap();
    calculates(&project);
    let now = project.snapshot();
    assert_eq!(now.params["pattern/gain"].value, 1.001);
    assert_eq!(now.experiment.patterns[0].setup.sampling, sampling);
    assert_eq!(now.experiment.patterns[0].setup.data.two_theta[0], 15.0);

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
    set("g/scale", 0.0);
    refine(&project, Method::Rietveld);
    let fitted = project.snapshot().params["pattern/background/0"].value;
    assert!((fitted - 7.0).abs() < 1.0e-3, "{fitted}");

    let times = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/times.xy");
    let bank = TimeOfFlight::new(90.0, 5000.0, PulseShape::BackToBack);
    project.execute(data(&times, Some(bank))).unwrap();
    calculates(&project);
    assert_eq!(detector_of(&project), None);
    project.execute(energies(&first, &detector)).unwrap();
    calculates(&project);
    let now = project.snapshot();
    let setup = &now.experiment.patterns[0].setup;
    assert_eq!(TimeOfFlight::of(setup), None);
    assert!(matches!(setup.radiation, Radiation::XRay { .. }));
}

#[test]
fn a_peak_shape_and_own_widths_stay_with_data_of_the_same_axis() {
    let project = project(50);
    let shape = |phase: Option<&str>| Command::SetShape {
        pattern: "pattern".into(),
        phase: phase.map(str::to_owned),
        shape: Some(PeakShape::Symmetric(
            Symmetric::PseudoVoigt { eta: [0.5, 0.0] },
            None,
        )),
    };
    let shaped = || {
        calculates(&project);
        let now = project.snapshot();
        let setup = &now.experiment.patterns[0].setup;
        assert_eq!(setup.phases[0].own_widths, setup.shape.is_some());
        [setup.shape.is_some(), setup.phases[0].shape.is_some()]
    };
    let widths = |own_widths| Command::SetOwnWidths {
        pattern: "pattern".into(),
        phase: "g".into(),
        own_widths,
    };
    let give = || {
        project.execute(shape(None)).unwrap();
        project.execute(shape(Some("g"))).unwrap();
        project.execute(widths(true)).unwrap();
        assert_eq!(shaped(), [true, true]);
    };
    let path = write("shaped", 12.0);
    let times = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/times.xy");
    let bank = |pulse| Some(TimeOfFlight::new(90.0, 5000.0, pulse));
    give();
    project
        .execute(energies(&path, &EnergyDispersive::new(14.0)))
        .unwrap();
    assert_eq!(shaped(), [false, false]);
    give();
    project
        .execute(energies(&path, &EnergyDispersive::new(14.5)))
        .unwrap();
    assert_eq!(shaped(), [true, true]);
    project
        .execute(data(&times, bank(PulseShape::Symmetric)))
        .unwrap();
    assert_eq!(shaped(), [false, false]);
    give();
    project
        .execute(data(&times, bank(PulseShape::Symmetric)))
        .unwrap();
    assert_eq!(shaped(), [true, true]);
    project.execute(widths(false)).unwrap();
    project
        .execute(data(&times, bank(PulseShape::BackToBack)))
        .unwrap();
    assert_eq!(shaped(), [false, false]);
}

#[test]
fn energies_and_their_detector_come_together() {
    let project = project(50);
    let terms = |terms| Command::SetTerms {
        pattern: "pattern".into(),
        terms,
    };
    let refused = |command, what: &str| {
        let before = project.snapshot();
        let error = project.execute(command).unwrap_err().to_string();
        assert!(error.contains(what), "{error}");
        assert!(std::sync::Arc::ptr_eq(&before, &project.snapshot()));
    };
    let detector = EnergyDispersive::new(14.0);
    let alone = || vec![TermSpec::EnergyDispersive(detector.clone())];
    refused(terms(alone()), "comes and goes with its data");
    let path = write("refused", 12.0);
    refused(
        energies(&path, &EnergyDispersive::new(0.0)),
        "a scattering angle",
    );
    project.execute(energies(&path, &detector)).unwrap();
    refused(terms(Vec::new()), "comes and goes with its data");
    refused(
        Command::SetRadiation {
            pattern: "pattern".into(),
            radiation: Radiation::Neutron,
        },
        "neutrons",
    );
    // Another description of the detector may take the place of the one it has.
    let other = EnergyDispersive {
        spectrum: Some(vec![[10.0, 1.0], [40.0, 2.0]]),
        ..EnergyDispersive::new(14.5)
    };
    let (name, value) = ("pattern/gain".into(), 1.01);
    project.execute(Command::Set { name, value }).unwrap();
    let spec = TermSpec::EnergyDispersive(other.clone());
    project.execute(terms(vec![spec])).unwrap();
    assert_eq!(project.snapshot().params["pattern/gain"].value, 1.01);
    assert_eq!(detector_of(&project), Some(other));
    calculates(&project);
}

#[test]
fn a_strain_by_laws_counts_over_energies() {
    let project = project(50);
    let detector = EnergyDispersive::new(14.0);
    project
        .execute(energies(&write("laws", 12.0), &detector))
        .unwrap();
    let of = |strain| {
        let terms = vec![TermSpec::EnergyDispersive(detector.clone()), strain];
        let pattern = "pattern".into();
        project
            .execute(Command::SetTerms { pattern, terms })
            .unwrap();
        let now = project.snapshot();
        let all = braggfit_engine::calculate_all(&*now.experiment, &now.params).unwrap();
        all.into_iter().next().unwrap().calculated
    };
    let part = |law| DirectedPart { law, start: 4.0e-3 };
    let directed = |parts| TermSpec::DirectedStrain {
        phase: 0,
        parts,
        mixing: 0.0,
    };
    let isotropic = of(TermSpec::Strain {
        phase: 0,
        strain: 4.0e-3,
        mixing: 0.0,
    });
    let uniform = of(directed(vec![part(StrainLaw::Uniform)]));
    let highest = isotropic.iter().copied().fold(0.0, f64::max);
    let differs = |other: &[f64]| {
        let apart = isotropic.iter().zip(other).map(|(a, b)| (a - b).abs());
        apart.fold(0.0, f64::max) / highest
    };
    assert!(differs(&uniform) < 1.0e-9, "{}", differs(&uniform));
    let lanthanum = of(directed(vec![
        part(StrainLaw::Uniform),
        part(StrainLaw::L4),
        part(StrainLaw::H2k2PlusK2l2OverN2),
    ]));
    assert!(differs(&lanthanum) > 0.01, "{}", differs(&lanthanum));
}

#[test]
fn the_bank_that_is_named_is_loaded_from_a_file_of_several() {
    let project = project(50);
    let bank = |number: usize, start: f64, step: f64| {
        let line = |i| format!("{:.3} 0.{number} 0.01\n", start + step * f64::from(i));
        let lines: String = (0..900).map(line).collect();
        format!("BANK {number} 900 900 FXYE\n{lines}")
    };
    let folder = scratch::folder();
    let path = folder.join("banks-of-energies.dat");
    let text = format!(
        "made up\n# two banks\n{}{}",
        bank(1, 10.0, 0.05),
        bank(2, 12.0, 0.04)
    );
    std::fs::write(&path, text).unwrap();
    let detector = EnergyDispersive::new(8.0);

    let plain = project.execute(energies(&path, &detector)).unwrap_err();
    assert!(plain.to_string().contains("fullprof:14,2"), "{plain}");

    let laid = |mut command: Command, name: &str| {
        if let Command::LoadData { layout, .. } | Command::LoadEnergies { layout, .. } =
            &mut command
        {
            *layout = Some(name.parse().unwrap());
        }
        let text = serde_json::to_string(&command).unwrap();
        assert!(text.contains(&format!("\"layout\":\"{name}\"")), "{text}");
        assert_eq!(serde_json::from_str::<Command>(&text).unwrap(), command);
        project.execute(command)
    };
    laid(energies(&path, &detector), "fullprof:14,2").unwrap();
    let own = project.snapshot().experiment.patterns[0].setup.data.clone();
    assert!(
        (own.two_theta[0] - 14.0).abs() < 1e-9,
        "{}",
        own.two_theta[0]
    );
    assert!(own.intensity.iter().all(|y| (y - 200.0).abs() < 1e-9));
    assert!(
        own.sigma
            .as_ref()
            .unwrap()
            .iter()
            .all(|s| (s - 10.0).abs() < 1e-9)
    );
    calculates(&project);

    let third = laid(energies(&path, &detector), "fullprof:14,3").unwrap_err();
    assert!(
        third.to_string().contains("banks-of-energies.dat"),
        "{third}"
    );
    let mut framed = data(&path, None);
    if let Command::LoadData { frame, .. } = &mut framed {
        *frame = Some(1);
    }
    let both = laid(framed, "fullprof:14,2").unwrap_err().to_string();
    assert!(both.contains("frame"), "{both}");
}
