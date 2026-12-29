//! Lists of integrated intensities loaded into a pattern of angles.

mod common;
#[path = "../../braggfit-io/tests/support/scratch.rs"]
mod scratch;

use std::fmt::Write as _;
use std::path::{Path, PathBuf};
use std::sync::Arc;

use braggfit_engine::{
    Capillary, EnergyDispersive, Extinction, ExtinctionModel, IntensityFormat, IntensityList,
    ListFile, ListKind, Radiation, Setup, State, Status, Term, TermSpec, Weighting,
};
use braggfit_project::groups::{Group, group};
use braggfit_project::{ChangeAxes, Command, End, Method, Project, ProjectError};

use common::{project, refine, sqrt};

fn write(name: &str, text: &str) -> PathBuf {
    let path = scratch::folder().join(format!("intensities-{name}"));
    std::fs::write(&path, text).unwrap();
    path
}

fn load(path: &Path, format: IntensityFormat) -> Command {
    Command::LoadIntensityList {
        pattern: "pattern".into(),
        path: path.to_owned(),
        list: ListFile {
            twins: vec![[[0.0, 1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, -1.0]]],
            ..ListFile::new(format)
        },
        wavelength: None,
    }
}

fn columns() -> String {
    let mut text = String::new();
    for h in 0..5 {
        for k in 1..5 {
            for l in 1..5 {
                writeln!(text, "{h} {k} {l} 1 1").unwrap();
            }
        }
    }
    text
}

fn own(project: &Project) -> Setup {
    project.snapshot().experiment.patterns[0].setup.clone()
}

fn reason(result: Result<impl Sized, ProjectError>) -> String {
    result.err().expect("it is refused").to_string()
}

/// Loaded, given the values that the structure has at `twin`, and loaded again.
fn measured(project: &Project, name: &str, twin: f64) -> PathBuf {
    let text = columns();
    let path = write(name, &text);
    project
        .execute(load(&path, IntensityFormat::Columns))
        .unwrap();
    let now = project.snapshot();
    let mut truth = now.params.clone();
    truth.get_mut("g/twin2").unwrap().value = twin;
    let found = braggfit_engine::calculate_all(&*now.experiment, &truth).unwrap();
    let values = &found[0].calculated;
    let lines = text.lines().zip(values);
    let text: String = lines
        .map(|(line, value)| {
            let hkl = line.strip_suffix("1 1").unwrap();
            format!("{hkl}{value:.9} {:.9}\n", 0.01 * value + 0.1)
        })
        .collect();
    write(name, &text)
}

#[test]
fn a_pattern_becomes_a_list_and_a_twin_is_refined() {
    let project = project(50);
    let terms: Vec<TermSpec> = {
        let own = own(&project);
        let term = Extinction::new(0, &own.phases[0], ExtinctionModel::Empirical, 0.0);
        vec![TermSpec::Offset { radius_mm: 200.0 }, term.spec().unwrap()]
    };
    project
        .execute(Command::SetTerms {
            pattern: "pattern".into(),
            terms,
        })
        .unwrap();
    project.execute(sqrt()).unwrap();
    let path = measured(&project, "twin", 0.3);
    project
        .execute(load(&path, IntensityFormat::Columns))
        .unwrap();
    let now = own(&project);
    assert_eq!(IntensityList::of(&now).unwrap().kind, ListKind::Crystal);
    assert_eq!((now.lines[0].wavelength, now.background_terms), (1.0, 0));
    assert!(now.weighting.is_none());
    // The offset has gone, the extinction has stayed.
    assert_eq!(now.terms.len(), 2);
    let snapshot = project.snapshot();
    assert!(snapshot.params.contains_key("g/extinction"));
    assert!(!snapshot.params.contains_key("pattern/offset"));

    for name in ["g/twin2", "g/scale"] {
        let state = State::Free {
            min: None,
            max: None,
        };
        let name = name.into();
        project.execute(Command::SetState { name, state }).unwrap();
    }
    project
        .execute(Command::SetWeighting {
            pattern: "pattern".into(),
            weighting: Weighting::Shelx {
                a: 0.02,
                b: 0.0,
                c: 0.0,
                d: 0.0,
                e: 0.0,
                f: 1.0 / 3.0,
            },
        })
        .unwrap();
    let End::Refined { outcome, .. } = refine(&project, Method::Rietveld) else {
        panic!("not refined");
    };
    assert_eq!(outcome.status, Status::Converged);
    let twin = project.snapshot().params["g/twin2"].value;
    assert!((twin - 0.3).abs() < 1.0e-6, "{twin}");

    let kept = path.with_extension("json");
    project
        .execute(Command::Save { path: kept.clone() })
        .unwrap();
    let opened = Project::open(&kept).unwrap();
    assert_eq!(opened.snapshot().params, project.snapshot().params);
    assert_eq!(
        IntensityList::of(&own(&opened)),
        IntensityList::of(&own(&project))
    );
}

#[test]
fn the_wavelength_is_that_of_the_file_and_a_detector_has_none() {
    let project = project(50);
    let lines = "   1   1   1    5.00    1.00\n   1   2   1    5.00    1.00\n";
    let fullprof = write("fullprof", &format!("t\n(3i4,2f8.2)\n0.71 0 0\n{lines}"));
    project
        .execute(load(&fullprof, IntensityFormat::Fullprof))
        .unwrap();
    assert_eq!(own(&project).lines[0].wavelength, 0.71);
    let energies: String = (0..100).map(|i| format!("{} 7\n", 20 + i)).collect();
    project
        .execute(Command::LoadEnergies {
            pattern: "pattern".into(),
            path: write("energies", &energies),
            layout: None,
            min: None,
            max: None,
            detector: EnergyDispersive::new(14.0),
        })
        .unwrap();
    assert!(IntensityList::of(&own(&project)).is_none());
    let shelx = write("shelx", lines);
    let unknown = reason(project.execute(load(&shelx, IntensityFormat::Hklf4)));
    assert!(unknown.contains("has the wavelength"), "{unknown}");
    let mut given = load(&shelx, IntensityFormat::Hklf4);
    let Command::LoadIntensityList { wavelength, .. } = &mut given else {
        unreachable!();
    };
    *wavelength = Some(0.5);
    project.execute(given).unwrap();
    assert_eq!(own(&project).lines[0].wavelength, 0.5);
}

#[test]
fn a_powder_brings_its_polarization_and_the_absorption_of_a_capillary() {
    let project = project(50);
    let load = |head: &str| {
        let lines = "   1   1   1    5.00    1.00\n   1   2   1    5.00    1.00\n";
        let path = write("powder", &format!("t\n(3i4,2f8.2)\n{head}\n{lines}"));
        project.execute(Command::LoadIntensityList {
            pattern: "pattern".into(),
            path,
            list: ListFile::new(IntensityFormat::Fullprof),
            wavelength: None,
        })
    };
    load("0.71 0 2\n 1.0 0.2").unwrap();
    let polarization = 0.8;
    assert_eq!(own(&project).radiation, Radiation::XRay { polarization });
    let said = reason(load("0.71 0 2 0.5"));
    assert!(said.contains("μR for neutrons"), "{said}");

    let mut own = own(&project);
    own.radiation = Radiation::Neutron;
    own.terms.push(Arc::new(Capillary::new(0.9)));
    let project = Project::new(own).unwrap();
    let lines = "   1   1   1    5.00    1.00\n   1   2   1    5.00    1.00\n";
    let path = write(
        "neutrons",
        &format!("t\n(3i4,2f8.2)\n0.71 0 2 0.5\n{lines}"),
    );
    project
        .execute(Command::LoadIntensityList {
            pattern: "pattern".into(),
            path,
            list: ListFile::new(IntensityFormat::Fullprof),
            wavelength: None,
        })
        .unwrap();
    assert_eq!(project.snapshot().params["pattern/muR"].value, 0.5);
}

#[test]
fn a_list_stays_with_its_data() {
    let project = project(50);
    let bad = write("bad", "1 1 1 5 -1\n1 2 1 5 1\n");
    let error = reason(project.execute(load(&bad, IntensityFormat::Columns)));
    assert!(error.contains("line 1") && error.contains("bad"), "{error}");
    let path = write("stays", &columns());
    project
        .execute(load(&path, IntensityFormat::Columns))
        .unwrap();
    let before = project.snapshot().revision;
    let data = write("angles", "10 1\n10.1 2\n");
    let other = reason(project.execute(Command::LoadData {
        pattern: "pattern".into(),
        path: data,
        layout: None,
        frame: None,
        min: None,
        max: None,
        time_of_flight: None,
    }));
    assert!(other.contains("only another list"), "{other}");
    let without = reason(project.execute(Command::SetTerms {
        pattern: "pattern".into(),
        terms: Vec::new(),
    }));
    assert!(
        without.contains("comes and goes with its data"),
        "{without}"
    );
    assert_eq!(project.snapshot().revision, before);
    let regions = vec![[3.0, 5.0]];
    project
        .execute(Command::SetExcluded {
            pattern: "pattern".into(),
            regions,
        })
        .unwrap();
    assert_eq!(
        own(&project).data.two_theta.len(),
        columns().lines().count() - 3
    );
}

#[test]
fn a_white_beam_is_saved_and_opened() {
    let mut neutrons = own(&project(50));
    neutrons.radiation = Radiation::Neutron;
    let project = Project::new(neutrons).unwrap();
    let list = ListFile {
        transmission: true,
        ..ListFile::new(IntensityFormat::White)
    };
    project
        .execute(Command::LoadIntensityList {
            pattern: "pattern".into(),
            path: "tests/data/white.int".into(),
            list,
            wavelength: None,
        })
        .unwrap();
    let given = IntensityList::of(&own(&project)).unwrap();
    let beam = given.observations[1][0].beam.unwrap();
    assert_eq!((beam.wavelength, beam.transmission), (0.9, 0.85));
    let path = std::env::temp_dir().join(format!("braggfit-white-{}.json", std::process::id()));
    let saved = Command::Save { path: path.clone() };
    project.execute(saved).unwrap();
    let opened = Project::open(&path);
    std::fs::remove_file(&path).unwrap();
    assert_eq!(IntensityList::of(&own(&opened.unwrap())), Some(given));
}

#[test]
fn a_scale_for_each_domain_is_a_scale_of_the_phase_and_follows_its_axes() {
    let project = project(50);
    let path = write("scales", &columns());
    let mut given = load(&path, IntensityFormat::Columns);
    let Command::LoadIntensityList { list, .. } = &mut given else {
        unreachable!();
    };
    list.domain_scales = true;
    project.execute(given).unwrap();
    let set = |name: &str, value| {
        let name = name.into();
        project.execute(Command::Set { name, value }).unwrap();
    };
    set("g/scale", 1.5);
    set("g/scale2", 0.4);
    let calculated = || {
        let now = project.snapshot();
        let own = braggfit_engine::calculate_all(&*now.experiment, &now.params).unwrap();
        own[0].calculated.clone()
    };
    let before = calculated();
    let now = project.snapshot();
    assert!(!now.params.contains_key("g/twin2"));
    assert_eq!(group(&now.experiment, "g/scale2"), Group::Scale);

    let twice = ChangeAxes {
        phase: "g".into(),
        axes: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 2.0]],
        origin: [0.0; 3],
    };
    project
        .execute(Command::ChangeAxes(Box::new(twice)))
        .unwrap();
    let now = project.snapshot();
    assert!((now.params["g/scale2"].value - 0.1).abs() < 1.0e-9);
    for (own, other) in before.iter().zip(calculated()) {
        assert!((own - other).abs() < 1.0e-8 * own.max(1.0), "{own} {other}");
    }

    let one = columns();
    let mut alone = load(&write("alone", &one), IntensityFormat::Columns);
    let Command::LoadIntensityList { list, .. } = &mut alone else {
        unreachable!();
    };
    (list.domain_scales, list.twins) = (true, Vec::new());
    let said = reason(project.execute(alone));
    assert!(said.contains("more than one domain"), "{said}");
}
