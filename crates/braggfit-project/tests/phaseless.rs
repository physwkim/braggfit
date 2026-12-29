//! A pattern without a phase: what there is of it can be asked for, and what needs a phase is
//! refused in words.

mod common;
#[path = "../../braggfit-io/tests/support/scratch.rs"]
mod scratch;

use std::collections::BTreeMap;
use std::path::PathBuf;

use braggfit_engine::{
    Amount, Anomalous, EnergyDispersive, IntensityFormat, ListFile, PulseShape, Setup, State,
    TimeOfFlight,
};
use braggfit_project::{Command, End, Method, Project};

use common::{refine, sqrt};

fn project() -> Project {
    let setup = Setup {
        phases: Vec::new(),
        ..common::project(20).snapshot().experiment.patterns[0]
            .setup
            .clone()
    };
    let project = Project::new(setup).unwrap();
    project.execute(sqrt()).unwrap();
    free(&project);
    project
}

fn free(project: &Project) {
    for term in 0..2 {
        let state = State::Free {
            min: None,
            max: None,
        };
        let name = format!("pattern/background/{term}");
        project.execute(Command::SetState { name, state }).unwrap();
    }
}

fn converges(project: &Project, method: Method) {
    match refine(project, method) {
        End::Refined {
            committed: Some(_), ..
        } => {}
        other => panic!("{other:?}"),
    }
}

fn path(name: &str) -> PathBuf {
    let path = scratch::folder().join(format!("phaseless-{name}"));
    let _ = std::fs::remove_file(&path);
    path
}

#[test]
fn the_background_is_refined_and_the_result_is_kept() {
    for (method, name) in [(Method::Rietveld, "r"), (Method::LeBail, "l")] {
        let project = project();
        converges(&project, method);
        let now = project.snapshot();
        assert!(now.params["pattern/background/0"].value > 50.0);
        for end in ["h5", "json"] {
            let path = path(&format!("{name}.{end}"));
            let save = Command::Save { path: path.clone() };
            project.execute(save).unwrap();
            let read = Project::open(&path).unwrap().snapshot();
            assert_eq!(read.params, now.params);
            assert!(read.fit.is_some());
        }
        let found = project.execute(Command::Geometry {
            revision: None,
            reach: 2.5,
        });
        found.unwrap();
        project
            .execute(Command::Calculate { revision: None })
            .unwrap();
    }
}

#[test]
fn times_and_energies_can_be_loaded_and_refined() {
    let path = path("places");
    let bank = TimeOfFlight::new(90.0, 5000.0, PulseShape::BackToBack);
    let pattern = || "pattern".to_owned();
    let times = Command::LoadData {
        pattern: pattern(),
        path: path.clone(),
        layout: None,
        frame: None,
        min: None,
        max: None,
        time_of_flight: Some(bank),
    };
    let energies = Command::LoadEnergies {
        pattern: pattern(),
        path: path.clone(),
        layout: None,
        min: None,
        max: None,
        detector: EnergyDispersive::new(14.0),
    };
    for (load, first, step) in [(times, 4000.0, 20.0), (energies, 20.0, 0.1)] {
        let points = (0..500).map(|i| format!("{} {}\n", first + step * f64::from(i), 50 + i % 7));
        std::fs::write(&path, points.collect::<String>()).unwrap();
        let project = project();
        project.execute(load).unwrap();
        free(&project);
        for method in [Method::Rietveld, Method::LeBail] {
            converges(&project, method);
        }
    }
}

#[test]
fn what_needs_a_phase_is_refused_in_words() {
    let list = path("list");
    std::fs::write(&list, "1 0 0 5 1\n1 1 0 7 1\n").unwrap();
    let areas = path("areas");
    std::fs::write(&areas, "a title\nh k l m area\n1 0 0 2 5\n").unwrap();
    let project = project();
    let (pattern, phase) = (|| "pattern".to_owned(), || "g".to_owned());
    let load = |phase| Command::LoadIntensityList {
        pattern: pattern(),
        path: list.clone(),
        list: ListFile {
            phase,
            ..ListFile::new(IntensityFormat::Columns)
        },
        wavelength: None,
    };
    let commands = [
        load(None),
        load(Some(phase())),
        Command::SetLeBail {
            pattern: pattern(),
            phase: phase(),
            lebail: true,
        },
        Command::SetOwnWidths {
            pattern: pattern(),
            phase: phase(),
            own_widths: true,
        },
        Command::SetSymmetry {
            phase: phase(),
            operations: vec!["x,y,z".into()],
        },
        Command::SetShape {
            pattern: pattern(),
            phase: Some(phase()),
            shape: None,
        },
        Command::SetIntensities {
            pattern: pattern(),
            phase: phase(),
            intensities: None,
        },
        Command::LoadIntensities {
            pattern: pattern(),
            phase: phase(),
            path: areas,
            amount: Amount::Area,
        },
        Command::SetFormFactors {
            pattern: pattern(),
            phase: phase(),
            form_factors: BTreeMap::new(),
        },
        Command::SetScatteringLengths {
            pattern: pattern(),
            phase: phase(),
            lengths: BTreeMap::new(),
        },
        Command::SetShells {
            phase: phase(),
            shells: BTreeMap::new(),
        },
        Command::SetFaults {
            phase: phase(),
            faults: None,
        },
        Command::SetExtraction {
            pattern: pattern(),
            phase: phase(),
            extraction: braggfit_engine::Extraction::default(),
        },
        Command::SetMagnetic {
            phase: phase(),
            magnetic: None,
        },
        Command::SetModulated {
            phase: phase(),
            modulated: None,
        },
        Command::SetAnomalous {
            pattern: pattern(),
            phase: phase(),
            anomalous: Anomalous::default(),
        },
        Command::SetParticles {
            pattern: pattern(),
            particle_um: BTreeMap::from([(phase(), 1.0)]),
        },
        Command::Set {
            name: "g/scale".into(),
            value: 1.0,
        },
    ];
    for command in commands {
        let shown = format!("{command:?}");
        let before = project.snapshot().revision;
        let error = project.execute(command).expect_err(&shown).to_string();
        assert!(
            error.contains("phase") || error.contains("g: ") || error.contains("g/scale"),
            "{shown}: {error}"
        );
        assert_eq!(project.snapshot().revision, before);
    }
}
