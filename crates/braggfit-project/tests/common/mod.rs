//! What the tests of this crate share.

use std::path::Path;
use std::sync::Arc;

use braggfit_engine::{Line, Phase, Radiation, Sampling, Setup, State, Weighting};
use braggfit_io::Pattern;
use braggfit_project::{Command, End, Method, Project};

pub fn sqrt() -> Command {
    Command::SetWeighting {
        pattern: "pattern".into(),
        weighting: Weighting::Sqrt,
    }
}

pub fn setup(max_iterations: usize) -> Setup {
    let two_theta: Vec<f64> = (0..2000).map(|i| 15.0 + 0.02 * f64::from(i)).collect();
    let cif =
        Path::new(env!("CARGO_MANIFEST_DIR")).join("../braggfit-engine/tests/data/general.cif");
    let mut setup = Setup {
        data: Arc::new(Pattern {
            intensity: vec![1.0; two_theta.len()],
            two_theta,
            sigma: None,
        }),
        sampling: Sampling::Point,
        weighting: None,
        lines: vec![Line::sharp(1.0)],
        radiation: Radiation::XRay { polarization: 0.5 },
        axial: None,
        radius_mm: None,
        shape: None,
        phases: vec![Phase::from_cif("g", &cif).unwrap()],
        background_terms: 2,
        background_parts: Vec::new(),
        background_filter: None,
        background_least: None,
        max_iterations,
        terms: Vec::new(),
    };
    let mut truth = braggfit_engine::initial_parameters(&setup).unwrap();
    truth.get_mut("g/scale").unwrap().value = 2.0;
    truth.get_mut("pattern/background/0").unwrap().value = 50.0;
    Arc::make_mut(&mut setup.data).intensity = braggfit_engine::calculate(&setup, &truth)
        .unwrap()
        .calculated;
    setup
}

pub fn project(max_iterations: usize) -> Project {
    let project = Project::new(setup(max_iterations)).unwrap();
    for name in ["g/scale", "pattern/background/0"] {
        project
            .execute(Command::SetState {
                name: name.into(),
                state: State::Free {
                    min: None,
                    max: None,
                },
            })
            .unwrap();
    }
    project
}

pub fn refine(project: &Project, method: Method) -> End {
    let started = project.execute(Command::Refine { method }).unwrap();
    started.job().unwrap().wait().end.unwrap()
}
