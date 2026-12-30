//! A made-up list of the integrated intensities of a crystal. The tests of the server and of the
//! window share it.

use std::path::Path;
use std::sync::Arc;

use braggfit::engine::{
    Component, IntensityFormat, IntensityList, ListFile, ListKind, Radiation, Setup, State,
    TermSpec,
};
use braggfit::io::Pattern;
use braggfit::project::{Command, Project};

pub fn load(path: &Path) -> Command {
    Command::LoadIntensityList {
        pattern: "pattern".into(),
        path: path.to_owned(),
        list: ListFile::new(IntensityFormat::Columns),
        wavelength: None,
    }
}

/// Writes h, k, l, F² and σ of the structure of `project` at a scale of two, each up to 4 % off.
pub fn write(project: &Project, path: &Path) {
    let indices: Vec<String> = (0..6)
        .flat_map(|h| (1..6).flat_map(move |k| (1..5).map(move |l| format!("{h} {k} {l}"))))
        .collect();
    let ones: String = indices.iter().map(|hkl| format!("{hkl} 1 1\n")).collect();
    std::fs::write(path, ones).unwrap();
    let copy = Project::new(project.snapshot().experiment.patterns[0].setup.clone()).unwrap();
    copy.execute(load(path)).unwrap();
    let now = copy.snapshot();
    let mut truth = now.params.clone();
    truth.get_mut("g/scale").unwrap().value = 2.0;
    let found = braggfit::engine::calculate_all(&*now.experiment, &truth).unwrap();
    let values = found[0].calculated.iter().enumerate();
    let lines = values.zip(&indices).map(|((i, value), hkl)| {
        let off = 0.04 * (2.4 * i as f64).sin();
        let sigma = 0.02 * value + 0.1;
        format!("{hkl} {:.6} {sigma:.6}\n", value * (1.0 + off))
    });
    std::fs::write(path, lines.collect::<String>()).unwrap();
}

/// Nuclear, magnetic and mixed observations of the first phase of `setup`, with moments along
/// half of b*. The nuclear ones fix the scale; the magnetic ones have 1.25 times and the mixed one
/// twice their calculated intensity.
pub fn of_kinds(mut setup: Setup) -> Project {
    let phase = &mut setup.phases[0];
    let moment = [0.0, 0.0, 3.0];
    let made =
        braggfit::mcp::magnetic::with_atom(phase, None, [0.0, 0.5, 0.0], "Pb1", moment, None);
    phase.magnetic = Some(made.unwrap());
    setup.radiation = Radiation::Neutron;
    let of = |hkl: [i32; 3], satellite: i32| Component {
        hkl,
        satellite,
        ..Component::default()
    };
    let observations = vec![
        vec![of([1, 1, 1], 0)],
        vec![of([1, 2, 1], 0)],
        vec![of([1, 2, 1], 1)],
        vec![of([1, 1, 1], 1)],
        vec![of([1, 1, 1], 0), of([1, 1, 1], 1)],
    ];
    let numbers: Vec<f64> = (1..=observations.len()).map(|n| n as f64).collect();
    let list = TermSpec::Intensities(IntensityList {
        kind: ListKind::Crystal,
        half_wavelength: false,
        domain_scales: false,
        weights: Vec::new(),
        flipping: None,
        observations: Arc::new(observations),
    });
    setup.terms = vec![list.build(&setup.phases).unwrap()];
    setup.background_terms = 0;
    setup.weighting = None;
    let mut data = Pattern {
        intensity: vec![1.0; numbers.len()],
        sigma: Some(vec![1.0e-4, 1.0e-4, 1.0e3, 1.0e3, 1.0e3]),
        two_theta: numbers,
    };
    setup.data = Arc::new(data.clone());
    let params = braggfit::engine::initial_parameters(&setup).unwrap();
    let calculated = braggfit::engine::calculate(&setup, &params)
        .unwrap()
        .calculated;
    let times = [1.0, 1.0, 1.25, 1.25, 2.0];
    data.intensity = calculated
        .iter()
        .zip(times)
        .map(|(y, times)| y * times)
        .collect();
    setup.data = Arc::new(data);
    let project = Project::new(setup).unwrap();
    let free = Command::SetState {
        name: "g/scale".into(),
        state: State::Free {
            min: None,
            max: None,
        },
    };
    project.execute(free).unwrap();
    project
}
