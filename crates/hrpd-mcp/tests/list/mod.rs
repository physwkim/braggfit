//! A made-up list of the integrated intensities of a crystal. The tests of the server and of the
//! window share it.

use std::path::Path;

use hrpd_engine::{IntensityFormat, ListFile};
use hrpd_project::{Command, Project};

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
    let found = hrpd_engine::calculate_all(&*now.experiment, &truth).unwrap();
    let values = found[0].calculated.iter().enumerate();
    let lines = values.zip(&indices).map(|((i, value), hkl)| {
        let off = 0.04 * (2.4 * i as f64).sin();
        let sigma = 0.02 * value + 0.1;
        format!("{hkl} {:.6} {sigma:.6}\n", value * (1.0 + off))
    });
    std::fs::write(path, lines.collect::<String>()).unwrap();
}
