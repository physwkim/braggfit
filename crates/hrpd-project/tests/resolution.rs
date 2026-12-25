//! The widths of an instrument from the peaks of a pattern.

use std::path::Path;
use std::sync::Arc;

use hrpd_engine::{Line, Radiation, Sampling, Setup, Weighting};
use hrpd_io::Pattern;
use hrpd_project::create::{Instrument, Widths};
use hrpd_project::resolution::{Asked, Constant, file_of_pattern};
use hrpd_project::{Author, Caller, Command, Project, Snapshot};

const LAW: [f64; 3] = [6.0e-4, -3.0e-4, 9.0e-4];
const USER: Caller = Caller {
    author: Author::Human,
    base: None,
};

fn variance(two_theta: f64) -> f64 {
    let tan = (0.5 * two_theta).to_radians().tan();
    (LAW[0] * tan + LAW[1]) * tan + LAW[2]
}

fn level(data: Pattern) -> Project {
    Project::new(Setup {
        data: Arc::new(data),
        sampling: Sampling::Point,
        weighting: Some(Weighting::Sqrt),
        lines: vec![Line::sharp(1.5406)],
        radiation: Radiation::XRay { polarization: 0.5 },
        axial: None,
        radius_mm: None,
        shape: None,
        phases: Vec::new(),
        background_terms: 2,
        background_parts: Vec::new(),
        background_filter: None,
        background_least: None,
        max_iterations: 5,
        terms: Vec::new(),
    })
    .unwrap()
}

/// Gaussian peaks with a law of their widths on a level, and their list.
fn measured() -> Project {
    let two_theta: Vec<f64> = (0..11_000).map(|i| 12.0 + 0.01 * f64::from(i)).collect();
    let count = |at: &f64| {
        let peak = |i: i32| {
            let place = 17.0 + 6.1 * f64::from(i);
            4000.0 * (-0.5 * (at - place).powi(2) / variance(place)).exp()
        };
        100.0 + (0..17).map(peak).sum::<f64>()
    };
    let project = level(Pattern {
        intensity: two_theta.iter().map(count).collect(),
        two_theta,
        sigma: None,
    });
    let find = Command::FindPeaks {
        pattern: name(&project.snapshot()),
        search: hrpd_index::Search::default(),
    };
    project.change(USER, vec![find]).unwrap();
    project
}

fn name(snapshot: &Snapshot) -> String {
    snapshot.experiment.patterns[0].name.clone()
}

fn gaussian(snapshot: &Snapshot) -> Asked {
    let mut asked = Asked::of(snapshot, &name(snapshot));
    asked.constants[3..].fill(Constant::Held(Some(0.0)));
    asked
}

#[test]
fn the_law_comes_from_the_list_and_goes_to_the_pattern() {
    let project = measured();
    let before = project.snapshot();
    let pattern = name(&before);
    let found = gaussian(&before).run(&before).unwrap();
    assert_eq!(found.found.peaks.len(), 17);
    for at in [20.0, 60.0, 110.0] {
        let fwhm = (8.0 * 2f64.ln() * variance(at)).sqrt();
        let own = found.found.law.fwhm(at).unwrap();
        assert!((own / fwhm - 1.0).abs() < 2e-3, "{own} for {fwhm} at {at}");
    }
    assert_eq!(project.snapshot().revision, before.revision);

    let commands = found.commands(&before).unwrap();
    project.change(USER, commands).unwrap();
    let after = project.snapshot();
    for (letter, value) in ["U", "V", "W", "X", "Y"].iter().zip(found.found.law.widths) {
        let own = after.params.get(&format!("{pattern}/{letter}")).unwrap();
        assert!((own.value - value).abs() < 1e-12, "{letter}");
    }
}

#[test]
fn the_files_have_the_same_widths() {
    let project = measured();
    let snapshot = project.snapshot();
    let found = gaussian(&snapshot).run(&snapshot).unwrap();
    let json = found.file(Path::new("w.json")).unwrap();
    let instrument: Instrument = serde_json::from_str(&json).unwrap();
    assert_eq!(instrument, found.instrument());
    assert_eq!(
        instrument.widths,
        Some(Widths::from(found.found.law.widths))
    );
    let form = hrpd_io::Form::Law(hrpd_io::Law::Tangent);
    let irf = hrpd_io::Irf::parse(&found.file(Path::new("w.IRF")).unwrap(), form).unwrap();
    for at in [20.0, 60.0, 110.0] {
        let [square, lorentz] = irf.banks[0].widths(false, at).unwrap();
        let own = found.found.law.fwhm(at).unwrap();
        assert!(
            (square.sqrt() / own - 1.0).abs() < 1e-4,
            "{square} for {own}"
        );
        assert_eq!(lorentz, 0.0);
    }
    assert!(found.file(Path::new("w.txt")).is_err());
}

#[test]
fn a_resolution_file_of_the_pattern_gives_way() {
    let project = measured();
    let snapshot = project.snapshot();
    let pattern = name(&snapshot);
    let found = gaussian(&snapshot).run(&snapshot).unwrap();
    let folder = Path::new(env!("CARGO_TARGET_TMPDIR")).join("resolution");
    std::fs::create_dir_all(&folder).unwrap();
    let path = folder.join("own.irf");
    std::fs::write(&path, found.file(&path).unwrap()).unwrap();
    let load = Command::LoadResolution {
        pattern: pattern.clone(),
        path,
        res: 1,
        bank: 0,
        wavelengths: None,
    };
    project.change(USER, vec![load]).unwrap();
    let snapshot = project.snapshot();
    assert_eq!(snapshot.experiment.patterns[0].setup.terms.len(), 1);
    let mut asked = gaussian(&snapshot);
    asked.constants[1] = Constant::Held(None);
    let refused = asked.run(&snapshot).unwrap_err();
    assert!(refused.contains("free V or give"), "{refused}");
    let again = gaussian(&snapshot).run(&snapshot).unwrap();
    project
        .change(USER, again.commands(&snapshot).unwrap())
        .unwrap();
    assert!(
        project.snapshot().experiment.patterns[0]
            .setup
            .terms
            .is_empty()
    );
}

#[test]
fn a_pattern_gives_its_widths_to_a_file() {
    let project = measured();
    let snapshot = project.snapshot();
    let pattern = name(&snapshot);
    let found = gaussian(&snapshot).run(&snapshot).unwrap();
    let commands = found.commands(&snapshot).unwrap();
    project.change(USER, commands).unwrap();
    let own = |file: &str| {
        let form = hrpd_io::Form::Law(hrpd_io::Law::Tangent);
        let irf = hrpd_io::Irf::parse(file, form).unwrap();
        [20.0, 60.0, 110.0].map(|at| irf.banks[0].widths(false, at).unwrap())
    };
    let file = file_of_pattern(&project.snapshot(), &pattern).unwrap();
    assert_eq!(own(&file), own(&found.file(Path::new("w.irf")).unwrap()));

    let path = Path::new(env!("CARGO_TARGET_TMPDIR")).join("of-pattern.irf");
    std::fs::write(&path, file).unwrap();
    let load = Command::LoadResolution {
        pattern: pattern.clone(),
        path,
        res: 1,
        bank: 0,
        wavelengths: None,
    };
    project.change(USER, vec![load]).unwrap();
    let refused = file_of_pattern(&project.snapshot(), &pattern).unwrap_err();
    assert!(refused.contains("already come from"), "{refused}");
}

#[test]
fn without_a_list_there_is_nothing_to_fit() {
    let project = level(Pattern {
        two_theta: vec![10.0, 11.0, 12.0],
        intensity: vec![1.0; 3],
        sigma: None,
    });
    let snapshot = project.snapshot();
    let refused = gaussian(&snapshot).run(&snapshot).unwrap_err();
    assert!(refused.contains("find them first"), "{refused}");
}
