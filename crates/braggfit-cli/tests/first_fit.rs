//! What a new project reaches when its boxes are ticked in order.

#[path = "../../braggfit-io/tests/support/scratch.rs"]
mod scratch;

use std::path::{Path, PathBuf};

use braggfit_engine::{State, initial_parameters};
use braggfit_mcp::Source;
use braggfit_project::create::{Beam, Instrument, New, Polarization, Sampling, Structure};
use braggfit_project::groups::{Group, usual};
use braggfit_project::{Caller, Command, Method, Origin, Project};

const FREE: State = State::Free {
    min: None,
    max: None,
};

fn new(folder: &Path) -> New {
    New {
        patterns: vec![folder.join("made.xye")],
        structures: vec![Structure {
            path: Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/LaB6.cif"),
            name: None,
        }],
        wavelength: Some(0.62),
        instrument: Instrument {
            radiation: Some(Beam::Xray),
            polarization: Some(Polarization::CORRECTED),
            sampling: Some(Sampling::Point),
            ..Instrument::default()
        },
        ..New::default()
    }
}

fn write(folder: &Path, points: impl Iterator<Item = (f64, f64)>) {
    let line = |(x, y): (f64, f64)| format!("{x:.4} {y} {}\n", y.max(1.0).sqrt());
    let text: String = points.map(line).collect();
    std::fs::write(folder.join("made.xye"), text).unwrap();
}

fn read(new: &New) -> Project {
    let input = new.input().unwrap();
    braggfit_cli::read(Source::Input(input)).unwrap().project
}

/// The pattern of LaB6 with U, V, W, X, Y, a zero and another cell than that of the CIF.
fn made(folder: PathBuf, step: f64, widths: [f64; 5]) -> (New, f64) {
    let new = new(&folder);
    let angles = (0..).map(|i| 7.0 + step * f64::from(i));
    let angles: Vec<f64> = angles.take_while(|x| *x < 60.0).collect();
    write(&folder, angles.iter().map(|x| (*x, 1000.0)));
    let snapshot = read(&new).snapshot();
    let mut params = initial_parameters(&*snapshot.experiment).unwrap();
    let mut set = |name: &str, value| params.get_mut(name).unwrap().value = value;
    for (name, value) in ["U", "V", "W", "X", "Y"].iter().zip(widths) {
        set(&format!("pattern/{name}"), value);
    }
    set("pattern/background/0", 100.0);
    set("pattern/zero", 0.003);
    set("LaB6/scale", 1.0);
    let a = params["LaB6/a"].value * 1.0001;
    params.get_mut("LaB6/a").unwrap().value = a;
    let calculated = |params: &_| {
        let mut all = braggfit_engine::calculate_all(&*snapshot.experiment, params).unwrap();
        all.remove(0).calculated
    };
    let highest = calculated(&params).into_iter().fold(0.0, f64::max);
    let scale = 1e5 / highest;
    params.get_mut("LaB6/scale").unwrap().value = scale;
    write(&folder, angles.into_iter().zip(calculated(&params)));
    (new, scale)
}

#[test]
fn the_boxes_in_order_reach_the_fit_of_narrow_and_of_wide_peaks() {
    for (step, widths) in [
        (0.003, [4e-5, -1.5e-5, 1.8e-5, 0.001, 0.004]),
        (0.02, [0.02, -0.012, 0.012, 0.05, 0.03]),
    ] {
        let (new, scale) = made(scratch::folder(), step, widths);
        let project = read(&new);
        let start = project.snapshot();
        let ratio = scale / start.params["LaB6/scale"].value;
        assert!(
            (0.5..2.0).contains(&ratio),
            "the scale is {ratio} times too low"
        );
        for group in [Group::Scale, Group::Zero, Group::Cell, Group::Widths] {
            let snapshot = project.snapshot();
            let names = usual(&snapshot.experiment, &snapshot.params, group);
            let free = names
                .into_iter()
                .map(|name| Command::SetState { name, state: FREE });
            project.change(Caller::default(), free.collect()).unwrap();
            let started = project.execute(Command::Refine {
                method: Method::Rietveld,
            });
            assert!(started.unwrap().job().unwrap().wait().end.is_some());
        }
        let snapshot = project.snapshot();
        let Origin::Refined { report, .. } = &snapshot.origin else {
            panic!("{:?}", snapshot.origin);
        };
        let chi2 = report.factors.chi2;
        assert!(chi2 < 0.1, "{step}: {chi2}");
        for (name, value) in ["U", "V", "W", "X", "Y"].iter().zip(widths) {
            let found = snapshot.params[&format!("pattern/{name}")].value;
            assert!((found - value).abs() < 0.1 * value.abs(), "{name}: {found}");
        }
    }
}
