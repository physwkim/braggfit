//! Size and strain from the breadths of the peaks of a list.

use std::path::Path;
use std::sync::Arc;

use braggfit::engine::{Line, Radiation, Sampling, Setup, Weighting};
use braggfit::index::resolution::{breadth, divided, voigt};
use braggfit::io::Pattern;
use braggfit::project::compare::Trial;
use braggfit::project::index::{Lattice, System};
use braggfit::project::williamson_hall::{Kind, WilliamsonHall};
use braggfit::project::{AddCell, Command, Project};

const EDGE: f64 = 4.1;
const WAVELENGTH: f64 = 1.2;
const SIZE: f64 = 600.0;
const STRAIN: f64 = 8.0e-4;
const INSTRUMENT: f64 = 4.0e-4;

/// Reflections of a primitive cube, broadened by size and strain as `kind` puts them together.
fn measured(instrument: f64, kind: Kind) -> Project {
    let two_theta: Vec<f64> = (0..16_000).map(|i| 10.0 + 0.005 * f64::from(i)).collect();
    let of = |n: u32| {
        let s = f64::from(n).sqrt() / EDGE;
        let theta = (0.5 * WAVELENGTH * s).asin();
        let (size, strain) = (1.0 / SIZE, 2.0 * STRAIN * s);
        let both = match kind {
            Kind::WilliamsonHall => size + strain,
            Kind::Average => 0.5 * size + (0.25 * size * size + strain * strain).sqrt(),
        };
        let wide = (WAVELENGTH * both / theta.cos()).to_degrees();
        let lorentz = wide * 2.0 / std::f64::consts::PI;
        let [fwhm, eta] = voigt(instrument, lorentz);
        (2.0 * theta.to_degrees(), fwhm, eta)
    };
    let peaks: Vec<_> = [1, 2, 3, 4, 5, 6, 8, 9, 10].map(of).into();
    let count = |at: &f64| {
        let peak = |(place, fwhm, eta): &(f64, f64, f64)| {
            let x = ((at - place) / (0.5 * fwhm)).powi(2);
            let gauss = (-x * 2f64.ln()).exp();
            9000.0 * (eta / (1.0 + x) + (1.0 - eta) * gauss)
        };
        50.0 + peaks.iter().map(peak).sum::<f64>()
    };
    let project = Project::new(Setup {
        data: Arc::new(Pattern {
            intensity: two_theta.iter().map(count).collect(),
            two_theta,
            sigma: None,
        }),
        sampling: Sampling::Point,
        weighting: Some(Weighting::Sqrt),
        lines: vec![Line::sharp(WAVELENGTH)],
        radiation: Radiation::Neutron,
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
    });
    let project = project.unwrap();
    let find = Command::FindPeaks {
        pattern: "pattern".into(),
        search: braggfit::index::Search::default(),
    };
    project.execute(find).unwrap();
    for (letter, value) in [
        ("U", 0.0),
        ("V", 0.0),
        ("W", INSTRUMENT),
        ("X", 0.0),
        ("Y", 0.0),
    ] {
        let name = format!("pattern/{letter}");
        project.execute(Command::Set { name, value }).unwrap();
    }
    project
}

fn found(project: &Project, without_instrument: bool) -> WilliamsonHall {
    WilliamsonHall::of(&project.snapshot(), "pattern", without_instrument).unwrap()
}

fn near(own: Option<[f64; 2]>, truth: f64, within: f64) {
    let own = own.unwrap();
    assert!((own[0] / truth - 1.0).abs() < within, "{own:?} for {truth}");
    assert!(own[1] > 0.0 && own[1] < truth, "{own:?}");
}

#[test]
fn size_and_strain_come_back() {
    for kind in Kind::ALL {
        let sharp = found(&measured(0.0, kind), false);
        assert_eq!(sharp.points.len(), 9);
        let own = sharp.specimen(kind);
        near(own.size, SIZE, 0.01);
        near(own.strain, STRAIN, 0.01);
        assert!(sharp.notes[0].contains("as measured"), "{:?}", sharp.notes);
    }
}

#[test]
fn the_instrument_is_taken_off() {
    for kind in Kind::ALL {
        let project = measured(INSTRUMENT, kind);
        let with = found(&project, false).specimen(kind);
        assert!(with.size.unwrap()[0] < 0.85 * SIZE, "{with:?}");
        let own = found(&project, true).specimen(kind);
        near(own.size, SIZE, 0.05);
        near(own.strain, STRAIN, 0.05);
    }
    let project = measured(INSTRUMENT, Kind::WilliamsonHall);
    for (name, value) in [("W", 1.0), ("X", 1.0)] {
        let name = format!("pattern/{name}");
        project.execute(Command::Set { name, value }).unwrap();
    }
    let refused = WilliamsonHall::of(&project.snapshot(), "pattern", true).unwrap_err();
    assert!(refused.contains("two peaks"), "{refused}");
}

#[test]
fn both_parts_leave_the_breadth_of_their_sum() {
    let [fwhm, eta] = voigt(0.0, 0.03);
    assert!((breadth(fwhm, eta) / (0.03 * std::f64::consts::FRAC_PI_2) - 1.0).abs() < 1.0e-9);
    let [variance, lorentz] = divided(fwhm, eta);
    assert!(variance.abs() < 1.0e-6 && (lorentz / 0.03 - 1.0).abs() < 1.0e-3);
}

#[test]
fn the_files_hold_the_points_with_their_indices() {
    let project = measured(0.0, Kind::WilliamsonHall);
    let bare = found(&project, false);
    assert!(bare.points.iter().all(|own| own.reflection.is_none()));
    let add = AddCell {
        name: "cube".into(),
        cell: Trial {
            system: System::Cubic,
            lattice: Lattice::P,
            cell: [EDGE, EDGE, EDGE, 90.0, 90.0, 90.0],
            zero: 0.0,
        },
        group: None,
        pattern: None,
    };
    project.execute(Command::AddCell(Box::new(add))).unwrap();
    let own = found(&project, false);
    let hkl: Vec<_> = own
        .points
        .iter()
        .map(|own| own.reflection.clone())
        .collect();
    let cube = |hkl| Some(("cube".to_owned(), hkl));
    assert_eq!(
        hkl[..4],
        [[1, 0, 0], [1, 1, 0], [1, 1, 1], [2, 0, 0]].map(cube)
    );

    let read = |name: &str| -> Vec<Vec<f64>> {
        let text = own.file(Path::new(name)).unwrap();
        let line = |line: &str| {
            line.split_whitespace()
                .map(|n| n.parse().unwrap())
                .collect()
        };
        text.lines().map(line).collect()
    };
    for (name, kind, scale) in [
        ("a.whp", Kind::WilliamsonHall, 1000.0),
        ("a.ASS", Kind::Average, 1.0),
    ] {
        let lines = read(name);
        assert_eq!(lines.len(), 9);
        for (line, point) in lines.iter().zip(&own.points) {
            let [x, y] = point.of(kind);
            assert!((line[0] / x - 1.0).abs() < 1.0e-4, "{line:?}");
            assert!((line[1] / scale / y - 1.0).abs() < 1.0e-3, "{line:?}");
        }
        assert_eq!(lines[1][2..], [1.0, 1.0, 0.0]);
    }
    assert!(own.file(Path::new("a.txt")).unwrap_err().contains(".whp"));
}

#[test]
fn a_list_without_peaks_is_refused() {
    let project = measured(0.0, Kind::WilliamsonHall);
    let edit = Command::EditPeaks {
        pattern: "pattern".into(),
        edit: braggfit::project::peaks::PeakEdit::Use {
            peaks: (1..=9).collect(),
            used: false,
        },
    };
    project.execute(edit).unwrap();
    let refused = WilliamsonHall::of(&project.snapshot(), "pattern", false).unwrap_err();
    assert!(refused.contains("find them first"), "{refused}");
}
