//! From a pattern to its cell.

#[path = "../../hrpd-index/tests/support/pattern.rs"]
mod pattern;

use std::sync::Arc;

use hrpd_engine::{Line, Radiation, Sampling, Setup, Weighting};
use hrpd_index::{Search, same_lattice};
use hrpd_io::Pattern;
use hrpd_project::index::{Found, Index, Lattice, Method, Options, System};
use hrpd_project::peaks::PeakEdit;
use hrpd_project::{Command, End, Job, Kind, Project, Reply};

type Cell = ([f64; 6], Lattice);

const ZERO: f64 = 0.04;

/// The pattern of a cell with a zero shift and two lines of something else, and its peaks.
fn unknown((cell, lattice): Cell, foreign: &[f64]) -> Project {
    let two_theta: Vec<f64> = (0..11_000).map(|i| 3.0 + 0.005 * f64::from(i)).collect();
    let setup = Setup {
        data: Arc::new(Pattern {
            intensity: pattern::counts(&two_theta, cell, |hkl| lattice.allows(hkl), ZERO, foreign),
            two_theta,
            sigma: None,
        }),
        sampling: Sampling::Point,
        weighting: Some(Weighting::Sqrt),
        lines: vec![Line::sharp(1.0)],
        radiation: Radiation::XRay { polarization: 0.5 },
        axial: None,
        radius_mm: None,
        shape: None,
        phases: Vec::new(),
        background_terms: 2,
        background_parts: Vec::new(),
        background_filter: None,
        max_iterations: 5,
        terms: Vec::new(),
    };
    let project = Project::new(setup).unwrap();
    let find = Command::FindPeaks {
        pattern: "pattern".into(),
        search: Search::default(),
    };
    project.execute(find).unwrap();
    project
}

fn start(project: &Project, index: Index) -> Result<Arc<Job>, String> {
    match project.execute(Command::Index(Box::new(index))) {
        Ok(Reply::Started(job)) => Ok(job),
        Ok(other) => panic!("{other:?}"),
        Err(error) => Err(error.to_string()),
    }
}

fn found(project: &Project, index: Index) -> Arc<Found> {
    match start(project, index).unwrap().wait().end {
        Some(End::Index {
            cancelled: false,
            found,
        }) => found,
        other => panic!("{other:?}"),
    }
}

fn two_threads() -> Index {
    Index {
        pattern: None,
        options: Options::default(),
        threads: 2,
        minutes: None,
    }
}

fn comes_out_first(cell: Cell, foreign: &[f64]) {
    let project = unknown(cell, foreign);
    let found = found(&project, two_threads());
    let best = &found.cells[0];
    let said = (best.cell, best.lattice, best.m, best.zero);
    assert!(
        same_lattice((best.cell, best.lattice), cell, 2.0e-3),
        "{said:?}"
    );
    assert!((best.zero - ZERO).abs() < 0.01, "{said:?}");
    let lines = best.lines.iter();
    let foreign_ones = lines.filter(|line| foreign.iter().any(|at| (line.place - at).abs() < 0.01));
    assert_eq!(foreign_ones.count(), foreign.len());
}

macro_rules! patterns {
    ($($name:ident: $cell:expr, $lattice:ident, $foreign:expr;)*) => { $(
        #[test]
        fn $name() {
            comes_out_first(($cell, Lattice::$lattice), &$foreign);
        }
    )* };
}

patterns! {
    a_cubic_cell: [8.32, 8.32, 8.32, 90.0, 90.0, 90.0], F, [17.3, 25.1];
    a_hexagonal_cell: [6.30, 6.30, 8.84, 90.0, 90.0, 120.0], P, [15.1, 21.7];
    a_trigonal_cell: [4.76, 4.76, 12.99, 90.0, 90.0, 120.0], R, [18.8, 29.4];
    a_tetragonal_cell: [6.60, 6.60, 5.98, 90.0, 90.0, 90.0], I, [15.6, 24.9];
    an_orthorhombic_cell: [8.48, 5.40, 6.96, 90.0, 90.0, 90.0], P, [11.4, 17.7];
    a_monoclinic_cell: [10.81, 8.66, 7.71, 90.0, 102.98, 90.0], P, [7.0, 9.4];
    a_triclinic_cell: [6.54, 9.38, 4.40, 81.5, 104.13, 76.02], P, [8.7, 14.0];
}

const CUBIC: Cell = ([8.32, 8.32, 8.32, 90.0, 90.0, 90.0], Lattice::F);

#[test]
fn a_search_changes_nothing_and_tells_where_it_is() {
    let project = unknown(CUBIC, &[]);
    let before = project.snapshot();
    let job = start(&project, two_threads()).unwrap();
    assert!(!job.wait_beyond(0).stages.is_empty());
    let status = job.wait();
    assert_eq!(status.kind, Kind::Index);
    let last = status.stages.last().unwrap();
    assert!(last.best.unwrap() > 20.0, "{last:?}");
    assert!(Arc::ptr_eq(&project.snapshot(), &before));
    let Some(End::Index { found, .. }) = status.end else {
        panic!("{:?}", status.end);
    };
    assert_eq!(found.doubts(), Vec::<String>::new());
    assert_eq!(found.cells[0].methods.len(), 2);
}

#[test]
fn a_cancelled_search_ends() {
    let project = unknown(CUBIC, &[]);
    let low = Index {
        options: Options {
            systems: vec![System::Triclinic],
            methods: vec![Method::Dichotomy],
            ..Options::default()
        },
        ..two_threads()
    };
    let job = start(&project, low).unwrap();
    project.execute(Command::Cancel { id: job.id() }).unwrap();
    let end = job.wait().end;
    assert!(
        matches!(
            end,
            Some(End::Index {
                cancelled: true,
                ..
            })
        ),
        "{end:?}"
    );
}

#[test]
fn a_search_ends_at_its_time_with_what_it_has() {
    let project = unknown(CUBIC, &[]);
    let short = |minutes: f64| Index {
        minutes: Some(minutes),
        ..two_threads()
    };
    let end = found(&project, short(1e-7));
    assert_eq!(end.ended_after, Some(1e-7));
    assert!(end.doubts()[0].contains("before all was tried"));
    let end = found(&project, short(0.0));
    assert_eq!(end.ended_after, None);
    assert_eq!(end.cells[0].system, System::Cubic);
}

#[test]
fn what_cannot_be_looked_for_is_refused_at_once() {
    let project = unknown(CUBIC, &[]);
    let refused = |index: Index, words: &str| {
        let error = start(&project, index).unwrap_err();
        assert!(error.contains(words), "{error}");
    };
    let other = Index {
        pattern: Some("other".into()),
        ..two_threads()
    };
    refused(other, "there is no pattern other");
    let nowhere = Options {
        systems: Vec::new(),
        ..Options::default()
    };
    let nowhere = Index {
        options: nowhere,
        ..two_threads()
    };
    refused(nowhere, "system");
    let backwards = Index {
        minutes: Some(-1.0),
        ..two_threads()
    };
    refused(backwards, "minutes");
    let edit = PeakEdit::Use {
        peaks: (5..=project.snapshot().peaks("pattern").len()).collect(),
        used: false,
    };
    let pattern = "pattern".into();
    project
        .execute(Command::EditPeaks { pattern, edit })
        .unwrap();
    refused(two_threads(), "the list has 4 in use");
}
