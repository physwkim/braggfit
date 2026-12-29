//! The propagation vector of the peaks that the phases leave over.

#[path = "../../braggfit-index/tests/support/pattern.rs"]
mod pattern;

use std::sync::Arc;

use braggfit_engine::{Line, Radiation, Sampling, Setup, Weighting};
use braggfit_io::Pattern;
use braggfit_project::compare::Trial;
use braggfit_project::index::{Lattice, System};
use braggfit_project::peaks::Search;
use braggfit_project::waves::{Found, Kind as Vector, Options};
use braggfit_project::zone::Zone;
use braggfit_project::{AddCell, Command, End, Kind, Project, Reply, Waves};

const CELL: [f64; 6] = [5.6, 5.6, 7.4, 90.0, 90.0, 90.0];
const ZERO: f64 = 0.04;

fn satellites(k: [f64; 3]) -> Vec<f64> {
    let mut places = Vec::new();
    for n in 0..5 * 5 * 5 {
        let hkl = [n / 25, n / 5 % 5, n % 5].map(|x| f64::from(x - 2));
        for sign in [1.0, -1.0] {
            let own: [f64; 3] = std::array::from_fn(|i| hkl[i] + sign * k[i]);
            let q = (0..3).map(|i| (own[i] / CELL[i]).powi(2)).sum::<f64>();
            places.push(2.0 * (0.5 * q.sqrt()).asin().to_degrees() + ZERO);
        }
    }
    places.sort_by(f64::total_cmp);
    places.dedup_by(|b, a| *b - *a < 1.0e-6);
    places.retain(|at| *at < 24.0);
    places
}

/// With the peaks found and, if wanted, the phase that has the cell.
fn measured(foreign: &[f64], phase: bool) -> Project {
    let two_theta: Vec<f64> = (0..8_000).map(|i| 3.0 + 0.005 * f64::from(i)).collect();
    let setup = Setup {
        data: Arc::new(Pattern {
            intensity: pattern::counts(&two_theta, CELL, |_| true, ZERO, foreign),
            two_theta,
            sigma: None,
        }),
        sampling: Sampling::Point,
        weighting: Some(Weighting::Sqrt),
        lines: vec![Line::sharp(1.0)],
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
    };
    let project = Project::new(setup).unwrap();
    let find = Command::FindPeaks {
        pattern: "pattern".into(),
        search: Search::default(),
    };
    project.execute(find).unwrap();
    if phase {
        let add = AddCell {
            name: "magnet".into(),
            cell: Trial {
                system: System::Tetragonal,
                lattice: Lattice::P,
                cell: CELL,
                zero: ZERO,
            },
            group: None,
            pattern: None,
        };
        project.execute(Command::AddCell(Box::new(add))).unwrap();
    }
    project
}

fn refused(project: &Project, waves: Waves) -> String {
    let error = project.execute(Command::Waves(Box::new(waves)));
    error.unwrap_err().to_string()
}

fn found(project: &Project, waves: Waves) -> Arc<Found> {
    let Reply::Started(job) = project.execute(Command::Waves(Box::new(waves))).unwrap() else {
        panic!("a job");
    };
    let status = job.wait();
    assert_eq!(status.kind, Kind::Waves);
    match status.end {
        Some(End::Waves {
            cancelled: false,
            found,
        }) => found,
        other => panic!("{other:?}"),
    }
}

fn two_threads() -> Waves {
    Waves {
        threads: 2,
        ..Waves::default()
    }
}

#[test]
fn the_peaks_that_no_phase_explains_give_the_vector() {
    let k = [0.0, 0.0, 0.2873];
    let places = satellites(k);
    let project = measured(&places, true);
    let before = project.snapshot().revision;
    let found = found(&project, two_threads());
    let best = &found.solutions[0];
    let wave = &best.waves[0];
    assert_eq!((wave.kind, wave.form.as_str()), (Vector::Line, "(0, 0, u)"));
    let esd = wave.esd.unwrap()[2];
    assert!((wave.k[2] - k[2]).abs() < 4.0 * esd && esd < 1.0e-3);
    assert!(found.known >= 5, "{found:?}");
    assert!(found.extra.len() >= 8 && found.extra.len() <= places.len());
    assert_eq!(best.explained, found.extra.len());
    assert_eq!(found.doubts(), Vec::<String>::new());
    assert_eq!(project.snapshot().revision, before);
}

#[test]
fn peaks_at_fractions_give_the_supercell() {
    let places = satellites([0.5, 0.0, 0.25]);
    let project = measured(&places, true);
    let up_to = |most| Waves {
        supercell: Some(most),
        ..two_threads()
    };
    let found = found(&project, up_to([4, 4, 4]));
    let best = &found.supercells.as_ref().unwrap()[0];
    let mut both = vec![best.times];
    both.extend(&best.alike);
    both.sort_unstable();
    // a and b cannot be told apart in a tetragonal cell.
    assert_eq!(both, [[1, 2, 4], [2, 1, 4]], "{found:?}");
    assert_eq!(best.explained, found.extra.len());
    assert!((best.cell[2] - 4.0 * CELL[2]).abs() < 1.0e-9);
    let told = found.doubts();
    assert!(
        told.len() == 1 && told[0].contains("do not tell"),
        "{told:?}"
    );
    let all = refused(&project, up_to([4, 13, 4]));
    assert!(all.contains("1 to 12"), "{all}");
}

#[test]
fn a_cell_that_is_a_little_off_is_let_move_with_its_multiple() {
    let project = measured(&satellites([0.5, 0.0, 0.25]), true);
    for (name, value) in [("magnet/a", CELL[0] + 0.05), ("magnet/c", CELL[2] - 0.06)] {
        let name = name.into();
        project.execute(Command::Set { name, value }).unwrap();
    }
    let up_to = |within: Option<[f64; 6]>| Waves {
        supercell: Some([4, 4, 4]),
        cell_within: within,
        all: true,
        options: Options {
            impurities: Some(0),
            ..Options::default()
        },
        ..two_threads()
    };
    let fixed = found(&project, up_to(None));
    let edges = Waves::within(&[0.1]).unwrap();
    let free = found(&project, up_to(Some(edges)));
    let best = |found: &Found| found.supercells.as_ref().unwrap()[0].clone();
    let (fixed, own) = (best(&fixed), best(&free));
    assert!(own.explained > fixed.explained && own.merit > 3.0 * fixed.merit);
    let mut both = vec![own.times];
    both.extend(&own.alike);
    assert!(both.contains(&[2, 1, 4]), "{both:?}");
    for ((edge, times), wanted) in own.cell.iter().zip(own.times).zip(CELL) {
        let one = edge / f64::from(times);
        assert!((one - wanted).abs() < 0.004, "{:?}", own.cell);
    }
    let around = free.around.unwrap();
    assert_eq!((around.free, around.at_limit), (2, false));
    let near = Waves::within(&[0.01]).unwrap();
    let doubts = found(&project, up_to(Some(near))).doubts();
    assert!(doubts.iter().any(|own| own.contains("at the limit")));

    let vector = Waves {
        supercell: None,
        ..up_to(Some(edges))
    };
    assert!(refused(&project, vector).contains("only the search for a supercell"));
    let far = refused(&project, up_to(Some([-0.1, 0.0, 0.0, 0.0, 0.0, 0.0])));
    assert!(far.contains("0 to 5"), "{far}");
    assert!(Waves::within(&[0.1; 3]).unwrap_err().contains("or six"));
}

#[test]
fn a_value_that_was_set_moves_the_cell_of_the_search() {
    let project = measured(&satellites([0.0, 0.0, 0.2873]), true);
    let known = found(&project, two_threads()).known;
    let set = |value| {
        let name = "magnet/a".into();
        project.execute(Command::Set { name, value }).unwrap();
        found(&project, two_threads()).known
    };
    assert!(set(5.9) < known);
    assert_eq!(set(CELL[0]), known);
}

#[test]
fn what_cannot_be_looked_for_is_refused_with_the_reason() {
    let places = satellites([0.5, 0.5, 0.0]);
    let bare = refused(&measured(&places, false), two_threads());
    assert!(bare.contains("needs a phase"), "{bare}");
    let project = measured(&[], true);
    let none = refused(&project, two_threads());
    assert!(none.contains("at reflections of the phases"), "{none}");
    let other = Waves {
        phase: Some("other".into()),
        ..two_threads()
    };
    let other = refused(&project, other);
    assert!(other.contains("no phase other"), "{other}");
    let none = Waves {
        lines: 0,
        ..two_threads()
    };
    assert!(refused(&project, none).contains("from 1 to 64"));
}

#[test]
fn a_few_peaks_leave_a_doubt() {
    let places = satellites([0.137, 0.291, 0.223]);
    let project = measured(&places[..3], true);
    let found = found(&project, two_threads());
    assert!(!found.doubts().is_empty(), "{found:?}");
}

#[test]
fn the_zone_marks_the_vectors_of_the_phase_and_others_once() {
    let project = measured(&[], true);
    let snapshot = project.snapshot();
    let name = &snapshot.experiment.patterns[0].setup.phases[0].name;
    let zone = Zone::of(&snapshot, None, &[]).unwrap();
    assert_eq!(&zone.phase, name);
    assert!(zone.marks.is_empty());
    let half = [0.0, 0.0, 0.5];
    let given = Zone::of(&snapshot, Some(name), &[half, half, [0.5, 0.0, 0.0]]).unwrap();
    assert_eq!(given.marks.len(), 2);
    assert_eq!(given.shape, zone.shape);
    for line in &given.shape.lines {
        assert_eq!(given.ends(line).len(), 2);
    }
    let refused = Zone::of(&snapshot, Some("other"), &[]).unwrap_err();
    assert!(refused.contains("no phase other"), "{refused}");
    let refused = Zone::of(&snapshot, None, &[[f64::NAN, 0.0, 0.0]]).unwrap_err();
    assert!(refused.contains("three numbers"), "{refused}");
}
