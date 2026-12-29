//! The list of peaks of a pattern: found, changed by hand, kept with its fit and its file.

mod common;
#[path = "../../braggfit-io/tests/support/scratch.rs"]
mod scratch;

use std::path::PathBuf;

use braggfit_engine::{Experiment, State, TermSpec};
use braggfit_index::Search;
use braggfit_project::axis::Places;
use braggfit_project::peaks::{Filter, Listed, PeakEdit, Smoothing, spacings};
use braggfit_project::{Caller, Command, Method, Origin, Project};

use common::{refine, setup, sqrt};

fn find(project: &Project) {
    let search = Search::default();
    change(
        project,
        Command::FindPeaks {
            pattern: "pattern".into(),
            search,
        },
    )
    .unwrap();
}

fn change(project: &Project, command: Command) -> Result<(), String> {
    project
        .execute(command)
        .map(drop)
        .map_err(|error| error.to_string())
}

fn edit(project: &Project, edit: PeakEdit) -> Result<(), String> {
    change(
        project,
        Command::EditPeaks {
            pattern: "pattern".into(),
            edit,
        },
    )
}

fn listed(project: &Project) -> Vec<Listed> {
    project.snapshot().peaks("pattern").to_vec()
}

fn places(project: &Project) -> Vec<f64> {
    listed(project).iter().map(|own| own.peak.at).collect()
}

fn path(name: &str) -> PathBuf {
    let path = scratch::folder().join(format!("peaks-{name}"));
    let _ = std::fs::remove_file(&path);
    path
}

#[test]
fn a_list_is_found_changed_and_taken_back() {
    let project = Project::new(setup(5)).unwrap();
    find(&project);
    let first = listed(&project);
    assert!(first.len() > 5, "{first:?}");
    assert!(first.windows(2).all(|two| two[0].peak.at < two[1].peak.at));
    assert!(first.iter().all(|own| own.used && !own.by_hand));

    edit(
        &project,
        PeakEdit::Use {
            peaks: vec![2, 3],
            used: false,
        },
    )
    .unwrap();
    assert!(!listed(&project)[1].used && !listed(&project)[2].used && listed(&project)[3].used);
    edit(&project, PeakEdit::Remove { peaks: vec![1, 4] }).unwrap();
    assert_eq!(listed(&project).len(), first.len() - 2);
    edit(
        &project,
        PeakEdit::Add {
            places: vec![first[0].peak.at + 0.01],
        },
    )
    .unwrap();
    let again = listed(&project);
    assert_eq!(again.len(), first.len() - 1);
    assert!((again[0].peak.at - first[0].peak.at).abs() < 2.0e-3);
    assert!(again[0].used && !again[1].used && !again[2].used);

    let moved = again[0].peak.at + 0.05;
    edit(&project, PeakEdit::Place { peak: 1, at: moved }).unwrap();
    assert!(listed(&project)[0].by_hand && places(&project)[0] == moved);
    edit(&project, PeakEdit::Fit).unwrap();
    assert!(!listed(&project)[0].by_hand);
    assert!((places(&project)[0] - first[0].peak.at).abs() < 2.0e-3);
    assert!(!listed(&project)[1].used);

    let within = |peaks: &[usize], within| PeakEdit::Within {
        peaks: peaks.to_vec(),
        within,
    };
    assert!(edit(&project, within(&[1], Some(0.0))).is_err());
    edit(&project, within(&[1, 2], Some(0.004))).unwrap();
    edit(&project, within(&[2], None)).unwrap();
    edit(&project, PeakEdit::Fit).unwrap();
    let given: Vec<_> = listed(&project).iter().map(|own| own.within).collect();
    assert_eq!(&given[..2], [Some(0.004), None]);

    edit(&project, PeakEdit::Clear).unwrap();
    assert!(listed(&project).is_empty());
    project.execute(Command::Undo).unwrap();
    assert_eq!(listed(&project).len(), first.len() - 1);
}

#[test]
fn the_list_does_not_depend_on_the_threads_of_the_caller() {
    let made = [1, 32].map(|threads| {
        let project = Project::new(setup(5)).unwrap();
        let caller = Caller {
            threads,
            ..Caller::default()
        };
        let pattern = || "pattern".to_owned();
        let commands = vec![
            Command::FindPeaks {
                pattern: pattern(),
                search: Search::default(),
            },
            Command::EditPeaks {
                pattern: pattern(),
                edit: PeakEdit::Fit,
            },
        ];
        project.change(caller, commands).unwrap();
        listed(&project)
    });
    assert!(made[0].len() > 5);
    assert_eq!(made[0], made[1]);
}

#[test]
fn a_search_of_a_range_leaves_the_peaks_outside() {
    let project = Project::new(setup(5)).unwrap();
    find(&project);
    let all = places(&project);
    let middle = 0.5 * (all[2] + all[3]);
    edit(
        &project,
        PeakEdit::Use {
            peaks: vec![1],
            used: false,
        },
    )
    .unwrap();
    let search = Search {
        from: Some(middle),
        ..Search::default()
    };
    change(
        &project,
        Command::FindPeaks {
            pattern: "pattern".into(),
            search,
        },
    )
    .unwrap();
    let now = listed(&project);
    assert!(now.len() > 10 && now[3..].iter().all(|own| own.used));
    assert!(!now[0].used && places(&project)[..3] == all[..3]);
}

#[test]
fn what_cannot_be_changed_is_refused_in_words() {
    let project = Project::new(setup(5)).unwrap();
    let refused = |own| edit(&project, own).unwrap_err();
    assert!(refused(PeakEdit::Fit).contains("no peaks to fit"));
    assert!(refused(PeakEdit::Add { places: vec![] }).contains("no place is given"));
    assert!(
        refused(PeakEdit::Add {
            places: vec![200.0]
        })
        .contains("not among the data")
    );
    assert!(refused(PeakEdit::Remove { peaks: vec![1] }).contains("no peak 1 in a list of 0"));
    find(&project);
    let two = places(&project)[1];
    assert!(refused(PeakEdit::Remove { peaks: vec![] }).contains("no peak is named"));
    assert!(refused(PeakEdit::Place { peak: 1, at: two }).contains("already"));
    assert!(refused(PeakEdit::Place { peak: 0, at: two }).contains("no peak 0"));
    let search = Search::default();
    let other = Command::FindPeaks {
        pattern: "other".into(),
        search,
    };
    assert!(
        change(&project, other)
            .unwrap_err()
            .contains("no pattern is named other")
    );
}

#[test]
fn a_fit_and_its_uncertainties_stay_with_a_list() {
    for (method, name) in [(Method::Rietveld, "r"), (Method::LeBail, "l")] {
        let project = common::project(20);
        project.execute(sqrt()).unwrap();
        if method == Method::LeBail {
            let (name, state) = ("g/scale".into(), State::Fixed);
            project.execute(Command::SetState { name, state }).unwrap();
        }
        let end = refine(&project, method);
        let fitted = project.snapshot();
        assert!(matches!(fitted.origin, Origin::Refined { .. }), "{end:?}");
        find(&project);
        edit(
            &project,
            PeakEdit::Use {
                peaks: vec![1],
                used: false,
            },
        )
        .unwrap();
        let now = project.snapshot();
        assert_eq!(now.fit, fitted.fit);
        assert_eq!(now.refined(), fitted.refined());
        assert!(now.refined().is_some());
        for end in ["h5", "json"] {
            let path = path(&format!("{name}.{end}"));
            project
                .execute(Command::Save { path: path.clone() })
                .unwrap();
            let read = Project::open(&path).unwrap().snapshot();
            assert_eq!(read.refined(), now.refined());
            assert_eq!(read.peaks("pattern"), now.peaks("pattern"));
        }
        // A change of the model takes the fit away and leaves the list.
        let name = "g/scale".into();
        project.execute(Command::Set { name, value: 3.0 }).unwrap();
        let changed = project.snapshot();
        assert!(changed.refined().is_none() && changed.fit.is_none());
        assert_eq!(changed.peaks("pattern"), now.peaks("pattern"));
    }
}

#[test]
fn peaks_of_points_that_are_left_out_go_with_them() {
    let project = Project::new(setup(5)).unwrap();
    find(&project);
    let all = places(&project);
    let regions = vec![[all[1] - 0.02, all[1] + 0.02]];
    let pattern = "pattern".to_owned();
    change(&project, Command::SetExcluded { pattern, regions }).unwrap();
    assert!(!places(&project).contains(&all[1]));
    assert!(places(&project).contains(&all[0]));
    project.execute(Command::Undo).unwrap();
    assert_eq!(places(&project), all);
}

#[test]
fn a_place_has_a_spacing() {
    let project = Project::new(setup(5)).unwrap();
    project
        .execute(Command::Set {
            name: "pattern/zero".into(),
            value: 0.1,
        })
        .unwrap();
    find(&project);
    let snapshot = project.snapshot();
    let at = snapshot.peaks("pattern")[0].peak.at;
    let d = spacings(&snapshot, "pattern")[0].unwrap();
    let bragg = 0.5 / (0.5 * (at - 0.1)).to_radians().sin();
    assert!((d - bragg).abs() < 1.0e-9, "{d} {bragg}");
}

/// Twice the angle of Bragg's law for a spacing of 2 Å.
fn bragg(wavelength: f64) -> f64 {
    2.0 * (0.25 * wavelength).asin().to_degrees()
}

fn place(project: &Project) -> f64 {
    let now = project.snapshot();
    let pattern = &now.experiment.patterns[0].name;
    let places = Places::of(&now.experiment, &now.params, pattern).unwrap();
    places.place(2.0)
}

#[test]
fn the_only_pattern_keeps_its_shift_under_a_name_of_its_own() {
    let mut experiment = Experiment::from(setup(5));
    experiment.patterns[0].name = "lab6".into();
    let project = Project::new(experiment).unwrap();
    let zero = Command::Set {
        name: "pattern/zero".into(),
        value: 0.1,
    };
    change(&project, zero).unwrap();
    assert!((place(&project) - bragg(1.0) - 0.1).abs() < 1.0e-9);
}

#[test]
fn places_are_at_the_wavelength_of_now() {
    let project = Project::new(setup(5)).unwrap();
    let terms = Command::SetTerms {
        pattern: "pattern".into(),
        terms: vec![TermSpec::Wavelength],
    };
    change(&project, terms).unwrap();
    let longer = Command::Set {
        name: "pattern/wavelength".into(),
        value: 1.02,
    };
    change(&project, longer).unwrap();
    assert!((place(&project) - bragg(1.02)).abs() < 1.0e-9);
}

#[test]
fn a_file_tells_how_the_counts_were_smoothed_for_a_search() {
    let project = Project::new(setup(5)).unwrap();
    let find = Command::FindPeaks {
        pattern: "pattern".into(),
        search: Search {
            smoothing: Some(Smoothing {
                by: Filter::Fourier,
                points: 4,
            }),
            ..Search::default()
        },
    };
    project.execute(find.clone()).unwrap();
    let path = path("smoothed.json");
    let save = Command::Save { path: path.clone() };
    project.execute(save).unwrap();
    let read = Project::open(&path).unwrap().snapshot();
    assert_eq!(read.origin, Origin::Changed(find));
}
