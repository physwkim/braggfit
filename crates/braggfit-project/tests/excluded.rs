//! Regions left out of a pattern have to act as if their points were not in the file.

mod common;
#[path = "../../braggfit-io/tests/support/scratch.rs"]
mod scratch;

use std::path::{Path, PathBuf};
use std::sync::Arc;

use braggfit_engine::Setup;
use braggfit_io::Pattern;
use braggfit_project::{
    Caller, Command, End, FileEnd, Fit, Method, Project, ProjectError, RWP_FACTOR, Reply, Report,
    Sequence, Snapshot, Start,
};

use common::{project, refine, setup, sqrt};

const PATTERN: &str = "pattern";

fn directory(name: &str) -> PathBuf {
    let path = scratch::folder().join(format!("excluded-{name}"));
    let _ = std::fs::remove_dir_all(&path);
    std::fs::create_dir_all(&path).unwrap();
    path
}

/// Counts that are not what the model gives, so that a fit has something to do.
fn measured(setup: &Setup, factor: f64) -> Pattern {
    let data = &setup.data;
    let uneven = |i: usize| 1.0 + 0.03 * (i as f64 * 0.7).sin();
    let intensity = data.intensity.iter().enumerate();
    Pattern {
        intensity: intensity.map(|(i, y)| factor * y * uneven(i)).collect(),
        ..Pattern::clone(data)
    }
}

/// The points from 200 to 350 and point 500, with limits that lie exactly on points and overlap.
fn regions(data: &Pattern) -> Vec<[f64; 2]> {
    let x = &data.two_theta;
    vec![[x[280], x[350]], [x[200], x[300]], [x[500], x[500]]]
}

fn without(data: &Pattern) -> Pattern {
    let keep = |i: usize| !(200..=350).contains(&i) && i != 500;
    let pick = |values: &[f64]| {
        let kept = values.iter().enumerate().filter(|(i, _)| keep(*i));
        kept.map(|(_, value)| *value).collect()
    };
    Pattern {
        two_theta: pick(&data.two_theta),
        intensity: pick(&data.intensity),
        sigma: None,
    }
}

fn write(path: &Path, data: &Pattern) {
    let columns: [&[f64]; 2] = [&data.two_theta, &data.intensity];
    std::fs::write(
        path,
        braggfit_io::table(&["two_theta", "observed"], &columns),
    )
    .unwrap();
}

fn load(path: &Path) -> Command {
    Command::LoadData {
        pattern: PATTERN.into(),
        path: path.to_owned(),
        layout: None,
        frame: None,
        min: None,
        max: None,
        time_of_flight: None,
    }
}

fn exclude(regions: Vec<[f64; 2]>) -> Command {
    Command::SetExcluded {
        pattern: PATTERN.into(),
        regions,
    }
}

fn used(snapshot: &Snapshot) -> &Arc<Pattern> {
    &snapshot.experiment.patterns[0].setup.data
}

fn result(project: &Project) -> (Report, Option<Fit>, Arc<Snapshot>, Vec<f64>) {
    let End::Refined { outcome, committed } = refine(project, Method::Rietveld) else {
        panic!("not refined");
    };
    let state = Report::from(&*outcome);
    let snapshot = committed.unwrap_or_else(|| panic!("{state:?}"));
    (
        state,
        snapshot.fit.as_deref().cloned(),
        snapshot,
        outcome.patterns[0].calculated.clone(),
    )
}

fn same(one: &Project, other: &Project) {
    let (one, other) = (result(one), result(other));
    assert_eq!(one.0, other.0);
    assert_eq!(one.1, other.1);
    assert_eq!(one.2.params, other.2.params);
    assert_eq!(one.3, other.3);
}

#[test]
fn a_region_acts_as_if_its_points_were_not_in_the_file() {
    let directory = directory("same");
    let all = measured(&setup(50), 1.3);
    let (whole, cut) = (directory.join("whole.xy"), directory.join("cut.xy"));
    write(&whole, &all);
    write(&cut, &without(&all));

    let marked = project(50);
    let commands = vec![sqrt(), load(&whole), exclude(regions(&all))];
    marked.change(Caller::default(), commands).unwrap();
    let removed = project(50);
    let commands = vec![sqrt(), load(&cut)];
    removed.change(Caller::default(), commands).unwrap();

    let now = marked.snapshot();
    assert_eq!(**used(&now), without(&all));
    assert_eq!(**now.measured(PATTERN).unwrap(), all);
    same(&marked, &removed);
    assert_eq!(**marked.snapshot().measured(PATTERN).unwrap(), all);

    // The other order, and a region that is there from the start.
    let earlier = project(50);
    let commands = vec![sqrt(), exclude(regions(&all)), load(&whole)];
    earlier.change(Caller::default(), commands).unwrap();
    assert_eq!(**used(&earlier.snapshot()), without(&all));

    let with = |data| Setup {
        data: Arc::new(data),
        weighting: Some(braggfit_engine::Weighting::Sqrt),
        ..setup(50)
    };
    let regions = [(PATTERN.to_owned(), regions(&all))].into();
    let from_start = Project::excluding(with(all.clone()), regions).unwrap();
    let without = Project::new(with(without(&all))).unwrap();
    assert_eq!(from_start.snapshot().params, without.snapshot().params);
    for project in [&from_start, &without] {
        for name in ["g/scale", "pattern/background/0"] {
            let (min, max) = (None, None);
            let state = braggfit_engine::State::Free { min, max };
            let name = name.into();
            project.execute(Command::SetState { name, state }).unwrap();
        }
    }
    same(&from_start, &without);
}

#[test]
fn regions_are_undone_and_saved_and_go_along_with_an_import() {
    let project = project(50);
    project.execute(sqrt()).unwrap();
    let before = project.snapshot();
    let all = Arc::clone(used(&before));
    let regions = regions(&all);
    project.execute(exclude(regions.clone())).unwrap();
    let marked = project.snapshot();
    assert_eq!(used(&marked).two_theta.len(), all.two_theta.len() - 152);
    assert_eq!(marked.excluded(PATTERN), regions);
    assert_eq!(marked.params, before.params);

    let revision = before.revision;
    project.execute(Command::Restore { revision }).unwrap();
    let undone = project.snapshot();
    assert!(undone.excluded(PATTERN).is_empty());
    assert!(Arc::ptr_eq(used(&undone), &all));

    let revision = marked.revision;
    project.execute(Command::Restore { revision }).unwrap();
    let path = directory("saved").join("p.json");
    project
        .execute(Command::Save { path: path.clone() })
        .unwrap();
    let opened = Project::open(&path).unwrap();
    let Reply::History(history) = opened.execute(Command::History).unwrap() else {
        panic!();
    };
    let regions_then: Vec<usize> = history.iter().map(|s| s.excluded(PATTERN).len()).collect();
    assert_eq!(regions_then, [0, 0, 0, 0, 3, 0, 3]);
    assert!(history.iter().all(|s| s.measured(PATTERN) == Some(&all)));
    assert_eq!(used(&opened.snapshot()), used(&marked));

    let other = common::project(50);
    let from = "a.pcr".into();
    other.import(Caller::default(), from, &project).unwrap();
    assert_eq!(other.snapshot().excluded(PATTERN), regions);
    assert_eq!(other.snapshot().measured(PATTERN), Some(&all));
    same(&project, &opened);

    project.execute(exclude(Vec::new())).unwrap();
    assert!(Arc::ptr_eq(used(&project.snapshot()), &all));
}

#[test]
fn a_region_that_cannot_be_is_refused() {
    let project = project(50);
    let directory = directory("refused");
    let x = used(&project.snapshot()).two_theta.clone();
    let last = x[x.len() - 1];
    let refused = |command: Command, reason: &str| {
        let before = project.snapshot();
        let error = project.execute(command).unwrap_err();
        assert!(matches!(error, ProjectError::Engine(_)), "{error:?}");
        assert!(error.to_string().contains(reason), "{error}");
        assert!(Arc::ptr_eq(&before, &project.snapshot()));
    };
    refused(exclude(vec![[20.0, 19.0]]), "reversed");
    refused(exclude(vec![[f64::NAN, 19.0]]), "no end");
    refused(exclude(vec![[20.0, f64::INFINITY]]), "no end");
    refused(exclude(vec![[0.0, 30.0], [30.0, 180.0]]), "leave no data");
    refused(exclude(vec![[x[1], last]]), "leave no data");
    let unknown = Command::SetExcluded {
        pattern: "other".into(),
        regions: Vec::new(),
    };
    refused(unknown, "no pattern is named other");

    // Two points are what other commands ask for too.
    project.execute(exclude(vec![[x[2], last]])).unwrap();
    let inside = directory.join("inside.xy");
    write(
        &inside,
        &used(&common::project(5).snapshot()).window(20.0, 25.0),
    );
    refused(load(&inside), "leave no data");
}

#[test]
fn a_region_inside_the_pattern_and_the_background_filter_refuse_each_other() {
    let filter = |filter| Command::SetBackground {
        pattern: PATTERN.into(),
        terms: 2,
        parts: Vec::new(),
        filter,
        least: None,
    };
    let refused = |project: &Project, command| {
        let before = project.snapshot().revision;
        let error = project.execute(command).unwrap_err().to_string();
        for part in ["turn the filter off", "exclude only at the ends"] {
            assert!(error.contains(part), "{error}");
        }
        assert_eq!(project.snapshot().revision, before);
    };
    let x = setup(50).data.two_theta.clone();
    let inside = || exclude(vec![[x[500], x[500]]]);
    let ends = || exclude(vec![[0.0, x[9]], [x[1990], 180.0]]);

    let first = project(50);
    first.execute(filter(Some(51))).unwrap();
    refused(&first, inside());
    first.execute(ends()).unwrap();
    first.execute(filter(None)).unwrap();
    first.execute(inside()).unwrap();

    let second = project(50);
    second.execute(inside()).unwrap();
    refused(&second, filter(Some(51)));
    second.execute(ends()).unwrap();
    second.execute(filter(Some(51))).unwrap();
}

#[test]
fn a_sequence_leaves_the_regions_out_of_every_file() {
    let directory = directory("sequence");
    let [marked, removed] = [project(50), project(50)];
    let all = Pattern::clone(used(&marked.snapshot()));
    let mut files: [Vec<PathBuf>; 2] = Default::default();
    for (index, factor) in [1.0, 1.1, 1.2].into_iter().enumerate() {
        let data = measured(&setup(50), factor);
        for (kind, data) in [("whole", data.clone()), ("cut", without(&data))] {
            let path = directory.join(format!("{index}-{kind}.xy"));
            write(&path, &data);
            files[usize::from(kind == "cut")].push(path);
        }
    }
    let commands = vec![sqrt(), exclude(regions(&all))];
    marked.change(Caller::default(), commands).unwrap();
    let commands = vec![sqrt(), load(&files[1][0])];
    removed.change(Caller::default(), commands).unwrap();

    let run = |project: &Project, files: &[PathBuf]| {
        let sequence = Sequence {
            method: Method::Rietveld,
            pattern: None,
            files: files.to_vec(),
            others: Vec::new(),
            frames: None,
            start: Start::Last,
            rwp_factor: RWP_FACTOR,
            x_axis: None,
            table: None,
            cycles: false,
        };
        let started = project.execute(Command::Sequence(sequence)).unwrap();
        let files = started.job().unwrap().wait().files;
        let fits = files.into_iter().map(|file| match &file.end {
            FileEnd::Accepted(fit) => (fit.report.clone(), fit.params().clone()),
            other => panic!("{other:?}"),
        });
        fits.collect::<Vec<_>>()
    };
    let (marked, removed) = (run(&marked, &files[0]), run(&removed, &files[1]));
    assert_eq!(marked.len(), 3);
    assert_eq!(marked, removed);
}
