//! A Le Bail fit of a project whose other patterns have no lines.

mod common;
#[path = "../../braggfit-io/tests/support/scratch.rs"]
mod scratch;

use std::path::PathBuf;
use std::sync::Arc;

use braggfit_engine::{
    Experiment, Formula, IntensityFormat, ListFile, Member, Outcome, Quantity, Restraint, State,
    Status, Weighting,
};
use braggfit_project::notes::sorted;
use braggfit_project::{Command, End, Method, Project, RWP_FACTOR, Sequence, Start};

use common::{refine, setup, sqrt};

const FREE: State = State::Free {
    min: None,
    max: None,
};

fn set(project: &Project, name: &str, value: f64) {
    let name = name.into();
    project.execute(Command::Set { name, value }).unwrap();
}

fn free(project: &Project, name: &str) {
    let (name, state) = (name.into(), FREE);
    project.execute(Command::SetState { name, state }).unwrap();
}

fn member(name: &str) -> Member {
    let mut setup = setup(50);
    setup.weighting = Some(Weighting::Sqrt);
    Member {
        name: name.into(),
        weight: 1.0,
        setup,
    }
}

fn list(name: &str) -> PathBuf {
    let path = scratch::folder().join(format!("beside-lines-{name}.hkl"));
    let lines = (1..5).flat_map(|h| (1..4).map(move |k| format!("{h} {k} 1 {} 1\n", h * k)));
    std::fs::write(&path, lines.collect::<String>()).unwrap();
    path
}

fn wrong(project: &Project, own: &str) {
    set(project, &format!("{own}/zero"), 0.01);
    free(project, &format!("{own}/zero"));
    free(project, "g/a");
}

/// A list and a pattern, whose zero, background and cell are free.
fn both(test: &str) -> Project {
    let experiment = Experiment {
        patterns: vec![member("crystal"), member("angles")],
        restraints: Vec::new(),
        restraints_by_chi2: false,
        bodies: Vec::new(),
    };
    let project = Project::new(experiment).unwrap();
    let load = Command::LoadIntensityList {
        pattern: "crystal".into(),
        path: list(test),
        list: ListFile::new(IntensityFormat::Columns),
        wavelength: None,
    };
    project.execute(load).unwrap();
    free(&project, "crystal/g/scale");
    free(&project, "angles/background/0");
    wrong(&project, "angles");
    project
}

fn fitted(project: &Project) -> Arc<Outcome> {
    match refine(project, Method::LeBail) {
        End::Refined { outcome, .. } => outcome,
        end => panic!("{end:?}"),
    }
}

#[test]
fn a_list_beside_a_pattern_is_left_out() {
    let project = both("left-out");
    let alone = common::project(50);
    alone.execute(sqrt()).unwrap();
    wrong(&alone, "pattern");
    let before = project.snapshot();
    let (whole, alone) = (fitted(&project), fitted(&alone));
    assert_eq!(whole.status, Status::Converged);

    let names: Vec<&str> = whole.patterns.iter().map(|own| &*own.name).collect();
    assert_eq!(names, ["angles"]);
    assert_eq!(whole.patterns[0].extracted, alone.patterns[0].extracted);
    for (name, own) in [
        ("angles/zero", "pattern/zero"),
        ("angles/background/0", "pattern/background/0"),
        ("g/a", "g/a"),
    ] {
        let of = |outcome: &Outcome, name: &str| {
            let value = outcome.values.iter().find(|value| value.name == name);
            value.map(|value| (value.value, value.esd)).unwrap()
        };
        assert_eq!(of(&whole, name), of(&alone, own), "{name}");
    }
    let covariance = |own: &Outcome| own.covariance.clone().unwrap();
    assert!(covariance(&whole).names().contains(&"angles/zero".into()));
    assert_eq!(covariance(&whole).matrix(), covariance(&alone).matrix());

    let after = project.snapshot();
    assert!(after.params.keys().eq(before.params.keys()));
    assert_eq!(
        after.params["crystal/g/scale"].value,
        before.params["crystal/g/scale"].value
    );
    assert!(after.params["angles/zero"].value.abs() < 1.0e-3);

    // Told, but nothing is wrong.
    let (wrong, notes) = sorted(&whole.warnings, &after.experiment);
    let told = "crystal is left out of the Le Bail fit: a list of intensities has no lines to take \
                intensities from";
    assert!(notes.contains(&told.into()), "{notes:?}");
    assert_eq!(wrong, sorted(&alone.warnings, &after.experiment).0);
}

#[test]
fn sums_of_what_has_lines_hold_and_keep_their_names() {
    let project = both("held");
    let sum = |name: &str, target| Restraint {
        quantity: Quantity::Sum(vec![(1.0, name.into())]),
        target,
        sigma: 1.0e-9,
    };
    let zero = sum("angles/zero", 0.02);
    let all = vec![sum("crystal/g/scale", 5.0), zero.clone()];
    project.execute(Command::SetRestraints(all)).unwrap();
    let outcome = fitted(&project);
    let [held] = outcome.restraints.as_slice() else {
        panic!("{:?}", outcome.restraints);
    };
    assert_eq!(held.restraint, zero);
    let found = project.snapshot().params["angles/zero"].value;
    assert!((found - 0.02).abs() < 1.0e-4, "{found}");
}

#[test]
fn a_fit_that_left_out_a_list_is_saved_and_undone() {
    let project = both("saved");
    let before = project.snapshot();
    fitted(&project);
    let after = project.snapshot();
    let path = scratch::folder().join("beside-lines.h5");
    let _ = std::fs::remove_file(&path);
    let save = Command::Save { path: path.clone() };
    project.execute(save).unwrap();
    let read = Project::open(&path).unwrap().snapshot();
    assert_eq!(read.params, after.params);
    let counts = |own: &braggfit_project::Snapshot| -> Vec<usize> {
        let fit = own.fit.as_ref().unwrap();
        fit.extracted.iter().map(Vec::len).collect()
    };
    let made = counts(&after);
    assert!(made.len() == 2 && made[0] == 0 && made[1] > 0, "{made:?}");
    assert_eq!(counts(&read), made);
    project.execute(Command::Undo).unwrap();
    assert_eq!(project.snapshot().params, before.params);
}

#[test]
fn what_follows_the_list_is_held_and_what_follows_the_fit_moves() {
    let tied = |test: &str, name: &str, formula: &str| {
        let project = both(test);
        let (name, state) = (name.into(), State::Tied(Formula::parse(formula).unwrap()));
        project.execute(Command::SetState { name, state }).unwrap();
        let outcome = fitted(&project);
        (project.snapshot().params.clone(), outcome)
    };
    let (params, _) = tied("follows", "crystal/g/scale", "{angles/zero} + 5");
    let follows = params["crystal/g/scale"].value - params["angles/zero"].value;
    assert!((follows - 5.0).abs() < 1.0e-12, "{follows}");

    let (_, outcome) = tied("held", "angles/background/1", "2 * {crystal/g/scale}");
    let told = "held, as the pattern that has what they follow is left out: angles/background/1";
    assert!(
        outcome.warnings.contains(&told.into()),
        "{:?}",
        outcome.warnings
    );
}

#[test]
fn a_step_of_a_fit_that_leaves_out_a_list_has_every_pattern() {
    let project = both("steps");
    let started = project.execute(Command::Refine {
        method: Method::LeBail,
    });
    let started = started.unwrap();
    let job = started.job().unwrap();
    job.watch();
    let _ = job.wait();
    for reached in job.cycles(0) {
        let before = project.snapshot();
        assert!(reached.values.params.keys().eq(before.params.keys()));
        let patterns = reached.calculated().unwrap();
        assert_eq!((patterns.len(), patterns[0].calculated.len()), (2, 12));
    }
    assert!(!job.cycles(0).is_empty());
}

#[test]
fn a_sequence_leaves_out_the_list_but_not_its_own_files() {
    let project = both("sequence");
    let data = &project.snapshot().experiment.patterns[1].setup.data;
    let points = data.two_theta.iter().zip(&data.intensity);
    let text: String = points
        .map(|(x, y)| format!("{x} {y} {}\n", y.sqrt()))
        .collect();
    let folder = scratch::folder();
    let (file, table) = (
        folder.join("beside-lines.xye"),
        folder.join("beside-lines.csv"),
    );
    std::fs::write(&file, text).unwrap();
    let _ = std::fs::remove_file(&table);
    let of = |pattern: &str| Sequence {
        method: Method::LeBail,
        pattern: Some(pattern.into()),
        files: vec![file.clone()],
        others: Vec::new(),
        frames: None,
        start: Start::Last,
        rwp_factor: RWP_FACTOR,
        x_axis: None,
        table: Some(table.clone()),
        cycles: true,
    };
    let refused = project
        .execute(Command::Sequence(of("crystal")))
        .unwrap_err();
    assert!(
        refused.to_string().contains("leaves out crystal"),
        "{refused}"
    );
    let reply = project.execute(Command::Sequence(of("angles"))).unwrap();
    let job = reply.job().unwrap();
    let _ = job.wait();
    let table = std::fs::read_to_string(&table).unwrap();
    let mut lines = table.lines();
    let head = lines.next().unwrap();
    assert!(
        head.contains("angles/zero") && !head.contains("crystal/g/scale"),
        "{head}"
    );
    assert!(
        lines.next().unwrap().contains("angles") || head.contains("Rwp"),
        "{table}"
    );
    let cycles = job.cycles_of(1).unwrap();
    assert_eq!(cycles.last().unwrap().calculated().unwrap().len(), 2);
}
