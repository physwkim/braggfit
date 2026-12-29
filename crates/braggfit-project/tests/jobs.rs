mod common;
#[path = "../../braggfit-io/tests/support/scratch.rs"]
mod scratch;

use std::path::{Path, PathBuf};
use std::sync::Arc;

use braggfit_engine::{Experiment, Line, Member, Param, Params, Setup, State, Status, Weighting};
use braggfit_project::{
    Command, End, FileEnd, FileFit, FilesOf, JobStatus, Method, NUMBER, Opened, Origin, Project,
    ProjectError, RWP, RWP_FACTOR, Reply, Sequence, Start, XAxis,
};

use braggfit_project::notes::sorted;
use rust_hdf5::H5File;

use common::{project, refine, sqrt};

/// An empty directory of this test's own.
fn directory(name: &str) -> PathBuf {
    let path = scratch::folder().join(name);
    let _ = std::fs::remove_dir_all(&path);
    std::fs::create_dir_all(&path).unwrap();
    path
}

/// The data of the project with every intensity times `factor`, plus counting noise that is
/// different for each `seed`.
fn data(project: &Project, path: &Path, factor: f64, seed: u64) {
    let data = &project.snapshot().experiment.patterns[0].setup.data;
    let mut state = seed;
    let mut text = String::new();
    for (x, y) in data.two_theta.iter().zip(&data.intensity) {
        let mut sum = 0.0;
        for _ in 0..12 {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            sum += (state >> 33) as f64 / f64::from(1_u32 << 31);
        }
        let sigma = (factor * y).sqrt();
        text += &format!("{x} {} {sigma}\n", factor * y + sigma * (sum - 6.0));
    }
    std::fs::write(path, text).unwrap();
}

fn run(project: &Project, sequence: Sequence) -> JobStatus {
    let reply = project.execute(Command::Sequence(sequence)).unwrap();
    reply.job().unwrap().wait()
}

fn sequence(files: &[PathBuf], start: Start) -> Sequence {
    Sequence {
        method: Method::Rietveld,
        pattern: None,
        files: files.to_vec(),
        others: Vec::new(),
        frames: None,
        start,
        rwp_factor: RWP_FACTOR,
        x_axis: None,
        table: None,
        cycles: false,
    }
}

fn accepted(status: &JobStatus, index: usize) -> &FileFit {
    match &status.files[index].end {
        FileEnd::Accepted(fit) => fit,
        other => panic!("{other:?}"),
    }
}

#[test]
fn a_short_file_does_not_cut_those_after_it() {
    let project = project(50);
    project.execute(sqrt()).unwrap();
    let directory = directory("short");
    let files = [directory.join("short.xye"), directory.join("whole.xye")];
    for (seed, path) in (7..).zip(&files) {
        data(&project, path, 1.0, seed);
    }
    let text = std::fs::read_to_string(&files[0]).unwrap();
    let lines: Vec<&str> = text.lines().collect();
    std::fs::write(&files[0], lines[..lines.len() * 9 / 10].join("\n")).unwrap();
    let after = run(&project, sequence(&files, Start::Last));
    let alone = run(&project, sequence(&files[1..], Start::Initial));
    let expected = |fit: &FileFit| fit.report.factors.rexp;
    let (after, alone) = (expected(accepted(&after, 1)), expected(accepted(&alone, 0)));
    assert!((after / alone - 1.0).abs() < 1e-3, "{after} {alone}");
}

/// Eight files, of which the fifth cannot be read.
fn eight(project: &Project, directory: &Path) -> Vec<PathBuf> {
    let files: Vec<PathBuf> = (1..=8)
        .map(|i| directory.join(format!("{i}.xye")))
        .collect();
    for (index, path) in files.iter().enumerate() {
        data(project, path, 1.0 + 0.1 * index as f64, 7 + index as u64);
    }
    std::fs::write(&files[4], "no numbers\n").unwrap();
    files
}

fn open(project: &Project, id: u64, file: usize) -> Result<Opened, String> {
    match project.execute(Command::OpenFile { id, file }) {
        Ok(Reply::Opened { opened, .. }) => Ok(opened),
        Ok(other) => panic!("{other:?}"),
        Err(error) => Err(error.to_string()),
    }
}

/// A new refinement starts with its scale refined, which only the intensities determine.
#[test]
fn a_le_bail_fit_holds_what_only_the_intensities_determine_and_keeps_its_state() {
    let project = project(50);
    project.execute(sqrt()).unwrap();
    let scale = project.snapshot().params["g/scale"].clone();
    let free = |param: &Param| matches!(param.state, State::Free { .. });
    assert!(free(&scale));
    let note = "not refined, as the intensities are taken from the data: g/scale";
    let kept = |method, held: bool| {
        let outcome = match refine(&project, method) {
            End::Refined { outcome, committed } => {
                assert!(committed.is_some());
                outcome
            }
            other => panic!("{other:?}"),
        };
        let snapshot = project.snapshot();
        assert!(free(&snapshot.params["g/scale"]));
        assert_eq!(snapshot.params["g/scale"].value == scale.value, held);
        assert_eq!(outcome.values.iter().all(|v| v.name != "g/scale"), held);
        let (warnings, notes) = sorted(&outcome.warnings, &snapshot.experiment);
        assert!(!warnings.iter().any(|own| own == note));
        assert_eq!(notes.iter().any(|own| own == note), held);
    };
    kept(Method::LeBail, true);
    let lebail = |lebail| Command::SetLeBail {
        pattern: "pattern".into(),
        phase: "g".into(),
        lebail,
    };
    project.execute(lebail(true)).unwrap();
    kept(Method::Rietveld, true);
    project.execute(lebail(false)).unwrap();
    kept(Method::Rietveld, false);
}

#[test]
fn a_model_with_nothing_free_says_what_to_do() {
    let project = project(50);
    project.execute(sqrt()).unwrap();
    let names: Vec<String> = project.snapshot().params.keys().cloned().collect();
    for name in names {
        let state = State::Fixed;
        project.execute(Command::SetState { name, state }).unwrap();
    }
    let End::Failed(reason) = refine(&project, Method::Rietveld) else {
        panic!("refined nothing");
    };
    assert!(reason.contains("free some parameters first"), "{reason}");
}

#[test]
fn the_seventh_file_of_a_sequence_is_opened_as_if_refined_alone() {
    let project = project(50);
    project.execute(sqrt()).unwrap();
    let files = eight(&project, &directory("seventh"));
    let alone = common::project(50);
    alone.execute(sqrt()).unwrap();
    alone
        .execute(Command::LoadData {
            pattern: "pattern".into(),
            path: files[6].clone(),
            layout: None,
            frame: None,
            min: None,
            max: None,
            time_of_flight: None,
        })
        .unwrap();
    for method in [Method::Rietveld, Method::LeBail] {
        let sequence = Sequence {
            method,
            ..sequence(&files, Start::Initial)
        };
        let status = run(&project, sequence);
        let opened = open(&project, status.id, 7).unwrap();
        assert_eq!(&opened.outcome.params, accepted(&status, 6).params());
        assert_eq!(opened.snapshot.params, opened.outcome.params);
        assert_ne!(opened.outcome.params, project.snapshot().params);

        let single = alone.execute(Command::Refine { method }).unwrap();
        let single = single.job().unwrap().wait();
        let Some(End::Refined { outcome, committed }) = &single.end else {
            panic!("{:?}", single.end);
        };
        let own = &committed.as_ref().unwrap().experiment.patterns[0].setup;
        assert_eq!(opened.snapshot.experiment.patterns[0].setup.data, own.data);
        assert_eq!(opened.outcome.params, outcome.params);
        let (a, b) = (&opened.outcome.patterns[0], &outcome.patterns[0]);
        for (a, b) in [
            (&a.calculated, &b.calculated),
            (&a.background, &b.background),
        ] {
            assert_eq!(a.len(), b.len());
            let near = |(a, b): (&f64, &f64)| (a - b).abs() <= 1e-9 * b.abs();
            let worst = a
                .iter()
                .zip(b)
                .map(|(a, b)| (a / b - 1.0).abs())
                .fold(0.0, f64::max);
            assert!(a.iter().zip(b).all(near), "{method:?} {worst}");
        }
        if method == Method::Rietveld {
            let curve = braggfit_engine::calculate(own, accepted(&status, 6).params()).unwrap();
            assert_eq!(a.calculated, curve.calculated);
        }
        alone.execute(Command::Undo).unwrap();
    }
}

#[test]
fn a_file_that_cannot_be_opened_says_why() {
    let project = project(50);
    project.execute(sqrt()).unwrap();
    let files = eight(&project, &directory("unopened"));
    let status = run(&project, sequence(&files, Start::Last));
    let refused = |file| open(&project, status.id, file).unwrap_err();
    assert!(refused(5).contains("file 5 failed"), "{}", refused(5));
    for file in [0, 9] {
        assert!(refused(file).contains("1 to 8 are done"), "{file}");
    }
    data(&project, &files[1], 1.1, 99);
    assert!(refused(2).contains("changed since"), "{}", refused(2));
    std::fs::remove_file(&files[2]).unwrap();
    assert!(refused(3).contains("3.xye"), "{}", refused(3));
    open(&project, status.id, 4).unwrap();

    let unknown = project.execute(Command::OpenFile { id: 99, file: 1 });
    assert!(matches!(unknown, Err(ProjectError::NoJob(99))));
    refine(&project, Method::Rietveld);
    let single = project.job().unwrap().id();
    let refused = open(&project, single, 1).unwrap_err();
    assert!(refused.contains("not a sequence"), "{refused}");
}

#[test]
fn every_file_keeps_its_iterations_if_asked() {
    let project = project(50);
    project.execute(sqrt()).unwrap();
    let directory = directory("cycles");
    let files: Vec<PathBuf> = ["a", "none", "c"]
        .map(|name| directory.join(format!("{name}.xye")))
        .into();
    data(&project, &files[0], 1.0, 7);
    data(&project, &files[2], 2.0, 8);
    std::fs::write(&files[1], "no numbers\n").unwrap();
    let plain = run(&project, sequence(&files, Start::Last)).id;
    let refused = |id: u64, file: usize| {
        let job = project.job_by_id(id).unwrap();
        job.cycles_of(file).unwrap_err().to_string()
    };
    assert!(refused(plain, 1).contains("not kept"));

    let kept = Sequence {
        cycles: true,
        ..sequence(&files, Start::Last)
    };
    let id = run(&project, kept).id;
    let job = project.job_by_id(id).unwrap();
    assert!(job.cycles(0).is_empty());
    for file in [1, 3] {
        let steps = job.cycles_of(file).unwrap();
        assert!(steps.len() > 1);
        let end = job.open(file).unwrap();
        let last = steps.last().unwrap();
        assert_eq!(last.file, Some(file));
        let own = &last.values.experiment.patterns[0].setup.data;
        let read = &end.snapshot.experiment.patterns[0].setup.data;
        assert_eq!(own.intensity, read.intensity);
        let at_end = |i: usize| steps[i].calculated().unwrap().remove(0).calculated;
        assert_eq!(at_end(steps.len() - 1), end.outcome.patterns[0].calculated);
        assert_ne!(at_end(0), at_end(steps.len() - 1));
    }
    assert!(refused(id, 2).contains("failed"));
    assert!(refused(id, 4).contains("no file 4"));
}

#[test]
fn values_given_for_the_files_are_in_the_results_and_in_the_table() {
    let project = project(50);
    project.execute(sqrt()).unwrap();
    let directory = directory("x-axis");
    let files: Vec<PathBuf> = ["a", "none", "c"]
        .map(|name| directory.join(format!("{name}.xye")))
        .into();
    for index in [0, 2] {
        data(&project, &files[index], 1.0, 7);
    }
    std::fs::write(&files[1], "no numbers\n").unwrap();
    let table = directory.join("table.csv");
    let given = |name: &str, values: &[f64]| Sequence {
        x_axis: Some(XAxis {
            name: name.into(),
            unit: Some("K".into()),
            values: values.into(),
        }),
        table: Some(table.clone()),
        ..sequence(&files, Start::Last)
    };
    let refused = |sequence| {
        let refused = project.execute(Command::Sequence(sequence));
        refused.unwrap_err().to_string()
    };
    let text = refused(given("temperature", &[300.0, 290.0]));
    assert!(text.contains("2 values for 3 patterns"), "{text}");
    let text = refused(given("temperature", &[300.0, f64::NAN, 280.0]));
    assert!(text.contains("value 2 of temperature"), "{text}");
    assert!(refused(given(" ", &[1.0, 2.0, 3.0])).contains("need a name"));
    for name in ["file", "message"] {
        let mut taken = given(name, &[1.0, 2.0, 3.0]);
        taken.x_axis.as_mut().unwrap().unit = None;
        assert!(refused(taken).contains("another name"), "{name}");
    }

    let status = run(&project, given("temperature", &[300.0, 290.0, 280.0]));
    let values = status.files.iter().map(|file| file.x.as_ref().unwrap().1);
    assert_eq!(values.collect::<Vec<_>>(), [300.0, 290.0, 280.0]);
    let text = std::fs::read_to_string(&table).unwrap();
    let column = text.lines().next().unwrap().split(',');
    let column = column.clone().position(|name| name == "temperature (K)");
    let cells = text.lines().skip(1);
    let cells = cells.map(|line| line.split(',').nth(column.unwrap()).unwrap());
    assert_eq!(cells.collect::<Vec<_>>(), ["300", "290", "280"]);
    let made = H5File::open(Sequence::beside(&table)).unwrap();
    let field = made.dataset("sequence/data/temperature").unwrap();
    assert_eq!(field.read_raw::<f64>().unwrap(), [300.0, 290.0, 280.0]);
    let about = field.attr("description").unwrap().read_string().unwrap();
    assert!(about.contains("by hand"), "{about}");
}

#[test]
fn a_summary_finds_what_stays_and_what_moves() {
    let project = project(50);
    project.execute(sqrt()).unwrap();
    for name in ["g/a", "g/b"] {
        let state = State::Free {
            min: None,
            max: None,
        };
        let name = name.into();
        project.execute(Command::SetState { name, state }).unwrap();
    }
    let directory = directory("summary");
    let temperatures: Vec<f64> = (0..12).map(|i| 300.0 - 10.0 * f64::from(i)).collect();
    let mut files = Vec::new();
    for (temperature, seed) in temperatures.iter().zip(21..) {
        files.push(directory.join(format!("{temperature}.xye")));
        data(&project, files.last().unwrap(), temperature / 300.0, seed);
    }
    std::fs::write(&files[3], "no numbers").unwrap();
    let table = directory.join("run.csv");
    let axis = XAxis {
        name: "temperature".into(),
        unit: Some("K".into()),
        values: temperatures,
    };
    let asked = Sequence {
        x_axis: Some(axis),
        table: Some(table.clone()),
        ..sequence(&files, Start::Last)
    };
    let status = run(&project, asked);
    let summary = status.summary(None).unwrap();
    assert_eq!(summary.against, "temperature (K)");
    let own = |name: &str| {
        let mut all = summary.quantities.iter();
        all.find(|own| own.name == name).unwrap()
    };
    let within = |found: f64, esd: Option<f64>, truth: f64| {
        let pull = (found - truth) / esd.unwrap();
        assert!(pull.abs() < 4.0, "{found} {esd:?} {truth}");
    };
    let snapshot = project.snapshot();
    let phase = &snapshot.experiment.patterns[0].setup.phases[0];
    let cell = phase.cell();
    let [x, y, z] = [cell[3], cell[4], cell[5]].map(|angle| angle.to_radians().cos());
    let skew = 1.0 - x * x - y * y - z * z + 2.0 * x * y * z;
    let volume = cell[0] * cell[1] * cell[2] * skew.sqrt();
    for (name, truth) in [("g/a", cell[0]), ("g/b", cell[1]), ("g/volume", volume)] {
        let own = own(name);
        assert_eq!(own.count, 11);
        within(own.mean, own.esd, truth);
        let trend = own.trend.unwrap();
        within(trend.slope, trend.esd, 0.0);
        for chi2 in [own.chi2, trend.chi2] {
            // Beyond 1 in 1000 of χ² with 10 or 9 degrees of freedom.
            assert!((0.1..3.1).contains(&chi2.unwrap()), "{name} {chi2:?}");
        }
    }
    let first = accepted(&status, 0).quantities();
    let relative = |name: &str, value: f64| {
        let own = first.iter().find(|own| own.0 == name).unwrap();
        own.2.unwrap() / value
    };
    let (a, b) = (relative("g/a", cell[0]), relative("g/b", cell[1]));
    let v = relative("g/volume", volume);
    assert!(v > (a - b).abs() && v < a + b, "{v} {a} {b}");

    let scale = own("g/scale");
    let trend = scale.trend.unwrap();
    within(trend.slope, trend.esd, 2.0 / 300.0);
    assert!(scale.chi2.unwrap() > 100.0 && trend.chi2.unwrap() < 3.1);
    assert_eq!((scale.lowest.file, scale.highest.file), (12, 1));
    let rwp = own(RWP);
    assert!(rwp.esd.is_some() && rwp.chi2.is_none());

    let by_number = status.summary(Some(NUMBER)).unwrap();
    let mut all = by_number.quantities.iter();
    let own = all.find(|own| own.name == "g/scale").unwrap();
    let ratio = own.trend.unwrap().slope / trend.slope;
    assert!((ratio + 10.0).abs() < 1.0e-9, "{ratio}");
    let refused = status.summary(Some("pressure")).unwrap_err().to_string();
    assert!(refused.contains("no pressure"), "{refused}");

    let made = H5File::open(Sequence::beside(&table)).unwrap();
    let numbers = |name: &str| {
        let field = made.dataset(&format!("sequence/summary/{name}")).unwrap();
        field.read_raw::<f64>().unwrap()
    };
    let slopes = summary.quantities.iter();
    let slopes = slopes.map(|own| own.trend.unwrap().slope);
    assert_eq!(numbers("slope"), slopes.collect::<Vec<_>>());
    let text = std::fs::read_to_string(&table).unwrap();
    let heading = text.lines().next().unwrap();
    assert!(heading.contains("g/volume"), "{heading}");

    let after = directory.join("after.csv");
    let write = |id: u64, path: &Path| {
        let path = path.to_owned();
        project.execute(Command::WriteTable { id, path })
    };
    write(status.id, &after).unwrap();
    assert_eq!(std::fs::read_to_string(&after).unwrap(), text);
    let again = H5File::open(Sequence::beside(&after)).unwrap();
    let again = again.dataset("sequence/summary/slope").unwrap();
    assert_eq!(again.read_raw::<f64>().unwrap(), numbers("slope"));
    let refused = write(status.id, &files[0]).unwrap_err().to_string();
    assert!(refused.contains("one of the files to refine"), "{refused}");

    refine(&project, Method::Rietveld);
    let single = project.job().unwrap();
    for refused in [
        write(single.id(), &after).unwrap_err(),
        single.status().summary(None).unwrap_err(),
    ] {
        assert!(refused.to_string().contains("not a sequence"), "{refused}");
    }
}

#[test]
fn a_table_is_not_written_while_its_sequence_runs() {
    let project = project(50);
    project.execute(sqrt()).unwrap();
    let directory = directory("early-table");
    let files = vec![directory.join("a.xye"); 200];
    data(&project, &files[0], 1.0, 7);
    let started = project.execute(Command::Sequence(sequence(&files, Start::Last)));
    let started = started.unwrap();
    let job = started.job().unwrap();
    let path = directory.join("table.csv");
    let write = || {
        let (id, path) = (job.id(), path.clone());
        project.execute(Command::WriteTable { id, path })
    };
    let refused = write().unwrap_err().to_string();
    assert!(refused.contains("when it has ended"), "{refused}");
    assert!(!path.exists());
    job.cancel();
    let done = job.wait().files.len();
    write().unwrap();
    let lines = std::fs::read_to_string(&path).unwrap().lines().count();
    assert_eq!(lines, done + 1);
}

#[test]
fn a_watched_job_shows_the_parameters_beside_the_step() {
    let project = project(50);
    project.execute(sqrt()).unwrap();
    let directory = directory("watched");
    let files = vec![directory.join("a.xye"); 200];
    data(&project, &files[0], 1.0, 7);
    let started = project.execute(Command::Sequence(sequence(&files, Start::Last)));
    let started = started.unwrap();
    let job = started.job().unwrap();
    job.watch();
    let seen = job.status().files.len();
    let _ = job.wait_beyond(seen + 1);
    let (step, model) = job.watched().unwrap();
    assert!(step.chi2 > 0.0);
    assert!(model.params.keys().eq(project.snapshot().params.keys()));
    job.cancel();
    let _ = job.wait();
}

#[test]
fn a_running_refinement_gives_the_model_and_the_pattern_of_its_step() {
    let mut setup = common::setup(200);
    setup.weighting = Some(Weighting::Sqrt);
    setup.background_terms = 800;
    for method in [Method::Rietveld, Method::LeBail] {
        let project = Project::new(setup.clone()).unwrap();
        let start = project.snapshot();
        for name in start.params.keys() {
            if name.contains("/background/") {
                let (name, state) = (
                    name.clone(),
                    State::Free {
                        min: None,
                        max: None,
                    },
                );
                project.execute(Command::SetState { name, state }).unwrap();
            }
        }
        let before = project.snapshot();
        let started = project.execute(Command::Refine { method }).unwrap();
        let job = started.job().unwrap();
        job.watch();
        let reached = loop {
            match job.reached() {
                Some(reached) if reached.step.iteration > 0 => break reached,
                _ => assert!(job.running(), "ended before a step"),
            }
            std::thread::sleep(std::time::Duration::from_millis(5));
        };
        assert_eq!(reached.values.revision, before.revision);
        assert_ne!(reached.values.params, before.params);
        let there = reached.calculated().unwrap();
        let setup = &before.experiment.patterns[0].setup;
        if method == Method::Rietveld {
            let own = braggfit_engine::calculate(setup, &reached.values.params).unwrap();
            assert_eq!(there[0].calculated, own.calculated);
        }
        let points = setup.data.intensity.iter().zip(&there[0].calculated);
        let chi2: f64 = points.map(|(y, c)| (y - c).powi(2) / y.max(1.0)).sum();
        let most = reached.step.chi2 * setup.data.intensity.len() as f64;
        assert!(chi2 > 0.0 && chi2 < 1.000001 * most, "{chi2} {most}");
        job.cancel();
        let _ = job.wait();
        assert!(job.reached().is_none());
        assert_eq!(project.snapshot().params, before.params);
    }
}

#[test]
fn a_sequence_continues_after_a_failure_and_agrees_with_single_fits() {
    let project = project(50);
    project.execute(sqrt()).unwrap();
    let before = project.snapshot();
    let directory = directory("sequence");
    let files: Vec<PathBuf> = (0..5)
        .map(|i| directory.join(format!("{i}, a.xye")))
        .collect();
    for (index, factor) in [(0, 1.0), (1, 1.1), (4, 1.2)] {
        data(&project, &files[index], factor, 7 + index as u64);
    }
    for index in [2, 3] {
        std::fs::write(&files[index], "no numbers\n").unwrap();
    }

    let table = directory.join("table.csv");
    let last = run(
        &project,
        Sequence {
            table: Some(table.clone()),
            ..sequence(&files, Start::Last)
        },
    );
    let initial = run(&project, sequence(&files, Start::Initial));
    assert!(matches!(
        last.end,
        Some(End::Sequence {
            cancelled: false,
            table: None
        })
    ));
    assert_eq!((last.files.len(), last.file_count), (5, 5));
    let starts = |status: &JobStatus| status.files.iter().map(|f| f.start).collect::<Vec<_>>();
    assert_eq!(starts(&last), [None, Some(0), Some(1), Some(1), Some(1)]);
    assert_eq!(starts(&initial), [None; 5]);
    for index in [2, 3] {
        assert!(matches!(last.files[index].end, FileEnd::Failed(_)));
    }
    for index in [0, 1, 4] {
        let alone = run(&project, sequence(&files[index..=index], Start::Initial));
        let alone = accepted(&alone, 0);
        for other in [accepted(&last, index), accepted(&initial, index)] {
            for (a, b) in alone.report.values.iter().zip(&other.report.values) {
                let esd = a.esd.unwrap();
                assert!((a.value - b.value).abs() < 0.01 * esd, "{a:?} {b:?}");
                assert!((b.esd.unwrap() / esd - 1.0).abs() < 0.01, "{a:?} {b:?}");
            }
        }
    }

    assert!(Arc::ptr_eq(&before, &project.snapshot()));
    assert!(Arc::ptr_eq(&before, &last.snapshot));
    let beside = Sequence::beside(&table);
    assert!(!braggfit_project::is_project(&beside));
    let made = H5File::open(&beside).unwrap();
    let texts = |name: &str| made.dataset(name).unwrap().read_vlen_strings().unwrap();
    let numbers = |name: &str| made.dataset(name).unwrap().read_raw::<f64>().unwrap();
    let ends = ["accepted", "accepted", "failed", "failed", "accepted"];
    assert_eq!(texts("sequence/files/result"), ends);
    let named = files.iter().map(|file| file.display().to_string());
    assert!(named.eq(texts("sequence/files/file")));
    let columns = ["g_scale", "g_scale_errors"];
    let [values, esds] = columns.map(|name| numbers(&format!("sequence/data/{name}")));
    for (index, (value, esd)) in values.iter().zip(&esds).enumerate() {
        if ends[index] == "failed" {
            assert!(value.is_nan() && esd.is_nan());
            continue;
        }
        let fit = accepted(&last, index).report.values.iter();
        let own = fit.clone().find(|own| own.name == "g/scale").unwrap();
        assert_eq!((*value, Some(*esd)), (own.value, own.esd));
    }

    let table = std::fs::read_to_string(table).unwrap();
    let lines: Vec<&str> = table.lines().collect();
    assert_eq!(lines.len(), 6);
    assert!(lines[0].starts_with("file,frame,result,started_from,iterations,"));
    assert!(lines[0].contains(",g/scale,g/scale esd,"));
    let name = format!("\"{}\"", files[0].display());
    assert!(lines[1].starts_with(&format!("{name},,accepted,snapshot,")));
    assert!(lines[5].contains(&format!(",accepted,\"{}\",", files[1].display())));
    assert!(lines[4].contains(",failed,"));
    // Outside the quotes, every line has the commas of the header.
    let commas = |line: &str| {
        let outside = line.split('"').step_by(2);
        outside.map(|part| part.matches(',').count()).sum::<usize>()
    };
    assert!(lines.iter().all(|line| commas(line) == commas(lines[0])));
}

/// The data of the project with noise and `amount` of a peak that no model has.
fn foreign(project: &Project, path: &Path, amount: f64) {
    data(project, path, 1.0, 11);
    let text = std::fs::read_to_string(path).unwrap();
    let setup = &project.snapshot().experiment.patterns[0].setup;
    let axis = &setup.data.two_theta;
    let middle = axis[axis.len() / 2];
    let top = setup.data.intensity.iter().fold(0.0, |a: f64, b| a.max(*b));
    let line = |line: &str| {
        let v: Vec<f64> = line.split(' ').map(|v| v.parse().unwrap()).collect();
        let more = amount * top * (-((v[0] - middle) / 0.1).powi(2)).exp();
        format!("{} {} {}\n", v[0], v[1] + more, v[2])
    };
    let lines: String = text.lines().map(line).collect();
    std::fs::write(path, lines).unwrap();
}

#[test]
fn a_slow_rise_of_rwp_gets_a_warning_where_it_starts() {
    let project = project(50);
    project.execute(sqrt()).unwrap();
    let directory = directory("rise");
    let place = |index: usize| directory.join(format!("{index}.xye"));
    let run_of = |amounts: &[f64], factor: f64, table: Option<PathBuf>| {
        let files: Vec<PathBuf> = (0..amounts.len()).map(place).collect();
        for (file, amount) in files.iter().zip(amounts) {
            foreign(&project, file, *amount);
        }
        let rwp_factor = factor;
        run(
            &project,
            Sequence {
                rwp_factor,
                table,
                ..sequence(&files, Start::Last)
            },
        )
    };
    let rwp = |status: &JobStatus| -> Vec<f64> {
        let all = 0..status.files.len();
        all.map(|i| accepted(status, i).report.factors.rwp)
            .collect()
    };
    let drift: Vec<f64> = (0..14).map(|i| 0.002 * 1.25_f64.powi(i)).collect();
    let amounts = [&drift[..], &[0.0, 0.05]].concat();
    let table = directory.join("run.csv");
    let status = run_of(&amounts, RWP_FACTOR, Some(table.clone()));
    let values = rwp(&status);
    let steps = values[..14].windows(2).map(|pair| pair[1] / pair[0]);
    assert!(steps.clone().all(|step| step < 1.4), "{values:?}");
    let warned: Vec<usize> = (0..values.len())
        .filter(|&i| i > 0 && values[i] > 1.5 * values[..i].iter().copied().fold(1.0, f64::min))
        .map(|i| i + 1)
        .collect();
    let first = warned[0];
    assert!(first > 2 && first < 14, "{values:?}");
    let tally = status.tally();
    assert_eq!((&tally.risen, &tally.warned), (&warned, &warned));
    assert!(!warned.contains(&15) && warned.contains(&16), "{values:?}");
    let verdict = tally.verdict(status.file_count);
    let expected = format!(
        "16 of 16 files done, 16 accepted, {} of them with a warning: Rwp above 1.5 times the \
         lowest so far in {0}, first at number {first} ({}.xye)",
        warned.len(),
        first - 1
    );
    assert_eq!(verdict, expected);
    let starts = |file: &braggfit_project::FileResult| {
        let warnings = file.warnings();
        warnings
            .iter()
            .any(|text| text.starts_with("starts here: "))
    };
    let starting: Vec<usize> = (1..=16).filter(|i| starts(&status.files[i - 1])).collect();
    assert_eq!(starting, [first, 16]);

    let text = std::fs::read_to_string(&table).unwrap();
    for (line, number) in text.lines().skip(1).zip(1..) {
        let own = line.contains("times the lowest so far");
        assert_eq!(own, warned.contains(&number), "{line}");
        assert_eq!(line.contains("starts here: "), starting.contains(&number));
    }
    let made = H5File::open(Sequence::beside(&table)).unwrap();
    let texts = |name: &str| made.dataset(name).unwrap().read_vlen_strings().unwrap();
    assert_eq!(texts("sequence/verdict"), [verdict]);
    assert_eq!(texts("sequence/files/warning")[first - 1], {
        status.files[first - 1].warnings().join("; ")
    });
    let ratios = made.dataset("sequence/files/Rwp_over_lowest").unwrap();
    let ratios = ratios.read_raw::<f64>().unwrap();
    assert!(ratios[0].is_nan() && ratios[first - 1] > 1.5 && ratios[first - 2] <= 1.5);

    // On either side of the factor.
    let two = [0.0, 0.01];
    let ratio = {
        let values = rwp(&run_of(&two, RWP_FACTOR, None));
        values[1] / values[0]
    };
    let risen = |factor: f64| run_of(&two, factor, None).tally().risen;
    assert_eq!(risen(ratio * 0.999), [2]);
    assert_eq!(risen(ratio * 1.001), Vec::<usize>::new());
    for factor in [0.9, f64::NAN, f64::INFINITY] {
        let bad = Sequence {
            rwp_factor: factor,
            ..sequence(&[place(0)], Start::Last)
        };
        let refused = project.execute(Command::Sequence(bad)).unwrap_err();
        assert!(refused.to_string().contains("1 or more"), "{refused}");
    }
}

#[test]
fn a_parameter_at_its_bound_is_named_in_the_verdict() {
    let project = project(50);
    project.execute(sqrt()).unwrap();
    let directory = directory("bound");
    let files = [0, 1].map(|index| directory.join(format!("{index}.xye")));
    for (file, factor) in files.iter().zip([0.8, 1.2]) {
        data(&project, file, factor, 5);
    }
    let scale = project.snapshot().params.get("g/scale").unwrap().value;
    let name = String::from("g/scale");
    let state = State::Free {
        min: None,
        max: Some(scale),
    };
    project.execute(Command::SetState { name, state }).unwrap();
    let status = run(&project, sequence(&files, Start::Last));
    let tally = status.tally();
    assert_eq!(tally.at_bounds, [("g/scale".to_owned(), vec![2])]);
    assert!(status.files[0].warnings().is_empty());
    let text = tally.verdict(2);
    assert!(
        text.contains("2 accepted, 1 of them with a warning: "),
        "{text}"
    );
    assert!(text.ends_with("g/scale at its bound in number 2"), "{text}");
}

#[test]
fn what_was_not_accepted_is_named_with_the_reason() {
    let project = project(50);
    let directory = directory("named");
    let files: Vec<_> = (1..=6)
        .map(|n| directory.join(format!("{n}.xye")))
        .collect();
    data(&project, &files[0], 1.0, 5);
    let refused = Command::Sequence(sequence(&files, Start::Last));
    let refused = project.execute(refused).unwrap_err().to_string();
    let lost = |n: usize| files[n].display();
    let expected = format!("no file {}, {}, {} and 2 more", lost(1), lost(2), lost(3));
    assert!(refused.contains(&expected), "{refused}");

    for file in &files[1..] {
        std::fs::write(file, "no numbers").unwrap();
    }
    let status = run(&project, sequence(&files, Start::Last));
    let verdict = status.tally().verdict(6);
    let FileEnd::Failed(reason) = &status.files[1].end else {
        panic!("{verdict}");
    };
    let expected =
        format!("1 accepted, none with a warning; not accepted: number 2 (2.xye: {reason})");
    assert!(verdict.contains(&expected), "{verdict}");
    assert!(verdict.contains("number 4 (4.xye: ") && !verdict.contains("5.xye"));
    assert!(verdict.ends_with(" and 2 more"), "{verdict}");
    let none = run(&project, sequence(&files[1..2], Start::Last));
    let verdict = none.tally().verdict(1);
    let expected =
        format!("1 of 1 files done, 0 accepted; not accepted: number 1 (2.xye: {reason})");
    assert_eq!(verdict, expected);
}

#[test]
fn a_rejected_file_is_not_a_start() {
    let project = project(1);
    project.execute(sqrt()).unwrap();
    let directory = directory("rejected");
    let files = [directory.join("0.xye"), directory.join("1.xye")];
    for file in &files {
        data(&project, file, 1.0, 3);
    }
    let status = run(&project, sequence(&files, Start::Last));
    for result in &status.files {
        assert!(matches!(&result.end, FileEnd::Rejected(fit)
            if matches!(fit.report.status, Status::NotConverged(_))));
        assert_eq!(result.start, None);
    }
}

#[test]
fn a_sequence_that_cannot_run_is_refused() {
    let project = project(50);
    let directory = directory("refused");
    let file = directory.join("0.xye");
    data(&project, &file, 1.0, 3);
    let whole = std::fs::read(&file).unwrap();
    let good = sequence(std::slice::from_ref(&file), Start::Last);
    for bad in [
        sequence(&[], Start::Last),
        Sequence {
            pattern: Some("other".into()),
            ..good.clone()
        },
        Sequence {
            table: Some(directory.join("../refused/0.xye")),
            ..good
        },
    ] {
        let error = project.execute(Command::Sequence(bad)).unwrap_err();
        assert!(matches!(error, ProjectError::Refused(_)), "{error}");
    }
    assert_eq!(std::fs::read(&file).unwrap(), whole);
}

#[test]
fn a_running_job_can_be_watched_and_cancelled() {
    let project = project(50);
    project.execute(sqrt()).unwrap();
    let directory = directory("cancelled");
    let file = directory.join("0.xye");
    data(&project, &file, 1.0, 3);
    let files = vec![file; 10_000];
    let table = directory.join("run.csv");
    let reply = project.execute(Command::Sequence(Sequence {
        table: Some(table.clone()),
        ..sequence(&files, Start::Last)
    }));
    let reply = reply.unwrap();
    let job = reply.job().unwrap();
    assert!(!job.wait_beyond(0).files.is_empty());
    assert!(job.status().step.is_some());

    let busy = project.execute(Command::Refine {
        method: Method::Rietveld,
    });
    assert!(matches!(busy, Err(ProjectError::Busy(id)) if id == job.id()));
    // The sequence works on its own snapshot.
    let set = Command::Set {
        name: "g/scale".into(),
        value: 3.0,
    };
    project.execute(set).unwrap();
    assert!(project.snapshot().revision > job.status().snapshot.revision);

    project.execute(Command::Cancel { id: job.id() }).unwrap();
    let status = job.wait();
    assert!(matches!(
        status.end,
        Some(End::Sequence {
            cancelled: true,
            table: None
        })
    ));
    assert!(status.files.len() < files.len());
    let made = H5File::open(Sequence::beside(&table)).unwrap();
    let done = made.dataset("sequence/files/file").unwrap();
    assert_eq!(done.shape().unwrap(), [status.files.len() as u64]);
    drop(made);
    let Reply::Job(asked) = project.execute(Command::Job { id: job.id() }).unwrap() else {
        panic!("not a job");
    };
    assert_eq!(asked.files.len(), status.files.len());
    let next = refine(&project, Method::Rietveld);
    assert!(matches!(
        next,
        End::Refined {
            committed: Some(_),
            ..
        }
    ));
    let kept = project.execute(Command::Job { id: job.id() });
    assert!(matches!(kept, Ok(Reply::Job(_))));
    let _ = run(&project, sequence(&files[..1], Start::Last));
    let gone = project.execute(Command::Job { id: job.id() });
    assert!(matches!(gone, Err(ProjectError::NoJob(_))));
}

#[test]
fn a_refinement_keeps_its_snapshot_until_it_ends() {
    let project = project(50);
    project.execute(sqrt()).unwrap();
    let method = Method::Rietveld;
    let reply = project.execute(Command::Refine { method }).unwrap();
    let job = reply.job().unwrap();
    let set = |value| {
        project.execute(Command::Set {
            name: "g/scale".into(),
            value,
        })
    };
    // Whichever ends first, no change can come between the refinement and its result.
    let early = set(5.0);
    let status = job.wait();
    let Some(End::Refined {
        committed: Some(committed),
        ..
    }) = status.end
    else {
        panic!("not converged");
    };
    assert_eq!(committed.revision, status.snapshot.revision + 1);
    match early {
        Err(error) => assert!(matches!(error, ProjectError::Busy(_)), "{error}"),
        Ok(_) => assert_eq!(project.snapshot().revision, committed.revision + 1),
    }
    set(5.0).unwrap();

    let Reply::History(history) = project.execute(Command::History).unwrap() else {
        panic!("not the history");
    };
    assert!(
        history
            .iter()
            .zip(0..)
            .all(|(snapshot, i)| snapshot.revision == i)
    );
    let revision = committed.revision;
    let Reply::Snapshot(restored) = project.execute(Command::Restore { revision }).unwrap() else {
        panic!("not a snapshot");
    };
    assert_eq!(restored.params, committed.params);
    assert_eq!(restored.revision, history.len() as u64);
    assert_eq!(
        restored.origin,
        Origin::Changed(Command::Restore { revision })
    );
    let missing = project.execute(Command::Restore { revision: 99 });
    assert!(matches!(missing, Err(ProjectError::NoRevision(99))));
}

#[test]
fn the_refinement_of_the_last_fit_outlives_those_that_were_not_kept() {
    let project = project(50);
    project.execute(sqrt()).unwrap();
    let kept = |method| match refine(&project, method) {
        End::Refined { committed, .. } => committed.map(|snapshot| snapshot.revision),
        end => panic!("{end:?}"),
    };
    let state = |state| {
        let name = "g/scale".into();
        project.execute(Command::SetState { name, state }).unwrap();
    };
    state(State::Fixed);
    let changes = project.changes();
    let first = kept(Method::LeBail).unwrap();
    // Its job is there as soon as the snapshot is.
    changes.recv().unwrap();
    let made = |revision| project.refinement_of(revision).map(|job| job.status());
    let job = made(first).unwrap();
    assert_eq!(job.method, Method::LeBail);

    let limit = |max_iterations| {
        let pattern = "pattern".into();
        let set = Command::SetMaxIterations {
            pattern,
            max_iterations,
        };
        project.execute(set).unwrap();
    };
    limit(1);
    state(State::Free {
        min: None,
        max: None,
    });
    let set = Command::Set {
        name: "g/scale".into(),
        value: 5.0,
    };
    project.execute(set).unwrap();
    for _ in 0..2 {
        assert_eq!(kept(Method::Rietveld), None);
        assert_eq!(made(first).unwrap().id, job.id);
    }
    limit(50);
    let second = kept(Method::Rietveld).unwrap();
    assert!(made(second).is_some());
    let _ = refine(&project, Method::Rietveld);
    assert!(made(first).is_none());
}

#[test]
fn a_sequence_gets_through_extreme_data() {
    let project = project(50);
    let directory = directory("extreme");
    let measured = Arc::clone(&project.snapshot().experiment.patterns[0].setup.data);
    let n = measured.two_theta.len();
    let shapes: [&dyn Fn(usize) -> f64; 9] = [
        &|_| 0.0,
        &|_| 5.0,
        &|_| f64::MAX,
        &|_| 5e-324,
        &|i| -((i % 7) as f64) - 1.0,
        &|i| if i == n / 2 { 1e9 } else { 0.0 },
        &|i| if i % 2 == 0 { 1e6 } else { -1e6 },
        &|i| 10_f64.powi((i * 37 % 200) as i32 - 100),
        &|i| measured.intensity[i],
    ];
    let kept: [&dyn Fn(usize) -> bool; 4] =
        [&|_| true, &|i| i < 2, &|i| i == 0 || i + 1 == n, &|i| {
            i < n / 4 || i > 3 * n / 4
        }];
    let mut files = Vec::new();
    for shape in shapes {
        for keep in kept {
            for sigma in ["", " 1e-200", " 1e200"] {
                let file = directory.join(format!("{}.xye", files.len()));
                let line = |i| format!("{} {:e}{sigma}\n", measured.two_theta[i], shape(i));
                let text: String = (0..n).filter(|i| keep(*i)).map(line).collect();
                std::fs::write(&file, text).unwrap();
                files.push(file);
            }
        }
    }
    for weighting in [Weighting::Sqrt, Weighting::Likelihood] {
        let set = Command::SetWeighting {
            pattern: "pattern".into(),
            weighting,
        };
        project.execute(set).unwrap();
        let status = run(&project, sequence(&files, Start::Initial));
        assert!(matches!(status.end, Some(End::Sequence { .. })));
        assert_eq!(status.files.len(), files.len());
        for result in &status.files {
            if let FileEnd::Failed(message) = &result.end {
                let path = result.item.path.display();
                assert!(!message.contains("panicked"), "{path}: {message}");
            }
        }
    }
}

#[test]
fn a_table_replaces_no_other_file() {
    let project = project(50);
    let directory = directory("table");
    let table = directory.join("run.csv");
    let beside = Sequence::beside(&table);
    let ask = |file: &Path| {
        project.execute(Command::Sequence(Sequence {
            table: Some(table.clone()),
            ..sequence(&[file.to_owned()], Start::Initial)
        }))
    };
    let save = Command::Save {
        path: beside.clone(),
    };
    project.execute(save).unwrap();
    let before = std::fs::read(&beside).unwrap();
    let file = directory.join("a.xye");
    data(&project, &file, 1.0, 7);
    let error = ask(&file).err().unwrap().to_string();
    assert!(error.contains("a file of another kind"), "{error}");
    let error = ask(&beside).err().unwrap().to_string();
    assert!(error.contains("one of the files to refine"), "{error}");
    assert!(std::fs::read(&beside).unwrap() == before && !table.exists());
}

#[test]
fn a_running_sequence_gives_the_file_that_it_is_at_with_its_data() {
    let mut setup = common::setup(200);
    setup.weighting = Some(Weighting::Sqrt);
    setup.background_terms = 400;
    let project = Project::new(setup).unwrap();
    let mut free = project.snapshot().params.clone();
    free.retain(|name, _| name.contains("/background/"));
    for name in free.into_keys() {
        let state = State::Free {
            min: None,
            max: None,
        };
        project.execute(Command::SetState { name, state }).unwrap();
    }
    let before = project.snapshot();
    let directory = directory("sequence-reached");
    let files: Vec<PathBuf> = (0..4).map(|i| directory.join(format!("{i}.xye"))).collect();
    let factor = |i: usize| f64::from(1 << (2 * i));
    for (i, path) in files.iter().enumerate() {
        data(&project, path, factor(i), i as u64);
    }
    let sum = |snapshot: &braggfit_project::Snapshot| -> f64 {
        let data = &snapshot.experiment.patterns[0].setup.data;
        data.intensity.iter().sum()
    };
    let started = project.execute(Command::Sequence(sequence(&files, Start::Initial)));
    let started = started.unwrap();
    let job = started.job().unwrap();
    job.watch();
    let mut seen = std::collections::BTreeSet::new();
    while job.running() {
        if let Some(reached) = job.reached() {
            let file = reached.file.unwrap();
            let own = sum(&reached.values) / sum(&before);
            assert!((own / factor(file - 1) - 1.0).abs() < 0.2, "{file} {own}");
            if reached.step.iteration == 0 {
                assert_eq!(reached.values.params, before.params, "{file}");
            } else {
                assert_eq!(reached.calculated().unwrap().len(), 1);
                seen.insert(file);
            }
            assert_eq!(reached.values.revision, before.revision);
        }
        std::thread::sleep(std::time::Duration::from_millis(1));
    }
    assert!(seen.len() > 1, "{seen:?}");
    assert!(job.reached().is_none());
}

#[test]
fn several_patterns_take_their_files_together() {
    let mut patterns = Vec::new();
    for (name, wavelength) in [("a", 1.0), ("b", 1.4), ("fixed", 1.0)] {
        let mut setup = common::setup(50);
        setup.lines = vec![Line::sharp(wavelength)];
        setup.weighting = Some(Weighting::Sqrt);
        patterns.push(Member {
            name: name.into(),
            weight: 1.0,
            setup,
        });
    }
    let mut experiment = Experiment {
        patterns,
        restraints: Vec::new(),
        restraints_by_chi2: false,
        bodies: Vec::new(),
    };
    let mut truth = braggfit_engine::initial_parameters(&experiment).unwrap();
    for name in ["a", "b", "fixed"] {
        truth.get_mut(&format!("{name}/g/scale")).unwrap().value = 2.0;
        truth
            .get_mut(&format!("{name}/background/0"))
            .unwrap()
            .value = 50.0;
    }
    let curves = braggfit_engine::calculate_all(&experiment, &truth).unwrap();
    for (member, curve) in experiment.patterns.iter_mut().zip(curves) {
        Arc::make_mut(&mut member.setup.data).intensity = curve.calculated;
    }
    let project = Project::new(experiment).unwrap();
    for name in ["a", "b", "fixed"] {
        for (name, value) in [
            (format!("{name}/g/scale"), 2.0),
            (format!("{name}/background/0"), 50.0),
        ] {
            project
                .execute(Command::Set {
                    name: name.clone(),
                    value,
                })
                .unwrap();
            let state = State::Free {
                min: None,
                max: None,
            };
            project.execute(Command::SetState { name, state }).unwrap();
        }
    }
    let directory = directory("together");
    let file = |pattern: usize, step: usize, factor: f64| {
        let path = directory.join(format!("{pattern}-{step}.xy"));
        let snapshot = project.snapshot();
        let data = &snapshot.experiment.patterns[pattern].setup.data;
        let points = data.two_theta.iter().zip(&data.intensity);
        let lines = points.map(|(x, y)| format!("{x} {}\n", factor * y));
        std::fs::write(&path, lines.collect::<String>()).unwrap();
        path
    };
    let factors = [(1.0, 3.0), (1.5, 2.0), (2.0, 0.5)];
    let own = |pattern: usize, of: fn(&(f64, f64)) -> f64| -> Vec<PathBuf> {
        let factors = factors.iter().map(of).enumerate();
        factors
            .map(|(step, factor)| file(pattern, step, factor))
            .collect()
    };
    let others = vec![FilesOf {
        pattern: "b".into(),
        files: own(1, |both| both.1),
    }];
    let table = directory.join("run.csv");
    let asked = Sequence {
        pattern: Some("a".into()),
        others: others.clone(),
        table: Some(table.clone()),
        ..sequence(&own(0, |both| both.0), Start::Last)
    };
    let refused = |bad: Sequence| match project.execute(Command::Sequence(bad)) {
        Err(ProjectError::Refused(reason)) => reason,
        other => panic!("{other:?}"),
    };
    let mut short = asked.clone();
    short.others[0].files.pop();
    let reason = refused(short);
    assert!(reason.contains("b has 2 files or frames for 3"), "{reason}");
    let twice = Sequence {
        pattern: Some("b".into()),
        ..asked.clone()
    };
    assert_eq!(refused(twice), "b has its files twice");
    let overwritten = Sequence {
        table: Some(others[0].files[0].clone()),
        ..asked.clone()
    };
    assert!(refused(overwritten).contains("one of the files to refine"));

    let reply = project.execute(Command::Sequence(asked)).unwrap();
    let job = reply.job().unwrap();
    let status = job.wait();
    for (index, both) in factors.iter().enumerate() {
        let params = accepted(&status, index).params();
        for (name, factor) in [("a", both.0), ("b", both.1), ("fixed", 1.0)] {
            let scale = params[&format!("{name}/g/scale")].value;
            assert!((scale - 2.0 * factor).abs() < 1.0e-5, "{name} {scale}");
        }
        assert_eq!(status.files[index].others[0].path, others[0].files[index]);
    }
    let opened = job.open(2).unwrap();
    assert_eq!(&opened.outcome.params, accepted(&status, 1).params());
    let text = std::fs::read_to_string(&table).unwrap();
    // Without the commas inside quotes.
    let cells = |line: &str| -> Vec<String> {
        let plain: String = line.split('"').step_by(2).collect();
        plain.split(',').map(str::to_owned).collect()
    };
    let mut lines = text.lines().map(cells);
    let head = lines.next().unwrap();
    let column = head.iter().position(|name| *name == "file of b").unwrap();
    let named: Vec<_> = lines.map(|line| line[column].clone()).collect();
    let files = others[0]
        .files
        .iter()
        .map(|file| file.display().to_string());
    assert_eq!(named, files.collect::<Vec<_>>());

    std::fs::copy(&others[0].files[0], &others[0].files[1]).unwrap();
    let error = job.open(2).unwrap_err().to_string();
    assert!(error.contains("was changed since"), "{error}");
}

/// The peaks of one phase of `params`, the highest at 1.
fn peaks(setup: &Setup, params: &Params, phase: &str) -> Vec<f64> {
    let mut params = params.clone();
    params.get_mut("pattern/background/0").unwrap().value = 0.0;
    for (name, param) in &mut params {
        if name.ends_with("/scale") {
            param.value = f64::from(u8::from(name.starts_with(phase)));
        }
    }
    let peaks = braggfit_engine::calculate(setup, &params)
        .unwrap()
        .calculated;
    let top = peaks.iter().copied().fold(0.0, f64::max);
    peaks.iter().map(|y| y / top).collect()
}

fn free(project: &Project, names: &[&str]) {
    for name in names {
        let state = State::Free {
            min: None,
            max: None,
        };
        let name = (*name).into();
        project.execute(Command::SetState { name, state }).unwrap();
    }
}

/// Two patterns together, whose highest peaks rise by `heights` over a background.
fn over_background(heights: [f64; 2]) -> Project {
    let setup = common::setup(50);
    let params = braggfit_engine::initial_parameters(&setup).unwrap();
    let shape = peaks(&setup, &params, "g/");
    let member = |(name, height): (&str, f64)| {
        let mut setup = setup.clone();
        setup.weighting = Some(Weighting::Sqrt);
        let counts = shape.iter().map(|y| 1e4 + height * y);
        Arc::make_mut(&mut setup.data).intensity = counts.collect();
        Member {
            name: name.into(),
            weight: 1.0,
            setup,
        }
    };
    let project = Project::new(Experiment {
        patterns: ["a", "b"].into_iter().zip(heights).map(member).collect(),
        restraints: Vec::new(),
        restraints_by_chi2: false,
        bodies: Vec::new(),
    });
    let project = project.unwrap();
    for name in ["a", "b"] {
        let own = ["g/scale", "background/0"].map(|own| format!("{name}/{own}"));
        free(&project, &own.each_ref().map(String::as_str));
    }
    project
}

#[test]
fn a_pattern_without_its_phases_is_told_while_another_has_some() {
    let project = over_background([5e3, -2e3]);
    let End::Refined { outcome, committed } = refine(&project, Method::Rietveld) else {
        panic!("a refinement");
    };
    assert_eq!(outcome.status, Status::Converged);
    assert!(outcome.params["a/g/scale"].value > 0.0);
    assert_eq!(outcome.params["b/g/scale"].value, 0.0);
    assert!(committed.is_some());
    let told = |name: &str| {
        let of = format!("the scale of every phase of {name} went to 0");
        outcome.warnings.iter().any(|warning| warning.contains(&of))
    };
    assert!(told("b") && !told("a"), "{:?}", outcome.warnings);

    let project = over_background([-2e3, -2e3]);
    let End::Refined { outcome, committed } = refine(&project, Method::Rietveld) else {
        panic!("a refinement");
    };
    assert!(committed.is_none());
    assert!(
        matches!(&outcome.status, Status::NotConverged(why) if why.contains("scale of every phase")),
        "{:?}",
        outcome.status
    );
}

#[test]
fn a_fit_that_ends_without_any_phase_is_not_applied() {
    let mut setup = common::setup(50);
    let params = braggfit_engine::initial_parameters(&setup).unwrap();
    // Dips where the peaks belong.
    let dips = (peaks(&setup, &params, "g/").into_iter()).map(|y| 1e4 - 2e3 * y);
    let dips = dips.collect();
    Arc::make_mut(&mut setup.data).intensity = dips;
    let project = Project::new(setup).unwrap();
    project.execute(sqrt()).unwrap();
    free(&project, &["g/scale", "pattern/background/0"]);
    let before = project.snapshot();
    let End::Refined { outcome, committed } = refine(&project, Method::Rietveld) else {
        panic!("a refinement");
    };
    assert_eq!(outcome.params["g/scale"].value, 0.0);
    assert!(committed.is_none());
    assert!(
        matches!(&outcome.status, Status::NotConverged(why) if why.contains("scale of every phase")),
        "{:?}",
        outcome.status
    );
    assert!(Arc::ptr_eq(&before, &project.snapshot()));

    let file = directory("no-phase").join("dips.xye");
    data(&project, &file, 1.0, 7);
    let status = run(&project, sequence(&[file], Start::Initial));
    assert!(
        matches!(&status.files[0].end, FileEnd::Rejected(fit)
            if matches!(&fit.report.status, Status::NotConverged(why) if why.contains("scale"))),
        "{:?}",
        status.files[0].end
    );

    // The person who fixes the scale at 0 wants the background alone.
    let set = |name: &str, value| Command::Set {
        name: name.into(),
        value,
    };
    project.execute(set("g/scale", 0.0)).unwrap();
    let state = State::Fixed;
    let name = "g/scale".into();
    project.execute(Command::SetState { name, state }).unwrap();
    assert!(matches!(
        refine(&project, Method::Rietveld),
        End::Refined {
            committed: Some(_),
            ..
        }
    ));
}

#[test]
fn a_fit_that_ends_with_one_phase_of_two_is_applied() {
    let mut setup = common::setup(50);
    let mut other = setup.phases[0].clone();
    other.name = "h".into();
    setup.phases.push(other);
    let mut away = braggfit_engine::initial_parameters(&setup).unwrap();
    for (name, param) in &mut away {
        if ["h/a", "h/b", "h/c"].contains(&&**name) {
            param.value *= 1.03;
        }
    }
    let [g, h] = ["g/", "h/"].map(|phase| peaks(&setup, &away, phase));
    let counts = g.iter().zip(&h).map(|(g, h)| 1e4 + 1e4 * g - 1e3 * h);
    Arc::make_mut(&mut setup.data).intensity = counts.collect();
    let project = Project::new(setup).unwrap();
    project.execute(sqrt()).unwrap();
    for name in ["h/a", "h/b", "h/c"] {
        let value = away[name].value;
        let name = name.into();
        project.execute(Command::Set { name, value }).unwrap();
    }
    free(&project, &["g/scale", "h/scale", "pattern/background/0"]);
    let End::Refined { outcome, committed } = refine(&project, Method::Rietveld) else {
        panic!("a refinement");
    };
    assert_eq!(outcome.params["h/scale"].value, 0.0);
    assert!(outcome.params["g/scale"].value > 0.0);
    assert!(committed.is_some(), "{:?}", outcome.status);
}
