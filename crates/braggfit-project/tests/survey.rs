//! Structures of files, beside whatever the project has.

use std::path::{Path, PathBuf};
use std::sync::Arc;

use braggfit_engine::{Experiment, Inquiry};
use braggfit_project::{Command, End, Job, Kind, Project, Reply, Survey};

fn started(files: Vec<PathBuf>) -> (Project, Result<Arc<Job>, String>) {
    let project = Project::new(Experiment {
        patterns: Vec::new(),
        restraints: Vec::new(),
        restraints_by_chi2: false,
        bodies: Vec::new(),
    });
    let project = project.unwrap();
    let asked = Inquiry::default();
    let reply = project.execute(Command::Survey(Box::new(Survey { files, asked })));
    let job = reply.map(|reply| match reply {
        Reply::Started(job) => job,
        _ => unreachable!("this request starts a job"),
    });
    let job = job.map_err(|error| error.to_string());
    (project, job)
}

fn file(name: &str) -> PathBuf {
    let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("../braggfit-engine/tests/data");
    data.join(name)
}

#[test]
fn a_file_that_fails_does_not_stop_the_others() {
    let files = ["none.cif", "fluorite.cif", "wurtzite.cif"]
        .map(file)
        .to_vec();
    let (project, job) = started(files.clone());
    let status = job.unwrap().wait();
    assert_eq!((status.kind, status.survey_count), (Kind::Survey, 3));
    let Some(End::Survey { cancelled, .. }) = status.end else {
        panic!("{:?}", status.end);
    };
    assert!(!cancelled);
    let seen: Vec<_> = status.surveyed.iter().map(|row| row.file.clone()).collect();
    assert_eq!(seen, files);
    let good: Vec<_> = status
        .surveyed
        .iter()
        .map(|row| row.answer.is_ok())
        .collect();
    assert_eq!(good, [false, true, true]);
    assert_eq!(project.snapshot().revision, 0);
    assert!(started(Vec::new()).1.is_err());
}

#[test]
fn a_survey_ends_early_when_it_is_told_to() {
    let (_project, job) = started(vec![file("fluorite.cif"); 2000]);
    let job = job.unwrap();
    job.cancel();
    let status = job.wait();
    let Some(End::Survey { cancelled, unused }) = &status.end else {
        panic!("{:?}", status.end);
    };
    assert!(*cancelled && unused.is_empty());
    assert!(status.surveyed.len() < 2000);
}
