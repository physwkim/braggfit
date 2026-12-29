//! G(r) loaded into a pattern of angles.

mod common;
#[path = "../../braggfit-io/tests/support/scratch.rs"]
mod scratch;

use std::path::{Path, PathBuf};
use std::sync::Arc;

use braggfit_engine::{
    PairDistribution, Params, Radiation, Sampling, Sheet, Sphere, State, TermSpec,
};
use braggfit_project::{Command, End, Method, Project, Reply};

use common::{project, refine, sqrt};

const PATTERN: &str = "pattern";

fn pairs() -> PairDistribution {
    PairDistribution {
        qmax: Some(20.0),
        within: 2.0,
        molecules: Vec::new(),
        exponential: false,
        spheres: vec![Sphere {
            phase: 0,
            diameter: 60.0,
            degree: Some(4),
        }],
        sheets: Vec::new(),
    }
}

fn path(name: &str) -> PathBuf {
    scratch::folder().join(format!("pairs-{name}"))
}

fn write(name: &str, r: &[f64], g: &[f64]) -> PathBuf {
    let path = path(name);
    let lines = r.iter().zip(g).map(|(r, g)| format!("{r:.2} {g:.9}\n"));
    std::fs::write(&path, lines.collect::<String>()).unwrap();
    path
}

fn load(path: &Path, max: Option<f64>) -> Command {
    load_as(path, max, pairs())
}

fn load_as(path: &Path, max: Option<f64>, pairs: PairDistribution) -> Command {
    Command::LoadPairs {
        pattern: PATTERN.into(),
        path: path.to_owned(),
        layout: None,
        min: Some(1.0),
        max,
        pairs,
    }
}

fn set(project: &Project, name: &str, value: f64) {
    let name = name.into();
    project.execute(Command::Set { name, value }).unwrap();
}

/// G(r) of the structure of the project at other values than it starts with.
fn made(project: &Project, truth: &[(&str, f64)]) -> PathBuf {
    made_as(project, "made", pairs(), truth)
}

fn made_as(
    project: &Project,
    name: &str,
    pairs: PairDistribution,
    truth: &[(&str, f64)],
) -> PathBuf {
    let r: Vec<f64> = (0..700).map(|i| 1.0 + 0.02 * f64::from(i)).collect();
    let flat = write(&format!("{name}-flat"), &r, &vec![0.0; r.len()]);
    project.execute(load_as(&flat, None, pairs)).unwrap();
    let now = project.snapshot();
    let mut params = Params::clone(&now.params);
    for (name, value) in truth {
        params.get_mut(*name).unwrap().value = *value;
    }
    let all = braggfit_engine::calculate_all(&*now.experiment, &params).unwrap();
    write(name, &r, &all[0].calculated)
}

#[test]
fn the_thickness_of_sheets_is_refined() {
    let truth = [("g/scale", 1.3), ("g/a", 6.02), ("g/thickness", 14.0)];
    let project = project(50);
    let pairs = PairDistribution {
        spheres: Vec::new(),
        sheets: vec![Sheet {
            phase: 0,
            thickness: 20.0,
        }],
        ..pairs()
    };
    let path = made_as(&project, "sheets", pairs.clone(), &truth);
    project.execute(load_as(&path, None, pairs)).unwrap();
    for (name, _) in truth {
        let (name, state) = (
            name.into(),
            State::Free {
                min: None,
                max: None,
            },
        );
        project.execute(Command::SetState { name, state }).unwrap();
    }
    refine(&project, Method::Rietveld);
    let now = project.snapshot();
    for (name, value) in truth {
        let found = now.params[name].value;
        assert!((found / value - 1.0).abs() < 1.0e-3, "{name} {found}");
    }
    let shown = PairDistribution::of(&now.experiment.patterns[0].setup).unwrap();
    assert_eq!(shown.sheets[0].thickness, now.params["g/thickness"].value);
}

#[test]
fn a_pattern_becomes_g_of_r_and_is_refined_and_saved() {
    let truth = [
        ("g/scale", 1.3),
        ("g/a", 6.02),
        ("pattern/qdamp", 0.05),
        ("g/delta2", 1.0),
        ("g/diameter", 45.0),
    ];
    let project = project(50);
    let own = project.snapshot().experiment.patterns[0].setup.radiation;
    let path = made(&project, &truth);
    project.execute(load(&path, Some(14.0))).unwrap();
    let now = project.snapshot();
    let setup = &now.experiment.patterns[0].setup;
    assert_eq!(PairDistribution::of(setup), Some(pairs()));
    assert_eq!(setup.radiation, own);
    assert_eq!((setup.background_terms, setup.terms.len()), (0, 1));
    assert_eq!(setup.data.two_theta.last(), Some(&14.0));

    set(&project, "pattern/qdamp", 0.03);
    for (name, _) in truth {
        project
            .execute(Command::SetState {
                name: name.into(),
                state: State::Free {
                    min: None,
                    max: None,
                },
            })
            .unwrap();
    }
    let end = refine(&project, Method::Rietveld);
    let converged = matches!(
        &end,
        End::Refined {
            committed: Some(_),
            ..
        }
    );
    assert!(converged, "{end:?}");
    let now = project.snapshot();
    for (name, value) in truth {
        let found = now.params[name].value;
        assert!((found / value - 1.0).abs() < 1.0e-3, "{name} {found}");
    }
    let shown = PairDistribution::of(&now.experiment.patterns[0].setup).unwrap();
    let listed = Command::Reflections { revision: None };
    let Ok(Reply::Reflections { patterns, .. }) = project.execute(listed) else {
        panic!("no list");
    };
    assert_eq!((patterns.len(), patterns[0].list.len()), (1, 0));
    // What the pattern is made with is what was refined.
    assert_eq!(shown.spheres[0].diameter, now.params["g/diameter"].value);

    for name in ["saved.json", "saved.h5"] {
        let path = self::path(name);
        let save = Command::Save { path: path.clone() };
        project.execute(save).unwrap();
        let again = Project::open(&path).unwrap().snapshot();
        assert_eq!(again.params, now.params);
        let setup = &again.experiment.patterns[0].setup;
        assert_eq!(PairDistribution::of(setup).as_ref(), Some(&shown));
    }

    // The next file of the same kind keeps what this one was told.
    let next = Command::LoadData {
        pattern: PATTERN.into(),
        path,
        layout: None,
        frame: None,
        min: None,
        max: Some(10.0),
        time_of_flight: None,
    };
    project.execute(next).unwrap();
    let last = project.snapshot();
    assert_eq!(last.params["g/diameter"], now.params["g/diameter"]);
}

#[test]
fn what_g_of_r_has_no_use_for_is_refused() {
    let project = project(5);
    let path = made(&project, &[]);
    project.execute(load(&path, None)).unwrap();
    let pattern = || PATTERN.to_owned();
    let refused = |command, wanted: &str| {
        let found = project.execute(command).unwrap_err().to_string();
        assert!(found.contains(wanted), "{found}");
    };
    refused(sqrt(), "the weights of counts");
    refused(
        Command::SetTerms {
            pattern: pattern(),
            terms: Vec::new(),
        },
        "G(r) comes and goes with its data",
    );
    refused(
        Command::SetTerms {
            pattern: pattern(),
            terms: vec![
                TermSpec::PairDistribution(pairs()),
                TermSpec::Offset { radius_mm: 200.0 },
            ],
        },
        "G(r) cannot have corrections",
    );
    refused(
        Command::SetSampling {
            pattern: pattern(),
            sampling: Sampling::Bins { width: 0.02 },
        },
        "G(r) cannot have bins",
    );
    refused(
        Command::SetRadiation {
            pattern: pattern(),
            radiation: Radiation::Electron,
        },
        "G(r) cannot have electrons",
    );
    let now = Arc::clone(&project.snapshot());
    let wanted = braggfit_engine::initial_parameters(&*now.experiment).unwrap();
    assert!(wanted.keys().eq(now.params.keys()));
}

#[test]
fn the_pairs_of_g_of_r_are_listed() {
    let project = project(5);
    let listed = |phase, reach| {
        let now = project.snapshot();
        braggfit_project::pairs::listed(&now, PATTERN, phase, reach)
    };
    assert!(listed(None, None).is_err_and(|error| error.contains("is no G(r)")));
    let path = made(&project, &[]);
    project.execute(load(&path, Some(9.0))).unwrap();
    let own = listed(None, None).unwrap();
    assert_eq!(own.reach, 9.0);
    assert!(own.list.iter().all(|pair| pair.phase == "g"));
    let rises = own
        .list
        .windows(2)
        .all(|two| two[0].distance <= two[1].distance);
    assert!(rises && own.list[0].count > 0.0);
    let text = braggfit_project::pairs::text(&own);
    assert_eq!(text.lines().count(), 4 + own.list.len());
    assert!(listed(Some("other"), None).is_err_and(|error| error.contains("has no phase")));
    assert!(listed(Some("g"), Some(0.0)).is_err_and(|error| error.contains("above 0")));
}
