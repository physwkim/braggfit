//! Simulated data and what a refinement makes of them.

mod common;
#[path = "../../braggfit-io/tests/support/scratch.rs"]
mod scratch;

use braggfit_project::{Command, End, Method, Project, Reply, Simulation, Steps};

use common::{project, refine, sqrt};

fn simulated(project: &Project, simulation: Simulation) -> Result<braggfit_io::Pattern, String> {
    let request = Command::Simulate {
        revision: None,
        pattern: "pattern".into(),
        simulation,
    };
    match project.execute(request) {
        Ok(Reply::Simulated { data, .. }) => Ok(data),
        Ok(_) => unreachable!("the reply to this request"),
        Err(error) => Err(error.to_string()),
    }
}

fn set(project: &Project, name: &str, value: f64) {
    let name = name.to_owned();
    project.execute(Command::Set { name, value }).unwrap();
}

/// The scale and the constant of the background are free.
fn at_the_truth() -> Project {
    let project = project(20);
    project.execute(sqrt()).unwrap();
    set(&project, "g/scale", 2.0);
    set(&project, "pattern/background/0", 50.0);
    project
}

fn asked(seed: u64) -> Simulation {
    Simulation {
        seed,
        counts: None,
        steps: None,
    }
}

#[test]
fn a_refinement_finds_the_model_and_a_chi2_of_one() {
    for (seed, counts) in [(1, None), (2, Some(1.0e5)), (3, Some(1.0e6))] {
        let project = at_the_truth();
        let made = Simulation {
            counts,
            ..asked(seed)
        };
        let data = simulated(&project, made).unwrap();
        let path = scratch::folder().join(format!("simulated-{seed}.xye"));
        let sigma = data.sigma.as_deref().unwrap();
        let columns = [&data.two_theta[..], &data.intensity, sigma];
        std::fs::write(&path, braggfit_io::table(&["x", "y", "s"], &columns)).unwrap();
        let load = Command::LoadData {
            pattern: "pattern".into(),
            path,
            layout: None,
            frame: None,
            min: None,
            max: None,
            time_of_flight: None,
        };
        project.execute(load).unwrap();
        let End::Refined { outcome, .. } = refine(&project, Method::Rietveld) else {
            panic!("it ends");
        };
        let freedom = (outcome.factors.points - outcome.factors.free) as f64;
        let off = (outcome.factors.chi2 - 1.0) / (2.0 / freedom).sqrt();
        assert!(off.abs() < 4.0, "seed {seed}: χ² {}", outcome.factors.chi2);
        for (name, truth) in [("g/scale", 2.0), ("pattern/background/0", 50.0)] {
            let found = outcome.values.iter().find(|own| own.name == name).unwrap();
            let pull = (found.value - truth) / found.esd.unwrap();
            assert!(pull.abs() < 4.0, "seed {seed}, {name}: {pull}");
        }
    }
}

#[test]
fn a_seed_gives_the_same_data_and_another_one_others() {
    let project = at_the_truth();
    let first = simulated(&project, asked(1)).unwrap();
    assert_eq!(simulated(&project, asked(1)).unwrap(), first);
    assert_ne!(simulated(&project, asked(2)).unwrap(), first);
    assert!(
        first
            .intensity
            .iter()
            .all(|y| y.fract() == 0.0 && *y >= 0.0)
    );
    assert_eq!(
        first.two_theta,
        project.snapshot().experiment.patterns[0]
            .setup
            .data
            .two_theta
    );
}

#[test]
fn steps_take_the_place_of_the_points() {
    let project = at_the_truth();
    let on = |from, to, step| Simulation {
        steps: Some(Steps { from, to, step }),
        ..asked(1)
    };
    let data = simulated(&project, on(15.0, 54.98, 0.01)).unwrap();
    assert_eq!(data.two_theta.len(), 3999);
    let refused = simulated(&project, on(10.0, 54.98, 0.01)).unwrap_err();
    assert!(refused.contains("polynomial"), "{refused}");
}

#[test]
fn what_nobody_can_count_is_refused() {
    let project = at_the_truth();
    for counts in [0.0, -1.0, f64::NAN, 1.0e13] {
        let none = Simulation {
            counts: Some(counts),
            ..asked(1)
        };
        let refused = simulated(&project, none).unwrap_err();
        assert!(refused.contains("counts at the highest point"), "{refused}");
    }
    set(&project, "pattern/background/0", -1.0e6);
    let refused = simulated(&project, asked(1)).unwrap_err();
    assert!(refused.contains("below zero"), "{refused}");
}
