//! Points of the background that are placed in a plot have to be where they were placed.

use std::sync::Arc;

use braggfit::engine::{
    Background, BackgroundSpec, Experiment, Formula, Hump, Humps, Member, Sides, State,
};
use braggfit::project::background::{Find, Pick, add_peak, find, pick, pick_found, points};
use braggfit::project::{Caller, Command, End, Method, Project, Snapshot};

use crate::common::{project, refine, setup, sqrt};

const PATTERN: &str = "pattern";
const FREE: State = State::Free {
    min: None,
    max: None,
};

fn picks(project: &Project, pattern: &str, asked: Pick) -> Result<(), String> {
    let commands = pick(&project.snapshot(), pattern, asked)?;
    let made = project.change(Caller::default(), commands);
    made.map(|_| ()).map_err(|error| error.to_string())
}

fn placed(project: &Project) -> Vec<[f64; 2]> {
    points(&project.snapshot(), PATTERN).unwrap()
}

fn terms(snapshot: &Snapshot) -> usize {
    snapshot.experiment.patterns[0].setup.background_terms
}

/// The background of the calculation at the point of the data nearest to `at`.
fn curve(project: &Project, at: f64) -> f64 {
    let snapshot = project.snapshot();
    let setup = &snapshot.experiment.patterns[0].setup;
    let x = &setup.data.two_theta;
    let near = (0..x.len()).min_by(|a, b| (x[*a] - at).abs().total_cmp(&(x[*b] - at).abs()));
    braggfit::engine::calculate(setup, &snapshot.params)
        .unwrap()
        .background[near.unwrap()]
}

#[test]
fn a_placed_point_is_where_it_was_placed() {
    let project = project(20);
    assert!(placed(&project).is_empty());
    let first = Pick::Add(vec![[50.0, 40.0], [20.0, 60.0]]);
    picks(&project, PATTERN, first).unwrap();
    assert_eq!(terms(&project.snapshot()), 0);
    assert_eq!(placed(&project), [[20.0, 60.0], [50.0, 40.0]]);
    picks(&project, PATTERN, Pick::Add(vec![[30.0, 70.0]])).unwrap();
    picks(&project, PATTERN, Pick::Move(2, [25.0, 55.0])).unwrap();
    let all = [[20.0, 60.0], [25.0, 55.0], [30.0, 70.0]];
    assert_eq!(placed(&project), all);
    for [at, height] in all {
        assert!((curve(&project, at) - height).abs() < 1e-9);
    }
    picks(&project, PATTERN, Pick::Remove(1)).unwrap();
    assert_eq!(placed(&project), [all[0], all[2]]);
    for _ in 0..4 {
        project.execute(Command::Undo).unwrap();
    }
    assert_eq!(terms(&project.snapshot()), 2);
}

#[test]
fn a_refined_point_keeps_its_height_and_its_state_when_another_is_placed() {
    let project = project(20);
    project.execute(sqrt()).unwrap();
    let wrong = [[16.0, 10.0], [54.0, 90.0]];
    picks(&project, PATTERN, Pick::Add(wrong.to_vec())).unwrap();
    let name = "pattern/background/point2".to_owned();
    let state = FREE;
    project.execute(Command::SetState { name, state }).unwrap();
    assert!(matches!(
        refine(&project, Method::Rietveld),
        End::Refined {
            committed: Some(_),
            ..
        }
    ));
    let refined = placed(&project)[1];
    assert!((refined[1] - 90.0).abs() > 5.0, "{refined:?}");

    picks(&project, PATTERN, Pick::Add(vec![[30.0, 50.0]])).unwrap();
    assert_eq!(placed(&project)[2], refined);
    let state = |n: u8| {
        let name = format!("pattern/background/point{n}");
        project.snapshot().params[&name].state.clone()
    };
    assert_eq!(
        [state(1), state(2), state(3)],
        [State::Fixed, State::Fixed, FREE]
    );

    // Back to the height in the model, which the part itself never left.
    let asked = Pick::Move(2, refined);
    picks(&project, PATTERN, asked).unwrap();
    assert_eq!(placed(&project)[2], refined);
    let name = "pattern/background/point1".to_owned();
    project.execute(Command::Set { name, value: 3.0 }).unwrap();
    picks(&project, PATTERN, Pick::Move(0, wrong[0])).unwrap();
    assert_eq!(placed(&project)[0], wrong[0]);
}

#[test]
fn a_point_is_placed_on_top_of_the_other_parts() {
    let project = project(20);
    let debye = BackgroundSpec::Debye {
        wavelength: 1.0,
        distances: vec![2.5],
    };
    let set = Command::SetBackground {
        pattern: PATTERN.into(),
        terms: 1,
        parts: vec![debye.clone()],
        filter: None,
        least: None,
    };
    project.execute(set).unwrap();
    let name = "pattern/background/debye1".to_owned();
    let value = 30.0;
    project.execute(Command::Set { name, value }).unwrap();
    let asked = [[20.0, 60.0], [50.0, 40.0]];
    picks(&project, PATTERN, Pick::Add(asked.to_vec())).unwrap();
    for ([at, height], now) in asked.into_iter().zip(placed(&project)) {
        assert!((now[1] - height).abs() < 1e-9);
        assert!((curve(&project, at) - height).abs() < 1e-9);
    }
    let snapshot = project.snapshot();
    let parts = &snapshot.experiment.patterns[0].setup.background_parts;
    assert_eq!(parts[0].spec(), Some(debye));
}

#[test]
fn a_pattern_among_others_has_its_own_points() {
    let member = |name: &str| Member {
        name: name.into(),
        setup: setup(20),
        weight: 1.0,
    };
    let project = Project::new(Experiment {
        patterns: vec![member("first"), member("second")],
        restraints: Vec::new(),
        restraints_by_chi2: false,
        bodies: Vec::new(),
    })
    .unwrap();
    let asked = vec![[20.0, 60.0], [50.0, 40.0]];
    picks(&project, "second", Pick::Add(asked.clone())).unwrap();
    let name = "second/background/point1".to_owned();
    let state = FREE;
    project.execute(Command::SetState { name, state }).unwrap();
    picks(&project, "second", Pick::Move(1, [40.0, 45.0])).unwrap();
    let snapshot: Arc<Snapshot> = project.snapshot();
    assert_eq!(points(&snapshot, "first").unwrap(), [[0.0; 2]; 0]);
    let now = points(&snapshot, "second").unwrap();
    assert_eq!(now, [[20.0, 60.0], [40.0, 45.0]]);
    assert_eq!(snapshot.params["second/background/point1"].state, FREE);
}

#[test]
fn what_would_not_be_where_it_is_placed_is_refused() {
    let project = project(20);
    let refused = |asked, words: &str| {
        let before = project.snapshot().revision;
        let error = picks(&project, PATTERN, asked).unwrap_err();
        assert!(error.contains(words), "{error}");
        assert_eq!(project.snapshot().revision, before);
    };
    refused(Pick::Add(vec![[20.0, 60.0]]), "needs two");
    refused(Pick::Move(0, [20.0, 60.0]), "no point 1");
    let two = Pick::Add(vec![[20.0, 60.0], [50.0, 40.0]]);
    picks(&project, PATTERN, two).unwrap();
    refused(Pick::Remove(0), "needs two");
    refused(Pick::Move(0, [50.0, 1.0]), "a point at 50");

    let tie = |name: &str, formula: &str| Command::SetState {
        name: name.into(),
        state: State::Tied(Formula::parse(formula).unwrap()),
    };
    let [first, second] = ["pattern/background/point1", "pattern/background/point2"];
    project.execute(tie(second, first)).unwrap();
    refused(Pick::Add(vec![[30.0, 1.0]]), "tied to a point");
    project.execute(tie(second, "g/scale")).unwrap();
    refused(Pick::Move(1, [40.0, 1.0]), "is tied to other");

    let snapshot = project.snapshot();
    let part = snapshot.experiment.patterns[0].setup.background_parts[0].spec();
    let set = |terms, filter| Command::SetBackground {
        pattern: PATTERN.into(),
        terms,
        parts: vec![part.clone().unwrap()],
        filter,
        least: None,
    };
    project.execute(set(2, None)).unwrap();
    refused(Pick::Add(vec![[30.0, 1.0]]), "polynomial of 2 terms");
    project.execute(set(0, Some(300))).unwrap();
    refused(Pick::Add(vec![[30.0, 1.0]]), "Fourier filter");
}

#[test]
fn a_broad_peak_is_added_where_it_is_marked_and_refined_to_the_truth() {
    let mut setup = setup(50);
    let hump = Hump {
        position: 34.0,
        area: 1e8,
        fwhm: Sides::Both(8.0),
        eta: Sides::Both(0.5),
    };
    let broad = Humps::new(&[hump]).unwrap();
    let values: Vec<f64> = broad.parameters().iter().map(|own| own.default).collect();
    let data = Arc::make_mut(&mut setup.data);
    let curve = broad.evaluate(&data.two_theta, &values).value;
    for (y, more) in data.intensity.iter_mut().zip(curve) {
        *y += more;
    }
    let project = Project::new(setup).unwrap();
    let add = |range| {
        let commands = add_peak(&project.snapshot(), PATTERN, range)?;
        let made = project.change(Caller::default(), commands);
        made.map(|_| ()).map_err(|error| error.to_string())
    };
    // From the top of the peak it only falls.
    assert!(add([34.0, 54.0]).unwrap_err().contains("do not rise"));
    assert!(add([90.0, 95.0]).unwrap_err().contains("too few points"));
    add([20.0, 50.0]).unwrap();
    let own = |name: &str| project.snapshot().params[&format!("pattern/background/{name}1")].value;
    assert!((own("position") - 35.0).abs() < 1e-9 && own("area") > 3e7);
    project.execute(sqrt()).unwrap();
    for name in [
        "g/scale",
        "pattern/background/0",
        "pattern/background/position1",
        "pattern/background/area1",
        "pattern/background/fwhm1",
    ] {
        let name = name.to_owned();
        project
            .execute(Command::SetState { name, state: FREE })
            .unwrap();
    }
    refine(&project, Method::Rietveld);
    for (name, truth, near) in [
        ("position", 34.0, 0.05),
        ("area", 1e8, 1e6),
        ("fwhm", 8.0, 0.1),
    ] {
        assert!((own(name) - truth).abs() < near, "{name} {}", own(name));
    }
}

/// A background that falls and has a broad hump, sharp peaks that crowd towards high angles, and
/// counts that scatter.
fn made_up() -> (braggfit::io::Pattern, impl Fn(f64) -> f64) {
    let level = |x: f64| {
        let hump = 300.0 * (-((x - 25.0) / 9.0_f64).powi(2)).exp();
        150.0 + 400.0 * (-x / 20.0_f64).exp() + hump
    };
    let mut data = braggfit::io::Pattern {
        two_theta: (0..11_000).map(|i| 5.0 + 0.01 * f64::from(i)).collect(),
        intensity: Vec::new(),
        sigma: None,
    };
    let mut seed = 7_u64;
    let peaks: Vec<f64> = (1..60).map(|n| 15.0 * f64::from(n).sqrt()).collect();
    for x in &data.two_theta {
        seed = seed.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1);
        let scatter = (seed >> 33) as f64 / f64::from(1_u32 << 31) - 0.5;
        let lines = peaks.iter().map(|at| (-((x - at) / 0.08).powi(2)).exp());
        let counts = level(*x) + 9000.0 * lines.sum::<f64>();
        data.intensity.push(counts + 3.0 * scatter * counts.sqrt());
    }
    (data, level)
}

#[test]
fn points_are_found_on_the_background_and_not_within_peaks() {
    let (data, level) = made_up();
    let excluded = [[60.0, 75.0]];
    for (points, least) in [(15, 12), (40, 30), (100, 60)] {
        let how = Find {
            points,
            ..Find::default()
        };
        let found = find(&data, &excluded, how).unwrap();
        assert!((least..=points).contains(&found.len()), "{}", found.len());
        for [at, height] in found {
            let off = height - level(at);
            assert!(off.abs() < 0.1 * level(at), "{points}: {off} at {at}");
            assert!(!(60.0..=75.0).contains(&at), "{at}");
        }
    }
    let how = Find {
        from: Some(20.0),
        to: Some(50.0),
        ..Find::default()
    };
    let found = find(&data, &[], how).unwrap();
    assert!(found.iter().all(|[at, _]| (20.0..=50.0).contains(at)));
    let none = Find {
        from: Some(20.0),
        to: Some(20.5),
        ..Find::default()
    };
    assert!(find(&data, &[], none).unwrap_err().contains("too few"));
}

#[test]
fn found_points_replace_those_that_are_there() {
    let project = project(20);
    let first = Pick::Add(vec![[50.0, 40.0], [20.0, 60.0]]);
    picks(&project, PATTERN, first).unwrap();
    let snapshot = project.snapshot();
    let how = Find {
        points: 4,
        ..Find::default()
    };
    let commands = pick_found(&snapshot, PATTERN, how).unwrap();
    project.change(Caller::default(), commands).unwrap();
    let data = &snapshot.experiment.patterns[0].setup.data;
    let found = find(data, &[], how).unwrap();
    for (now, wanted) in placed(&project).iter().zip(&found) {
        assert!((now[0] - wanted[0]).abs() < 1e-3 && (now[1] - wanted[1]).abs() < 1e-9);
    }
    assert_eq!(placed(&project).len(), found.len());
}
