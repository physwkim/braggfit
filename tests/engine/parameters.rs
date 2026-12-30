//! One test per boundary of what a parameter can be.

use std::path::Path;
use std::sync::Arc;

use braggfit::engine::*;
use braggfit::io::Pattern;

const FREE: State = State::Free {
    min: None,
    max: None,
};

/// Noise-free data of the general crystal at 1 Å, and the values that made them.
fn exact() -> (Setup, Params) {
    let two_theta: Vec<f64> = (0..2000).map(|i| 12.0 + 0.02 * f64::from(i)).collect();
    let cif = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/engine/data/general.cif");
    let mut setup = Setup {
        data: Arc::new(Pattern {
            intensity: vec![10.0; two_theta.len()],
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
        phases: vec![Phase::from_cif("g", &cif).unwrap()],
        background_terms: 1,
        background_parts: Vec::new(),
        background_filter: None,
        background_least: None,
        max_iterations: 100,
        terms: Vec::new(),
    };
    let mut truth = initial_parameters(&setup).unwrap();
    truth.get_mut("g/scale").unwrap().value = 0.01;
    truth.get_mut("g/Pb1/uiso").unwrap().value = 0.012;
    truth.get_mut("pattern/background/0").unwrap().value = 20.0;
    Arc::make_mut(&mut setup.data).intensity = calculate(&setup, &truth).unwrap().calculated;
    (setup, truth)
}

fn start(truth: &Params, changes: &[(&str, f64, State)]) -> Params {
    let mut params = truth.clone();
    for (name, value, state) in changes {
        *params.get_mut(*name).unwrap() = Param {
            value: *value,
            state: state.clone(),
        };
    }
    params
}

fn fit(setup: &Setup, params: &Params) -> Outcome {
    let outcome = rietveld(setup, params, &Control::default()).unwrap();
    assert_eq!(outcome.status, Status::Converged);
    outcome
}

fn result<'a>(outcome: &'a Outcome, name: &str) -> &'a Value {
    outcome.values.iter().find(|v| v.name == name).unwrap()
}

fn bounds(min: f64, max: f64) -> State {
    State::Free {
        min: Some(min),
        max: Some(max),
    }
}

#[test]
fn only_scale_and_background_come_from_the_data() {
    let (setup, _) = exact();
    let (bare, estimated) = (
        parameters(&setup).unwrap(),
        initial_parameters(&setup).unwrap(),
    );
    assert!(bare.keys().eq(estimated.keys()));
    let differ = estimated
        .iter()
        .filter(|(name, param)| bare[*name] != **param);
    let differ: Vec<_> = differ.map(|(name, _)| name.as_str()).collect();
    assert_eq!(differ, ["g/scale", "pattern/background/0"]);
}

#[test]
fn bounds_that_do_not_bind_change_nothing() {
    let (setup, truth) = exact();
    let run = |uiso, x| {
        let changes = [
            ("g/scale", 0.011, FREE),
            ("g/Pb1/uiso", 0.008, uiso),
            ("pattern/X", 0.012, x),
        ];
        fit(&setup, &start(&truth, &changes))
    };
    let (free, bounded) = (run(FREE, FREE), run(bounds(0.0, 0.05), bounds(0.001, 0.05)));
    for name in ["g/scale", "g/Pb1/uiso", "pattern/X"] {
        let (free, bounded) = (result(&free, name), result(&bounded, name));
        let esd = free.esd.unwrap();
        assert!(
            (free.value - truth[name].value).abs() < 0.01 * esd,
            "{name}"
        );
        assert!((free.value - bounded.value).abs() < 0.01 * esd, "{name}");
        assert!((bounded.esd.unwrap() / esd - 1.0).abs() < 1e-3, "{name}");
        assert!(!bounded.at_bound);
    }
}

/// The rest of the fit must be the one with the parameter fixed at its bound. `pattern/X` also
/// takes part in the condition that all widths are positive.
#[test]
fn a_parameter_stops_at_its_bound() {
    let (setup, truth) = exact();
    for (name, bound, free, end) in [
        ("g/Pb1/uiso", 0.010, bounds(0.0, 0.010), "upper limit 0.01"),
        ("pattern/X", 0.011, bounds(0.011, 0.05), "lower limit 0.011"),
    ] {
        let begin = if name == "pattern/X" { 0.02 } else { 0.005 };
        let run = |value, state| {
            let changes = [
                ("g/scale", 0.011, FREE),
                ("pattern/W", 0.0012, FREE),
                (name, value, state),
            ];
            fit(&setup, &start(&truth, &changes))
        };
        let (stopped, fixed) = (run(begin, free), run(bound, State::Fixed));
        let held = result(&stopped, name);
        assert_eq!((held.value, held.at_bound), (bound, true));
        assert_eq!(held.held_by, [format!("the {end} of {name}")]);
        assert!(held.esd.is_none());
        for other in ["g/scale", "pattern/W"] {
            let (a, b) = (result(&stopped, other), result(&fixed, other));
            assert!((a.value - b.value).abs() < 0.01 * b.esd.unwrap(), "{other}");
            assert!((a.esd.unwrap() / b.esd.unwrap() - 1.0).abs() < 1e-3);
        }
    }
}

/// The data ask for a Lorentzian width below zero at their end: neither X nor Y has a limit there.
#[test]
fn a_condition_on_two_parameters_is_told_as_one() {
    let (mut setup, mut truth) = exact();
    truth.get_mut("pattern/X").unwrap().value = 0.03;
    Arc::make_mut(&mut setup.data).intensity = calculate(&setup, &truth).unwrap().calculated;
    let changes = [
        ("g/scale", 0.0101, FREE),
        ("pattern/U", 0.05, State::Fixed),
        ("pattern/X", 0.03, FREE),
        ("pattern/Y", 0.0, FREE),
    ];
    let outcome = fit(&setup, &start(&truth, &changes));
    for name in ["pattern/X", "pattern/Y"] {
        let held = result(&outcome, name);
        assert!(held.at_bound);
        let [told] = held.held_by.as_slice() else {
            panic!("{:?}", held.held_by);
        };
        let start =
            "the condition on pattern/X and pattern/Y: a step further, U, V, W, X, Y give no";
        assert!(told.starts_with(start), "{told}");
    }
    assert!(!result(&outcome, "g/scale").at_bound);
}

/// Peaks narrower than the X that is fixed: no W makes up for it.
#[test]
fn a_width_at_its_bound_names_the_fixed_ones_to_free() {
    let (mut setup, mut truth) = exact();
    for (name, value) in [
        ("U", 0.0),
        ("V", 0.0),
        ("W", 2e-5),
        ("X", 0.002),
        ("Y", 0.0),
    ] {
        truth.get_mut(&format!("pattern/{name}")).unwrap().value = value;
    }
    Arc::make_mut(&mut setup.data).intensity = calculate(&setup, &truth).unwrap().calculated;
    let told = |x: f64, y| {
        let changes = [
            ("g/scale", 0.01, FREE),
            ("pattern/W", 1e-3, FREE),
            ("pattern/X", x, State::Fixed),
            ("pattern/Y", 0.0, y),
        ];
        let warnings = fit(&setup, &start(&truth, &changes)).warnings;
        let told = warnings.into_iter().find(|text| text.contains("next"));
        told.map(|text| text.split("; ").nth(1).unwrap().to_owned())
    };
    let rest = "free pattern/X, pattern/Y, pattern/U, pattern/V next";
    assert_eq!(told(0.06, State::Fixed).as_deref(), Some(rest));
    assert_eq!(told(0.002, State::Fixed), None);
}

#[test]
fn a_fit_that_stops_early_is_not_yet_at_the_bound_ahead() {
    let (mut setup, truth) = exact();
    setup.max_iterations = 0;
    let changes = [("g/Pb1/uiso", 0.005, bounds(0.0, 0.010))];
    let outcome = rietveld(&setup, &start(&truth, &changes), &Control::default()).unwrap();
    assert_ne!(outcome.status, Status::Converged);
    let ahead = result(&outcome, "g/Pb1/uiso");
    assert_eq!((ahead.value, ahead.at_bound), (0.005, false));
    assert!(ahead.held_by.is_empty());
}

/// Data that ask for a negative value: PhaseSmith refuses one, so the fit has to end at zero.
#[test]
fn scale_occupancy_and_displacement_stop_at_zero() {
    let (mut setup, truth) = exact();
    setup.phases.push(setup.phases[0].clone());
    setup.phases[1].name = "h".into();
    let mut truth = {
        let mut both = initial_parameters(&setup).unwrap();
        both.extend(truth);
        both
    };
    truth.get_mut("h/scale").unwrap().value = 0.0;
    truth.get_mut("h/a").unwrap().value *= 1.02;
    let clean = setup.data.intensity.clone();
    let mut parameters = truth.clone();
    parameters.get_mut("h/scale").unwrap().value = 0.001;
    let impurity = calculate(&setup, &parameters).unwrap().calculated;
    for (name, begin) in [("g/Pb1/uiso", 0.005), ("g/O1/occ", 0.5), ("h/scale", 0.001)] {
        Arc::make_mut(&mut setup.data).intensity = match name {
            "h/scale" => clean
                .iter()
                .zip(&impurity)
                .map(|(c, i)| 1.1 * c - 0.1 * i)
                .collect(),
            "g/Pb1/uiso" => (clean.iter().zip(&setup.data.two_theta))
                .map(|(c, t)| c * (0.04 * (t / 2.0).to_radians().sin().powi(2) * 79.0).exp())
                .collect(),
            _ => {
                let mut absent = truth.clone();
                absent.get_mut(name).unwrap().value = 0.0;
                let without = calculate(&setup, &absent).unwrap().calculated;
                clean
                    .iter()
                    .zip(&without)
                    .map(|(c, w)| 1.1 * w - 0.1 * c)
                    .collect()
            }
        };
        let changes = [("g/scale", 0.011, FREE), (name, begin, FREE)];
        let outcome = fit(&setup, &start(&truth, &changes));
        let held = result(&outcome, name);
        assert_eq!((held.value, held.at_bound), (0.0, true), "{name}");
        assert_eq!(held.held_by, [format!("the lower limit 0 of {name}")]);
    }
}

#[test]
fn bounds_without_the_start_value_are_rejected() {
    let (setup, truth) = exact();
    for state in [bounds(0.1, 0.2), bounds(0.05, 0.0), bounds(f64::NAN, 1.0)] {
        let params = start(&truth, &[("g/Pb1/uiso", 0.012, state)]);
        for method in [rietveld, lebail] {
            let error = method(&setup, &params, &Control::default()).unwrap_err();
            assert!(error.to_string().contains("g/Pb1/uiso starts at 0.012"));
        }
    }
}

#[test]
fn a_refusal_names_only_the_limit_that_is_broken() {
    let (setup, truth) = exact();
    let free = |min, max| State::Free { min, max };
    for (state, fault) in [
        (free(Some(0.02), None), "below the lower limit 0.02"),
        (free(None, Some(0.01)), "above the upper limit 0.01"),
    ] {
        let params = start(&truth, &[("g/Pb1/uiso", 0.012, state)]);
        let error = rietveld(&setup, &params, &Control::default()).unwrap_err();
        let expected = format!("g/Pb1/uiso starts at 0.012, {fault}");
        assert!(error.to_string().ends_with(&expected), "{error}");
    }
}

fn tied(text: &str) -> State {
    State::Tied(Formula::parse(text).unwrap())
}

/// The two occupancies sum to 1.5 and `S1/uiso` follows through a chain.
const OCCUPANCIES: [(&str, &str); 3] = [
    ("g/S1/occ", "1.5 - {g/Pb1/occ}"),
    ("g/S1/uiso", "{g/S1/occ} * {g/Pb1/uiso} / 0.5"),
    ("g/Pb1/z", "g/Pb1/x"),
];

#[test]
fn tied_parameters_follow_through_a_chain() {
    let (mut setup, mut truth) = exact();
    truth.get_mut("g/Pb1/occ").unwrap().value = 0.9;
    for (name, text) in OCCUPANCIES {
        truth.get_mut(name).unwrap().state = tied(text);
    }
    Arc::make_mut(&mut setup.data).intensity = calculate(&setup, &truth).unwrap().calculated;
    let changes = [
        ("g/scale", 0.0101, FREE),
        ("g/Pb1/occ", 0.92, FREE),
        ("g/Pb1/uiso", 0.010, FREE),
        ("g/Pb1/x", truth["g/Pb1/x"].value + 0.004, FREE),
    ];
    let outcome = fit(&setup, &start(&truth, &changes));
    let value = |name| result(&outcome, name).value;
    let esd = |name| result(&outcome, name).esd.unwrap();
    for (name, ..) in changes {
        let off = value(name) - truth[name].value;
        assert!(off.abs() < 0.01 * esd(name), "{name} {off}");
    }
    let [occupancy, u] = ["g/S1/occ", "g/Pb1/uiso"].map(value);
    assert!((occupancy - (1.5 - value("g/Pb1/occ"))).abs() < 1e-12);
    assert!((value("g/S1/uiso") - occupancy * u / 0.5).abs() < 1e-12);
    assert!((esd("g/S1/occ") / esd("g/Pb1/occ") - 1.0).abs() < 1e-9);
    assert!((esd("g/Pb1/z") / esd("g/Pb1/x") - 1.0).abs() < 1e-9);
}

/// `pattern/H_L` cannot be negative: the one it is tied to stops where the tied one would be.
#[test]
fn a_limit_of_a_tied_parameter_holds_its_source() {
    let (mut setup, _) = exact();
    setup.axial = Some([0.0, 0.0]);
    let mut truth = initial_parameters(&setup).unwrap();
    truth.get_mut("g/scale").unwrap().value = 0.01;
    for formula in [
        "{pattern/S_L} - 0.01",
        "2 * {pattern/S_L} * {pattern/S_L} - 0.0002",
    ] {
        let changes = [
            ("g/scale", 0.011, FREE),
            ("pattern/S_L", 0.03, FREE),
            ("pattern/H_L", 0.0, tied(formula)),
        ];
        Arc::make_mut(&mut setup.data).intensity = calculate(&setup, &truth).unwrap().calculated;
        let outcome = fit(&setup, &start(&truth, &changes));
        let [source, target] = ["pattern/S_L", "pattern/H_L"].map(|name| result(&outcome, name));
        assert!((source.value - 0.01).abs() < 1e-7, "{}", source.value);
        assert!((0.0..1e-7).contains(&target.value), "{}", target.value);
        assert!(source.at_bound && target.at_bound);
        let told = "the condition on pattern/S_L: a step further, pattern/H_L is below 0";
        assert_eq!(
            (&source.held_by, &target.held_by),
            (&vec![told.into()], &source.held_by)
        );
        assert!(source.esd.is_none() && target.esd.is_none());
    }
}

/// The data ask for occupancies of 0.9 and 0.6, the second made of the first.
#[test]
fn a_tie_with_limits_keeps_what_comes_out_within_them() {
    let (mut setup, mut truth) = exact();
    truth.get_mut("g/Pb1/occ").unwrap().value = 0.9;
    truth.get_mut("g/S1/occ").unwrap().value = 0.6;
    Arc::make_mut(&mut setup.data).intensity = calculate(&setup, &truth).unwrap().calculated;
    let changes = |limits: &str| {
        [
            ("g/scale", 0.0101, FREE),
            ("g/Pb1/occ", 0.95, FREE),
            (
                "g/S1/occ",
                0.0,
                tied(&format!("1.5 - {{g/Pb1/occ}}{limits}")),
            ),
        ]
    };
    let outcome = fit(&setup, &start(&truth, &changes(" from 0 to 1")));
    let inside = result(&outcome, "g/S1/occ");
    assert!((inside.value - 0.6).abs() < 1e-6 && !inside.at_bound);

    let outcome = fit(&setup, &start(&truth, &changes(" to 0.57")));
    let [source, target] = ["g/Pb1/occ", "g/S1/occ"].map(|name| result(&outcome, name));
    assert!((source.value - 0.93).abs() < 1e-7, "{}", source.value);
    assert!(target.at_bound && target.value <= 0.57 && target.esd.is_none());
    let told = "the condition on g/Pb1/occ: a step further, g/S1/occ is above 0.57";
    assert_eq!(target.held_by, [told]);

    let error = rietveld(
        &setup,
        &start(&truth, &changes(" from 0.6")),
        &Control::default(),
    );
    let error = error.unwrap_err().to_string();
    assert!(error.contains("g/S1/occ starts at 0.55"), "{error}");
    assert!(
        error.contains("below the lower limit 0.6 of its tie"),
        "{error}"
    );
}

/// Data that ask for a Uiso below zero get one only where the user has let it go there.
#[test]
fn a_displacement_goes_below_zero_where_the_user_allows_it() {
    let (mut setup, mut truth) = exact();
    truth.get_mut("g/Pb1/uiso").unwrap().value = -0.002;
    truth.get_mut("g/S1/uiso").unwrap().value = -0.001;
    let made = calculate(&setup, &truth).unwrap();
    Arc::make_mut(&mut setup.data).intensity = made.calculated;
    let unphysical = |warnings: &[String]| {
        let found = warnings.iter().filter(|w| w.contains("not physical"));
        found
            .map(|w| w.split(':').next().unwrap().to_owned())
            .collect::<Vec<_>>()
    };
    assert_eq!(unphysical(&made.warnings), ["g/Pb1", "g/S1"]);

    let sulphur = tied("{g/Pb1/uiso} + 0.001");
    let changes = |state| {
        [
            ("g/scale", 0.0101, FREE),
            ("g/Pb1/uiso", 0.004, state),
            ("g/S1/uiso", 0.0, sulphur.clone()),
        ]
    };
    for state in [FREE, bounds(0.0, 0.05)] {
        let outcome = fit(&setup, &start(&truth, &changes(state)));
        let lead = result(&outcome, "g/Pb1/uiso");
        assert!(lead.at_bound && (0.0..1.0e-9).contains(&lead.value));
        assert!(unphysical(&outcome.warnings).is_empty());
    }
    let outcome = fit(&setup, &start(&truth, &changes(bounds(-0.05, 0.05))));
    for name in ["g/scale", "g/Pb1/uiso", "g/S1/uiso"] {
        let found = result(&outcome, name);
        let off = found.value - truth[name].value;
        assert!(off.abs() < 0.01 * found.esd.unwrap(), "{name} {off}");
    }
    assert_eq!(unphysical(&outcome.warnings), ["g/Pb1", "g/S1"]);
    let outcome = fit(&setup, &start(&truth, &changes(bounds(-0.0015, 0.05))));
    let lead = result(&outcome, "g/Pb1/uiso");
    assert!(lead.at_bound && (lead.value + 0.0015).abs() < 1.0e-9);

    // What the user fixes there stays, and what is tied to it follows.
    let fixed = [
        ("g/scale", 0.0101, FREE),
        ("g/Pb1/uiso", -0.002, State::Fixed),
        ("g/S1/uiso", 0.0, sulphur.clone()),
    ];
    let outcome = fit(&setup, &start(&truth, &fixed));
    assert_eq!(result(&outcome, "g/S1/uiso").value, -0.001);
    assert_eq!(unphysical(&outcome.warnings), ["g/Pb1", "g/S1"]);

    let freed = [("g/Pb1/uiso", -0.002, FREE)];
    let error = rietveld(&setup, &start(&truth, &freed), &Control::default()).unwrap_err();
    assert!(
        error
            .to_string()
            .contains("starts at -0.002, below the lower limit 0 of the model"),
        "{error}"
    );
    // No scale follows.
    let scale = start(&truth, &[("g/scale", -0.01, bounds(-1.0, 1.0))]);
    let error = rietveld(&setup, &scale, &Control::default()).unwrap_err();
    assert!(error.to_string().contains("starts at -0.01"), "{error}");
}

#[test]
fn an_occupancy_goes_below_zero_where_the_user_allows_it() {
    let (mut setup, mut truth) = exact();
    truth.get_mut("g/S1/occ").unwrap().value = -0.2;
    let made = calculate(&setup, &truth).unwrap();
    Arc::make_mut(&mut setup.data).intensity = made.calculated;
    let told = |warnings: &[String]| {
        let text = "g/S1: the occupancy is -0.20000, and one below zero is not physical";
        warnings.iter().any(|warning| warning == text)
    };
    assert!(told(&made.warnings), "{:?}", made.warnings);

    let from = |value, state| {
        start(
            &truth,
            &[("g/scale", 0.0101, FREE), ("g/S1/occ", value, state)],
        )
    };
    let outcome = fit(&setup, &from(0.1, FREE));
    let own = result(&outcome, "g/S1/occ");
    assert!(own.at_bound && (0.0..1.0e-9).contains(&own.value));
    assert!(!told(&outcome.warnings));
    for value in [0.1, -0.1] {
        let outcome = fit(&setup, &from(value, bounds(-1.0, 1.0)));
        for name in ["g/scale", "g/S1/occ"] {
            let found = result(&outcome, name);
            let off = found.value - truth[name].value;
            assert!(off.abs() < 0.01 * found.esd.unwrap(), "{name} {off}");
        }
        assert!(told(&outcome.warnings), "{:?}", outcome.warnings);
    }
    let fixed = fit(&setup, &from(-0.2, State::Fixed));
    assert!(told(&fixed.warnings), "{:?}", fixed.warnings);
    let error = rietveld(&setup, &from(-0.1, FREE), &Control::default()).unwrap_err();
    let told = "g/S1/occ starts at -0.1, below the lower limit 0 of the model";
    assert!(error.to_string().contains(told), "{error}");
}

/// Boron of LaB6 sits at (x, ½, ½) of a cubic cell: x moves, the others are not parameters.
#[test]
fn symmetry_removes_what_it_fixes() {
    let (mut setup, _) = exact();
    let cif = Path::new(env!("CARGO_MANIFEST_DIR")).join("examples/LaB6.cif");
    setup.phases = vec![Phase::from_cif("L", &cif).unwrap()];
    let mut params = initial_parameters(&setup).unwrap();
    let names: Vec<&str> = (params.keys())
        .filter_map(|name| name.strip_prefix("L/"))
        .collect();
    assert_eq!(
        names,
        ["B/occ", "B/uiso", "B/x", "La/occ", "La/uiso", "a", "scale"]
    );
    params.get_mut("L/La/uiso").unwrap().state = tied("{L/B/y} / 100");
    for (name, message) in [
        ("L/B/y", "L/B/y is fixed at 0.5 by symmetry"),
        ("L/La/x", "L/La/x is fixed at 0 by symmetry"),
        ("L/b", "L/b follows L/a by symmetry"),
        ("L/gamma", "L/gamma is fixed at 90 by symmetry"),
        ("L/C/x", "unknown parameter L/C/x"),
        ("L/B/q", "unknown parameter L/B/q"),
    ] {
        let error = explain(&setup, EngineError::UnknownParameter(name.into()));
        assert!(error.to_string().starts_with(message), "{error}");
        params.insert(
            name.into(),
            Param {
                value: 0.1,
                state: tied("L/B/x"),
            },
        );
    }
    for method in [rietveld, lebail] {
        assert!(method(&setup, &params, &Control::default()).is_err());
    }
}

fn with_cif(cif: &str) -> Setup {
    let (mut setup, _) = exact();
    let cif = Path::new(env!("CARGO_MANIFEST_DIR")).join(cif);
    setup.phases = vec![Phase::from_cif("w", &cif).unwrap()];
    setup
}

/// Zn and O of wurtzite sit on 3m: U22 = U11 and U12 = U11 / 2, U13 = U23 = 0. The B12 of O in
/// the file breaks this.
#[test]
fn a_tensor_keeps_the_symmetry_of_its_site() {
    let setup = with_cif("tests/engine/data/wurtzite.cif");
    let params = initial_parameters(&setup).unwrap();
    let names: Vec<&str> = (params.keys())
        .filter_map(|name| name.strip_prefix("w/Zn1/"))
        .collect();
    assert_eq!(names, ["occ", "u11", "u33", "z"]);
    let b = |value: f64| value / (8.0 * std::f64::consts::PI.powi(2));
    assert!((params["w/Zn1/u11"].value - b(0.8)).abs() < 1e-12);
    assert!((params["w/Zn1/u33"].value - b(0.6)).abs() < 1e-12);

    let calculation = calculate(&setup, &params).unwrap();
    let warned: Vec<_> = (calculation.warnings.iter())
        .filter(|warning| warning.contains("site symmetry"))
        .collect();
    assert_eq!(warned.len(), 1, "{warned:?}");
    assert!(warned[0].starts_with("w/O1"), "{warned:?}");

    for (name, message) in [
        ("w/Zn1/u22", "w/Zn1/u22 follows w/Zn1/u11 by symmetry"),
        ("w/Zn1/u12", "w/Zn1/u12 follows w/Zn1/u11 by symmetry"),
        ("w/Zn1/u13", "w/Zn1/u13 is fixed at 0 by symmetry"),
        ("w/Zn1/uiso", "w/Zn1 is anisotropic"),
    ] {
        let error = explain(&setup, EngineError::UnknownParameter(name.into()));
        assert!(error.to_string().starts_with(message), "{error}");
    }
    let error = explain(
        &with_cif("tests/engine/data/general.cif"),
        EngineError::UnknownParameter("w/Pb1/u11".into()),
    );
    assert!(error.to_string().starts_with("w/Pb1 is isotropic"));
}

#[test]
fn a_refined_tensor_is_written_back_and_reported_if_not_positive_definite() {
    let mut setup = with_cif("tests/engine/data/wurtzite.cif");
    let mut truth = initial_parameters(&setup).unwrap();
    for (name, value) in [
        ("w/scale", 1.0),
        ("w/Zn1/u11", 0.012),
        ("w/Zn1/u33", -0.002),
        ("pattern/background/0", 50.0),
    ] {
        truth.get_mut(name).unwrap().value = value;
    }
    Arc::make_mut(&mut setup.data).intensity = calculate(&setup, &truth).unwrap().calculated;
    let params = start(
        &truth,
        &[
            ("w/scale", 0.9, FREE),
            ("w/Zn1/u11", 0.01, FREE),
            ("w/Zn1/u33", 0.01, FREE),
        ],
    );
    let outcome = fit(&setup, &params);
    let site = &outcome.patterns[0].phases[0].sites()[0];
    let expected = [0.012, 0.012, -0.002, 0.0, 0.0, 0.006];
    for (u, expected) in site.u_aniso.unwrap().into_iter().zip(expected) {
        assert!((u - expected).abs() < 1e-7, "{u} {expected}");
    }
    // A third of the trace: the axes of the plane share U11.
    assert!((site.u_iso.unwrap() - (2.0 * 0.012 - 0.002) / 3.0).abs() < 1e-7);
    let warned = (outcome.warnings.iter())
        .find(|warning| warning.contains("not positive definite"))
        .unwrap();
    assert!(
        warned.starts_with("w/Zn1") && warned.contains("-0.00200"),
        "{warned}"
    );
}

#[test]
fn a_watched_fit_shows_the_model_of_every_step_it_accepts() {
    let (setup, truth) = exact();
    let mut params = start(
        &truth,
        &[
            ("g/scale", 0.02, FREE),
            ("g/Pb1/uiso", 0.04, FREE),
            ("pattern/background/0", 60.0, tied("5000 * {g/scale} - 40")),
        ],
    );
    let control = Control::default();
    control.watch();
    for steps in 0..5 {
        let mut setup = setup.clone();
        setup.max_iterations = steps;
        let every = Control::default();
        every.keep();
        rietveld(&setup, &params, &every).unwrap();
        let kept = every.kept(0);
        let numbers = kept.iter().map(|(step, _)| step.iteration);
        assert!(numbers.eq(0..=steps));
        assert_eq!(every.kept(steps).len(), 1);
        let outcome = rietveld(&setup, &params, &control).unwrap();
        let (step, model) = control.watched().unwrap();
        assert_eq!(
            (kept[steps].0, &kept[steps].1.params),
            (step, &model.params)
        );
        assert_eq!(Some(step), control.step());
        assert_eq!(step.iteration, outcome.iterations);
        assert_eq!(model.extracted, [Vec::new()]);
        let there = &model.params;
        assert_eq!(there.len(), params.len());
        for value in &outcome.values {
            assert_eq!(there[&value.name].value, value.value, "{}", value.name);
        }
        let factors = calculate(&setup, there).unwrap().calculated;
        let y = &setup.data.intensity;
        let misfit = y.iter().zip(&factors);
        let chi2: f64 = misfit.map(|(y, c)| (y - c).powi(2) / y.max(1.0)).sum();
        let chi2 = chi2 / (y.len() - 2) as f64;
        assert!(
            (step.chi2 - chi2).abs() < 1e-9 * chi2,
            "{} {chi2}",
            step.chi2
        );
    }

    let unwatched = Control::default();
    params.get_mut("g/scale").unwrap().value = 0.015;
    params.get_mut("pattern/background/0").unwrap().value = 35.0;
    rietveld(&setup, &params, &unwatched).unwrap();
    assert!(unwatched.step().is_some() && unwatched.watched().is_none());
}

#[test]
fn a_watched_extraction_shows_the_intensities_of_every_step() {
    let (mut setup, truth) = exact();
    setup.phases[0].lebail = true;
    let names = initial_parameters(&setup).unwrap();
    let mut params = start(&truth, &[("pattern/W", 0.02, FREE)]);
    params.retain(|name, _| names.contains_key(name));
    let control = Control::default();
    control.watch();
    for steps in 1..5 {
        setup.max_iterations = steps;
        let outcome = lebail(&setup, &params, &control).unwrap();
        let (_, model) = control.watched().unwrap();
        let fitted = &outcome.patterns[0];
        assert!(!fitted.extracted.is_empty());
        for (own, known) in model.extracted[0].iter().zip(&fitted.extracted) {
            let known = Extracted {
                esd: None,
                covariances: Vec::new(),
                ..known.clone()
            };
            assert_eq!(*own, known);
        }
        assert_eq!(model.extracted[0].len(), fitted.extracted.len());
        let there = calculate_extracted(&setup, &model.params, &model.extracted).unwrap();
        let largest = fitted.calculated.iter().copied().fold(0.0, f64::max);
        for (own, known) in there[0].calculated.iter().zip(&fitted.calculated) {
            assert!((own - known).abs() < 1.0e-9 * largest, "{own} {known}");
        }
    }
}
