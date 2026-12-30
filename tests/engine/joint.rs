//! Several patterns refined together: against each alone, exact data and noise.

use std::path::Path;
use std::sync::Arc;
use std::sync::atomic::{AtomicU64, Ordering};

use braggfit::engine::{
    Amount, Control, EngineError, Experiment, Formula, Line, Listed, Listing, Member, Outcome,
    Param, Params, Phase, Radiation, Sampling, Setup, State, Status, TermSpec, Wavelength,
    Weighting, calculate_all, initial_parameters, lebail, phases_at, resolve, rietveld,
};
use braggfit::io::Pattern;

const FREE: State = State::Free {
    min: None,
    max: None,
};

fn member(name: &str, wavelength: f64, radiation: Radiation) -> Member {
    let two_theta: Vec<f64> = (0..2000).map(|i| 14.0 + 0.03 * f64::from(i)).collect();
    let cif = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/engine/data/general.cif");
    Member {
        name: name.into(),
        weight: 1.0,
        setup: Setup {
            data: Arc::new(Pattern {
                intensity: vec![1.0; two_theta.len()],
                two_theta,
                sigma: None,
            }),
            sampling: Sampling::Point,
            weighting: Some(Weighting::Sqrt),
            lines: vec![Line::sharp(wavelength)],
            radiation,
            axial: None,
            radius_mm: None,
            shape: None,
            phases: vec![Phase::from_cif("g", &cif).unwrap()],
            background_terms: 2,
            background_parts: Vec::new(),
            background_filter: None,
            background_least: None,
            max_iterations: 100,
            terms: Vec::new(),
        },
    }
}

/// In esds. The faintest tails are left out by where the lines are at the start, which moves a
/// background by 0.004; a fit that starts at the truth ends there.
const EXACT: f64 = 0.01;

const XRAY: Radiation = Radiation::XRay { polarization: 0.9 };

/// What is refined, its true value and how far off it starts.
const TRUTH: [(&str, f64, f64); 15] = [
    ("g/a", 6.0021, 4e-4),
    ("g/b", 6.9987, -3e-4),
    ("g/c", 8.0013, 3e-4),
    ("g/Pb1/x", 0.151, 5e-4),
    ("g/Pb1/uiso", 0.018, 2e-3),
    ("g/S1/z", 0.702, 2e-3),
    ("one/zero", 0.012, -4e-3),
    ("two/zero", -0.008, 4e-3),
    ("one/W", 0.012, 2e-3),
    ("two/W", 0.02, -2e-3),
    ("one/g/scale", 0.0, 0.0),
    ("two/g/scale", 0.0, 0.0),
    ("one/background/0", 300.0, 20.0),
    ("two/background/0", 150.0, -10.0),
    ("two/background/1", -20.0, 4.0),
];

/// Two patterns with the true values, and those as parameters.
fn exact(second: Radiation) -> (Experiment, Params) {
    let mut both = Experiment {
        patterns: vec![member("one", 0.9, XRAY), member("two", 1.4, second)],
        restraints: Vec::new(),
        restraints_by_chi2: false,
        bodies: Vec::new(),
    };
    let mut params = initial_parameters(&both).unwrap();
    for (name, value, _) in TRUTH.iter().filter(|t| !t.0.ends_with("scale")) {
        params.get_mut(*name).unwrap().value = *value;
    }
    for name in ["one/g/scale", "two/g/scale"] {
        // The highest peak at 6000 counts.
        let pattern = &calculate_all(&both, &params).unwrap()[usize::from(name.starts_with("two"))];
        let peaks = pattern.calculated.iter().zip(&pattern.background);
        let highest = peaks.map(|(y, b)| y - b).fold(0.0, f64::max);
        params.get_mut(name).unwrap().value *= 6000.0 / highest;
    }
    put(&mut both, &params);
    (both, params)
}

fn put(both: &mut Experiment, params: &Params) {
    let calculated = calculate_all(&*both, params).unwrap();
    for (member, calculated) in both.patterns.iter_mut().zip(calculated) {
        let sigma = calculated.calculated.iter().map(|y| y.sqrt()).collect();
        Arc::make_mut(&mut member.setup.data).sigma = Some(sigma);
        Arc::make_mut(&mut member.setup.data).intensity = calculated.calculated;
    }
}

fn start(truth: &Params) -> Params {
    let mut params = truth.clone();
    for (name, _, off) in TRUTH {
        let param = params.get_mut(name).unwrap();
        param.value += off;
        if name.ends_with("scale") {
            param.value *= 1.1;
        }
        param.state = FREE;
    }
    params
}

fn fitted<'a>(outcome: &'a Outcome, name: &str) -> &'a braggfit::engine::Value {
    outcome.values.iter().find(|v| v.name == name).unwrap()
}

#[test]
fn one_pattern_gives_what_its_setup_gives() {
    let (mut both, _) = exact(XRAY);
    let one = both.patterns.swap_remove(0);
    let mut params = initial_parameters(&one.setup).unwrap();
    for name in ["g/a", "g/scale", "pattern/W", "pattern/background/0"] {
        params.get_mut(name).unwrap().state = FREE;
    }
    let alone = rietveld(&one.setup, &params, &Control::default()).unwrap();
    let wrapped = Experiment {
        patterns: vec![one],
        restraints: Vec::new(),
        restraints_by_chi2: false,
        bodies: Vec::new(),
    };
    let member = rietveld(&wrapped, &params, &Control::default()).unwrap();
    assert_eq!(alone.params, member.params);
    assert_eq!(alone.patterns[0].calculated, member.patterns[0].calculated);
}

#[test]
fn x_rays_and_neutrons_recover_the_truth() {
    let (both, truth) = exact(Radiation::Neutron);
    let outcome = rietveld(&both, &start(&truth), &Control::default()).unwrap();
    assert_eq!(outcome.status, Status::Converged);
    for (name, ..) in TRUTH {
        let found = fitted(&outcome, name);
        let off = (found.value - truth[name].value).abs();
        assert!(off < EXACT * found.esd.unwrap(), "{name} {found:?}");
    }
}

/// A cell of its own in one pattern, whether free or tied to the shared one.
#[test]
fn a_pattern_can_have_its_own_cell() {
    let (mut both, mut truth) = exact(Radiation::Neutron);
    for axis in ["a", "b", "c"] {
        let own = format!("two/g/{axis}");
        let shared = Some(format!("g/{axis}"));
        assert_eq!(braggfit::engine::shared(&both, &own).unwrap(), shared);
        let value = 0.998 * truth[&format!("g/{axis}")].value;
        let state = State::Fixed;
        truth.insert(own, Param { value, state });
    }
    put(&mut both, &truth);
    let mut free = start(&truth);
    let mut tied = free.clone();
    for axis in ["a", "b", "c"] {
        let own = format!("two/g/{axis}");
        free.get_mut(&own).unwrap().state = FREE;
        let formula = Formula::parse(&format!("0.998 * {{g/{axis}}}")).unwrap();
        tied.get_mut(&own).unwrap().state = State::Tied(formula);
    }
    for params in [free, tied] {
        let outcome = rietveld(&both, &params, &Control::default()).unwrap();
        assert_eq!(outcome.status, Status::Converged);
        for name in [
            "g/a", "g/b", "g/c", "two/g/a", "two/g/b", "two/g/c", "two/zero",
        ] {
            let found = fitted(&outcome, name);
            let off = (found.value - truth[name].value).abs();
            assert!(off < EXACT * found.esd.unwrap(), "{name} {found:?}");
        }
        let [one, two] = &outcome.patterns[..] else {
            panic!("two patterns")
        };
        assert!((two.phases[0].cell()[0] / one.phases[0].cell()[0] - 0.998).abs() < 1e-7);
        // The next fit starts from phases whose cells differ.
        let mut next = both.clone();
        next.patterns[0].setup.phases.clone_from(&one.phases);
        next.patterns[1].setup.phases.clone_from(&two.phases);
        rietveld(&next, &outcome.params, &Control::default()).unwrap();
    }
}

#[test]
fn a_tie_of_one_pattern_can_read_what_all_share() {
    let (both, mut params) = exact(XRAY);
    let mut own = params["g/a"].clone();
    own.value *= 0.999;
    params.insert("two/g/a".into(), own);
    let expected = calculate_all(&both, &params).unwrap();
    params.get_mut("two/g/a").unwrap().state =
        State::Tied(Formula::parse("0.999 * {g/a}").unwrap());
    let tied = calculate_all(&both, &params).unwrap();
    assert_eq!(tied[1].calculated, expected[1].calculated);
}

#[test]
fn le_bail_shares_the_cell() {
    let (mut both, truth) = exact(Radiation::Neutron);
    for member in &mut both.patterns {
        let data = Arc::make_mut(&mut member.setup.data);
        *data = data.window(14.0, 50.0);
    }
    put(&mut both, &truth);
    let mut params = truth.clone();
    let names = [
        "g/a", "g/b", "g/c", "one/zero", "two/zero", "one/W", "two/W",
    ];
    for name in names {
        let param = params.get_mut(name).unwrap();
        param.value += TRUTH.iter().find(|t| t.0 == name).unwrap().2;
        param.state = FREE;
    }
    let outcome = lebail(&both, &params, &Control::default()).unwrap();
    assert_eq!(outcome.status, Status::Converged);
    for name in names {
        let found = fitted(&outcome, name);
        // Tails of the lines outside the data have no term in the extraction.
        let off = (found.value - truth[name].value).abs() / found.esd.unwrap();
        assert!(off < 0.5, "{name} {off} {found:?}");
    }
    params.get_mut("two/g/scale").unwrap().state = FREE;
    let error = lebail(&both, &params, &Control::default()).unwrap_err();
    assert!(error.to_string().contains("two"), "{error}");
}

/// The same relative intensities in every pattern, or from the data of one and given in the other.
#[test]
fn a_phase_has_its_intensities_from_elsewhere_in_each_pattern() {
    let (mut both, truth) = exact(Radiation::Neutron);
    for member in &mut both.patterns {
        let data = Arc::make_mut(&mut member.setup.data);
        *data = data.window(14.0, 50.0);
    }
    put(&mut both, &truth);
    let mut still = truth.clone();
    still.get_mut("g/a").unwrap().state = FREE;
    let known = lebail(&both, &still, &Control::default()).unwrap().patterns;
    let given = |i: usize| {
        let lines = known[i].extracted.iter().map(|own| Listed {
            hkl: own.hkl.map(|index| index as i32),
            multiplicity: own.multiplicity as u32,
            value: 2.5 * own.area,
        });
        Some(Listing {
            amount: Amount::Area,
            reflections: lines.collect(),
        })
    };
    both.patterns[1].setup.phases[0].intensities = given(1);
    let mut all_given = both.clone();
    all_given.patterns[0].setup.phases[0].intensities = given(0);
    both.patterns[0].setup.phases[0].lebail = true;
    for (setup, scales) in [
        (&both, &["two/g/scale"][..]),
        (&all_given, &["one/g/scale", "two/g/scale"]),
    ] {
        let mut params = initial_parameters(setup).unwrap();
        for (name, param) in &mut params {
            if let Some(known) = truth.get(name) {
                param.value = known.value;
            }
        }
        let cell = ["g/a", "g/b", "g/c", "one/zero", "two/zero"];
        for name in cell {
            let param = params.get_mut(name).unwrap();
            param.value += TRUTH.iter().find(|t| t.0 == name).unwrap().2;
            param.state = FREE;
        }
        for &name in scales {
            let param = params.get_mut(name).unwrap();
            (param.value, param.state) = (0.3, FREE);
        }
        let outcome = rietveld(setup, &params, &Control::default()).unwrap();
        assert_eq!(outcome.status, Status::Converged);
        let expected = cell.iter().map(|name| (*name, truth[*name].value));
        for (name, value) in expected.chain(scales.iter().map(|name| (*name, 0.4))) {
            let found = fitted(&outcome, name);
            let off = (found.value - value).abs() / found.esd.unwrap();
            assert!(off < 0.5, "{name} {off} {found:?}");
        }
        assert_eq!(outcome.patterns[0].extracted.is_empty(), scales.len() == 2);
        assert!(outcome.patterns[1].extracted.is_empty());
    }
}

#[test]
fn a_wavelength_needs_something_that_holds_it() {
    let (mut both, truth) = exact(XRAY);
    both.patterns[1].setup.terms = vec![Arc::new(Wavelength)];
    let start = |freed: &[&str]| {
        let mut params = initial_parameters(&both).unwrap();
        for (name, param) in &mut params {
            if let Some(known) = truth.get(name) {
                param.value = known.value;
            }
        }
        for &name in freed {
            params.get_mut(name).unwrap().state = FREE;
        }
        params
    };
    let cell = ["g/a", "g/b", "g/c", "two/wavelength"];
    let mut params = start(&cell);
    params.get_mut("two/wavelength").unwrap().value += 3.0e-4;
    params.get_mut("g/a").unwrap().value += 4.0e-4;
    let outcome = rietveld(&both, &params, &Control::default()).unwrap();
    let found = fitted(&outcome, "two/wavelength");
    assert!((found.value - 1.4).abs() < 1.0e-6, "{found:?}");

    let refused = |both: &Experiment, params: &Params| {
        let error = rietveld(both, params, &Control::default()).unwrap_err();
        assert!(error.to_string().contains("only their ratio"), "{error}");
    };
    // The other pattern no longer shares the cell.
    let mut own = start(&["two/wavelength"]);
    for name in ["g/a", "g/b", "g/c"] {
        own.insert(name.replace("g/", "two/g/"), own[name].clone());
    }
    for name in ["two/g/a", "two/g/b", "two/g/c"] {
        own.get_mut(name).unwrap().state = FREE;
    }
    refused(&both, &own);
    own.get_mut("two/g/c").unwrap().state = State::Fixed;
    rietveld(&both, &own, &Control::default()).unwrap();
    // A share of a free length moves with it; a difference of two holds both.
    let ratio = own["two/g/c"].value / own["two/g/a"].value;
    let tied = |formula: String| State::Tied(Formula::parse(&formula).unwrap());
    own.get_mut("two/g/c").unwrap().state = tied(format!("{ratio} * {{two/g/a}}"));
    refused(&both, &own);
    let difference = own["two/g/c"].value - own["two/g/a"].value;
    own.get_mut("two/g/c").unwrap().state = tied(format!("{{two/g/a}} + {difference}"));
    rietveld(&both, &own, &Control::default()).unwrap();
    // Two lengths that follow the shared cell bring its scale over, whichever follows the other.
    let tied = |to: &str| State::Tied(Formula::parse(to).unwrap());
    for (follower, leader) in [("two/g/a", "g/a"), ("g/a", "two/g/a")] {
        let mut linked = own.clone();
        for name in ["g/a", "two/g/a", "two/g/c"] {
            linked.get_mut(name).unwrap().state = FREE;
        }
        linked.get_mut(follower).unwrap().state = tied(&format!("{{{leader}}}"));
        rietveld(&both, &linked, &Control::default()).unwrap();
    }

    both.patterns[0].setup.terms = vec![Arc::new(Wavelength)];
    let mut params = initial_parameters(&both).unwrap();
    for name in cell.into_iter().chain(["one/wavelength"]) {
        params.get_mut(name).unwrap().state = FREE;
    }
    refused(&both, &params);
}

#[test]
fn an_experiment_that_makes_no_sense_is_refused() {
    let refused = |change: fn(&mut Experiment)| {
        let (mut both, params) = exact(XRAY);
        change(&mut both);
        let error = rietveld(&both, &start(&params), &Control::default()).unwrap_err();
        assert!(matches!(error, EngineError::Unsupported(_)), "{error}");
    };
    refused(|both| both.patterns[1].name = "one".into());
    refused(|both| both.patterns[1].name = "g".into());
    refused(|both| both.patterns[1].weight = 0.0);
    refused(|both| both.patterns.clear());
    refused(|both| {
        Arc::make_mut(&mut both.patterns[1].setup.data).sigma = None;
        both.patterns[1].setup.weighting = Some(Weighting::Unit);
    });
    refused(|both| {
        let cif = Path::new(env!("CARGO_MANIFEST_DIR")).join("examples/LaB6.cif");
        both.patterns[1].setup.phases = vec![Phase::from_cif("g", &cif).unwrap()];
    });
    let (mut both, _) = exact(XRAY);
    let cif = Path::new(env!("CARGO_MANIFEST_DIR")).join("examples/LaB6.cif");
    for member in &mut both.patterns {
        member.setup.phases = vec![Phase::from_cif("g", &cif).unwrap()];
    }
    let mut params = initial_parameters(&both).unwrap();
    params.get_mut("g/a").unwrap().state = FREE;
    params.insert("two/g/b".into(), params["g/a"].clone());
    let error = rietveld(&both, &params, &Control::default()).unwrap_err();
    assert!(matches!(error, EngineError::Symmetry(_)), "{error}");
}

/// A sum of two lengths in the pattern whose wavelength stays gives their scale; one in the pattern
/// of the refined wavelength itself does not.
#[test]
fn a_sum_of_two_open_lengths_can_hold_a_wavelength() {
    let (mut both, truth) = exact(XRAY);
    both.patterns[1].setup.terms = vec![Arc::new(Wavelength)];
    let mut params = initial_parameters(&both).unwrap();
    params.extend(truth.clone());
    for name in ["g/a", "g/b", "g/c"] {
        params.insert(name.replace("g/", "one/g/"), truth[name].clone());
    }
    for name in ["g/a", "g/b", "g/c", "two/wavelength"] {
        params.get_mut(name).unwrap().state = FREE;
    }
    let sum = |of: &str| {
        let rest = truth["g/a"].value - 0.5 * truth["g/b"].value;
        let share = rest / truth["g/c"].value;
        State::Tied(Formula::parse(&format!("0.5 * {{{of}/b}} + {share} * {{{of}/c}}")).unwrap())
    };
    params.get_mut("one/g/a").unwrap().state = sum("g");
    params.get_mut("two/wavelength").unwrap().value += 3.0e-4;
    let outcome = rietveld(&both, &params, &Control::default()).unwrap();
    let found = fitted(&outcome, "two/wavelength");
    assert!((found.value - 1.4).abs() < 1.0e-6, "{found:?}");

    params.get_mut("one/g/a").unwrap().state = FREE;
    params.get_mut("g/a").unwrap().state = sum("g");
    let error = rietveld(&both, &params, &Control::default()).unwrap_err();
    assert!(error.to_string().contains("only their ratio"), "{error}");
}

#[test]
fn phases_at_the_values_of_a_fit_are_its_own() {
    let (both, truth) = exact(XRAY);
    let mut params = start(&truth);
    let outcome = rietveld(&both, &params, &Control::default()).unwrap();
    for value in &outcome.values {
        params.get_mut(&value.name).unwrap().value = value.value;
    }
    let phases = phases_at(&both, &params).unwrap();
    assert_eq!(phases.len(), 2);
    for (own, fitted) in phases.iter().zip(&outcome.patterns) {
        assert_eq!(format!("{own:?}"), format!("{:?}", fitted.phases));
    }

    let mut own = params["g/a"].clone();
    own.value += 0.1;
    let longer = own.value;
    params.insert("one/g/a".to_owned(), own);
    let phases = phases_at(&both, &params).unwrap();
    assert_eq!(phases[0][0].cell()[0], longer);
    assert_eq!(phases[1][0].cell()[0], params["g/a"].value);
}

/// Whichever step meets the width first, the placing of the peaks or the look at its sum.
#[test]
fn a_width_that_cannot_be_names_its_pattern() {
    let (mut both, mut params) = exact(XRAY);
    params.get_mut("two/W").unwrap().value = -0.02;
    let refuses = |error: EngineError, from: &str| {
        let text = error.to_string();
        assert!(matches!(error, EngineError::Unsupported(_)), "{text}");
        assert_eq!(text.matches("two").count(), 1, "{from}: {text}");
        assert!(text.contains("two: ") && text.contains("width"), "{text}");
    };
    refuses(calculate_all(&both, &params).unwrap_err(), "calculate");
    let control = Control::default();
    refuses(rietveld(&both, &params, &control).unwrap_err(), "rietveld");
    refuses(lebail(&both, &params, &control).unwrap_err(), "le bail");

    // What is wrong with a setup by itself.
    both.patterns[1].setup.max_iterations = 0;
    both.patterns[1].setup.lines.clear();
    let text = initial_parameters(&both).unwrap_err().to_string();
    assert!(text.contains("two: "), "{text}");
}

/// Deterministic standard normal deviates (xorshift64* and Box–Muller).
fn normals(seed: u64) -> impl FnMut() -> f64 {
    let mut state = seed;
    let mut uniform = move || {
        state ^= state >> 12;
        state ^= state << 25;
        state ^= state >> 27;
        ((state.wrapping_mul(0x2545_F491_4F6C_DD1D) >> 11) as f64 + 0.5) / (1u64 << 53) as f64
    };
    move || (-2.0 * uniform().ln()).sqrt() * (std::f64::consts::TAU * uniform()).cos()
}

const SEEDS: u64 = 64;

/// Pulls over [`SEEDS`] noise sets of two wavelengths. The limits leave a right program a 1 %
/// chance to fail any of the 60 comparisons of the two tests: mean within 3.77 / √64, spread
/// within the χ² quantiles for 63.
fn two_wavelengths(weight: f64) {
    let (mut both, truth) = exact(XRAY);
    both.patterns[1].weight = weight;
    let next = AtomicU64::new(1);
    let threads = std::thread::available_parallelism().map_or(1, |n| n.get().div_ceil(2));
    let work = || {
        let mut pulls = Vec::new();
        loop {
            let seed = next.fetch_add(1, Ordering::Relaxed);
            if seed > SEEDS {
                return pulls;
            }
            let mut normal = normals(seed.wrapping_mul(0x9E37_79B9_7F4A_7C15));
            let mut noisy = both.clone();
            for member in &mut noisy.patterns {
                let data = Arc::make_mut(&mut member.setup.data);
                let sigma = data.sigma.as_ref().unwrap();
                for (y, sigma) in data.intensity.iter_mut().zip(sigma) {
                    *y += sigma * normal();
                }
            }
            let outcome = rietveld(&noisy, &start(&truth), &Control::default()).unwrap();
            assert_eq!(outcome.status, Status::Converged, "seed {seed}");
            pulls.push(TRUTH.map(|(name, ..)| {
                let found = fitted(&outcome, name);
                (found.value - truth[name].value) / found.esd.unwrap()
            }));
        }
    };
    let pulls: Vec<_> = std::thread::scope(|scope| {
        let workers: Vec<_> = (0..threads).map(|_| scope.spawn(work)).collect();
        let done = workers.into_iter().map(|w| w.join().unwrap());
        done.flatten().collect()
    });
    let count = pulls.len() as f64;
    let mut failed = Vec::new();
    for (i, (name, ..)) in TRUTH.iter().enumerate() {
        let mean = pulls.iter().map(|p| p[i]).sum::<f64>() / count;
        let squares: f64 = pulls.iter().map(|p| (p[i] - mean).powi(2)).sum();
        let spread = (squares / (count - 1.0)).sqrt();
        println!("{name:<20} mean {mean:>7.3} spread {spread:.3}");
        if mean.abs() > 0.47 || !(0.68..=1.35).contains(&spread) {
            failed.push(name);
        }
    }
    assert!(failed.is_empty(), "outside the limits: {failed:?}");
}

#[test]
fn two_wavelengths_give_standard_normal_pulls() {
    two_wavelengths(1.0);
}

/// The esds follow from the σ of the data, whatever weight a pattern is given.
#[test]
fn a_weighted_pattern_gives_standard_normal_pulls() {
    two_wavelengths(9.0);
}

#[test]
fn amplitudes_of_modes_are_recovered_through_ties() {
    let amplitudes = || {
        let names = ["Q1", "Q2"].map(String::from).to_vec();
        TermSpec::ModeAmplitudes { phase: 0, names }
    };
    let (mut experiment, _) = exact(Radiation::Neutron);
    for member in &mut experiment.patterns {
        let term = amplitudes().build(&member.setup.phases).unwrap();
        member.setup.terms.push(term);
    }
    let mut params = initial_parameters(&experiment).unwrap();
    // Each pattern has its own scale, and one amplitude serves both.
    let own = (params.keys()).filter(|name| name.contains("amplitude_"));
    assert_eq!(
        own.collect::<Vec<_>>(),
        ["g/amplitude_Q1", "g/amplitude_Q2"]
    );
    for (name, tie) in [
        (
            "g/Pb1/x",
            "0.15 + 0.6 * {g/amplitude_Q1} + 0.2 * {g/amplitude_Q2}",
        ),
        (
            "g/S1/z",
            "0.70 - 0.5 * {g/amplitude_Q1} + 0.7 * {g/amplitude_Q2}",
        ),
        ("g/S1/occ", "1 - 2 * {g/amplitude_Q2}"),
    ] {
        params.get_mut(name).unwrap().state = State::Tied(Formula::parse(tie).unwrap());
    }
    for (name, value) in [
        ("one/g/scale", 0.02),
        ("two/g/scale", 0.02),
        ("one/W", 0.012),
        ("two/W", 0.02),
        ("one/background/0", 300.0),
        ("two/background/0", 150.0),
        ("g/amplitude_Q1", 0.012),
        ("g/amplitude_Q2", 0.021),
    ] {
        params.get_mut(name).unwrap().value = value;
    }
    let calculated = calculate_all(&experiment, &params).unwrap();
    for (member, curve) in experiment.patterns.iter_mut().zip(calculated) {
        Arc::make_mut(&mut member.setup.data).intensity = curve.calculated;
    }
    for name in ["g/amplitude_Q1", "g/amplitude_Q2"] {
        let param = params.get_mut(name).unwrap();
        (param.value, param.state) = (0.0, FREE);
    }
    for name in ["one/g/scale", "two/g/scale"] {
        params.get_mut(name).unwrap().state = FREE;
    }
    let found = rietveld(&experiment, &params, &Control::default()).unwrap();
    for (name, truth) in [("g/amplitude_Q1", 0.012), ("g/amplitude_Q2", 0.021)] {
        let value = found.params[name].value;
        assert!((value - truth).abs() < 1e-6, "{name} {value}");
    }
    let placed = resolve(&experiment, &found.params).unwrap();
    assert!((placed["g/S1/z"].value - 0.7087).abs() < 1e-6);
    // In an extraction the atoms take no part, nor what they are tied to.
    let error = lebail(&experiment, &params, &Control::default()).unwrap_err();
    assert!(error.to_string().contains("Le Bail"), "{error}");
}

#[test]
fn an_amplitude_needs_a_name_of_its_own() {
    let cif = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/engine/data/general.cif");
    let phases = [Phase::from_cif("g", &cif).unwrap()];
    for names in [&[][..], &[""], &["a/b"], &["{a}"], &["a", "a"]] {
        let names = names.iter().map(|name| (*name).to_owned()).collect();
        let spec = TermSpec::ModeAmplitudes { phase: 0, names };
        assert!(spec.build(&phases).is_err());
    }
}
