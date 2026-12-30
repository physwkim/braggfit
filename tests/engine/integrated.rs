//! Structures from lists of integrated intensities: exact data, noise, and beside a pattern.

use std::path::Path;
use std::sync::Arc;
use std::sync::atomic::{AtomicU64, Ordering};

use braggfit::engine::{
    Anomalous, BeckerCoppens, BeckerCoppensForm, Component, Control, EngineError, Experiment,
    Extinction, ExtinctionModel, ExtinctionPart, Formula, IntensityFormat, IntensityList, Least,
    Line, ListFile, ListKind, Member, MosaicSpread, Outcome, OwnBeam, Param, Params, Phase,
    Radiation, Sampling, Setup, Shell, State, Status, TermSpec, Weighting, calculate,
    calculate_all, initial_parameters, lebail, rietveld, sigma_of,
};
use braggfit::io::{Intensities, Pattern};

const FREE: State = State::Free {
    min: None,
    max: None,
};

fn setup(cif: &str, points: Vec<f64>) -> Setup {
    let cif = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/engine/data")
        .join(cif);
    let mut phase = Phase::from_cif("g", &cif).unwrap();
    phase.anomalous = Anomalous {
        table: true,
        ..Anomalous::default()
    };
    Setup {
        data: Arc::new(Pattern {
            intensity: vec![1.0; points.len()],
            two_theta: points,
            sigma: None,
        }),
        sampling: Sampling::Point,
        weighting: Some(Weighting::Sqrt),
        lines: vec![Line::sharp(0.71)],
        radiation: Radiation::XRay { polarization: 0.5 },
        axial: None,
        radius_mm: None,
        shape: None,
        phases: vec![phase],
        background_terms: 0,
        background_parts: Vec::new(),
        background_filter: None,
        background_least: None,
        max_iterations: 100,
        terms: Vec::new(),
    }
}

fn single(hkl: [i32; 3]) -> Component {
    Component {
        hkl,
        ..Component::default()
    }
}

fn list(kind: ListKind, observations: Vec<Vec<Component>>) -> Setup {
    let mut setup = setup(
        "general.cif",
        (1..=observations.len()).map(|n| n as f64).collect(),
    );
    let list = TermSpec::Intensities(IntensityList {
        kind,
        half_wavelength: false,
        domain_scales: false,
        weights: Vec::new(),
        flipping: None,
        observations: Arc::new(observations),
    });
    setup.terms = vec![list.build(&setup.phases).unwrap()];
    let extinction = Extinction::new(0, &setup.phases[0], ExtinctionModel::Empirical, 0.01);
    setup.terms.push(Arc::new(extinction));
    setup
}

fn hkls(most: i32) -> impl Iterator<Item = [i32; 3]> {
    let l = move |[h, k]: [i32; 2]| (0..=most).map(move |l| [h, k, l]);
    let hk = move |h: i32| (0..=most).map(move |k| [h, k]);
    let all = (0..=most).flat_map(hk).flat_map(l);
    // Without the axes, where the screw axes of P 2₁2₁2₁ leave gaps.
    all.filter(|hkl| hkl.iter().filter(|i| **i == 0).count() < 2)
}

/// Every third intensity of the first domain, of the second one, and of both.
fn twinned() -> Setup {
    let second = |[h, k, l]: [i32; 3]| Component {
        domain: 1,
        ..single([k, h, l])
    };
    let observations = (hkls(6).enumerate())
        .map(|(i, hkl)| match i % 3 {
            0 => vec![single(hkl)],
            1 => vec![second(hkl)],
            _ => vec![single(hkl), second(hkl)],
        })
        .collect();
    list(ListKind::Crystal, observations)
}

/// The same with another extinction in each direction.
/// Neutrons, every reflection three times, each at another wavelength.
fn in_a_white_beam() -> Setup {
    let one = twinned();
    let own = IntensityList::of(&one).unwrap().observations.clone();
    let mut all = Vec::new();
    for wavelength in [0.6, 0.9, 1.2] {
        for components in own.iter() {
            let mut components = components.clone();
            for component in &mut components {
                component.beam = Some(OwnBeam {
                    wavelength,
                    transmission: 1.0 - 0.1 * wavelength,
                });
            }
            all.push(components);
        }
    }
    let mut own = list(ListKind::Crystal, all);
    own.radiation = Radiation::Neutron;
    own.phases[0].anomalous.table = false;
    own
}

fn directional() -> Setup {
    let mut own = twinned();
    let term = Extinction::new(0, &own.phases[0], ExtinctionModel::Anisotropic, 0.02);
    own.terms[1] = Arc::new(term);
    own
}

fn with_half_wavelength() -> Setup {
    halved(&twinned())
}

fn halved(own: &Setup) -> Setup {
    let mut own = own.clone();
    let mut given = IntensityList::of(&own).unwrap();
    given.half_wavelength = true;
    own.terms[0] = TermSpec::Intensities(given).build(&own.phases).unwrap();
    own
}

fn clusters() -> Setup {
    let all: Vec<_> = hkls(6).map(single).collect();
    list(
        ListKind::Powder,
        all.chunks(2).map(<[Component]>::to_vec).collect(),
    )
}

/// What is refined, its true value and how far off it starts.
const TRUTH: [(&str, f64, f64); 24] = [
    ("half_wavelength", 0.04, 0.02),
    ("extinction11", 0.0009, 0.0002),
    ("extinction22", 0.0006, 0.0002),
    ("extinction33", 0.0004, 0.0001),
    ("extinction12", 0.0003, -0.0001),
    ("extinction13", -0.0002, 0.0001),
    ("extinction23", 0.0001, 0.0001),
    ("scale", 0.4, 0.05),
    ("extinction", 0.02, 0.005),
    ("extinction_radius", 12.0, 0.4),
    ("extinction_mosaic", 800.0, 50.0),
    ("twin2", 0.35, 0.05),
    ("Pb1/x", 0.151, 0.004),
    ("Pb1/y", 0.219, -0.004),
    ("Pb1/z", 0.311, 0.004),
    ("Pb1/uiso", 0.011, 0.003),
    ("S1/x", 0.402, -0.004),
    ("S1/y", 0.099, 0.004),
    ("S1/z", 0.699, 0.004),
    ("S1/uiso", 0.009, 0.003),
    ("O1/x", 0.598, 0.004),
    ("O1/y", 0.352, 0.004),
    ("O1/z", 0.121, -0.004),
    ("O1/uiso", 0.016, 0.003),
];

fn truths(params: &Params) -> Vec<(String, f64, f64)> {
    let named = TRUTH.iter().map(|&(name, truth, off)| {
        let own = params.keys().filter(move |own| {
            let mut parts = own.splitn(2, "g/");
            parts.next().is_some() && parts.next() == Some(name)
                || own.strip_prefix("pattern/") == Some(name)
        });
        own.map(move |own| (own.clone(), truth, off))
    });
    named.flatten().collect()
}

fn at_the_truth(experiment: &Experiment) -> (Params, Vec<(String, f64, f64)>) {
    let mut params = initial_parameters(experiment).unwrap();
    let truths = truths(&params);
    for (name, truth, _) in &truths {
        params.get_mut(name).unwrap().value = *truth;
    }
    (params, truths)
}

/// The calculated data with σ of 1 % and a floor, and the start of the fit. With 3 % the noise takes
/// the displacement of O1 in the clusters to its limit at zero.
fn prepared(mut experiment: Experiment) -> (Experiment, Params, Vec<(String, f64, f64)>) {
    let (mut params, truths) = at_the_truth(&experiment);
    let truth = calculate_all(&experiment, &params).unwrap();
    for (member, truth) in experiment.patterns.iter_mut().zip(truth) {
        let data = Arc::make_mut(&mut member.setup.data);
        let largest = truth.calculated.iter().copied().fold(0.0, f64::max);
        let sigma = truth.calculated.iter().map(|y| 0.01 * y + 3.0e-4 * largest);
        data.sigma = Some(sigma.collect());
        data.intensity = truth.calculated;
    }
    for (name, truth, off) in &truths {
        params.insert(
            name.clone(),
            Param {
                value: truth + off,
                state: FREE,
            },
        );
    }
    (experiment, params, truths)
}

fn fitted<'a>(outcome: &'a Outcome, name: &str) -> &'a braggfit::engine::Value {
    outcome.values.iter().find(|v| v.name == name).unwrap()
}

/// In esds.
const EXACT: f64 = 1.0e-3;

fn recovers_the_truth(experiment: Experiment, parameters: usize) {
    let (experiment, params, truths) = prepared(experiment);
    assert_eq!(truths.len(), parameters);
    let outcome = rietveld(&experiment, &params, &Control::default()).unwrap();
    assert_eq!(outcome.status, Status::Converged);
    for (name, truth, _) in &truths {
        let value = fitted(&outcome, name);
        let off = (value.value - truth) / value.esd.unwrap();
        println!("{name:<16} {truth:>7.4} esd {:.4}", value.esd.unwrap());
        assert!(off.abs() < EXACT, "{name}: {off} esd");
    }
}

#[test]
fn a_twinned_crystal_recovers_the_truth() {
    recovers_the_truth(Experiment::from(twinned()), 15);
}

/// The first two domains of the same setup with a scale each, and the second reflections of the
/// second one once more as those of a third.
fn with_domain_scales() -> Setup {
    let mut setup = twinned();
    let mut own = IntensityList::of(&setup).unwrap();
    own.domain_scales = true;
    let all = Arc::make_mut(&mut own.observations);
    for (_, components) in all.iter_mut().enumerate().filter(|(i, _)| i % 6 == 1) {
        components[0].domain = 2;
    }
    setup.terms[0] = TermSpec::Intensities(own).build(&setup.phases).unwrap();
    setup
}

#[test]
fn a_scale_for_each_domain_is_free_or_fixed_or_tied() {
    let mut setup = with_domain_scales();
    let names = [("g/scale", 1.7), ("g/scale2", 0.6), ("g/scale3", 1.2)];
    let mut params = initial_parameters(&setup).unwrap();
    assert!(names.iter().all(|(name, _)| params.contains_key(*name)));
    assert!(!params.keys().any(|name| name.contains("twin")));
    for (name, value) in names {
        params.get_mut(name).unwrap().value = value;
    }
    let one = twinned();
    let mut shared = initial_parameters(&one).unwrap();
    (shared.get_mut("g/scale").unwrap()).value = 2.3;
    (shared.get_mut("g/twin2").unwrap()).value = 0.6 / 2.3;
    let truth = calculate(&setup, &params).unwrap().calculated;
    // Scales of 1.7 and 0.6 are a scale of 2.3 and a share; the third domain has twice the second.
    let of_shares = calculate(&one, &shared).unwrap().calculated;
    for (i, (own, other)) in truth.iter().zip(&of_shares).enumerate() {
        let times = if i % 6 == 1 { 2.0 } else { 1.0 };
        assert!((own - times * other).abs() <= 1.0e-9 * own.abs(), "{i}");
    }

    let data = Arc::make_mut(&mut setup.data);
    data.sigma = Some(truth.iter().map(|y| 0.01 * y + 0.1).collect());
    data.intensity = truth;
    let tied = State::Tied(Formula::parse("2 * {g/scale2}").unwrap());
    for states in [
        [FREE, FREE, FREE],
        [FREE, State::Fixed, FREE],
        [FREE, FREE, tied],
    ] {
        let mut start = params.clone();
        for ((name, _), state) in names.iter().zip(states) {
            let own = start.get_mut(*name).unwrap();
            if matches!(state, State::Free { .. }) {
                own.value *= 1.4;
            }
            own.state = state;
        }
        let outcome = rietveld(&setup, &start, &Control::default()).unwrap();
        assert_eq!(outcome.status, Status::Converged);
        for (name, value) in names {
            let found = outcome.params[name].value;
            assert!((found / value - 1.0).abs() < 1.0e-6, "{name}: {found}");
        }
    }
}

#[test]
fn a_crystal_in_a_white_beam_recovers_the_truth() {
    recovers_the_truth(Experiment::from(in_a_white_beam()), 15);
}

#[test]
fn a_share_of_half_the_wavelength_is_recovered() {
    recovers_the_truth(Experiment::from(with_half_wavelength()), 16);
}

#[test]
fn a_share_of_half_the_wavelength_in_a_white_beam_is_recovered() {
    recovers_the_truth(Experiment::from(halved(&in_a_white_beam())), 16);
}

#[test]
fn an_extinction_that_depends_on_the_direction_is_recovered() {
    recovers_the_truth(Experiment::from(directional()), 20);
}

fn of_becker_and_coppens(
    mut own: Setup,
    of: (BeckerCoppensForm, MosaicSpread, ExtinctionPart),
    path: f64,
) -> Setup {
    let term = BeckerCoppens::new(0, &own.phases[0], of, [4.0, 900.0], path).unwrap();
    own.terms[1] = Arc::new(term);
    own
}

/// The part of each intensity that the extinction leaves.
fn left_by_extinction(setup: &Setup, params: &Params) -> Vec<f64> {
    let with = calculate(setup, params).unwrap().calculated;
    let mut none = params.clone();
    let own = |name: &str| name.contains("/extinction");
    for (_, param) in none.iter_mut().filter(|(name, _)| own(name)) {
        param.value = 0.0;
    }
    let without = calculate(setup, &none).unwrap().calculated;
    with.iter().zip(&without).map(|(y, all)| y / all).collect()
}

#[test]
fn the_extinction_of_becker_and_coppens_is_recovered() {
    use BeckerCoppensForm::{Published, Revised};
    use ExtinctionPart::{Both, Primary, TypeOne, TypeTwo};
    use MosaicSpread::{Fresnel, Gaussian, Lorentzian};
    for (of, path, parameters) in [
        ((Revised, Lorentzian, Both), 4.0, 16),
        ((Published, Gaussian, Both), 4.0, 16),
        ((Revised, Gaussian, TypeOne), 4.0, 15),
        ((Revised, Fresnel, TypeTwo), 0.05, 15),
        ((Published, Lorentzian, Primary), 1.0, 15),
    ] {
        let experiment = Experiment::from(of_becker_and_coppens(in_a_white_beam(), of, path));
        let (params, _) = at_the_truth(&experiment);
        let left = left_by_extinction(&experiment.patterns[0].setup, &params);
        let least = left.iter().copied().fold(1.0, f64::min);
        println!("{of:?}: {least:.3}");
        assert!((0.2..0.95).contains(&least), "{of:?}: {least}");
        recovers_the_truth(experiment, parameters);
    }
}

/// The fit of 1974 is meant for weak extinction, and says so where it is off; the form of 2026
/// goes on.
#[test]
fn the_form_of_1974_is_told_where_it_is_off() {
    let warnings = |form, radius: f64| {
        let of = (form, MosaicSpread::Gaussian, ExtinctionPart::Primary);
        let experiment = Experiment::from(of_becker_and_coppens(twinned(), of, 1.0));
        let (mut params, _) = at_the_truth(&experiment);
        params.get_mut("g/extinction_radius").unwrap().value = radius;
        for param in params.values_mut() {
            param.state = State::Fixed;
        }
        params.get_mut("g/scale").unwrap().state = FREE;
        let mut experiment = experiment;
        let data = Arc::make_mut(&mut experiment.patterns[0].setup.data);
        data.intensity = data.two_theta.iter().map(|_| 1.0).collect();
        data.sigma = Some(data.intensity.clone());
        let outcome = rietveld(&experiment, &params, &Control::default()).unwrap();
        let found = outcome.warnings.into_iter();
        found.filter(|w| w.contains("Becker")).collect::<Vec<_>>()
    };
    let strong = warnings(BeckerCoppensForm::Published, 60.0);
    assert_eq!(strong.len(), 1);
    assert!(strong[0].contains("the form of 1974"), "{strong:?}");
    assert!(warnings(BeckerCoppensForm::Published, 1.0).is_empty());
    assert!(warnings(BeckerCoppensForm::Revised, 60.0).is_empty());
}

#[test]
fn a_phase_has_one_law_of_extinction() {
    let mut own = twinned();
    let of = Default::default();
    let second = BeckerCoppens::new(0, &own.phases[0], of, [1.0, 100.0], 1.0).unwrap();
    own.terms.push(Arc::new(second));
    let error = initial_parameters(&own).unwrap_err().to_string();
    assert!(error.contains("extinction"), "{error}");
}

#[test]
fn clusters_of_powder_lines_recover_the_truth() {
    recovers_the_truth(Experiment::from(clusters()), 14);
}

/// Fits what a file has of `truth` at `params`, which the values of `truths` go into: name, value
/// and how far off the fit starts.
fn recovers_from_a_file(mut truth: Setup, truths: &[(&str, f64, f64)]) {
    let experiment = Experiment::from(truth.clone());
    let mut params = initial_parameters(&experiment).unwrap();
    for (name, value, _) in truths {
        params.get_mut(*name).expect(name).value = *value;
    }
    let exact = calculate_all(&experiment, &params).unwrap().remove(0);
    let largest = exact.calculated.iter().copied().fold(0.0, f64::max);
    let mut text = "two phases\ndim 3\n(3i4,2e16.8,2i4)\nlambda 0.71\n".to_owned();
    let all = IntensityList::of(&truth).unwrap();
    for (own, value) in all.observations.iter().zip(&exact.calculated) {
        let sigma = 0.01 * value + 3.0e-4 * largest;
        for (n, one) in (1..).zip(own) {
            let [h, k, l] = one.hkl;
            let [value, sigma] = if n < own.len() {
                [-1.0, 0.0]
            } else {
                [*value, sigma]
            };
            let (phase, domain) = (one.phase + 1, one.domain + 1);
            text += &format!("{h:4}{k:4}{l:4}{value:16.8e}{sigma:16.8e}{phase:4}{domain:4}\n");
        }
    }
    let file = Intensities::parse(&text, IntensityFormat::Fullprof).unwrap();
    let own = ListFile::new(IntensityFormat::Fullprof);
    let (list, data) = own.take(&file, &truth.phases).unwrap();
    assert_eq!(list, all);
    truth.data = Arc::new(data);
    truth.weighting = None;
    truth.terms[0] = TermSpec::Intensities(list).build(&truth.phases).unwrap();
    for (name, value, off) in truths {
        let value = value + off;
        params.insert((*name).into(), Param { value, state: FREE });
    }
    let outcome = rietveld(&Experiment::from(truth), &params, &Control::default()).unwrap();
    assert_eq!(outcome.status, Status::Converged);
    for (name, truth, _) in truths {
        let value = fitted(&outcome, name);
        let off = (value.value - truth) / value.esd.unwrap();
        println!("{name:<16} {truth:>7.4} esd {:.4}", value.esd.unwrap());
        assert!(off.abs() < EXACT, "{name}: {off} esd");
    }
}

fn with_edges(name: &str, cif: &str, [from, to]: [&str; 2]) -> Phase {
    let cif = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/engine/data")
        .join(cif);
    let text = std::fs::read_to_string(cif).unwrap();
    assert!(text.contains(from));
    let mut phase = Phase::from_cif_text(name, text.replace(from, to).into()).unwrap();
    phase.anomalous.table = true;
    phase
}

/// Two crystals grown together, each with two domains, whose reflections lie on one another.
#[test]
fn a_mixed_list_recovers_both_phases_and_their_domains() {
    let of = |phase, domain, [h, k, l]: [i32; 3]| Component {
        phase,
        domain,
        ..single(if domain == 0 { [h, k, l] } else { [k, h, l] })
    };
    let observations = (hkls(7).enumerate())
        .map(|(i, hkl)| {
            let [h, k, l] = hkl;
            let other = [l, h, k];
            match i % 4 {
                0 => vec![
                    of(1, 1, other),
                    of(1, 0, other),
                    of(0, 1, hkl),
                    of(0, 0, hkl),
                ],
                1 => vec![of(0, 0, hkl), of(1, 0, other)],
                2 => vec![of(0, 1, hkl)],
                _ => vec![of(1, 1, other)],
            }
        })
        .collect();
    let mut own = setup(
        "general.cif",
        (1..=hkls(7).count()).map(|n| n as f64).collect(),
    );
    own.phases
        .push(with_edges("h", "general.cif", ["6.0", "6.6"]));
    let list = IntensityList {
        kind: ListKind::Crystal,
        half_wavelength: false,
        domain_scales: false,
        weights: Vec::new(),
        flipping: None,
        observations: Arc::new(observations),
    };
    own.terms = vec![TermSpec::Intensities(list).build(&own.phases).unwrap()];
    recovers_from_a_file(
        own,
        &[
            ("g/scale", 0.4, 0.05),
            ("g/twin2", 0.35, 0.05),
            ("g/Pb1/x", 0.151, 0.004),
            ("g/Pb1/uiso", 0.011, 0.003),
            ("g/S1/y", 0.099, 0.004),
            ("g/O1/z", 0.121, -0.004),
            ("h/scale", 0.15, 0.03),
            ("h/twin2", 0.2, 0.05),
            ("h/Pb1/x", 0.147, 0.004),
            ("h/Pb1/uiso", 0.013, -0.003),
            ("h/S1/y", 0.104, -0.004),
            ("h/O1/z", 0.117, 0.004),
        ],
    );
}

/// A turning molecule of 60 atoms at the corner of a cube (Press & Hüller 1973; the harmonics of
/// Kara & Kurki-Suonio, Acta Cryst. A37 (1981) 201).
#[test]
fn a_crystal_list_recovers_the_harmonics_of_a_shell() {
    let indices = hkls(12).filter(|[h, k, l]| {
        let is_unique = h >= k && k >= l;
        is_unique && (h + k) % 2 == 0 && (k + l) % 2 == 0
    });
    let mut own = list(
        ListKind::Crystal,
        indices.map(|hkl| vec![single(hkl)]).collect(),
    );
    own.terms.truncate(1);
    let mut phase = with_edges("g", "oxide.cif", [" 4.2", " 14.2"]);
    phase.shells.insert(
        "O1".into(),
        Shell {
            radius: 3.5,
            order: 10,
        }
        .into(),
    );
    own.phases = vec![phase];
    recovers_from_a_file(
        own,
        &[
            ("g/scale", 0.4, 0.05),
            ("g/O1/radius", 3.54, 0.03),
            ("g/O1/shell_4_0", 0.12, -0.12),
            ("g/O1/shell_6_0", -0.3, 0.3),
            ("g/O1/shell_8_0", 0.08, -0.08),
            ("g/O1/shell_10_0", 0.4, -0.4),
        ],
    );
}

fn beside_a_pattern() -> Experiment {
    let mut powder = setup(
        "general.cif",
        (0..2500).map(|i| 6.0 + 0.02 * f64::from(i)).collect(),
    );
    powder.background_terms = 1;
    let member = |name: &str, setup| Member {
        name: name.into(),
        weight: 1.0,
        setup,
    };
    let mut experiment = Experiment::from(powder);
    experiment.patterns = vec![
        member("powder", experiment.patterns.remove(0).setup),
        member("crystal", twinned()),
    ];
    experiment
}

/// One structure, a scale each, and the cell from the pattern.
#[test]
fn a_crystal_is_refined_with_a_powder_pattern() {
    let (experiment, mut params, truths) = prepared(beside_a_pattern());
    let names: Vec<&str> = truths.iter().map(|(name, ..)| name.as_str()).collect();
    assert!(names.contains(&"powder/g/scale") && names.contains(&"crystal/g/scale"));
    assert!(names.contains(&"g/Pb1/x") && names.contains(&"crystal/g/twin2"));
    params.insert(
        "g/a".into(),
        Param {
            value: 6.0005,
            state: FREE,
        },
    );
    let outcome = rietveld(&experiment, &params, &Control::default()).unwrap();
    assert_eq!(outcome.status, Status::Converged);
    let mut truths = truths;
    truths.push(("g/a".into(), 6.0, 0.0));
    for (name, truth, _) in &truths {
        let value = fitted(&outcome, name);
        let off = (value.value - truth) / value.esd.unwrap();
        assert!(off.abs() < 0.01, "{name}: {off} esd");
    }
}

#[test]
fn a_cell_of_a_list_is_refined_through_a_tie_to_that_of_the_pattern() {
    let (experiment, params, _) = prepared(beside_a_pattern());
    let tied = |to: &str| State::Tied(Formula::parse(to).unwrap());
    let with = |list: State, pattern: State| {
        let mut params = params.clone();
        let own = |state| Param { value: 6.0, state };
        params.insert("crystal/g/a".into(), own(list));
        params.insert("g/a".into(), own(pattern));
        rietveld(&experiment, &params, &Control::default())
    };
    for (list, pattern) in [(tied("{g/a}"), FREE), (FREE, tied("{crystal/g/a}"))] {
        let outcome = with(list, pattern).unwrap();
        assert!((fitted(&outcome, "crystal/g/a").value - 6.0).abs() < 1.0e-5);
    }
    let said = reason(with(FREE, FREE));
    assert!(
        said.contains("crystal/g/a cannot be refined: a list"),
        "{said}"
    );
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

/// The limits give all parameters of one call together a 1 % chance of failing a right program.
fn pulls_are_standard_normal(experiment: Experiment, limits: [f64; 3]) {
    let (exact, params, truths) = prepared(experiment);
    let setup = &exact.patterns[0].setup;
    let given = setup
        .data
        .intensity
        .iter()
        .zip(setup.data.sigma.as_ref().unwrap());
    let noise: Vec<f64> = given
        .map(|(y, sigma)| match setup.weighting {
            Some(Weighting::Shelx { a, b, .. }) => (sigma * sigma + (a * y).powi(2) + b * y).sqrt(),
            _ => *sigma,
        })
        .collect();
    let next = AtomicU64::new(1);
    let threads = std::thread::available_parallelism().map_or(1, |n| n.get().div_ceil(2));
    let pulls: Vec<Vec<f64>> = std::thread::scope(|scope| {
        let work = || {
            let mut rows = Vec::new();
            loop {
                let seed = next.fetch_add(1, Ordering::Relaxed);
                if seed > SEEDS {
                    return rows;
                }
                let mut noisy = exact.clone();
                let data = Arc::make_mut(&mut noisy.patterns[0].setup.data);
                let mut normal = normals(seed.wrapping_mul(0x9E37_79B9_7F4A_7C15));
                for (y, sigma) in data.intensity.iter_mut().zip(&noise) {
                    *y += sigma * normal();
                }
                let outcome = rietveld(&noisy, &params, &Control::default()).unwrap();
                assert_eq!(outcome.status, Status::Converged, "seed {seed}");
                let pull = |(name, truth, _): &(String, f64, f64)| {
                    let value = fitted(&outcome, name);
                    (value.value - truth) / value.esd.unwrap()
                };
                rows.push(truths.iter().map(pull).collect());
            }
        };
        let workers: Vec<_> = (0..threads).map(|_| scope.spawn(work)).collect();
        workers
            .into_iter()
            .flat_map(|w| w.join().unwrap())
            .collect()
    });
    let count = pulls.len() as f64;
    let [mean_limit, low, high] = limits;
    let mut failed = Vec::new();
    for (i, (name, ..)) in truths.iter().enumerate() {
        let mean = pulls.iter().map(|p| p[i]).sum::<f64>() / count;
        let variance = pulls.iter().map(|p| (p[i] - mean).powi(2)).sum::<f64>() / (count - 1.0);
        let spread = variance.sqrt();
        println!("{name:<16} mean {mean:>7.3} spread {spread:.3}");
        if mean.abs() > mean_limit || spread < low || spread > high {
            failed.push(name);
        }
    }
    assert!(failed.is_empty(), "outside the limits: {failed:?}");
}

#[test]
fn pulls_of_a_twinned_crystal_are_standard_normal() {
    pulls_are_standard_normal(Experiment::from(twinned()), [0.448, 0.694, 1.330]);
}

#[test]
fn pulls_with_a_share_of_half_the_wavelength_are_standard_normal() {
    pulls_are_standard_normal(
        Experiment::from(with_half_wavelength()),
        [0.451, 0.693, 1.331],
    );
}

#[test]
fn pulls_of_a_directional_extinction_are_standard_normal() {
    pulls_are_standard_normal(Experiment::from(directional()), [0.458, 0.689, 1.337]);
}

#[test]
fn pulls_with_shelx_weights_are_standard_normal() {
    let mut own = twinned();
    own.weighting = Some(Weighting::Shelx {
        a: 0.01,
        b: 0.05,
        c: 0.0,
        d: 0.0,
        e: 0.0,
        f: 0.0,
    });
    // Those of `prepared` take their place.
    Arc::make_mut(&mut own.data).sigma = Some(vec![1.0; own.data.intensity.len()]);
    pulls_are_standard_normal(Experiment::from(own), [0.448, 0.694, 1.330]);
}

#[test]
fn pulls_of_powder_clusters_are_standard_normal() {
    pulls_are_standard_normal(Experiment::from(clusters()), [0.446, 0.696, 1.328]);
}

fn reason<T>(result: Result<T, EngineError>) -> String {
    result.err().expect("refused").to_string()
}

#[test]
fn a_cell_that_only_a_list_has_is_not_refined() {
    let (experiment, mut params, _) = prepared(Experiment::from(twinned()));
    params.get_mut("g/a").unwrap().state = FREE;
    let said = reason(rietveld(&experiment, &params, &Control::default()));
    assert!(
        said.contains("g/a cannot be refined: a list of intensities says nothing of the cell"),
        "{said}"
    );
    let said = reason(lebail(&experiment, &params, &Control::default()));
    assert!(said.contains("list of intensities"), "{said}");
}

#[test]
fn a_list_that_makes_no_sense_is_refused() {
    let said = |change: fn(&mut Setup)| {
        let mut own = clusters();
        change(&mut own);
        reason(initial_parameters(&own).and_then(|params| calculate_all(&own, &params)))
    };
    let missing = said(|own| Arc::make_mut(&mut own.data).two_theta[3] = 1000.0);
    assert!(missing.contains("none with the number 1000"), "{missing}");
    let background = said(|own| own.background_terms = 2);
    assert!(background.contains("a background"), "{background}");
    let powder = said(|own| {
        let term = Extinction::new(0, &own.phases[0], ExtinctionModel::Anisotropic, 0.0);
        own.terms[1] = Arc::new(term);
    });
    assert!(
        powder.contains("needs the intensities of a crystal"),
        "{powder}"
    );
    let far = said(|own| {
        own.lines = vec![Line::sharp(5.0)];
        own.phases[0].anomalous.table = false;
    });
    assert!(far.contains("has no Bragg angle at 5 Å"), "{far}");
    let white = |change: fn(&mut Setup)| {
        let mut own = in_a_white_beam();
        change(&mut own);
        reason(initial_parameters(&own).and_then(|params| calculate_all(&own, &params)))
    };
    let electrons = white(|own| own.radiation = Radiation::Electron);
    assert!(electrons.contains("of electrons"), "{electrons}");
    let x_rays = white(|own| {
        own.radiation = Radiation::XRay { polarization: 0.5 };
        own.phases[0].anomalous.table = true;
    });
    assert!(x_rays.contains("f′ and f″ from the table"), "{x_rays}");
    let satellite = Component {
        satellite: 1,
        ..single([1, 1, 1])
    };
    let own = list(ListKind::Crystal, vec![vec![satellite]; 2]);
    let said = reason(initial_parameters(&own));
    assert!(said.contains("neither propagation vectors"), "{said}");
}

#[test]
fn an_absent_reflection_of_a_list_is_told() {
    let own = list(
        ListKind::Crystal,
        vec![vec![single([1, 0, 0])], vec![single([1, 1, 1])]],
    );
    let params = initial_parameters(&own).unwrap();
    let calculation = &calculate_all(&own, &params).unwrap()[0];
    assert!(calculation.calculated[0].abs() < 1.0e-9 * calculation.calculated[1]);
    let told = |warning: &String| warning.contains("leaves nothing of 1 of the listed");
    assert!(calculation.warnings.iter().any(told), "{calculation:?}");
}

#[test]
fn the_r_factor_on_f_takes_intensities_below_zero_as_zero() {
    let found = IntensityList::r_of_f(&[100.0, 25.0, -3.0], &[81.0, 36.0, 4.0]);
    assert!((found - 4.0 / 15.0).abs() < 1.0e-12, "{found}");
}

#[test]
fn a_list_is_the_same_after_writing_and_reading() {
    let spec = twinned().terms[0].spec().unwrap();
    let text = serde_json::to_string(&spec).unwrap();
    assert_eq!(serde_json::from_str::<TermSpec>(&text).unwrap(), spec);
    assert!(text.starts_with(
        r#"{"intensities":{"kind":"crystal","observations":[[{"hkl":[0,1,1]}],[{"hkl":[1,0,2],"domain":1}]"#
    ), "{}", &text[..200]);
}

/// With weights that follow the fit, the result solves the equations of least squares with the σ
/// of its own calculated intensities.
#[test]
fn shelx_weights_are_those_of_the_result() {
    for [c, d, e] in [[0.0; 3], [3.0, 0.4, 2.0], [-3.0, 0.4, -0.5]] {
        shelx_weights_of_the_result(c, d, e);
    }
}

fn shelx_weights_of_the_result(c: f64, d: f64, e: f64) {
    let (mut experiment, params, _) = prepared(Experiment::from(twinned()));
    let [a, b, f] = [0.05, 0.8, 0.4];
    let mut normal = normals(77);
    {
        let setup = &mut experiment.patterns[0].setup;
        setup.weighting = Some(Weighting::Shelx { a, b, c, d, e, f });
        let data = Arc::make_mut(&mut setup.data);
        for (y, sigma) in data.intensity.iter_mut().zip(data.sigma.as_ref().unwrap()) {
            *y += sigma * normal();
        }
    }
    let followed = rietveld(&experiment, &params, &Control::default()).unwrap();
    assert_eq!(followed.status, Status::Converged);
    assert_eq!(followed.deviance, None);
    let mut fixed = experiment.clone();
    let list = IntensityList::of(&fixed.patterns[0].setup).unwrap();
    let q = one_over_d(&params);
    let setup = &mut fixed.patterns[0].setup;
    setup.weighting = None;
    let data = Arc::make_mut(&mut setup.data);
    let calculated = &followed.patterns[0].calculated;
    let points = data.intensity.iter().zip(calculated);
    let points = points.zip(data.sigma.as_ref().unwrap());
    let sigma = (points.zip(&*list.observations))
        .map(|(((y, calculated), sigma), own)| {
            let p = f * y.max(0.0) + (1.0 - f) * calculated;
            let [h, k, l] = own[0].hkl.map(f64::from);
            let s = 0.5 * q([h, k, l]);
            let share = match c {
                0.0 => 1.0,
                c if c > 0.0 => (c * s * s).exp(),
                c => 1.0 - (c * s * s).exp(),
            };
            ((sigma * sigma + a * a * p * p + b * p + d + e * s) / share).sqrt()
        })
        .collect::<Vec<f64>>();
    let free = followed.patterns[0].factors.free;
    let told = sigma_of(&experiment.patterns[0].setup, calculated, free).unwrap();
    for (told, sigma) in told.unwrap().iter().zip(&sigma) {
        assert!((told / sigma - 1.0).abs() < 1.0e-9, "{told} {sigma}");
    }
    data.sigma = Some(sigma);
    let again = rietveld(&fixed, &followed.params, &Control::default()).unwrap();
    for value in &again.values {
        let own = fitted(&followed, &value.name);
        let esd = value.esd.unwrap();
        assert!((own.value - value.value).abs() < 1.0e-3 * esd, "{value:?}");
        assert!((own.esd.unwrap() / esd - 1.0).abs() < 1.0e-3, "{value:?}");
    }
}

/// The result is that of σ multiplied beforehand by the √χ² that the list has in it.
#[test]
fn weights_that_follow_chi2_let_the_worse_list_count_less() {
    let (mut experiment, params, _) = prepared(beside_a_pattern());
    let crystal = |experiment: &mut Experiment, change: &dyn Fn(&mut Setup)| {
        change(&mut experiment.patterns[1].setup);
    };
    crystal(&mut experiment, &|setup| {
        let mut normal = normals(81);
        let data = Arc::make_mut(&mut setup.data);
        for (y, sigma) in data.intensity.iter_mut().zip(data.sigma.as_ref().unwrap()) {
            *y += 3.0 * sigma * normal();
        }
    });
    let plain = rietveld(&experiment, &params, &Control::default()).unwrap();
    crystal(&mut experiment, &|setup| {
        setup.weighting = Some(Weighting::Chi2)
    });
    let followed = rietveld(&experiment, &params, &Control::default()).unwrap();
    assert_eq!(followed.status, Status::Converged);
    let left = followed.patterns[1].factors.chi2;
    assert!((left - 1.0).abs() < 1.0e-3, "{left}");

    let setup = &experiment.patterns[1].setup;
    let own = &followed.patterns[1];
    let sigma = setup.data.sigma.clone().unwrap();
    let points = setup.data.intensity.iter().zip(&own.calculated).zip(&sigma);
    let misfit: f64 = points.map(|((y, c), s)| ((y - c) / s).powi(2)).sum();
    let chi2 = misfit / (sigma.len() - own.factors.free) as f64;
    assert!((chi2 - 9.0).abs() < 3.0, "{chi2}");
    let told = format!("crystal: the σ of the list are {:.3} times", chi2.sqrt());
    assert!(followed.warnings.iter().any(|w| w.starts_with(&told)));

    let mut fixed = experiment.clone();
    crystal(&mut fixed, &|setup| {
        setup.weighting = None;
        let own = sigma.iter().map(|s| s * chi2.sqrt()).collect();
        Arc::make_mut(&mut setup.data).sigma = Some(own);
    });
    let again = rietveld(&fixed, &params, &Control::default()).unwrap();
    for value in &again.values {
        let own = fitted(&followed, &value.name);
        let esd = value.esd.unwrap();
        assert!((own.value - value.value).abs() < 1.0e-3 * esd, "{value:?}");
        assert!((own.esd.unwrap() / esd - 1.0).abs() < 1.0e-3, "{value:?}");
    }
    let x = |outcome: &Outcome| fitted(outcome, "g/Pb1/x").esd.unwrap();
    assert!(x(&followed) > 1.05 * x(&plain));
}

#[test]
fn weights_that_follow_chi2_need_a_misfit() {
    let (mut experiment, params, _) = prepared(Experiment::from(twinned()));
    experiment.patterns[0].setup.weighting = Some(Weighting::Chi2);
    let said = reason(rietveld(&experiment, &params, &Control::default()));
    assert!(said.contains("need a misfit"), "{said}");
    let mut pattern = setup("general.cif", vec![10.0, 10.1]);
    pattern.weighting = Some(Weighting::Chi2);
    let said = reason(initial_parameters(&pattern));
    assert!(said.contains("follow χ² are for a list"), "{said}");
}

/// The σ of the data are only the start: a fit that does not converge with them goes on.
#[test]
fn shelx_weights_are_used_after_a_first_fit_that_does_not_converge() {
    let noisy = |weighting| {
        let (mut experiment, params, _) = prepared(Experiment::from(twinned()));
        let mut normal = normals(79);
        let setup = &mut experiment.patterns[0].setup;
        setup.weighting = weighting;
        let data = Arc::make_mut(&mut setup.data);
        for (y, sigma) in data.intensity.iter_mut().zip(data.sigma.as_ref().unwrap()) {
            *y += sigma * normal();
        }
        (experiment, params)
    };
    let (mut plain, params) = noisy(None);
    let control = Control::default();
    let needed = rietveld(&plain, &params, &control).unwrap().iterations;
    let limit = needed - 1;
    plain.patterns[0].setup.max_iterations = limit;
    let stopped = Status::NotConverged("max_iterations".into());
    assert_eq!(rietveld(&plain, &params, &control).unwrap().status, stopped);

    let (mut own, params) = noisy(Some(shelx(0.05, [0.0; 3], 0.4)));
    let whole = rietveld(&own, &params, &control).unwrap();
    own.patterns[0].setup.max_iterations = limit;
    let found = rietveld(&own, &params, &control).unwrap();
    assert_eq!(found.status, Status::Converged);
    assert_eq!(found.warnings, whole.warnings);
    for value in &found.values {
        let wanted = fitted(&whole, &value.name);
        let off = (value.value - wanted.value).abs();
        assert!(off < 1.0e-3 * value.esd.unwrap(), "{value:?} {wanted:?}");
    }

    let told = |outcome: &Outcome| {
        let mut warnings = outcome.warnings.iter();
        warnings.any(|own| own.contains("were not used"))
    };
    let cancelled = Control::default();
    cancelled.cancel();
    let outcome = rietveld(&own, &params, &cancelled).unwrap();
    assert_eq!(outcome.status, Status::Cancelled);
    assert!(told(&outcome) && !told(&found));

    // The second fit ends at the limit too, with the weights of the first one's pattern.
    own.patterns[0].setup.max_iterations = 1;
    let outcome = rietveld(&own, &params, &control).unwrap();
    assert_eq!((outcome.status.clone(), outcome.iterations), (stopped, 2));
    assert!(!told(&outcome));

    // Weights that the unfinished pattern cannot give leave its fit, and say so.
    own.patterns[0].setup.weighting = Some(shelx(0.0, [0.0, -1.0e9, 0.0], 0.3));
    let outcome = rietveld(&own, &params, &control).unwrap();
    assert!(outcome.status != Status::Converged && told(&outcome));
}

fn shelx(a: f64, [c, d, e]: [f64; 3], f: f64) -> Weighting {
    Weighting::Shelx {
        a,
        b: 0.0,
        c,
        d,
        e,
        f,
    }
}

/// 1/d of h, k, l in the cell of the parameters.
fn one_over_d(params: &Params) -> impl Fn([f64; 3]) -> f64 {
    let of = |name: &str| params[&format!("g/{name}")].value;
    let [a, b, c] = ["a", "b", "c"].map(of);
    let [alpha, beta, gamma] = ["alpha", "beta", "gamma"].map(|n| {
        let angle = params.get(&format!("g/{n}"));
        angle.map_or(90.0, |own| own.value).to_radians()
    });
    let x = [a, 0.0, 0.0];
    let y = [b * gamma.cos(), b * gamma.sin(), 0.0];
    let z1 = (alpha.cos() - beta.cos() * gamma.cos()) / gamma.sin();
    let z = [
        c * beta.cos(),
        c * z1,
        c * (1.0 - beta.cos().powi(2) - z1 * z1).sqrt(),
    ];
    let cross = |u: [f64; 3], v: [f64; 3]| {
        [
            u[1] * v[2] - u[2] * v[1],
            u[2] * v[0] - u[0] * v[2],
            u[0] * v[1] - u[1] * v[0],
        ]
    };
    let volume = x[0] * y[1] * z[2];
    let axes = [cross(y, z), cross(z, x), cross(x, y)];
    move |hkl| {
        let along = |i: usize| (0..3).map(|j| hkl[j] * axes[j][i]).sum::<f64>() / volume;
        (0..3).map(|i| along(i).powi(2)).sum::<f64>().sqrt()
    }
}

#[test]
fn equal_weights_are_those_of_the_mean_variance() {
    let (mut experiment, params, _) = prepared(Experiment::from(twinned()));
    let mut normal = normals(78);
    let setup = &mut experiment.patterns[0].setup;
    let data = Arc::make_mut(&mut setup.data);
    let given = data.sigma.clone().unwrap();
    for (y, sigma) in data.intensity.iter_mut().zip(&given) {
        *y += sigma * normal();
    }
    let mut equal = experiment.clone();
    experiment.patterns[0].setup.weighting = Some(Weighting::Common);
    let mean = given.iter().map(|s| s * s).sum::<f64>() / given.len() as f64;
    Arc::make_mut(&mut equal.patterns[0].setup.data).sigma = Some(vec![mean.sqrt(); given.len()]);
    let [own, wanted] = [&experiment, &equal].map(|all| {
        let found = rietveld(all, &params, &Control::default()).unwrap();
        found
            .values
            .iter()
            .map(|v| (v.value, v.esd))
            .collect::<Vec<_>>()
    });
    assert_eq!(own, wanted);
    let setup = &mut experiment.patterns[0].setup;
    Arc::make_mut(&mut setup.data).sigma = None;
    let said = reason(initial_parameters(&*setup));
    assert!(said.contains("the mean σ² need σ in the data"), "{said}");
}

#[test]
fn shelx_weights_without_a_positive_variance_are_refused() {
    let (mut experiment, params, _) = prepared(Experiment::from(twinned()));
    experiment.patterns[0].setup.weighting = Some(shelx(0.0, [0.0, -1.0e9, 0.0], 0.3));
    let said = reason(rietveld(&experiment, &params, &Control::default()));
    assert!(said.contains("intensity 1 of the data without"), "{said}");
}

#[test]
fn shelx_weights_are_refused_where_they_mean_nothing() {
    let weights = |a, f| Some(shelx(a, [0.0; 3], f));
    let said = |setup: &Setup| reason(initial_parameters(setup));
    let mut own = twinned();
    own.weighting = weights(0.1, 0.3);
    assert!(said(&own).contains("need σ in the data"));
    Arc::make_mut(&mut own.data).sigma = Some(vec![1.0; own.data.intensity.len()]);
    assert!(initial_parameters(&own).is_ok());
    for (a, f) in [(-0.1, 0.3), (0.1, 1.5), (f64::NAN, 0.3)] {
        own.weighting = weights(a, f);
        assert!(said(&own).contains("need a and b of 0 or more"));
    }
    let mut pattern = setup("general.cif", vec![10.0, 10.1]);
    pattern.weighting = weights(0.1, 0.3);
    assert!(initial_parameters(&pattern).is_ok());
    for angles in [[3.0, 0.0, 0.0], [0.0, 0.0, 1.0]] {
        pattern.weighting = Some(shelx(0.1, angles, 0.3));
        assert!(said(&pattern).contains("with c or e are for a list of intensities"));
    }
    pattern.weighting = Some(Weighting::Common);
    assert!(said(&pattern).contains("are for a list of intensities"));
    let text = serde_json::from_str(r#"{"shelx": {"a": 0.1}}"#).unwrap();
    assert_eq!(weights(0.1, 1.0 / 3.0), Some(text));
}

fn taken(
    text: &str,
    format: IntensityFormat,
    change: impl FnOnce(&mut ListFile),
) -> Result<(IntensityList, Pattern), EngineError> {
    let mut own = ListFile::new(format);
    change(&mut own);
    let phases = setup("general.cif", vec![1.0]).phases;
    own.take(&Intensities::parse(text, format).unwrap(), &phases)
}

#[test]
fn the_matrix_of_a_twin_gives_the_reflections_of_its_domain() {
    let text = "1 2 0 5 1\n0 2 1 6 1\n1 1 2 7 2\n";
    // The second domain is half as long along c*.
    let twin = [[0.0, 1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, -0.5]];
    let (list, data) = taken(text, IntensityFormat::Columns, |own| own.twins = vec![twin]).unwrap();
    let second = |hkl| Component {
        domain: 1,
        ..single(hkl)
    };
    assert_eq!(
        *list.observations,
        [
            vec![single([1, 2, 0]), second([2, 1, 0])],
            vec![single([0, 2, 1])],
            vec![single([1, 1, 2]), second([1, 1, -1])],
        ]
    );
    assert_eq!(list.kind, ListKind::Crystal);
    assert_eq!(data.two_theta, [1.0, 2.0, 3.0]);
    assert_eq!(data.intensity, [5.0, 6.0, 7.0]);
    assert_eq!(data.sigma, Some(vec![1.0, 1.0, 2.0]));
}

#[test]
fn a_file_of_a_white_beam_gives_each_reflection_its_own() {
    let row = "   1   2   0     5.00     1.00  1   1.2000  40.0000   0.9000   0.1500";
    let text = format!("t\n(3i4,2f9.2,i3,4f9.4)\n0\n{row}\n{row}\n");
    for (transmission, wanted) in [(false, 1.0), (true, 0.9)] {
        let change = |own: &mut ListFile| own.transmission = transmission;
        let (list, _) = taken(&text, IntensityFormat::White, change).unwrap();
        let beam = Some(OwnBeam {
            wavelength: 1.2,
            transmission: wanted,
        });
        assert_eq!(list.observations[0][0].beam, beam);
    }
    let said = reason(taken(
        "1 2 0 5 1\n0 2 1 6 1\n",
        IntensityFormat::Columns,
        |own| {
            own.transmission = true;
        },
    ));
    assert!(
        said.contains("an absorption for every reflection"),
        "{said}"
    );
}

#[test]
fn a_file_can_name_the_phase_of_each_reflection() {
    let mut phases = setup("general.cif", vec![1.0]).phases;
    phases.push(phases[0].clone());
    phases[1].name = "h".into();
    let text = "1 2 0 5 1 2 1\n0 2 1 6 1 1 2\n";
    let file = Intensities::parse(text, IntensityFormat::Columns).unwrap();
    let mut own = ListFile::new(IntensityFormat::Columns);
    let (list, _) = own.take(&file, &phases).unwrap();
    let of = |phase, domain, hkl| Component {
        phase,
        domain,
        ..single(hkl)
    };
    assert_eq!(
        *list.observations,
        [vec![of(1, 0, [1, 2, 0])], vec![of(0, 1, [0, 2, 1])]]
    );
    let said = reason(own.take(&file, &phases[..1]));
    assert!(said.contains("of phase 2, and there are 1"), "{said}");
    own.phase = Some("h".into());
    let said = reason(own.take(&file, &phases));
    assert!(said.contains("the list takes none"), "{said}");
}

#[test]
fn weak_intensities_are_left_out_and_the_others_keep_their_numbers() {
    let text = "1 2 0 5 1\n0 2 1 2.9 1\n1 1 2 -7 1\n1 1 1 6 2\n1 1 3 7 1\n";
    let cut = |least: Option<f64>| {
        let own = taken(text, IntensityFormat::Columns, |own| {
            own.min_over_sigma = least.map(Least::All)
        });
        own.unwrap()
    };
    let (list, data) = cut(Some(3.0));
    assert_eq!(list.observations.len(), 5);
    assert_eq!(data.two_theta, [1.0, 4.0, 5.0]);
    assert_eq!(data.intensity, [5.0, 6.0, 7.0]);
    assert_eq!(data.sigma, Some(vec![1.0, 2.0, 1.0]));
    assert_eq!(cut(None).1.two_theta.len(), 5);
    let said = reason(taken(text, IntensityFormat::Columns, |own| {
        own.min_over_sigma = Some(Least::All(f64::NAN));
    }));
    assert!(said.contains("has to be a number"), "{said}");
}

#[test]
fn a_file_with_phases_has_a_limit_and_a_weight_for_each() {
    let mut phases = setup("general.cif", vec![1.0]).phases;
    phases.push(phases[0].clone());
    phases[1].name = "h".into();
    let text = "1 2 0 2 1 1 1\n0 2 1 2 1 2 1\n1 1 2 9 1 2 1\n";
    let file = Intensities::parse(text, IntensityFormat::Columns).unwrap();
    let mut own = ListFile::new(IntensityFormat::Columns);
    own.min_over_sigma = Some(Least::ByPhase([("h".into(), 3.0)].into()));
    own.weights = [("h".into(), 4.0)].into();
    let (list, data) = own.take(&file, &phases).unwrap();
    assert_eq!(data.two_theta, [1.0, 3.0]);
    assert_eq!(list.weights, [1.0, 4.0]);
    own.weights = [("k".into(), 4.0)].into();
    assert!(reason(own.take(&file, &phases)).contains("no phase is named k"));
}

/// Two phases with one scale, of which the second asks for 1.2 times the first: with errors in
/// proportion to the intensities the scale is their mean with the weights.
#[test]
fn a_phase_of_a_list_counts_by_its_weight() {
    let all: Vec<_> = hkls(4).map(|hkl| vec![single(hkl)]).collect();
    let mut setup = list(ListKind::Crystal, all.clone());
    setup.phases.push(setup.phases[0].clone());
    setup.phases[1].name = "h".into();
    let own = (0..).zip(&all).map(|(i, own)| {
        vec![Component {
            phase: i % 2,
            ..own[0]
        }]
    });
    let mut of_both = IntensityList::of(&setup).unwrap().clone();
    of_both.observations = Arc::new(own.collect());
    setup.terms = vec![TermSpec::Intensities(of_both).build(&setup.phases).unwrap()];
    let with = |setup: &Setup, weights: &[f64]| {
        let mut list = IntensityList::of(setup).unwrap().clone();
        list.weights = weights.to_vec();
        let mut setup = setup.clone();
        setup.terms = vec![TermSpec::Intensities(list).build(&setup.phases).unwrap()];
        Experiment::from(setup)
    };
    let mut params = initial_parameters(&with(&setup, &[])).unwrap();
    params.get_mut("g/scale").unwrap().value = 1.0;
    params.get_mut("h/scale").unwrap().state = State::Tied(Formula::parse("{g/scale}").unwrap());
    let plain = calculate(&with(&setup, &[]).patterns[0].setup, &params)
        .unwrap()
        .calculated;
    let data = Arc::make_mut(&mut setup.data);
    let asked = |i: usize| if i.is_multiple_of(2) { 1.0 } else { 1.2 };
    data.intensity = (0..).zip(&plain).map(|(i, y)| asked(i) * y).collect();
    data.sigma = Some(plain.iter().map(|y| 0.05 * y).collect());
    setup.weighting = None;
    params.get_mut("g/scale").unwrap().state = FREE;
    let scale = |setup: &Setup, weights: &[f64]| {
        let own = with(setup, weights);
        let done = rietveld(&own, &params, &Control::default()).unwrap();
        (own, fitted(&done, "g/scale").value, done)
    };
    let [first, second] = [0, 1].map(|half| (plain.iter().skip(half).step_by(2)).count() as f64);
    let mean = |w: f64| (first + 1.2 * w * second) / (first + w * second);
    for weights in [
        vec![],
        vec![1.0, 4.0],
        vec![1.0, 0.25],
        vec![4.0, 1.0],
        vec![0.25],
    ] {
        let w = match weights[..] {
            [] => 1.0,
            [one] => 1.0 / one,
            _ => weights[1] / weights[0],
        };
        let (own, found, _) = scale(&setup, &weights);
        assert!((found - mean(w)).abs() < 1.0e-6, "{weights:?} {found}");
        let own = &own.patterns[0].setup;
        assert_eq!(own.errors(), setup.data.sigma);
    }

    setup.weighting = Some(Weighting::Shelx {
        a: 0.2,
        b: 0.0,
        c: 0.0,
        d: 0.0,
        e: 0.0,
        f: 1.0 / 3.0,
    });
    let (own, found, done) = scale(&setup, &[1.0, 4.0]);
    let free = done.patterns[0].factors.free;
    let sigma = |own: &Experiment| {
        let calculated = &done.patterns[0].calculated;
        sigma_of(&own.patterns[0].setup, calculated, free)
            .unwrap()
            .unwrap()
    };
    let (own, bare) = (sigma(&own), sigma(&with(&setup, &[])));
    let [mut above, mut below] = [0.0; 2];
    for (i, y) in plain.iter().enumerate() {
        let share = if i.is_multiple_of(2) { 1.0 } else { 2.0 };
        assert!((bare[i] / own[i] - share).abs() < 1.0e-12);
        let p = y * (asked(i) + 2.0 * found) / 3.0;
        let expected = (0.05 * y).hypot(0.2 * p) / share;
        assert!((own[i] / expected - 1.0).abs() < 1.0e-6);
        above += asked(i) * (y / own[i]).powi(2);
        below += (y / own[i]).powi(2);
    }
    assert!((found - above / below).abs() < 1.0e-5, "{found}");

    let both = Component {
        phase: 0,
        ..single([1, 2, 3])
    };
    let mut list = IntensityList::of(&setup).unwrap().clone();
    list.weights = vec![1.0, 4.0];
    let mut sums = Vec::clone(&list.observations);
    sums[1].push(both);
    list.observations = Arc::new(sums);
    setup.weighting = None;
    setup.terms = vec![TermSpec::Intensities(list).build(&setup.phases).unwrap()];
    assert_eq!(setup.sigma().unwrap()[1], setup.errors().unwrap()[1]);
}

#[test]
fn a_sigma_of_zero_is_none() {
    let of = |text, least: Option<f64>| {
        taken(text, IntensityFormat::Columns, |own| {
            own.min_over_sigma = least.map(Least::All);
        })
    };
    let (list, data) = of("1 2 0 5 0\n0 2 1 2 1\n1 1 2 7 2\n", None).unwrap();
    assert_eq!(list.observations.len(), 3);
    assert_eq!(data.two_theta, [2.0, 3.0]);
    assert_eq!(data.sigma, Some(vec![1.0, 2.0]));

    let none = "1 2 0 5 0\n0 2 1 2 0\n";
    let (_, data) = of(none, None).unwrap();
    assert_eq!((data.intensity, data.sigma), (vec![5.0, 2.0], None));
    let said = reason(of(none, Some(3.0)));
    assert!(said.contains("needs a file with σ"), "{said}");
}

#[test]
fn a_list_without_sigma_is_refined_with_equal_weights() {
    let (mut experiment, params, truths) = prepared(Experiment::from(twinned()));
    let setup = &mut experiment.patterns[0].setup;
    Arc::make_mut(&mut setup.data).sigma = None;
    setup.weighting = Some(Weighting::Unit);
    let outcome = rietveld(&experiment, &params, &Control::default()).unwrap();
    for (name, truth, off) in &truths {
        let left = fitted(&outcome, name).value - truth;
        assert!(left.abs() < 1.0e-3 * off.abs(), "{name}: {left}");
    }
}

#[test]
fn partial_structure_factors_are_taken_when_asked_for() {
    let text = "t\n(3i4,2f8.2,2f8.3)\n1 0 0\n   1   1   0    1.00    1.00   0.500  -0.250\n   1   1   1    1.00    1.00   0.000   0.125\n";
    let of = |text: &str, change: &dyn Fn(&mut ListFile)| {
        taken(text, IntensityFormat::Fullprof, |own| {
            own.partial = Some(10.0);
            change(own);
        })
    };
    let partial = |list: &IntensityList| -> Vec<[f64; 2]> {
        list.observations.iter().map(|own| own[0].partial).collect()
    };
    let (list, _) = of(text, &|_| ()).unwrap();
    assert_eq!(partial(&list), [[5.0, -2.5], [0.0, 1.25]]);
    let back: IntensityList = serde_json::from_str(&serde_json::to_string(&list).unwrap()).unwrap();
    assert_eq!(back, list);
    let (list, _) = of(text, &|own| own.partial = None).unwrap();
    assert_eq!(partial(&list), [[0.0; 2]; 2]);
    let row = "    1.00    1.00   1   1.200  40.000   0.900   0.150";
    let white = format!(
        "t\n(3i4,2f8.2,i4,6f8.3)\n0\n   1   1   0{row}   0.500  -0.250\n   1   1   1{row}   0.000   0.125\n"
    );
    let (list, _) = taken(&white, IntensityFormat::White, |own| {
        own.partial = Some(10.0)
    })
    .unwrap();
    assert_eq!(partial(&list), [[5.0, -2.5], [0.0, 1.25]]);
    let short = text.replace("   0.000   0.125", "");
    let said = reason(of(&short, &|_| ()));
    assert!(said.contains("structure factor for 1 1 1"), "{said}");
    let said = reason(of(text, &|own| own.partial = Some(0.0)));
    assert!(said.contains("other than 0"), "{said}");
    let unit = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    let said = reason(of(text, &|own| own.twins = vec![unit]));
    assert!(said.contains("that a matrix brings"), "{said}");

    let phases = setup("general.cif", vec![1.0]).phases;
    let built = |change: &dyn Fn(&mut IntensityList)| {
        let mut own = of(text, &|_| ()).unwrap().0;
        change(&mut own);
        reason(TermSpec::Intensities(own).build(&phases))
    };
    let said = built(&|own| own.kind = ListKind::Powder);
    assert!(said.contains("and is of a powder"), "{said}");
    let said = built(&|own| own.half_wavelength = true);
    assert!(said.contains("none for λ/2"), "{said}");
    let said = built(&|own| Arc::make_mut(&mut own.observations)[0][0].partial[1] = f64::NAN);
    assert!(said.contains("that is no number"), "{said}");
}

#[test]
fn what_a_file_is_taken_for_has_to_fit_it() {
    let text = "1 2 0 5 1\n0 2 1 6 1 2\n";
    let of = |text: &str, change: &dyn Fn(&mut ListFile)| {
        reason(taken(text, IntensityFormat::Columns, change))
    };
    let unit = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    let named = of(text, &|own| own.phase = Some("h".into()));
    assert!(named.contains("no phase is named h"), "{named}");
    let twice = of(text, &|own| own.twins = vec![unit]);
    assert!(twice.contains("the file has the domains"), "{twice}");
    let one = "1 2 0 5 1\n0 2 1 6 1\n";
    let flat = of(one, &|own| own.twins = vec![[[0.0; 3]; 3]]);
    assert!(flat.contains("no inverse"), "{flat}");
    let powder = of(one, &|own| {
        (own.kind, own.twins) = (Some(ListKind::Powder), vec![unit]);
    });
    assert!(powder.contains("a powder has no twins"), "{powder}");
    let away = of(one, &|own| {
        own.twins = vec![unit.map(|row| row.map(|c| 0.3 * c))];
    });
    assert!(away.contains("domain 2 has no reflection"), "{away}");
    let fullprof = "t\n(4i4,2f8.2)\n1 0 0\n1\n1 0.5 0 0\n   1   0   0   1    1.00    1.00\n   1   1   0   1    1.00    1.00\n";
    let wave = reason(taken(fullprof, IntensityFormat::Fullprof, |_| ()));
    assert!(wave.contains("0.5 0 0 of the file is none"), "{wave}");
    let kind = fullprof
        .replace("1\n1 0.5 0 0\n", "")
        .replace("(4i4", "(3i4,x,x,x,x");
    let kind = reason(taken(&kind, IntensityFormat::Fullprof, |own| {
        own.kind = Some(ListKind::Powder);
    }));
    assert!(kind.contains("the file says whether"), "{kind}");
}
