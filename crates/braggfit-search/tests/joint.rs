mod made;
mod made_moments;

use std::sync::Arc;

use braggfit_engine::{
    BasisVector, Component, Control, Extinction, ExtinctionModel, Flipping, FormFactor, Formula,
    IntensityList, ListKind, MagneticSite, Moments, Params, Radiation, ScatteringLength, Setup,
    State, TermSpec, calculate, parameters,
};
use braggfit_io::Pattern;
use braggfit_search::{
    Intensities, JointProblem, Options, ProfilePoint, Report, Scale, SearchError, beside_positions,
    domain_shares, extinctions, search_joint, search_several_joint,
};

use made::{EXACT, OVERLAP, Values, areas, free, in_the_cell, known, truth};
use made_moments::{ABOUT_B, over_a_list, right_angled, turning, with_domains};

fn component(hkl: [i32; 3], satellite: i32) -> Component {
    Component {
        hkl,
        satellite,
        ..Component::default()
    }
}

fn hkls(most: i32) -> Vec<[i32; 3]> {
    let all = (-most..=most)
        .flat_map(|h| (-most..=most).flat_map(move |k| (0..=most).map(move |l| [h, k, l])));
    all.filter(|hkl| *hkl != [0; 3]).collect()
}

fn list(observations: Vec<Vec<Component>>, kind: ListKind) -> IntensityList {
    IntensityList {
        kind,
        half_wavelength: false,
        domain_scales: false,
        weights: Vec::new(),
        flipping: None,
        observations: Arc::new(observations),
    }
}

/// The setup with a list in the place of its pattern.
fn listed(mut setup: Setup, own: IntensityList) -> Setup {
    let count = own.observations.len();
    setup.data = Arc::new(Pattern {
        two_theta: (1..=count).map(|n| n as f64).collect(),
        intensity: vec![1.0; count],
        sigma: Some(vec![1.0; count]),
    });
    setup.background_terms = 0;
    setup.terms = vec![TermSpec::Intensities(own).build(&setup.phases).unwrap()];
    setup
}

/// With the intensities that the engine gives at `values`.
fn filled(mut setup: Setup, values: &Params) -> Setup {
    let intensity = calculate(&setup, values).unwrap().calculated;
    setup.data = Arc::new(Pattern {
        two_theta: setup.data.two_theta.clone(),
        sigma: Some(intensity.iter().map(|v| 0.01 * v + 0.01).collect()),
        intensity,
    });
    setup
}

fn crystal(setup: Setup, satellites: &[i32]) -> Setup {
    let all = hkls(2).into_iter();
    let all = all.flat_map(|hkl| satellites.iter().map(move |&n| vec![component(hkl, n)]));
    listed(setup, list(all.collect(), ListKind::Crystal))
}

/// Every atom anywhere in the cell.
fn places(setup: &Setup, values: &Params) -> Params {
    let is_place = |name: &String| ["/x", "/y", "/z"].iter().any(|end| name.ends_with(end));
    let mut own: Params = (values.iter())
        .filter(|(name, _)| {
            setup.phases[0]
                .sites()
                .iter()
                .any(|site| name.contains(&site.label))
        })
        .filter(|(name, _)| is_place(name))
        .map(|(name, own)| (name.clone(), own.clone()))
        .collect();
    free(&mut own, 0.0, 1.0);
    own
}

/// The moments free within 5 μB and forgotten.
fn beside(setup: &Setup, values: &Params) -> Params {
    let mut all = beside_positions(setup, "A", values).unwrap();
    all.retain(|name, _| !name.contains("extinction"));
    free(&mut all, -5.0, 5.0);
    all.values_mut().for_each(|own| own.value = 0.0);
    all
}

fn new(
    setup: &Setup,
    values: &Params,
    beside: &Params,
    intensities: Intensities<'_>,
    scale: Option<Scale>,
) -> Result<JointProblem, SearchError> {
    let places = places(setup, values);
    JointProblem::new(
        setup,
        "A",
        &[],
        values,
        [&places, beside],
        intensities,
        &[],
        scale,
        None,
    )
}

fn run(problem: &JointProblem, runs: usize) -> Report {
    let options = Options {
        runs,
        cycles: 100,
        ..Options::default()
    };
    search_joint(problem, &options, &Control::default(), &|_| {}).unwrap()
}

fn sizes(values: &Values) -> Vec<f64> {
    let mut all: Vec<f64> = values.values().map(|v| v.abs()).collect();
    all.sort_by(f64::total_cmp);
    all
}

/// The moments of the best run have the sizes of `truth`, up to `within`.
fn has_sizes(problem: &JointProblem, values: &Values, truth: &Values, within: f64) {
    let named = problem.named(values).unwrap();
    let own = named
        .into_iter()
        .filter(|(name, _)| truth.contains_key(name));
    let (own, truth) = (sizes(&own.collect()), sizes(truth));
    assert_eq!(own.len(), truth.len());
    for (a, b) in own.iter().zip(&truth) {
        assert!((a - b).abs() < within, "{own:?} {truth:?}");
    }
}

fn reason<T>(own: Result<T, SearchError>) -> String {
    own.err().expect("this is refused").to_string()
}

#[test]
fn positions_moments_and_extinction_are_found_together() {
    let mut setup = crystal(in_the_cell(), &[0]);
    let law = Extinction::new(0, &setup.phases[0], ExtinctionModel::Empirical, 0.0);
    setup.terms.push(Arc::new(law));
    let mut values = known(&setup);
    values.get_mut("A/extinction").unwrap().value = 0.4;
    let setup = filled(setup, &values);
    let truth = truth(&braggfit_search::moments(&setup, "A", &values).unwrap());
    let mut all = beside(&setup, &values);
    let mut x = beside_positions(&setup, "A", &values).unwrap();
    x.retain(|name, _| name == "A/extinction");
    assert_eq!(x.len(), 1);
    free(&mut x, 0.0, 2.0);
    all.extend(x);
    let problem = new(&setup, &values, &all, Intensities::List(EXACT), None).unwrap();
    assert_eq!(problem.warnings(), Vec::<String>::new());
    assert_eq!(problem.scale(), Scale::Fitted);
    let report = run(&problem, 6);
    let best = report.best().unwrap();
    println!("{:?} {best:?}", report.solutions);
    assert!(best.misfit < 1.0e-6, "{}", best.misfit);
    assert!((best.values["A/extinction"] - 0.4).abs() < 0.01);
    has_sizes(&problem, &best.values, &truth, 0.02);

    // The engine itself explains the data with what was found.
    let mut found = setup.clone();
    found.phases[0] = problem.phase(&best.values).unwrap();
    let mut all = parameters(&found).unwrap();
    all.get_mut("A/scale").unwrap().value = 1.0;
    all.get_mut("A/extinction").unwrap().value = best.values["A/extinction"];
    let theirs = calculate(&found, &all).unwrap().calculated;
    let data = &setup.data.intensity;
    let scale = data.iter().sum::<f64>() / theirs.iter().sum::<f64>();
    let most = data.iter().fold(0.0, |all: f64, v| all.max(*v));
    for (a, b) in theirs.iter().zip(data) {
        assert!((a * scale - b).abs() < 0.01 * most, "{} {b}", a * scale);
    }
}

#[test]
fn shares_of_domains_are_found_with_the_positions_and_moments() {
    let mut setup = with_domains(crystal(right_angled(), &[0]), &[ABOUT_B]);
    let law = Extinction::new(0, &setup.phases[0], ExtinctionModel::Empirical, 0.0);
    setup.terms.push(Arc::new(law));
    let mut values = known(&setup);
    values.get_mut("A/domain2").unwrap().value = 0.3;
    values.get_mut("A/extinction").unwrap().value = 0.4;
    let setup = filled(setup, &values);
    let truth = truth(&braggfit_search::moments(&setup, "A", &values).unwrap());
    let mut own = beside(&setup, &values);
    let mut shares = domain_shares(&setup, "A", &values).unwrap();
    free(&mut shares, 0.0, 1.0);
    shares.values_mut().for_each(|own| own.value = 0.0);
    own.extend(shares);
    let mut law = values["A/extinction"].clone();
    law.value = 0.0;
    law.state = State::Free {
        min: Some(0.0),
        max: Some(2.0),
    };
    own.insert("A/extinction".into(), law);
    let problem = new(&setup, &values, &own, Intensities::List(EXACT), None).unwrap();
    let report = run(&problem, 6);
    let best = report.best().unwrap();
    println!("{:?} {best:?}", report.solutions);
    assert!(best.misfit < 1.0e-6, "{}", best.misfit);
    let share = best.values["A/domain2"];
    assert!((share - 0.3).abs().min((share - 0.7).abs()) < 1.0e-3);
    assert!((best.values["A/extinction"] - 0.4).abs() < 1.0e-2);
    assert!(best.undetermined.is_empty());
    has_sizes(&problem, &best.values, &truth, 1.0e-2);
}

#[test]
fn a_powder_gives_positions_and_moments() {
    let setup = in_the_cell();
    let values = known(&setup);
    let truth = truth(&braggfit_search::moments(&setup, "A", &values).unwrap());
    let own = areas(&setup);
    // One of the two moments is known, and stays.
    let mut beside = beside(&setup, &values);
    for (name, own) in &mut beside {
        if let Some(value) = truth.get(name).filter(|_| name.contains("two")) {
            own.value = *value;
            own.state = State::Fixed;
        }
    }
    let problem = new(
        &setup,
        &values,
        &beside,
        Intensities::Areas(&own, OVERLAP),
        None,
    )
    .unwrap();
    assert_eq!(problem.warnings(), Vec::<String>::new());
    let report = run(&problem, 8);
    let best = report.best().unwrap();
    println!("{:?} {best:?}", report.solutions);
    assert!(best.misfit < 1.0e-3);
    let one = truth.into_iter().filter(|(name, _)| name.contains("one"));
    has_sizes(&problem, &best.values, &one.collect(), 0.3);
}

#[test]
fn the_points_of_a_profile_are_compared() {
    let (setup, values, points) = over_a_list();
    let mut near = places(&setup, &values);
    for own in near.values_mut() {
        own.state = State::Free {
            min: Some(own.value - 0.05),
            max: Some(own.value + 0.05),
        };
    }
    let own = beside(&setup, &values);
    let new = |points: &[ProfilePoint]| {
        let given = Intensities::Points(points);
        let params = [&near, &own];
        JointProblem::new(&setup, "A", &[], &values, params, given, &[], None, None)
    };
    let problem = new(&points).unwrap();
    let truth = truth(&braggfit_search::moments(&setup, "A", &values).unwrap());
    let report = run(&problem, 4);
    let best = report.best().unwrap();
    assert!(best.misfit < 1.0e-4, "{}", best.misfit);
    has_sizes(&problem, &best.values, &truth, 0.1);
    let mut far = points.clone();
    far[0].first = points.len();
    assert!(reason(new(&far)).contains("does not have"));
}

/// `new` compares every intensity with the engine and warns or refuses where one is off.
fn is_that_of_the_engine(setup: Setup) -> JointProblem {
    let mut values = known(&setup);
    if let Some(half) = values.get_mut(HALF) {
        half.value = 0.2;
    }
    let setup = filled(setup, &values);
    let own = beside(&setup, &values);
    let problem = new(
        &setup,
        &values,
        &own,
        Intensities::List(EXACT),
        Some(Scale::Fitted),
    )
    .unwrap();
    let of_size = |text: &String| text.contains("no size");
    assert!(
        problem.warnings().iter().all(of_size),
        "{:?}",
        problem.warnings()
    );
    problem
}

#[test]
fn the_intensities_are_those_of_the_engine() {
    // A wave of a general direction, with its satellites on both sides.
    is_that_of_the_engine(crystal(turning(), &[0, 1, -1]));

    // A powder, several reflections to an intensity.
    let all: Vec<Vec<Component>> = (hkls(2).chunks(3))
        .map(|own| own.iter().map(|&hkl| component(hkl, 0)).collect())
        .collect();
    is_that_of_the_engine(listed(in_the_cell(), list(all.clone(), ListKind::Powder)));
    // The same of a crystal, where the nuclear parts are far larger.
    is_that_of_the_engine(listed(in_the_cell(), list(all, ListKind::Crystal)));

    // Magnetic domains, weakened by each its own extinction.
    let mut setup = with_domains(crystal(right_angled(), &[0]), &[ABOUT_B]);
    let law = Extinction::new(0, &setup.phases[0], ExtinctionModel::Anisotropic, 0.3);
    setup.terms.push(Arc::new(law));
    is_that_of_the_engine(setup);

    // Coefficients of basis vectors in the place of components.
    let mut setup = crystal(in_the_cell(), &[0]);
    let own = setup.phases[0].magnetic.as_mut().unwrap();
    let Moments::Atoms(atoms) = &own.moments else {
        unreachable!()
    };
    let along = |axis: usize, sign: f64, real: f64| {
        let amplitude = |size: f64| {
            let mut amplitude = [[0.0; 2]; 3];
            amplitude[axis] = [size, 0.0];
            amplitude
        };
        BasisVector {
            wave: 0,
            amplitudes: vec![amplitude(1.0), amplitude(sign)],
            domains: Vec::new(),
            real,
            imaginary: 0.0,
        }
    };
    own.moments = Moments::Modes(vec![MagneticSite {
        name: "one".into(),
        site: "Mn1".into(),
        images: vec!["x,y,z".into(), "-x,-y,-z".into()],
        form_factor: atoms[0].form_factor.clone(),
        multipoles: Vec::new(),
        modes: vec![along(0, 1.0, 1.7), along(2, -1.0, 0.8)],
    }]);
    is_that_of_the_engine(setup);
}

const HALF: &str = "pattern/half_wavelength";

/// A crystal measured with light that has some of half the wavelength.
fn with_half(setup: Setup, satellites: &[i32]) -> Setup {
    let all = hkls(2).into_iter();
    let all = all.flat_map(|hkl| satellites.iter().map(move |&n| vec![component(hkl, n)]));
    let mut own = list(all.collect(), ListKind::Crystal);
    own.half_wavelength = true;
    listed(setup, own)
}

#[test]
fn the_part_of_half_the_wavelength_is_that_of_the_engine() {
    is_that_of_the_engine(with_half(in_the_cell(), &[0]));
    is_that_of_the_engine(with_half(turning(), &[0, 1, -1]));

    // Twice the wave is a reflection of the nuclei.
    let mut doubled = in_the_cell();
    doubled.phases[0].magnetic.as_mut().unwrap().waves[0] = [0.5, 0.0, 0.0];
    is_that_of_the_engine(with_half(doubled, &[0, 1]));

    let mut setup = with_domains(with_half(right_angled(), &[0]), &[ABOUT_B]);
    let law = Extinction::new(0, &setup.phases[0], ExtinctionModel::Anisotropic, 0.3);
    setup.terms.push(Arc::new(law));
    is_that_of_the_engine(setup);
}

#[test]
fn positions_and_moments_are_found_beside_half_the_wavelength() {
    let setup = with_half(in_the_cell(), &[0]);
    let mut values = known(&setup);
    values.get_mut(HALF).unwrap().value = 0.2;
    let setup = filled(setup, &values);
    let truth = truth(&braggfit_search::moments(&setup, "A", &values).unwrap());
    let own = beside(&setup, &values);
    let problem = new(&setup, &values, &own, Intensities::List(EXACT), None).unwrap();
    let report = run(&problem, 6);
    let best = report.best().unwrap();
    assert!(best.misfit < 1.0e-6, "{}", best.misfit);
    has_sizes(&problem, &best.values, &truth, 0.02);
}

#[test]
fn each_of_several_patterns_has_its_own_extinction() {
    let of = |name: &'static str, extinction: f64, neutrons: bool| {
        let mut setup = in_the_cell();
        if !neutrons {
            setup.radiation = Radiation::XRay { polarization: 0.5 };
            setup.phases[0].magnetic = None;
            setup.phases[0].lengths.clear();
            for (label, electrons) in [("Mn1", 23.0), ("O1", 9.0)] {
                let terms = vec![[electrons, 6.0]];
                let factor = FormFactor::Gaussians {
                    terms,
                    constant: 1.0,
                };
                setup.phases[0].form_factors.insert(label.into(), factor);
            }
        }
        let mut setup = crystal(setup, &[0]);
        let law = Extinction::new(0, &setup.phases[0], ExtinctionModel::Empirical, 0.0);
        setup.terms.push(Arc::new(law));
        let mut values = known(&setup);
        values.get_mut("A/extinction").unwrap().value = extinction;
        (name, filled(setup, &values), values)
    };
    let all = [of("n", 0.4, true), of("x", 0.05, false)];
    let (_, neutrons, values) = &all[0];
    let truth = truth(&braggfit_search::moments(neutrons, "A", values).unwrap());
    let mut own = beside(neutrons, values);
    for (name, setup, values) in &all {
        let mut weaken = extinctions(setup, "A", values).unwrap();
        assert_eq!(weaken.keys().collect::<Vec<_>>(), ["A/extinction"]);
        free(&mut weaken, 0.0, 2.0);
        let mut law = weaken.remove("A/extinction").unwrap();
        law.value = 0.0;
        own.insert(format!("{name}/A/extinction"), law);
    }
    let places = places(neutrons, values);
    let mut problems: Vec<JointProblem> = (all.iter())
        .map(|(name, setup, values)| {
            let (given, params) = (Intensities::List(EXACT), [&places, &own]);
            JointProblem::new(
                setup,
                "A",
                &[],
                values,
                params,
                given,
                &[],
                None,
                Some(name),
            )
            .unwrap()
        })
        .collect();
    let options = Options {
        runs: 6,
        cycles: 100,
        ..Options::default()
    };
    JointProblem::agree(&mut problems).unwrap();
    let both: Vec<_> = problems.iter().map(|own| (1.0, own)).collect();
    let report = search_several_joint(&both, &options, &Control::default(), &|_| {}).unwrap();
    let best = report.best().unwrap();
    println!("{:?} {best:?}", report.solutions);
    assert!(best.misfit < 1.0e-6, "{}", best.misfit);
    assert!(best.undetermined.is_empty(), "{:?}", best.undetermined);
    assert!((best.values["n/A/extinction"] - 0.4).abs() < 0.01);
    assert!((best.values["x/A/extinction"] - 0.05).abs() < 0.01);
    has_sizes(&problems[0], &best.values, &truth, 0.02);
}

#[test]
fn moments_that_are_not_free_stay_while_the_atoms_move() {
    let setup = crystal(in_the_cell(), &[0]);
    let values = known(&setup);
    let setup = filled(setup, &values);
    let own = beside_positions(&setup, "A", &values).unwrap();
    let problem = new(&setup, &values, &own, Intensities::List(EXACT), None).unwrap();
    let report = run(&problem, 6);
    let best = report.best().unwrap();
    assert!(best.misfit < 1.0e-6, "{}", best.misfit);
    assert!(
        best.values
            .keys()
            .all(|name| name.contains("Mn1") || name.contains("O1"))
    );
}

#[test]
fn what_the_joint_search_cannot_do_is_said() {
    let base = in_the_cell();
    let all: Vec<Vec<Component>> = hkls(1).iter().map(|&hkl| vec![component(hkl, 0)]).collect();
    let tried = |own: IntensityList| {
        let setup = listed(base.clone(), own);
        let values = known(&setup);
        let own = beside(&setup, &values);
        new(&setup, &values, &own, Intensities::List(EXACT), None)
    };
    let mut ratios = list(all.clone(), ListKind::Crystal);
    ratios.flipping = Some(Flipping {
        field: [0.0, 0.0, 1.0],
        polarization: 0.9,
        flipper: 1.0,
        listed_nuclei: false,
        twin_fields: Vec::new(),
        angle: None,
    });
    assert!(reason(tried(ratios)).contains("flipping ratios"));

    let single = all.clone();
    let mut setup = listed(base.clone(), list(all, ListKind::Crystal));
    let law = Extinction::new(0, &setup.phases[0], ExtinctionModel::Sabine, 0.2);
    setup.terms.push(Arc::new(law));
    let values = known(&setup);
    let setup = filled(setup, &values);
    assert!(
        !beside_positions(&setup, "A", &values)
            .unwrap()
            .contains_key("A/extinction")
    );
    let own = beside(&setup, &values);
    let problem = new(&setup, &values, &own, Intensities::List(EXACT), None).unwrap();
    assert!(problem.warnings()[0].contains("extinction of A is left out"));

    let mut tied = listed(base.clone(), list(single, ListKind::Crystal));
    let law = Extinction::new(0, &tied.phases[0], ExtinctionModel::Empirical, 0.2);
    tied.terms.push(Arc::new(law));
    let values_of = known(&tied);
    let mut beside_of = beside_positions(&tied, "A", &values_of).unwrap();
    let formula = Formula::parse("0.1 * {A/one/mx}").unwrap();
    beside_of.get_mut("A/extinction").unwrap().state = State::Tied(formula);
    let refused = new(
        &tied,
        &values_of,
        &beside_of,
        Intensities::List(EXACT),
        None,
    );
    assert!(reason(refused).contains("A/extinction is tied"));

    let mut open = own.clone();
    open.get_mut("A/one/mx").unwrap().state = State::Free {
        min: None,
        max: Some(1.0),
    };
    let refused = new(&setup, &values, &open, Intensities::List(EXACT), None);
    assert!(reason(refused).contains("needs two limits"));

    let mut nothing = setup.clone();
    nothing.phases[0].magnetic = None;
    assert!(reason(beside_positions(&nothing, "A", &values)).contains("no magnetic moments"));
}

/// Whether the atoms of `found` are those of `truth`, but for the origin and the inversion.
fn is_placed(found: &Setup, truth: &Setup) -> bool {
    let of = |setup: &Setup| setup.phases[0].sites().into_iter().map(|own| own.xyz);
    let origins = (0..8).map(|n| [n & 1, n >> 1 & 1, n >> 2].map(|v| 0.5 * f64::from(v)));
    origins.into_iter().any(|origin| {
        of(found).zip(of(truth)).all(|(own, truth)| {
            [1.0, -1.0].iter().any(|sign| {
                (0..3).all(|i| {
                    let off = own[i] - sign * truth[i] - origin[i];
                    (off - off.round()).abs() < 0.01
                })
            })
        })
    })
}

#[test]
fn x_rays_place_the_atom_that_neutrons_do_not_see() {
    let mut neutrons = crystal(in_the_cell(), &[0]);
    let dark = ScatteringLength {
        real: 0.0,
        imaginary: 0.0,
    };
    neutrons.phases[0].lengths.insert("O1".into(), dark);
    let values = known(&neutrons);
    let neutrons = filled(neutrons, &values);
    let mut x_rays = neutrons.clone();
    x_rays.radiation = Radiation::XRay { polarization: 0.5 };
    x_rays.phases[0].magnetic = None;
    for (label, terms, constant) in [
        ("Mn1", vec![[15.0, 3.0], [9.0, 14.0]], 1.0),
        ("O1", vec![[5.0, 6.0], [3.0, 25.0]], 0.2),
    ] {
        let factor = FormFactor::Gaussians { terms, constant };
        x_rays.phases[0].form_factors.insert(label.into(), factor);
    }
    let x_values = known(&x_rays);
    let x_rays = filled(x_rays, &x_values);
    let moments = truth(&braggfit_search::moments(&neutrons, "A", &values).unwrap());
    let beside = beside(&neutrons, &values);
    let own = Intensities::List(EXACT);
    let magnetic = new(&neutrons, &values, &beside, own, None).unwrap();
    let charge = new(&x_rays, &x_values, &beside, own, None).unwrap();
    let warnings = charge.warnings().join("\n");
    assert_eq!(warnings.matches("is left out").count(), 6);

    let at = |values: &Values| {
        let mut found = neutrons.clone();
        found.phases[0] = magnetic.phase(values).unwrap();
        found
    };
    let alone = run(&magnetic, 6);
    let best = alone.best().unwrap();
    assert!(best.misfit < 1.0e-6 && !is_placed(&at(&best.values), &neutrons));

    let mut parts = [magnetic, charge];
    JointProblem::agree(&mut parts).unwrap();
    assert!(parts.iter().all(|own| own.warnings().is_empty()));
    let options = Options {
        runs: 8,
        cycles: 100,
        ..Options::default()
    };
    let [magnetic, charge] = &parts;
    let both = [(1.0, magnetic), (1.0, charge)];
    let report = search_several_joint(&both, &options, &Control::default(), &|_| {}).unwrap();
    let best = report.best().unwrap();
    println!("{:?} {best:?}", report.solutions);
    assert!(best.misfit < 1.0e-6, "{best:?}");
    let mut found = neutrons.clone();
    found.phases[0] = magnetic.phase(&best.values).unwrap();
    assert!(is_placed(&found, &neutrons), "{best:?}");
    has_sizes(magnetic, &best.values, &moments, 0.02);
}
