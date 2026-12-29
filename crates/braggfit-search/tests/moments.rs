mod made;
mod made_moments;

use std::num::NonZeroUsize;
use std::sync::Arc;

use braggfit_engine::{
    Component, Control, Flipping, Formula, Harmonic, IntensityList, ListKind, Modulated,
    ModulatedAtom, ModulatedMoment, Moments, Params, Period, Setup, State, TermSpec, calculate,
    parameters,
};
use braggfit_io::Pattern;
use braggfit_search::{
    Intensities, MomentProblem, Options, Overlap, ProfilePoint, Report, Scale, SearchError, Start,
    domain_shares, moments, search_moments, search_several_moments,
};

use made::{EXACT, OVERLAP, Values, areas, free, in_the_cell, known, truth};
use made_moments::{ABOUT_B, over_a_list, right_angled, turning, with_domains};

/// Forgets the moments, so that nothing can come from them.
fn bare(all: &mut Params) {
    all.values_mut().for_each(|own| own.value = 0.0);
}

fn run(problem: &MomentProblem) -> Report {
    let options = Options {
        runs: 6,
        ..Options::default()
    };
    search_moments(problem, &options, &Control::default(), &|_| {}).unwrap()
}

/// As [`off`], where the inversion between the two atoms may have exchanged them.
fn off_or_inverted(values: &Values, truth: &Values) -> f64 {
    let other = |name: &str| match name.contains("one") {
        true => name.replace("one", "two"),
        false => name.replace("two", "one"),
    };
    let inverted: Values = values.iter().map(|(name, v)| (other(name), *v)).collect();
    off(values, truth).min(off(&inverted, truth))
}

/// Of the component that is farthest off, up to the sign of all.
fn off(values: &Values, truth: &Values) -> f64 {
    let far = |sign: f64| {
        let each = truth
            .iter()
            .map(|(name, own)| (sign * values[name] - own).abs());
        each.fold(0.0, f64::max)
    };
    far(1.0).min(far(-1.0))
}

fn reason<T>(own: Result<T, SearchError>) -> String {
    own.err().expect("this is refused").to_string()
}

#[test]
fn moments_of_a_textured_powder_are_found_beside_the_nuclear_lines() {
    let setup = in_the_cell();
    let mut all = moments(&setup, "A", &known(&setup)).unwrap();
    let truth = truth(&all);
    assert_eq!(truth.len(), 6);
    free(&mut all, -5.0, 5.0);
    bare(&mut all);
    let list = areas(&setup);
    let own = Intensities::Areas(&list, OVERLAP);
    let problem = MomentProblem::new(&setup, "A", &known(&setup), &all, own, None).unwrap();
    assert_eq!(problem.scale(), Scale::Fitted);
    let report = run(&problem);
    let best = report.best().unwrap();
    println!("{:?} {:?}", report.solutions, best);
    assert!(
        off_or_inverted(&best.values, &truth) < 0.15,
        "{:?}",
        best.values
    );
    assert!(best.misfit < 1.0e-3);

    // The preferred orientation left out, nothing explains the data.
    let mut wrong = known(&setup);
    let texture = wrong.keys().find(|name| name.contains("march")).cloned();
    wrong.get_mut(&texture.unwrap()).unwrap().value = 1.0;
    let problem = MomentProblem::new(&setup, "A", &wrong, &all, own, None).unwrap();
    assert!(run(&problem).best().unwrap().misfit > 10.0 * best.misfit);
}

#[test]
fn satellites_alone_take_the_scale_of_the_project() {
    let setup = turning();
    let mut all = moments(&setup, "A", &known(&setup)).unwrap();
    let truth = truth(&all);
    assert_eq!(truth.len(), 12);
    free(&mut all, -4.0, 4.0);
    bare(&mut all);
    let list = areas(&setup);
    let own = Intensities::Areas(&list, OVERLAP);
    let new = |values: &Params, scale| MomentProblem::new(&setup, "A", values, &all, own, scale);
    let problem = new(&known(&setup), None).unwrap();
    assert_eq!(problem.scale(), Scale::Kept);
    assert!(problem.warnings()[0].contains("A/scale = 0.37"));
    // Each component is real or imaginary.
    let pairs: Vec<[String; 2]> = (["one", "two"].iter())
        .flat_map(|atom| {
            ["x", "y", "z"].map(|x| [format!("A/{atom}/m{x}"), format!("A/{atom}/i{x}")])
        })
        .collect();
    let problem = problem.switched(&pairs).unwrap();
    let report = run(&problem);
    let best = report.best().unwrap();
    println!("{:?} {:?}", report.solutions, best);
    assert!(best.misfit < 1.0e-3);
    for [real, imaginary] in &pairs {
        assert!(best.values[real] == 0.0 || best.values[imaginary] == 0.0);
    }
    let size = |values: &Values| values.values().map(|v| v * v).sum::<f64>().sqrt();
    assert!((size(&best.values) - size(&truth)).abs() < 0.3);

    let mut without = known(&setup);
    without.get_mut("A/scale").unwrap().value = 0.0;
    assert!(reason(new(&without, None)).contains("set it to that of a fit"));
    let fitted = new(&known(&setup), Some(Scale::Fitted)).unwrap();
    assert!(fitted.warnings()[0].contains("no size"));
}

#[test]
fn a_moment_by_its_size_and_angles_is_searched_by_components() {
    let mut setup = in_the_cell();
    let plain = truth(&moments(&setup, "A", &known(&setup)).unwrap());
    let Some(Moments::Atoms(atoms)) =
        (setup.phases[0].magnetic.as_mut()).map(|own| &mut own.moments)
    else {
        unreachable!()
    };
    atoms[0].form = braggfit_engine::MomentForm::Spherical;
    let values = known(&setup);
    let mut all = moments(&setup, "A", &values).unwrap();
    assert!(off(&truth(&all), &plain) < 1.0e-9);
    free(&mut all, -5.0, 5.0);
    let list = areas(&setup);
    let own = Intensities::Areas(&list, OVERLAP);
    let problem = MomentProblem::new(&setup, "A", &values, &all, own, None).unwrap();
    let named = problem.named(&plain).unwrap();
    assert_eq!(named.len(), 6);
    for name in ["A/one/size", "A/one/theta", "A/one/phi", "A/two/mx"] {
        assert!((named[name] - values[name].value).abs() < 1.0e-9, "{name}");
    }
}

/// The list of a crystal with 1 % of σ, and its parameters.
fn crystal(flipping: Option<Flipping>) -> (Setup, Params) {
    crystal_of(in_the_cell(), flipping, &[])
}

/// With `given` in the place of the values of `setup`.
fn crystal_of(setup: Setup, flipping: Option<Flipping>, given: &[(&str, f64)]) -> (Setup, Params) {
    crystal_with(setup, flipping, given, |_| true)
}

/// Of the reflections that `is_measured`.
fn crystal_with(
    mut setup: Setup,
    flipping: Option<Flipping>,
    given: &[(&str, f64)],
    is_measured: impl Fn([i32; 3]) -> bool,
) -> (Setup, Params) {
    let hkls = (-3..=3).flat_map(|h| (-3..=3).flat_map(move |k| (0..=3).map(move |l| [h, k, l])));
    let observations: Vec<Vec<Component>> = (hkls
        .filter(|hkl| *hkl != [0; 3] && is_measured(*hkl)))
    .map(|hkl| {
        vec![Component {
            hkl,
            ..Component::default()
        }]
    })
    .collect();
    let count = observations.len();
    setup.data = Arc::new(Pattern {
        two_theta: (1..=count).map(|n| n as f64).collect(),
        intensity: vec![1.0; count],
        sigma: Some(vec![1.0; count]),
    });
    let has_ratios = flipping.is_some();
    let list = TermSpec::Intensities(IntensityList {
        kind: ListKind::Crystal,
        half_wavelength: false,
        domain_scales: false,
        weights: Vec::new(),
        flipping,
        observations: Arc::new(observations),
    });
    setup.background_terms = 0;
    // In the place of the texture.
    setup.terms[0] = list.build(&setup.phases).unwrap();
    let mut values = match has_ratios {
        true => parameters(&setup).unwrap(),
        false => known(&setup),
    };
    for (name, value) in given {
        values.get_mut(*name).unwrap().value = *value;
    }
    let intensity = calculate(&setup, &values).unwrap().calculated;
    setup.data = Arc::new(Pattern {
        two_theta: setup.data.two_theta.clone(),
        sigma: Some(intensity.iter().map(|v| 0.01 * v + 0.01).collect()),
        intensity,
    });
    (setup, values)
}

#[test]
fn a_list_of_intensities_gives_the_moments() {
    let (setup, values) = crystal(None);
    let mut all = moments(&setup, "A", &values).unwrap();
    let truth = truth(&all);
    free(&mut all, -5.0, 5.0);
    bare(&mut all);
    let new = |overlap| {
        let own = Intensities::List(overlap);
        MomentProblem::new(&setup, "A", &values, &all, own, None).unwrap()
    };
    let problem = new(EXACT);
    assert_eq!(problem.observed(), setup.data.intensity.len());
    let report = run(&problem);
    let best = report.best().unwrap();
    assert!(
        off_or_inverted(&best.values, &truth) < 1.0e-3,
        "{:?}",
        best.values
    );
    let first = Overlap {
        first: NonZeroUsize::new(20),
        ..EXACT
    };
    assert_eq!(new(first).observed(), 20);
}

/// The moments within 5 μB and the shares from 0 to 1, all forgotten.
fn with_shares(setup: &Setup, values: &Params) -> Params {
    let mut all = moments(setup, "A", values).unwrap();
    free(&mut all, -5.0, 5.0);
    let mut shares = domain_shares(setup, "A", values).unwrap();
    free(&mut shares, 0.0, 1.0);
    all.extend(shares);
    bare(&mut all);
    all
}

/// The moments of `values` seen from the domain that has turned by `turn`.
fn from_domain(values: &Values, turn: [[i32; 3]; 3]) -> Values {
    let sign = |name: &str| match name.rsplit_once("/m") {
        Some((_, "x")) => f64::from(turn[0][0]),
        Some((_, "y")) => f64::from(turn[1][1]),
        _ => f64::from(turn[2][2]),
    };
    let own = values
        .iter()
        .map(|(name, v)| (name.clone(), sign(name) * v));
    own.collect()
}

#[test]
fn shares_of_domains_come_back_with_the_moments() {
    const ABOUT_A: [[i32; 3]; 3] = [[1, 0, 0], [0, -1, 0], [0, 0, -1]];
    const NONE: [[i32; 3]; 3] = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
    let given = [("A/domain2", 0.3), ("A/domain3", 0.15)];
    for turns in [&[ABOUT_B][..], &[ABOUT_B, ABOUT_A]] {
        let start = with_domains(right_angled(), turns);
        let (setup, values) = crystal_of(start, None, &given[..turns.len()]);
        let truth = truth(&moments(&setup, "A", &values).unwrap());
        let all = with_shares(&setup, &values);
        assert_eq!(all.len(), 6 + turns.len());
        let own = Intensities::List(EXACT);
        let problem = MomentProblem::new(&setup, "A", &values, &all, own, None).unwrap();
        assert!(problem.warnings().is_empty(), "{:?}", problem.warnings());
        let report = run(&problem);
        let mut found = 0;
        for run in &report.runs {
            let shares: Vec<f64> = (2..turns.len() + 2)
                .map(|n| run.values[&format!("A/domain{n}")])
                .collect();
            println!("{} {shares:?} {:?}", run.misfit, run.undetermined);
            assert!(shares.iter().all(|v| (0.0..=1.0).contains(v)));
            assert!(shares.iter().sum::<f64>() < 1.0 + 1.0e-9);
            if run.misfit > 1.0e-6 {
                continue;
            }
            found += 1;
            assert!(run.undetermined.is_empty());
            // Which of the domains is the first is free.
            let mut sizes = shares.clone();
            sizes.push(1.0 - shares.iter().sum::<f64>());
            sizes.sort_by(f64::total_cmp);
            let wanted: &[f64] = match turns.len() {
                1 => &[0.3, 0.7],
                _ => &[0.15, 0.3, 0.55],
            };
            for (own, wanted) in sizes.iter().zip(wanted) {
                assert!((own - wanted).abs() < 1.0e-3, "{sizes:?}");
            }
            let mut views = vec![NONE];
            views.extend(turns);
            let far = views.iter().map(|&turn| {
                let mut own = run.values.clone();
                own.retain(|name, _| !name.contains("domain"));
                off_or_inverted(&from_domain(&own, turn), &truth)
            });
            assert!(far.fold(f64::INFINITY, f64::min) < 1.0e-2);
        }
        assert!(found >= 3, "{found}");
    }
}

#[test]
fn shares_of_domains_come_back_from_flipping_ratios() {
    let flipping = Flipping {
        listed_nuclei: false,
        twin_fields: Vec::new(),
        angle: None,
        field: [0.3, 1.0, 0.2],
        polarization: 0.93,
        flipper: 0.97,
    };
    let start = with_domains(right_angled(), &[ABOUT_B]);
    let (setup, values) = crystal_of(start, Some(flipping), &[("A/domain2", 0.3)]);
    let own = Intensities::List(EXACT);
    let all = with_shares(&setup, &values);
    let problem = MomentProblem::new(&setup, "A", &values, &all, own, None).unwrap();
    let best = run(&problem).best().unwrap().clone();
    assert!(best.misfit < 1.0e-6, "{}", best.misfit);
    let share = best.values["A/domain2"];
    assert!(
        (share - 0.3).abs().min((share - 0.7).abs()) < 1.0e-3,
        "{share}"
    );
}

#[test]
fn shares_that_the_data_leave_open_are_named() {
    // Domains of opposite moments have the same intensities whatever the moments.
    let opposite = [[-1, 0, 0], [0, -1, 0], [0, 0, -1]];
    let start = with_domains(right_angled(), &[opposite, ABOUT_B]);
    let (setup, values) = crystal_of(start, None, &[("A/domain2", 0.2), ("A/domain3", 0.3)]);
    let all = with_shares(&setup, &values);
    let own = Intensities::List(EXACT);
    let problem = MomentProblem::new(&setup, "A", &values, &all, own, None).unwrap();
    assert!(
        problem.warnings()[0].contains("domains 1 and 2 the same intensities"),
        "{:?}",
        problem.warnings()
    );
    let best = run(&problem).best().unwrap().clone();
    assert!(best.misfit < 1.0e-6);
    assert_eq!(best.values["A/domain2"], 0.0);
    let third = best.values["A/domain3"];
    assert!((third - 0.3).abs().min((third - 0.7).abs()) < 1.0e-3);

    // Moments along the axis are the same in both domains, others are not.
    let mut start = with_domains(right_angled(), &[ABOUT_B]);
    let Some(Moments::Atoms(atoms)) =
        (start.phases[0].magnetic.as_mut()).map(|own| &mut own.moments)
    else {
        unreachable!()
    };
    atoms[0].moments[0].real = [0.0, 2.4, 0.0];
    atoms[1].moments[0].real = [0.0, -1.1, 0.0];
    let (setup, values) = crystal_of(start, None, &[("A/domain2", 0.3)]);
    let all = with_shares(&setup, &values);
    let problem = MomentProblem::new(&setup, "A", &values, &all, own, None).unwrap();
    assert!(problem.warnings().is_empty());
    let best = run(&problem).best().unwrap().clone();
    assert!(best.misfit < 1.0e-5, "{}", best.misfit);
    assert_eq!(best.undetermined, ["A/domain2"]);
}

#[test]
fn shares_keep_to_their_limits() {
    let start = with_domains(right_angled(), &[ABOUT_B]);
    let (setup, values) = crystal_of(start, None, &[("A/domain2", 0.3)]);
    let mut all = with_shares(&setup, &values);
    let limited = |all: &mut Params, state: State| all.get_mut("A/domain2").unwrap().state = state;
    let own = Intensities::List(EXACT);
    limited(
        &mut all,
        State::Free {
            min: Some(0.0),
            max: Some(0.5),
        },
    );
    let problem = MomentProblem::new(&setup, "A", &values, &all, own, None).unwrap();
    let report = run(&problem);
    let best = report.best().unwrap();
    assert!(
        (best.values["A/domain2"] - 0.3).abs() < 1.0e-3,
        "{:?}",
        best.values
    );
    limited(
        &mut all,
        State::Free {
            min: Some(-0.2),
            max: Some(0.5),
        },
    );
    let refused = MomentProblem::new(&setup, "A", &values, &all, own, None);
    assert!(reason(refused).contains("between 0 and 1"));
    limited(
        &mut all,
        State::Tied(Formula::parse("0.1 * {A/one/mx}").unwrap()),
    );
    let refused = MomentProblem::new(&setup, "A", &values, &all, own, None);
    let refused = reason(refused);
    assert!(refused.contains("takes a share by itself"), "{refused}");
}

#[test]
fn flipping_ratios_of_a_powder_are_refused() {
    let (mut setup, values) = crystal(Some(Flipping {
        listed_nuclei: false,
        twin_fields: Vec::new(),
        angle: None,
        field: [0.3, 1.0, 0.2],
        polarization: 0.93,
        flipper: 0.97,
    }));
    let mut list = IntensityList::of(&setup).unwrap();
    list.kind = ListKind::Powder;
    setup.terms = vec![TermSpec::Intensities(list).build(&setup.phases).unwrap()];
    let mut all = moments(&setup, "A", &values).unwrap();
    free(&mut all, -5.0, 5.0);
    let own = Intensities::List(EXACT);
    let refused = MomentProblem::new(&setup, "A", &values, &all, own, None);
    let refused = reason(refused);
    assert!(refused.contains("of a powder"), "{refused}");
}

#[test]
fn flipping_ratios_give_the_moments_with_their_sign() {
    let flipping = Flipping {
        listed_nuclei: false,
        twin_fields: Vec::new(),
        angle: None,
        field: [0.3, 1.0, 0.2],
        polarization: 0.93,
        flipper: 0.97,
    };
    let (setup, values) = crystal(Some(flipping));
    let mut all = moments(&setup, "A", &values).unwrap();
    let truth = truth(&all);
    free(&mut all, -5.0, 5.0);
    let own = Intensities::List(EXACT);
    let new = |all: &Params| MomentProblem::new(&setup, "A", &values, all, own, None).unwrap();
    let still = Options {
        runs: 1,
        cycles: 1,
        temperatures: 1,
        first_temperature: Some(0.0),
        start: Start::Present,
        ..Options::default()
    };
    let there = search_moments(&new(&all), &still, &Control::default(), &|_| {}).unwrap();
    assert!(there.runs[0].misfit < 1.0e-6, "{}", there.runs[0].misfit);

    bare(&mut all);
    let problem = new(&all);
    assert_eq!(problem.observed(), setup.data.intensity.len());
    let report = run(&problem);
    let best = report.best().unwrap();
    let far = |truth: &Values| {
        let each = truth
            .iter()
            .map(|(name, own)| (best.values[name] - own).abs());
        each.fold(0.0, f64::max)
    };
    let inverted: Values = (truth.iter())
        .map(|(name, own)| match name.contains("one") {
            true => (name.replace("one", "two"), *own),
            false => (name.replace("two", "one"), *own),
        })
        .collect();
    assert!(
        far(&truth).min(far(&inverted)) < 0.01,
        "{:?} {truth:?}",
        best
    );
}

#[test]
fn the_moments_of_a_superspace_structure_are_found() {
    let mut setup = in_the_cell();
    let phase = &mut setup.phases[0];
    let Moments::Atoms(atoms) = phase.magnetic.take().unwrap().moments else {
        unreachable!()
    };
    phase.modulated = Some(Modulated {
        operations: vec!["-x1,-x2,-x3,-x4".into()],
        wave: [0.13, 0.21, 0.37],
        further_waves: Vec::new(),
        harmonics: Vec::new(),
        satellites: Vec::new(),
        period: Period::Incommensurate { order: 1 },
        atoms: vec![ModulatedAtom {
            site: atoms[0].site.clone(),
            occupancy: Vec::new(),
            position: Vec::new(),
            displacement: Vec::new(),
            crenel: None,
            moment: Some(ModulatedMoment {
                form_factor: atoms[0].form_factor.clone(),
                mean: [0.5, 1.4, -1.1],
                waves: vec![Harmonic {
                    cosine: [1.2, -0.7, 2.1],
                    sine: [0.4, 1.5, -0.3],
                }],
                multipoles: Vec::new(),
            }),
        }],
    });
    let values = known(&setup);
    let mut all = moments(&setup, "A", &values).unwrap();
    let truth = truth(&all);
    assert_eq!(truth.len(), 9, "{truth:?}");
    free(&mut all, -4.0, 4.0);
    bare(&mut all);
    let list = areas(&setup);
    let own = Intensities::Areas(&list, OVERLAP);
    let problem = MomentProblem::new(&setup, "A", &values, &all, own, None).unwrap();
    let best = run(&problem).best().unwrap().values.clone();
    // The mean and the wave have a sign each.
    for wave in [false, true] {
        let part = |all: &Values| -> Values {
            let own = all.iter().filter(|(name, _)| name.contains('_') == wave);
            own.map(|(name, value)| (name.clone(), *value)).collect()
        };
        let away = off(&part(&best), &part(&truth));
        assert!(away < 0.05, "{away} {best:?} {truth:?}");
    }
}

#[test]
fn points_of_a_profile_over_a_list_of_a_powder_give_the_moments() {
    let (mut setup, values, points) = over_a_list();
    let count = points.len() + 1;
    let mut all = moments(&setup, "A", &values).unwrap();
    let truth = truth(&all);
    free(&mut all, -5.0, 5.0);
    bare(&mut all);
    let new = |setup: &Setup, points: &[ProfilePoint]| {
        let given = Intensities::Points(points);
        MomentProblem::new(setup, "A", &values, &all, given, Some(Scale::Kept))
    };
    let problem = new(&setup, &points).unwrap();
    assert_eq!(problem.observed(), count - 1);
    let report = run(&problem);
    let best = report.best().unwrap();
    assert!(
        off_or_inverted(&best.values, &truth) < 1.0e-3,
        "{:?}",
        best.values
    );
    let mut far = points.clone();
    far[0].first = count - 1;
    assert!(reason(new(&setup, &far)).contains("does not have"));
    setup.terms.clear();
    assert!(reason(new(&setup, &points)).contains("no list"));
}

#[test]
fn ties_hold_and_what_the_search_cannot_do_is_refused() {
    let setup = in_the_cell();
    let values = known(&setup);
    let list = areas(&setup);
    let own = Intensities::Areas(&list, OVERLAP);
    let base = {
        let mut all = moments(&setup, "A", &values).unwrap();
        free(&mut all, -5.0, 5.0);
        all
    };
    let with = |name: &str, state: State| {
        let mut all = base.clone();
        all.get_mut(name).unwrap().state = state;
        MomentProblem::new(&setup, "A", &values, &all, own, None)
    };
    let tie = |text: &str| State::Tied(Formula::parse(text).unwrap());
    let tied = with("A/two/mx", tie("-1 * {A/one/mx}")).unwrap();
    let report = run(&tied);
    let best = report.best().unwrap();
    assert!(!best.values.contains_key("A/two/mx"));
    let phase = tied.phase(&best.values).unwrap();
    let Some(Moments::Atoms(atoms)) = phase.magnetic.map(|own| own.moments) else {
        unreachable!()
    };
    let [one, two] = [0, 1].map(|i| atoms[i].moments[0].real[0]);
    assert!(one != 0.0 && (one + two).abs() < 1.0e-9);

    let square = reason(with("A/two/mx", tie("{A/one/mx} * {A/one/mx}")));
    assert!(square.contains("not linear"), "{square}");
    let limits = reason(with("A/two/mx", tie("{A/one/mx} from 0 to 1")));
    assert!(limits.contains("limits of a tie"), "{limits}");
    let open = State::Free {
        min: None,
        max: Some(1.0),
    };
    assert!(reason(with("A/two/mx", open)).contains("needs two limits"));
    let new = |all: &Params| MomentProblem::new(&setup, "A", &values, all, own, None);
    let fixed = moments(&setup, "A", &values).unwrap();
    assert!(reason(new(&fixed)).contains("no moment of A is left"));
    let pair = |a: &str, b: &str| [[a.to_owned(), b.to_owned()]];
    let same = new(&base).unwrap().switched(&pair("A/one/mx", "A/one/mx"));
    assert!(reason(same).contains("with itself"));
    let missing = new(&base).unwrap().switched(&pair("A/one/mx", "A/one/ix"));
    assert!(reason(missing).contains("no moment that is searched"));
    let mut nothing = setup.clone();
    nothing.phases[0].magnetic = None;
    assert!(reason(moments(&nothing, "A", &values)).contains("no magnetic moments"));
    let pattern = MomentProblem::new(&setup, "A", &values, &base, Intensities::List(EXACT), None);
    assert!(reason(pattern).contains("no list"));
}

fn several(parts: &[MomentProblem], runs: usize) -> Report {
    let options = Options {
        runs,
        ..Options::default()
    };
    let parts: Vec<_> = parts.iter().map(|own| (1.0, own)).collect();
    search_several_moments(&parts, &options, &Control::default(), &|_| {}).unwrap()
}

/// Of a plane through the origin the intensities do not tell the moments from their image in it.
#[test]
fn two_planes_of_reflections_find_the_moments_that_each_leaves_open() {
    let planes: [fn([i32; 3]) -> bool; 2] = [|[_, _, l]| l == 0, |[h, _, _]| h == 0];
    let made = planes.map(|own| crystal_with(right_angled(), None, &[], own));
    let truth = truth(&moments(&made[0].0, "A", &made[0].1).unwrap());
    let mut parts = made.map(|(setup, values)| {
        let mut all = moments(&setup, "A", &values).unwrap();
        free(&mut all, -5.0, 5.0);
        bare(&mut all);
        MomentProblem::new(&setup, "A", &values, &all, Intensities::List(EXACT), None).unwrap()
    });
    let far = |run: &braggfit_search::Run| off_or_inverted(&run.values, &truth);
    for part in &parts {
        let report = run(part);
        let wrong = |run: &&braggfit_search::Run| run.misfit < 1.0e-6 && far(run) > 0.5;
        assert!(report.runs.iter().any(|own| wrong(&own)), "{report:?}");
    }
    MomentProblem::agree(&mut parts).unwrap();
    let report = several(&parts, 6);
    println!("{:?}", report.runs);
    let found: Vec<_> = report.runs.iter().filter(|v| v.misfit < 1.0e-6).collect();
    assert!(found.len() >= 2);
    for run in found {
        assert!(far(run) < 1.0e-2, "{run:?}");
    }
}

#[test]
fn a_parameter_moves_where_one_of_the_patterns_shows_it() {
    // Along c neither the component on it nor a turn about it is seen.
    let about_c = [[-1, 0, 0], [0, -1, 0], [0, 0, 1]];
    let start = with_domains(right_angled(), &[about_c]);
    let ways: [fn([i32; 3]) -> bool; 2] = [|[h, k, _]| [h, k] == [0, 0], |_| true];
    let made = ways.map(|own| crystal_with(start.clone(), None, &[("A/domain2", 0.3)], own));
    let mut parts = made.map(|(setup, values)| {
        let all = with_shares(&setup, &values);
        let own = Intensities::List(EXACT);
        MomentProblem::new(&setup, "A", &values, &all, own, None).unwrap()
    });
    let alone = parts[0].warnings().join("\n");
    assert!(
        alone.contains("mz changes none of the intensities"),
        "{alone}"
    );
    assert!(
        alone.contains("domains 1 and 2 the same intensities"),
        "{alone}"
    );
    MomentProblem::agree(&mut parts).unwrap();
    for part in &parts {
        assert!(part.warnings().is_empty(), "{:?}", part.warnings());
    }
    let best = several(&parts, 6).best().unwrap().clone();
    assert!(best.misfit < 1.0e-6, "{best:?}");
    let share = best.values["A/domain2"];
    assert!((share - 0.3).abs().min((share - 0.7).abs()) < 1.0e-3);
}
