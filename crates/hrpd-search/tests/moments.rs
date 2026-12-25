use std::collections::BTreeMap;
use std::sync::Arc;

use hrpd_engine::{
    Component, Control, Extracted, Formula, FourierMoment, IntensityList, Line, ListKind, Magnetic,
    MagneticAtom, MagneticFormFactor, March, Moments, Params, Phase, RadialTerm, Radiation,
    Sampling, ScatteringLength, Setup, State, TermSpec, TextureAxis, calculate,
    observed_intensities, parameters,
};
use hrpd_io::Pattern;
use hrpd_search::{
    Intensities, MomentProblem, Options, Overlap, ProfilePoint, Report, Scale, SearchError,
    moments, search_moments,
};
use phasesmith_crystallography::UnitCell;

type Values = BTreeMap<String, f64>;

const EXACT: Overlap = Overlap {
    within: 0.0,
    error: 0.0,
    equal: false,
};

const OVERLAP: Overlap = Overlap {
    within: 0.4,
    error: 0.01,
    equal: false,
};

fn atom(name: &str, image: &str, real: [f64; 3], imaginary: [f64; 3]) -> MagneticAtom {
    MagneticAtom {
        name: name.into(),
        site: "Mn1".into(),
        image: image.into(),
        multipoles: Vec::new(),
        form_factor: MagneticFormFactor::from(vec![RadialTerm {
            weight: 1.0,
            order: 0,
            gaussians: [[1.0, 8.0], [0.0; 2], [0.0; 2]],
            constant: 0.0,
        }]),
        moments: vec![FourierMoment { real, imaginary }],
        spherical: false,
    }
}

/// Two atoms of manganese in P -1 and one of oxygen, with peaks along c weakened by texture.
fn setup(wave: [f64; 3], atoms: Vec<MagneticAtom>) -> Setup {
    let text = "data_made\n_cell_length_a 5.1\n_cell_length_b 6.3\n_cell_length_c 7.4\n\
        _cell_angle_alpha 82\n_cell_angle_beta 97\n_cell_angle_gamma 108\n\
        _symmetry_space_group_name_H-M 'P -1'\nloop_\n_atom_site_label\n\
        _atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n\
        _atom_site_occupancy\n_atom_site_U_iso_or_equiv\n\
        Mn1 Mn 0.15 0.22 0.31 1 0.005\nO1 O 0.4 0.1 0.7 1 0.008\n";
    let mut phase = Phase::from_cif_text("A", text.into()).unwrap();
    for (site, real) in [("Mn1", -3.73), ("O1", 5.803)] {
        let length = ScatteringLength {
            real,
            imaginary: 0.0,
        };
        phase.lengths.insert(site.into(), length);
    }
    phase.magnetic = Some(Magnetic {
        nuclear: wave == [0.0; 3],
        waves: vec![wave],
        operations: Vec::new(),
        moments: Moments::Atoms(atoms),
    });
    let march = March::new(0, &phase, [0, 0, 1], TextureAxis::ScatteringVector, 0.7).unwrap();
    Setup {
        data: Arc::new(Pattern {
            two_theta: (0..1200).map(|i| 5.0 + 0.05 * f64::from(i)).collect(),
            intensity: vec![100.0; 1200],
            sigma: Some(vec![10.0; 1200]),
        }),
        sampling: Sampling::Point,
        weighting: None,
        lines: vec![Line::sharp(1.8)],
        radiation: Radiation::Neutron,
        axial: None,
        radius_mm: None,
        shape: None,
        phases: vec![phase],
        background_terms: 1,
        background_parts: Vec::new(),
        background_filter: None,
        background_least: None,
        max_iterations: 1,
        terms: vec![Arc::new(march)],
    }
}

const FERRI: [[f64; 3]; 2] = [[1.2, -0.7, 2.1], [-0.4, 1.9, -1.1]];

fn in_the_cell() -> Setup {
    let [one, two] = FERRI;
    let atoms = vec![
        atom("one", "x,y,z", one, [0.0; 3]),
        atom("two", "-x,-y,-z", two, [0.0; 3]),
    ];
    setup([0.0; 3], atoms)
}

/// A cycloid.
fn turning() -> Setup {
    let atoms = vec![
        atom("one", "x,y,z", [2.3, 0.0, 0.0], [0.0, 1.4, 0.0]),
        atom("two", "-x,-y,-z", [0.0, 0.0, 1.7], [0.0; 3]),
    ];
    setup([0.5, 0.0, 0.31], atoms)
}

fn known(setup: &Setup) -> Params {
    let mut all = parameters(setup).unwrap();
    all.get_mut("A/scale").unwrap().value = 0.37;
    all
}

/// What a Le Bail fit of the pattern of `setup` gives, with 1 % of error.
fn areas(setup: &Setup) -> Vec<Extracted> {
    let mut found = observed_intensities(setup, &known(setup), &[]).unwrap();
    let mut list: Vec<hrpd_engine::Reflection> = Vec::new();
    for own in found.swap_remove(0).reflections {
        match list.iter_mut().find(|other| other.hkl == own.hkl) {
            Some(other) => other.calculated += own.calculated,
            None => list.push(own),
        }
    }
    let largest = list.iter().map(|own| own.calculated).fold(0.0, f64::max);
    let own = |(i, own): (usize, &hrpd_engine::Reflection)| Extracted {
        phase: "A".into(),
        hkl: own.hkl,
        multiplicity: own.multiplicity,
        cause: hrpd_engine::Cause::Nuclear,
        position: own.position,
        width: 0.1,
        voigt: None,
        area: own.calculated * (1.0 + 0.01 * ((i * 7919 % 101) as f64 / 50.0 - 1.0)),
        esd: Some((0.01 * own.calculated).max(1.0e-4 * largest)),
        held: false,
        factor: 1.0,
        covariances: Vec::new(),
    };
    list.iter().enumerate().map(own).collect()
}

fn free(all: &mut Params, low: f64, high: f64) {
    for own in all.values_mut() {
        own.state = State::Free {
            min: Some(low),
            max: Some(high),
        };
    }
}

fn truth(all: &Params) -> Values {
    all.iter()
        .map(|(name, own)| (name.clone(), own.value))
        .collect()
}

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
    atoms[0].spherical = true;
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

#[test]
fn a_list_of_intensities_gives_the_moments() {
    let mut setup = in_the_cell();
    let hkls = (-3..=3).flat_map(|h| (-3..=3).flat_map(move |k| (0..=3).map(move |l| [h, k, l])));
    let observations: Vec<Vec<Component>> = (hkls.filter(|hkl| *hkl != [0; 3]))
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
    let list = TermSpec::Intensities(IntensityList {
        kind: ListKind::Crystal,
        half_wavelength: false,
        domain_scales: false,
        flipping: None,
        observations: Arc::new(observations),
    });
    setup.background_terms = 0;
    setup.terms = vec![list.build(&setup.phases).unwrap()];
    let values = known(&setup);
    let intensity = calculate(&setup, &values).unwrap().calculated;
    setup.data = Arc::new(Pattern {
        two_theta: setup.data.two_theta.clone(),
        sigma: Some(intensity.iter().map(|v| 0.01 * v + 0.01).collect()),
        intensity,
    });
    let mut all = moments(&setup, "A", &values).unwrap();
    let truth = truth(&all);
    free(&mut all, -5.0, 5.0);
    bare(&mut all);
    let problem =
        MomentProblem::new(&setup, "A", &values, &all, Intensities::List(EXACT), None).unwrap();
    assert_eq!(problem.observed(), count);
    let report = run(&problem);
    let best = report.best().unwrap();
    assert!(
        off_or_inverted(&best.values, &truth) < 1.0e-3,
        "{:?}",
        best.values
    );
}

#[test]
fn points_of_a_profile_over_a_list_of_a_powder_give_the_moments() {
    let mut setup = in_the_cell();
    let hkls: Vec<[i32; 3]> = (0..=2)
        .flat_map(|h| (-2..=2).flat_map(move |k| (1..=3).map(move |l| [h, k, l])))
        .collect();
    let one = |&hkl: &[i32; 3]| Component {
        hkl,
        multiplicity: Some(2),
        ..Component::default()
    };
    let count = hkls.len();
    setup.data = Arc::new(Pattern {
        two_theta: (1..=count).map(|n| n as f64).collect(),
        intensity: vec![1.0; count],
        sigma: Some(vec![1.0; count]),
    });
    setup.background_terms = 0;
    let list = TermSpec::Intensities(IntensityList {
        kind: ListKind::Powder,
        half_wavelength: false,
        domain_scales: false,
        flipping: None,
        observations: Arc::new(hkls.iter().map(|hkl| vec![one(hkl)]).collect()),
    });
    setup.terms = vec![list.build(&setup.phases).unwrap()];
    let mut values = known(&setup);
    values.get_mut("A/scale").unwrap().value = 3.0;
    let areas = calculate(&setup, &values).unwrap().calculated;

    let wavelength = setup.lines[0].wavelength;
    let [a, b, c, alpha, beta, gamma] = setup.phases[0].cell();
    let cell = UnitCell {
        a_angstrom: a,
        b_angstrom: b,
        c_angstrom: c,
        alpha_deg: alpha,
        beta_deg: beta,
        gamma_deg: gamma,
    };
    let cell = cell.geometry().unwrap();
    let factor = |hkl: &[i32; 3]| {
        let sine = 0.5 * wavelength * cell.q_squared(*hkl).sqrt();
        1.0 / (sine * sine * (1.0 - sine * sine).sqrt())
    };
    // Each point has two peaks, a quarter and three quarters of them.
    let points: Vec<ProfilePoint> = (0..count - 1)
        .map(|i| ProfilePoint {
            first: i,
            factors: vec![0.25 * factor(&hkls[i]), 0.75 * factor(&hkls[i + 1])],
            value: 0.25 * areas[i] + 0.75 * areas[i + 1],
            sigma: 1.0,
        })
        .collect();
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
