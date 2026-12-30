//! Numbers of the model that are parameters have one owner, the parameters.

use std::sync::Arc;

use crate::common::{project, refine, setup, sqrt};
use braggfit::engine::{
    Asymmetry, BackgroundSpec, BeamAbsorption, BeckerCoppensForm, Body, Experiment,
    ExtinctionModel, ExtinctionPart, FilmLayer, Formula, Internal, Interpolation, Line, Member,
    MosaicSpread, Numerical, PeakShape, Phase, PlateLine, PoleDensity, PoleShare, Poles,
    PulseShape, Radiation, Setup, SizeShape, Split, State, StrainComponent, Symmetric, TermSpec,
    TextureAxis, TimeOfFlight, Triple,
};
use braggfit::project::{Command, Method, Project, Snapshot, mirror};

const PATTERN: &str = "pattern";
const FREE: State = State::Free {
    min: None,
    max: None,
};

fn run(project: &Project, command: Command) {
    project.execute(command).unwrap();
}

fn set(project: &Project, name: &str, value: f64) {
    let name = name.into();
    run(project, Command::Set { name, value });
}

fn free(project: &Project, name: &str) {
    let (name, state) = (name.into(), FREE);
    run(project, Command::SetState { name, state });
}

/// What the forms of the window and `list_models` read, given back as it is.
fn submit(project: &Project) {
    let snapshot = project.snapshot();
    let bodies = snapshot.experiment.bodies.clone();
    for member in &snapshot.experiment.patterns {
        let pattern = || member.name.clone();
        let setup = &member.setup;
        let specs = |setup: &Setup| {
            setup
                .terms
                .iter()
                .map(|term| term.spec().unwrap())
                .collect()
        };
        let parts = setup
            .background_parts
            .iter()
            .map(|part| part.spec().unwrap());
        let shapes = setup
            .phases
            .iter()
            .map(|phase| (Some(phase.name.clone()), &phase.shape));
        for (phase, shape) in [(None, &setup.shape)].into_iter().chain(shapes) {
            let (pattern, shape) = (pattern(), shape.clone());
            run(
                project,
                Command::SetShape {
                    pattern,
                    phase,
                    shape,
                },
            );
        }
        run(
            project,
            Command::SetAxial {
                pattern: pattern(),
                axial: setup.axial,
            },
        );
        run(
            project,
            Command::SetTerms {
                pattern: pattern(),
                terms: specs(setup),
            },
        );
        run(
            project,
            Command::SetBackground {
                pattern: pattern(),
                terms: setup.background_terms,
                parts: parts.collect(),
                filter: setup.background_filter,
                least: None,
            },
        );
        let lines = mirror::lines(&snapshot, &member.name);
        run(
            project,
            Command::SetLines {
                pattern: pattern(),
                lines,
            },
        );
    }
    run(project, Command::SetBodies(bodies));
}

fn unchanged(project: &Project) {
    let before = project.snapshot();
    submit(project);
    let after = project.snapshot();
    assert_eq!(after.params, before.params);
    assert_eq!(
        format!("{:?}", after.experiment),
        format!("{:?}", before.experiment)
    );
}

/// Moves every parameter of the model given, and asks for a model that would start from there.
fn owned(project: &Project, starts: &[&str]) {
    let first = project.snapshot();
    for (name, param) in &first.params {
        let asked = starts.iter().any(|start| name.contains(start));
        if asked {
            let value = if param.value == 0.0 {
                0.01
            } else {
                param.value * 1.03
            };
            set(project, name, value);
        }
    }
    let now = project.snapshot();
    let anew = braggfit::engine::initial_parameters(&*now.experiment).unwrap();
    for start in starts {
        let own = now.params.iter().filter(|(name, _)| name.contains(start));
        let mut found = 0;
        for (name, param) in own {
            let off = anew[name].value - param.value;
            assert!(off.abs() < 1e-12 * param.value.abs(), "{name}: {off}");
            found += 1;
        }
        assert!(found > 0, "{start}: {:?}", now.params.keys());
    }
    unchanged(project);
}

fn points() -> BackgroundSpec {
    BackgroundSpec::Points {
        points: vec![[20.0, 45.0], [35.0, 48.0], [50.0, 52.0]],
        interpolation: Interpolation::Linear,
    }
}

fn background(points: BackgroundSpec) -> Command {
    Command::SetBackground {
        pattern: PATTERN.into(),
        terms: 0,
        parts: vec![points],
        filter: None,
        least: None,
    }
}

fn heights(snapshot: &Snapshot) -> Vec<[f64; 2]> {
    let part = snapshot.experiment.patterns[0].setup.background_parts[0].spec();
    match part {
        Some(BackgroundSpec::Points { points, .. }) => points,
        other => panic!("{other:?}"),
    }
}

#[test]
fn a_refined_background_is_given_back_as_it_was_read() {
    let project = project(20);
    run(&project, sqrt());
    run(&project, background(points()));
    for index in 1..=3 {
        free(&project, &format!("pattern/background/point{index}"));
    }
    refine(&project, Method::Rietveld);
    let fitted = project.snapshot();
    let read = heights(&fitted);
    let plotted = braggfit::project::background::points(&fitted, PATTERN).unwrap();
    assert_eq!(read, plotted);
    for (index, [_, height]) in read.iter().enumerate() {
        assert!((height - 50.0).abs() < 1e-3, "{height}");
        let name = format!("pattern/background/point{}", index + 1);
        assert_eq!(fitted.params[&name].value, *height);
    }
    unchanged(&project);

    // One number that is changed, and nothing else.
    let mut changed = read.clone();
    changed[1][1] = 60.0;
    let interpolation = Interpolation::Linear;
    let points = changed.clone();
    run(
        &project,
        background(BackgroundSpec::Points {
            points,
            interpolation,
        }),
    );
    let mut wanted = fitted.params.clone();
    wanted.get_mut("pattern/background/point2").unwrap().value = 60.0;
    assert_eq!(project.snapshot().params, wanted);

    // Another place is another point; the rest keep height and state.
    changed.insert(1, [30.0, 55.0]);
    let points = changed.clone();
    run(
        &project,
        background(BackgroundSpec::Points {
            points,
            interpolation,
        }),
    );
    let now = project.snapshot();
    assert_eq!(heights(&now), changed);
    let state = |index: usize| {
        now.params[&format!("pattern/background/point{index}")]
            .state
            .clone()
    };
    assert_eq!([1, 2, 3, 4].map(state), [FREE, State::Fixed, FREE, FREE]);
}

#[test]
fn a_number_given_to_a_tied_or_bounded_parameter_is_taken() {
    let project = project(20);
    run(&project, background(points()));
    let state = |name: &str, state| {
        let name = name.into();
        run(&project, Command::SetState { name, state });
    };
    let [first, second] = ["pattern/background/point1", "pattern/background/point2"];
    state(
        second,
        State::Tied(Formula::parse(&format!("2*{{{first}}}")).unwrap()),
    );
    let max = Some(47.0);
    state(first, State::Free { min: None, max });
    set(&project, first, 46.0);
    assert_eq!(heights(&project.snapshot())[1], [35.0, 92.0]);
    unchanged(&project);
    let mut asked = heights(&project.snapshot());
    (asked[0][1], asked[1][1]) = (49.0, 50.0);
    let interpolation = Interpolation::Linear;
    let points = asked.clone();
    run(
        &project,
        background(BackgroundSpec::Points {
            points,
            interpolation,
        }),
    );
    let now = project.snapshot();
    assert_eq!(heights(&now), asked);
    assert_eq!(
        [first, second].map(|name| now.params[name].state.clone()),
        [State::Fixed, State::Fixed]
    );
}

#[test]
fn shapes_corrections_and_bodies_show_their_parameters() {
    let with = |change: &dyn Fn(&mut Setup)| {
        let mut own = setup(5);
        change(&mut own);
        Project::new(own).unwrap()
    };
    let shape = |shape: PeakShape| with(&|setup| setup.shape = Some(shape.clone()));
    let asymmetry = Asymmetry {
        p: [0.01, 0.02, 0.03, 0.04],
        below: 60.0,
    };
    let voigt = Symmetric::PseudoVoigt { eta: [0.4, 0.001] };
    let voigt = shape(PeakShape::Symmetric(voigt, Some(asymmetry)));
    owned(&voigt, &["pattern/eta", "pattern/asymmetry_"]);
    let pearson = Symmetric::PearsonVii { m: [1.5, 0.1, 0.2] };
    owned(&shape(PeakShape::Symmetric(pearson, None)), &["pattern/m"]);
    let split = Split {
        eta: [0.4, 0.001],
        eta_right: [0.5, 0.002],
        wider: [0.001, 0.002, 0.003],
    };
    owned(
        &shape(PeakShape::Split(split)),
        &["pattern/eta", "pattern/wider_"],
    );
    let triple = Triple {
        eta: [0.4, 0.001],
        satellites: [0.1, 0.2],
        offset: 0.001,
    };
    owned(
        &shape(PeakShape::Triple(triple, Some(asymmetry))),
        &["pattern/eta", "pattern/satellite_", "pattern/asymmetry_"],
    );
    let table = vec![vec![-1.0, 0.0], vec![0.0, 1.0], vec![1.0, 0.0]];
    let numerical = Numerical::new(vec![50.0], table).unwrap();
    owned(
        &shape(PeakShape::Numerical(Arc::new(numerical), Some(asymmetry))),
        &["pattern/asymmetry_"],
    );
    let own = with(&|setup| {
        setup.phases[0].shape = Some(PeakShape::Symmetric(
            Symmetric::PseudoVoigt { eta: [0.4, 0.001] },
            None,
        ));
    });
    owned(&own, &["g/eta"]);
    let own = with(&|setup| {
        let tch = Symmetric::ThompsonCoxHastings;
        setup.phases[0].shape = Some(PeakShape::Diverging(tch, None, Some([0.01, 0.02])));
    });
    owned(&own, &["g/S_L", "g/H_L"]);
    owned(
        &with(&|setup| setup.axial = Some([0.01, 0.02])),
        &["S_L", "H_L"],
    );

    let terms = |terms: Vec<TermSpec>| {
        with(&|setup| {
            let built = terms.iter().map(|term| term.build(&setup.phases).unwrap());
            setup.terms = built.collect();
        })
    };
    let plate = TermSpec::Plate {
        mu_per_cm: 3.0,
        thickness_mm: Some(0.5),
        radius_mm: None,
        lines: Vec::new(),
    };
    let march = TermSpec::March {
        phase: 0,
        direction: [0, 0, 1],
        axis: TextureAxis::ScatteringVector,
        r: 0.8,
    };
    let overall = TermSpec::OverallDisplacement { phase: 0, b: 0.4 };
    let sabine = TermSpec::Extinction {
        phase: 0,
        model: ExtinctionModel::Sabine,
        start: 1.0,
    };
    owned(
        &terms(vec![plate, march, overall, sabine]),
        &["/mu", "/thickness", "/march", "/b_overall", "/extinction"],
    );
    let extinction = |part| TermSpec::BeckerCoppens {
        phase: 0,
        solution: BeckerCoppensForm::Revised,
        distribution: MosaicSpread::Lorentzian,
        part,
        radius: 2.0,
        mosaic: 300.0,
        path: 1.5,
    };
    for (part, names) in [
        (
            ExtinctionPart::Both,
            &["/extinction_radius", "/extinction_mosaic"][..],
        ),
        (ExtinctionPart::TypeOne, &["/extinction_mosaic"]),
        (ExtinctionPart::TypeTwo, &["/extinction_radius"]),
    ] {
        owned(&terms(vec![extinction(part)]), names);
    }
    let capillary = TermSpec::Capillary { mu_r: 0.3 };
    let size = TermSpec::Size {
        phase: 0,
        diameter: 700.0,
        mixing: 0.6,
        shape: SizeShape::Harmonics(0),
        extra: Vec::new(),
    };
    let component = |form, start| StrainComponent { form, start };
    let strain = TermSpec::CorrelatedStrain {
        phase: 0,
        components: vec![
            component([1.0, 0.0, 0.0, 0.0, 0.0, 0.0], 1.0e-4),
            component([0.0, 1.0, 0.0, 0.0, 0.0, 0.0], 3.0e-4),
        ],
        mixing: 0.5,
    };
    let names = ["/muR", "/size_mixing", "/size_0_0", "/strain_mixing"];
    let widths = terms(vec![capillary, size, strain]);
    set(&widths, "g/strain2", 5.0);
    match widths.snapshot().experiment.patterns[0].setup.terms[2].spec() {
        Some(TermSpec::CorrelatedStrain { components, .. }) => {
            assert!((components[1].start - 5.0e-4).abs() < 1e-18);
        }
        other => panic!("{other:?}"),
    }
    owned(&widths, &names);
    owned(
        &terms(vec![TermSpec::Roughness { p: 0.1, q: 0.2 }]),
        &["/roughness_"],
    );
    owned(
        &terms(vec![TermSpec::Pitschke { c: 0.1, tau: 0.05 }]),
        &["/roughness_"],
    );
    let through = TermSpec::Transmission {
        mu_t: 0.5,
        incidence: None,
    };
    owned(&terms(vec![through]), &["/mu_t"]);
    let layer = FilmLayer {
        phase: 0,
        mu_t: 0.2,
    };
    let film = TermSpec::Film {
        layers: vec![layer],
    };
    owned(&terms(vec![film]), &["g/mu_t"]);
    let two = with(&|setup| {
        setup.lines.push(Line {
            weight: 0.5,
            ..Line::sharp(1.01)
        });
        setup.terms = [
            TermSpec::Capillary { mu_r: 0.3 },
            TermSpec::LineAbsorption { line: 1, mu_r: 0.4 },
        ]
        .map(|spec| spec.build(&setup.phases).unwrap())
        .into();
    });
    owned(&two, &["/muR"]);
    let two = with(&|setup| {
        setup.lines.push(Line {
            weight: 0.5,
            ..Line::sharp(1.01)
        });
        setup.terms = [
            TermSpec::Transmission {
                mu_t: 0.3,
                incidence: Some(80.0),
            },
            TermSpec::LineThickness { line: 1, mu_t: 0.4 },
        ]
        .map(|spec| spec.build(&setup.phases).unwrap())
        .into();
    });
    owned(&two, &["/mu_t"]);
    let two = with(&|setup| {
        setup.lines.push(Line {
            weight: 0.5,
            ..Line::sharp(1.01)
        });
        let plate = TermSpec::Plate {
            mu_per_cm: 3.0,
            thickness_mm: Some(0.5),
            radius_mm: None,
            lines: vec![PlateLine {
                line: 1,
                mu_per_cm: 4.0,
            }],
        };
        setup.terms = vec![plate.build(&setup.phases).unwrap()];
    });
    owned(&two, &["/mu", "/thickness"]);

    let debye = BackgroundSpec::Debye {
        wavelength: 1.0,
        distances: vec![2.5, 3.1],
    };
    let debye = with(&|setup| setup.background_parts = vec![debye.build().unwrap()]);
    owned(&debye, &["background/distance"]);
}

#[test]
fn a_bank_and_bodies_show_their_parameters() {
    let mut own = setup(5);
    let data = Arc::make_mut(&mut own.data);
    data.two_theta.iter_mut().for_each(|at| *at *= 400.0);
    own.radiation = Radiation::Neutron;
    let (mu_r, per_angstrom) = (0.2, 0.3);
    let annulus = BeamAbsorption::Annulus {
        mu_r,
        per_angstrom,
        inner: 0.5,
        wall: None,
    };
    for (absorption, names) in [
        (
            BeamAbsorption::Cylinder {
                mu_r,
                per_angstrom,
                smallest: None,
            },
            &["difC", "muR"][..],
        ),
        (annulus, &["difC", "muR", "inner"]),
    ] {
        let bank = TermSpec::TimeOfFlight(TimeOfFlight {
            absorption: Some(absorption),
            ..TimeOfFlight::new(90.0, 5000.0, PulseShape::BackToBack)
        });
        own.terms = vec![bank.build(&own.phases).unwrap()];
        owned(&Project::new(own.clone()).unwrap(), names);
    }

    let project = project(5);
    let phase = &project.snapshot().experiment.patterns[0].setup.phases[0];
    let body = Body::from_atoms("so", phase, &["S1", "O1"], [0.4, 0.1, 0.7], ["O1", "Pb1"]);
    let mut body = body.unwrap();
    body.tls = Some(braggfit::engine::Tls {
        t: [0.01, 0.01, 0.01, 0.0, 0.0, 0.0],
        l: [1.0, 1.0, 1.0, 0.0, 0.0, 0.0],
        uiso: [("O1".into(), 0.004)].into(),
        ..Default::default()
    });
    run(&project, Command::SetBodies(vec![body]));
    owned(&project, &["g/so/"]);
}

#[test]
fn a_refined_body_on_a_special_position_is_given_back_as_it_was_read() {
    let cif = "data_p\n_cell_length_a 4.99\n_cell_length_b 4.99\n_cell_length_c 17.06\n\
        _cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 120\n\
        _symmetry_space_group_name_H-M 'R -3 c'\nloop_\n_atom_site_label\n\
        _atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n\
        _atom_site_U_iso_or_equiv\nCa1 Ca 0 0 0 0.01\nC1 C 0 0 0.25 0.01\n\
        O1 O 0.2573 0 0.25 0.01\n";
    let mut own = setup(20);
    let mut phase = Phase::from_cif_text("p", cif.into()).unwrap();
    phase.set_anisotropic(|_| true).unwrap();
    own.phases = vec![phase];
    own.background_terms = 1;
    let body = Body {
        name: "co3".into(),
        phase: "p".into(),
        atoms: vec![Some("C1".into()), Some("O1".into())],
        internal: Internal::Spherical(vec![[0.0; 3], [0.2573 * 4.99, 90.0, 0.0]]),
        centre: [0.0, 0.0, 0.25],
        angles: [0.0; 3],
        tls: Some(braggfit::engine::Tls {
            t: [0.01, 0.01, 0.02, 0.0, 0.0, 0.0],
            l: [20.0, 20.0, 50.0, 0.0, 0.0, 0.0],
            ..Default::default()
        }),
    };
    let mut experiment = Experiment {
        patterns: vec![Member {
            name: PATTERN.into(),
            weight: 1.0,
            setup: own,
        }],
        restraints: Vec::new(),
        restraints_by_chi2: false,
        bodies: vec![body],
    };
    let mut truth = braggfit::engine::initial_parameters(&experiment).unwrap();
    for (name, value) in [
        ("p/scale", 1.0),
        ("pattern/background/0", 50.0),
        ("p/co3/t11", 0.015),
        ("p/co3/O1/distance", 1.30),
    ] {
        truth.get_mut(name).unwrap().value = value;
    }
    let made = braggfit::engine::calculate_all(&experiment, &truth).unwrap();
    let data = Arc::make_mut(&mut experiment.patterns[0].setup.data);
    data.intensity.clone_from(&made[0].calculated);
    let project = Project::new(experiment).unwrap();
    run(&project, sqrt());
    for name in [
        "p/scale",
        "pattern/background/0",
        "p/co3/t11",
        "p/co3/O1/distance",
    ] {
        free(&project, name);
    }
    refine(&project, Method::Rietveld);
    let now = project.snapshot();
    let body = &now.experiment.bodies[0];
    let t11 = now.params["p/co3/t11"].value;
    assert!((t11 - 0.015).abs() < 1e-4, "{t11}");
    let t = body.tls.as_ref().unwrap().t;
    assert_eq!([t[0], t[2]], [t11, 0.02]);
    assert!((t[1] - t11).abs() < 1e-12, "{t:?}");
    match &body.internal {
        Internal::Spherical(atoms) => {
            assert_eq!(atoms[1][0], now.params["p/co3/O1/distance"].value);
        }
        other => panic!("{other:?}"),
    }
    unchanged(&project);
}

#[test]
fn every_pattern_has_its_own() {
    let member = |name: &str| {
        let mut setup = setup(5);
        setup.axial = Some([0.01, 0.02]);
        setup.background_terms = 0;
        setup.background_parts = vec![points().build().unwrap()];
        let march = TermSpec::March {
            phase: 0,
            direction: [0, 0, 1],
            axis: TextureAxis::ScatteringVector,
            r: 0.8,
        };
        setup.terms = vec![march.build(&setup.phases).unwrap()];
        Member {
            name: name.into(),
            weight: 1.0,
            setup,
        }
    };
    let project = Project::new(Experiment {
        patterns: vec![member("one"), member("two")],
        restraints: Vec::new(),
        restraints_by_chi2: false,
        bodies: Vec::new(),
    })
    .unwrap();
    set(&project, "two/background/point2", 61.0);
    set(&project, "two/S_L", 0.03);
    set(&project, "two/g/march", 0.9);
    let now = project.snapshot();
    let [one, two] = &now.experiment.patterns[..] else {
        panic!("two patterns");
    };
    assert_eq!(one.setup.background_parts[0].spec(), Some(points()));
    assert_eq!(
        [one.setup.axial, two.setup.axial],
        [Some([0.01, 0.02]), Some([0.03, 0.02])]
    );
    let r = |member: &Member| match member.setup.terms[0].spec() {
        Some(TermSpec::March { r, .. }) => r,
        other => panic!("{other:?}"),
    };
    assert_eq!([r(one), r(two)], [0.8, 0.9]);
    unchanged(&project);
}

#[test]
fn every_part_of_a_texture_has_its_slots() {
    let mut setup = setup(5);
    let poles = |direction, coefficient| Poles {
        direction,
        coefficient,
    };
    let given = |numbers: [f64; 5]| {
        let part = |direction, i: usize| PoleShare {
            poles: poles(direction, numbers[i]),
            share: numbers[3 + i],
        };
        TermSpec::TextureMixture {
            phase: 0,
            axis: TextureAxis::Beam,
            density: PoleDensity::March,
            parts: vec![part([0, 0, 1], 0), part([1, 0, 0], 1)],
            rest: Some(poles([1, 1, 0], numbers[2])),
        }
    };
    let first = given([0.8, 0.9, 1.0, 0.1, 0.2]);
    setup.terms = vec![first.build(&setup.phases).unwrap()];
    let project = Project::new(Experiment::from(setup)).unwrap();
    for (name, value) in [
        ("g/pole1", 0.5),
        ("g/pole2", 0.6),
        ("g/pole3", 0.7),
        ("g/pole_share1", 0.3),
        ("g/pole_share2", 0.4),
    ] {
        set(&project, name, value);
    }
    let now = project.snapshot();
    let found = now.experiment.patterns[0].setup.terms[0].spec();
    assert_eq!(found, Some(given([0.5, 0.6, 0.7, 0.3, 0.4])));
    unchanged(&project);
}

#[test]
fn lines_are_read_at_the_present_wavelength() {
    let project = project(5);
    let line = |wavelength, weight| Line {
        wavelength,
        weight,
        width: 1.0e-4,
    };
    let pattern = || PATTERN.to_owned();
    let lines = vec![line(1.0, 1.0), line(1.5, 0.5)];
    run(
        &project,
        Command::SetLines {
            pattern: pattern(),
            lines,
        },
    );
    let terms = vec![TermSpec::Wavelength];
    run(
        &project,
        Command::SetTerms {
            pattern: pattern(),
            terms,
        },
    );
    set(&project, "pattern/wavelength", 1.02);
    let now = mirror::lines(&project.snapshot(), PATTERN);
    assert_eq!(now[0].wavelength, 1.02);
    assert!((now[1].wavelength - 1.53).abs() < 1e-12);
    unchanged(&project);
    let one = now[..1].to_vec();
    run(
        &project,
        Command::SetLines {
            pattern: pattern(),
            lines: one.clone(),
        },
    );
    let after = project.snapshot();
    assert_eq!(mirror::lines(&after, PATTERN), one);
    assert_eq!(after.params["pattern/wavelength"].value, 1.02);
}

#[test]
fn a_line_with_a_wavelength_of_its_own_is_read_at_it() {
    let project = project(5);
    let line = |wavelength| Line {
        wavelength,
        weight: 1.0,
        width: 1.0e-4,
    };
    let lines = |lines| Command::SetLines {
        pattern: PATTERN.to_owned(),
        lines,
    };
    run(&project, lines(vec![line(1.0), line(1.5), line(2.0)]));
    run(
        &project,
        Command::SetTerms {
            pattern: PATTERN.to_owned(),
            terms: vec![TermSpec::Wavelength, TermSpec::LineWavelength { line: 1 }],
        },
    );
    set(&project, "pattern/wavelength", 1.02);
    let now = || mirror::lines(&project.snapshot(), PATTERN);
    let lengths = |lines: &[Line]| [0, 1, 2].map(|i| lines[i].wavelength);
    assert_eq!(lengths(&now()), [1.02, 1.5, 2.04]);
    assert_eq!(now()[1].width, 1.0e-4);
    set(&project, "pattern/wavelength2", 1.6);
    assert_eq!(lengths(&now()), [1.02, 1.6, 2.04]);
    unchanged(&project);
    let mut given = now();
    (given[0].wavelength, given[1].wavelength) = (1.0, 1.55);
    run(&project, lines(given.clone()));
    assert_eq!(now(), given);
}

#[test]
fn a_line_with_a_ratio_of_its_own_is_read_with_it() {
    let project = project(5);
    let line = |wavelength, weight| Line {
        wavelength,
        weight,
        width: 0.0,
    };
    let lines = |lines| Command::SetLines {
        pattern: PATTERN.to_owned(),
        lines,
    };
    run(&project, lines(vec![line(1.0, 3.0), line(1.5, 0.7)]));
    run(
        &project,
        Command::SetTerms {
            pattern: PATTERN.to_owned(),
            terms: vec![TermSpec::LineRatio { line: 1 }],
        },
    );
    let ratio = || project.snapshot().params["pattern/ratio2"].value;
    assert_eq!(ratio(), 0.7 / 3.0);
    unchanged(&project);
    set(&project, "pattern/ratio2", 0.5);
    let now = || mirror::lines(&project.snapshot(), PATTERN);
    assert_eq!(now(), [line(1.0, 3.0), line(1.5, 1.5)]);
    unchanged(&project);
    let given = vec![line(1.0, 3.0), line(1.5, 0.7)];
    run(&project, lines(given.clone()));
    assert_eq!((now(), ratio()), (given, 0.7 / 3.0));
}
