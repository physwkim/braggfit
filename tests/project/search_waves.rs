use std::sync::Arc;

use braggfit::engine::{
    Component, Formula, Harmonic, IntensityList, Line, ListKind, Modulated, ModulatedAtom, Period,
    Phase, Radiation, Sampling, ScatteringLength, Setup, State, TermSpec, Weighting, calculate,
    parameters,
};
use braggfit::io::Pattern;
use braggfit::project::search::{Found, SearchWaves, SpreadIn};
use braggfit::project::{Command, End, Project, Reply, Search};
use braggfit::search::{Around, Contact, Options, Scale};

const SCALE: f64 = 3.0;
const SHIFT: Harmonic = Harmonic {
    cosine: [0.021, -0.034, 0.012],
    sine: [-0.015, 0.008, 0.027],
};
const SHARE: [f64; 2] = [-0.21, 0.14];

/// P -1 with a wave of the position of Mn1 and one of the occupancy of O1.
fn setup() -> Setup {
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
    let atom = |site: &str, occupancy, position| ModulatedAtom {
        site: site.into(),
        occupancy,
        position,
        displacement: Vec::new(),
        crenel: None,
        moment: None,
    };
    phase.modulated = Some(Modulated {
        operations: vec!["-x1,-x2,-x3,-x4".into()],
        wave: [0.13, 0.21, 0.37],
        further_waves: Vec::new(),
        harmonics: Vec::new(),
        satellites: Vec::new(),
        period: Period::Incommensurate { order: 1 },
        atoms: vec![
            atom("Mn1", Vec::new(), vec![SHIFT]),
            atom("O1", vec![SHARE], Vec::new()),
        ],
    });
    let mut setup = Setup {
        data: Arc::new(Pattern {
            two_theta: (0..900).map(|i| 6.0 + 0.05 * f64::from(i)).collect(),
            intensity: vec![1.0; 900],
            sigma: None,
        }),
        sampling: Sampling::Point,
        weighting: Some(Weighting::Sqrt),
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
        max_iterations: 60,
        terms: Vec::new(),
    };
    filled(&mut setup);
    setup
}

/// Data that the structure explains exactly.
fn filled(setup: &mut Setup) {
    let mut truth = parameters(&*setup).unwrap();
    truth.get_mut("A/scale").unwrap().value = SCALE;
    if let Some(own) = truth.get_mut("pattern/background/0") {
        own.value = 100.0;
    }
    let made = calculate(setup, &truth).unwrap().calculated;
    Arc::make_mut(&mut setup.data).intensity = made;
}

/// The same structure with a list of a powder.
fn listed() -> Setup {
    let mut setup = setup();
    let mut hkls = Vec::new();
    for h in 0..=2 {
        for k in -1..=1 {
            hkls.extend((1..=2).flat_map(|l| [-1, 0, 1].map(|order| ([h, k, l], order))));
        }
    }
    let one = |&(hkl, satellite)| Component {
        hkl,
        satellite,
        multiplicity: Some(2),
        ..Component::default()
    };
    let list = TermSpec::Intensities(IntensityList {
        kind: ListKind::Powder,
        half_wavelength: false,
        domain_scales: false,
        weights: Vec::new(),
        flipping: None,
        observations: Arc::new(hkls.iter().map(|own| vec![one(own)]).collect()),
    });
    setup.background_terms = 0;
    setup.weighting = None;
    setup.data = Arc::new(Pattern {
        two_theta: (1..=hkls.len()).map(|n| n as f64).collect(),
        intensity: vec![1.0; hkls.len()],
        sigma: Some(vec![1.0; hkls.len()]),
    });
    setup.terms = vec![list.build(&setup.phases).unwrap()];
    filled(&mut setup);
    setup
}

/// The true coefficients by name.
fn truth() -> Vec<(String, f64)> {
    let mut all = Vec::new();
    for (axis, name) in ["x", "y", "z"].into_iter().enumerate() {
        all.push((format!("A/Mn1/{name}_c1"), SHIFT.cosine[axis]));
        all.push((format!("A/Mn1/{name}_s1"), SHIFT.sine[axis]));
    }
    all.push(("A/O1/occ_c1".into(), SHARE[0]));
    all.push(("A/O1/occ_s1".into(), SHARE[1]));
    all
}

fn set(project: &Project, name: &str, value: f64) {
    let name = name.into();
    project.execute(Command::Set { name, value }).unwrap();
}

/// Every wave lost.
fn unsolved(setup: Setup) -> Project {
    let project = Project::new(setup).unwrap();
    for (name, _) in truth() {
        set(&project, &name, 0.0);
    }
    if project
        .snapshot()
        .params
        .contains_key("pattern/background/0")
    {
        set(&project, "pattern/background/0", 100.0);
    }
    project
}

fn search() -> Search {
    Search {
        waves: Some(SearchWaves {
            occupancy: 0.4,
            ..SearchWaves::default()
        }),
        options: Options {
            runs: 4,
            cycles: 60,
            ..Options::default()
        },
        ..Search::default()
    }
}

fn found(project: &Project, search: Search) -> Arc<Found> {
    let reply = project.execute(Command::Search(Box::new(search))).unwrap();
    match reply.job().unwrap().wait().end.unwrap() {
        End::Search {
            cancelled: false,
            found,
        } => found,
        other => panic!("{other:?}"),
    }
}

fn take(project: &Project, found: &Found) {
    let solved = found.candidates[0].solved.clone();
    project.execute(Command::TakeSolution(solved)).unwrap();
}

/// From the truth, whose sign the choice of the origin along the fourth axis changes.
fn off(project: &Project) -> f64 {
    let params = &project.snapshot().params;
    let far = |sign: f64| {
        let truth = truth().into_iter();
        let each = truth.map(|(name, own)| (sign * params[&name].value - own).abs());
        each.fold(0.0, f64::max)
    };
    far(1.0).min(far(-1.0))
}

#[test]
fn the_waves_of_a_powder_with_satellites_are_found_and_taken() {
    let project = unsolved(setup());
    for profile in [false, true] {
        let found = found(
            &project,
            Search {
                profile,
                ..search()
            },
        );
        let best = &found.candidates[0];
        assert!(best.runs.len() > 1, "{:?}", found.candidates);
        assert!(best.atoms.is_empty());
        assert_eq!(best.spread_in, SpreadIn::Range);
        let names: Vec<&str> = best.moments.iter().map(|own| &*own.name).collect();
        assert_eq!(names, ["Mn1", "O1"]);
        assert!(best.moments.iter().all(|own| own.largest.is_none()));
        take(&project, &found);
        assert!(off(&project) < 0.01, "{}", off(&project));
        let scale = project.snapshot().params["A/scale"].value;
        assert!((scale / SCALE - 1.0).abs() < 0.03, "{scale}");
        let Ok(Reply::Calculated { patterns, .. }) =
            project.execute(Command::Calculate { revision: None })
        else {
            panic!("no pattern");
        };
        let snapshot = project.snapshot();
        let data = &snapshot.experiment.patterns[0].setup.data.intensity;
        let pairs = data.iter().zip(&patterns[0].calculated);
        let apart: f64 = pairs.map(|(a, b)| (a - b).powi(2)).sum();
        let all: f64 = data.iter().map(|a| (a - 100.0).powi(2)).sum();
        assert!(apart < 1.0e-3 * all, "{apart} {all}");
        for (name, _) in truth() {
            set(&project, &name, 0.0);
        }
    }
}

#[test]
fn a_list_of_a_powder_gives_the_waves_at_the_scale_of_the_project() {
    let project = unsolved(listed());
    set(&project, "A/scale", SCALE);
    let mut search = search();
    search.waves.as_mut().unwrap().scale = Some(Scale::Kept);
    search.fixed = vec!["A/O1/occ_s1".into()];
    set(&project, "A/O1/occ_s1", SHARE[1]);
    let found = found(&project, search);
    let best = &found.candidates[0];
    assert!(!best.solved.values.contains_key("A/O1/occ_s1"));
    take(&project, &found);
    assert!(off(&project) < 1.0e-3, "{:?}", found.candidates);
}

fn refusal(project: &Project, search: Search) -> String {
    match project.execute(Command::Search(Box::new(search))) {
        Err(error) => error.to_string(),
        Ok(_) => panic!("it is taken"),
    }
}

#[test]
fn what_has_no_meaning_for_waves_is_refused() {
    let project = unsolved(setup());
    let refused = |what: &str, change: fn(&mut Search)| {
        let mut own = search();
        change(&mut own);
        let text = refusal(&project, own);
        assert!(text.contains(what), "{what}: {text}");
    };
    refused("`moments`", |own| own.moments = Some(Default::default()));
    refused("`around`", |own| {
        own.around = Some(Around {
            distance: 0.3,
            angle: 10.0,
        });
    });
    refused("`contacts`", |own| {
        own.contacts.push(Contact::Apart {
            atoms: ["Mn1".into(), "O1".into()],
            least: 1.8,
            sigma: 0.1,
        });
    });
    refused("`same_within`", |own| own.options.same_within = 0.2);
    refused("`scale`", |own| own.scale = Some(Scale::Kept));
    refused("`shift`", |own| own.waves.as_mut().unwrap().shift = 0.0);
    refused("A/Mn1/x", |own| {
        own.limits.insert("A/Mn1/x".into(), [0.0, 0.5]);
    });
    let mut plain = setup();
    plain.phases[0].modulated = None;
    let text = refusal(&Project::new(plain).unwrap(), search());
    assert!(text.contains("no waves to search"), "{text}");
}

#[test]
fn limits_of_a_tied_wave_are_refused() {
    let project = unsolved(setup());
    let tie = Command::SetState {
        name: "A/Mn1/x_s1".into(),
        state: State::Tied(Formula::parse("2 * {A/Mn1/x_c1}").unwrap()),
    };
    project.execute(tie).unwrap();
    let own = Search {
        limits: [("A/Mn1/x_s1".into(), [0.0, 0.1])].into(),
        ..search()
    };
    let text = refusal(&project, own);
    assert!(text.contains("A/Mn1/x_s1"), "{text}");
}
