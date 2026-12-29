#[path = "../../braggfit-io/tests/support/scratch.rs"]
mod scratch;

use std::sync::Arc;

use braggfit_engine::{
    Component, Extinction, ExtinctionModel, Flipping, Formula, FourierMoment, IntensityList, Line,
    ListKind, Magnetic, MagneticAtom, MagneticDomain, MagneticDomains, MagneticFormFactor, March,
    Member, MomentForm, Moments, Phase, RadialTerm, Radiation, Sampling, ScatteringLength, Setup,
    State, TermSpec, TextureAxis, Weighting, calculate, parameters,
};
use braggfit_io::Pattern;
use braggfit_project::search::{Beside, Found, SearchMoments};
use braggfit_project::{Command, End, Project, Reply, Search};
use braggfit_search::{Around, Contact, Options, Scale};

type Six = [[f64; 3]; 2];

/// Manganese at x and at -x, with textured powder of 100 counts on a flat background.
fn setup(wave: [f64; 3], [one, two]: [Six; 2]) -> Setup {
    let text = "data_made\n_cell_length_a 5.1\n_cell_length_b 6.3\n_cell_length_c 7.4\n\
        _cell_angle_alpha 82\n_cell_angle_beta 97\n_cell_angle_gamma 108\n\
        _symmetry_space_group_name_H-M 'P -1'\nloop_\n_atom_site_label\n\
        _atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n\
        _atom_site_occupancy\n_atom_site_U_iso_or_equiv\n\
        Mn1 Mn 0.15 0.22 0.31 1 0.005\nO1 O 0.4 0.1 0.7 1 0.008\n";
    let mut phase = Phase::from_cif_text("A", text.into()).unwrap();
    for (site, real) in [("Mn1", -3.73), ("O1", 5.803)] {
        let imaginary = 0.0;
        let length = ScatteringLength { real, imaginary };
        phase.lengths.insert(site.into(), length);
    }
    let atom = |name: &str, image: &str, [real, imaginary]: Six| MagneticAtom {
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
        form: braggfit_engine::MomentForm::Components,
    };
    phase.magnetic = Some(Magnetic {
        nuclear: wave == [0.0; 3],
        waves: vec![wave],
        operations: Vec::new(),
        moments: Moments::Atoms(vec![
            atom("one", "x,y,z", one),
            atom("two", "-x,-y,-z", two),
        ]),
    });
    let march = March::new(0, &phase, [0, 0, 1], TextureAxis::ScatteringVector, 0.7).unwrap();
    let mut setup = Setup {
        data: Arc::new(Pattern {
            two_theta: (0..1800).map(|i| 6.0 + 0.04 * f64::from(i)).collect(),
            intensity: vec![1.0; 1800],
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
        terms: vec![Arc::new(march)],
    };
    let mut truth = parameters(&setup).unwrap();
    truth.get_mut("A/scale").unwrap().value = SCALE;
    truth.get_mut("pattern/background/0").unwrap().value = 100.0;
    let made = calculate(&setup, &truth).unwrap().calculated;
    Arc::make_mut(&mut setup.data).intensity = made;
    setup
}

const SCALE: f64 = 3.0;
const IN_THE_CELL: [Six; 2] = [[[1.2, -0.7, 2.1], [0.0; 3]], [[-0.4, 1.9, -1.1], [0.0; 3]]];

fn set(project: &Project, name: &str, value: f64) {
    let name = name.into();
    project.execute(Command::Set { name, value }).unwrap();
}

/// Every moment and the scale lost.
fn unsolved(experiment: impl Into<braggfit_engine::Experiment>) -> Project {
    let project = Project::new(experiment).unwrap();
    let names: Vec<String> = project.snapshot().params.keys().cloned().collect();
    for name in names {
        let last = name.rsplit('/').next().unwrap();
        if ["mx", "my", "mz", "ix", "iy", "iz"].contains(&last) {
            set(&project, &name, 0.0);
        } else if name.ends_with("background/0") {
            set(&project, &name, 90.0);
            let state = State::Free {
                min: None,
                max: None,
            };
            project.execute(Command::SetState { name, state }).unwrap();
        }
    }
    project
}

fn search() -> Search {
    Search {
        moments: Some(SearchMoments {
            largest: 5.0,
            ..SearchMoments::default()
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

/// How far the pattern is from the data, as a part of what is above the background.
fn off(project: &Project) -> f64 {
    let Ok(Reply::Calculated { patterns, .. }) =
        project.execute(Command::Calculate { revision: None })
    else {
        panic!("no pattern");
    };
    let snapshot = project.snapshot();
    let data = &snapshot.experiment.patterns[0].setup.data.intensity;
    let flat = |all: &[f64]| all.iter().copied().fold(f64::INFINITY, f64::min);
    let made = &patterns[0].calculated;
    let (low, base) = (flat(data), flat(made));
    let pairs = data.iter().zip(made);
    let off: f64 = pairs.map(|(a, b)| (a - low - b + base).powi(2)).sum();
    (off / data.iter().map(|a| (a - low).powi(2)).sum::<f64>()).sqrt()
}

#[test]
fn the_moments_of_a_powder_with_texture_are_found_and_taken() {
    let project = unsolved(setup([0.0; 3], IN_THE_CELL));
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
        let names: Vec<&str> = best.moments.iter().map(|own| &*own.name).collect();
        assert_eq!(names, ["one", "two"]);
        take(&project, &found);
        assert!(off(&project) < 0.02, "{}", off(&project));
        let scale = project.snapshot().params["A/scale"].value;
        assert!((scale / SCALE - 1.0).abs() < 0.03, "{scale}");
    }
}

#[test]
fn moments_alone_are_as_large_as_the_scale_of_the_project_makes_them() {
    let cycloid = [
        [[2.3, 0.0, 0.0], [0.0, 1.4, 0.0]],
        [[0.0, 0.0, 1.7], [0.0; 3]],
    ];
    let own = setup([0.5, 0.0, 0.31], cycloid);
    let patterns = ["n", "m"].map(|name| Member {
        name: name.into(),
        weight: 1.0,
        setup: own.clone(),
    });
    let project = unsolved(braggfit_engine::Experiment {
        patterns: patterns.to_vec(),
        restraints: Vec::new(),
        restraints_by_chi2: false,
        bodies: Vec::new(),
    });
    set(&project, "n/A/scale", SCALE);
    set(&project, "m/A/scale", SCALE);
    let pairs = ["x", "y", "z"].map(|axis| {
        let of = |atom| [format!("A/{atom}/m{axis}"), format!("A/{atom}/i{axis}")];
        [of("one"), of("two")]
    });
    let mut search = search();
    search.pattern = Some("m".into());
    search.moments.as_mut().unwrap().either = pairs.into_iter().flatten().collect();
    let found = found(&project, search);
    let kept = |text: &String| text.contains("A/scale = 3");
    assert!(found.warnings.iter().any(kept), "{:?}", found.warnings);
    let largest: Vec<f64> = (found.candidates[0].moments.iter())
        .map(|own| own.largest.unwrap())
        .collect();
    take(&project, &found);
    assert_eq!(project.snapshot().params["m/A/scale"].value, SCALE);
    assert!(off(&project) < 0.05, "{}", off(&project));
    let mut sizes = largest;
    sizes.sort_by(f64::total_cmp);
    assert!(
        (sizes[0] - 1.7).abs() < 0.1 && (sizes[1] - 2.3).abs() < 0.1,
        "{sizes:?}"
    );
}

#[test]
fn moments_by_size_and_angles_come_back_so_and_what_has_no_meaning_is_refused() {
    let mut own = setup([0.0; 3], IN_THE_CELL);
    if let Moments::Atoms(atoms) = &mut own.phases[0].magnetic.as_mut().unwrap().moments {
        atoms[0].form = braggfit_engine::MomentForm::Spherical;
    }
    let project = Project::new(own).unwrap();
    let with = |change: &dyn Fn(&mut Search)| {
        let mut search = search();
        change(&mut search);
        let reply = project.execute(Command::Search(Box::new(search)));
        reply.unwrap_err().to_string()
    };
    let limits = |name: &str| {
        let own = (name.to_owned(), [-1.0, 1.0]);
        with(&|search| search.limits = [own.clone()].into())
    };
    assert!(limits("A/Mn1/x").contains("no moment parameter of A"));
    assert!(limits("A/domain2").contains("only with `shares`"));
    assert!(limits("A/one/size").contains("no moment parameter of A"));
    let refused = with(&|search| search.bodies = Some(Vec::new()));
    assert!(refused.contains("no use for `bodies`"), "{refused}");
    let refused = with(&|search| search.moments.as_mut().unwrap().largest = 0.0);
    assert!(refused.contains("above zero"), "{refused}");
    let refused = with(&|search| search.moments.as_mut().unwrap().shares = true);
    assert!(refused.contains("A has no magnetic domains"), "{refused}");
    let state = State::Tied(Formula::parse("{A/two/mx}").unwrap());
    let name = "A/one/size".into();
    project.execute(Command::SetState { name, state }).unwrap();
    assert!(with(&|_| ()).contains("A/one/size is tied"));
    let (name, state) = ("A/one/size".into(), State::Fixed);
    project.execute(Command::SetState { name, state }).unwrap();

    let mut search = search();
    search.moments.as_mut().unwrap().scale = Some(Scale::Fitted);
    let found = found(&project, search);
    let first: Vec<&str> = (found.candidates[0].moments[0].values.iter())
        .map(|(name, _)| &**name)
        .collect();
    assert_eq!(first, ["size", "theta", "phi"]);
    take(&project, &found);
    assert!(off(&project) < 0.02, "{}", off(&project));
}

fn hkls() -> Vec<[i32; 3]> {
    let all = (0..=2).flat_map(|h| (-2..=2).map(move |k| [h, k]));
    all.flat_map(|[h, k]| (1..=3).map(move |l| [h, k, l]))
        .collect()
}

/// The setup with intensities of a crystal in the place of its pattern, all of them 1.
fn over(mut own: Setup, hkls: &[[i32; 3]]) -> Setup {
    let one = |&hkl: &[i32; 3]| Component {
        hkl,
        ..Component::default()
    };
    let list = TermSpec::Intensities(IntensityList {
        kind: ListKind::Crystal,
        half_wavelength: false,
        domain_scales: false,
        weights: Vec::new(),
        flipping: None,
        observations: Arc::new(hkls.iter().map(|hkl| vec![one(hkl)]).collect()),
    });
    own.terms = vec![list.build(&own.phases).unwrap()];
    own.background_terms = 0;
    own.weighting = None;
    own.data = Arc::new(Pattern {
        two_theta: (1..=hkls.len()).map(|n| n as f64).collect(),
        intensity: vec![1.0; hkls.len()],
        sigma: Some(vec![1.0; hkls.len()]),
    });
    own
}

fn free(project: &Project, name: &str, [min, max]: [f64; 2]) {
    let (min, max) = (Some(min), Some(max));
    let state = State::Free { min, max };
    let name = name.into();
    project.execute(Command::SetState { name, state }).unwrap();
}

fn joint(runs: usize) -> Search {
    let mut search = search();
    search.moments.as_mut().unwrap().atoms = true;
    search.options.runs = runs;
    search
}

#[test]
fn atoms_moments_and_extinction_are_found_together_and_taken() {
    joint_with_extinction(false);
}

#[test]
fn extinction_is_taken_beside_moments_by_size_and_angles() {
    joint_with_extinction(true);
}

fn joint_with_extinction(spherical: bool) {
    let mut own = over(setup([0.0; 3], IN_THE_CELL), &hkls());
    let law = Extinction::new(0, &own.phases[0], ExtinctionModel::Empirical, 0.0);
    own.terms.push(Arc::new(law));
    let mut truth = parameters(&own).unwrap();
    truth.get_mut("A/scale").unwrap().value = SCALE;
    truth.get_mut("A/extinction").unwrap().value = 0.4;
    let made = calculate(&own, &truth).unwrap().calculated;
    let data = Arc::make_mut(&mut own.data);
    data.sigma = Some(made.iter().map(|v| 0.01 * v + 0.01).collect());
    data.intensity = made;
    if spherical
        && let Moments::Atoms(atoms) = &mut own.phases[0].magnetic.as_mut().unwrap().moments
    {
        atoms[0].form = MomentForm::Spherical;
    }
    let patterns = ["n", "m"].map(|name| Member {
        name: name.into(),
        weight: 1.0,
        setup: own.clone(),
    });
    let project = unsolved(braggfit_engine::Experiment {
        patterns: patterns.to_vec(),
        restraints: Vec::new(),
        restraints_by_chi2: false,
        bodies: Vec::new(),
    });
    for name in ["A/Mn1/x", "A/Mn1/y", "A/O1/x", "A/O1/z"] {
        set(&project, name, 0.02);
    }
    free(&project, "n/A/extinction", [0.0, 2.0]);

    let mut search = joint(6);
    search.pattern = Some("n".into());
    search.contacts = vec![Contact::Apart {
        atoms: ["Mn1".into(), "O1".into()],
        least: 1.2,
        sigma: 0.1,
    }];
    search.periodic = vec!["n/A/extinction".into()];
    let found = found(&project, search);
    let best = &found.candidates[0];
    let labels: Vec<&String> = best.atoms.keys().collect();
    assert_eq!(labels, ["Mn1", "O1"]);
    let names: Vec<&str> = best.moments.iter().map(|own| &*own.name).collect();
    assert_eq!(names, ["one", "two", "extinction"]);
    assert!(best.solved.restraints.is_some());
    take(&project, &found);
    let params = project.snapshot().params.clone();
    let weakened = params["n/A/extinction"].value;
    assert!((weakened - 0.4).abs() < 0.02, "{weakened}");
    assert_eq!(params["m/A/extinction"].value, 0.0);
    if spherical {
        assert!(params["A/one/size"].value > 1.0);
    } else {
        assert!(off(&project) < 0.02, "{}", off(&project));
    }
}

#[test]
fn shares_of_domains_are_found_and_taken() {
    let mut own = setup([0.0; 3], IN_THE_CELL);
    let phase = &mut own.phases[0];
    let ([a, b, c, ..], sites) = (phase.cell(), phase.sites());
    phase.restore([a, b, c, 90.0, 90.0, 90.0], &sites).unwrap();
    let mut own = over(own, &hkls());
    let turned = MagneticDomain {
        amplitudes: 0,
        rotation: [[-1, 0, 0], [0, 1, 0], [0, 0, -1]],
        turns_atoms: false,
        conjugate: false,
    };
    let domains = MagneticDomains::new(0, &own.phases[0], &[turned]).unwrap();
    own.terms.push(Arc::new(domains));
    let mut truth = parameters(&own).unwrap();
    truth.get_mut("A/scale").unwrap().value = SCALE;
    truth.get_mut("A/domain2").unwrap().value = 0.3;
    let made = calculate(&own, &truth).unwrap().calculated;
    let data = Arc::make_mut(&mut own.data);
    data.sigma = Some(made.iter().map(|v| 0.01 * v + 0.01).collect());
    data.intensity = made;
    let patterns = ["n", "m"].map(|name| Member {
        name: name.into(),
        weight: 1.0,
        setup: own.clone(),
    });
    for atoms in [false, true] {
        let project = unsolved(braggfit_engine::Experiment {
            patterns: patterns.to_vec(),
            restraints: Vec::new(),
            restraints_by_chi2: false,
            bodies: Vec::new(),
        });
        let mut search = joint(6);
        search.pattern = Some("n".into());
        let own = search.moments.as_mut().unwrap();
        (own.atoms, own.shares) = (atoms, true);
        search.limits = [("n/A/domain2".into(), [0.0, 0.9])].into();
        let found = found(&project, search);
        let best = &found.candidates[0];
        let told = best.moments.last().unwrap();
        assert_eq!((&*told.name, told.largest), ("domain2", None));
        assert_eq!(
            told.values,
            [("domain2".into(), best.solved.values["n/A/domain2"])]
        );
        take(&project, &found);
        let params = project.snapshot().params.clone();
        let share = params["n/A/domain2"].value;
        assert!(
            (share - 0.3).abs().min((share - 0.7).abs()) < 1.0e-3,
            "{share}"
        );
        assert_eq!(params["m/A/domain2"].value, 0.5);
        assert!(off(&project) < 0.01, "{}", off(&project));
        // The other domain as the first explains the data as well.
        let same = |own: &&String| own.contains("which of the domains is called the first");
        let both = found.candidates.len() > 1 && found.candidates[1].cost < 1.0e-9;
        assert_eq!(found.warnings.iter().any(|own| same(&own)), both);
        println!("{atoms} {both} {:?}", found.warnings);
    }
}

#[test]
fn atoms_and_moments_of_a_powder_move_near_their_values_and_the_rest_is_refused() {
    let project = unsolved(setup([0.0; 3], IN_THE_CELL));
    let truth = project.snapshot().params["A/Mn1/x"].value;
    set(&project, "A/Mn1/x", truth + 0.03);
    let near = Around {
        distance: 0.3,
        angle: 30.0,
    };
    let mut search = joint(6);
    search.around = Some(near);
    let found = found(&project, search.clone());
    take(&project, &found);
    assert!(off(&project) < 0.05, "{}", off(&project));

    let refused = |search: &Search| {
        let reply = project.execute(Command::Search(Box::new(search.clone())));
        reply.map(|_| ()).unwrap_err().to_string()
    };
    search.limits = [("A/scale".into(), [0.0, 1.0])].into();
    assert!(refused(&search).contains("no position, moment, share or extinction"));
    search.limits.clear();
    search.moments.as_mut().unwrap().atoms = false;
    assert!(refused(&search).contains("unless the `atoms` move"));
    search.moments.as_mut().unwrap().atoms = true;
    search.intensities = Some("made.int".into());
    assert!(refused(&search).contains("no use for a file"));
}

#[test]
fn moments_are_found_from_the_points_of_a_profile_over_the_own_list() {
    let mut own = setup([0.0; 3], IN_THE_CELL);
    let hkls = hkls();
    own = over(own, &hkls);
    let mates = |sign: i32| {
        let hkls: Vec<_> = hkls.iter().map(|hkl| hkl.map(|h| sign * h)).collect();
        let own = over(own.clone(), &hkls);
        calculate(&own, &parameters(&own).unwrap())
            .unwrap()
            .calculated
    };
    let [there, back] = [1, -1].map(mates);
    Arc::make_mut(&mut own.data).intensity.clone_from(&there);
    let mut text = format!("! made up\n {} 0 0\n", hkls.len());
    for (at, (one, other)) in there.iter().zip(&back).enumerate() {
        let n = at + 1;
        let value = 0.5 * (one + other) + 7.0;
        text += &format!(" {n} 9 {n} {n} {value:.6} 1.0 0.0 7.0\n 0.5\n");
    }
    let folder = scratch::folder();
    let path = folder.join("made.spr");
    std::fs::write(&path, text).unwrap();

    let project = unsolved(braggfit_engine::Experiment::from(own.clone()));
    let mut search = search();
    search.points = Some(path.clone());
    search.moments.as_mut().unwrap().scale = Some(Scale::Kept);
    let found = found(&project, search.clone());
    take(&project, &found);
    assert!(off(&project) < 0.02, "{}", off(&project));

    search.points = Some(folder.join("none.spr"));
    let reply = project.execute(Command::Search(Box::new(search.clone())));
    let end = reply.unwrap().job().unwrap().wait().end.unwrap();
    assert!(matches!(end, End::Failed(why) if why.to_string().contains("none.spr")));
    let powder = Project::new(setup([0.0; 3], IN_THE_CELL)).unwrap();
    search.points = Some(path);
    let reply = powder.execute(Command::Search(Box::new(search)));
    let refused = reply.map(|_| ()).unwrap_err().to_string();
    assert!(refused.contains("the pattern is none"), "{refused}");
}

#[test]
fn flipping_ratios_give_the_moments_of_the_project() {
    let mut own = over(setup([0.0; 3], IN_THE_CELL), &hkls());
    let list = TermSpec::Intensities(IntensityList {
        kind: ListKind::Crystal,
        half_wavelength: false,
        domain_scales: false,
        weights: Vec::new(),
        flipping: Some(Flipping {
            listed_nuclei: false,
            twin_fields: Vec::new(),
            angle: None,
            field: [0.3, 1.0, 0.2],
            polarization: 0.93,
            flipper: 0.97,
        }),
        observations: Arc::new(
            (hkls().into_iter())
                .map(|hkl| {
                    vec![Component {
                        hkl,
                        ..Component::default()
                    }]
                })
                .collect(),
        ),
    });
    own.terms = vec![list.build(&own.phases).unwrap()];
    let truth = parameters(&own).unwrap();
    let made = calculate(&own, &truth).unwrap().calculated;
    let data = Arc::make_mut(&mut own.data);
    data.sigma = Some(made.iter().map(|_| 0.01).collect());
    data.intensity = made;
    let project = unsolved(own);
    let mut alone = search();
    alone.options.runs = 6;
    let found = found(&project, alone);
    assert_eq!(found.observed(), hkls().len());
    take(&project, &found);
    let Ok(Reply::Calculated { patterns, .. }) =
        project.execute(Command::Calculate { revision: None })
    else {
        panic!("no ratios");
    };
    let snapshot = project.snapshot();
    let ratios = &snapshot.experiment.patterns[0].setup.data.intensity;
    let pairs = ratios.iter().zip(&patterns[0].calculated);
    let far = pairs.map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
    assert!(far < 0.01, "{far}");

    let mut atoms = search();
    atoms.moments = None;
    let reply = project.execute(Command::Search(Box::new(atoms))).unwrap();
    let refused = format!("{:?}", reply.job().unwrap().wait().end.unwrap());
    assert!(refused.contains("search the moments"), "{refused}");
}

#[test]
fn what_a_pattern_has_of_its_own_comes_before_what_is_shared() {
    let mut own = over(setup([0.0; 3], IN_THE_CELL), &hkls());
    let mut truth = parameters(&own).unwrap();
    let shared = truth["A/O1/uiso"].value;
    truth.get_mut("A/O1/uiso").unwrap().value = 10.0 * shared;
    Arc::make_mut(&mut own.data).intensity = calculate(&own, &truth).unwrap().calculated;
    // Before the phase in the alphabet, and after it.
    for name in ["1", "n"] {
        let patterns = [name, "other"].map(|name| Member {
            name: name.into(),
            weight: 1.0,
            setup: own.clone(),
        });
        let project = unsolved(braggfit_engine::Experiment {
            patterns: patterns.to_vec(),
            restraints: Vec::new(),
            restraints_by_chi2: false,
            bodies: Vec::new(),
        });
        set(&project, &format!("{name}/A/O1/uiso"), 10.0 * shared);
        let mut search = search();
        search.pattern = Some(name.into());
        let found = found(&project, search);
        let cost = found.candidates[0].cost;
        assert!(cost < 1.0e-9, "{name}: {cost}");
    }
}

/// Neutrons and X-rays on one crystal each, of another size, so that each has its extinction, and
/// light of half the wavelength in both.
fn two_crystals() -> braggfit_engine::Experiment {
    let of = |name: &str, extinction: f64, neutrons: bool| {
        let mut own = setup([0.0; 3], IN_THE_CELL);
        if !neutrons {
            own.radiation = Radiation::XRay { polarization: 0.5 };
            own.phases[0].magnetic = None;
            own.phases[0].lengths.clear();
        }
        let mut own = over(own, &hkls());
        let mut list = IntensityList::of(&own).unwrap().clone();
        list.half_wavelength = true;
        own.terms = vec![TermSpec::Intensities(list).build(&own.phases).unwrap()];
        let law = Extinction::new(0, &own.phases[0], ExtinctionModel::Empirical, 0.0);
        own.terms.push(Arc::new(law));
        let mut truth = parameters(&own).unwrap();
        truth.get_mut("A/scale").unwrap().value = SCALE;
        truth.get_mut("A/extinction").unwrap().value = extinction;
        truth.get_mut("pattern/half_wavelength").unwrap().value = 0.1;
        let made = calculate(&own, &truth).unwrap().calculated;
        let data = Arc::make_mut(&mut own.data);
        data.sigma = Some(made.iter().map(|v| 0.01 * v + 0.01).collect());
        data.intensity = made;
        Member {
            name: name.into(),
            weight: 1.0,
            setup: own,
        }
    };
    braggfit_engine::Experiment {
        patterns: vec![of("x", 0.05, false), of("n", 0.4, true)],
        restraints: Vec::new(),
        restraints_by_chi2: false,
        bodies: Vec::new(),
    }
}

#[test]
fn each_crystal_has_its_own_extinction_in_one_search() {
    let project = unsolved(two_crystals());
    for name in ["A/Mn1/x", "A/Mn1/y", "A/O1/x", "A/O1/z"] {
        set(&project, name, 0.02);
    }
    for name in ["x", "n"] {
        set(&project, &format!("{name}/half_wavelength"), 0.1);
        free(&project, &format!("{name}/A/extinction"), [0.0, 2.0]);
    }
    let mut search = joint(6);
    search.pattern = Some("x".into());
    search.beside = vec![Beside::new("n")];
    search.periodic = vec!["n/A/extinction".into()];
    let all = found(&project, search.clone());
    let best = &all.candidates[0];
    assert!(best.cost < 1.0e-5, "{:?}", all.candidates);
    let names: Vec<&str> = best.moments.iter().map(|own| &*own.name).collect();
    assert_eq!(names, ["one", "two", "n/extinction", "x/extinction"]);
    take(&project, &all);
    let params = project.snapshot().params.clone();
    for (name, truth) in [("x/A/extinction", 0.05), ("n/A/extinction", 0.4)] {
        let own = params[name].value;
        assert!((own - truth).abs() < 0.02, "{name} {own}");
    }
    assert!(off(&project) < 0.02, "{}", off(&project));

    // One that has no limits stays at its value, and this is said.
    let name = "x/A/extinction".to_owned();
    let state = State::Free {
        min: None,
        max: None,
    };
    let command = Command::SetState { name, state };
    project.execute(command).unwrap();
    search.options.runs = 1;
    let one = found(&project, search);
    let best = &one.candidates[0];
    let names: Vec<&str> = best.moments.iter().map(|own| &*own.name).collect();
    assert_eq!(names, ["one", "two", "n/extinction"]);
    let warnings = one.warnings.join("\n");
    assert!(
        warnings.contains("the search holds x/A/extinction"),
        "{warnings}"
    );
}

/// Two planes of one crystal with two domains, and X-rays of it that see no moments.
fn planes_and_x_rays() -> braggfit_engine::Experiment {
    let mut made = setup([0.0; 3], IN_THE_CELL);
    let phase = &mut made.phases[0];
    let ([a, b, c, ..], sites) = (phase.cell(), phase.sites());
    phase.restore([a, b, c, 90.0, 90.0, 90.0], &sites).unwrap();
    let turned = MagneticDomain {
        amplitudes: 0,
        rotation: [[-1, 0, 0], [0, 1, 0], [0, 0, -1]],
        turns_atoms: false,
        conjugate: false,
    };
    let of = |seen: &dyn Fn(&[i32; 3]) -> bool, neutrons: bool, scale: f64| {
        let all =
            (0..=4).flat_map(|h| (-4..=4).flat_map(move |k| (-4..=4).map(move |l| [h, k, l])));
        let hkls: Vec<[i32; 3]> = all.filter(|hkl| *hkl != [0; 3] && seen(hkl)).collect();
        let mut own = made.clone();
        if !neutrons {
            own.radiation = Radiation::XRay { polarization: 0.5 };
            own.phases[0].magnetic = None;
            own.phases[0].lengths.clear();
        }
        let mut own = over(own, &hkls);
        if neutrons {
            let domains = MagneticDomains::new(0, &own.phases[0], &[turned]).unwrap();
            own.terms.push(Arc::new(domains));
        }
        let mut truth = parameters(&own).unwrap();
        truth.get_mut("A/scale").unwrap().value = scale;
        if neutrons {
            truth.get_mut("A/domain2").unwrap().value = 0.3;
        }
        let made = calculate(&own, &truth).unwrap().calculated;
        let data = Arc::make_mut(&mut own.data);
        data.sigma = Some(made.iter().map(|v| 0.01 * v + 0.01).collect());
        data.intensity = made;
        own
    };
    let member = |name: &str, setup| Member {
        name: name.into(),
        weight: 1.0,
        setup,
    };
    braggfit_engine::Experiment {
        patterns: vec![
            member("x", of(&|[h, k, l]| h + k.abs() + l.abs() < 5, false, 0.2)),
            member("floor", of(&|[_, _, l]| *l == 0, true, SCALE)),
            member("wall", of(&|[h, _, _]| *h == 0, true, 0.7 * SCALE)),
        ],
        restraints: Vec::new(),
        restraints_by_chi2: false,
        bodies: Vec::new(),
    }
}

#[test]
fn two_planes_give_the_moments_and_one_set_of_shares() {
    let project = unsolved(planes_and_x_rays());
    let mut search = search();
    search.options.runs = 6;
    search.pattern = Some("floor".into());
    search.moments.as_mut().unwrap().shares = true;
    search.beside = vec![Beside::new("wall")];
    let mut nothing = search.clone();
    nothing.beside = vec![Beside::new("x")];
    let error = project.execute(Command::Search(Box::new(nothing)));
    let error = error.unwrap_err().to_string();
    assert!(
        error.contains("x says nothing of the moments of A"),
        "{error}"
    );

    let found = found(&project, search);
    assert!(found.candidates[0].cost < 1.0e-8, "{:?}", found.candidates);
    take(&project, &found);
    let params = project.snapshot().params.clone();
    let share = params["floor/A/domain2"].value;
    assert!(
        (share - 0.3).abs().min((share - 0.7).abs()) < 1.0e-3,
        "{share}"
    );
    assert_eq!(params["wall/A/domain2"].value, share);
    let ratio = params["wall/A/scale"].value / params["floor/A/scale"].value;
    assert!((ratio - 0.7).abs() < 1.0e-3, "{ratio}");
}

#[test]
fn x_rays_and_neutrons_give_atoms_and_moments_together() {
    let project = unsolved(planes_and_x_rays());
    for (i, name) in [
        "A/Mn1/x", "A/Mn1/y", "A/Mn1/z", "A/O1/x", "A/O1/y", "A/O1/z",
    ]
    .into_iter()
    .enumerate()
    {
        set(&project, name, 0.05 + 0.13 * i as f64);
    }
    let mut search = joint(8);
    search.moments.as_mut().unwrap().shares = true;
    // The names of the moments are of the neutrons, whichever is named first.
    search.pattern = Some("x".into());
    search.beside = vec![Beside::new("floor"), Beside::new("wall")];
    let found = found(&project, search);
    let told: Vec<&str> = found.patterns.iter().map(|own| &*own.pattern).collect();
    assert_eq!(told, ["floor", "x", "wall"]);
    let best = &found.candidates[0];
    assert!(best.cost < 1.0e-6, "{:?}", found.candidates);
    assert_eq!(best.atoms.len(), 2);
    take(&project, &found);
    assert!(off(&project) < 0.01, "{}", off(&project));
    let params = project.snapshot().params.clone();
    assert_eq!(
        params["wall/A/domain2"].value,
        params["floor/A/domain2"].value
    );
}
