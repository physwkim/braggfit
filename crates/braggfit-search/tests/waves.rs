mod made;

use std::sync::Arc;

use braggfit_engine::{
    Component, Control, Crenel, Harmonic, IntensityList, ListKind, Modulated, ModulatedAtom,
    Params, Period, Phase, Setup, State, TermSpec, calculate,
};
use braggfit_io::Pattern;
use braggfit_search::{
    Intensities, Options, Report, Scale, SearchError, WaveProblem, search_waves, waves,
};

use made::{EXACT, OVERLAP, Values, areas, free, in_the_cell, known, truth};

fn plain(site: &str) -> ModulatedAtom {
    ModulatedAtom {
        site: site.into(),
        occupancy: Vec::new(),
        position: Vec::new(),
        displacement: Vec::new(),
        crenel: None,
        moment: None,
    }
}

fn modulated(atoms: Vec<ModulatedAtom>) -> Modulated {
    Modulated {
        operations: vec!["-x1,-x2,-x3,-x4".into()],
        wave: [0.13, 0.21, 0.37],
        further_waves: Vec::new(),
        harmonics: Vec::new(),
        satellites: Vec::new(),
        period: Period::Incommensurate { order: 1 },
        atoms,
    }
}

const MANGANESE: Harmonic = Harmonic {
    cosine: [0.021, -0.034, 0.012],
    sine: [-0.015, 0.008, 0.027],
};

/// P -1 with a wave of the position of Mn1 and one of the occupancy of O1.
fn made() -> Setup {
    let mut setup = in_the_cell();
    let mut data = (*setup.data).clone();
    data.two_theta.truncate(600);
    data.intensity.truncate(600);
    data.sigma = data.sigma.map(|own| own[..600].to_vec());
    setup.data = data.into();
    let phase = &mut setup.phases[0];
    phase.magnetic = None;
    let manganese = ModulatedAtom {
        position: vec![MANGANESE],
        ..plain("Mn1")
    };
    let oxygen = ModulatedAtom {
        occupancy: vec![[-0.21, 0.14]],
        ..plain("O1")
    };
    phase.modulated = Some(modulated(vec![manganese, oxygen]));
    setup
}

fn limited(all: &mut Params) {
    free(all, -0.06, 0.06);
    for (name, own) in all.iter_mut() {
        if name.contains("/occ_") {
            own.state = State::Free {
                min: Some(-0.4),
                max: Some(0.4),
            };
        }
        own.value = 0.0;
    }
}

fn run(problem: &WaveProblem) -> Report {
    let options = Options {
        runs: 4,
        cycles: 60,
        ..Options::default()
    };
    search_waves(problem, &options, &Control::default(), &|_| {}).unwrap()
}

/// The origin of x4 may be at either centre of symmetry: the first harmonics change their sign.
fn off(values: &Values, truth: &Values) -> f64 {
    let far = |sign: f64| {
        let each = truth.iter();
        let each = each.map(|(name, own)| (sign * values[name] - own).abs());
        each.fold(0.0, f64::max)
    };
    far(1.0).min(far(-1.0))
}

fn reason<T>(result: Result<T, SearchError>) -> String {
    result.err().expect("it is refused").to_string()
}

#[test]
fn waves_are_found_from_areas_with_their_satellites() {
    let setup = made();
    let values = known(&setup);
    let mut all = waves(&setup, "A", &values).unwrap();
    let truth = truth(&all);
    assert_eq!(truth.len(), 8, "{truth:?}");
    limited(&mut all);
    let list = areas(&setup);
    let own = Intensities::Areas(&list, OVERLAP);
    let problem = WaveProblem::new(&setup, "A", &values, &all, own, None).unwrap();
    assert_eq!(problem.scale(), Scale::Fitted);
    let report = run(&problem);
    let best = &report.best().unwrap().values;
    assert!(off(best, &truth) < 0.01, "{best:?} {truth:?}");
    assert!(report.solutions[0].runs.len() > 1, "{:?}", report.solutions);
    let found = problem.phase(best).unwrap().modulated.unwrap();
    let cosine = found.atoms[0].position[0].cosine;
    let name = |axis: &str| format!("A/Mn1/{axis}_c1");
    assert_eq!(cosine, ["x", "y", "z"].map(|axis| best[&name(axis)]));
}

#[test]
fn descriptions_with_other_origins_along_the_fourth_axis_are_one_solution() {
    let mut setup = made();
    let text = "data_made\n_cell_length_a 5.1\n_cell_length_b 6.3\n_cell_length_c 7.4\n\
        _cell_angle_alpha 82\n_cell_angle_beta 97\n_cell_angle_gamma 108\n\
        _symmetry_space_group_name_H-M 'P 1'\nloop_\n_atom_site_label\n\
        _atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n\
        _atom_site_occupancy\n_atom_site_U_iso_or_equiv\nMn1 Mn 0 0 0 1 0.005\n";
    let mut phase = Phase::from_cif_text("A", text.into()).unwrap();
    phase.lengths = setup.phases[0].lengths.clone();
    phase.lengths.remove("O1");
    let atom = ModulatedAtom {
        position: vec![MANGANESE],
        ..plain("Mn1")
    };
    phase.modulated = Some(Modulated {
        operations: Vec::new(),
        ..modulated(vec![atom])
    });
    setup.phases[0] = phase;
    let values = known(&setup);
    let mut all = waves(&setup, "A", &values).unwrap();
    let truth = truth(&all);
    limited(&mut all);
    let list = areas(&setup);
    let own = Intensities::Areas(&list, OVERLAP);
    let problem = WaveProblem::new(&setup, "A", &values, &all, own, None).unwrap();
    let report = run(&problem);
    let best = &report.best().unwrap().values;
    let length = |all: &Values, axis: &str| {
        let [c, s] = ["c1", "s1"].map(|part| all[&format!("A/Mn1/{axis}_{part}")]);
        c.hypot(s)
    };
    for axis in ["x", "y", "z"] {
        let [own, wanted] = [best, &truth].map(|all| length(all, axis));
        assert!((own - wanted).abs() < 1.0e-3, "{axis} {own} {wanted}");
    }
    let near = report.runs.iter().filter(|own| {
        let mut axes = ["x", "y", "z"].iter();
        axes.all(|axis| (length(&own.values, axis) - length(&truth, axis)).abs() < 1.0e-3)
    });
    let near = near.count();
    assert!(near > 1, "{:?}", report.runs);
    assert_eq!(report.solutions[0].runs.len(), near);
}

#[test]
fn a_crenel_is_found_from_a_list_across_the_ends_of_its_period() {
    let mut setup = in_the_cell();
    setup.background_terms = 0;
    let phase = &mut setup.phases[0];
    phase.magnetic = None;
    let oxygen = ModulatedAtom {
        crenel: Some(Crenel {
            along: Vec::new(),
            centre: 0.07,
            width: 0.55,
            position: Vec::new(),
            displacement: Vec::new(),
        }),
        ..plain("O1")
    };
    phase.modulated = Some(modulated(vec![oxygen]));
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
    let places = (1..=hkls.len()).map(|n| n as f64);
    setup.data = Arc::new(Pattern {
        two_theta: places.collect(),
        intensity: vec![1.0; hkls.len()],
        sigma: Some(vec![1.0; hkls.len()]),
    });
    setup.terms = vec![list.build(&setup.phases).unwrap()];
    let mut values = known(&setup);
    let mut data = (*setup.data).clone();
    data.intensity = calculate(&setup, &values).unwrap().calculated;
    data.sigma = Some(vec![1.0e-3; data.intensity.len()]);
    setup.data = data.into();
    let all = waves(&setup, "A", &values).unwrap();
    let truth = truth(&all);
    let [centre, width] = ["centre", "width"].map(|own| format!("A/O1/crenel_{own}"));
    let mut chosen = all.clone();
    for (name, [min, max]) in [(&centre, [0.0, 1.0]), (&width, [0.2, 0.9])] {
        let own = chosen.get_mut(name).unwrap();
        own.value = 0.5;
        own.state = State::Free {
            min: Some(min),
            max: Some(max),
        };
    }
    values.get_mut("A/scale").unwrap().value = 1.0;
    let new = |scale| {
        let own = Intensities::List(EXACT);
        WaveProblem::new(&setup, "A", &values, &chosen, own, scale)
    };
    let problem = new(None)
        .unwrap()
        .joined(std::slice::from_ref(&centre))
        .unwrap();
    let report = run(&problem);
    let best = &report.best().unwrap().values;
    // The operations let the origin of x4 move by a half.
    let off = 2.0 * (best[&centre] - truth[&centre]);
    assert!((off - off.round()).abs() < 1.0e-3, "{best:?} {truth:?}");
    assert!((best[&width] - truth[&width]).abs() < 1.0e-3, "{best:?}");
    assert_eq!(report.solutions[0].runs.len(), report.runs.len());
    let twice = new(None).unwrap().joined(&["A/O1/x_c1".into()]);
    assert!(reason(twice).contains("no wave that is searched"));
}

#[test]
fn what_a_search_of_waves_cannot_do_is_refused() {
    let setup = made();
    let values = known(&setup);
    let list = areas(&setup);
    let own = Intensities::Areas(&list, OVERLAP);
    let new = |all: &Params, own| WaveProblem::new(&setup, "A", &values, all, own, None);
    let fixed = waves(&setup, "A", &values).unwrap();
    assert!(reason(new(&fixed, own)).contains("no wave of A is left"));
    assert!(reason(new(&fixed, Intensities::Points(&[]))).contains("no wave of A"));
    let mut all = fixed.clone();
    limited(&mut all);
    assert!(reason(new(&all, Intensities::Points(&[]))).contains("not searched for waves"));
    let satellites: Vec<_> = (list.iter())
        .filter(|own| own.hkl.iter().any(|h| h.fract() != 0.0))
        .cloned()
        .collect();
    assert!(!satellites.is_empty() && satellites.len() < list.len());
    let problem = new(&all, Intensities::Areas(&satellites, OVERLAP)).unwrap();
    assert_eq!(problem.scale(), Scale::Kept);
    assert!(problem.warnings()[0].contains("A/scale = 0.37"));
    let mut still = setup.clone();
    still.phases[0].modulated = None;
    let values = known(&still);
    assert!(reason(waves(&still, "A", &values)).contains("no waves to search"));
}

#[test]
fn waves_along_two_wave_vectors_are_found_from_areas() {
    let mut setup = made();
    let mut data = (*setup.data).clone();
    data.two_theta.truncate(120);
    data.intensity.truncate(120);
    data.sigma = data.sigma.map(|own| own[..120].to_vec());
    setup.data = data.into();
    let own = setup.phases[0].modulated.as_mut().unwrap();
    own.operations = vec!["-x1,-x2,-x3,-x4,-x5".into()];
    own.further_waves = vec![[0.29, 0.0, 0.17]];
    own.atoms.truncate(1);
    own.atoms[0].position.push(Harmonic {
        cosine: [0.018, 0.026, -0.022],
        sine: [0.0, -0.03, 0.013],
    });
    let values = known(&setup);
    let mut all = waves(&setup, "A", &values).unwrap();
    all.retain(|name, _| !name.contains("/x_"));
    let truth = truth(&all);
    assert_eq!(truth.len(), 8, "{truth:?}");
    limited(&mut all);
    let list = areas(&setup);
    let own = Intensities::Areas(&list, OVERLAP);
    let problem = WaveProblem::new(&setup, "A", &values, &all, own, None).unwrap();
    let options = Options {
        runs: 1,
        cycles: 20,
        cooling: 0.8,
        ..Options::default()
    };
    let report = search_waves(&problem, &options, &Control::default(), &|_| {}).unwrap();
    let best = &report.best().unwrap().values;
    // Each of the two waves has its own origin at a centre of symmetry.
    for wave in ["1", "2"] {
        let part = |all: &Values| -> Values {
            let own = all.iter().filter(|(name, _)| name.ends_with(wave));
            own.map(|(name, value)| (name.clone(), *value)).collect()
        };
        assert!(off(&part(best), &part(&truth)) < 0.01, "{best:?} {truth:?}");
    }
}
