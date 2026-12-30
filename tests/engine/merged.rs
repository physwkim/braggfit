//! Means of the observations of a crystal that the magnetic group makes equal.

use std::collections::BTreeSet;
use std::sync::Arc;

use braggfit::engine::{
    Component, Experiment, FourierMoment, IntensityList, Line, ListKind, Magnetic, MagneticAtom,
    MagneticFormFactor, Merged, Moments, Phase, RadialTerm, Radiation, Sampling, Setup, TermSpec,
    Weighting, calculate_all, initial_parameters,
};
use braggfit::io::Pattern;

const CELL: &str = "data_g\n_cell_length_a 4\n_cell_length_b 4\n_cell_length_c 6\n\
    _cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 90\n\
    _symmetry_space_group_name_H-M 'P 4/m m m'\nloop_\n_atom_site_label\n\
    _atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n\
    _atom_site_U_iso_or_equiv\nMn1 Mn 0 0 0 0.005\nO1 O 0.5 0.5 0.2 0.008\n";
const HALF: [f64; 3] = [0.0, 0.0, 0.5];

fn phase(wave: [f64; 3], moment: [f64; 3], operations: &[&str]) -> Phase {
    let mut phase = Phase::from_cif_text("g", CELL.to_owned().into()).unwrap();
    phase.magnetic = Some(Magnetic {
        nuclear: true,
        waves: vec![wave],
        operations: operations.iter().map(|&own| own.into()).collect(),
        moments: Moments::Atoms(vec![MagneticAtom {
            name: "m".into(),
            site: "Mn1".into(),
            image: "x,y,z".into(),
            form_factor: MagneticFormFactor::from(vec![RadialTerm {
                weight: 1.0,
                order: 0,
                gaussians: [[0.42, 17.7], [0.59, 6.0], [0.0, 1.0]],
                constant: -0.01,
            }]),
            multipoles: Vec::new(),
            moments: vec![FourierMoment {
                real: moment,
                imaginary: [0.0; 3],
            }],
            form: braggfit::engine::MomentForm::Components,
        }]),
    });
    phase
}

/// Every h, k, l up to 3 with each of `satellites`.
fn sphere(satellites: &[i32]) -> Vec<Vec<Component>> {
    let mut all = Vec::new();
    for &satellite in satellites {
        for n in 0..343 {
            let hkl = [n / 49 - 3, n / 7 % 7 - 3, n % 7 - 3];
            if hkl != [0; 3] || satellite != 0 {
                all.push(vec![Component {
                    hkl,
                    satellite,
                    ..Component::default()
                }]);
            }
        }
    }
    all
}

/// With the calculated intensities as the observed ones, each changed by `change`.
fn crystal(
    phase: Phase,
    observations: Vec<Vec<Component>>,
    change: impl Fn(usize, f64) -> f64,
) -> (Setup, IntensityList, Vec<f64>) {
    let list = IntensityList {
        kind: ListKind::Crystal,
        half_wavelength: false,
        domain_scales: false,
        weights: Vec::new(),
        flipping: None,
        observations: Arc::new(observations),
    };
    let numbers = 1..=list.observations.len();
    let term = TermSpec::Intensities(list.clone()).build(std::slice::from_ref(&phase));
    let mut setup = Setup {
        data: Arc::new(Pattern {
            two_theta: numbers.clone().map(|n| n as f64).collect(),
            intensity: numbers.map(|_| 1.0).collect(),
            sigma: None,
        }),
        sampling: Sampling::Point,
        weighting: Some(Weighting::Unit),
        lines: vec![Line::sharp(0.7)],
        radiation: Radiation::Neutron,
        axial: None,
        radius_mm: None,
        shape: None,
        phases: vec![phase],
        background_terms: 0,
        background_parts: Vec::new(),
        background_filter: None,
        background_least: None,
        max_iterations: 1,
        terms: vec![term.unwrap()],
    };
    let experiment = Experiment::from(setup.clone());
    let params = initial_parameters(&experiment).unwrap();
    let found = calculate_all(&experiment, &params).unwrap().remove(0);
    let changed = found.calculated.iter().enumerate();
    Arc::make_mut(&mut setup.data).intensity = changed.map(|(i, v)| change(i, *v)).collect();
    (setup, list, found.calculated)
}

fn exact(phase: Phase, satellites: &[i32]) -> Merged {
    let (setup, list, calculated) = crystal(phase, sphere(satellites), |_, value| value);
    let merged = list.merged(&setup, &calculated).unwrap().remove(0);
    let r = merged.r_internal.unwrap();
    assert!(r < 1.0e-9, "{r:.1e} between those said to be equal");
    let counted: usize = merged.list.iter().map(|own| own.count).sum();
    assert_eq!(counted + merged.nothing, merged.observations);
    merged
}

const TETRAGONAL: [&str; 4] = ["-y,x,z,1", "-x,y,z,-1", "x,y,-z,1", "-x,-y,-z,1"];
const ORTHORHOMBIC: [&str; 3] = ["-x,y,z,1", "x,-y,z,-1", "x,y,-z,-1"];

#[test]
fn the_magnetic_group_and_not_the_space_group_says_what_is_equal() {
    let whole = |hkl: [i32; 3], half: i32| [hkl[0], hkl[1], 2 * hkl[2] + half];
    let laue = |tetragonal: bool, all: &[[i32; 3]]| -> usize {
        let one = |q: &[i32; 3]| {
            let [h, k, l] = q.map(i32::abs);
            let [h, k] = if tetragonal {
                [h.max(k), h.min(k)]
            } else {
                [h, k]
            };
            [h, k, l]
        };
        all.iter().map(one).collect::<BTreeSet<_>>().len()
    };
    let of = |half: i32| -> Vec<[i32; 3]> {
        let all = sphere(&[half]).into_iter();
        all.map(|own| whole(own[0].hkl, half)).collect()
    };
    let satellites = [of(1), of(-1)].concat();

    // With its moment along c a satellite on that axis has nothing.
    let along = exact(phase(HALF, [0.0, 0.0, 3.0], &TETRAGONAL), &[0, 1, -1]);
    let on_axis = satellites.iter().filter(|q| q[..2] == [0, 0]);
    assert_eq!(along.nothing, on_axis.clone().count());
    let kinds = on_axis.map(|q| q[2].abs()).collect::<BTreeSet<_>>().len();
    let nuclear = laue(true, &of(0));
    assert_eq!(along.list.len(), nuclear + laue(true, &satellites) - kinds);

    // Across it the fourfold axis is lost for the satellites, and not for the others.
    let across = exact(phase(HALF, [3.0, 0.0, 0.0], &ORTHORHOMBIC), &[0, 1, -1]);
    assert_eq!(across.nothing, 0);
    assert_eq!(across.list.len(), nuclear + laue(false, &satellites));
    let at = |hkl: [i32; 3]| {
        let own = |own: &&braggfit::engine::Mean| {
            (own.component.hkl, own.component.satellite) == (hkl, 1)
        };
        across.list.iter().find(own).unwrap().calculated
    };
    assert!((at([1, 0, 0]) / at([0, 1, 0]) - 1.0).abs() > 0.1);

    // Of k = 0 they are the main reflections that lose it.
    let uniform = exact(phase([0.0; 3], [3.0, 0.0, 0.0], &ORTHORHOMBIC), &[0]);
    assert_eq!(uniform.list.len(), laue(false, &of(0)));
}

#[test]
fn a_mean_has_the_weights_and_the_scatter_of_its_observations() {
    let one = |hkl| {
        vec![Component {
            hkl,
            satellite: 1,
            ..Component::default()
        }]
    };
    let observations = vec![
        one([1, 0, 0]),
        one([-1, 0, -1]),
        one([0, 1, 0]),
        one([0, 0, 1]),
    ];
    let phase = phase(HALF, [0.0, 0.0, 3.0], &TETRAGONAL);
    let (mut setup, list, calculated) =
        crystal(phase, observations, |i, _| [100.0, 110.0, 80.0, 6.0][i]);
    Arc::make_mut(&mut setup.data).sigma = Some(vec![5.0, 10.0, 5.0, 2.0]);
    let merged = list.merged(&setup, &calculated).unwrap().remove(0);
    let [own] = &merged.list[..] else {
        panic!("{merged:?}")
    };
    assert_eq!((own.count, merged.nothing), (3, 1));
    assert_eq!(merged.nothing_over_sigma, Some(3.0));
    // Weights 4, 1 and 4 over 100.
    let mean = (400.0 + 110.0 + 320.0) / 9.0;
    assert!((own.observed - mean).abs() < 1.0e-9);
    let squares = |of: f64, weight: f64| weight * (of - mean).powi(2) / 100.0;
    let scatter = (squares(100.0, 4.0) + squares(110.0, 1.0) + squares(80.0, 4.0)) / 2.0;
    let esd = (100.0_f64 / 9.0 * scatter).sqrt();
    assert!(
        scatter > 1.0 && (own.esd / esd - 1.0).abs() < 1.0e-9,
        "{own:?}"
    );
    let apart = [100.0, 110.0, 80.0].map(|v: f64| (v - mean).abs());
    let r = apart.iter().sum::<f64>() / 290.0;
    assert!((merged.r_internal.unwrap() - r).abs() < 1.0e-12);
    assert_eq!(own.wave.map(f64::abs), HALF);
}

#[test]
fn what_is_no_single_reflection_is_not_merged() {
    let phase = phase(HALF, [0.0, 0.0, 3.0], &TETRAGONAL);
    let two = sphere(&[1]).chunks(2).map(<[_]>::concat).collect();
    let (setup, list, calculated) = crystal(phase, two, |_, value| value);
    let error = list.merged(&setup, &calculated).unwrap_err().to_string();
    assert!(error.contains("sums of several reflections"), "{error}");
}
