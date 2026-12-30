//! Reflections whose terms cancel, by every way the intensity is summed.

use std::sync::Arc;

use braggfit::engine::*;
use braggfit::io::Pattern;

const FIRST: [f64; 3] = [0.137, 0.219, 0.341];
const OBLIQUE: [f64; 6] = [5.0, 6.0, 7.0, 82.0, 97.0, 108.0];

/// Two atoms ½ ½ 0 apart in P 1, so that h + k odd cancels but for rounding.
fn pair(second: f64) -> Phase {
    let [a, b, c, alpha, beta, gamma] = OBLIQUE;
    let [x, y, z] = FIRST;
    let mut phase = Phase::from_cif_text(
        "g",
        format!(
            "data_g\n_cell_length_a {a}\n_cell_length_b {b}\n_cell_length_c {c}\n\
             _cell_angle_alpha {alpha}\n_cell_angle_beta {beta}\n_cell_angle_gamma {gamma}\n\
             _symmetry_space_group_name_H-M 'P 1'\nloop_\n_atom_site_label\n\
             _atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n\
             _atom_site_occupancy\n_atom_site_U_iso_or_equiv\n\
             Pb1 Pb {x} {y} {z} 1 0.01\nPb2 Pb {} {} {z} {second} 0.01\n",
            x + 0.5,
            y + 0.5
        )
        .into(),
    )
    .unwrap();
    phase.lengths = ["Pb1", "Pb2"].map(|l| (l.into(), [9.4, 1.3].into())).into();
    phase
}

fn setup(phase: Phase) -> Setup {
    let two_theta: Vec<f64> = (0..3000).map(|i| 10.0 + 0.02 * f64::from(i)).collect();
    Setup {
        data: Arc::new(Pattern {
            intensity: vec![1.0; two_theta.len()],
            two_theta,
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
        background_terms: 0,
        background_parts: Vec::new(),
        background_filter: None,
        background_least: None,
        max_iterations: 1,
        terms: Vec::new(),
    }
}

fn started(setup: &Setup) -> Params {
    let mut params = initial_parameters(setup).unwrap();
    params.get_mut("pattern/W").unwrap().value = 1.0e-3;
    params.get_mut("pattern/X").unwrap().value = 0.0;
    params
}

/// Against data that are above the calculated curve everywhere, where nothing is calculated too.
fn seen(setup: &mut Setup, params: &Params) -> Observed {
    let calculated = calculate(setup, params).unwrap().calculated;
    Arc::make_mut(&mut setup.data).intensity = calculated.iter().map(|y| 1.1 * y + 5.0).collect();
    observed_intensities(&*setup, params, &[])
        .unwrap()
        .remove(0)
}

fn is_odd(r: &Reflection) -> bool {
    (r.hkl[0] + r.hkl[1]).rem_euclid(2.0) == 1.0
}

/// All that a report says of the intensities.
fn report(found: &Observed) -> String {
    let own = &found.phases[0];
    let (all, phases) = effective_reflections(&found.reflections, 1.0);
    let r = [own.bragg, own.structure_factor, own.nuclear, own.magnetic];
    let r = r.map(|r| r.map(|r| format!("{:.3}", 100.0 * r)));
    format!("{r:?} {all:.1} {phases:.1?}")
}

fn only_odd_are_nothing(phase: Phase) {
    let mut setup = setup(phase);
    let params = started(&setup);
    let found = seen(&mut setup, &params);
    let odd = found.reflections.iter().filter(|r| is_odd(r)).count();
    assert!(odd > 20 && odd < found.reflections.len());
    for r in &found.reflections {
        assert_eq!(r.calculated == 0.0, is_odd(r), "{r:?}");
        assert_eq!(r.squared == Some(0.0), is_odd(r), "{r:?}");
        if is_odd(r) {
            assert!(r.observed.is_none_or(|own| own == 0.0), "{r:?}");
            assert!(r.factor.is_none_or(|own| own == [0.0; 2]), "{r:?}");
        }
    }
}

fn wave() -> Vec<Harmonic> {
    vec![Harmonic {
        cosine: [0.02, -0.011, 0.008],
        sine: [0.006, 0.013, -0.015],
    }]
}

#[test]
fn an_extinct_class_is_nothing_however_it_is_summed() {
    only_odd_are_nothing(pair(1.0));

    let mut shells = pair(1.0);
    let shell = Shell {
        radius: 1.7,
        order: 0,
    };
    shells.shells = ["Pb1", "Pb2"].map(|l| (l.into(), shell.into())).into();
    only_odd_are_nothing(shells);

    let mut modulated = pair(1.0);
    let atom = |site: &str| ModulatedAtom {
        site: site.into(),
        occupancy: Vec::new(),
        position: wave(),
        displacement: Vec::new(),
        crenel: None,
        moment: None,
    };
    modulated.modulated = Some(Modulated {
        operations: Vec::new(),
        wave: [0.0, 0.0, 0.29],
        further_waves: Vec::new(),
        harmonics: Vec::new(),
        satellites: Vec::new(),
        period: Period::Incommensurate { order: 2 },
        atoms: vec![atom("Pb1"), atom("Pb2")],
    });
    only_odd_are_nothing(modulated);

    // The nuclei of an anisotropic pair, each image with an exponent of its own.
    let mut anisotropic = pair(1.0);
    anisotropic.set_anisotropic(|_| true).unwrap();
    only_odd_are_nothing(anisotropic);
}

#[test]
fn a_last_digit_of_a_start_value_leaves_the_report() {
    let mut setup = setup(pair(1.0));
    let params = started(&setup);
    let before = report(&seen(&mut setup, &params));
    for name in ["g/Pb1/x", "g/Pb2/y", "g/Pb1/uiso", "g/a"] {
        for by in [f64::next_up, f64::next_down] {
            let mut params = params.clone();
            let own = params.get_mut(name).unwrap();
            own.value = by(own.value);
            let found = observed_intensities(&setup, &params, &[])
                .unwrap()
                .remove(0);
            assert_eq!(report(&found), before, "{name}");
        }
    }
}

/// A part 1e-6 of the one atom does not cancel: |F|² is 1e-12 of that of an atom.
#[test]
fn a_weak_reflection_still_counts() {
    let count = |second: f64| {
        let mut setup = setup(pair(second));
        let params = started(&setup);
        let found = seen(&mut setup, &params);
        let weak = found.reflections.iter().filter(|r| is_odd(r));
        for r in weak.filter(|_| second < 1.0) {
            let u = -4.0 * std::f64::consts::PI.powi(2) * 0.01 / r.d.powi(2);
            let atom = (9.4_f64.powi(2) + 1.3_f64.powi(2)) * u.exp();
            let share = r.squared.unwrap() / atom / (1.0 - second).powi(2);
            assert!((share - 1.0).abs() < 1.0e-6, "{r:?} {share}");
            let observed = r.squared_observed().filter(|_| r.measured > 0.9);
            assert!(observed.is_none_or(|own| own > r.squared.unwrap()));
        }
        effective_reflections(&found.reflections, 0.1).0
    };
    let (extinct, weak) = (count(1.0), count(1.0 - 1.0e-6));
    assert!(weak > 1.5 * extinct, "{weak} {extinct}");
}

/// Two equal moments and their image ½ ½ 0 away.
fn magnetic(real: [f64; 3], opposite: f64) -> Phase {
    let mut phase = pair(1.0);
    let atom = |site: &str, sign: f64| MagneticAtom {
        name: format!("m{site}"),
        site: site.into(),
        image: "x,y,z".into(),
        form_factor: MagneticFormFactor::from(vec![RadialTerm {
            weight: 1.0,
            order: 0,
            gaussians: [[1.0, 11.0], [0.0; 2], [0.0; 2]],
            constant: 0.0,
        }]),
        multipoles: Vec::new(),
        moments: vec![FourierMoment {
            real: real.map(|m| sign * m),
            imaginary: [0.0; 3],
        }],
        form: MomentForm::Components,
    };
    phase.magnetic = Some(Magnetic {
        nuclear: true,
        waves: vec![[0.0; 3]],
        operations: Vec::new(),
        moments: Moments::Atoms(vec![atom("Pb1", 1.0), atom("Pb2", opposite)]),
    });
    phase
}

/// The direction of c* in components along unit vectors parallel to a, b and c.
fn along_c_star(size: f64) -> [f64; 3] {
    let [.., alpha, beta, gamma] = OBLIQUE.map(|v| v.to_radians().cos());
    // The third column of the inverse of the matrix of the cosines.
    let own = [
        alpha * gamma - beta,
        beta * gamma - alpha,
        1.0 - gamma * gamma,
    ];
    own.map(|m| size * m)
}

#[test]
fn moments_along_the_scattering_vector_are_nothing_in_an_oblique_cell() {
    let mut setup = setup(magnetic(along_c_star(5.0), 1.0));
    let params = started(&setup);
    let found = seen(&mut setup, &params);
    let of = |r: &&Reflection| r.magnetic;
    let all: Vec<_> = found.reflections.iter().filter(of).collect();
    let mut along = 0;
    for r in all {
        let is_along = r.hkl[0] == 0.0 && r.hkl[1] == 0.0;
        along += usize::from(is_along);
        assert_eq!(r.calculated == 0.0, is_along || is_odd(r), "{r:?}");
    }
    assert!(along >= 3, "{along}");

    // A tilt of 1e-6 leaves a part across.
    let mut tilted = along_c_star(5.0);
    tilted[0] += 5.0e-6;
    let mut setup = self::setup(magnetic(tilted, 1.0));
    let params = started(&setup);
    let found = seen(&mut setup, &params);
    let weak = |r: &&Reflection| r.magnetic && r.hkl[0] == 0.0 && r.hkl[1] == 0.0;
    assert!(
        found
            .reflections
            .iter()
            .filter(weak)
            .all(|r| r.calculated > 0.0)
    );
}

#[test]
fn a_ratio_of_nothing_to_nothing_is_refused() {
    let ratio = |hkl: [i32; 3], opposite: f64| {
        let mut setup = setup(magnetic([1.2, -0.7, 2.1], opposite));
        setup.data = Arc::new(Pattern {
            two_theta: vec![1.0, 2.0],
            intensity: vec![1.0; 2],
            sigma: None,
        });
        let list = TermSpec::Intensities(IntensityList {
            kind: ListKind::Crystal,
            half_wavelength: false,
            domain_scales: false,
            weights: Vec::new(),
            flipping: Some(Flipping {
                field: [1.0, -2.0, 1.0],
                polarization: 0.93,
                flipper: 0.96,
                listed_nuclei: false,
                twin_fields: Vec::new(),
                angle: None,
            }),
            observations: Arc::new(
                [hkl, [1, 1, 2]]
                    .map(|hkl| {
                        vec![Component {
                            hkl,
                            ..Component::default()
                        }]
                    })
                    .into(),
            ),
        });
        setup.terms = vec![list.build(&setup.phases).unwrap()];
        let params = initial_parameters(&setup)?;
        calculate(&setup, &params).map(|own| own.calculated[0])
    };
    let error = ratio([1, 0, 2], 1.0).unwrap_err().to_string();
    assert!(
        error.contains("ratio 1 is over an intensity of zero"),
        "{error}"
    );
    assert!(ratio([1, 1, 2], 1.0).unwrap() > 0.0);
    // Moments that are opposite add up there without the nuclei, and both states alike.
    assert!((ratio([1, 0, 2], -1.0).unwrap() - 1.0).abs() < 1.0e-12);
}
