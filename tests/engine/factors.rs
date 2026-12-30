//! Factors of single reflections, against a texture whose factors a formula gives.

use std::sync::Arc;

use braggfit::engine::*;
use braggfit::io::Pattern;

fn phase() -> Phase {
    let text = "data_g\n_cell_length_a 4\n_cell_length_b 4\n_cell_length_c 6.5\n\
                _cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 90\n\
                _symmetry_space_group_name_H-M 'P 4/m'\nloop_\n_atom_site_label\n\
                _atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n\
                _atom_site_fract_z\n_atom_site_U_iso_or_equiv\nTi1 Ti 0 0 0 0.01\n\
                O1 O 0.2 0.4 0.3 0.01\n";
    Phase::from_cif_text("g", text.into()).unwrap()
}

fn setup(phase: Phase, terms: Vec<Arc<dyn Term>>) -> Setup {
    let two_theta: Vec<f64> = (0..1500).map(|i| 5.0 + 0.04 * f64::from(i)).collect();
    Setup {
        data: Arc::new(Pattern {
            intensity: vec![100.0; two_theta.len()],
            sigma: None,
            two_theta,
        }),
        sampling: Sampling::Point,
        weighting: Some(Weighting::Sqrt),
        lines: vec![Line::sharp(1.5)],
        radiation: Radiation::Neutron,
        axial: None,
        radius_mm: None,
        shape: None,
        phases: vec![phase],
        background_terms: 0,
        background_parts: Vec::new(),
        background_filter: None,
        background_least: None,
        max_iterations: 0,
        terms,
    }
}

fn pattern(setup: &Setup) -> Calculation {
    let mut params = initial_parameters(setup).unwrap();
    for (name, value) in [("g/scale", 1.0), ("pattern/X", 0.0), ("pattern/Y", 0.0)] {
        params.get_mut(name).unwrap().value = value;
    }
    calculate(setup, &params).unwrap()
}

/// March's law for the c axis (Dollase, J. Appl. Cryst. 19 (1986) 267).
fn march([h, k, l]: [i32; 3]) -> f64 {
    const R: f64 = 0.7;
    let [across, along] = [
        f64::from(h * h + k * k) / 16.0,
        f64::from(l * l) / (6.5 * 6.5),
    ];
    let cosine = along / (across + along);
    (R * R * cosine + (1.0 - cosine) / R).powf(-1.5)
}

/// One of the equivalents of every reflection in reach.
fn list() -> Vec<HklFactor> {
    let mut list = Vec::new();
    for h in 0..6 {
        for k in 0..6 {
            for l in 0..9 {
                // k 0 l is equivalent to 0 k l.
                if [h, k, l] == [0; 3] || (h == 0 && k > 0) {
                    continue;
                }
                let hkl = [f64::from(-h), f64::from(k), f64::from(-l)];
                let factor = march([h, k, l]);
                list.push(HklFactor { hkl, value: factor });
            }
        }
    }
    list
}

#[test]
fn factors_from_a_formula_are_as_good_as_the_formula() {
    let phase = phase();
    let texture = March::new(0, &phase, [0, 0, 1], TextureAxis::ScatteringVector, 0.7).unwrap();
    let known = HklFactors::new(0, &phase, &list()).unwrap();
    let bare = pattern(&setup(phase.clone(), Vec::new())).calculated;
    let expected = pattern(&setup(phase.clone(), vec![Arc::new(texture)])).calculated;
    let found = pattern(&setup(phase, vec![Arc::new(known)]));
    let largest = expected.iter().copied().fold(0.0, f64::max);
    let off = |other: &[f64]| {
        let each = expected.iter().zip(other).map(|(a, b)| (a - b).abs());
        each.fold(0.0, f64::max) / largest
    };
    assert!(off(&bare) > 0.1);
    assert!(
        off(&found.calculated) < 1.0e-12,
        "{}",
        off(&found.calculated)
    );
    assert!(found.warnings.iter().all(|w| !w.contains("no factor")));
}

#[test]
fn what_is_not_in_the_list_keeps_its_intensity_and_is_named() {
    let phase = phase();
    let only = [HklFactor {
        hkl: [0.0, 0.0, 1.0],
        value: 0.0,
    }];
    let known = HklFactors::new(0, &phase, &only).unwrap();
    let bare = setup(phase.clone(), Vec::new());
    let [all, found] = [
        pattern(&bare),
        pattern(&setup(phase, vec![Arc::new(known)])),
    ];
    // 0 0 1 is at 13.25°, and the next reflection at 21.6°.
    let at = |angle: f64| ((angle - 5.0) / 0.04).round() as usize;
    assert!(all.calculated[at(13.25)] > 1.0 && found.calculated[at(13.25)] < 1.0e-9);
    assert_eq!(all.calculated[at(20.0)..], found.calculated[at(20.0)..]);
    let warning = found.warnings.iter().find(|w| w.contains("no factor"));
    assert!(warning.unwrap().contains("0 1 0"), "{warning:?}");
}

#[test]
fn what_is_not_in_the_list_can_be_left_out() {
    let phase = phase();
    let only = [HklFactor {
        hkl: [0.0, 0.0, 1.0],
        value: 1.0,
    }];
    let known = HklFactors::new(0, &phase, &only).unwrap();
    let known = known.with_only_listed();
    let [all, found] = [Vec::new(), vec![Arc::new(known) as Arc<dyn Term>]]
        .map(|terms| pattern(&setup(phase.clone(), terms)));
    let at = |angle: f64| ((angle - 5.0) / 0.04).round() as usize;
    assert_eq!(all.calculated[..at(16.0)], found.calculated[..at(16.0)]);
    assert!(found.calculated[at(20.0)..].iter().all(|y| *y < 1.0e-9));
    assert!(!found.warnings.iter().any(|w| w.contains("no factor")));
}

#[test]
fn a_list_of_intensities_has_factors_too() {
    let phase = phase();
    let of = |hkl| {
        vec![Component {
            hkl,
            ..Component::default()
        }]
    };
    let list = TermSpec::Intensities(IntensityList {
        kind: ListKind::Powder,
        half_wavelength: false,
        domain_scales: false,
        weights: Vec::new(),
        flipping: None,
        observations: Arc::new(vec![of([0, 0, 1]), of([1, 0, 0]), of([0, 1, 1])]),
    });
    let factors = [HklFactor {
        hkl: [0.0, 0.0, 1.0],
        value: 0.5,
    }];
    let calculated = |known: Option<HklFactors>| {
        let mut terms = vec![list.build(std::slice::from_ref(&phase)).unwrap()];
        terms.extend(known.map(|own| Arc::new(own) as Arc<dyn Term>));
        let mut setup = setup(phase.clone(), terms);
        setup.data = Arc::new(Pattern {
            two_theta: vec![1.0, 2.0, 3.0],
            intensity: vec![100.0; 3],
            sigma: Some(vec![1.0; 3]),
        });
        let mut params = initial_parameters(&setup).unwrap();
        params.get_mut("g/scale").unwrap().value = 1.0;
        let found = calculate(&setup, &params).unwrap();
        let warned = found.warnings.into_iter().find(|w| w.contains("no factor"));
        (found.calculated, warned)
    };
    let new = || HklFactors::new(0, &phase, &factors).unwrap();
    let (bare, _) = calculated(None);
    let (known, warned) = calculated(Some(new()));
    assert!((known[0] / bare[0] - 0.5).abs() < 1.0e-12);
    assert_eq!(known[1..], bare[1..]);
    let warned = warned.unwrap();
    assert!(
        warned.contains("2 of the") && warned.contains("1 0 0"),
        "{warned}"
    );
    let (only, warned) = calculated(Some(new().with_only_listed()));
    assert_eq!(only[0], known[0]);
    assert!(only[1..].iter().all(|y| *y < 1.0e-100) && warned.is_none());
}

#[test]
fn a_satellite_has_a_factor_of_its_own() {
    let mut phase = phase();
    phase.lebail = true;
    phase.magnetic = Some(Magnetic {
        nuclear: true,
        waves: vec![[0.0, 0.0, 0.31]],
        operations: Vec::new(),
        moments: Moments::Atoms(Vec::new()),
    });
    let factors = [([-1.0, 0.0, -0.31], 0.4), ([0.0, 1.0, 0.0], 2.0)];
    let factors = factors.map(|(hkl, value)| HklFactor { hkl, value });
    let known = HklFactors::new(0, &phase, &factors).unwrap();
    let of = |terms| {
        let setup = setup(phase.clone(), terms);
        let mut params = initial_parameters(&setup).unwrap();
        let scale = params.get_mut("pattern/W").unwrap();
        scale.state = State::Free {
            min: None,
            max: None,
        };
        let mut outcome = lebail(&setup, &params, &Control::default()).unwrap();
        outcome.patterns.remove(0).extracted
    };
    let (bare, found) = (of(Vec::new()), of(vec![Arc::new(known)]));
    let mut changed = Vec::new();
    for (a, b) in bare.iter().zip(&found) {
        assert_eq!(a.hkl, b.hkl);
        let ratio = b.factor / a.factor;
        if (ratio - 1.0).abs() > 1.0e-9 {
            let [h, k, l] = a.hkl.map(f64::abs);
            changed.push((h + k, l, (1.0e6 * ratio).round() / 1.0e6));
        }
    }
    changed.sort_by(|a, b| a.1.total_cmp(&b.1));
    assert_eq!(changed, [(1.0, 0.0, 2.0), (1.0, 0.31, 0.4)]);
}

#[test]
fn a_list_that_cannot_be_right_is_refused() {
    let phase = phase();
    let of = |list: &[([f64; 3], f64)]| {
        let list: Vec<_> = (list.iter())
            .map(|&(hkl, value)| HklFactor { hkl, value })
            .collect();
        HklFactors::new(0, &phase, &list).map(|_| ())
    };
    of(&[([1.0, 0.0, 2.0], 1.0), ([2.0, 0.0, 1.0], 1.0)]).unwrap();
    for (list, reason) in [
        (vec![([1.0, 0.0, 0.0], -0.1)], "below 0"),
        (vec![([0.0; 3], 1.0)], "no reflection"),
        (
            vec![([1.0, 0.0, 2.0], 1.0), ([0.0, -1.0, 2.0], 0.5)],
            "twice",
        ),
    ] {
        let error = of(&list).unwrap_err().to_string();
        assert!(error.contains(reason), "{error}");
    }
}
