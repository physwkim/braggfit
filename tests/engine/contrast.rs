use std::sync::Arc;

use braggfit::engine::*;
use braggfit::io::Pattern;

const CIF: &str = "data_a\n_cell_length_a 4\n_cell_length_b 4\n_cell_length_c 4\n\
                   _cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 90\n\
                   _symmetry_space_group_name_H-M 'P m -3 m'\nloop_\n_atom_site_label\n\
                   _atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n\
                   _atom_site_fract_z\n_atom_site_occupancy\n_atom_site_U_iso_or_equiv\n\
                   Fe1 Fe 0 0 0 1 0\nO1 O 0.5 0.5 0.5 1 0\n";
const NEAR: f64 = 1.75;
const FAR: f64 = 0.9;
/// 1/d, between 321 and 400.
const END: f64 = 0.97;
/// Of the atom with resonance and of the other, at every angle.
const F0: [f64; 2] = [20.0, 10.0];

/// Both over the same 1/d. The widths are those of a small size, the same in 1/d for both.
fn experiment(near: [f64; 2], far: [f64; 2]) -> (Experiment, Params) {
    let member = |name: &str, wavelength: f64, pair: [f64; 2], polarization: f64| {
        let mut phase = Phase::from_cif_text("p", CIF.into()).unwrap();
        phase.anomalous.sites = [("Fe1".to_owned(), vec![pair])].into();
        phase.form_factors = ["Fe1", "O1"]
            .into_iter()
            .zip(F0)
            .map(|(label, constant)| {
                let terms = Vec::new();
                (label.to_owned(), FormFactor::Gaussians { terms, constant })
            })
            .collect();
        let end = 2.0 * (0.5 * END * wavelength).asin().to_degrees();
        let step = 0.01 * wavelength / NEAR;
        let two_theta: Vec<f64> = (1500..)
            .map(|i| f64::from(i) * step)
            .take_while(|angle| *angle < end)
            .collect();
        Member {
            name: name.into(),
            weight: 1.0,
            setup: Setup {
                data: Arc::new(Pattern {
                    intensity: vec![1.0; two_theta.len()],
                    two_theta,
                    sigma: None,
                }),
                sampling: Sampling::Point,
                weighting: Some(Weighting::Unit),
                lines: vec![Line::sharp(wavelength)],
                radiation: Radiation::XRay { polarization },
                axial: None,
                radius_mm: Some(200.0),
                shape: None,
                phases: vec![phase],
                background_terms: 1,
                background_parts: Vec::new(),
                background_filter: None,
                background_least: None,
                max_iterations: 1,
                terms: Vec::new(),
            },
        }
    };
    let experiment = Experiment {
        patterns: vec![
            member("far", FAR, far, 0.95),
            member("near", NEAR, near, 0.5),
        ],
        restraints: Vec::new(),
        restraints_by_chi2: false,
        bodies: Vec::new(),
    };
    let mut params = initial_parameters(&experiment).unwrap();
    for (name, wavelength, scale, zero, shift, background) in [
        ("far", FAR, 3.0, 0.02, 0.0, 40.0),
        ("near", NEAR, 1.0, -0.03, 0.1, 90.0),
    ] {
        for (own, value) in [
            ("p/scale", scale),
            ("zero", zero),
            ("displacement", shift),
            ("background/0", background),
            ("U", 0.0),
            ("V", 0.0),
            ("W", 1.0e-8),
            ("X", 0.1 * wavelength),
            ("Y", 0.0),
        ] {
            params.get_mut(&format!("{name}/{own}")).unwrap().value = value;
        }
    }
    (experiment, params)
}

/// |F|² of a reflection whose h + k + l is even or odd.
fn squared([real, imaginary]: [f64; 2], is_even: bool) -> f64 {
    let other = if is_even { F0[1] } else { -F0[1] };
    (F0[0] + real + other).powi(2) + imaginary.powi(2)
}

fn nearest(axis: &[f64], s: f64) -> usize {
    let apart = |i: &usize| (axis[*i] - s).abs();
    let places = 0..axis.len();
    places.min_by(|a, b| apart(a).total_cmp(&apart(b))).unwrap()
}

const PLAIN: [f64; 2] = [-2.0, 1.0];
const EDGE: [f64; 2] = [-8.0, 4.0];

#[test]
fn without_resonance_nothing_is_left_of_two_wavelengths() {
    let (experiment, params) = experiment(PLAIN, PLAIN);
    let found = contrast(&experiment, &params, "near", "far").unwrap();
    assert_eq!(found.without, found.calculated);
    assert!(found.warnings[0].contains("f″ in near are those in far"));
    let compared = found.reduced.iter().flatten().count();
    assert!(compared + 20 > found.two_theta.len());
    let highest = (0..found.reduced.len()).flat_map(|i| around(&found, i));
    let floor = 1.0e-5 * highest.fold(0.0, f64::max);
    for (i, own) in found.reduced.iter().enumerate() {
        let left = own.map_or(0.0, |own| own.calculated.abs());
        let largest = around(&found, i).fold(0.0, f64::max);
        assert!(left < 0.01 * largest + floor, "{i}: {left} {largest}");
    }
}

/// The pattern itself in the unit of the differences, from 0.02 Å⁻¹ on both sides of a point.
fn around(found: &Contrast, i: usize) -> impl Iterator<Item = f64> {
    let near = found.inverse_spacing[i] - 0.02..found.inverse_spacing[i] + 0.02;
    let points = found.inverse_spacing.iter().zip(&found.calculated);
    let points = points.filter(move |(s, _)| near.contains(*s));
    points.map(|(s, y)| {
        let theta = (0.5 * s * NEAR).asin();
        let polarization = 0.5 + 0.5 * (2.0 * theta).cos().powi(2);
        let per_angle = polarization / (theta.sin().powi(2) * theta.cos());
        found.scales[1] * (y - 90.0) / (per_angle * theta.cos() / NEAR)
    })
}

/// Multiplicities of the primitive cubic lattice by h² + k² + l².
const POWDER: [(u32, f64); 13] = [
    (1, 6.0),
    (2, 12.0),
    (3, 8.0),
    (4, 6.0),
    (5, 24.0),
    (6, 24.0),
    (8, 12.0),
    (9, 30.0),
    (10, 24.0),
    (11, 24.0),
    (12, 8.0),
    (13, 24.0),
    (14, 48.0),
];

#[test]
fn the_differences_are_those_of_the_structure_factors() {
    let (experiment, params) = experiment(EDGE, PLAIN);
    let found = contrast(&experiment, &params, "near", "far").unwrap();
    let places = POWDER.map(|(n, _)| nearest(&found.inverse_spacing, f64::from(n).sqrt() / 4.0));
    let sum = |pair: [f64; 2]| -> f64 {
        let parts = POWDER.iter();
        parts.map(|(n, m)| m * squared(pair, n % 2 == 0)).sum()
    };
    let scale = sum(PLAIN) / sum(EDGE);
    // All peaks have one width in 1/d, so that one number takes |F|² to a height.
    let height = |i: usize| around(&found, i).fold(0.0, f64::max);
    let unit = height(places[1]) / (scale * 12.0 * squared(EDGE, true));
    for ((n, multiplicity), i) in POWDER.into_iter().zip(places) {
        let is_even = n % 2 == 0;
        let ratio = (found.without[i] - 90.0) / (found.calculated[i] - 90.0);
        let expected = squared(PLAIN, is_even) / squared(EDGE, is_even);
        // Tails of the strong neighbours lie under the weak peaks.
        assert!(
            (ratio / expected - 1.0).abs() < 0.03,
            "{n}: {ratio} {expected}"
        );

        let part = scale * squared(EDGE, is_even) - squared(PLAIN, is_even);
        let expected = unit * multiplicity * part;
        let calculated = found.reduced[i].unwrap().calculated;
        println!("{n}: {calculated} {expected} of {}", height(i));
        assert!((calculated - expected).abs() < 0.03 * height(i));
    }
}

#[test]
fn the_esds_are_those_of_the_counts() {
    let (mut experiment, params) = experiment(EDGE, PLAIN);
    let mut state = 7_u64;
    let mut uniform = || {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963);
        ((state >> 11) as f64 + 0.5) / (1_u64 << 53) as f64
    };
    let calculated = calculate_all(&experiment, &params).unwrap();
    for (member, done) in experiment.patterns.iter_mut().zip(calculated) {
        let sigma: Vec<f64> = done.calculated.iter().map(|y| y.sqrt()).collect();
        let noisy = done.calculated.iter().zip(&sigma).map(|(y, sigma)| {
            let radius = (-2.0 * uniform().ln()).sqrt();
            y + sigma * radius * (std::f64::consts::TAU * uniform()).cos()
        });
        member.setup.data = Arc::new(Pattern {
            two_theta: member.setup.data.two_theta.clone(),
            intensity: noisy.collect(),
            sigma: Some(sigma),
        });
    }
    let found = contrast(&experiment, &params, "near", "far").unwrap();
    let points = found.reduced.iter().flatten();
    let pulls = points.map(|own| (own.observed - own.calculated) / own.sigma.unwrap());
    let squares: Vec<f64> = pulls.map(|pull| pull * pull).collect();
    let mean = squares.iter().sum::<f64>() / squares.len() as f64;
    println!("{mean} of {}", squares.len());
    assert!((mean - 1.0).abs() < 0.06, "{mean}");
}

#[test]
fn a_gap_in_the_other_pattern_has_no_difference() {
    let (mut experiment, params) = experiment(EDGE, PLAIN);
    let data = Arc::make_mut(&mut experiment.patterns[0].setup.data);
    let kept = data.two_theta.iter().filter(|x| !(20.0..25.0).contains(*x));
    data.two_theta = kept.copied().collect();
    data.intensity = vec![1.0; data.two_theta.len()];
    let found = contrast(&experiment, &params, "near", "far").unwrap();
    for (s, own) in found.inverse_spacing.iter().zip(&found.reduced) {
        let angle = 2.0 * (0.5 * s * FAR).asin().to_degrees();
        let is_away = !(19.9..25.1).contains(&angle);
        if is_away && *s > 0.16 && *s < 0.965 {
            assert!(own.is_some(), "{angle}");
        }
        if (20.05..24.95).contains(&angle) {
            assert!(own.is_none(), "{angle}");
        }
    }

    let refused = |experiment: &Experiment, near, far| {
        let params = initial_parameters(experiment).unwrap();
        let refused = contrast(experiment, &params, near, far).unwrap_err();
        refused.to_string()
    };
    assert!(refused(&experiment, "near", "near").contains("name a second pattern"));
    assert!(refused(&experiment, "near", "third").contains("no pattern third"));
    experiment.patterns[0].setup.radiation = Radiation::Neutron;
    assert!(refused(&experiment, "near", "far").contains("far is no X-ray pattern"));
}
