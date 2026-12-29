#[path = "../../braggfit-io/tests/support/scratch.rs"]
mod scratch;

use std::path::Path;
use std::sync::Arc;

use braggfit_engine::*;
use braggfit_io::Pattern;

fn setup(file: &str) -> Setup {
    let two_theta: Vec<f64> = (0..3000).map(|i| 15.0 + 0.02 * f64::from(i)).collect();
    let cif = Path::new(env!("CARGO_MANIFEST_DIR")).join(format!("tests/data/{file}.cif"));
    Setup {
        data: Arc::new(Pattern {
            intensity: vec![1.0; two_theta.len()],
            two_theta,
            sigma: None,
        }),
        sampling: Sampling::Point,
        weighting: Some(Weighting::Sqrt),
        lines: vec![Line::sharp(1.2)],
        radiation: Radiation::XRay { polarization: 0.5 },
        axial: None,
        radius_mm: None,
        phases: vec![Phase::from_cif("g", &cif).unwrap()],
        shape: None,
        background_terms: 1,
        background_parts: Vec::new(),
        background_filter: None,
        background_least: None,
        max_iterations: 50,
        terms: Vec::new(),
    }
}

fn params(setup: &Setup, values: &[(&str, f64)]) -> Params {
    let mut params = initial_parameters(setup).unwrap();
    for (name, value) in values {
        params.get_mut(*name).expect(name).value = *value;
    }
    params
}

const PROFILE: [(&str, f64); 3] = [
    ("g/scale", 1.0e-4),
    ("pattern/W", 0.004),
    ("pattern/background/0", 3.0),
];

fn assert_same(a: &[f64], b: &[f64]) {
    let top = a.iter().copied().fold(0.0, f64::max);
    assert!(top > 10.0, "{top}");
    for (a, b) in a.iter().zip(b) {
        assert!((a - b).abs() < 1.0e-9 * top, "{a} {b}");
    }
}

#[test]
fn written_operations_give_the_pattern_of_the_symbol() {
    let named = setup("corundum");
    let params = params(&named, &PROFILE);
    let mut written = named.clone();
    let operations = ["R", "-x,-y,-z", "-y,x-y,z", "y,x,-z+1/2"].map(String::from);
    written.phases[0].set_symmetry(&operations).unwrap();
    assert_same(
        &calculate(&named, &params).unwrap().calculated,
        &calculate(&written, &params).unwrap().calculated,
    );
}

/// One orthorhombic crystal on the axes of its centred cell and on those of a primitive one.
#[test]
fn a_primitive_cell_gives_the_pattern_of_the_centred_one() {
    let named = setup("general");
    let site = [0.15, 0.22, 0.31];
    // A cell of half the size has half the structure factor.
    let on =
        |scale: f64, centring: &str, operations: &[&str], cell: [f64; 6], positions: [f64; 3]| {
            let [a, b, c, alpha, beta, gamma] = cell;
            let [x, y, z] = positions;
            let cif = format!(
                "data_g\n_cell_length_a {a}\n_cell_length_b {b}\n_cell_length_c {c}\n\
             _cell_angle_alpha {alpha}\n_cell_angle_beta {beta}\n_cell_angle_gamma {gamma}\n\
             _symmetry_space_group_name_H-M 'P 1'\nloop_\n_atom_site_label\n\
             _atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n\
             _atom_site_fract_z\n_atom_site_U_iso_or_equiv\nPb1 Pb {x} {y} {z} 0.01\n"
            );
            let mut setup = named.clone();
            setup.phases = vec![Phase::from_cif_text("g", cif.into()).unwrap()];
            let operations = [centring].into_iter().chain(operations.iter().copied());
            let operations: Vec<String> = operations.map(String::from).collect();
            setup.phases[0].set_symmetry(&operations).unwrap();
            let mut params = params(&setup, &PROFILE);
            params.get_mut("g/scale").unwrap().value *= scale;
            calculate(&setup, &params).unwrap().calculated
        };
    let mirrors = ["-x,y,z", "x,-y,z", "x,y,-z"];
    let edges = [6.0, 7.0, 8.0, 90.0, 90.0, 90.0];
    let angle = |cos: f64| cos.acos().to_degrees();
    let [x, y, z] = site;

    let centred = on(1.0, "C", &mirrors, edges, site);
    let half = 85.0_f64.sqrt() / 2.0;
    let cell = [half, half, 8.0, 90.0, 90.0, angle(-13.0 / 85.0)];
    let primitive = on(
        4.0,
        "P",
        &["-y,-x,z", "y,x,z", "x,y,-z"],
        cell,
        [x - y, x + y, z],
    );
    assert_same(&centred, &primitive);

    let centred = on(1.0, "I", &mirrors, edges, site);
    let half = 149.0_f64.sqrt() / 2.0;
    let angles = [36.0, 49.0, 64.0].map(|own| angle((2.0 * own - 149.0) / 149.0));
    let cell = [half, half, half, angles[0], angles[1], angles[2]];
    let operations = ["x,x-z,x-y", "y-z,y,y-x", "z-y,z-x,z"];
    let primitive = on(4.0, "P", &operations, cell, [y + z, x + z, x + y]);
    assert_same(&centred, &primitive);
}

#[test]
fn a_body_puts_its_atoms_where_they_were() {
    let setup = setup("general");
    let mut params = params(&setup, &PROFILE);
    let before = calculate(&setup, &params).unwrap().calculated;
    let labels: Vec<String> = setup.phases[0]
        .sites()
        .into_iter()
        .map(|site| site.label)
        .collect();
    let labels: Vec<&str> = labels.iter().map(String::as_str).collect();
    let body = Body::from_atoms(
        "body",
        &setup.phases[0],
        &labels,
        [0.05, 0.07, 0.03],
        [labels[0], labels[1]],
    )
    .unwrap();
    let mut own = params.clone();
    for parameter in body.parameters(&setup.phases).unwrap() {
        let param = Param {
            value: parameter.default,
            state: State::Fixed,
        };
        own.insert(parameter.name, param);
    }
    let placed = body.place(&setup.phases, &own).unwrap();
    assert!(placed.atoms.len() >= 3 * labels.len());
    for (name, estimate) in placed.atoms {
        params.get_mut(&name).expect(&name).value = estimate.value;
    }
    assert_same(&before, &calculate(&setup, &params).unwrap().calculated);
}

/// Poisson deviates (Knuth) from a fixed xorshift64* sequence.
fn count(state: &mut u64, mean: f64) -> f64 {
    let mut product = 1.0;
    let mut count = -1.0;
    while product > (-mean).exp() {
        *state ^= *state >> 12;
        *state ^= *state << 25;
        *state ^= *state >> 27;
        let bits = state.wrapping_mul(0x2545_F491_4F6C_DD1D) >> 11;
        product *= (bits as f64 + 0.5) / (1u64 << 53) as f64;
        count += 1.0;
    }
    count
}

/// Few counts: √y as σ prefers the low points, the likelihood does not.
#[test]
fn a_refinement_reaches_the_maximum_of_the_likelihood() {
    let mut setup = setup("corundum");
    let truth = params(&setup, &PROFILE);
    let exact = calculate(&setup, &truth).unwrap().calculated;
    assert!(exact.iter().all(|c| *c < 600.0));
    let mut state = 20;
    let observed: Vec<f64> = exact.iter().map(|c| count(&mut state, *c)).collect();
    let mut start = truth.clone();
    for name in ["g/scale", "pattern/background/0"] {
        start.get_mut(name).unwrap().state = State::Free {
            min: Some(0.0),
            max: None,
        };
    }
    let counts = Counts::new(&observed, None).unwrap();
    let data = setup.data.clone();
    let first: Vec<f64> = observed.iter().map(|y| y.max(1.0).sqrt()).collect();
    let mut plain = None;
    let found = counts
        .maximize(&first, |sigma| {
            setup.data = Arc::new(Pattern {
                intensity: observed.clone(),
                sigma: Some(sigma.to_vec()),
                ..(*data).clone()
            });
            let outcome = rietveld(&setup, &start, &Control::default())?;
            let calculated = outcome.patterns[0].calculated.clone();
            plain.get_or_insert(outcome.clone());
            Ok((outcome, calculated))
        })
        .unwrap();
    assert!(found.settled);
    let total: f64 = observed.iter().sum();
    let ratio = |outcome: &Outcome| outcome.patterns[0].calculated.iter().sum::<f64>() / total;
    assert!((ratio(&found.fit) - 1.0).abs() < 1.0e-5);
    assert!(ratio(&plain.unwrap()) < 0.95);
    for value in &found.fit.values {
        let truth = truth[&value.name].value;
        let Some(esd) = value.esd else { continue };
        assert!((value.value - truth).abs() < 4.0 * esd, "{value:?}");
    }
}

/// The fit is the one that has the σ of its own result as fixed weights.
#[test]
fn shelx_weights_of_a_pattern_are_those_of_the_result() {
    let mut own = setup("corundum");
    let mut start = params(&own, &PROFILE);
    let exact = calculate(&own, &start).unwrap().calculated;
    let mut state = 7;
    let observed: Vec<f64> = exact.iter().map(|c| count(&mut state, *c)).collect();
    for name in ["g/scale", "pattern/background/0"] {
        start.get_mut(name).unwrap().state = State::Free {
            min: Some(0.0),
            max: None,
        };
    }
    let own_sigma: Vec<f64> = observed.iter().map(|y| y.max(1.0).sqrt()).collect();
    for sigma in [None, Some(own_sigma.clone())] {
        own.data = Arc::new(Pattern {
            intensity: observed.clone(),
            sigma,
            ..(*own.data).clone()
        });
        own.weighting = Some(Weighting::Shelx {
            a: 0.1,
            b: 0.5,
            c: 0.0,
            d: 2.0,
            e: 0.0,
            f: 1.0 / 3.0,
        });
        let followed = rietveld(&own, &start, &Control::default()).unwrap();
        assert_eq!(followed.status, Status::Converged);
        let calculated = &followed.patterns[0].calculated;
        let sigma = (observed.iter().zip(calculated).zip(&own_sigma)).map(|((y, c), sigma)| {
            let p = (y + 2.0 * c) / 3.0;
            (sigma * sigma + 0.01 * p * p + 0.5 * p + 2.0).sqrt()
        });
        let mut fixed = own.clone();
        fixed.weighting = None;
        Arc::make_mut(&mut fixed.data).sigma = Some(sigma.collect());
        let again = rietveld(&fixed, &start, &Control::default()).unwrap();
        for (one, other) in followed.values.iter().zip(&again.values) {
            let off = (one.value - other.value).abs();
            assert!(off < 1.0e-3 * other.esd.unwrap_or(1.0), "{one:?} {other:?}");
        }
    }
}

#[test]
fn a_cif_in_another_code_than_utf_8_is_read() {
    let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/general.cif");
    let mut text = b"# by H. M\xfcller\n".to_vec();
    text.extend(std::fs::read(&data).unwrap());
    let file = scratch::folder().join("latin.cif");
    std::fs::write(&file, text).unwrap();
    let [latin, plain] = [&file, &data].map(|path| {
        let sites = Phase::from_cif("g", path).unwrap().sites();
        format!("{sites:?}")
    });
    assert_eq!(latin, plain);
}
