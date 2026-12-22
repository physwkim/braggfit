use std::path::Path;
use std::sync::Arc;

use hrpd_engine::*;
use hrpd_io::Pattern;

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
    let mut operations = centring('R').unwrap();
    operations.push(inversion().unwrap());
    for text in ["-y,x-y,z", "y,x,-z+1/2"] {
        operations.push(parse_operation(text).unwrap());
    }
    let group = space_group(&operations).unwrap();
    written.phases[0].set_space_group(group).unwrap();
    assert_same(
        &calculate(&named, &params).unwrap().calculated,
        &calculate(&written, &params).unwrap().calculated,
    );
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
        0,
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
