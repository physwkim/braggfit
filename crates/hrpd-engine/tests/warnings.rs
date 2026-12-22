use std::path::Path;
use std::sync::Arc;

use hrpd_engine::{
    Capillary, Control, Line, Params, Phase, Radiation, Sampling, Setup, State, calculate,
    initial_parameters, lebail, rietveld,
};
use hrpd_io::Pattern;

const WAVELENGTH: f64 = 0.62;
const AXIAL: [f64; 2] = [0.002, 0.004];

/// LaB6 100 and 110 with the first line `span` FWHM long.
fn pattern(span: f64, axial: Option<[f64; 2]>) -> (Setup, Params) {
    let cif = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/LaB6.cif");
    let two_theta: Vec<f64> = (0..2500).map(|i| 8.0 + 0.002 * f64::from(i)).collect();
    let mut setup = Setup {
        data: Arc::new(Pattern {
            intensity: vec![1.0; two_theta.len()],
            sigma: Some(vec![1.0; two_theta.len()]),
            two_theta,
        }),
        sampling: Sampling::Point,
        weighting: None,
        lines: vec![Line::sharp(WAVELENGTH)],
        radiation: Radiation::XRay { polarization: 1.0 },
        axial,
        radius_mm: None,
        shape: None,
        phases: vec![Phase::from_cif("g", &cif).unwrap()],
        background_terms: 1,
        background_parts: Vec::new(),
        background_filter: None,
        max_iterations: 50,
        terms: Vec::new(),
    };
    let mut params = initial_parameters(&setup).unwrap();
    let first = 2.0 * (WAVELENGTH / (2.0 * params["g/a"].value)).asin();
    let end = (first.cos() * 1f64.hypot(AXIAL[0] + AXIAL[1])).acos();
    let fwhm = (first - end).to_degrees() / span;
    params.get_mut("pattern/W").unwrap().value = fwhm * fwhm / (8.0 * std::f64::consts::LN_2);
    params.get_mut("pattern/X").unwrap().value = 0.0;
    params.get_mut("pattern/background/0").unwrap().value = 100.0;
    Arc::make_mut(&mut setup.data).intensity = calculate(&setup, &params).unwrap().calculated;
    params.get_mut("pattern/background/0").unwrap().state = State::Free {
        min: None,
        max: None,
    };
    (setup, params)
}

#[test]
fn an_axial_span_above_14_fwhm_is_reported() {
    for (span, axial, warnings) in [
        (13.9, Some(AXIAL), 0),
        (14.1, Some(AXIAL), 1),
        (14.1, None, 0),
    ] {
        let (setup, params) = pattern(span, axial);
        for refine in [rietveld, lebail] {
            let outcome = refine(&setup, &params, &Control::default()).unwrap();
            assert_eq!(outcome.warnings.len(), warnings, "{:?}", outcome.warnings);
        }
    }
}

#[test]
fn intensities_held_at_zero_are_reported() {
    let (mut setup, params) = pattern(1.0, None);
    let data = Arc::make_mut(&mut setup.data);
    let points = data.two_theta.iter().zip(&mut data.intensity);
    for (x, y) in points {
        if *x > 10.0 {
            *y = 100.0 - f64::from((x - 12.12).abs() < 0.1);
        }
    }
    let outcome = lebail(&setup, &params, &Control::default()).unwrap();
    println!("{:?}", outcome.warnings);
    assert_eq!(outcome.warnings.len(), 1);
    assert!(outcome.warnings[0].starts_with("1 of 2 "));
}

#[test]
fn refining_the_absorption_is_cautioned_and_refused_without_a_structure() {
    let (mut setup, mut params) = pattern(5.0, None);
    setup.terms = vec![Arc::new(Capillary::new(1.0))];
    params.extend(
        (initial_parameters(&setup).unwrap().into_iter()).filter(|(name, _)| name == "pattern/muR"),
    );
    let cautioned = |params: &Params| {
        let outcome = rietveld(&setup, params, &Control::default()).unwrap();
        (outcome.warnings.iter()).any(|w| w.starts_with("pattern/muR is refined"))
    };
    assert!(!cautioned(&params));
    params.get_mut("pattern/muR").unwrap().state = State::Free {
        min: None,
        max: None,
    };
    assert!(cautioned(&params));
    let error = lebail(&setup, &params, &Control::default()).unwrap_err();
    let error = error.to_string();
    assert!(
        error.starts_with("pattern/muR is not a Le Bail parameter: it changes only"),
        "{error}"
    );
}
