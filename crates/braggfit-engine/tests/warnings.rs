use std::path::Path;
use std::sync::Arc;

use braggfit_engine::{
    Amount, Capillary, Control, Line, Listed, Listing, Params, Phase, Radiation, Sampling, Setup,
    State, calculate, initial_parameters, lebail, not_in_lebail, rietveld,
};
use braggfit_io::Pattern;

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
        background_least: None,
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
fn an_axial_span_above_24_fwhm_is_reported() {
    for (span, axial, warnings) in [
        (23.9, Some(AXIAL), 0),
        (24.1, Some(AXIAL), 1),
        (24.1, None, 0),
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
    assert!(not_in_lebail(&setup, &params).unwrap().is_empty());
    setup.phases[0].lebail = true;
    let refused = not_in_lebail(&setup, &params).unwrap();
    assert_eq!(
        refused.into_iter().collect::<Vec<_>>(),
        [("pattern/muR".into(), error)]
    );
}

/// LaB6 at a wavelength that puts 100 at `first`, on a background of nothing.
fn at_low_angle(first: f64, range: [f64; 2], axial: Option<[f64; 2]>) -> (Setup, Params) {
    let (mut setup, mut params) = pattern(1.0, axial);
    let wavelength = 2.0 * params["g/a"].value * (0.5 * first).to_radians().sin();
    setup.lines = vec![Line::sharp(wavelength)];
    let step = 0.002;
    let count = ((range[1] - range[0]) / step) as usize;
    let two_theta: Vec<f64> = (0..count).map(|i| range[0] + step * i as f64).collect();
    let data = Arc::make_mut(&mut setup.data);
    data.intensity = vec![1.0; count];
    data.sigma = Some(vec![1.0; count]);
    data.two_theta = two_theta;
    params.get_mut("pattern/W").unwrap().value = 0.01;
    params.get_mut("pattern/background/0").unwrap().value = 0.0;
    params.get_mut("g/scale").unwrap().value = 1.0;
    (setup, params)
}

#[test]
fn a_slit_higher_than_the_cone_keeps_the_area_of_a_peak() {
    for first in [1.972, 3.23, 3.25] {
        let area = |axial| {
            let (mut setup, mut params) = at_low_angle(first, [0.001, 8.0], axial);
            setup.phases[0].intensities = Some(Listing {
                amount: Amount::Area,
                reflections: vec![Listed {
                    hkl: [1, 0, 0],
                    multiplicity: 6,
                    value: 100.0,
                }],
            });
            params.retain(|name, _| !name.starts_with("g/") || name == "g/a" || name == "g/scale");
            // Narrow enough to have nothing below 0°.
            params.get_mut("pattern/W").unwrap().value = 1.0e-4;
            let calculated = calculate(&setup, &params).unwrap().calculated;
            0.002 * calculated.iter().sum::<f64>()
        };
        for slit in [None, Some([0.02495, 0.03168])] {
            let area = area(slit);
            assert!((area - 100.0).abs() < 0.2, "{first}: {area}");
        }
    }
}

#[test]
fn a_reflection_that_the_shifts_take_off_the_scale_is_told() {
    let (setup, mut params) = at_low_angle(0.7, [0.1, 1.5], None);
    assert!(calculate(&setup, &params).unwrap().warnings.is_empty());
    params.get_mut("pattern/zero").unwrap().value = -0.8;
    let warnings = calculate(&setup, &params).unwrap().warnings;
    assert_eq!(warnings.len(), 1, "{warnings:?}");
    assert!(
        warnings[0].starts_with("g: left out, whole or in part, 1 of the reflections, as the ")
    );
    assert!(warnings[0].ends_with(": 0 0 1"), "{warnings:?}");
}

#[test]
fn a_reflection_beside_the_data_is_told_where_it_gets_no_intensity() {
    let outcome = |from: f64| {
        let (setup, mut params) = at_low_angle(2.0, [from, 3.2], None);
        params.get_mut("pattern/background/0").unwrap().state = State::Free {
            min: None,
            max: None,
        };
        lebail(&setup, &params, &Control::default())
            .unwrap()
            .warnings
    };
    let told = |warnings: &[String]| {
        (warnings.iter()).any(|w| w.contains("they reach into the data") && w.contains(": 0 0 1"))
    };
    assert!(told(&outcome(2.3)));
    assert!(!told(&outcome(2.05)));
    assert!(!told(&outcome(1.95)));
    assert!(!told(&outcome(2.7)));
}
