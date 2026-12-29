use std::path::Path;
use std::sync::Arc;

use braggfit_engine::{
    Control, Line, Params, Phase, Radiation, Sampling, Setup, State, Status, bin_width_of,
    calculate, check_bins, initial_parameters, lebail, rietveld,
};
use braggfit_io::Pattern;

const WIDTH: f64 = 0.010;
/// Points per bin of the pattern that is averaged.
const FINE: usize = 50;
/// Widths of a Mythen pattern: FWHM 0.011° to 0.014° against bins of 0.010°.
const TRUTH: [(&str, f64); 9] = [
    ("g/scale", 1.0e-3),
    ("g/a", 4.1568),
    ("g/B/x", 0.1977),
    ("g/B/uiso", 0.0119),
    ("g/La/uiso", 0.0049),
    ("pattern/W", 1.8e-5),
    ("pattern/X", 0.0009),
    ("pattern/zero", 0.0),
    ("pattern/background/0", 80.0),
];

fn setup(two_theta: Vec<f64>, sampling: Sampling) -> Setup {
    let cif = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/LaB6.cif");
    Setup {
        data: Arc::new(Pattern {
            intensity: vec![1.0; two_theta.len()],
            sigma: Some(vec![1.0; two_theta.len()]),
            two_theta,
        }),
        sampling,
        weighting: None,
        lines: vec![Line::sharp(0.62)],
        radiation: Radiation::XRay { polarization: 1.0 },
        axial: None,
        radius_mm: None,
        shape: None,
        phases: vec![Phase::from_cif("g", &cif).unwrap()],
        background_terms: 1,
        background_parts: Vec::new(),
        background_filter: None,
        background_least: None,
        max_iterations: 100,
        terms: Vec::new(),
    }
}

fn binned() -> (Setup, Params) {
    let bins = (0..6000).map(|i| 7.0 + WIDTH * f64::from(i)).collect();
    let setup = setup(bins, Sampling::Bins { width: WIDTH });
    let mut truth = initial_parameters(&setup).unwrap();
    for (name, value) in TRUTH {
        truth.get_mut(name).unwrap().value = value;
    }
    truth.get_mut("pattern/U").unwrap().value = 5.2e-5;
    truth.get_mut("pattern/V").unwrap().value = -2.2e-5;
    truth.get_mut("pattern/Y").unwrap().value = 0.0045;
    (setup, truth)
}

fn averaged() -> (Setup, Params) {
    let (mut binned, truth) = binned();
    let fine =
        binned.data.two_theta.iter().flat_map(|x| {
            (0..FINE).map(move |i| x + WIDTH * ((i as f64 + 0.5) / FINE as f64 - 0.5))
        });
    let fine = setup(fine.collect(), Sampling::Point);
    let pattern = calculate(&fine, &truth).unwrap().calculated;
    Arc::make_mut(&mut binned.data).intensity = pattern
        .as_chunks::<FINE>()
        .0
        .iter()
        .map(|chunk| chunk.iter().sum::<f64>() / FINE as f64)
        .collect();
    // Counting statistics of about 10⁶ counts in the strongest point.
    Arc::make_mut(&mut binned.data).sigma =
        Some(binned.data.intensity.iter().map(|y| y.sqrt()).collect());
    (binned, truth)
}

fn start(truth: &Params, names: &[&str]) -> Params {
    let mut params = truth.clone();
    for name in names {
        let param = params.get_mut(*name).unwrap();
        param.value += match *name {
            "g/a" => 0.0002,
            "g/B/x" => 0.002,
            "pattern/W" => 1.0e-5,
            "pattern/background/0" => 5.0,
            "g/scale" => 1.0e-4,
            _ => 0.001,
        };
        param.state = State::Free {
            min: None,
            max: None,
        };
    }
    params
}

#[test]
fn rietveld_of_binned_data_recovers_the_structure() {
    let (mut setup, truth) = averaged();
    let start = start(&truth, &TRUTH.map(|(name, _)| name));
    let outcome = rietveld(&setup, &start, &Control::default()).unwrap();
    assert_eq!(outcome.status, Status::Converged);
    let error = |params: &Params, name: &str| (params[name].value - truth[name].value).abs();
    for name in ["g/B/x", "g/B/uiso", "g/La/uiso", "g/a", "pattern/W"] {
        println!("{name} {:.1e}", error(&outcome.params, name));
    }
    assert!(error(&outcome.params, "g/B/x") < 1e-6);
    assert!(error(&outcome.params, "g/B/uiso") < 1e-6);
    assert!(error(&outcome.params, "g/La/uiso") < 1e-6);
    assert!(error(&outcome.params, "g/a") < 1e-7);

    // Taking the same data for a step scan is what the bin average corrects.
    setup.sampling = Sampling::Point;
    let outcome = rietveld(&setup, &start, &Control::default()).unwrap();
    println!("points: {:.1e}", error(&outcome.params, "g/B/x"));
    assert!(error(&outcome.params, "g/B/x") > 1e-4);
}

#[test]
fn lebail_of_binned_data_recovers_the_cell_and_widths() {
    let (setup, truth) = averaged();
    let names = ["g/a", "pattern/W", "pattern/X", "pattern/zero"];
    let start = start(&truth, &names);
    let outcome = lebail(&setup, &start, &Control::default()).unwrap();
    assert_eq!(outcome.status, Status::Converged);
    for (name, tolerance) in names.into_iter().zip([1e-6, 1e-6, 1e-5, 1e-6]) {
        let error = (outcome.params[name].value - truth[name].value).abs();
        println!("{name} {error:.1e}");
        assert!(error < tolerance, "{name}: {error:e}");
    }
}

#[test]
fn bins_must_fit_between_the_points() {
    let (mut setup, truth) = binned();
    for width in [0.0, -WIDTH, f64::NAN, 1.01 * WIDTH] {
        setup.sampling = Sampling::Bins { width };
        assert!(calculate(&setup, &truth).is_err(), "{width}");
    }
}

#[test]
fn bins_narrower_than_every_step_are_told() {
    let (mut setup, truth) = averaged();
    let start = start(&truth, &["pattern/background/0"]);
    let told = |setup: &Setup| -> Vec<String> {
        let outcome = rietveld(setup, &start, &Control::default()).unwrap();
        let about = |text: &String| text.contains("bin width");
        outcome.warnings.into_iter().filter(about).collect()
    };
    assert_eq!(told(&setup), [""; 0]);
    setup.sampling = Sampling::Bins { width: 0.5 * WIDTH };
    let warnings = told(&setup);
    assert_eq!(warnings.len(), 1, "{warnings:?}");
    assert!(warnings[0].contains("0.005000 °") && warnings[0].contains("0.010000 °"));

    // An excluded region.
    setup.sampling = Sampling::Bins { width: WIDTH };
    let data = Arc::make_mut(&mut setup.data);
    data.two_theta.drain(1000..2000);
    data.intensity.drain(1000..2000);
    data.sigma.as_mut().unwrap().drain(1000..2000);
    assert_eq!(told(&setup), [""; 0]);
}

#[test]
fn the_width_to_propose_is_the_least_step() {
    let gap: Vec<f64> = [10.0, 10.01, 10.02, 10.5, 10.51].to_vec();
    assert_eq!(bin_width_of(&gap), Some(0.01));
    assert_eq!(check_bins(&gap, 0.01, "°").unwrap(), None);
    for wrong in [&[][..], &[1.0], &[2.0, 1.0], &[1.0, 1.0]] {
        assert_eq!(bin_width_of(wrong), None);
    }
    let times: Vec<f64> = (0..2000).map(|i| 1000.0 * 1.0004_f64.powi(i)).collect();
    let width = bin_width_of(&times).unwrap();
    assert_eq!(check_bins(&times, width, "µs").unwrap(), None);
    let error = check_bins(&times, 1.1 * width, "µs").unwrap_err();
    assert!(error.to_string().contains("µs apart"), "{error}");
}

#[test]
fn peaks_much_narrower_than_the_bin_are_refused() {
    let (setup, mut truth) = binned();
    truth.get_mut("pattern/W").unwrap().value = 1.0e-6;
    for name in ["pattern/U", "pattern/V", "pattern/X", "pattern/Y"] {
        truth.get_mut(name).unwrap().value = 0.0;
    }
    assert!(calculate(&setup, &truth).is_err());
}
