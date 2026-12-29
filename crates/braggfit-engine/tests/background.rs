use std::path::Path;
use std::sync::Arc;

use braggfit_engine::{
    Background, Control, Debye, HeldBackground, Hump, Humps, Interpolation, Inverse, Line,
    Measured, Param, Params, Phase, Points, Radiation, Sampling, Setup, Sides, State, Status,
    calculate, initial_parameters, rietveld,
};
use braggfit_io::Pattern;

/// The highest peak has 3000 counts.
const SCALE: f64 = 1.0e-4;
const FREE: State = State::Free {
    min: None,
    max: None,
};

fn setup(parts: Vec<Arc<dyn Background>>, filter: Option<usize>) -> Setup {
    let cif = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/LaB6.cif");
    let two_theta: Vec<f64> = (0..4000).map(|i| 8.0 + 0.01 * f64::from(i)).collect();
    Setup {
        data: Arc::new(Pattern {
            intensity: vec![100.0; two_theta.len()],
            sigma: Some(vec![1.0; two_theta.len()]),
            two_theta,
        }),
        sampling: Sampling::Point,
        weighting: None,
        lines: vec![Line::sharp(0.62)],
        radiation: Radiation::XRay { polarization: 1.0 },
        axial: None,
        radius_mm: None,
        shape: None,
        phases: vec![Phase::from_cif("g", &cif).unwrap()],
        background_terms: 1,
        background_parts: parts,
        background_filter: filter,
        background_least: None,
        max_iterations: 50,
        terms: Vec::new(),
    }
}

fn file(two_theta: impl Iterator<Item = f64>) -> Arc<dyn Background> {
    let two_theta: Vec<f64> = two_theta.collect();
    Arc::new(
        Measured::new(Pattern {
            intensity: two_theta.iter().map(|x| 40.0 * (0.1 * x).cos()).collect(),
            two_theta,
            sigma: None,
        })
        .unwrap(),
    )
}

fn measure(setup: &mut Setup, truth: &Params) {
    let calculated = calculate(setup, truth).unwrap().calculated;
    Arc::make_mut(&mut setup.data).intensity = calculated;
}

#[test]
fn every_part_of_a_background_is_found_again() {
    let points: Vec<[f64; 2]> = (0..5).map(|i| [8.0 + 10.0 * f64::from(i), 0.0]).collect();
    let mut setup = setup(
        vec![
            Arc::new(Points::new(&points, Interpolation::Spline).unwrap()),
            Arc::new(Debye::new(0.62, &[3.0]).unwrap()),
            file((0..100).map(|i| 0.5 * f64::from(i))),
        ],
        None,
    );
    let mut truth = initial_parameters(&setup).unwrap();
    for (name, value) in [
        ("g/scale", SCALE),
        ("pattern/background/0", 0.0),
        ("pattern/background/point1", 300.0),
        ("pattern/background/point2", 200.0),
        ("pattern/background/point3", 150.0),
        ("pattern/background/point4", 180.0),
        ("pattern/background/point5", 120.0),
        ("pattern/background/debye1", 500.0),
        ("pattern/background/distance1", 3.1),
        ("pattern/background/file_scale", 1.0),
    ] {
        truth.get_mut(name).unwrap().value = value;
    }
    measure(&mut setup, &truth);
    let mut start = truth.clone();
    for name in truth
        .keys()
        .filter(|name| name.contains("/point") || name.contains("/debye"))
        .map(String::as_str)
        .chain(["g/scale", "pattern/background/distance1"])
    {
        let param = start.get_mut(name).unwrap();
        param.value *= 1.02;
        param.state = FREE;
    }
    let outcome = rietveld(&setup, &start, &Control::default()).unwrap();
    assert_eq!(outcome.status, Status::Converged);
    for (name, param) in &truth {
        let found = outcome.params[name].value;
        let near = 1.0e-4 * param.value.abs().max(1.0e-9);
        println!("{name}: {found} for {}", param.value);
        assert!((found - param.value).abs() <= near);
    }
}

#[test]
fn a_rise_towards_the_beam_is_found_again() {
    let mut setup = setup(vec![Arc::new(Inverse::new(8.0, 3).unwrap())], None);
    let mut truth = initial_parameters(&setup).unwrap();
    for (name, value) in [
        ("g/scale", SCALE),
        ("pattern/background/0", 100.0),
        ("pattern/background/inverse1", 50.0),
        ("pattern/background/inverse2", -80.0),
        ("pattern/background/inverse3", 400.0),
    ] {
        truth.get_mut(name).unwrap().value = value;
    }
    measure(&mut setup, &truth);
    let mut start = initial_parameters(&setup).unwrap();
    let own = |name: &str| name.starts_with("pattern/background/") || name == "g/scale";
    for (_, param) in start.iter_mut().filter(|(name, _)| own(name)) {
        param.state = FREE;
    }
    let outcome = rietveld(&setup, &start, &Control::default()).unwrap();
    assert_eq!(outcome.status, Status::Converged);
    for (name, param) in truth.iter().filter(|(name, _)| own(name)) {
        let found = outcome.params[name].value;
        assert!(
            (found / param.value - 1.0).abs() < 1.0e-4,
            "{name}: {found}"
        );
    }
    Arc::make_mut(&mut setup.data).two_theta[0] = 0.0;
    assert!(initial_parameters(&setup).is_err());
}

#[test]
fn broad_peaks_are_found_again() {
    let whole = Hump {
        position: 14.0,
        area: 1500.0,
        fwhm: Sides::Both(5.0),
        eta: Sides::Both(0.4),
    };
    let uneven = Hump {
        position: 31.0,
        area: 2500.0,
        fwhm: Sides::Each([4.0, 8.0]),
        eta: Sides::Each([0.3, 0.7]),
    };
    let mut setup = setup(vec![Arc::new(Humps::new(&[whole, uneven]).unwrap())], None);
    let mut truth = initial_parameters(&setup).unwrap();
    truth.get_mut("g/scale").unwrap().value = SCALE;
    truth.get_mut("pattern/background/0").unwrap().value = 100.0;
    measure(&mut setup, &truth);
    let mut start = truth.clone();
    let own = |name: &str| name.starts_with("pattern/background/") || name == "g/scale";
    for (name, param) in start.iter_mut().filter(|(name, _)| own(name)) {
        param.value *= if name.contains("position") { 1.03 } else { 1.2 };
        param.state = FREE;
    }
    let outcome = rietveld(&setup, &start, &Control::default()).unwrap();
    assert_eq!(outcome.status, Status::Converged);
    for (name, param) in truth.iter().filter(|(name, _)| own(name)) {
        let found = outcome.params[name].value;
        println!("{name}: {found} for {}", param.value);
        assert!((found / param.value - 1.0).abs() < 1.0e-4);
    }
}

#[test]
fn the_filter_takes_a_hump_that_a_polynomial_cannot() {
    let scale = |filter| {
        let mut setup = setup(Vec::new(), None);
        let mut truth = initial_parameters(&setup).unwrap();
        truth.get_mut("g/scale").unwrap().value = SCALE;
        measure(&mut setup, &truth);
        println!(
            "{:?}",
            setup.data.intensity.iter().fold(0.0f64, |m, v| m.max(*v))
        );
        setup.background_filter = filter;
        let data = Arc::make_mut(&mut setup.data);
        for (x, y) in data.two_theta.iter().zip(&mut data.intensity) {
            *y += 300.0 * (-((x - 15.0) / 6.0).powi(2)).exp();
        }
        let mut params = truth.clone();
        params.get_mut("g/scale").unwrap().state = FREE;
        if filter.is_none() {
            params.get_mut("pattern/background/0").unwrap().state = FREE;
        }
        let outcome = rietveld(&setup, &params, &Control::default()).unwrap();
        assert_eq!(outcome.status, Status::Converged);
        let rwp = outcome.factors.rwp;
        (outcome.params["g/scale"].value, rwp, setup, params)
    };
    let (without, worse, ..) = scale(None);
    let (with, better, setup, mut params) = scale(Some(200));
    println!("{without} {with}, Rwp {worse} {better}");
    assert!((with / SCALE - 1.0).abs() < 0.01, "{with}");
    assert!((without / SCALE - 1.0).abs() > 0.02, "{without}");
    assert!(better < 0.1 * worse);

    // The filter already holds what the first two polynomials could add.
    params.get_mut("pattern/background/0").unwrap().state = FREE;
    let outcome = rietveld(&setup, &params, &Control::default()).unwrap();
    assert_eq!(outcome.status, Status::Converged);
    let held = format!("{:?}", outcome.warnings);
    assert!(held.contains("pattern/background/0 is held at"), "{held}");
    let scale = outcome.params["g/scale"].value;
    assert!((scale / with - 1.0).abs() < 1.0e-6, "{scale} {with}");
}

#[test]
fn a_filter_needs_even_steps_and_a_window_within_the_data() {
    for (window, moved, right) in [
        (2, 0.0, false),
        (3, 0.0, true),
        (3999, 0.0, true),
        (4000, 0.0, false),
        (200, 0.0005, true),
        (200, 0.002, false),
    ] {
        let mut setup = setup(Vec::new(), Some(window));
        Arc::make_mut(&mut setup.data).two_theta[1000] += moved;
        let made = initial_parameters(&setup);
        assert_eq!(made.is_ok(), right, "{window} {moved}: {made:?}");
    }
}

#[test]
fn a_part_that_ends_within_the_data_is_reported() {
    for (first, count) in [(8.0, 1), (7.0, 0)] {
        let part = file((0..100).map(|i| first + 0.01 + 0.5 * f64::from(i)));
        let setup = setup(vec![part], None);
        let params = initial_parameters(&setup).unwrap();
        let warnings = calculate(&setup, &params).unwrap().warnings;
        assert_eq!(warnings.len(), count, "{warnings:?}");
    }
}

/// Without a phase in the way: the scale is 0 and fixed.
#[test]
fn a_held_background_is_released_after_its_iterations() {
    let mut setup = setup(Vec::new(), None);
    let truth = {
        let mut truth = initial_parameters(&setup).unwrap();
        truth.get_mut("g/scale").unwrap().value = SCALE;
        truth.get_mut("pattern/background/0").unwrap().value = 50.0;
        truth
    };
    measure(&mut setup, &truth);
    let mut start = truth.clone();
    for (name, value) in [("g/scale", 0.7 * SCALE), ("pattern/background/0", 80.0)] {
        *start.get_mut(name).unwrap() = Param { value, state: FREE };
    }
    // One iteration with all of them is enough here, as both are linear.
    setup.max_iterations = 1;
    let first = |setup: &Setup| {
        let control = Control::default();
        rietveld(setup, &start, &control).unwrap()
    };
    assert_eq!(first(&setup).iterations, 1);
    setup.terms = vec![Arc::new(HeldBackground::new(1).unwrap())];
    setup.max_iterations = 50;
    let found = first(&setup);
    assert_eq!(found.status, Status::Converged);
    assert!(found.iterations > 2, "{}", found.iterations);
    for (name, own) in &truth {
        let left = (found.params[name].value - own.value).abs();
        assert!(left <= 1.0e-6 * own.value.abs(), "{name}: {left}");
    }
    assert_eq!(found.params["pattern/background/0"].state, FREE);
    // Cancelled at once, it is still a refined parameter.
    let control = Control::default();
    control.cancel();
    let found = rietveld(&setup, &start, &control).unwrap();
    assert_eq!(found.status, Status::Cancelled);
    assert_eq!(found.params, start);
    // Nothing else is refined: there is nothing to wait for.
    start.get_mut("g/scale").unwrap().state = State::Fixed;
    start.get_mut("g/scale").unwrap().value = SCALE;
    let found = rietveld(&setup, &start, &Control::default()).unwrap();
    assert_eq!(found.status, Status::Converged);
    let left = found.params["pattern/background/0"].value - 50.0;
    assert!(left.abs() < 5.0e-5, "{left}");
    assert!(HeldBackground::new(0).is_err());
}

fn bare(terms: usize, least: Option<f64>, truth: impl Fn(f64) -> f64) -> (Setup, Params) {
    let mut setup = setup(Vec::new(), None);
    setup.background_terms = terms;
    setup.background_least = least;
    let [low, high] = [setup.data.two_theta[0], setup.data.two_theta[3999]];
    let t = |x: f64| (2.0 * x - low - high) / (high - low);
    let noise = |i: usize| 3.0 * (1.7 * i as f64).sin();
    let own = setup.data.two_theta.iter().enumerate();
    let intensity = own.map(|(i, x)| truth(t(*x)) + noise(i)).collect();
    Arc::make_mut(&mut setup.data).intensity = intensity;
    let mut params = initial_parameters(&setup).unwrap();
    params.get_mut("g/scale").unwrap().value = 0.0;
    for i in 0..terms {
        params
            .get_mut(&format!("pattern/background/{i}"))
            .unwrap()
            .state = FREE;
    }
    (setup, params)
}

fn lowest(values: &[f64]) -> f64 {
    values.iter().copied().fold(f64::INFINITY, f64::min)
}

#[test]
fn a_line_stops_at_the_least_value_where_least_squares_put_it() {
    let line = |t: f64| 40.0 - 60.0 * t;
    let (setup, params) = bare(2, Some(5.0), line);
    let outcome = rietveld(&setup, &params, &Control::default()).unwrap();
    assert_eq!(outcome.status, Status::Converged);
    // All that is left free is a in 5 + a (1 - t).
    let points = setup.data.intensity.iter().enumerate();
    let [mut above, mut below] = [0.0; 2];
    for (i, y) in points {
        let u = 1.0 - (2.0 * i as f64 / 3999.0 - 1.0);
        above += u * (y - 5.0);
        below += u * u;
    }
    let a = above / below;
    for (i, wanted) in [5.0 + a, -a].into_iter().enumerate() {
        let own = &outcome.values[i];
        assert!((own.value - wanted).abs() < 1.0e-5, "{own:?} for {wanted}");
        // The esd of a, for the two move together.
        assert!((own.esd.unwrap() * below.sqrt() - 1.0).abs() < 1.0e-6);
        assert!(!own.at_bound);
    }
    let rests = |warning: &&String| warning.contains("rests on its least value 5 at 47.99");
    assert_eq!(outcome.warnings.iter().filter(rests).count(), 1);
}

#[test]
fn a_least_value_that_is_not_reached_changes_nothing() {
    let curve = |t: f64| 60.0 + 30.0 * t - 25.0 * (3.0 * t).cos();
    let fit = |least| {
        let (setup, params) = bare(8, least, curve);
        rietveld(&setup, &params, &Control::default()).unwrap()
    };
    let (free, kept) = (fit(None), fit(Some(1.0)));
    for (a, b) in free.values.iter().zip(&kept.values) {
        assert!((a.value - b.value).abs() < 1.0e-6 * a.esd.unwrap());
        assert_eq!(a.esd.map(f32_of), b.esd.map(f32_of));
    }
    assert_eq!(free.warnings, kept.warnings);
}

fn f32_of(value: f64) -> f32 {
    value as f32
}

/// The sum is convex in the coefficients, so what no small step betters is the minimum.
#[test]
fn a_curve_that_dips_twice_keeps_above_the_least_value_everywhere() {
    let curve = |t: f64| 20.0 + 60.0 * (7.0 * t).cos() + 15.0 * t;
    let (setup, params) = bare(12, Some(0.0), curve);
    let outcome = rietveld(&setup, &params, &Control::default()).unwrap();
    assert_eq!(outcome.status, Status::Converged);
    let at = |params: &Params| {
        let background = calculate(&setup, params).unwrap().background;
        let of = setup.data.intensity.iter().zip(&background);
        let chi2: f64 = of.map(|(y, b)| (y - b).powi(2)).sum();
        (chi2, lowest(&background))
    };
    let (best, low) = at(&outcome.params);
    assert!((-1.0e-3..1.0e-2).contains(&low), "{low}");
    let mut tried = 0;
    for seed in 0..400u32 {
        let mut other = outcome.params.clone();
        for i in 0..12 {
            let random = (f64::from(seed * 12 + i + 1) * 12.9898).sin() * 43758.5453;
            let param = other.get_mut(&format!("pattern/background/{i}")).unwrap();
            param.value += 0.02 * (random.fract().abs() - 0.5);
        }
        // Raised to where it is allowed.
        let short = (-at(&other).1).max(0.0);
        other.get_mut("pattern/background/0").unwrap().value += short;
        let (chi2, low) = at(&other);
        assert!(low > -1.0e-3);
        assert!(chi2 > best - 1.0e-6 * best, "{chi2} against {best}");
        tried += 1;
    }
    assert_eq!(tried, 400);
    let mut far = params;
    far.get_mut("pattern/background/0").unwrap().value = -300.0;
    far.get_mut("pattern/background/5").unwrap().value = 80.0;
    let other = rietveld(&setup, &far, &Control::default()).unwrap();
    assert_eq!(other.status, Status::Converged);
    assert!((at(&other.params).0 / best - 1.0).abs() < 1.0e-6);
}

#[test]
fn the_least_value_holds_for_parts_that_are_not_linear() {
    let mut setup = setup(vec![Arc::new(Debye::new(0.62, &[2.0]).unwrap())], None);
    let mut truth = initial_parameters(&setup).unwrap();
    for (name, value) in [
        ("g/scale", SCALE),
        ("pattern/background/0", 20.0),
        ("pattern/background/debye1", 200.0),
        ("pattern/background/distance1", 2.1),
    ] {
        truth.get_mut(name).unwrap().value = value;
    }
    measure(&mut setup, &truth);
    setup.background_least = Some(0.0);
    let mut params = truth;
    for name in [
        "g/scale",
        "pattern/background/0",
        "pattern/background/debye1",
        "pattern/background/distance1",
    ] {
        params.get_mut(name).unwrap().state = FREE;
    }
    params
        .get_mut("pattern/background/distance1")
        .unwrap()
        .value = 2.0;
    let outcome = rietveld(&setup, &params, &Control::default()).unwrap();
    assert_eq!(outcome.status, Status::Converged);
    let low = lowest(&calculate(&setup, &outcome.params).unwrap().background);
    assert!((-1.0e-3..1.0e-2).contains(&low), "{low}");
}

#[test]
fn a_least_value_needs_a_background_that_can_reach_it() {
    let (setup, mut params) = bare(2, Some(5.0), |_| 40.0);
    let constant = params.get_mut("pattern/background/0").unwrap();
    (constant.value, constant.state) = (0.0, State::Fixed);
    let error = rietveld(&setup, &params, &Control::default()).unwrap_err();
    assert!(error.to_string().contains("is below 5, its least value"));
}

#[test]
fn a_filtered_background_is_cut_off_at_the_least_value() {
    let wave = |t: f64| 30.0 + 40.0 * (9.0 * t).cos();
    let fit = |least| {
        let (mut setup, mut params) = bare(1, least, wave);
        setup.background_filter = Some(200);
        params.get_mut("pattern/background/0").unwrap().state = State::Fixed;
        params.get_mut("g/scale").unwrap().state = FREE;
        let outcome = rietveld(&setup, &params, &Control::default()).unwrap();
        assert_eq!(outcome.status, Status::Converged);
        outcome
    };
    let (free, kept) = (fit(None), fit(Some(5.0)));
    let rests = |warning: &&String| warning.contains("rests on its least value 5");
    assert_eq!(free.warnings.iter().filter(rests).count(), 0);
    assert_eq!(kept.warnings.iter().filter(rests).count(), 1);
    let [free, kept] = [free, kept].map(|outcome| outcome.patterns[0].background.clone());
    assert!(lowest(&free) < -5.0);
    for (free, kept) in free.iter().zip(&kept) {
        // The scale is another where the data are below.
        assert!((free.max(5.0) - kept).abs() < 1.0, "{free} {kept}");
    }
    assert_eq!(lowest(&kept), 5.0);
}

#[test]
fn an_amorphous_part_moves_with_the_zero_and_the_wavelength() {
    let mut setup = setup(vec![Arc::new(Debye::new(0.62, &[2.1]).unwrap())], None);
    setup.terms.push(Arc::new(braggfit_engine::Wavelength));
    let mut truth = initial_parameters(&setup).unwrap();
    for (name, value) in [
        ("g/scale", 0.0),
        ("pattern/background/0", 300.0),
        ("pattern/background/debye1", 200.0),
        ("pattern/zero", 0.3),
        ("pattern/wavelength", 0.63),
    ] {
        truth.get_mut(name).unwrap().value = value;
    }
    measure(&mut setup, &truth);
    let data = setup.data.two_theta.iter().zip(&setup.data.intensity);
    for (x, y) in data {
        let q = 4.0 * std::f64::consts::PI * (0.5 * (x - 0.3)).to_radians().sin() / 0.63;
        let wanted = 300.0 + 200.0 * (q * 2.1).sin() / (q * 2.1);
        assert!((y - wanted).abs() < 1.0e-9, "{y} for {wanted} at {x}");
    }
    let mut params = truth;
    for (name, value) in [("pattern/zero", 0.0), ("pattern/background/debye1", 150.0)] {
        let param = params.get_mut(name).unwrap();
        (param.value, param.state) = (value, FREE);
    }
    let outcome = rietveld(&setup, &params, &Control::default()).unwrap();
    assert!((outcome.params["pattern/zero"].value - 0.3).abs() < 1.0e-6);
}
