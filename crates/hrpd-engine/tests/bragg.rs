use std::path::Path;
use std::sync::Arc;

use hrpd_engine::{
    Line, Observed, Params, Phase, Radiation, Reflection, Sampling, Setup, calculate,
    initial_parameters, observed_intensities,
};
use hrpd_io::Pattern;

const BACKGROUND: f64 = 100.0;

/// LaB6 once for every name, scale and cell, with data that are the calculated pattern.
fn made(phases: &[(&str, f64, f64)], lines: Vec<Line>) -> (Setup, Params) {
    let cif = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/LaB6.cif");
    let two_theta: Vec<f64> = (0..4500).map(|i| 18.0 + 0.01 * f64::from(i)).collect();
    let phases_of = phases.iter().map(|(name, ..)| {
        let mut phase = Phase::from_cif(name, &cif).unwrap();
        phase.anomalous.table = false;
        phase
    });
    let mut setup = Setup {
        data: Arc::new(Pattern {
            intensity: vec![1.0; two_theta.len()],
            sigma: None,
            two_theta,
        }),
        sampling: Sampling::Point,
        weighting: None,
        lines,
        radiation: Radiation::Neutron,
        axial: None,
        radius_mm: None,
        shape: None,
        phases: phases_of.collect(),
        background_terms: 1,
        background_parts: Vec::new(),
        background_filter: None,
        max_iterations: 10,
        terms: Vec::new(),
    };
    let mut truth = initial_parameters(&setup).unwrap();
    let mut set = |name: &str, value| truth.get_mut(name).unwrap().value = value;
    set("pattern/W", 4.0e-3);
    set("pattern/X", 0.0);
    set("pattern/background/0", BACKGROUND);
    for (name, scale, a) in phases {
        set(&format!("{name}/scale"), *scale);
        set(&format!("{name}/a"), *a);
    }
    Arc::make_mut(&mut setup.data).intensity = calculate(&setup, &truth).unwrap().calculated;
    (setup, truth)
}

fn one() -> (Setup, Params) {
    made(&[("g", 1.0, 4.157)], vec![Line::sharp(1.5406)])
}

fn observed(setup: &Setup, params: &Params) -> Observed {
    observed_intensities(setup, params, &[]).unwrap().remove(0)
}

fn at(found: &Observed, hkl: [f64; 3]) -> &Reflection {
    let mut own = found.reflections.iter();
    own.find(|r| r.hkl.map(f64::abs) == hkl).unwrap()
}

fn close(a: f64, b: f64, within: f64) {
    assert!((a - b).abs() <= within * b.abs().max(1.0e-300), "{a} {b}");
}

/// Changes what the data have above the background from `from` to `to`.
fn change(setup: &mut Setup, [from, to]: [f64; 2], by: impl Fn(f64) -> f64) {
    let data = Arc::make_mut(&mut setup.data);
    for (x, y) in data.two_theta.iter().zip(&mut data.intensity) {
        if (from..to).contains(x) {
            *y = BACKGROUND + by(*y - BACKGROUND);
        }
    }
}

fn keep(setup: &mut Setup, wanted: impl Fn(f64) -> bool) {
    let data = Arc::make_mut(&mut setup.data);
    let points = data.two_theta.iter().zip(&data.intensity);
    let points = points.filter(|(x, _)| wanted(**x));
    let (two_theta, intensity) = points.map(|(x, y)| (*x, *y)).unzip();
    (data.two_theta, data.intensity) = (two_theta, intensity);
}

#[test]
fn a_perfect_model_observes_what_it_calculates() {
    let doublet = || {
        let mut second = Line::sharp(1.5444);
        second.weight = 0.5;
        vec![Line::sharp(1.5406), second]
    };
    for lines in [vec![Line::sharp(1.5406)], doublet()] {
        let (setup, params) = made(&[("g", 1.0, 4.157)], lines);
        let found = observed(&setup, &params);
        assert!(found.reflections.len() > 5);
        for one in &found.reflections {
            if let Some(observed) = one.observed {
                close(observed, one.calculated, 1.0e-9);
            }
        }
        assert!(found.bragg[0].1.unwrap() < 1.0e-9, "{:?}", found.bragg);
        // The area of the curve is that of the reflections, the second line among it.
        let sum: f64 = (setup.data.intensity.iter())
            .map(|y| 0.01 * (y - BACKGROUND))
            .sum();
        let lines: f64 = setup.lines.iter().map(|line| line.weight).sum();
        let inside = found.reflections.iter();
        let areas: f64 = inside.map(|r| r.calculated * r.measured).sum();
        close(sum, areas * lines, 3.0e-3);
        close(at(&found, [0.0, 1.0, 1.0]).measured, 1.0, 3.0e-3);
    }
}

/// By hand: 011 has 1.5 times its calculated area A and nothing else differs, so R is 0.5 A over
/// the sum of all areas plus 0.5 A.
#[test]
fn bragg_r_of_one_wrong_reflection_is_that_by_hand() {
    let (mut setup, params) = one();
    let place = at(&observed(&setup, &params), [0.0, 1.0, 1.0]).position;
    change(&mut setup, [place - 2.0, place + 2.0], |net| 1.5 * net);
    let found = observed(&setup, &params);
    let changed = at(&found, [0.0, 1.0, 1.0]);
    close(changed.observed.unwrap(), 1.5 * changed.calculated, 1.0e-9);
    let other = at(&found, [1.0, 1.0, 1.0]);
    close(other.observed.unwrap(), other.calculated, 1.0e-9);
    let sum: f64 = (found.reflections.iter())
        .filter(|r| r.observed.is_some())
        .map(|r| r.calculated * r.measured)
        .sum();
    let more = 0.5 * changed.calculated * changed.measured;
    close(found.bragg[0].1.unwrap(), more / (sum + more), 1.0e-9);
}

#[test]
fn overlapping_lines_share_a_point_by_what_they_are_calculated_to_have() {
    let both = [("g", 3.0, 4.157), ("h", 1.0, 4.163)];
    let lines = || vec![Line::sharp(1.5406)];
    let (mut setup, params) = made(&both, lines());
    let place = at(&observed(&setup, &params), [0.0, 1.0, 1.0]).position;
    let range = |x: f64| (place - 2.0..place + 2.0).contains(&x);
    // The phases differ in what the data have too much.
    change(&mut setup, [place, place + 2.0], |net| 2.0 * net);
    keep(&mut setup, range);
    let found = observed(&setup, &params);
    let alone = both.map(|phase| {
        let (mut setup, _) = made(&[phase], lines());
        keep(&mut setup, range);
        let curve = setup.data.intensity.iter();
        curve.map(|y| y - BACKGROUND).collect::<Vec<_>>()
    });
    for (own, (name, ..)) in both.iter().enumerate() {
        let (mut shared, mut area) = (0.0, 0.0);
        for (i, y) in setup.data.intensity.iter().enumerate() {
            let calculated = alone[0][i] + alone[1][i];
            if calculated > 0.0 {
                shared += alone[own][i] * (y - BACKGROUND) / calculated;
            }
            area += alone[own][i];
        }
        let mut reflections = found.reflections.iter();
        let one = reflections.find(|r| r.phase == *name && r.measured > 0.5);
        let one = one.unwrap();
        close(
            one.observed.unwrap() / one.calculated,
            shared / area,
            1.0e-6,
        );
        assert!((1.05..1.95).contains(&(shared / area)));
    }
    // Two at one place keep their ratio.
    let (mut setup, params) = made(&[("g", 3.0, 4.157), ("h", 1.0, 4.157)], lines());
    change(&mut setup, [0.0, 180.0], |net| 2.0 * net);
    let found = observed(&setup, &params);
    for (_, bragg) in &found.bragg {
        close(bragg.unwrap(), 0.5, 1.0e-9);
    }
}

#[test]
fn only_what_was_measured_counts() {
    let (whole, params) = one();
    let before = observed(&whole, &params);
    let place = at(&before, [0.0, 1.0, 1.0]).position;
    // Wrong in the data, but excluded.
    let mut setup = whole.clone();
    change(&mut setup, [place - 2.0, place + 2.0], |net| 9.0 * net);
    keep(&mut setup, |x| !(place - 2.0..place + 2.0).contains(&x));
    let found = observed(&setup, &params);
    let gone = found.reflections.iter();
    let gone = gone.filter(|r| (r.position - place).abs() < 1.0);
    for one in gone {
        assert_eq!((one.observed, one.measured), (None, 0.0));
    }
    assert!(found.bragg[0].1.unwrap() < 1.0e-9);
    // The pattern ends in the middle of the line, and has 1.2 times it up to there.
    let mut setup = whole;
    change(&mut setup, [place - 2.0, 180.0], |net| 1.2 * net);
    keep(&mut setup, |x| x < place);
    let found = observed(&setup, &params);
    let cut = at(&found, [0.0, 1.0, 1.0]);
    assert!((cut.measured - 0.5).abs() < 0.05, "{}", cut.measured);
    close(
        cut.calculated,
        at(&before, [0.0, 1.0, 1.0]).calculated,
        1.0e-9,
    );
    close(cut.observed.unwrap(), 1.2 * cut.calculated, 1.0e-9);
}

#[test]
fn a_pattern_of_background_alone_has_no_intensities_and_no_r_factor() {
    let (mut setup, params) = one();
    change(&mut setup, [0.0, 180.0], |_| 0.0);
    let found = observed(&setup, &params);
    let line = at(&found, [0.0, 1.0, 1.0]);
    assert!(line.calculated > 0.0);
    assert!(line.observed.unwrap().abs() < 1.0e-9 * line.calculated);
    assert_eq!(found.bragg, [("g".to_owned(), None)]);
}
