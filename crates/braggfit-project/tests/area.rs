#[path = "../../braggfit-io/tests/support/scratch.rs"]
mod scratch;

use braggfit_project::area::{Area, Limits};
use braggfit_project::change::Source;

fn source(name: &str, x: impl IntoIterator<Item = f64>, y: impl Fn(f64) -> [f64; 2]) -> Source {
    let folder = scratch::folder().join("area");
    std::fs::create_dir_all(&folder).unwrap();
    let line = |x: f64| {
        let [y, sigma] = y(x);
        format!("{x} {y} {sigma}\n")
    };
    let path = folder.join(name);
    std::fs::write(&path, x.into_iter().map(line).collect::<String>()).unwrap();
    Source::read(&path, None).unwrap()
}

fn between(from: f64, to: f64, ends: usize) -> Limits {
    Limits {
        from: Some(from),
        to: Some(to),
        ends,
    }
}

fn near(found: f64, expected: f64, within: f64) {
    assert!((found - expected).abs() < within, "{found} {expected}");
}

/// A Gaussian peak of height 500 at 10.3 on a rising line.
fn peak(name: &str) -> (Source, f64) {
    let wide = 0.1;
    let steps = (0..401).map(|i| 9.0 + 0.007 * f64::from(i));
    let source = source(name, steps, |x| {
        let peak = 500.0 * (-0.5 * ((x - 10.3) / wide).powi(2)).exp();
        [peak + 40.0 + 6.0 * x, 2.0]
    });
    (source, wide)
}

#[test]
fn a_peak_on_a_sloping_background_gives_its_area_place_and_width() {
    let (source, wide) = peak("peak.xye");
    let found = between(9.5003, 11.1001, 5).area(&source).unwrap();
    let area = 500.0 * wide * std::f64::consts::TAU.sqrt();
    near(found.net.0, area, 1.0e-3);
    near(
        found.background.0,
        40.0 * 1.5998 + 3.0 * (11.1001f64.powi(2) - 9.5003f64.powi(2)),
        1.0e-6,
    );
    near(found.total.0, found.net.0 + found.background.0, 1.0e-9);
    near(found.centroid.unwrap().0, 10.3, 1.0e-5);
    near(found.at, 10.3, 0.004);
    near(found.height.0, 500.0, 0.5);
    near(found.fwhm.unwrap(), wide * (8.0 * 2f64.ln()).sqrt(), 1.0e-3);
    near(found.breadth.unwrap(), area / 500.0, 1.0e-3);
    near(found.line[0], 40.0 + 6.0 * 9.5003, 1.0e-6);
}

#[test]
fn every_esd_is_that_of_the_change_of_each_value() {
    let (source, _) = peak("esd.xye");
    let limits = between(9.803, 10.797, 4);
    let values = |found: &Area| {
        [
            found.total,
            found.background,
            found.net,
            found.height,
            found.centroid.unwrap(),
        ]
    };
    let found = values(&limits.area(&source).unwrap());
    let mut squares = [0.0; 5];
    for i in 0..source.pattern.intensity.len() {
        let mut moved = source.clone();
        moved.pattern.intensity[i] += 1.0e-3;
        let moved = values(&limits.area(&moved).unwrap());
        for (sum, (after, before)) in squares.iter_mut().zip(moved.iter().zip(&found)) {
            *sum += ((after.0 - before.0) / 1.0e-3 * 2.0).powi(2);
        }
    }
    for (square, (_, esd)) in squares.iter().zip(found) {
        near(square.sqrt() / esd.unwrap(), 1.0, 1.0e-4);
    }
}

#[test]
fn without_a_background_all_is_net_and_the_whole_range_is_meant() {
    let flat = source("flat.xye", (0..5).map(f64::from), |_| [10.0, 1.0]);
    let limits = Limits {
        ends: 0,
        ..Limits::default()
    };
    let found = limits.area(&flat).unwrap();
    assert_eq!((found.from, found.to, found.points), (0.0, 4.0, 5));
    near(found.net.0, 40.0, 1.0e-12);
    near(found.net.1.unwrap(), 3.5f64.sqrt(), 1.0e-12);
    assert_eq!(found.background.0, 0.0);
    assert_eq!(found.fwhm, None);
    let level =
        Limits::default().area(&source("level.xye", (0..9).map(f64::from), |_| [10.0, 1.0]));
    let level = level.unwrap();
    near(level.net.0, 0.0, 1.0e-12);
    assert!(level.lines().contains(&("fwhm", "not determined".into())));
}

#[test]
fn limits_outside_the_data_or_over_a_gap_are_refused() {
    let x = [1.0, 1.1, 1.2, 1.3, 1.4, 3.0, 3.1, 3.2, 3.3];
    let gap = source("gap.xye", x, |_| [1.0, 1.0]);
    for (from, to, ends, reason) in [
        (0.5, 1.3, 1, "no range"),
        (1.3, 1.1, 1, "no range"),
        (f64::NAN, 1.1, 1, "no range"),
        (1.0, 3.2, 1, "a gap"),
        (1.0, 2.0, 1, "a gap"),
        (1.0, 1.3, 3, "too few"),
        (1.11, 1.13, 0, "too few"),
    ] {
        let told = between(from, to, ends).area(&gap).unwrap_err();
        assert!(told.contains(reason), "{told}");
    }
    assert!(between(3.0, 3.3, 2).area(&gap).is_ok());
}
