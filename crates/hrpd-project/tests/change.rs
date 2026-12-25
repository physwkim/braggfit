use std::path::PathBuf;

use hrpd_io::Pattern;
use hrpd_project::change::{Change, Changed, Source};

fn source(name: &str, text: &str) -> Source {
    let folder = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("change");
    std::fs::create_dir_all(&folder).unwrap();
    let path = folder.join(name);
    std::fs::write(&path, text).unwrap();
    Source::read(&path, None).unwrap()
}

fn points(x: impl IntoIterator<Item = f64>, y: impl Fn(f64) -> f64) -> String {
    let lines = x.into_iter().map(|x| format!("{x} {} 2\n", y(x)));
    lines.collect()
}

fn slope(source: &Source, points: usize) -> Changed {
    Change::Derivative { points }.run(source).unwrap()
}

#[test]
fn the_slope_of_a_parabola_is_exact_at_every_point_of_uneven_steps() {
    let x = [1.0, 1.5, 2.25, 3.0, 3.5, 4.5, 5.0, 6.25, 7.0];
    let source = source("parabola.xye", &points(x, |x| 40.0 - 3.0 * x + 2.0 * x * x));
    for points in [3, 5, 9, 11] {
        let found = slope(&source, points).pattern;
        assert_eq!(found.two_theta, x);
        for (x, y) in found.two_theta.iter().zip(&found.intensity) {
            assert!((y - (4.0 * x - 3.0)).abs() < 1.0e-9, "{points} {x} {y}");
        }
    }
}

#[test]
fn errors_of_equal_steps_are_those_of_the_known_weights() {
    let steps = (0..9).map(|i| 10.0 + 0.5 * f64::from(i));
    let source = source("steps.xye", &points(steps, |x| 100.0 + x));
    // (-1, 0, 1) / 2h and (-2, -1, 0, 1, 2) / 10h.
    for (points, weight) in [(3, 2f64.sqrt()), (5, 10f64.sqrt() / 5.0)] {
        let sigma = slope(&source, points).pattern.sigma.unwrap();
        assert!(
            (sigma[4] - 2.0 * weight).abs() < 1.0e-12,
            "{points}: {}",
            sigma[4]
        );
        assert!(sigma[0] > sigma[4]);
    }
}

#[test]
fn no_slope_is_taken_over_a_gap() {
    let x = [1.0, 1.1, 1.2, 1.3, 5.0, 5.1, 5.2, 9.0, 9.1];
    let step = |x: f64| if x < 4.0 { 0.0 } else { 1000.0 };
    let found = slope(&source("gap.xye", &points(x, step)), 5);
    assert_eq!(found.pattern.two_theta, x[..7]);
    assert!(found.pattern.intensity.iter().all(|y| y.abs() < 1.0e-9));
    assert!(
        found.notes[0].starts_with("2 points were left out"),
        "{:?}",
        found.notes
    );
}

#[test]
fn counts_get_their_errors_and_the_file_reads_as_data() {
    let counts = source("counts.xy", "10 100\n11 400\n12 900\n");
    let found = slope(&counts, 3);
    assert_eq!(
        found.pattern.sigma.as_ref().unwrap()[1],
        10f64.hypot(30.0) / 2.0
    );
    let text = found.file("slope.xye".as_ref()).unwrap();
    let head = "# slope of counts.xy over 3 points\n# without uncertainties, so taken as counts";
    assert!(text.starts_with(head), "{text}");
    assert!(text.contains("# x slope sigma\n"));
    assert_eq!(Pattern::parse(&text).unwrap(), found.pattern);
    let place = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("change/slope.h5");
    assert!(found.write(&place).unwrap_err().contains(".xye"));
}

#[test]
fn a_parabola_takes_an_odd_number_of_points() {
    let counts = source("odd.xy", "10 100\n11 400\n12 900\n");
    for points in [0, 1, 4, 503] {
        let refused = Change::Derivative { points }.run(&counts).unwrap_err();
        assert!(refused.contains("odd number"), "{refused}");
    }
}
