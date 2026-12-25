use std::path::PathBuf;

use hrpd_io::Pattern;
use hrpd_project::change::{Change, Changed, Scale, Source};
use hrpd_project::peaks::{Filter, Smoothing};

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

#[test]
fn points_go_to_every_axis_by_its_law_and_come_back() {
    let angles = [20.02, 35.02, 60.02, 100.02];
    let measured = source("angles.xye", &points(angles, |x| x));
    let half = |x: f64| (0.5 * (x - 0.02)).to_radians().sin();
    let d = angles.map(|x| 1.5 / (2.0 * half(x)));
    let from = "angle:1.5,0.02";
    let laws: [(&str, &dyn Fn(f64) -> f64); 7] = [
        ("d", &|d| d),
        ("Q", &|d| std::f64::consts::TAU / d),
        ("s", &|d| 1.0 / d),
        ("stl", &|d| 0.5 / d),
        ("time:5000,-3,2,10", &|d| {
            5000.0 * d - 3.0 + 2.0 * d * d + 10.0 / d
        }),
        ("energy:8", &|d| {
            12.398_419_84 / (2.0 * d * 4f64.to_radians().sin())
        }),
        ("angle:0.7", &|d| 2.0 * (0.35 / d).asin().to_degrees()),
    ];
    for (to, law) in laws {
        let change = |from: &str, to: &str| Change::Convert {
            from: Some(from.parse().unwrap()),
            to: to.parse().unwrap(),
        };
        let made = change(from, to).run(&measured).unwrap();
        let mut expected = d.map(law).to_vec();
        let falls = expected[0] > expected[3];
        if falls {
            expected.reverse();
        }
        for (found, expected) in made.pattern.two_theta.iter().zip(&expected) {
            assert!(
                (found / expected - 1.0).abs() < 1.0e-9,
                "{to} {found} {expected}"
            );
        }
        assert_eq!(made.pattern.intensity[0], angles[if falls { 3 } else { 0 }]);
        let mut there = measured.clone();
        there.pattern = made.pattern;
        let back = change(to, from).run(&there).unwrap().pattern;
        for (found, expected) in back.two_theta.iter().zip(angles) {
            assert!((found - expected).abs() < 1.0e-8, "{to} {found} {expected}");
        }
        assert_eq!(back.intensity, angles);
    }
}

#[test]
fn points_without_a_place_are_left_out_and_unknown_axes_refused() {
    let source = source("spacings.xye", &points([0.3, 0.5, 1.0, 2.0], |x| x));
    let convert = |from: Option<&str>, to: &str| {
        let from = from.map(|own| own.parse().unwrap());
        let to = to.parse().unwrap();
        Change::Convert { from, to }.run(&source)
    };
    let made = convert(Some("d"), "angle:1.5").unwrap();
    assert_eq!(made.pattern.intensity, [2.0, 1.0]);
    assert!(made.notes[0].starts_with("2 points were left out"));
    assert!(convert(None, "Q").unwrap_err().contains("does not say"));
    assert!(
        convert(Some("d"), "angle:3.9")
            .unwrap_err()
            .contains("no places")
    );
    // This time falls and rises again with d.
    let told = convert(Some("d"), "time:10,0,0,10").unwrap_err();
    assert!(told.contains("same place"), "{told}");
    for wrong in [
        "angle",
        "angle:0",
        "angle:1.5,1,2",
        "time:x",
        "energy:180",
        "d:1",
        "e",
    ] {
        assert!(wrong.parse::<Scale>().is_err(), "{wrong}");
    }
}

#[test]
fn the_efficiency_of_a_flat_sample_corrects_what_the_same_detector_counts() {
    // Every fifth place counts a tenth less.
    let share = |x: f64| {
        if x.round() as i32 % 5 == 0 {
            0.9
        } else {
            1.025
        }
    };
    let places = || (0..60).map(f64::from);
    let flat = source("flat.xye", &points(places(), |x| 1000.0 * share(x)));
    let smoothing = Smoothing {
        by: Filter::Fourier,
        points: 10,
    };
    let made = Change::Efficiency { smoothing }.run(&flat).unwrap();
    let middle = made.pattern.intensity[30];
    assert!((middle - 0.9).abs() < 1.0e-3, "{middle}");
    assert_eq!(made.column, "efficiency");

    let folder = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("change");
    let by = folder.join("share.xy");
    let text = places()
        .filter(|x| *x != 59.0)
        .map(|x| format!("{x} {}\n", share(x)));
    std::fs::write(&by, text.collect::<String>()).unwrap();
    let measured = source("measured.xye", &points(places(), |x| (50.0 + x) * share(x)));
    let made = Change::Correct { by: by.clone() }.run(&measured).unwrap();
    assert_eq!(made.pattern.two_theta.len(), 59);
    assert!(
        made.notes
            .iter()
            .any(|own| own.starts_with("1 points were left out"))
    );
    for (x, y) in made.pattern.two_theta.iter().zip(&made.pattern.intensity) {
        assert!((y - (50.0 + x)).abs() < 1.0e-9);
    }
    let sigma = made.pattern.sigma.unwrap();
    assert!((sigma[5] - 2.0 / 0.9).abs() < 1.0e-12);

    // On a line between two places, with the errors of both, not over a gap, and none below 0.
    std::fs::write(&by, "0 1 0.1\n1 2 0.2\n2 2 0.2\n10 2 0.2\n11 -1 0.2\n").unwrap();
    let measured = source("few.xye", "0.5 30 3\n5 30 3\n10 30 3\n11 30 3\n12 30 3\n");
    let made = Change::Correct { by }.run(&measured).unwrap();
    assert_eq!(made.pattern.two_theta, [0.5, 10.0]);
    assert_eq!(made.pattern.intensity, [20.0, 15.0]);
    let own = 0.05_f64.hypot(0.1);
    let expected = 2.0_f64.hypot(20.0 * own / 1.5);
    assert!((made.pattern.sigma.unwrap()[0] - expected).abs() < 1.0e-12);
}
