//! `braggfit index` from a file of data to the cell.

#[path = "../../braggfit-index/tests/support/pattern.rs"]
mod pattern;
#[path = "../../braggfit-io/tests/support/scratch.rs"]
mod scratch;

use std::path::Path;
use std::process::{Command, Output};

fn braggfit(folder: &Path, args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_braggfit"))
        .args(args)
        .current_dir(folder)
        .output()
        .unwrap()
}

/// 1 0 0, which the group forbids, is on the flank of 0 1 1, the most skewed line of the pattern.
#[test]
fn the_error_of_a_shape_is_no_reflection_that_is_seen() {
    let examples = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples");
    let cell = ["--try", "5.6 7.1 8.9 90 90 90"];
    let done = braggfit(&examples, &[&["index", "search.toml"], &cell[..]].concat());
    let said = String::from_utf8(done.stdout).unwrap();
    let mut table = said
        .lines()
        .skip_while(|own| !own.starts_with("cell  behind"));
    let first = table.nth(1).unwrap_or_default();
    assert!(first.ends_with("  P 21 21 21"), "{said}");
}

/// The tails of all lines end at the same distance, as behind a monochromator.
#[test]
fn bumps_in_the_shape_of_the_lines_do_not_hide_the_cell() {
    let folder = scratch::folder().join("index-shape");
    std::fs::create_dir_all(&folder).unwrap();
    let two_theta: Vec<f64> = (0..11_000).map(|i| 12.0 + 0.005 * f64::from(i)).collect();
    let cell = [4.157, 4.157, 4.157, 90.0, 90.0, 90.0];
    let counts = pattern::counts(&two_theta, cell, |_| true, 0.0, &[]);
    let points = two_theta.iter().enumerate().map(|(i, at)| {
        let tail = counts.get(i + 44).map_or(0.0, |y| 0.02 * (y - 100.0));
        format!("{at:.3} {}\n", (counts[i] + tail).round())
    });
    std::fs::write(folder.join("data.xy"), points.collect::<String>()).unwrap();
    let text = "[data]\nfile = \"data.xy\"\nsampling = \"point\"\n\
                weighting = \"sqrt\"\n[instrument]\nwavelength = 1.0\npolarization = 0.5\n";
    std::fs::write(folder.join("a.toml"), text).unwrap();
    let done = braggfit(&folder, &["index", "a.toml", "--compare", "0"]);
    let said = String::from_utf8(done.stdout).unwrap();
    assert!(said.contains("part of the shape of the lines"), "{said}");
    let best = said.lines().find(|line| line.starts_with("  1 ")).unwrap();
    assert!(best.contains("cubic") && best.contains(" P 4.15"), "{said}");
}

#[test]
fn the_cell_of_a_pattern_is_found() {
    let folder = scratch::folder().join("index-cli");
    std::fs::create_dir_all(&folder).unwrap();
    let two_theta: Vec<f64> = (0..10_000).map(|i| 5.0 + 0.005 * f64::from(i)).collect();
    let cell = [4.76, 4.76, 6.12, 90.0, 90.0, 120.0];
    let counts = pattern::counts(&two_theta, cell, |_| true, 0.03, &[24.0]);
    let points = two_theta.iter().zip(counts);
    let points: String = points.map(|(at, y)| format!("{at:.3} {y}\n")).collect();
    std::fs::write(folder.join("data.xy"), points).unwrap();
    let text = "[data]\nfile = \"data.xy\"\nsampling = \"point\"\n\
                weighting = \"sqrt\"\n[instrument]\nwavelength = 1.0\npolarization = 0.5\n";
    std::fs::write(folder.join("a.toml"), text).unwrap();

    let done = braggfit(&folder, &["index", "a.toml", "--threads", "2"]);
    let said = String::from_utf8(done.stdout).unwrap();
    assert!(done.status.success(), "{said}");
    assert!(said.contains("cells by dichotomy"), "{said}");
    let mut lines = said.lines();
    let best = lines.find(|line| line.starts_with("  1 ")).unwrap();
    let words: Vec<&str> = best.split_whitespace().collect();
    assert_eq!(&words[6..8], ["hexagonal", "P"], "{said}");
    for (word, edge) in words[8..11].iter().zip(cell) {
        let value: f64 = word.split('(').next().unwrap().parse().unwrap();
        assert!((value - edge).abs() < 0.005, "{said}");
    }
    assert_eq!(&words[11..14], ["90", "90", "120"], "{said}");
    assert_eq!(said.matches("not explained").count(), 1, "{said}");

    let limits = ["--longest", "4.5", "--systems", "hexagonal"];
    let done = braggfit(&folder, &[&["index", "a.toml"], &limits[..]].concat());
    let said = String::from_utf8(done.stdout).unwrap();
    assert!(!said.contains("4.76"), "{said}");
    let given = ["--try", "4.77 4.77 6.13 90 90 120", "--compare", "0"];
    let done = braggfit(&folder, &[&["index", "a.toml"], &given[..]].concat());
    let said = String::from_utf8(done.stdout).unwrap();
    assert!(
        said.contains("1 cells") && said.contains("(given)"),
        "{said}"
    );
    assert_eq!(said.matches("not explained").count(), 1, "{said}");
    let line = |volume: f64, cell: &str| {
        format!("20 60.1 {volume} 1.00 P ONE/log 1Jan20 02:40:54 Hex__1 {cell} 90 90 120 oxide\n")
    };
    let cells = [
        line(121.03, "4.7744 4.7744 6.13"),
        line(120.80, "4.77 4.77 6.13"),
    ];
    std::fs::write(folder.join("found.sum"), cells.concat()).unwrap();
    let given = ["--try-file", "found.sum", "--compare", "0"];
    let done = braggfit(&folder, &[&["index", "a.toml"], &given[..]].concat());
    let said = String::from_utf8(done.stdout).unwrap();
    assert!(
        said.contains("1 cells") && said.contains("(given)"),
        "{said}"
    );
    let zones = ["--methods", "zones", "--systems", "orthorhombic"];
    let given = ["--zone", "2.385 6.13 90", "--compare", "0"];
    let done = braggfit(
        &folder,
        &[&["index", "a.toml"], &zones[..], &given].concat(),
    );
    let said = String::from_utf8(done.stdout).unwrap();
    assert!(
        said.contains("zones: ") && said.contains("(zones)"),
        "{said}"
    );
    let wrong = braggfit(&folder, &["index", "a.toml", "--span", "20 30"]);
    let said = String::from_utf8(wrong.stderr).unwrap();
    assert!(said.contains("name the method"), "{said}");
    let wrong = braggfit(&folder, &["index", "a.toml", "--longest", "4,5"]);
    let said = String::from_utf8(wrong.stderr).unwrap();
    assert!(said.contains("one number or a, b and c"), "{said}");

    let args = [
        "index",
        "a.toml",
        "--systems",
        "hexagonal,trigonal",
        "--threads",
        "2",
        "--compare",
        "2",
        "--lebail",
        "fit.json",
        "--name",
        "found",
    ];
    let fitted = braggfit(&folder, &args);
    let said = String::from_utf8(fitted.stdout).unwrap();
    assert!(fitted.status.success(), "{said}");
    let mut after = said
        .lines()
        .skip_while(|line| !line.contains("space groups"));
    let first = after.nth(1).unwrap();
    assert!(first.contains("P 6/m m m"), "{said}");
    let text = std::fs::read_to_string(folder.join("fit.json")).unwrap();
    assert!(text.contains("found/a"), "{said}");

    let kept = braggfit(&folder, &["peaks", "a.toml", "--save", "p.json"]);
    assert!(kept.status.success());
    let one = ["index", "p.json", "--threads", "2", "--systems", "cubic"];
    let chance = braggfit(&folder, &one);
    let said = String::from_utf8(chance.stdout).unwrap();
    assert!(said.contains("it may agree by chance"), "{said}");
    let one = [&one[..], &["--impurities", "1"]].concat();
    let none = braggfit(&folder, &one);
    let said = String::from_utf8(none.stdout).unwrap();
    assert_eq!(none.status.code(), Some(2), "{said}");
    assert!(said.contains("NOTE: no cell explains the peaks"), "{said}");
    assert!(!said.contains("peaks found"), "{said}");

    let wrong = braggfit(&folder, &["index", "p.json", "--systems", "round"]);
    let said = String::from_utf8_lossy(&wrong.stderr).into_owned();
    assert!(said.contains("one of cubic, hexagonal"), "{said}");

    let args = [
        "index",
        "p.json",
        "--systems",
        "hexagonal",
        "--threads",
        "2",
        "--lebail",
        "no.json",
        "--group",
        "I a -3 d",
    ];
    let refused = braggfit(&folder, &args);
    assert!(!refused.status.success());
    assert!(!folder.join("no.json").exists());
}

#[test]
fn the_cells_of_a_mixture_are_found_one_after_another() {
    let folder = scratch::folder().join("index-mixture");
    std::fs::create_dir_all(&folder).unwrap();
    let two_theta: Vec<f64> = (0..10_000).map(|i| 5.0 + 0.005 * f64::from(i)).collect();
    let other = |h, k, l| {
        let q = pattern::q::q([4.76, 4.76, 6.12, 90.0, 90.0, 120.0], [h, k, l]);
        2.0 * (0.5 * q.sqrt()).asin().to_degrees()
    };
    let second = [
        other(1, 0, 0),
        other(0, 0, 1),
        other(1, 0, 1),
        other(1, 1, 0),
        other(0, 0, 2),
        other(1, 1, 1),
        other(2, 0, 0),
        other(1, 0, 2),
        other(2, 0, 1),
        other(1, 1, 2),
    ];
    let body = |hkl: [i32; 3]| hkl.iter().sum::<i32>() % 2 == 0;
    let cubic = [7.31, 7.31, 7.31, 90.0, 90.0, 90.0];
    let counts = pattern::counts(&two_theta, cubic, body, 0.0, &second);
    let points = two_theta.iter().zip(counts);
    let points: String = points.map(|(at, y)| format!("{at:.3} {y}\n")).collect();
    std::fs::write(folder.join("data.xy"), points).unwrap();
    let text = "[data]\nfile = \"data.xy\"\nsampling = \"point\"\n\
                weighting = \"sqrt\"\n[instrument]\nwavelength = 1.0\npolarization = 0.5\n";
    std::fs::write(folder.join("a.toml"), text).unwrap();
    let args = "index a.toml --threads 2 --methods trial --systems cubic,hexagonal --lines 25 \
                --impurities 12 --compare 0 --phases 2 --lebail fit.json";
    let done = braggfit(&folder, &args.split_whitespace().collect::<Vec<_>>());
    let said = String::from_utf8(done.stdout).unwrap();
    let firsts: Vec<&str> = said.lines().filter(|l| l.starts_with("  1 ")).collect();
    assert!(firsts[0].contains("cubic        I 7.3"), "{said}");
    assert!(firsts[1].contains("hexagonal    P 4.7"), "{said}");
    assert!(folder.join("fit.json").exists(), "{said}");
    let text = std::fs::read_to_string(folder.join("fit.json")).unwrap();
    assert!(
        text.contains("phase/a") && text.contains("phase2/a"),
        "{said}"
    );
}
