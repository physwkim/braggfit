//! `hrpd index` from a file of data to the cell.

#[path = "../../hrpd-index/tests/support/pattern.rs"]
mod pattern;

use std::path::Path;
use std::process::{Command, Output};

fn hrpd(folder: &Path, args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_hrpd"))
        .args(args)
        .current_dir(folder)
        .output()
        .unwrap()
}

#[test]
fn the_cell_of_a_pattern_is_found() {
    let folder = Path::new(env!("CARGO_TARGET_TMPDIR")).join("index-cli");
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

    let done = hrpd(&folder, &["index", "a.toml", "--threads", "2"]);
    let said = String::from_utf8(done.stdout).unwrap();
    assert!(done.status.success(), "{said}");
    assert!(said.contains("cells by dichotomy"), "{said}");
    let mut lines = said.lines();
    let best = lines.find(|line| line.starts_with("  1 ")).unwrap();
    let words: Vec<&str> = best.split_whitespace().collect();
    assert_eq!(&words[5..7], ["hexagonal", "P"], "{said}");
    for (word, edge) in words[7..10].iter().zip(cell) {
        let value: f64 = word.split('(').next().unwrap().parse().unwrap();
        assert!((value - edge).abs() < 0.005, "{said}");
    }
    assert_eq!(&words[10..13], ["90", "90", "120"], "{said}");
    assert_eq!(said.matches("not explained").count(), 1, "{said}");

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
    let fitted = hrpd(&folder, &args);
    let said = String::from_utf8(fitted.stdout).unwrap();
    assert!(fitted.status.success(), "{said}");
    let mut after = said
        .lines()
        .skip_while(|line| !line.contains("space groups"));
    let first = after.nth(1).unwrap();
    assert!(first.contains("P 6/m m m"), "{said}");
    let text = std::fs::read_to_string(folder.join("fit.json")).unwrap();
    assert!(text.contains("found/a"), "{said}");

    let kept = hrpd(&folder, &["peaks", "a.toml", "--save", "p.json"]);
    assert!(kept.status.success());
    let one = ["index", "p.json", "--threads", "2", "--systems", "cubic"];
    let none = hrpd(&folder, &one);
    let said = String::from_utf8(none.stdout).unwrap();
    assert_eq!(none.status.code(), Some(2), "{said}");
    assert!(said.contains("NOTE: no cell explains the peaks"), "{said}");
    assert!(!said.contains("peaks found"), "{said}");

    let wrong = hrpd(&folder, &["index", "p.json", "--systems", "round"]);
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
    let refused = hrpd(&folder, &args);
    assert!(!refused.status.success());
    assert!(!folder.join("no.json").exists());
}
