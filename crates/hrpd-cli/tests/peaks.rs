//! `hrpd peaks` from a file of data to a saved list.

use std::path::Path;
use std::process::{Command, Output};

fn hrpd(folder: &Path, args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_hrpd"))
        .args(args)
        .current_dir(folder)
        .output()
        .unwrap()
}

/// The place and whether it is used, of each line of a table.
fn table(path: &Path) -> Vec<(f64, bool)> {
    let text = std::fs::read_to_string(path).unwrap();
    let lines = text.lines().filter(|line| !line.starts_with('#'));
    let read = |line: &str| {
        let line: Vec<f64> = line.split(' ').map(|n| n.parse().unwrap()).collect();
        (line[0], line[8] == 1.0)
    };
    lines.map(read).collect()
}

#[test]
fn the_peaks_are_found_changed_and_kept_in_the_project() {
    let folder = Path::new(env!("CARGO_TARGET_TMPDIR")).join("peaks-cli");
    std::fs::create_dir_all(&folder).unwrap();
    let truth = [15.02, 21.37, 30.555, 38.4];
    let points = (0..1500).map(|i| {
        let at = 10.0 + 0.02 * f64::from(i);
        let top = |place: &f64| 4000.0 * (-((at - place) / 0.06f64).powi(2)).exp();
        let count = 80.0 + f64::from(i * 37 % 7) + truth.iter().map(top).sum::<f64>();
        format!("{at:.2} {count:.0}\n")
    });
    std::fs::write(folder.join("data.xy"), points.collect::<String>()).unwrap();
    let text = "[data]\nfile = \"data.xy\"\nsampling = \"point\"\n\
                weighting = \"sqrt\"\n[instrument]\nwavelength = 1.2\npolarization = 0.5\n\
                [model]\nbackground_terms = 2\n";
    std::fs::write(folder.join("a.toml"), text).unwrap();

    let ok = |args: &[&str]| {
        let done = hrpd(&folder, args);
        let said = String::from_utf8_lossy(&done.stderr);
        assert!(done.status.success(), "{args:?}: {said}");
        String::from_utf8(done.stdout).unwrap()
    };
    let to = ["--table", "found.txt", "--save", "found.h5"];
    let said = ok(&[&["peaks", "a.toml"][..], &to].concat());
    assert!(said.contains("4 peaks, 4 used"), "{said}");
    let found = table(&folder.join("found.txt"));
    assert_eq!(found.len(), 4, "{said}");
    for ((at, used), place) in found.iter().zip(truth) {
        assert!((at - place).abs() < 0.002 && *used, "{said}");
    }

    let to = ["--keep", "--unused", "2", "--table", "found.dic"];
    ok(&[&["peaks", "found.h5"][..], &to].concat());
    let input = std::fs::read_to_string(folder.join("found.dic")).unwrap();
    let place = |line: &str| line.split(' ').next()?.parse::<f64>().ok();
    let places: Vec<f64> = input.lines().skip(5).filter_map(place).collect();
    assert_eq!(places.len(), 3, "{input}");
    for (at, place) in places.iter().zip([truth[0], truth[2], truth[3]]) {
        assert!((at - place).abs() < 0.002, "{input}");
    }

    let smooth = |by| {
        let to = ["--smooth", by, "--table", "smooth.txt"];
        hrpd(&folder, &[&["peaks", "a.toml"][..], &to].concat())
    };
    assert!(smooth("polynomial:7").status.success());
    let smoothed = table(&folder.join("smooth.txt"));
    assert_eq!(smoothed.len(), 4);
    for ((at, _), (plain, _)) in smoothed.iter().zip(&found) {
        assert!((at - plain).abs() < 0.001, "{at} {plain}");
    }
    for wrong in ["polynomial:6", "fourier", "mean:5"] {
        assert!(!smooth(wrong).status.success(), "{wrong}");
    }

    let to = ["--keep", "--williamson-hall", "found.whp"];
    let said = ok(&[&["peaks", "found.h5"][..], &to].concat());
    assert!(said.contains("Williamson-Hall: size "), "{said}");
    assert!(said.contains("average of size and strain: size "), "{said}");
    assert!(
        said.contains("with that of the instrument in them"),
        "{said}"
    );
    let points = std::fs::read_to_string(folder.join("found.whp")).unwrap();
    assert_eq!(points.lines().count(), 4);
    for wrong in [
        &["--without-instrument"][..],
        &["--williamson-hall", "found.txt"],
    ] {
        let done = hrpd(&folder, &[&["peaks", "found.h5", "--keep"], wrong].concat());
        assert!(!done.status.success(), "{wrong:?}");
    }

    let law = ["--refine", "W,V", "--hold", "U=0,X=0,Y=0"];
    let to = [
        "--widths",
        "widths.irf",
        "--to-pattern",
        "--save",
        "widths.h5",
    ];
    let said = ok(&[&["peaks", "found.h5", "--keep"][..], &law, &to].concat());
    assert!(said.contains("widths of the instrument"), "{said}");
    // exp(−(x/0.06)²) has a variance of 0.06²/2 at every place.
    let shown = said
        .lines()
        .find(|line| line.trim_start().starts_with("W "));
    let shown = shown.unwrap().split_whitespace().nth(1).unwrap();
    let variance: f64 = shown.split('(').next().unwrap().parse().unwrap();
    assert!((variance - 0.0018).abs() < 2.0e-5, "{said}");
    let text = std::fs::read_to_string(folder.join("widths.irf")).unwrap();
    assert!(text.contains("fitted to 4 peaks"), "{text}");
    let params = ok(&["params", "widths.h5"]);
    let own = params
        .lines()
        .find(|line| line.contains("/W ") || line.starts_with("W "));
    assert!(own.unwrap().contains("0.0018"), "{params}");
    for (wrong, why) in [
        (&["--refine", "W"][..], "--widths"),
        (&["--widths", "w.irf", "--refine", "Q"], "Q is none of"),
        (&["--widths", "w.irf", "--hold", "U"], "as V=0"),
        (&["--widths", "w.irf", "--each", "sigma"], "times of flight"),
        (&["--widths", "w.txt", "--refine", "W"], ".irf or .json"),
        (&["--widths", "w.irf", "--to-pattern"], "--save"),
    ] {
        let done = hrpd(&folder, &[&["peaks", "found.h5", "--keep"], wrong].concat());
        let said = String::from_utf8_lossy(&done.stderr);
        assert!(!done.status.success() && said.contains(why), "{said}");
    }

    let change = [
        "--unused", "4", "--within", "3=0.004", "--remove", "1,2", "--add", "21.4",
    ];
    let to = ["--table", "kept.txt", "--save", "kept.json"];
    let said = ok(&[&["peaks", "found.h5", "--keep"][..], &change, &to].concat());
    let kept = table(&folder.join("kept.txt"));
    assert_eq!(kept.len(), 3, "{said}");
    assert!((kept[0].0 - truth[1]).abs() < 0.002, "{said}");
    let used: Vec<bool> = kept.iter().map(|(_, used)| *used).collect();
    assert_eq!(used, [true, true, false], "{said}");
    assert_eq!(said.matches("within 0.004").count(), 1, "{said}");
    let again = ok(&["peaks", "kept.json", "--keep"]);
    assert_eq!(again, said);

    let refused = hrpd(&folder, &["peaks", "found.h5", "--keep", "--remove", "9"]);
    let said = String::from_utf8_lossy(&refused.stderr);
    assert!(said.contains("no peak 9"), "{said}");
}
