//! `braggfit peaks` from a file of data to a saved list.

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
    let folder = scratch::folder().join("peaks-cli");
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
        let done = braggfit(&folder, args);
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

    let on = |threads| ok(&["peaks", "a.toml", "--add", "25", "--threads", threads]);
    assert_eq!(on("1"), on("8"));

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
        braggfit(&folder, &[&["peaks", "a.toml"][..], &to].concat())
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
        let done = braggfit(&folder, &[&["peaks", "found.h5", "--keep"], wrong].concat());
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
        let done = braggfit(&folder, &[&["peaks", "found.h5", "--keep"], wrong].concat());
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

    let refused = braggfit(&folder, &["peaks", "found.h5", "--keep", "--remove", "9"]);
    let said = String::from_utf8_lossy(&refused.stderr);
    assert!(said.contains("no peak 9"), "{said}");
}

#[test]
fn widths_over_times_go_to_a_file_for_the_pulse_of_the_pattern() {
    let folder = scratch::folder().join("widths-of-times");
    std::fs::create_dir_all(&folder).unwrap();
    let place = |n: i32| 5000.0 * 1.7 * 1.1f64.powi(n);
    let row = |i: i32| {
        let at = 8000.0 + 4.0 * f64::from(i);
        let peak = |n: i32| {
            // σ² = 100 d², and three times that of one peak.
            let wide = if n == 4 { 3.0 } else { 1.0 };
            let variance = wide * 100.0 * (place(n) / 5000.0).powi(2);
            5000.0 * (-0.5 * (at - place(n)).powi(2) / variance).exp()
        };
        let count = 90.0 + (0..8).map(peak).sum::<f64>();
        format!("{at} {count:.3} {:.3}\n", count.sqrt())
    };
    let rows: String = (0..2600).map(row).collect();
    std::fs::write(folder.join("times.xye"), rows).unwrap();
    let input = "[model]\nbackground_terms = 2\n[data]\nfile = \"times.xye\"\nsampling = \"point\"\n\
                 [instrument]\nradiation = \"neutron\"\n[instrument.time_of_flight]\n\
                 two_theta = 90\ndif_c = 5000\npulse = \"symmetric\"\n";
    std::fs::write(folder.join("times.toml"), input).unwrap();
    let asked = "peaks times.toml --widths t.irf --refine sigma1 --hold gamma1=0 --each sigma \
                 --to-pattern --save t.h5";
    let args: Vec<&str> = asked.split_whitespace().collect();
    let done = braggfit(&folder, &args);
    let error = String::from_utf8_lossy(&done.stderr);
    assert!(done.status.success(), "{error}");
    let said = String::from_utf8(done.stdout).unwrap();
    let mut single = said.lines().skip_while(|line| !line.contains("sigma²"));
    assert!(single.next().unwrap().contains("gamma"), "{said}");
    let single: Vec<[f64; 2]> = (single.take(8))
        .map(|line| {
            let mut own = line.split_whitespace().map(|own| {
                let own = own.split('(').next().unwrap();
                own.parse::<f64>().unwrap()
            });
            [own.next().unwrap(), own.next().unwrap()]
        })
        .collect();
    for (n, [d, variance]) in single.iter().enumerate() {
        let wide = if n == 4 { 3.0 } else { 1.0 };
        assert!(
            (variance / (wide * 100.0 * d * d) - 1.0).abs() < 0.03,
            "{said}"
        );
    }
    let text = std::fs::read_to_string(folder.join("t.irf")).unwrap();
    assert!(
        text.contains("NPROF 7") && text.contains("LISTSIGGAM 8"),
        "{text}"
    );
    let done = braggfit(&folder, &["resolution", "t.h5", "--out", "again.irf"]);
    assert!(done.status.success(), "{done:?}");
    let again = std::fs::read_to_string(folder.join("again.irf")).unwrap();
    assert!(again.contains("LISTSIGGAM 100"), "{again}");
}
