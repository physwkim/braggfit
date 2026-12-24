//! What the command line does with a crystal and no project.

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
fn intensities_of_a_crystal_are_merged() {
    let folder = Path::new(env!("CARGO_TARGET_TMPDIR")).join("crystal-cli");
    std::fs::create_dir_all(&folder).unwrap();
    // By hand: weights 1 and 1/4 give 102 with an esd of 4.
    let list = "x 0.001 0.002 0.003 100.0 1.0\ny-0.001-0.002 0.003 110.0 2.0\n\
                z 0.001 0.000 0.000  50.0 5.0\n";
    std::fs::write(folder.join("a.dat"), list).unwrap();
    let args = [
        "reduce",
        "a.dat",
        "--format",
        "(1x,3f6.3,2f6.1)",
        "--group",
        "mmm",
        "--cell",
        "5 6 7 90 90 90",
        "--transform",
        "1000 0 0; 0 1000 0; 0 0 1000",
        "--out",
        "merged.txt",
    ];
    let done = hrpd(&folder, &args);
    let said = String::from_utf8(done.stdout).unwrap();
    let error = String::from_utf8(done.stderr).unwrap();
    assert!(done.status.success(), "{error}");
    assert!(said.contains("merged by P m m m\n"), "{said}");
    assert!(said.contains("3 observations, 3 used, 2 unique"), "{said}");
    let merged = std::fs::read_to_string(folder.join("merged.txt")).unwrap();
    let line = (merged.lines())
        .find(|line| line.split_whitespace().next() == Some("1") && line.contains(" 3 "));
    let last: Vec<f64> = (line.unwrap().split_whitespace())
        .map(|word| word.parse().unwrap())
        .collect();
    assert_eq!(last[..3], [1.0, 2.0, 3.0], "{merged}");
    assert!((last[3] - 102.0).abs() < 1.0e-3 && (last[4] - 4.0).abs() < 1.0e-3);

    let alone = hrpd(&folder, &["reduce", "merged.txt", "--format", "columns"]);
    assert!(!alone.status.success());
    let error = String::from_utf8(alone.stderr).unwrap();
    assert!(error.contains("cell") && error.contains("group"), "{error}");
}

#[test]
fn a_twin_law_is_printed_as_reduce_takes_it() {
    let folder = Path::new(env!("CARGO_TARGET_TMPDIR"));
    let cell = ["--cell", "5 5 5 90 90 90", "--group"];
    let run = |more: &[&str]| hrpd(folder, &[&["twins"][..], &cell, more].concat());
    let done = run(&["F m -3 m", "--index", "3"]);
    let said = String::from_utf8(done.stdout).unwrap();
    assert!(said.contains("180.00° about [1 1 1], reticular"), "{said}");
    let line = said
        .lines()
        .find_map(|line| line.split_once("to the twin: "));
    let law = hrpd_crystal::input::matrix(line.unwrap().1).unwrap();
    assert!((law[0][0] + 1.0 / 3.0).abs() < 1.0e-12);

    let refused = run(&["P 21/x"]);
    assert!(!refused.status.success());
}
