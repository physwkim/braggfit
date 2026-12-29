#[path = "../../braggfit-io/tests/support/scratch.rs"]
mod scratch;

use std::path::Path;
use std::process::Command;

#[test]
fn a_polyhedron_is_listed_with_its_corners_and_contacts() {
    let input = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/tiny.toml");
    let run = |options: &[&str]| {
        let mut command = Command::new(env!("CARGO_BIN_EXE_braggfit"));
        let command = command.arg("polyhedra").arg(&input).args(options);
        command.output().unwrap()
    };
    let done = run(&["--centre", "Pb", "--corners", "O, S", "--reach", "4.5"]);
    let said = String::from_utf8_lossy(&done.stderr);
    assert!(done.status.success(), "{said}");
    let text = String::from_utf8(done.stdout).unwrap();
    for part in ["Pb1 with ", "volume ", "mean distance ", "Pb – O: "] {
        assert!(text.contains(part), "{part} in {text}");
    }
    let file = scratch::folder().join("sulfur.dat");
    let path = file.to_str().unwrap();
    let options = ["--centre", "S", "--reach", "3.2"];
    let done = run(&[&options[..], &["--shape", path]].concat());
    let said = String::from_utf8_lossy(&done.stderr);
    assert!(done.status.success(), "{said}");
    let listed = String::from_utf8(done.stdout).unwrap();
    let lengths: Vec<f64> = (listed.lines())
        .filter_map(|line| line.strip_prefix("    ")?.split_once(" Å")?.0.parse().ok())
        .collect();
    let text = std::fs::read_to_string(&file).unwrap();
    let lines: Vec<&str> = text.lines().filter(|own| !own.starts_with('!')).collect();
    assert!(lines[0].starts_with("$ "));
    assert_eq!(lines[1..4], ["4 1", "1 2 3 4", "S1"], "{text}");
    let places: Vec<[f64; 3]> = (lines[4..].iter())
        .map(|line| {
            let own: Vec<f64> = (line.split_whitespace().skip(1))
                .map(|word| word.parse().unwrap())
                .collect();
            own.try_into().unwrap()
        })
        .collect();
    assert_eq!((places.len(), places[0]), (5, [0.0; 3]));
    for (place, length) in places[1..].iter().zip(lengths) {
        let own = place.iter().map(|x| x * x).sum::<f64>().sqrt();
        assert!((own - length).abs() < 1.0e-4, "{own} {length}");
    }
    for (reach, about) in [
        ("3.2", "one number of corners"),
        ("1", "no such neighbours"),
    ] {
        let done = run(&["--reach", reach, "--shape", path]);
        let said = String::from_utf8_lossy(&done.stderr);
        assert!(!done.status.success() && said.contains(about), "{said}");
    }
    assert!(!text.contains("from "), "{text}");
    let done = run(&["--corners", "O", "--reach", "4.5", "--step", "0.1"]);
    let text = String::from_utf8(done.stdout).unwrap();
    assert!(text.contains("  from "), "{text}");
    let done = run(&["--centre", "Xe"]);
    let said = String::from_utf8_lossy(&done.stderr);
    assert!(
        !done.status.success() && said.contains("no atom Xe"),
        "{said}"
    );
}
