#[path = "../../braggfit-io/tests/support/scratch.rs"]
mod scratch;

use std::path::Path;
use std::process::{Command, Output};

const TABLE: &str = "data_made
loop_
_valence_param_atom_1
_valence_param_atom_1_valence
_valence_param_atom_2
_valence_param_atom_2_valence
_valence_param_Ro
_valence_param_B
_valence_param_ref_id
Pb 2 O -2 2.0 0.4 made
S 6 O -2 1.6 0.4 made
";

fn valences(options: &[&str]) -> (Output, String) {
    let input = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/tiny.toml");
    let mut command = Command::new(env!("CARGO_BIN_EXE_braggfit"));
    let done = command.arg("valences").arg(input).args(options);
    let done = done.output().unwrap();
    let said = String::from_utf8_lossy(&done.stderr).into_owned();
    (done, said)
}

#[test]
fn a_pair_by_hand_goes_before_the_table() {
    let table = scratch::folder().join("made-valences.cif");
    std::fs::write(&table, TABLE).unwrap();
    let table = table.to_str().unwrap();
    let charges = ["--charges", "Pb=2, S=6, O=-2"];
    let (by_table, said) = valences(&[&charges[..], &["--table", table]].concat());
    assert!(by_table.status.success(), "{said}");
    let text = String::from_utf8(by_table.stdout).unwrap();
    assert!(
        text.contains("# Pb2+ O2-: r0 2 Å, b 0.4 Å, source made"),
        "{text}"
    );
    let (by_hand, said) =
        valences(&[&charges[..], &["--table", table, "--pair", "Pb2+ O2- 2.1"]].concat());
    assert!(by_hand.status.success(), "{said}");
    let text = String::from_utf8(by_hand.stdout).unwrap();
    assert!(text.contains("r0 2.1 Å, b 0.37 Å, given by hand"), "{text}");
    assert_eq!(
        text.matches("global instability index").count(),
        4,
        "{text}"
    );
}

#[test]
fn charges_are_found_as_valences_takes_them() {
    let input = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/tiny.toml");
    let mut command = Command::new(env!("CARGO_BIN_EXE_braggfit"));
    let done = command.arg("charges").arg(input).output().unwrap();
    let text = String::from_utf8(done.stdout).unwrap();
    // No oxygen is near the sulphur of this made-up crystal.
    assert!(text.contains("O=-2, Pb=4, S=-2  # neutral"), "{text}");
    assert!(text.contains("a guess: O2-"), "{text}");
}

#[test]
fn what_is_missing_is_named() {
    let (done, said) = valences(&["--charges", "Pb=2"]);
    assert!(
        !done.status.success() && said.contains("the charge of S1, O1"),
        "{said}"
    );
    let (done, said) = valences(&["--charges", "Pb=2, S=6, O=-2"]);
    assert!(
        !done.status.success() && said.contains("Pb2+ O2-, S6+ O2-"),
        "{said}"
    );
}

#[test]
fn many_structures_stand_side_by_side() {
    let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("../braggfit-engine/tests/data");
    let made = scratch::folder();
    let broken = made.join("broken.cif");
    std::fs::write(&broken, "data_broken\n").unwrap();
    let survey = |options: &[&str]| {
        let mut command = Command::new(env!("CARGO_BIN_EXE_braggfit"));
        command.arg("survey").arg(data.join("fluorite.cif"));
        command.arg(data.join("zincite.cif")).arg(&broken);
        command.args(options).output().unwrap()
    };
    let pairs = ["--pair", "Ca2+ F- 1.842"];
    let done = survey(&[&pairs[..], &["--map", "--step", "0.5"]].concat());
    assert!(done.status.success(), "{done:?}");
    let text = String::from_utf8(done.stdout).unwrap();
    let line = |file: &str| {
        let found = text.lines().filter(|line| line.contains(file));
        found.map(str::to_owned).collect::<Vec<_>>()
    };
    assert!(line("fluorite.cif")[0].contains("Ca=2, F=-1"), "{text}");
    assert!(line("zincite.cif")[1].contains("Zn2+ O2-"), "{text}");
    assert!(line("broken.cif").len() == 2, "{text}");
    assert!(text.contains("# 2 of 3 structures"), "{text}");

    let table = made.join("survey.csv");
    let done = survey(&["--out", table.to_str().unwrap()]);
    assert!(done.status.success() && done.stdout.is_empty(), "{done:?}");
    let table = std::fs::read_to_string(table).unwrap();
    assert_eq!(table.lines().count(), 4, "{table}");
    let widths = table.lines().next().unwrap().split(',').count();
    assert_eq!(widths, 15);

    // The ion is for a map.
    assert!(!survey(&["--ion", "F-"]).status.success());
}
