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
    let mut command = Command::new(env!("CARGO_BIN_EXE_hrpd"));
    let done = command.arg("valences").arg(input).args(options);
    let done = done.output().unwrap();
    let said = String::from_utf8_lossy(&done.stderr).into_owned();
    (done, said)
}

#[test]
fn a_pair_by_hand_goes_before_the_table() {
    let table = Path::new(env!("CARGO_TARGET_TMPDIR")).join("made-valences.cif");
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
    let mut command = Command::new(env!("CARGO_BIN_EXE_hrpd"));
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
