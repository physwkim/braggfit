//! `braggfit absences` on a list of profile matching.

#[path = "../../braggfit-io/tests/support/scratch.rs"]
mod scratch;

use std::fmt::Write as _;
use std::process::Command;

#[test]
fn a_list_gives_its_groups() {
    let mut text = "a title\nh k l\n".to_owned();
    for (at, l) in (1..9).enumerate() {
        // A screw axis along c.
        let counts = if l % 2 == 0 { 100.0 } else { 0.2 };
        let place = 5.0 * (at as f64 + 1.0);
        let _ = writeln!(text, "0 0 {l} 2 {counts} 1.0 {place} 0.05");
    }
    let folder = scratch::folder().join("absences");
    std::fs::create_dir_all(&folder).unwrap();
    std::fs::write(folder.join("own.hkl"), text).unwrap();
    let run = |more: &[&str]| {
        let mut command = Command::new(env!("CARGO_BIN_EXE_braggfit"));
        let out = command.current_dir(&folder).args(["absences", "own.hkl"]);
        out.args(more).output().unwrap()
    };
    let told = run(&["--system", "tetragonal", "--primitive"]);
    let shown = String::from_utf8(told.stdout).unwrap();
    assert!(
        shown.starts_with("tetragonal: 8 reflections at 8 places, 4 seen"),
        "{shown}"
    );
    assert!(shown.contains("P 42/"), "{shown}");
    assert!(!shown.contains(" I "), "{shown}");

    let told = run(&[]);
    let reason = String::from_utf8(told.stderr).unwrap();
    assert!(reason.contains("needs the crystal system"), "{reason}");
}
