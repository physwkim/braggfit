use std::path::Path;
use std::process::Command;

#[test]
fn a_polyhedron_is_listed_with_its_corners_and_contacts() {
    let input = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/tiny.toml");
    let run = |options: &[&str]| {
        let mut command = Command::new(env!("CARGO_BIN_EXE_hrpd"));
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
