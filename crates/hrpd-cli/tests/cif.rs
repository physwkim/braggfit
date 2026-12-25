use std::path::Path;
use std::process::Command;

use hrpd_engine::Coordination;
use hrpd_mcp::drawing::{Look, drawing};
use hrpd_mcp::view::structure;

#[test]
fn the_structure_is_that_of_the_project() {
    let input = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/tiny.toml");
    let run = |options: &[&str]| {
        let mut command = Command::new(env!("CARGO_BIN_EXE_hrpd"));
        let command = command.arg("cif").arg(&input).args(options);
        command.output().unwrap()
    };
    let printed = run(&[]);
    let said = String::from_utf8_lossy(&printed.stderr);
    assert!(printed.status.success(), "{said}");
    let project = hrpd_cli::open(&input).unwrap().1;
    let known = structure(&project.snapshot(), None, None).unwrap();
    assert_eq!(String::from_utf8(printed.stdout).unwrap(), known);

    let path = Path::new(env!("CARGO_TARGET_TMPDIR")).join("structure.cif");
    let done = run(&["--phase", "g", "--out", path.to_str().unwrap()]);
    assert!(done.status.success() && done.stdout.is_empty());
    assert_eq!(std::fs::read_to_string(&path).unwrap(), known);

    let done = run(&["--phase", "other"]);
    let said = String::from_utf8_lossy(&done.stderr);
    assert!(!done.status.success() && said.contains("other"), "{said}");
}

#[test]
fn a_drawing_is_that_of_the_project() {
    let input = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/tiny.toml");
    let folder = Path::new(env!("CARGO_TARGET_TMPDIR"));
    let look = Look {
        cells: Some([1, 2, 1]),
        bonds: Some(Coordination {
            centre: Some("Pb".into()),
            corners: vec!["O".into()],
            reach: 3.0,
        }),
        ..Look::default()
    };
    let project = hrpd_cli::open(&input).unwrap().1;
    for file in [
        "drawn.vesta",
        "drawn.fst",
        "drawn.mcif",
        "drawn.sch",
        "drawn.dat",
    ] {
        let path = folder.join(file);
        let done = Command::new(env!("CARGO_BIN_EXE_hrpd"))
            .arg("draw")
            .arg(&input)
            .args(["--phase", "g", "--cells", "1", "2", "1", "--reach", "3"])
            .args(["--centre", "Pb", "--corners", "O", "--out"])
            .arg(&path)
            .output()
            .unwrap();
        let said = String::from_utf8_lossy(&done.stderr);
        assert!(done.status.success(), "{said}");
        let known = drawing(&project, None, None, &look, &path).unwrap();
        assert_eq!(std::fs::read_to_string(&path).unwrap(), known.text);
        let printed = String::from_utf8(done.stdout).unwrap();
        assert_eq!(printed.trim_end(), known.about);
    }
}
