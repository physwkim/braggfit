use std::path::Path;
use std::process::{Command, Output};

fn density(options: &[&str]) -> Output {
    let input = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/tiny.toml");
    let mut command = Command::new(env!("CARGO_BIN_EXE_hrpd"));
    command.arg("density").arg(input).args(options);
    command.output().unwrap()
}

#[test]
fn the_name_of_the_file_says_whether_it_is_the_map_or_its_peaks() {
    let written = |name: &str| {
        let path = Path::new(env!("CARGO_TARGET_TMPDIR")).join(name);
        let path = path.to_str().unwrap();
        let done = density(&["--map", "calculated", "--peaks", "2", "--out", path]);
        let said = String::from_utf8_lossy(&done.stderr).into_owned();
        (done.status.success(), said, path.to_owned())
    };
    let (done, said, path) = written("density-map.ccp4");
    assert!(done, "{said}");
    assert_eq!(&std::fs::read(path).unwrap()[208..212], b"MAP ");
    let (done, said, path) = written("density-peaks.txt");
    assert!(done, "{said}");
    let printed = density(&["--map", "calculated", "--peaks", "2"]).stdout;
    assert!(printed.starts_with(b"# calculated map of "));
    assert_eq!(std::fs::read(path).unwrap(), printed);
    let vectors = density(&["--map", "patterson_calculated", "--peaks", "2"]).stdout;
    let vectors = String::from_utf8(vectors).unwrap();
    assert!(vectors.contains(" pair distance length\n"), "{vectors}");
    assert!(vectors.contains(" origin 0.000 0.000\n"), "{vectors}");
    let (done, said, _) = written("density.dat");
    assert!(!done && said.contains(".ccp4"), "{said}");
}
