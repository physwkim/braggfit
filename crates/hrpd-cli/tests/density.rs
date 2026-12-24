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
    let (done, said, path) = written("density-map.grd");
    assert!(done, "{said}");
    let drawn = Path::new(&path).with_file_name("density-map.vesta");
    let input = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/tiny.toml");
    let done = Command::new(env!("CARGO_BIN_EXE_hrpd"))
        .arg("draw")
        .arg(input)
        .args(["--map", "density-map.grd", "--out"])
        .arg(&drawn)
        .output()
        .unwrap();
    assert!(done.status.success(), "{done:?}");
    let text = std::fs::read_to_string(drawn).unwrap();
    assert!(text.contains("\n+1.000000 density-map.grd\n"), "{text}");
    let (done, said, path) = written("density-peaks.txt");
    assert!(done, "{said}");
    let printed = density(&["--map", "calculated", "--peaks", "2"]).stdout;
    assert!(printed.starts_with(b"# calculated map of "));
    assert_eq!(std::fs::read(path).unwrap(), printed);
    let vectors = density(&["--map", "patterson_calculated", "--peaks", "2"]).stdout;
    let vectors = String::from_utf8(vectors).unwrap();
    assert!(vectors.contains(" pair distance length\n"), "{vectors}");
    assert!(vectors.contains(" origin 0.000 0.000\n"), "{vectors}");
    let (done, said, _) = written("density.mem");
    assert!(!done && said.contains("observed or a difference"), "{said}");
    let path = Path::new(env!("CARGO_TARGET_TMPDIR")).join("entropy.mem");
    let done = density(&["--map", "observed", "--out", path.to_str().unwrap()]);
    assert!(done.status.success(), "{done:?}");
    let text = std::fs::read_to_string(path).unwrap();
    assert!(
        text.contains("\n# h k l, F: real, imaginary, esd\n"),
        "{text}"
    );
    let (done, said, _) = written("density.dat");
    assert!(!done && said.contains(".ccp4"), "{said}");
}

#[test]
fn reflections_go_out_for_charge_flipping() {
    let input = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/tiny.toml");
    let path = Path::new(env!("CARGO_TARGET_TMPDIR")).join("flip.inflip");
    let mut command = Command::new(env!("CARGO_BIN_EXE_hrpd"));
    let done = command
        .arg("reflections")
        .arg(input)
        .arg("--out")
        .arg(&path);
    let done = done.output().unwrap();
    assert!(done.status.success(), "{done:?}");
    let text = std::fs::read_to_string(path).unwrap();
    assert!(
        text.contains("\nperform CF\n") && text.ends_with("\nendf\n"),
        "{text}"
    );
}

#[test]
fn a_plane_is_printed_drawn_and_written() {
    let plane = [
        "--map",
        "calculated",
        "--plane",
        "1,-1,0",
        "--height",
        "0.5",
    ];
    let printed = density(&plane);
    let said = String::from_utf8_lossy(&printed.stderr).into_owned();
    assert!(printed.status.success(), "{said}");
    let text = String::from_utf8(printed.stdout.clone()).unwrap();
    assert!(text.contains("# plane (1 -1 0) at 0.5;"), "{text}");
    assert!(!text.contains("-0.0000 ") && !text.contains("-0.00000 "));
    // hx + ky + lz of every point.
    for line in text.lines().filter(|line| !line.starts_with('#')) {
        let fields: Vec<f64> = line.split(' ').map(|x| x.parse().unwrap()).collect();
        assert!((fields[2] - fields[3] - 0.5).abs() < 3.0e-5, "{line}");
    }
    let write = |name: &str, more: &[&str]| {
        let path = Path::new(env!("CARGO_TARGET_TMPDIR")).join(name);
        let done = density(&[&plane, more, &["--out", path.to_str().unwrap()]].concat());
        let said = String::from_utf8_lossy(&done.stderr).into_owned();
        (done.status.success(), said, path)
    };
    let (done, said, path) = write("plane.txt", &[]);
    assert!(done, "{said}");
    assert_eq!(std::fs::read(path).unwrap(), printed.stdout);
    let (done, said, path) = write("plane.svg", &["--contour", "0.5"]);
    assert!(done, "{said}");
    let picture = std::fs::read_to_string(path).unwrap();
    assert!(picture.contains("plane (1 -1 0) at 0.5") && picture.contains("every 0.5 rms"));
    let (done, said, path) = write("plane.png", &[]);
    assert!(done, "{said}");
    assert!(std::fs::read(path).unwrap().starts_with(b"\x89PNG"));

    let (done, said, _) = write("plane.ccp4", &[]);
    assert!(!done && said.contains(".png"), "{said}");
    for (options, says) in [
        (&["--height", "1"][..], "--plane"),
        (&["--contour", "1"], "--plane"),
        (&["--plane", "1,1"], "1,1"),
        (&["--plane", "0,0,0"], "not all 0"),
        (&["--plane", "0,0,1", "--contour", "0"], "contour"),
    ] {
        let refused = density(options);
        let said = String::from_utf8_lossy(&refused.stderr).into_owned();
        assert!(!refused.status.success() && said.contains(says), "{said}");
    }
}
