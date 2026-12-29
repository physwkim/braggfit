//! The first column of what `braggfit calc` writes is named after the axis of the pattern.

#[path = "../../braggfit-io/tests/support/scratch.rs"]
mod scratch;

use std::path::Path;
use std::process::Command;

#[test]
fn the_first_column_has_the_name_of_the_axis() {
    let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
    let tiny = std::fs::read_to_string(data.join("tiny.toml")).unwrap();
    let folder = scratch::folder().join("columns");
    std::fs::create_dir_all(&folder).unwrap();
    let times: String = (0..200)
        .map(|i| format!("{} 100 10\n", 10000 + 20 * i))
        .collect();
    std::fs::write(folder.join("times.dat"), times).unwrap();
    let optics = "wavelength = 1.2\npolarization = 0.5";
    let bank = "radiation = \"neutron\"\n[instrument.time_of_flight]\ntwo_theta = 90\n\
                dif_c = 5000\npulse = \"back_to_back\"";
    let detector = "shape = { name = \"split_pseudo_voigt\", instrument = { sigma0 = 1e-3 } }\n\
                    [instrument.energy_dispersive]\ntwo_theta = 14";
    let list = "file = \"crystal.hkl\"\nintensities = { format = \"hklf5\", phase = \"g\" }";
    for (name, input) in [
        ("two_theta", tiny.clone()),
        ("energy_kev", tiny.replace(optics, detector)),
        (
            "time_us",
            tiny.replace(optics, bank)
                .replace("tiny.xye", folder.join("times.dat").to_str().unwrap()),
        ),
        (
            "number",
            tiny.replace("file = \"tiny.xye\"\nsampling = \"point\"", list)
                .replace("\npolarization = 0.5", "")
                .replace("background_terms = 2", "background_terms = 0"),
        ),
    ] {
        let input = input
            .replace("\"tiny.", &format!("\"{}/tiny.", data.display()))
            .replace("\"crystal.", &format!("\"{}/crystal.", data.display()))
            .replace("\"../", &format!("\"{}/../", data.display()));
        let [file, out, used] =
            ["toml", "calc", "data"].map(|end| folder.join(format!("{name}.{end}")));
        std::fs::write(&file, input).unwrap();
        let done = Command::new(env!("CARGO_BIN_EXE_braggfit"))
            .arg("calc")
            .arg(&file)
            .arg("--out")
            .arg(&out)
            .arg("--data")
            .arg(&used)
            .output()
            .unwrap();
        let error = String::from_utf8_lossy(&done.stderr);
        assert!(done.status.success(), "{name}: {error}");
        for written in [out, used] {
            let text = std::fs::read_to_string(written).unwrap();
            let header = text.lines().next().unwrap().trim_start_matches(['#', ' ']);
            assert!(header.starts_with(name), "{header}");
        }
    }
}

#[test]
fn a_g_of_r_is_not_read_as_a_pattern_over_angles() {
    let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
    let folder = scratch::folder().join("misplaced");
    std::fs::create_dir_all(&folder).unwrap();
    let points: String = (1..50)
        .map(|i| format!("{} 0.1\n", 0.1 * f64::from(i)))
        .collect();
    std::fs::write(folder.join("made.gr"), points).unwrap();
    let input = std::fs::read_to_string(data.join("tiny.toml")).unwrap();
    let input = input
        .replace("tiny.xye", "made.gr")
        .replace("\"tiny.", &format!("\"{}/tiny.", data.display()))
        .replace("\"../", &format!("\"{}/../", data.display()));
    std::fs::write(folder.join("own.toml"), input).unwrap();
    let done = Command::new(env!("CARGO_BIN_EXE_braggfit"))
        .arg("calc")
        .arg(folder.join("own.toml"))
        .arg("--out")
        .arg(folder.join("own.calc"))
        .output()
        .unwrap();
    assert!(!done.status.success());
    let told = String::from_utf8_lossy(&done.stderr);
    assert!(told.contains("made.gr: the file is a G(r)"), "{told}");
}

#[test]
fn an_input_names_the_bank_of_its_file() {
    let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
    let tiny = std::fs::read_to_string(data.join("tiny.toml")).unwrap();
    let folder = scratch::folder().join("bank-of-input");
    std::fs::create_dir_all(&folder).unwrap();
    let bank = |own: u32| {
        let line = |i| format!("{} 0.{own} 0.01\n", 10000 + 20 * i);
        format!(
            "BANK {own} 200 200 FXYE\n{}",
            (0..200).map(line).collect::<String>()
        )
    };
    std::fs::write(
        folder.join("banks.gss"),
        format!("made up\n{}{}", bank(1), bank(2)),
    )
    .unwrap();
    let flight = "radiation = \"neutron\"\n[instrument.time_of_flight]\ntwo_theta = 90\n\
                  dif_c = 5000\npulse = \"back_to_back\"";
    let calc = |named: &str| {
        let input = tiny
            .replace("wavelength = 1.2\npolarization = 0.5", flight)
            .replace(
                "file = \"tiny.xye\"",
                &format!("file = \"banks.gss\"\n{named}"),
            )
            .replace("\"../", &format!("\"{}/../", data.display()));
        std::fs::write(folder.join("banks.toml"), input).unwrap();
        let done = Command::new(env!("CARGO_BIN_EXE_braggfit"))
            .args([
                "calc",
                "banks.toml",
                "--data",
                "used.csv",
                "--out",
                "out.csv",
            ])
            .current_dir(&folder)
            .output()
            .unwrap();
        let told = String::from_utf8_lossy(&done.stderr).into_owned();
        done.status.success().then_some(()).ok_or(told)
    };
    let told = calc("").unwrap_err();
    assert!(told.contains("fullprof:14,2"), "{told}");
    calc("as = \"fullprof:14,2\"").unwrap();
    let used = std::fs::read_to_string(folder.join("used.csv")).unwrap();
    let first = used.lines().nth(1).unwrap();
    let values: Vec<f64> = first
        .split(|c: char| c == ',' || c.is_whitespace())
        .filter_map(|word| word.parse().ok())
        .collect();
    assert_eq!(values[..2], [10000.0, 200.0], "{first}");
}
