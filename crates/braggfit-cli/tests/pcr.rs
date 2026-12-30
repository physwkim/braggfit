//! The program `braggfit-pcr`.

#[path = "../../braggfit-io/tests/support/scratch.rs"]
mod scratch;

use std::process::Command;

const LIST: &str = include_str!("../../braggfit-pcr/tests/data/list.pcr");
/// Made up.
const LINES: &str = "Made up\n(3i4,2f8.1,i4)\n 1.5000 0 1\n   1   0   0   -90.0     3.0   1\n   \
                     0   1   0    90.0     3.0   2\n   0   0   2   120.0     4.0   1\n";
const MOMENTS: &str = include_str!("../../braggfit-pcr/tests/data/magnetic.pcr");

#[test]
fn the_program_says_its_own_name_with_its_version() {
    let mut command = Command::new(env!("CARGO_BIN_EXE_braggfit-pcr"));
    let output = command.arg("--version").output().unwrap();
    let said = String::from_utf8(output.stdout).unwrap();
    assert_eq!(
        said.trim_end(),
        concat!("braggfit-pcr ", env!("CARGO_PKG_VERSION"))
    );
}

#[test]
fn the_program_names_its_option_for_the_table() {
    let folder = scratch::folder().join("table-option");
    std::fs::create_dir_all(&folder).unwrap();
    let [pcr, table, out] = ["a.pcr", "table.json", "out"].map(|name| folder.join(name));
    std::fs::write(&pcr, MOMENTS).unwrap();
    std::fs::write(&table, "MX2 0 0.5 20.0 0.25 6.0 0.125 2.0 0.125\n").unwrap();
    let said = |with_table: bool| {
        let mut command = Command::new(env!("CARGO_BIN_EXE_braggfit-pcr"));
        command.arg("convert").arg(&pcr).arg("--out").arg(&out);
        if with_table {
            command.arg("--magnetic-form-factors").arg(&table);
        }
        let output = command.output().unwrap();
        assert!(!output.status.success());
        String::from_utf8(output.stderr).unwrap()
    };
    assert!(said(false).contains("give it with --magnetic-form-factors"));
    assert!(said(true).contains("given with --magnetic-form-factors"));
    std::fs::write(&table, "10.0 5.0 1.0\n").unwrap();
    let refused = said(true);
    assert!(
        refused.contains("table.json: this is no table of magnetic form factors"),
        "{refused}"
    );
}

#[test]
fn a_list_of_intensities_is_converted() {
    let folder = scratch::folder().join("pcr-list");
    let _ = std::fs::remove_dir_all(&folder);
    std::fs::create_dir_all(&folder).unwrap();
    std::fs::write(folder.join("a.pcr"), LIST).unwrap();
    std::fs::write(folder.join("a.int"), LINES).unwrap();
    let run = |data: &[&str]| {
        let mut command = Command::new(env!("CARGO_BIN_EXE_braggfit-pcr"));
        command.current_dir(&folder);
        command.args(["convert", "a.pcr", "--out", "out"]);
        command.args(data).output().unwrap()
    };
    let refused = run(&["--no-data"]);
    assert!(!refused.status.success());
    let reason = String::from_utf8(refused.stderr).unwrap();
    assert!(reason.contains("is missing"), "{reason}");
    let done = run(&["--data", "a.int"]);
    let said = String::from_utf8_lossy(&done.stderr);
    assert!(done.status.success(), "{said}");
    let input = braggfit_cli::open(&folder.join("out/project.toml"));
    assert!(input.is_ok());
}

#[test]
fn the_user_can_say_how_the_specimen_was_held() {
    let folder = scratch::folder().join("pcr-geometry");
    let _ = std::fs::remove_dir_all(&folder);
    std::fs::create_dir_all(&folder).unwrap();
    let mixture = include_str!("../../braggfit-pcr/tests/data/two-phases.pcr");
    std::fs::write(folder.join("a.pcr"), mixture).unwrap();
    for (geometry, of_an_axis) in [("plate", false), ("capillary", true)] {
        let mut command = Command::new(env!("CARGO_BIN_EXE_braggfit-pcr"));
        command.current_dir(&folder);
        command.args([
            "convert",
            "a.pcr",
            "--out",
            geometry,
            "--geometry",
            geometry,
        ]);
        let done = command.output().unwrap();
        let said = String::from_utf8_lossy(&done.stderr);
        assert!(done.status.success(), "{said}");
        let input = braggfit_cli::open(&folder.join(geometry).join("project.toml"));
        assert!(input.is_ok());
        let text = std::fs::read_to_string(folder.join(geometry).join("project.toml")).unwrap();
        assert_eq!(text.contains("offset_across"), of_an_axis);
    }
}

#[test]
fn the_user_can_say_how_cold_the_sample_was() {
    let folder = scratch::folder().join("pcr-temperature");
    let _ = std::fs::remove_dir_all(&folder);
    std::fs::create_dir_all(&folder).unwrap();
    let text = include_str!("../../braggfit-pcr/tests/data/two-phases.pcr");
    std::fs::write(folder.join("a.pcr"), text).unwrap();
    let run = |kelvin: &str| {
        let mut command = Command::new(env!("CARGO_BIN_EXE_braggfit-pcr"));
        command.current_dir(&folder);
        command.args(["convert", "a.pcr", "--out", "out", "--temperature", kelvin]);
        command.output().unwrap()
    };
    assert!(run("8").status.success());
    for kelvin in ["0", "nan"] {
        let done = run(kelvin);
        let said = String::from_utf8_lossy(&done.stderr);
        assert!(
            !done.status.success() && said.contains("is not above 0"),
            "{said}"
        );
    }
}

#[test]
fn the_data_beside_a_control_file_are_read() {
    let folder = scratch::folder().join("pcr-beside");
    let _ = std::fs::remove_dir_all(&folder);
    std::fs::create_dir_all(&folder).unwrap();
    let text = include_str!("../../braggfit-pcr/tests/data/two-phases.pcr");
    std::fs::write(folder.join("a.pcr"), text).unwrap();
    let observed = |more: &[&str]| {
        let mut command = Command::new(env!("CARGO_BIN_EXE_braggfit-pcr"));
        command.args(["convert", "a.pcr", "--out", "out"]);
        let done = command.args(more).current_dir(&folder).output().unwrap();
        assert!(done.status.success(), "{done:?}");
        let data = std::fs::read_to_string(folder.join("out/data.xye")).unwrap();
        let line = data.lines().rfind(|line| !line.trim().is_empty()).unwrap();
        let number = line.split_whitespace().nth(1).unwrap().parse::<f64>();
        let notes = String::from_utf8(done.stdout).unwrap();
        (number.unwrap(), notes)
    };
    let (none, notes) = observed(&[]);
    assert!(none == 0.0 && notes.contains("the intensities are zero"));

    let counts = "100 ".repeat(6001);
    std::fs::write(folder.join("A.dat"), format!("10 0.02 130\n{counts}\n")).unwrap();
    let (found, notes) = observed(&[]);
    assert!(
        found == 100.0 && notes.contains("read from A.dat"),
        "{notes}"
    );
    assert_eq!(observed(&["--no-data"]).0, 0.0);

    // One that cannot be read does not stand in the way.
    std::fs::write(folder.join("A.dat"), "no numbers\n").unwrap();
    let (unread, notes) = observed(&[]);
    assert!(unread == 0.0 && notes.contains("A.dat beside the control file is not read"));
}
