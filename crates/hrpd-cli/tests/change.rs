use std::path::{Path, PathBuf};
use std::process::{Command, Output};

struct Folder(PathBuf);

impl Folder {
    fn new(name: &str) -> Self {
        let folder = Path::new(env!("CARGO_TARGET_TMPDIR")).join(name);
        std::fs::create_dir_all(&folder).unwrap();
        Self(folder)
    }

    fn file(&self, name: &str, text: &str) {
        std::fs::write(self.0.join(name), text).unwrap();
    }

    fn read(&self, name: &str) -> String {
        std::fs::read_to_string(self.0.join(name)).unwrap()
    }

    fn hrpd(&self, args: &[&str]) -> Output {
        let mut command = Command::new(env!("CARGO_BIN_EXE_hrpd"));
        command.args(args).current_dir(&self.0).output().unwrap()
    }

    fn said(&self, args: &[&str]) -> String {
        let done = self.hrpd(args);
        assert!(done.status.success(), "{done:?}");
        String::from_utf8(done.stdout).unwrap()
    }

    fn refused(&self, args: &[&str]) -> String {
        let done = self.hrpd(args);
        assert!(!done.status.success(), "{done:?}");
        String::from_utf8(done.stderr).unwrap()
    }
}

#[test]
fn the_slope_of_a_file_is_written_as_data() {
    let folder = Folder::new("change-slope");
    folder.file("ramp.xye", "10 100 3\n11 104 4\n12 112 5\n");
    let said = folder.said(&["pattern", "derivative", "ramp.xye", "--out", "slope.xye"]);
    assert!(
        said.starts_with("wrote slope.xye: slope of ramp.xye over 3 points\n"),
        "{said}"
    );
    let text = folder.read("slope.xye");
    let row = text.lines().find(|line| line.starts_with("11 ")).unwrap();
    let row: Vec<f64> = row.split(' ').map(|own| own.parse().unwrap()).collect();
    assert!((row[1] - 6.0).abs() < 1.0e-12 && (row[2] - 34f64.sqrt() / 2.0).abs() < 1.0e-12);
    let named = [
        "pattern",
        "derivative",
        "ramp.xye",
        "--pattern",
        "p",
        "--out",
        "no.xye",
    ];
    assert!(folder.refused(&named).contains("without a name"));
}
