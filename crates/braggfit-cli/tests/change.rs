#[path = "../../braggfit-io/tests/support/scratch.rs"]
mod scratch;

use std::path::PathBuf;
use std::process::{Command, Output};

struct Folder(PathBuf);

impl Folder {
    fn new(name: &str) -> Self {
        let folder = scratch::folder().join(name);
        std::fs::create_dir_all(&folder).unwrap();
        Self(folder)
    }

    fn file(&self, name: &str, text: &str) {
        std::fs::write(self.0.join(name), text).unwrap();
    }

    fn read(&self, name: &str) -> String {
        std::fs::read_to_string(self.0.join(name)).unwrap()
    }

    fn braggfit(&self, args: &[&str]) -> Output {
        let mut command = Command::new(env!("CARGO_BIN_EXE_braggfit"));
        command.args(args).current_dir(&self.0).output().unwrap()
    }

    fn said(&self, args: &[&str]) -> String {
        let done = self.braggfit(args);
        assert!(done.status.success(), "{done:?}");
        String::from_utf8(done.stdout).unwrap()
    }

    fn refused(&self, args: &[&str]) -> String {
        let done = self.braggfit(args);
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

#[test]
fn the_area_between_limits_is_printed() {
    let folder = Folder::new("change-area");
    folder.file("tent.xye", "0 10 1\n1 10 1\n2 30 1\n3 10 1\n4 10 1\n");
    let args = "pattern integrate tent.xye --from 0.5 --to 3.5 --ends 1";
    let said = folder.said(&args.split(' ').collect::<Vec<_>>());
    let line = |of: &str| {
        let line = said.lines().find_map(|line| line.trim().strip_prefix(of));
        line.unwrap_or_else(|| panic!("{said}")).trim().to_owned()
    };
    assert!(
        said.starts_with("tent.xye: 3 points from 0.5 to 3.5\n"),
        "{said}"
    );
    assert!(line("net area ").starts_with("20.0("), "{said}");
    assert!(line("background").starts_with("30("), "{said}");
    assert_eq!((&*line("highest at"), &*line("fwhm")), ("2", "1"));
    let past = ["pattern", "integrate", "tent.xye", "--to", "5"];
    assert!(folder.refused(&past).contains("where the data are"));
}

#[test]
fn a_pattern_goes_from_angles_to_spacings() {
    let folder = Folder::new("change-axis");
    folder.file("two.xye", "0 1 1\n30 10 1\n60 20 2\n180 5 1\n");
    let convert = |from: &'static str, to: &'static str| {
        [
            "pattern", "convert", "two.xye", "--from", from, "--to", to, "--out", "d.xye",
        ]
    };
    let said = folder.said(&convert("angle:1.5", "d"));
    assert!(said.contains("1 points were left out"), "{said}");
    let text = folder.read("d.xye");
    assert!(text.contains("# d_angstrom observed sigma\n"), "{text}");
    let rows = text.lines().filter(|line| !line.starts_with('#'));
    let rows: Vec<Vec<f64>> = rows
        .map(|line| line.split(' ').map(|own| own.parse().unwrap()).collect())
        .collect();
    assert_eq!(
        rows.iter().map(|row| row[1]).collect::<Vec<_>>(),
        [5.0, 20.0, 10.0]
    );
    assert!((rows[1][0] - 1.5).abs() < 1.0e-12);
    assert!(
        folder
            .refused(&convert("angle", "d"))
            .contains("angle:wavelength[,zero]")
    );
    assert!(
        folder
            .refused(&convert("d", "e"))
            .contains("one of angle, time")
    );
}

#[test]
fn a_pattern_is_divided_by_the_efficiency_of_a_file() {
    let folder = Folder::new("change-efficiency");
    folder.file("share.xy", "10 0.5\n11 0.8\n12 1\n");
    folder.file("raw.xye", "10 50 5\n11 80 8\n12 100 10\n");
    let asked = [
        "pattern",
        "correct",
        "raw.xye",
        "--efficiency",
        "share.xy",
        "--out",
        "even.xye",
    ];
    let said = folder.said(&asked);
    assert!(
        said.contains("raw.xye by the efficiency of share.xy"),
        "{said}"
    );
    let text = folder.read("even.xye");
    assert!(
        text.ends_with("10 100 10\n11 100 10\n12 100 10\n"),
        "{text}"
    );
}
