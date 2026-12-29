#[path = "../../braggfit-io/tests/support/scratch.rs"]
mod scratch;

use std::process::Command;

#[test]
fn a_difference_of_two_files_is_written_as_data() {
    let folder = scratch::folder().join("combine-cli");
    std::fs::create_dir_all(&folder).unwrap();
    std::fs::write(folder.join("sample.xye"), "10 100 3\n11 200 6\n").unwrap();
    std::fs::write(folder.join("empty.xye"), "10 40 8\n11 50 16\n").unwrap();
    let braggfit = |args: &[&str]| {
        let mut command = Command::new(env!("CARGO_BIN_EXE_braggfit"));
        command.args(args).current_dir(&folder).output().unwrap()
    };
    let files = ["combine", "difference", "sample.xye", "empty.xye"];
    let options = ["--factors", "1,0.5", "--out", "less.xye"];
    let done = braggfit(&[&files[..], &options].concat());
    assert!(done.status.success(), "{done:?}");
    let said = String::from_utf8(done.stdout).unwrap();
    assert_eq!(said, "wrote less.xye: sample.xye less empty.xye × 0.5\n");
    let text = std::fs::read_to_string(folder.join("less.xye")).unwrap();
    assert_eq!(
        text,
        "# sample.xye less empty.xye × 0.5\n# x observed sigma\n10 80 5\n11 175 10\n"
    );
    let options = ["--monitors", "1000,500", "--monitor-to", "1000"];
    let done = braggfit(&[&files[..], &options, &["--out", "scaled.xye"]].concat());
    assert!(done.status.success(), "{done:?}");
    let scaled = braggfit_io::Pattern::read(&folder.join("scaled.xye")).unwrap();
    assert_eq!(scaled.intensity, [20.0, 100.0]);
    let refused = braggfit(&[&files[..], &options[2..], &["--out", "scaled.xye"]].concat());
    assert!(!refused.status.success());
    let refused = braggfit(&[&files[..], &["--out", "less.h5"]].concat());
    let told = String::from_utf8(refused.stderr).unwrap();
    assert!(told.contains("no wavelength"), "{told}");
    let refused = braggfit(&["combine", "difference", "less.xye", "--out", "a.xye"]);
    assert!(!refused.status.success());
}

#[test]
fn what_was_read_in_another_way_is_said_of_each_file() {
    let folder = scratch::folder().join("combine-remarks");
    std::fs::create_dir_all(&folder).unwrap();
    std::fs::write(
        folder.join("old.dat"),
        "Quartz at noon\n10 100 3\n11 200 6\n",
    )
    .unwrap();
    let mut command = Command::new(env!("CARGO_BIN_EXE_braggfit"));
    command.args(["combine", "sum", "old.dat", "old.dat", "--out", "both.xye"]);
    let done = command.current_dir(&folder).output().unwrap();
    assert!(done.status.success(), "{done:?}");
    let said = String::from_utf8(done.stdout).unwrap();
    let remark = "note: old.dat: lines of titles before the numbers: 1\n";
    assert_eq!(said.matches(remark).count(), 2, "{said}");
}
