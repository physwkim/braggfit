//! A reader that stops before the end, as `head` does.

#[path = "../../braggfit-io/tests/support/scratch.rs"]
mod scratch;

use std::path::Path;
use std::process::{Command, Stdio};

#[test]
fn a_run_goes_on_quietly_without_a_reader() {
    let input = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/tiny.toml");
    let out = scratch::folder().join("pipe.xy");
    let _ = std::fs::remove_file(&out);
    let [input, file] = [&input, &out].map(|path| path.to_str().unwrap());
    for args in [&["params", input][..], &["calc", input, "--out", file]] {
        let mut child = Command::new(env!("CARGO_BIN_EXE_braggfit"))
            .args(args)
            .stdout(Stdio::piped())
            .stderr(Stdio::piped())
            .spawn()
            .unwrap();
        drop(child.stdout.take());
        let done = child.wait_with_output().unwrap();
        let told = String::from_utf8(done.stderr).unwrap();
        assert!(
            done.status.success() && !told.contains("panicked"),
            "{told}"
        );
    }
    assert!(out.exists());
}
