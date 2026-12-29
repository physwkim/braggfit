#[path = "../../braggfit-io/tests/support/scratch.rs"]
mod scratch;

use std::path::Path;
use std::process::Command;

#[test]
fn what_is_written_is_read_as_the_same_restraints() {
    let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
    let folder = scratch::folder().join("restraints");
    std::fs::create_dir_all(&folder).unwrap();
    let cif = data.join("../../../braggfit-engine/tests/data/corundum.cif");
    std::fs::copy(cif, folder.join("corundum.cif")).unwrap();
    std::fs::copy(data.join("tiny.xye"), folder.join("tiny.xye")).unwrap();
    let input = std::fs::read_to_string(data.join("tiny.toml")).unwrap();
    let input = input.replace(
        "../../../braggfit-engine/tests/data/general.cif",
        "corundum.cif",
    );
    let path = folder.join("model.toml");
    std::fs::write(&path, &input).unwrap();
    let mut command = Command::new(env!("CARGO_BIN_EXE_braggfit"));
    let done = command
        .arg("restraints")
        .arg(&path)
        .args(["--reach", "2.1"]);
    let done = done.output().unwrap();
    assert!(
        done.status.success(),
        "{}",
        String::from_utf8_lossy(&done.stderr)
    );
    let written = String::from_utf8(done.stdout).unwrap();
    let project = braggfit_cli::open(&path).unwrap().1;
    let soft = braggfit_engine::Soft {
        reach: 2.1,
        distances: Some(0.02),
        angles: Some(2.0),
    };
    let made = braggfit_mcp::restraints::made(&project, None, soft).unwrap();
    assert_eq!(made.len(), 11);
    std::fs::write(&path, format!("{input}\n{written}")).unwrap();
    let project = braggfit_cli::open(&path).unwrap().1;
    assert_eq!(project.snapshot().experiment.restraints, made);
}
