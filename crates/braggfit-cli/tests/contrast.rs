#[path = "../../braggfit-io/tests/support/scratch.rs"]
mod scratch;

use std::path::Path;
use std::process::{Command, Output};

const INPUT: &str = "[model]\nbackground_terms = 1\n\
                     [[phase]]\nname = \"g\"\ncif = \"general.cif\"\nanomalous = \"table\"\n";

fn pattern(name: &str, wavelength: f64) -> String {
    format!(
        "[[pattern]]\nname = \"{name}\"\n\
         [pattern.data]\nfile = \"{name}.xye\"\nsampling = \"point\"\n\
         [pattern.instrument]\nwavelength = {wavelength}\npolarization = 0.5\n"
    )
}

fn braggfit(folder: &Path, args: &[&str]) -> Output {
    let mut command = Command::new(env!("CARGO_BIN_EXE_braggfit"));
    command.args(args).current_dir(folder).output().unwrap()
}

#[test]
fn the_command_writes_the_difference_of_the_tool() {
    let folder = scratch::folder().join("contrast");
    std::fs::create_dir_all(&folder).unwrap();
    let cif =
        Path::new(env!("CARGO_MANIFEST_DIR")).join("../braggfit-engine/tests/data/general.cif");
    std::fs::copy(cif, folder.join("general.cif")).unwrap();
    // The L₃ edge of lead is at 0.951 Å.
    let input = [INPUT, &pattern("edge", 0.99), &pattern("far", 0.7)].concat();
    std::fs::write(folder.join("joint.toml"), input).unwrap();
    for (name, end) in [("edge", 60.0), ("far", 43.0)] {
        let points = (0..1500).map(|i| 10.0 + (end - 10.0) * f64::from(i) / 1500.0);
        let lines = points.map(|x| format!("{x:.4} {:.1} 9\n", 90.0 + 5.0 * (7.0 * x).sin()));
        std::fs::write(
            folder.join(format!("{name}.xye")),
            lines.collect::<String>(),
        )
        .unwrap();
    }
    let asked = ["anomalous-difference", "joint.toml", "--pattern", "edge"];
    let done = braggfit(&folder, &[&asked[..], &["--reference", "far"]].concat());
    let said = String::from_utf8_lossy(&done.stderr);
    assert!(done.status.success(), "{said}");
    let project = braggfit_cli::open(&folder.join("joint.toml")).unwrap().1;
    let same = braggfit_mcp::contrast::contrast(&project, None, "edge", "far").unwrap();
    assert_eq!(String::from_utf8_lossy(&done.stdout), same.text());
    assert!(
        same.contrast.warnings.is_empty(),
        "{:?}",
        same.contrast.warnings
    );
    let pairs = same.contrast.calculated.iter().zip(&same.contrast.without);
    assert!(pairs.clone().any(|(with, without)| with < without));

    let done = braggfit(&folder, &[&asked[..], &["--reference", "edge"]].concat());
    let said = String::from_utf8_lossy(&done.stderr);
    assert!(
        !done.status.success() && said.contains("name a second pattern"),
        "{said}"
    );
}
