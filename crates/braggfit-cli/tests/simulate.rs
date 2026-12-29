#[path = "../../braggfit-io/tests/support/scratch.rs"]
mod scratch;

use std::path::Path;
use std::process::{Command, Output};

const INPUT: &str = "[instrument]\nwavelength = 1.2\npolarization = 0.5\n\
                     [model]\nbackground_terms = 1\n\
                     [[phase]]\nname = \"g\"\ncif = \"general.cif\"\n\
                     [parameters]\n\"g/scale\" = 2.0\n\"pattern/background/0\" = 50.0\n";

fn braggfit(folder: &Path, args: &[&str]) -> Output {
    let mut command = Command::new(env!("CARGO_BIN_EXE_braggfit"));
    command.args(args).current_dir(folder).output().unwrap()
}

#[test]
fn a_model_without_data_gives_data_that_an_input_takes() {
    let folder = scratch::folder().join("simulate");
    std::fs::create_dir_all(&folder).unwrap();
    let cif =
        Path::new(env!("CARGO_MANIFEST_DIR")).join("../braggfit-engine/tests/data/general.cif");
    std::fs::copy(cif, folder.join("general.cif")).unwrap();
    std::fs::write(folder.join("model.toml"), INPUT).unwrap();
    let steps = ["--from", "10", "--to", "40", "--step", "0.02"];
    let asked = ["simulate", "model.toml", "--out", "made.xye", "--seed", "4"];
    let done = braggfit(&folder, &[&asked[..], &steps].concat());
    let said = String::from_utf8_lossy(&done.stderr);
    assert!(done.status.success(), "{said}");
    let made = std::fs::read_to_string(folder.join("made.xye")).unwrap();
    let title = "# simulated data of pattern, seed 4, from 10 to 40 in steps of 0.02\n";
    assert!(made.starts_with(title), "{}", made.lines().next().unwrap());

    let data = "[data]\nfile = \"made.xye\"\nsampling = \"point\"\n";
    std::fs::write(folder.join("fit.toml"), format!("{data}{INPUT}")).unwrap();
    let project = braggfit_cli::open(&folder.join("fit.toml")).unwrap().1;
    let snapshot = project.snapshot();
    let read = &snapshot.experiment.patterns[0].setup.data;
    assert_eq!(read.two_theta.len(), 1501);
    assert!(read.sigma.is_some());

    let done = braggfit(&folder, &asked);
    let said = String::from_utf8_lossy(&done.stderr);
    assert!(!done.status.success() && said.contains("data"), "{said}");
}
