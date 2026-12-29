//! Every command on an input without a phase.

#[path = "../../braggfit-io/tests/support/scratch.rs"]
mod scratch;

use std::path::Path;
use std::process::{Command, Output};

fn braggfit(folder: &Path, args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_braggfit"))
        .args(args)
        .current_dir(folder)
        .output()
        .unwrap()
}

#[test]
fn a_pattern_without_a_phase_is_calculated_and_refined() {
    let folder = scratch::folder().join("phaseless-cli");
    std::fs::create_dir_all(&folder).unwrap();
    let points = (0..500).map(|i| format!("{:.2} {}\n", 10.0 + 0.1 * f64::from(i), 50 + i % 7));
    std::fs::write(folder.join("data.xy"), points.collect::<String>()).unwrap();
    std::fs::write(folder.join("list.txt"), "1 0 0 5 1\n1 1 0 7 1\n").unwrap();
    let text = "phase = []\n[data]\nfile = \"data.xy\"\nsampling = \"point\"\n\
                weighting = \"sqrt\"\n[instrument]\nwavelength = 1.2\npolarization = 0.5\n\
                [model]\nbackground_terms = 2\n\
                [parameters]\n\"pattern/background/*\" = { refine = true }\n";
    std::fs::write(folder.join("a.toml"), text).unwrap();
    let list = text
        .replace(
            "file = \"data.xy\"\nsampling = \"point\"",
            "file = \"list.txt\"\nintensities = { format = \"columns\" }",
        )
        .replace("background_terms = 2", "background_terms = 0");
    std::fs::write(folder.join("list.toml"), list).unwrap();
    let least = "[data]\nfile = \"data.xy\"\nsampling = \"point\"\nweighting = \"sqrt\"\n\
                 [instrument]\nwavelength = 1.2\npolarization = 0.5\n";
    std::fs::write(folder.join("least.toml"), least).unwrap();

    let same = ["--calc", "c", "--data", "d", "--save", "a.h5"];
    for args in [
        &["params", "a.toml"][..],
        &["calc", "a.toml", "--out", "o", "--data", "d"],
        &["geometry", "a.toml"],
        &[&["rietveld", "a.toml"][..], &same].concat(),
        &["params", "a.h5"],
        &[&["lebail", "a.toml"][..], &same].concat(),
        &["sequence", "a.toml", "data.xy"],
        &["params", "least.toml"],
        &["calc", "least.toml", "--out", "o"],
        &["geometry", "least.toml"],
    ] {
        let done = braggfit(&folder, args);
        let said = String::from_utf8_lossy(&done.stderr);
        assert!(done.status.success(), "{args:?}: {said}");
        let told = String::from_utf8_lossy(&done.stdout).contains("note: there is no phase");
        let needs = ["geometry", "rietveld", "lebail", "sequence"].contains(&args[0]);
        assert_eq!(told, needs, "{args:?}");
    }

    let args = ["rietveld", "a.toml", "--calc", "c", "--cycles", "every.xy"];
    assert!(braggfit(&folder, &args).status.success());
    let read = |name: String| std::fs::read_to_string(folder.join(name)).ok();
    let every: Vec<String> = (0..).map_while(|n| read(format!("every-{n}.xy"))).collect();
    assert!(every.len() > 1 && every[0] != every[1]);
    assert_eq!(every.last(), read("c".into()).as_ref());

    for args in [
        &["search", "a.toml"][..],
        &["search", "least.toml"],
        &["params", "list.toml"],
    ] {
        let done = braggfit(&folder, args);
        let said = String::from_utf8_lossy(&done.stderr);
        assert_eq!(done.status.code(), Some(1), "{args:?}: {said}");
        assert!(
            (said.contains("a phase") || said.contains("there is no phase"))
                && !said.contains("panicked"),
            "{args:?}: {said}"
        );
    }
}
