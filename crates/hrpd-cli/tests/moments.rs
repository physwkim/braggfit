//! What `hrpd rietveld` says about the moments that it refined.

use std::path::Path;
use std::process::Command;

fn output(method: &str, input: &Path) -> String {
    let done = Command::new(env!("CARGO_BIN_EXE_hrpd"))
        .args([method, input.to_str().unwrap()])
        .output()
        .unwrap();
    let text = String::from_utf8(done.stdout).unwrap();
    assert!(
        text.contains("Rwp"),
        "{text}{}",
        String::from_utf8_lossy(&done.stderr)
    );
    text
}

#[test]
fn a_site_without_a_form_factor_is_named_before_the_r_values() {
    let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
    let text = std::fs::read_to_string(data.join("tiny.toml")).unwrap();
    let cif = data.join("../../../hrpd-engine/tests/data/general.cif");
    let text = text
        .replace("tiny.xye", data.join("tiny.xye").to_str().unwrap())
        .replace(
            "../../../hrpd-engine/tests/data/general.cif",
            cif.to_str().unwrap(),
        )
        .replace("polarization = 0.5", "radiation = \"neutron\"");
    let magnetic = r#"
[parameters]
"*background*" = { refine = true }
[phase.magnetic]
waves = [[0, 0, 0.5]]
[[phase.magnetic.moments.atoms]]
name = "m"
site = "Pb1"
form_factor = [{ weight = 1, order = 0, gaussians = [[0, 0], [0, 0], [0, 0]], constant = 1 }]
moments = [{ real = [0, 0, 3] }]
"#;
    let input = Path::new(env!("CARGO_TARGET_TMPDIR")).join("moments.toml");
    std::fs::write(&input, text + magnetic).unwrap();
    let said = "no form factor given for g/Pb1";
    let text = output("rietveld", &input);
    let (before, _) = text.split_once("Rwp").unwrap();
    assert!(before.contains(said), "{text}");
    assert!(!output("lebail", &input).contains(said));
}
