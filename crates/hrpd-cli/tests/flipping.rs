//! A list of flipping ratios from the input to the result.

#[path = "../../hrpd-io/tests/support/scratch.rs"]
mod scratch;

use std::path::Path;
use std::process::Command;

#[test]
fn flipping_ratios_are_calculated_and_refined() {
    let folder = scratch::folder().join("flipping");
    std::fs::create_dir_all(&folder).unwrap();
    let hkls = (0..4).flat_map(|h| (0..4).flat_map(move |k| (1..4).map(move |l| [h, k, l])));
    let hkls: Vec<_> = hkls.collect();
    let list = |ratios: &[f64]| {
        let of = |([h, k, l], r): (&[i32; 3], &f64)| format!("{h} {k} {l} {r} 0.01\n");
        let text: String = hkls.iter().zip(ratios).map(of).collect();
        std::fs::write(folder.join("ratios.txt"), text).unwrap();
    };
    let cif = Path::new(env!("CARGO_MANIFEST_DIR")).join("../hrpd-engine/tests/data/oblique.cif");
    let input = |moment: f64, share: f64| {
        let text = format!(
            r#"[data]
file = "ratios.txt"
[data.intensities]
format = "columns"
flipping = {{ field = [0, 0, 1], polarization = 0.95 }}
[instrument]
wavelength = 0.8
radiation = "neutron"
[model]
background_terms = 0
[[phase]]
name = "g"
cif = "{}"
magnetic_domains = [{{ rotation = [[-1, 0, 0], [0, -1, 0], [0, 0, -1]] }}]
[phase.magnetic]
waves = [[0, 0, 0]]
[[phase.magnetic.moments.atoms]]
name = "m"
site = "Pb1"
form_factor = {{ table = [[0, 1], [0.3, 0.6], [0.6, 0.2], [1.3, 0]] }}
moments = [{{ real = [0, 0, {moment}] }}]
[parameters]
"g/domain2" = {{ value = {share} }}
[[stage]]
free = ["g/m/mz", "g/domain2"]
"#,
            cif.display()
        );
        std::fs::write(folder.join("ratios.toml"), text).unwrap();
    };
    let run = |arguments: &[&str]| {
        let done = Command::new(env!("CARGO_BIN_EXE_hrpd"))
            .current_dir(&folder)
            .args(arguments)
            .output()
            .unwrap();
        let error = String::from_utf8_lossy(&done.stderr);
        assert!(done.status.success(), "{error}");
        String::from_utf8(done.stdout).unwrap()
    };
    list(&vec![1.0; hkls.len()]);
    input(2.0, 0.2);
    run(&["calc", "ratios.toml", "--out", "calculated.txt"]);
    let text = std::fs::read_to_string(folder.join("calculated.txt")).unwrap();
    let rows = text.lines().filter(|line| !line.starts_with('#'));
    let ratios: Vec<f64> = rows
        .filter_map(|line| line.split_whitespace().nth(2)?.parse().ok())
        .collect();
    assert_eq!(ratios.len(), hkls.len());
    assert!(ratios.iter().any(|ratio| *ratio > 1.2));
    list(&ratios);
    input(1.5, 0.1);
    let said = run(&["rietveld", "ratios.toml"]);
    assert!(
        said.contains("wR(ratio)") && !said.contains("R(F)"),
        "{said}"
    );
    for (name, wanted) in [("g/m/mz", 2.0), ("g/domain2", 0.2)] {
        let own = said.lines().find(|line| line.starts_with(name)).unwrap();
        let value: f64 = own.split_whitespace().nth(1).unwrap().parse().unwrap();
        assert!((value - wanted).abs() < 1.0e-3, "{own}");
    }
}
