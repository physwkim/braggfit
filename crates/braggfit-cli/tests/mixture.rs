//! `braggfit rietveld` with one phase whose intensities it takes from the data.

#[path = "../../braggfit-io/tests/support/scratch.rs"]
mod scratch;

use std::path::{Path, PathBuf};
use std::process::Command;

fn braggfit(args: &[&str]) -> (String, String) {
    let done = Command::new(env!("CARGO_BIN_EXE_braggfit"))
        .args(args)
        .output()
        .unwrap();
    [done.stdout, done.stderr]
        .map(|b| String::from_utf8(b).unwrap())
        .into()
}

fn input(name: &str, data: &Path, second: &str) -> PathBuf {
    let cifs = Path::new(env!("CARGO_MANIFEST_DIR")).join("../braggfit-engine/tests/data");
    let [main, other] = ["general.cif", "fluorite.cif"].map(|name| cifs.join(name));
    let text = format!(
        r#"[data]
file = "{}"
sampling = "point"
weighting = "unit"
[instrument]
wavelength = 1.2
polarization = 0.5
[model]
background_terms = 1
[[phase]]
name = "g"
cif = "{}"
[[phase]]
name = "k"
cif = "{}"
{second}
"pattern/W" = {{ value = 0.01 }}
"g/scale" = {{ value = 1e-3, refine = true }}
"pattern/background/0" = {{ value = 50.0, refine = true }}
"#,
        data.display(),
        main.display(),
        other.display()
    );
    let input = scratch::folder().join(name);
    std::fs::write(&input, text).unwrap();
    input
}

#[test]
fn a_phase_without_known_atoms_is_fitted_beside_one_with_a_structure() {
    let folder = scratch::folder();
    let [grid, made, data] = ["grid.xy", "made.xy", "data.xy"].map(|name| folder.join(name));
    let points = (0..1600).map(|i| format!("{:.2} 1\n", 14.0 + 0.02 * f64::from(i)));
    std::fs::write(&grid, points.collect::<String>()).unwrap();
    let truth = input(
        "truth.toml",
        &grid,
        "[parameters]\n\"k/scale\" = { value = 2e-3 }",
    );
    braggfit(&[
        "calc",
        truth.to_str().unwrap(),
        "--out",
        made.to_str().unwrap(),
    ]);
    let lines = std::fs::read_to_string(&made).unwrap();
    let lines = lines.lines().filter(|line| !line.starts_with('#'));
    let calculated = lines.map(|line| {
        let columns: Vec<&str> = line.split_whitespace().collect();
        format!("{} {}\n", columns[0], columns[2])
    });
    std::fs::write(&data, calculated.collect::<String>()).unwrap();

    let start = "[parameters]\n\"k/a\" = { value = 5.466, refine = true }";
    let fit = input("fit.toml", &data, &format!("lebail = true\n{start}"));
    let (said, error) = braggfit(&["rietveld", fit.to_str().unwrap()]);
    let line = said.lines().find(|line| line.starts_with("k/a "));
    let a = line.unwrap_or_else(|| panic!("{said}{error}"));
    let a: f64 = a.split_whitespace().nth(1).unwrap().parse().unwrap();
    assert!((a - 5.4649).abs() < 1e-5, "{a}");
    assert!(!said.contains("weight fraction"), "{said}");

    let known = "extraction = { region = [10, 11], held = [[1, 1, 1, 5.0]] }\nlebail = true\n";
    let held = input("held.toml", &data, &format!("{known}{start}"));
    let (said, error) = braggfit(&["rietveld", held.to_str().unwrap()]);
    assert!(said.contains("held at no intensity"), "{said}{error}");

    std::fs::write(folder.join("take.hkl"), "1 1 1\n9 9 9\n").unwrap();
    let known = "extraction = { listed = \"take.hkl\" }\nlebail = true\n";
    let listed = input("listed.toml", &data, &format!("{known}{start}"));
    let (said, error) = braggfit(&["rietveld", listed.to_str().unwrap()]);
    assert!(
        said.contains("1 of the 2 reflections listed"),
        "{said}{error}"
    );

    let free = "lebail = true\n[parameters]\n\"k/Ca/uiso\" = { refine = true }";
    let refused = input("refused.toml", &data, free);
    let (_, error) = braggfit(&["rietveld", refused.to_str().unwrap()]);
    assert!(error.contains("k/Ca/uiso"), "{error}");
}

#[test]
fn a_magnetic_phase_without_atoms_needs_extracted_intensities() {
    let folder = scratch::folder();
    let grid = folder.join("neutrons.xy");
    std::fs::write(&grid, "14 1\n14.1 1\n").unwrap();
    let wave = "[phase.magnetic]\nwaves = [[0, 0, 0.5]]\nmoments = { atoms = [] }\n[parameters]";
    for (name, lebail, refused) in [("with.toml", true, false), ("without.toml", false, true)] {
        let input = input(name, &grid, &format!("lebail = {lebail}\n{wave}"));
        let text = std::fs::read_to_string(&input).unwrap();
        let text = text.replace("polarization = 0.5", "radiation = \"neutron\"");
        std::fs::write(&input, text).unwrap();
        let (said, error) = braggfit(&["params", input.to_str().unwrap()]);
        assert_eq!(error.contains("error"), refused, "{said}{error}");
    }
}
