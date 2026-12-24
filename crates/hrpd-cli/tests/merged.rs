//! The means of equivalent satellites go out as a list that is read again.

use std::path::Path;
use std::process::Command;

#[test]
fn merged_satellites_are_a_list_to_load_again() {
    let folder = Path::new(env!("CARGO_TARGET_TMPDIR")).join("merged");
    std::fs::create_dir_all(&folder).unwrap();
    let cif = Path::new(env!("CARGO_MANIFEST_DIR")).join("../hrpd-engine/tests/data/general.cif");
    let input = |name: &str, file: &str, format: &str| {
        let text = format!(
            r#"[data]
file = "{file}"
[data.intensities]
format = "{format}"
[instrument]
wavelength = 0.8
radiation = "neutron"
[model]
background_terms = 0
[[phase]]
name = "g"
cif = "{}"
[phase.magnetic]
waves = [[0, 0, 0.5]]
[[phase.magnetic.moments.atoms]]
name = "m"
site = "Pb1"
form_factor = [{{ weight = 1, order = 0, gaussians = [[0, 0], [0, 0], [0, 0]], constant = 1 }}]
moments = [{{ real = [0, 0, 3] }}]
"#,
            cif.display()
        );
        std::fs::write(folder.join(name), text).unwrap();
    };
    // Satellites h k l+½ and their mates −h −k −l−½, that is −h −k −l−1 with the same vector.
    let mut lines = String::from("observed\n(4i5,2f10.2,i4)\n0.8 0 0\n1\n1 0 0 0.5\n");
    for (h, k, l) in [(1, 0, 0), (1, 1, 0), (2, 1, 1), (0, 1, 2)] {
        lines += &format!("{h:5}{k:5}{l:5}{:5}{:10.2}{:10.2}{:4}\n", 1, 100.0, 1.0, 1);
        lines += &format!(
            "{:5}{:5}{:5}{:5}{:10.2}{:10.2}{:4}\n",
            -h,
            -k,
            -l - 1,
            1,
            104.0,
            1.0,
            1
        );
    }
    std::fs::write(folder.join("all.int"), lines).unwrap();
    input("all.toml", "all.int", "fullprof");
    input("again.toml", "merged.int", "fullprof");
    let run = |input: &str, out: &str| {
        let done = Command::new(env!("CARGO_BIN_EXE_hrpd"))
            .current_dir(&folder)
            .args(["reflections", input, "--out", out])
            .output()
            .unwrap();
        let error = String::from_utf8_lossy(&done.stderr);
        assert!(done.status.success(), "{error}");
        std::fs::read_to_string(folder.join(out)).unwrap()
    };
    run("all.toml", "merged.int");
    let before = run("all.toml", "all.txt");
    let after = run("again.toml", "again.txt");
    assert!(before.contains("8 observations, 4 unique"), "{before}");
    assert!(after.contains("4 observations, 4 unique"), "{after}");
    let observed = |text: &str| {
        let lines = text.lines().filter(|line| !line.starts_with('#'));
        let of = |line: &str| {
            let own = line.split_whitespace().map(|own| own.parse().unwrap());
            let own: Vec<f64> = own.collect();
            assert_eq!(own[2].rem_euclid(1.0), 0.5, "{line}");
            own[5]
        };
        lines.map(of).collect::<Vec<_>>()
    };
    assert_eq!(observed(&before), [102.0; 4], "{before}");
    assert_eq!(observed(&after), [102.0; 4], "{after}");
}
