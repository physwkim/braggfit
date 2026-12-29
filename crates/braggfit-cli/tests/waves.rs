//! `braggfit propagation` from a file of data with its phase to the vector.

#[path = "../../braggfit-index/tests/support/pattern.rs"]
mod pattern;
#[path = "../../braggfit-io/tests/support/scratch.rs"]
mod scratch;

use std::path::Path;
use std::process::{Command, Output};

const CIF: &str = "data_a
_cell_length_a 5.6
_cell_length_b 5.6
_cell_length_c 7.4
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 90
_space_group_name_H-M_alt 'P 4/m m m'
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
_atom_site_U_iso_or_equiv
Mn1 Mn 0 0 0 0.005
";

fn braggfit(folder: &Path, args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_braggfit"))
        .args(args)
        .current_dir(folder)
        .output()
        .unwrap()
}

#[test]
fn the_vector_of_the_extra_peaks_is_found() {
    let folder = scratch::folder().join("waves-cli");
    std::fs::create_dir_all(&folder).unwrap();
    let cell = [5.6, 5.6, 7.4, 90.0, 90.0, 90.0];
    let mut extra = Vec::new();
    for n in 0..3 * 3 * 3 {
        let [h, k, l] = [n / 9, n / 3 % 3, n % 3].map(|x| f64::from(x) + 0.5);
        let q = ((h * h + k * k) / 5.6_f64.powi(2)) + ((l - 0.5) / 7.4).powi(2);
        extra.push(2.0 * (0.5 * q.sqrt()).asin().to_degrees());
    }
    extra.sort_by(f64::total_cmp);
    extra.dedup_by(|b, a| *b - *a < 1.0e-6);
    extra.retain(|at| *at < 24.0);
    let two_theta: Vec<f64> = (0..8_000).map(|i| 4.0 + 0.005 * f64::from(i)).collect();
    let counts = pattern::counts(&two_theta, cell, |_| true, 0.0, &extra);
    let points = two_theta.iter().zip(counts);
    let points: String = points.map(|(at, y)| format!("{at:.3} {y}\n")).collect();
    std::fs::write(folder.join("data.xy"), points).unwrap();
    std::fs::write(folder.join("a.cif"), CIF).unwrap();
    let text = "[data]\nfile = \"data.xy\"\nsampling = \"point\"\nweighting = \"sqrt\"\n\
                [instrument]\nradiation = \"neutron\"\nwavelength = 1.0\n\
                [[phase]]\nname = \"magnet\"\ncif = \"a.cif\"\n";
    std::fs::write(folder.join("a.toml"), text).unwrap();

    let args = ["propagation", "a.toml", "--threads", "2"];
    let done = braggfit(&folder, &args);
    let said = String::from_utf8(done.stdout).unwrap();
    let error = String::from_utf8_lossy(&done.stderr);
    assert!(done.status.success(), "{said}{error}");
    let mut lines = said.lines();
    let best = lines.find(|line| line.starts_with("  1 ")).unwrap();
    assert!(best.contains("(0.5, 0.5, 0)"), "{said}");
    assert!(best.contains("point M (1/2, 1/2, 0)"), "{said}");
    assert!(!said.contains("not explained"), "{said}");

    let done = braggfit(&folder, &["propagation", "a.toml", "--points", "100"]);
    let said = String::from_utf8(done.stdout).unwrap();
    let sets: Vec<&str> = said
        .lines()
        .filter(|line| line.contains("point "))
        .collect();
    assert!(
        sets.len() == 1 && sets[0].contains("point M (1/2, 1/2, 0)"),
        "{said}"
    );

    let done = braggfit(&folder, &["propagation", "a.toml", "--supercell", "3,3,2"]);
    let said = String::from_utf8(done.stdout).unwrap();
    let best = said.lines().find(|line| line.starts_with("  1 ")).unwrap();
    assert!(best.contains("2 × 2 × 1"), "{said}");
    assert!(
        said.contains("== nearest reflections of solution 1"),
        "{said}"
    );
    let near = ["--supercell", "3,3,2", "--cell-within", "0.02,0.1"];
    let done = braggfit(&folder, &[&["propagation", "a.toml"][..], &near].concat());
    let said = String::from_utf8(done.stdout).unwrap();
    let best = said.lines().find(|line| line.starts_with("  1 ")).unwrap();
    assert!(best.contains("2 × 2 × 1"), "{said}");
    assert!(said.lines().any(|line| line.starts_with("cell ")), "{said}");
    let near = ["propagation", "a.toml", "--cell-within", "0.02"];
    let error = String::from_utf8(braggfit(&folder, &near).stderr).unwrap();
    assert!(error.contains("--supercell"), "{error}");
    let wrong = braggfit(&folder, &["propagation", "a.toml", "--supercell", "3,3"]);
    let error = String::from_utf8(wrong.stderr).unwrap();
    assert!(error.contains("one number or one for each edge"), "{error}");
    let wrong = braggfit(&folder, &["propagation", "a.toml", "--up-to", "volume"]);
    let error = String::from_utf8(wrong.stderr).unwrap();
    assert!(error.contains("point, line, plane, general"), "{error}");
    let vector = ["--vector", "0.5 -0.5 1", "--vector", "0.1 0.2 0.3"];
    let done = braggfit(&folder, &[&["zone", "a.toml"][..], &vector].concat());
    let said = String::from_utf8(done.stdout).unwrap();
    assert!(said.contains("magnet: 6 faces, 8 corners"), "{said}");
    assert!(said.contains("is point M, at (0.5, 0.5, 0)"), "{said}");
    assert!(said.contains("is any place in the zone"), "{said}");
    assert!(said.contains("Γ – Z"), "{said}");
    let none = braggfit(&folder, &["propagation", "a.toml", "--solution", "99"]);
    let error = String::from_utf8(none.stderr).unwrap();
    assert!(error.contains("no solution 99"), "{error}");
}
