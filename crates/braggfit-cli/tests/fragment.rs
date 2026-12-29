//! `braggfit fragment`: atoms by label, as a Z-matrix and a rigid body.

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

const CIF: &str = "data_a\n_cell_length_a 7\n_cell_length_b 8\n_cell_length_c 9\n\
_cell_angle_alpha 90\n_cell_angle_beta 100\n_cell_angle_gamma 90\n\
_space_group_name_H-M_alt 'P -1'\nloop_\n_atom_site_label\n_atom_site_type_symbol\n\
_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n\
S1 S 0.5 0.5 0.5\nO1 O 0.71 0.5 0.5\nO2 O 0.5 0.685 0.5\nK1 K 0.1 0.1 0.1\n";

const INPUT: &str = "[instrument]\nwavelength = 1.2\npolarization = 0.5\n\
[[phase]]\nname = \"salt\"\ncif = \"a.cif\"\n";

#[test]
fn atoms_given_by_label_become_a_z_matrix_and_a_body() {
    let folder = scratch::folder().join("fragment-cli");
    std::fs::create_dir_all(&folder).unwrap();
    std::fs::write(folder.join("a.cif"), CIF).unwrap();
    let points: String = (0..90).map(|i| format!("{} 5 1\n", 10 + i)).collect();
    std::fs::write(folder.join("a.xye"), points).unwrap();
    let input = format!("[data]\nfile = \"a.xye\"\nsampling = \"point\"\n{INPUT}");
    std::fs::write(folder.join("a.toml"), input).unwrap();
    let ok = |args: &[&str]| {
        let done = braggfit(&folder, args);
        let said = String::from_utf8_lossy(&done.stderr);
        assert!(done.status.success(), "{args:?}: {said}");
        String::from_utf8(done.stdout).unwrap()
    };
    let refused = |args: &[&str], why: &str| {
        let done = braggfit(&folder, args);
        let said = String::from_utf8_lossy(&done.stderr);
        assert!(!done.status.success() && said.contains(why), "{said}");
    };

    let picked = ok(&["fragment", "a.toml", "S1", "O1", "O1 -x+1,-y+1,-z+1"]);
    let lines: Vec<&str> = picked
        .lines()
        .filter(|line| line.contains("1.47"))
        .collect();
    assert_eq!(lines.len(), 2, "{picked}");
    assert!(
        !picked.contains("O2") && !picked.contains("[[body]]"),
        "{picked}"
    );

    let whole = ok(&["fragment", "a.toml", "S1", "--whole"]);
    let atoms = |label| whole.lines().filter(|line| line.starts_with(label)).count();
    assert_eq!(
        [atoms("S1"), atoms("O1"), atoms("O2")],
        [1, 2, 2],
        "{whole}"
    );
    assert!(!whole.contains("K1"), "{whole}");
    let without = ["--whole", "--without-bonds", "S-O"];
    let alone = [&["fragment", "a.toml", "S1"][..], &without].concat();
    refused(&alone, "one atom is no molecule");

    let to = ["--body", "so2", "--first", "S1", "--save", "with.h5"];
    let made = ok(&[&["fragment", "a.toml", "S1", "O1", "O2"][..], &to].concat());
    assert!(made.contains("[[body]]\nname = \"so2\""), "{made}");
    let named = ok(&["params", "with.h5"]);
    assert!(named.contains("salt/so2/O1/distance"), "{named}");
    let body = &made[made.find("[[body]]").unwrap()..];
    let text = std::fs::read_to_string(folder.join("a.toml")).unwrap();
    std::fs::write(folder.join("b.toml"), format!("{text}\n{body}")).unwrap();
    let named = ok(&["params", "b.toml"]);
    assert!(named.contains("salt/so2/O1/distance"), "{named}");

    refused(&["fragment", "a.toml", "S2"], "no atom S2");
    refused(
        &["fragment", "a.toml", "S1", "K1 -x,y,z"],
        "has no K1 -x,y,z",
    );
    refused(&["fragment", "a.toml", "S1", "--save", "x.h5"], "--body");
    refused(
        &["fragment", "a.toml", "S1", "--without-bonds", "SO"],
        "Pb-O",
    );
}
