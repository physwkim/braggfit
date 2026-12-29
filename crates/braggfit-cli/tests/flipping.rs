//! A list of flipping ratios from the input to the result.

#[path = "../../braggfit-io/tests/support/scratch.rs"]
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
    let cif =
        Path::new(env!("CARGO_MANIFEST_DIR")).join("../braggfit-engine/tests/data/oblique.cif");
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
        let done = Command::new(env!("CARGO_BIN_EXE_braggfit"))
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

/// The angles of the scattering vectors with the field say where that is.
#[test]
fn a_list_with_angles_needs_a_cell_with_a_volume() {
    let folder = scratch::folder().join("flat-cell");
    std::fs::create_dir_all(&folder).unwrap();
    let write = |name: &str, text: &str| std::fs::write(folder.join(name), text).unwrap();
    write(
        "ratios.int",
        "made up\n(3i4,2f8.4,i4,f8.4)\n 0.8 2 0 0.95 0.93 0 0 0\n   \
         1   0   0  1.2500  0.0100   1  1.0000\n   0   0   2  0.9000  0.0200   1  0.0000\n",
    );
    write(
        "ratios.toml",
        r#"[data]
file = "ratios.int"
[data.intensities]
format = "fullprof"
[instrument]
wavelength = 0.8
radiation = "neutron"
[model]
background_terms = 0
[[phase]]
name = "g"
cif = "flat.cif"
[phase.magnetic]
waves = [[0, 0, 0]]
[[phase.magnetic.moments.atoms]]
name = "m"
site = "Pb1"
form_factor = { table = [[0, 1], [0.3, 0.6], [0.6, 0.2], [1.3, 0]] }
moments = [{ real = [0, 0, 2] }]
"#,
    );
    let cif = |alpha: f64| {
        format!(
            "data_flat\n_cell_length_a 4\n_cell_length_b 5\n_cell_length_c 6\n\
             _cell_angle_alpha {alpha}\n_cell_angle_beta 90\n_cell_angle_gamma 150\n\
             _space_group_name_H-M_alt 'P 1'\nloop_\n_atom_site_label\n\
             _atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n\
             _atom_site_fract_z\n_atom_site_occupancy\n_atom_site_B_iso_or_equiv\n\
             Pb1 Pb 0 0 0 1 0.5\n"
        )
    };
    let run = || {
        let done = Command::new(env!("CARGO_BIN_EXE_braggfit"))
            .current_dir(&folder)
            .args(["calc", "ratios.toml", "--out", "calculated.txt"])
            .output()
            .unwrap();
        let error = String::from_utf8(done.stderr).unwrap();
        done.status.success().then_some(()).ok_or(error)
    };
    write("flat.cif", &cif(90.0));
    run().unwrap();
    write("flat.cif", &cif(20.0));
    let refused = run().unwrap_err();
    assert!(refused.contains("volume"), "{refused}");
}
