//! A phase of an input that comes from a structure file of SHELX.

use std::path::Path;

#[test]
fn an_input_takes_a_shelx_file_for_a_cif() {
    let folder = Path::new(env!("CARGO_TARGET_TMPDIR")).join("shelx-cli");
    std::fs::create_dir_all(&folder).unwrap();
    let points = (0..50).map(|i| format!("{:.1} 5\n", 10.0 + f64::from(i)));
    std::fs::write(folder.join("data.xy"), points.collect::<String>()).unwrap();
    let input = "[data]\nfile = \"data.xy\"\nsampling = \"point\"\nweighting = \"sqrt\"\n\
                 [instrument]\nwavelength = 1.2\npolarization = 0.5\n\
                 [model]\nbackground_terms = 2\n[[phase]]\nname = \"g\"\ncif = \"a.INS\"\n";
    std::fs::write(folder.join("a.toml"), input).unwrap();
    let open = |lattice: &str| {
        let structure = format!(
            "TITL made up\nCELL 0.71 4 5 6 90 90 90\nLATT {lattice}\nSFAC O\n\
             O1 1 0.1 0.2 0.3 11 0.01\nEND\n"
        );
        std::fs::write(folder.join("a.INS"), structure).unwrap();
        hrpd_cli::open(&folder.join("a.toml"))
    };
    assert!(open("-1").is_ok());
    let refusal = open("9").err().unwrap().to_string();
    assert!(refusal.contains("a.INS: line 3: LATT: "), "{refusal}");
}
