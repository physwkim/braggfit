#[path = "../../braggfit-io/tests/support/scratch.rs"]
mod scratch;

use std::path::Path;
use std::process::Command;

#[test]
fn a_map_of_mismatch_and_one_of_energy_are_made() {
    let input = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/tiny.toml");
    let run = |options: &[&str]| {
        let mut command = Command::new(env!("CARGO_BIN_EXE_braggfit"));
        let command = command.arg("valence-map").arg(&input).args(options);
        let usual = [
            "--ion",
            "Pb2+",
            "--charges",
            "Pb=2, S=6, O=-2",
            "--step",
            "0.6",
        ];
        command.args(usual).output().unwrap()
    };
    let done = run(&["--pair", "Pb2+ O2- 2.112"]);
    let said = String::from_utf8_lossy(&done.stderr);
    assert!(done.status.success(), "{said}");
    let text = String::from_utf8(done.stdout).unwrap();
    for part in [
        "bond valence mismatch of Pb2+",
        "Pb1: ",
        "without end along a",
    ] {
        assert!(text.contains(part), "{part} in {text}");
    }
    let energy = ["--pair", "Pb2+ O2- 2.112", "--well", "O2- 2.6"];
    let done = run(&energy);
    let said = String::from_utf8_lossy(&done.stderr);
    assert!(
        !done.status.success() && said.contains("radius of S6+"),
        "{said}"
    );
    // Made up.
    let ions = scratch::folder().join("ions.txt");
    let lines = "Pb2+ 0.13 1.2 9\nS6+ 0.1 0.3 4\nO2- 0.2 1.4\n";
    std::fs::write(&ions, lines).unwrap();
    let table = ["--table", ions.to_str().unwrap()];
    let done = run(&[&table[..], &["--energy", "--screening", "0.7"]].concat());
    let said = String::from_utf8_lossy(&done.stderr);
    assert!(done.status.success(), "{said}");
    let text = String::from_utf8(done.stdout).unwrap();
    assert!(text.contains("energy of Pb2+"), "{text}");
    let done = run(&["--pair", "Pb2+ O2- 2.112", "--energy"]);
    let said = String::from_utf8_lossy(&done.stderr);
    assert!(said.contains("needs one with softness"), "{said}");
    let path = scratch::folder().join("valence-map.ccp4");
    let more = ["--radii", "Pb=1.19, S=0.29", "--screening", "0.75", "--out"];
    let done = run(&[&energy, &more[..], &[path.to_str().unwrap()]].concat());
    let said = String::from_utf8_lossy(&done.stderr);
    assert!(done.status.success(), "{said}");
    let map = std::fs::read(&path).unwrap();
    assert_eq!(&map[208..211], b"MAP");
    let size = [0, 4, 8].map(|at| u32::from_le_bytes(map[at..at + 4].try_into().unwrap()));
    assert_eq!(map.len(), 1024 + 4 * size.iter().product::<u32>() as usize);
}
