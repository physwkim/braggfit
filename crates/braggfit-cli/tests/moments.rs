//! What `braggfit rietveld` says about the moments that it refined.

#[path = "../../braggfit-io/tests/support/scratch.rs"]
mod scratch;

use std::path::Path;
use std::process::Command;

fn output(method: &str, input: &Path) -> String {
    let done = Command::new(env!("CARGO_BIN_EXE_braggfit"))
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

/// tiny.toml as a neutron pattern with one atom that has these moments.
fn input(name: &str, moments: &str) -> std::path::PathBuf {
    let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
    let text = std::fs::read_to_string(data.join("tiny.toml")).unwrap();
    let cif = data.join("../../../braggfit-engine/tests/data/general.cif");
    let text = text
        .replace("tiny.xye", data.join("tiny.xye").to_str().unwrap())
        .replace(
            "../../../braggfit-engine/tests/data/general.cif",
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
"#;
    let input = scratch::folder().join(format!("moments-{name}"));
    std::fs::write(&input, text + magnetic + "moments = " + moments).unwrap();
    input
}

#[test]
fn a_site_without_a_form_factor_is_named_before_the_r_values() {
    let input = input("moments.toml", "[{ real = [0, 0, 3] }]");
    let said = "no form factor given for g/Pb1";
    let text = output("rietveld", &input);
    let (before, _) = text.split_once("Rwp").unwrap();
    assert!(before.contains(said), "{text}");
    assert!(!output("lebail", &input).contains(said));
}

#[test]
fn a_moment_can_be_given_by_its_size_and_angles() {
    let run = |name: &str, moments: &str| {
        let done = Command::new(env!("CARGO_BIN_EXE_braggfit"))
            .args(["params", input(name, moments).to_str().unwrap()])
            .output()
            .unwrap();
        let [out, error] = [done.stdout, done.stderr].map(|b| String::from_utf8(b).unwrap());
        let of = |line: &&str| line.trim_start().starts_with("g/m/");
        let lines: Vec<String> = (out.lines().filter(of))
            .map(|line| {
                line.split_whitespace()
                    .take(2)
                    .collect::<Vec<_>>()
                    .join(" ")
            })
            .collect();
        (lines, error)
    };
    let (angles, error) = run(
        "angles.toml",
        "[{ real = { size = 3, theta = 60, phi = -30 } }]",
    );
    assert_eq!(
        angles,
        [
            "g/m/phi -30.00000000",
            "g/m/size 3.00000000",
            "g/m/theta 60.00000000"
        ],
        "{error}"
    );
    let (same, _) = run("same.toml", "[{ real = [0, 0, 3] }]\nspherical = true");
    assert_eq!(
        same,
        [
            "g/m/phi 0.00000000",
            "g/m/size 3.00000000",
            "g/m/theta 0.00000000"
        ]
    );
    for (moments, reason) in [
        ("[{ real = { size = 3, phi = 20 } }]", "one along z no phi"),
        (
            "[{ real = { size = 0, theta = 20 } }]",
            "of size 0 has no angles",
        ),
        ("[{ real = { size = -1 } }]", "0 or more"),
        ("[{ real = { size = 1, chi = 2 } }]", "chi"),
        (
            "[{ real = { size = 3 }, imaginary = [1, 0, 0] }]",
            "all its moments",
        ),
    ] {
        let (_, error) = run("refused.toml", moments);
        assert!(error.contains(reason), "{error}");
    }
}

#[test]
fn random_displacements_go_to_a_project() {
    let path = input("disorder.toml", "[{ real = [0, 0, 3] }]");
    let text = std::fs::read_to_string(&path).unwrap();
    std::fs::write(&path, text.replace("[[0, 0, 0.5]]", "[[0, 0, 0]]")).unwrap();
    let to = path.with_file_name("disorder.json");
    let run = |box_edge: &str, supercell: &str| {
        let mut command = Command::new(env!("CARGO_BIN_EXE_braggfit"));
        command.arg("random-displacements").arg(&path).arg("g");
        command.args(["--box", box_edge, "--supercell", supercell]);
        let done = command.arg("--save").arg(&to).output().unwrap();
        let [out, error] = [done.stdout, done.stderr].map(|b| String::from_utf8(b).unwrap());
        (done.status.success(), out, error)
    };
    let (done, out, error) = run("0.1", "1,1,2");
    assert!(done, "{error}");
    assert!(out.contains("atoms in the cell"), "{out}");
    let (done, _, error) = run("0.1", "1,2");
    assert!(!done && error.contains("three numbers"), "{error}");
}

#[test]
fn a_structure_goes_to_a_project_as_layers() {
    let path = input("layers.toml", "[{ real = [0, 0, 3] }]");
    let text = std::fs::read_to_string(&path).unwrap();
    let from = text.find("[phase.magnetic]").or(text.find("magnetic"));
    std::fs::write(&path, &text[..from.unwrap()]).unwrap();
    let to = path.with_file_name("layers.json");
    let mut command = Command::new(env!("CARGO_BIN_EXE_braggfit"));
    command.arg("stack-layers").arg(&path).args(["g", "Pb"]);
    let done = command.arg("--save").arg(&to).output().unwrap();
    let [out, error] = [done.stdout, done.stderr].map(|b| String::from_utf8(b).unwrap());
    assert!(done.status.success(), "{error}");
    for part in ["cell of a layer", "layer A", ": shift", "in the cell, of"] {
        assert!(out.contains(part), "{part}: {out}");
    }
    assert!(to.exists());
}

#[test]
fn random_moments_go_to_a_project() {
    let path = input("random.toml", "[{ real = [0, 0, 3] }]");
    let to = path.with_file_name("random.json");
    let run = |words: &[&str]| {
        let mut command = Command::new(env!("CARGO_BIN_EXE_braggfit"));
        let done = command.args(words).output().unwrap();
        let [out, error] = [done.stdout, done.stderr].map(|b| String::from_utf8(b).unwrap());
        assert!(done.status.success(), "{error}");
        out
    };
    let [from, to] = [&path, &to].map(|path| path.to_str().unwrap());
    let printed = run(&["random-moments", from, "g", "--size", "4", "--save", to]);
    let kept = run(&["params", to]);
    let number = |text: &str, name: &str| -> f64 {
        let line = text
            .lines()
            .find(|line| line.trim_start().starts_with(name));
        line.unwrap()
            .split_whitespace()
            .nth(1)
            .unwrap()
            .parse()
            .unwrap()
    };
    let moment = ["g/m/mx", "g/m/my", "g/m/mz"].map(|name| number(&printed, name));
    for (value, name) in moment.iter().zip(["g/m/mx", "g/m/my", "g/m/mz"]) {
        assert!((number(&kept, name) - value).abs() < 1.0e-4, "{name}");
    }
    let size = moment.iter().map(|m| m * m).sum::<f64>().sqrt();
    assert!((1.999..=4.001).contains(&size), "{moment:?}");
}

#[test]
fn a_helix_is_given_by_its_sizes_and_axis() {
    let run = |name: &str, moments: &str| {
        let path = input(name, moments);
        let text = std::fs::read_to_string(&path).unwrap();
        std::fs::write(&path, text.replace("[[0, 0, 0.5]]", "[[0, 0, 0.31]]")).unwrap();
        let mut command = Command::new(env!("CARGO_BIN_EXE_braggfit"));
        let done = command.args(["params", path.to_str().unwrap()]).output();
        let done = done.unwrap();
        let [out, error] = [done.stdout, done.stderr].map(|b| String::from_utf8(b).unwrap());
        let of = |line: &&str| line.trim_start().starts_with("g/m/");
        let words = |line: &str| {
            line.split_whitespace()
                .take(2)
                .collect::<Vec<_>>()
                .join(" ")
        };
        let lines: Vec<String> = out.lines().filter(of).map(words).collect();
        (lines, error)
    };
    let expected = [
        "g/m/chi 20.00000000",
        "g/m/isize -2.00000000",
        "g/m/phi -30.00000000",
        "g/m/size 3.00000000",
        "g/m/theta 60.00000000",
    ];
    let given = "[{ size = 3, isize = -2, theta = 60, phi = -30, chi = 20 }]";
    let (lines, error) = run("helix.toml", given);
    assert_eq!(lines, expected, "{error}");
    // By its components, along a and b of a cell with right angles.
    let (lines, error) = run(
        "helix-components.toml",
        "[{ real = [2, 0, 0], imaginary = [0, 1.5, 0] }]\nform = \"helix\"",
    );
    assert_eq!(lines.len(), 5, "{error}");
    assert!(lines.contains(&"g/m/isize 1.50000000".into()), "{lines:?}");
    for (moments, reason) in [
        ("[{ size = 3, isize = 0 }]", "isize is not 0"),
        ("[{ size = 3 }]", "isize"),
        (
            "[{ real = [2, 0, 0], imaginary = [1, 1.5, 0] }]\nform = \"helix\"",
            "no helix",
        ),
    ] {
        let (_, error) = run("helix-refused.toml", moments);
        assert!(error.contains(reason), "{error}");
    }
}

#[test]
fn multipoles_are_named_by_an_ion_and_their_orders() {
    let ions = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/made_up_ions.txt");
    let ions = ions.to_str().unwrap();
    let moments = |orders: &str| {
        format!(
            "[{{ real = [0, 0, 3] }}]\n\
             multipoles = {{ table = {ions:?}, ion = \"MX2\", orders = {orders} }}\n"
        )
    };
    let run = |name: &str, orders: &str| {
        let input = input(name, &moments(orders));
        let done = Command::new(env!("CARGO_BIN_EXE_braggfit"))
            .args(["params", input.to_str().unwrap()])
            .output()
            .unwrap();
        [done.stdout, done.stderr].map(|b| String::from_utf8(b).unwrap())
    };
    let [text, error] = run("multipoles.toml", "[2]");
    let names = text.split_whitespace();
    let names: Vec<&str> = names.filter(|word| word.contains("/multipole_")).collect();
    assert_eq!(names.len(), 5, "{text}{error}");
    assert!(names.contains(&"g/m/multipole_2_0"), "{text}");
    let [_, error] = run("no-multipoles.toml", "[2, 6]");
    assert!(error.contains("MX2") && error.contains('6'), "{error}");
    let [_, error] = run("twice-multipoles.toml", "[2, 2]");
    assert!(error.contains("multipole"), "{error}");
}

#[test]
fn the_moment_of_a_modulated_atom_has_the_multipoles_of_an_ion() {
    let ions = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/made_up_ions.txt");
    let ions = ions.to_str().unwrap();
    let nuclear = input("wave-multipoles.toml", "[]");
    let text = std::fs::read_to_string(&nuclear).unwrap();
    let (text, _) = text.split_once("[phase.magnetic]").unwrap();
    let text = text.replace("[[phase]]\n", "[[phase]]\nsymmetry = [\"x,y,z\"]\n");
    let wave = format!(
        "[phase.modulated]\nwave = [0, 0, 0.31]\n\
         period = {{ incommensurate = {{ order = 1 }} }}\noperations = [\"x1,x2,x3,x4,1\"]\n\
         [[phase.modulated.atoms]]\nsite = \"Pb1\"\n[phase.modulated.atoms.moment]\n\
         form_factor = {{ slater = {{ power = 4, zeta = 8 }} }}\n\
         multipoles = {{ table = {ions:?}, ion = \"MX2\", orders = [2] }}\n\
         mean = [0, 0, 3]\n"
    );
    std::fs::write(&nuclear, format!("{text}{wave}")).unwrap();
    let done = Command::new(env!("CARGO_BIN_EXE_braggfit"))
        .args(["params", nuclear.to_str().unwrap()])
        .output()
        .unwrap();
    let [text, error] = [done.stdout, done.stderr].map(|b| String::from_utf8(b).unwrap());
    let names = text.split_whitespace();
    let names: Vec<&str> = names.filter(|word| word.contains("/multipole_")).collect();
    assert_eq!(names.len(), 5, "{text}{error}");
    assert!(names.contains(&"g/Pb1/multipole_2_0"), "{text}");
}

#[test]
fn a_note_of_the_engine_is_no_warning() {
    let folder = scratch::folder();
    let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
    let general = data.join("../../../braggfit-engine/tests/data/general.cif");
    let cif = std::fs::read_to_string(general).unwrap();
    let cif = cif.replace("Pb1 Pb ", "Pb1 Ho ");
    std::fs::write(folder.join("holmium.cif"), cif).unwrap();
    let text = std::fs::read_to_string(data.join("tiny.toml")).unwrap();
    let text = text
        .replace("tiny.xye", data.join("tiny.xye").to_str().unwrap())
        .replace(
            "../../../braggfit-engine/tests/data/general.cif",
            "holmium.cif",
        )
        .replace("polarization = 0.5", "radiation = \"neutron\"");
    let input = folder.join("holmium.toml");
    let free = "\n[parameters]\n\"*background*\" = { refine = true }\n";
    std::fs::write(&input, text + free).unwrap();
    let out = folder.join("holmium.xy");
    for arguments in [
        vec!["rietveld", input.to_str().unwrap()],
        vec![
            "calc",
            input.to_str().unwrap(),
            "--out",
            out.to_str().unwrap(),
        ],
    ] {
        let done = Command::new(env!("CARGO_BIN_EXE_braggfit"))
            .args(&arguments)
            .output()
            .unwrap();
        let text = String::from_utf8(done.stdout).unwrap();
        let said = "the neutron scattering length of Ho is taken as";
        let lines: Vec<&str> = text.lines().filter(|line| line.contains(said)).collect();
        assert_eq!(lines.len(), 1, "{arguments:?}: {text}");
        assert!(lines[0].starts_with("note: g/Pb1: "), "{text}");
    }
}

#[test]
fn a_ferromagnet_has_a_net_moment_and_a_wave_none() {
    let wave = input("wave.toml", "[{ real = [0, 0, 3] }]");
    assert!(!output("rietveld", &wave).contains("net moment"));
    let text = std::fs::read_to_string(&wave).unwrap();
    let ferro = wave.with_file_name("moments-ferro.toml");
    let operations = "waves = [[0, 0, 0]]\n\
                      operations = [\"-x+1/2,-y,z+1/2,1\", \"-x,y+1/2,-z+1/2,-1\"]";
    std::fs::write(&ferro, text.replace("waves = [[0, 0, 0.5]]", operations)).unwrap();
    let text = output("rietveld", &ferro);
    // 12 μB in 336 Å³
    let said = "net moment of g: 12 μB per cell (0, 0, 12 along a, b, c), 3 μB per asymmetric \
                unit, 331.2 kA/m";
    assert!(text.contains(said), "{text}");
}

#[test]
fn a_map_of_the_moments_is_as_long_as_they_repeat() {
    let input = input("map.toml", "[{ real = [0, 0, 3] }]");
    let run = |options: &[&str]| {
        let mut command = Command::new(env!("CARGO_BIN_EXE_braggfit"));
        let done = command.arg("density").arg(&input).args(options);
        let done = done.output().unwrap();
        let said = String::from_utf8_lossy(&done.stderr).into_owned();
        (String::from_utf8(done.stdout).unwrap(), said)
    };
    let (text, said) = run(&["--map", "calculated", "--moment", "--along", "0,0,-1"]);
    let title = "# calculated map of the moment along [0 0 -1] of g in pattern, μB/Å³\n";
    assert!(text.starts_with(title), "{text}{said}");
    assert!(text.contains("the map holds 1 × 1 × 2 cells"), "{text}");
    let (text, said) = run(&["--map", "calculated", "--moment"]);
    assert!(text.contains(" along [0 0 1] of g "), "{text}{said}");
    let (_, said) = run(&["--along", "0,0,1"]);
    assert!(said.contains("--moment"), "{said}");
    let (_, said) = run(&["--moment", "--map", "patterson"]);
    assert!(said.contains("Patterson"), "{said}");
}
