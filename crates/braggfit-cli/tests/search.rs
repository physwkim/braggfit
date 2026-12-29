//! `braggfit search` from the input to the refinement of what it found.

#[path = "../../braggfit-io/tests/support/scratch.rs"]
mod scratch;

use std::f64::consts::PI;
use std::path::{Path, PathBuf};
use std::process::Command;

fn braggfit(arguments: &[&Path]) -> (i32, String) {
    let done = Command::new(env!("CARGO_BIN_EXE_braggfit"))
        .args(arguments)
        .output()
        .unwrap();
    let text = String::from_utf8(done.stdout).unwrap() + &String::from_utf8_lossy(&done.stderr);
    (done.status.code().unwrap(), text)
}

fn folder(name: &str) -> PathBuf {
    let folder = scratch::folder().join(name);
    std::fs::create_dir_all(&folder).unwrap();
    folder
}

const ATOMS: [(f64, f64, [f64; 3]); 3] = [
    (9.0, 0.010, [0.15, 0.22, 0.31]),
    (3.0, 0.008, [0.4, 0.1, 0.7]),
    (6.0, 0.015, [0.6, 0.35, 0.12]),
];

/// |F|² in P 21 21 21 with a, b, c = 6, 7, 8 Å.
fn squares(atoms: &[(f64, f64, [f64; 3])]) -> Vec<([i32; 3], f64)> {
    let mut list = Vec::new();
    for h in 0..7_i32 {
        for k in 0..8_i32 {
            for l in 0..9_i32 {
                let s = f64::from(h * h) / 36.0 + f64::from(k * k) / 49.0 + f64::from(l * l) / 64.0;
                if !(0.001..=1.0).contains(&s) {
                    continue;
                }
                let mut sum = [0.0; 2];
                for &(length, u, [x, y, z]) in atoms {
                    let weight = length * (-2.0 * PI * PI * u * s).exp();
                    for [x, y, z] in [
                        [x, y, z],
                        [0.5 - x, -y, 0.5 + z],
                        [-x, 0.5 + y, 0.5 - z],
                        [0.5 + x, 0.5 - y, -z],
                    ] {
                        let phase = f64::from(h) * x + f64::from(k) * y + f64::from(l) * z;
                        sum[0] += weight * (2.0 * PI * phase).cos();
                        sum[1] += weight * (2.0 * PI * phase).sin();
                    }
                }
                let square = sum[0].powi(2) + sum[1].powi(2);
                if square > 1.0e-6 {
                    list.push(([h, k, l], square));
                }
            }
        }
    }
    list
}

/// Of general.cif, with lengths of 9, 3 and 6 fm.
fn intensities() -> String {
    let mut list = "made up\n(3i4,2f12.4)\n 1.5000 0 0\n".to_owned();
    for ([h, k, l], square) in squares(&ATOMS) {
        list += &format!("{h:4}{k:4}{l:4}{square:12.4}{:12.4}\n", 1.0 + 0.02 * square);
    }
    list
}

#[test]
fn a_list_of_intensities_needs_no_pattern() {
    let folder = folder("search_list");
    std::fs::write(folder.join("made.int"), intensities()).unwrap();
    let cif =
        Path::new(env!("CARGO_MANIFEST_DIR")).join("../braggfit-engine/tests/data/general.cif");
    let input = folder.join("list.toml");
    let text = format!(
        "[instrument]\nradiation = \"neutron\"\nwavelength = 1.5\n\
         [[phase]]\nname = \"g\"\ncif = {cif:?}\nlengths = {{ Pb1 = 9, S1 = 3, O1 = 6 }}\n\
         [parameters]\n\"g/*/x\" = {{ value = 0.33 }}\n\
         [search]\nintensities = \"made.int\"\noptions = {{ runs = 4, cycles = 60 }}\n"
    );
    std::fs::write(&input, text).unwrap();

    let (code, said) = braggfit(&["search".as_ref(), &input]);
    assert_eq!(code, 0, "{said}");
    let (_, best) = said.split_once("== solution 1: ").unwrap();
    let cost = best.split_once("cost ").unwrap().1.split(' ').next();
    assert!(cost.unwrap().parse::<f64>().unwrap() < 1.0e-3, "{said}");

    let saved = folder.join("made.json");
    let (code, said) = braggfit(&["search".as_ref(), &input, "--save".as_ref(), &saved]);
    assert!(code == 1 && said.contains("no project to save"), "{said}");
    let (code, said) = braggfit(&["lebail".as_ref(), &input]);
    assert!(code == 1 && said.contains("needs [data]"), "{said}");

    // The same list as the data, whose stages are no Le Bail fits.
    let list: String = intensities().split_inclusive('\n').skip(3).collect();
    std::fs::write(folder.join("made.hkl"), list).unwrap();
    let text = std::fs::read_to_string(&input).unwrap();
    let text = text.replace("intensities = \"made.int\"\n", "").replace(
        "[parameters]",
        "[parameters]\n\"g/scale\" = { refine = true }",
    ) + "[data]\nfile = \"made.hkl\"\nintensities = { format = \"columns\" }\n\
           [[stage]]\nfree = [\"g/scale\"]\n";
    let own = folder.join("own.toml");
    std::fs::write(&own, text).unwrap();
    let (code, said) = braggfit(&["search".as_ref(), &own, "--save".as_ref(), &saved]);
    assert!(code == 0 && !said.contains("Le Bail"), "{said}");
    let (code, said) = braggfit(&["rietveld".as_ref(), &saved]);
    assert!(code == 0 && said.contains("wR(F²)"), "{said}");
}

#[test]
fn two_patterns_are_searched_for_one_structure() {
    let folder = folder("search_two");
    let cif =
        Path::new(env!("CARGO_MANIFEST_DIR")).join("../braggfit-engine/tests/data/general.cif");
    let list = |lengths: [f64; 3]| {
        let mut atoms = ATOMS;
        for (atom, length) in atoms.iter_mut().zip(lengths) {
            atom.0 = length;
        }
        let of = |([h, k, l], square): ([i32; 3], f64)| {
            format!("{h} {k} {l} {square:.4} {:.4}\n", 1.0 + 0.02 * square)
        };
        squares(&atoms).into_iter().map(of).collect::<String>()
    };
    std::fs::write(folder.join("one.hkl"), list([9.0, 3.0, 6.0])).unwrap();
    std::fs::write(folder.join("two.hkl"), list([2.0, 8.0, -4.0])).unwrap();
    let pattern = |name: &str, lengths: &str| {
        format!(
            "[[pattern]]\nname = {name:?}\nlengths.g = {{ {lengths} }}\n\
             [pattern.data]\nfile = \"{name}.hkl\"\nintensities = {{ format = \"columns\" }}\n\
             [pattern.instrument]\nradiation = \"neutron\"\nwavelength = 1.5\n"
        )
    };
    let text = pattern("one", "Pb1 = 9, S1 = 3, O1 = 6")
        + &pattern("two", "Pb1 = 2, S1 = 8, O1 = -4")
        + &format!(
            "[[phase]]\nname = \"g\"\ncif = {cif:?}\n\
             [parameters]\n\"g/*/x\" = {{ value = 0.33 }}\n\
             [search]\npattern = \"one\"\noptions = {{ runs = 12, cycles = 60 }}\n\
             [[search.beside]]\npattern = \"two\"\nweight = 0.5\n"
        );
    let input = folder.join("two.toml");
    std::fs::write(&input, text).unwrap();
    let (code, said) = braggfit(&["search".as_ref(), &input]);
    assert_eq!(code, 0, "{said}");
    assert!(said.contains("one, weight 1: "), "{said}");
    assert!(said.contains("two, weight 0.5: "), "{said}");
    let (_, best) = said.split_once("== solution 1: ").unwrap();
    for name in ["one", "two"] {
        let (_, cost) = best.split_once(&format!("  {name}: cost ")).unwrap();
        let cost: f64 = cost.lines().next().unwrap().parse().unwrap();
        assert!(cost < 1.0e-3, "{said}");
    }

    // The stages of a powder beside a list.
    let examples = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples");
    for file in ["search.cif", "search.xy"] {
        std::fs::copy(examples.join(file), folder.join(file)).unwrap();
    }
    let text = std::fs::read_to_string(examples.join("search.toml")).unwrap();
    let text = text
        .replace("[data]", "[[pattern]]\nname = \"powder\"\n[pattern.data]")
        .replace("[instrument]", "[pattern.instrument]")
        .replace("[[instrument.line]]", "[[pattern.instrument.line]]")
        .replace("\"pattern/", "\"powder/")
        .replace("[model]", &(pattern("two", "Pb = 1") + "[model]"))
        .replace("\"g\"", "\"sulfate\"")
        .replace("lengths.g", "lengths.sulfate")
        .replace("wavelength = 1.5\n", "wavelength = 1.0\n");
    std::fs::write(
        &input,
        text.replace("[search]", "[search]\npattern = \"powder\""),
    )
    .unwrap();
    let left_out = "note: two is left out of the Le Bail fit: a list of intensities";
    let (code, said) = braggfit(&["search".as_ref(), &input]);
    assert!(code == 0 && said.contains(left_out), "{said}");
    let (_, best) = said.split_once("== solution 1: ").unwrap();
    let cost = best.split_once("cost ").unwrap().1.split(' ').next();
    assert!(cost.unwrap().parse::<f64>().unwrap() < 0.05, "{said}");

    let curves = folder.join("curves.txt");
    let (code, said) = braggfit(&["lebail".as_ref(), &input, "--calc".as_ref(), &curves]);
    assert!(code == 0 && said.contains(left_out), "{said}");
    assert!(!said.contains("wR(F²)"), "{said}");
    let made = |name: &str| folder.join(format!("curves-{name}.txt")).exists();
    assert_eq!((made("powder"), made("two")), (true, false));
}

#[test]
fn the_example_is_solved_and_refined() {
    let folder = folder("search_example");
    let examples = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples");
    let saved = folder.join("solved.json");
    let input = examples.join("search.toml");
    let (code, said) = braggfit(&[
        "search".as_ref(),
        &input,
        "--runs".as_ref(),
        "2".as_ref(),
        "--save".as_ref(),
        &saved,
    ]);
    assert_eq!(code, 0, "{said}");
    assert!(said.contains("2 of 2 runs"), "{said}");

    let stages = examples.join("search-stages.toml");
    let (code, said) = braggfit(&["rietveld".as_ref(), &saved, "--stages".as_ref(), &stages]);
    assert_eq!(code, 0, "{said}");
    let (_, last) = said.split_once("== stage 3 of 3").unwrap();
    let chi2 = last.split_once("chi2 ").unwrap().1.split(' ').next();
    assert!(chi2.unwrap().parse::<f64>().unwrap() < 1.1, "{said}");
}

#[test]
fn a_saved_project_takes_its_settings_from_a_file() {
    let folder = folder("search_settings");
    let settings = folder.join("settings.toml");
    std::fs::write(&settings, "phase = \"none\"\n").unwrap();
    let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
    let saved = folder.join("tiny.json");
    let (_, said) = braggfit(&[
        "lebail".as_ref(),
        &data.join("tiny.toml"),
        "--save".as_ref(),
        &saved,
    ]);
    assert!(saved.exists(), "{said}");
    let search = || braggfit(&["search".as_ref(), &saved, "--settings".as_ref(), &settings]);
    let (code, said) = search();
    assert!(
        code == 1 && said.contains("no phase is named none"),
        "{said}"
    );
    std::fs::write(&settings, "phases = \"g\"\n").unwrap();
    let (code, said) = search();
    assert!(
        code == 1 && said.contains("settings.toml") && said.contains("phases"),
        "{said}"
    );
}

/// Ni, Mn and O; every point of the profile has two reflections, of which the next one has one too.
#[test]
fn a_crystal_file_becomes_a_search_of_the_points_of_a_profile() {
    let folder = folder("search_cfl");
    let atoms = [
        (10.3, 0.010, [0.15, 0.22, 0.31]),
        (-3.73, 0.008, [0.4, 0.1, 0.7]),
        (5.803, 0.015, [0.6, 0.35, 0.12]),
    ];
    let squares = squares(&atoms);
    let mut list = String::new();
    let mut points = format!("! made up\n{}\n", squares.len() - 1);
    for ([h, k, l], square) in &squares {
        list += &format!("{h} {k} {l} {:.4} 1.0\n", square.sqrt());
    }
    for (at, pair) in squares.windows(2).enumerate() {
        let value = 10.0 + pair[0].1 + 0.5 * pair[1].1;
        points += &format!(
            "{} 2 {} {} {value:.4} {:.4} {value:.4} 10.0\n1.0 0.5\n",
            at + 1,
            at + 1,
            at + 2,
            1.0 + 0.02 * value
        );
    }
    std::fs::write(folder.join("made.hkl"), list).unwrap();
    std::fs::write(folder.join("made.spr"), points).unwrap();
    let mut text = "Cell 6 7 8 90 90 90\nSpgr P 21 21 21\n".to_owned();
    for (label, (_, u, _)) in ["Ni", "Mn", "O"].iter().zip(atoms) {
        let b = 8.0 * PI * PI * u;
        text += &format!("Atom {label} {label} 0.3 0.3 0.3 {b:.5} 1.0\n");
    }
    text += "Vary xyz 0 1 0 1\nHKL-OBS made.hkl\nPROFILE-OBS made.spr\nRADIATION neutrons\n\
             WAVE 1.5\nOptimize Powder_Profile 1.0\nAlgor_T 0 4 60 0 0.5\n";
    let input = folder.join("one.cfl");
    std::fs::write(&input, text).unwrap();

    let out = folder.join("out");
    let done = Command::new(env!("CARGO_BIN_EXE_braggfit-pcr"))
        .args(["convert".as_ref(), &*input, "--out".as_ref(), &*out])
        .output()
        .unwrap();
    assert!(
        done.status.success(),
        "{}",
        String::from_utf8_lossy(&done.stderr)
    );
    let (code, said) = braggfit(&["search".as_ref(), &out.join("project.toml")]);
    assert!(code == 0 || code == 2, "{said}");
    let (_, best) = said.split_once("== solution 1: ").unwrap();
    let cost = best.split_once("cost ").unwrap().1.split(' ').next();
    assert!(cost.unwrap().parse::<f64>().unwrap() < 1.0e-3, "{said}");
}

#[test]
fn the_moments_of_the_example_are_found_and_refined() {
    let folder = folder("search_moments");
    let examples = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples");
    let saved = folder.join("solved.json");
    let input = examples.join("moments.toml");
    let (code, said) = braggfit(&["search".as_ref(), &input, "--save".as_ref(), &saved]);
    assert_eq!(code, 0, "{said}");
    let (_, best) = said.split_once("== solution 1: ").unwrap();
    let (best, _) = best.split_once("== solution 2").unwrap();
    assert!(best.lines().next().unwrap().ends_with(" μB"), "{said}");
    let largest = best.lines().filter_map(|line| line.split_once("largest "));
    let size = |(_, size): (&str, &str)| size.strip_suffix(" μB")?.parse::<f64>().ok();
    let mut sizes: Vec<f64> = largest.filter_map(size).collect();
    sizes.sort_by(f64::total_cmp);
    assert!(
        (sizes[0] - 2.18).abs() < 0.1 && (sizes[1] - 2.42).abs() < 0.1,
        "{said}"
    );

    let (code, said) = braggfit(&["rietveld".as_ref(), &saved]);
    assert_eq!(code, 0, "{said}");
    let chi2 = said.split_once("chi2 ").unwrap().1.split(' ').next();
    assert!(chi2.unwrap().parse::<f64>().unwrap() < 1.1, "{said}");
}

#[test]
fn the_atoms_and_the_moments_of_the_example_are_found_together() {
    let folder = folder("search_joint");
    let examples = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples");
    for name in ["moments.xy", "moments.cif"] {
        std::fs::copy(examples.join(name), folder.join(name)).unwrap();
    }
    let input = std::fs::read_to_string(examples.join("moments.toml")).unwrap();
    let both = input.replace("[search.moments]", "[search.moments]\natoms = true");
    let path = folder.join("both.toml");
    std::fs::write(&path, both).unwrap();
    let (code, said) = braggfit(&["search".as_ref(), &path]);
    assert!(code == 0 || code == 2, "{said}");
    let (_, best) = said.split_once("== solution 1: ").unwrap();
    assert!(best.lines().next().unwrap().ends_with(" Å"), "{said}");
    assert!(best.contains("Mn1") && best.contains("largest "), "{said}");
}
