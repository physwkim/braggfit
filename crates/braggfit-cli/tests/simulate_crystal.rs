//! The reflections of a simulated crystal, and what a refinement makes of them.

#[path = "../../braggfit-io/tests/support/scratch.rs"]
mod scratch;

use std::path::{Path, PathBuf};
use std::process::Command;

struct Place(PathBuf);

/// Of `oblique.cif`. The vertical is along x of the usual axes: a along x, b in the plane of x and y.
const MATRIX: &str =
    "0.0176711,-0.0189555,0.1447695,0.2000000,0.0000000,0.0000000,0.0649839,0.1752437,-0.0000000";

fn input(head: &str, moment: f64, scale: f64) -> String {
    let cif =
        Path::new(env!("CARGO_MANIFEST_DIR")).join("../braggfit-engine/tests/data/oblique.cif");
    format!(
        r#"{head}
[instrument]
wavelength = 0.8
radiation = "neutron"
[model]
background_terms = 0
[[phase]]
name = "g"
cif = "{}"
[phase.magnetic]
waves = [[0, 0, 0], [0, 0, 0.31]]
[[phase.magnetic.moments.atoms]]
name = "m"
site = "Pb1"
form_factor = {{ table = [[0, 1], [0.3, 0.6], [0.6, 0.2], [1.3, 0]] }}
moments = [{{ real = [0, 0, {moment}] }}, {{ real = [3, 0, 0] }}]
[parameters]
"g/scale" = {scale}
"#,
        cif.display()
    )
}

impl Place {
    fn run(&self, arguments: &[&str]) -> Result<String, String> {
        let done = Command::new(env!("CARGO_BIN_EXE_braggfit"))
            .current_dir(&self.0)
            .args(arguments)
            .output()
            .unwrap();
        match done.status.success() {
            true => Ok(String::from_utf8(done.stdout).unwrap()),
            false => Err(String::from_utf8(done.stderr).unwrap()),
        }
    }

    fn made(&self, name: &str, more: &[&str]) -> Result<String, String> {
        let range = ["--from", "4", "--to", "30"];
        let asked = ["simulate-crystal", "model.toml", "--out", name];
        self.run(&[&asked[..], &range, more].concat())?;
        Ok(std::fs::read_to_string(self.0.join(name)).unwrap())
    }
}

/// Name, value and esd in the output of a refinement.
fn refined(said: &str, name: &str) -> [f64; 2] {
    let line = said.lines().find(|line| line.starts_with(name)).unwrap();
    let mut words = line
        .split_whitespace()
        .filter(|word| *word != "esd")
        .skip(1);
    let mut next = || words.next().unwrap().parse().unwrap();
    [next(), next()]
}

fn rows(text: &str) -> Vec<Vec<f64>> {
    let rows = text.lines().filter(|line| {
        line.trim_start()
            .starts_with(['-', '0', '1', '2', '3', '4', '5', '6', '7', '8', '9'])
    });
    rows.map(|line| {
        let words = line.split_whitespace();
        words.map(|word| word.parse().unwrap()).collect()
    })
    .collect()
}

#[test]
fn a_simulated_crystal_is_refined_to_the_model_it_is_of() {
    let place = Place(scratch::folder().join("crystal"));
    std::fs::create_dir_all(&place.0).unwrap();
    let write = |name: &str, text: String| std::fs::write(place.0.join(name), text).unwrap();
    write("model.toml", input("", 2.0, 0.5));

    let text = place
        .made("made.hkl", &["--counts", "100000", "--seed", "7"])
        .unwrap();
    assert!(text.contains("wavelength 0.8\nwave 0 0 0.31"), "{text}");
    assert!(rows(&text).iter().any(|row| row[3] > 0.0), "no satellite");
    let of = |flipping: &str, list: &str| {
        format!("[data]\nfile = \"{list}\"\n[data.intensities]\nformat = \"columns\"\n{flipping}")
    };
    let stage = "[[stage]]\nfree = [\"g/scale\"]\n[[stage]]\nfree = [\"g/scale\", \"g/m/mz\"]\n";
    let wrong = stage.replace("g/m/mz", "g/m/mzz");
    write("wrong.toml", input(&of("", "made.hkl"), 1.5, 0.4) + &wrong);
    let done = Command::new(env!("CARGO_BIN_EXE_braggfit"))
        .current_dir(&place.0)
        .args(["rietveld", "wrong.toml"])
        .output()
        .unwrap();
    let [said, told] = [done.stdout, done.stderr].map(|text| String::from_utf8(text).unwrap());
    assert!(!done.status.success());
    assert!(
        told.contains("stage 2: ") && told.contains("g/m/mzz"),
        "{told}"
    );
    assert!(!said.contains("== stage"), "{said}");
    write("fit.toml", input(&of("", "made.hkl"), 1.5, 0.4) + stage);
    let said = place.run(&["rietveld", "fit.toml"]).unwrap();
    for (name, truth) in [("g/scale", 1.0), ("g/m/mz", 2.0)] {
        let last = &said[said.rfind(name).unwrap()..];
        let [value, esd] = refined(last, name);
        assert!(
            (value - truth).abs() < 4.0 * esd,
            "{name} {value} {esd}\n{said}"
        );
    }

    let bare = place.made("bare.hkl", &[]).unwrap();
    assert!(rows(&bare).iter().all(|row| *row.last().unwrap() == 0.0));
    assert_eq!(rows(&bare).len(), rows(&text).len());

    let polarized = ["--polarization", "0.9", "--counts", "1000000"];
    let ratios = |more: &[&str]| {
        let text = place
            .made("ratios.hkl", &[&polarized[..], more].concat())
            .unwrap();
        rows(&text)
    };
    let turned = ratios(&["--orientation", MATRIX]);
    assert!(turned.iter().any(|row| (row[4] - 1.0).abs() > 0.2));
    assert_eq!(turned.len(), rows(&text).len());
    let of_wave = |field: &str| {
        let made = rows(&place.made("wave.hkl", &["--field", field]).unwrap());
        let own = made.into_iter().filter(|row| row[3] != 0.0);
        own.map(|row| (row[4] - 1.0).abs()).fold(0.0, f64::max)
    };
    assert!(of_wave("0,0,1") < 1.0e-6);
    let helix = "{ real = [3, 0, 0], imaginary = [0, 3, 0] }";
    write(
        "model.toml",
        input("", 2.0, 0.5).replace("{ real = [3, 0, 0] }", helix),
    );
    assert!(of_wave("0,0,1") > 0.5);
    write("model.toml", input("", 2.0, 0.5));
    assert_eq!(
        turned,
        ratios(&["--field", "0.0649839,0.1752437,-0.0000000"])
    );

    let cell = "0,0,0.4,0,0.3,0,0.2,0,0";
    let refused = place.made("no.hkl", &["--orientation", cell]).unwrap_err();
    assert!(refused.contains("not one of the cell"), "{refused}");
}

#[test]
fn a_model_with_what_a_crystal_alone_has_is_simulated() {
    let place = Place(scratch::folder().join("crystal-alone"));
    std::fs::create_dir_all(&place.0).unwrap();
    let made = |change: &dyn Fn(String) -> String| {
        let text = change(input("", 2.0, 0.5));
        std::fs::write(place.0.join("model.toml"), text).unwrap();
        rows(&place.made("made.hkl", &[]).unwrap())
    };
    let plain = made(&|text| text);
    let weakened = made(&|text| {
        let own = "[phase.magnetic]\n";
        let of = "[phase.extinction]\nmodel = \"anisotropic\"\n[phase.magnetic]\n";
        text.replace(own, of) + "\"g/extinction11\" = 0.05\n"
    });
    assert_eq!(plain.len(), weakened.len());
    let less = |other: &[Vec<f64>]| {
        let pairs = plain.iter().zip(other);
        pairs.filter(|(a, b)| b[4] < 0.99 * a[4]).count()
    };
    assert!(less(&weakened) > 0, "no extinction");

    // The cell that the matrix is compared with comes without a powder pattern.
    let polarized = ["--polarization", "0.9", "--orientation", MATRIX];
    let ratios = rows(&place.made("ratios.hkl", &polarized).unwrap());
    assert!(ratios.iter().any(|row| (row[4] - 1.0).abs() > 0.2));
}

/// Intensities by index of a square cell with one moment.
fn square(place: &Place, moment: [f64; 3], domain2: Option<f64>) -> Vec<([i32; 3], f64)> {
    let mut text = String::from(
        "[instrument]\nwavelength = 0.8\nradiation = \"neutron\"\n[model]\nbackground_terms = 0\n\
         [[phase]]\nname = \"g\"\ncif = \"square.cif\"\n",
    );
    if domain2.is_some() {
        text += "magnetic_domains = [{ rotation = [[0, -1, 0], [1, 0, 0], [0, 0, 1]] }]\n";
    }
    text += &format!(
        "[phase.magnetic]\nwaves = [[0, 0, 0]]\n[[phase.magnetic.moments.atoms]]\nname = \"m\"\n\
         site = \"Pb1\"\nform_factor = {{ table = [[0, 1], [0.3, 0.6], [0.6, 0.2], [1.3, 0]] }}\n\
         moments = [{{ real = {moment:?} }}]\n"
    );
    if let Some(share) = domain2 {
        text += &format!("[parameters]\n\"g/domain2\" = {share}\n");
    }
    std::fs::write(place.0.join("model.toml"), text).unwrap();
    let made = rows(&place.made("square.hkl", &[]).unwrap());
    let mut made: Vec<_> = (made.iter())
        .map(|row| ([0, 1, 2].map(|i| row[i] as i32), row[row.len() - 2]))
        .collect();
    made.sort_by_key(|own| own.0);
    made
}

#[test]
fn a_domain_turned_by_a_quarter_has_the_moment_along_the_other_axis() {
    let place = Place(scratch::folder().join("domains"));
    std::fs::create_dir_all(&place.0).unwrap();
    let cif = "data_square\n_cell_length_a 5\n_cell_length_b 5\n_cell_length_c 7\n\
               _cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 90\n\
               _symmetry_space_group_name_H-M 'P 1'\nloop_\n_atom_site_label\n\
               _atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n\
               _atom_site_fract_z\n_atom_site_occupancy\nPb1 Pb 0 0 0 1\nO1 O 0.1 0.3 0.2 1\n";
    std::fs::write(place.0.join("square.cif"), cif).unwrap();
    let along_a = square(&place, [3.0, 0.0, 0.0], None);
    let along_b = square(&place, [0.0, 3.0, 0.0], None);
    let both = square(&place, [3.0, 0.0, 0.0], Some(0.3));
    assert!(along_a.len() > 100 && both.len() == along_a.len());
    let mut most: f64 = 0.0;
    for ((a, b), found) in along_a.iter().zip(&along_b).zip(&both) {
        assert!(a.0 == b.0 && a.0 == found.0);
        let mean = 0.7 * a.1 + 0.3 * b.1;
        assert!((found.1 - mean).abs() < 1.0e-4 * mean, "{found:?} {mean}");
        most = most.max((a.1 - found.1).abs() / found.1);
    }
    assert!(most > 0.05, "{most}");
}

#[test]
fn an_orientation_is_compared_with_the_cell_of_the_parameters() {
    let place = Place(scratch::folder().join("oriented"));
    std::fs::create_dir_all(&place.0).unwrap();
    let text = input("", 2.0, 0.5) + "\"g/a\" = 10.0\n";
    std::fs::write(place.0.join("model.toml"), text).unwrap();
    let of_double = "0.00883555,-0.0189555,0.1447695,0.1000000,0.0000000,0.0000000,0.03249195,0.1752437,-0.0000000";
    let made = |matrix| {
        let more = ["--polarization", "0.9", "--orientation", matrix];
        place.made("made.hkl", &more)
    };
    let refused = made(MATRIX).unwrap_err();
    assert!(refused.contains("not one of the cell"), "{refused}");
    made(of_double).unwrap();
}

#[test]
fn the_representations_of_shifts_and_of_moments_are_listed() {
    let place = Place(scratch::folder().join("representations"));
    std::fs::create_dir_all(&place.0).unwrap();
    let cif = Path::new(env!("CARGO_MANIFEST_DIR")).join("../braggfit-engine/tests/data/oxide.cif");
    let text = format!(
        "[instrument]\nwavelength = 1.5\nradiation = \"neutron\"\n\
         [[phase]]\nname = \"g\"\ncif = \"{}\"\n",
        cif.display()
    );
    std::fs::write(place.0.join("model.toml"), text).unwrap();
    let listed = |more: &[&str]| {
        let asked = ["representations", "model.toml", "--atom", "Ti1"];
        let wave = ["--wave", "0,0,0"];
        place.run(&[&asked[..], &wave, more].concat()).unwrap()
    };
    let found = |text: &str| {
        let own = text
            .lines()
            .find(|line| line.ends_with(": 3 basis vectors"));
        own.unwrap().to_owned()
    };
    let (moments, shifts) = (listed(&[]), listed(&["--displacements"]));
    assert_ne!(found(&moments), found(&shifts), "{moments}");

    let heading = |text: &str| {
        text.lines()
            .filter(|l| l.starts_with("== representation "))
            .count()
    };
    let threefold = moments.lines().find(|line| line.starts_with("z,x,y "));
    let threefold = threefold.unwrap().split_whitespace().take(5);
    assert!(
        threefold.eq(["z,x,y", "3+", "x,x,x", "1", "1"]),
        "{moments}"
    );
    assert!(moments.contains("= exp(2πi/3)"), "{moments}");
    let write = |operation: &str| {
        let own = format!(r#"{{"operations": ["{operation}"], "representations": [[[[1]]]]}}"#);
        std::fs::write(place.0.join("own.json"), own).unwrap();
    };
    write("x,y,z");
    let ask = |more: &[&str]| {
        let asked = ["representations", "general.toml", "--atom", "Pb1"];
        place.run(&[&asked[..], more].concat())
    };
    let text = std::fs::read_to_string(place.0.join("model.toml")).unwrap();
    let text = text.replace("oxide.cif", "general.cif");
    std::fs::write(place.0.join("general.toml"), text).unwrap();
    let refused = ask(&["--wave", "0,0,0", "--irreps", "own.json"]).unwrap_err();
    assert!(refused.contains("no matrix for the operation"), "{refused}");
    let only = ask(&["--wave", "0.1,0.23,0.37", "--irreps", "own.json"]).unwrap();
    assert_eq!(heading(&only), 1);
    // One cell further its phase is not 0.
    write("x+1,y,z");
    let refused = ask(&["--wave", "0.1,0.23,0.37", "--irreps", "own.json"]).unwrap_err();
    assert!(refused.contains("lattice translation"), "{refused}");

    let table = "TITLE none\nSPGR P 1\n! by hand\nLITTLE_GROUP  1  1  -1\nGK_SYMM1  x+1,y,z\n\
                 IRREPR#1  1\nIRREPI#1  0.1\nKVEC 0.1 0.23 0.37 GP\n";
    let list = |table: &str| {
        std::fs::write(place.0.join("own.smb"), table).unwrap();
        ask(&["--wave", "0.1,0.23,0.37", "--irreps", "own.smb"])
    };
    assert_eq!(list(table).unwrap(), only);
    let refused = list(&table.replace("  0.1\n", "  -0.1\n")).unwrap_err();
    assert!(refused.contains("lattice translation"), "{refused}");
}

/// FullProf's file of a white beam names no phases, so each has its own.
#[test]
fn two_phases_in_a_white_beam_have_a_list_each() {
    let place = Place(scratch::folder().join("white"));
    std::fs::create_dir_all(&place.0).unwrap();
    let write = |name: &str, text: String| std::fs::write(place.0.join(name), text).unwrap();
    let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("../braggfit-engine/tests/data");
    let mut fit = String::from("[model]\nbackground_terms = 0\n");
    for (name, scale) in [("general", 0.5), ("oblique", 0.3)] {
        let cif = data.join(format!("{name}.cif"));
        let phase = format!(
            "[[phase]]\nname = \"{name}\"\ncif = \"{}\"\n",
            cif.display()
        );
        let instrument = "instrument]\nradiation = \"neutron\"\n";
        write(
            "model.toml",
            format!(
                "[{instrument}wavelength = 0.8\n[model]\nbackground_terms = 0\n{phase}\
                 [parameters]\n\"{name}/scale\" = {scale}\n"
            ),
        );
        let made = place
            .made("made.hkl", &["--counts", "100000", "--seed", "7"])
            .unwrap();
        let mut list = String::from("t\n(3i4,2f12.3,i4,f9.4)\n0\n");
        for (row, wavelength) in rows(&made).iter().zip([0.6, 0.8, 1.0].iter().cycle()) {
            let [h, k, l, value, sigma] = row[..] else {
                panic!("{row:?}");
            };
            list += &format!("{h:4}{k:4}{l:4}{value:12.3}{sigma:12.3}   1{wavelength:9.4}\n");
        }
        write(&format!("{name}.int"), list);
        fit += &format!(
            "{phase}patterns = [\"in_{name}\"]\n[[pattern]]\nname = \"in_{name}\"\n[pattern.data]\n\
             file = \"{name}.int\"\nintensities = {{ format = \"white\", phase = \"{name}\" }}\n\
             [pattern.{instrument}"
        );
    }
    fit += "[parameters]\n\"general/Pb1/x\" = 0.153\n\"oblique/Pb1/x\" = 0.147\n\
            [[stage]]\nfree = [\"*/scale\"]\n[[stage]]\nfree = [\"*/scale\", \"*/Pb1/x\"]\n";
    write("fit.toml", fit);
    let said = place.run(&["rietveld", "fit.toml"]).unwrap();
    for (name, truth) in [
        ("general/Pb1/x", 0.15),
        ("oblique/Pb1/x", 0.15),
        ("in_general/general/scale", 1.0),
        ("in_oblique/oblique/scale", 1.0),
    ] {
        let last = &said[said.rfind(name).unwrap()..];
        let [value, esd] = refined(last, name);
        assert!(
            (value - truth).abs() < 4.0 * esd,
            "{name} {value} {esd}\n{said}"
        );
    }
}

#[test]
fn an_intensity_too_small_for_counts_is_refused() {
    let place = Place(scratch::folder().join("dark"));
    std::fs::create_dir_all(&place.0).unwrap();
    let occupancies = ["Pb1", "S1", "O1"].map(|site| format!("\"g/{site}/occ\" = 1e-160\n"));
    let text = input("", 2.0, 1.0) + &occupancies.concat();
    std::fs::write(place.0.join("model.toml"), text).unwrap();
    let refused = place.made("made.hkl", &["--counts", "1000"]).unwrap_err();
    assert!(refused.contains("given counts"), "{refused}");
}
