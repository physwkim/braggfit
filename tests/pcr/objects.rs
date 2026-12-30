//! Sites that are spherical shells or balls of atoms.

use braggfit::pcr::{Conversion, Input, Options, Pcr, convert_with};

const CRYSTAL: &str = include_str!("data/list.pcr");
const LIST: &str = "Made up\n(3i4,2f8.1,i4)\n 0.7000 1 0\n   \
                    1   0   0    90.0     3.0   1\n   \
                    0   0   2   120.0     4.0   1\n";
const NICKEL: &str = "Ni      NI      0.00000  0.00000  0.00000  0.30000   0.06250   0   0   0    0
                  0.00     0.00     0.00    11.00     0.00
";
const CELL: &str = "4.100000   4.100000   5.200000";

/// The first site as a shell: what follows its line of codes, and its codes.
struct Site<'a> {
    name: &'a str,
    kind: &'a str,
    values: [&'a str; 3],
    harmonics: &'a str,
}

const PLAIN: Site = Site {
    name: "C",
    kind: "SPHS",
    values: ["3.5 60 0 0 0 0 0", "21 0 0 0 0 0 0", "0 0 0 0 0 0 0"],
    harmonics: "",
};
const CUBIC: Site = Site {
    kind: "SASH",
    values: [
        "3.5 30 2.0 0.1 -0.2 0.3 0",
        "21 0 0 31 0 0 0",
        "0 0 0 0 0 0 0",
    ],
    harmonics: "klj 4 1 0 0 0 1 0 0 0 1\n 0 1  4 1  12 1  12 2\n",
    ..PLAIN
};
const REAL: Site = Site {
    kind: "SASH",
    values: [
        "3.5 60 1.0 0.1 -0.2 0.3 0",
        "0 0 0 0 0 0 0",
        "0 0 0 0 0 0 0",
    ],
    harmonics: "ylmp 4 1 0 0 0 1 0 0 0 1\n 0 0 1  2 0 1  3 1 1  4 2 1\n",
    ..PLAIN
};

impl Site<'_> {
    fn within(&self, group: &str, cell: &str) -> String {
        let [f, codes, rest] = self.values;
        let site = format!(
            "{} {} 0 0 0 1.2 0.0625 0 0 4 0\n 0 0 0 0 0\n {f}\n {codes}\n {rest}\n 0 0 0 0 0 0 0\n{}",
            self.name, self.kind, self.harmonics
        );
        assert!(CRYSTAL.contains(NICKEL) && CRYSTAL.contains(CELL));
        CRYSTAL
            .replace(NICKEL, &site)
            .replace("P 4/m m m ", &format!("{group} "))
            .replace(CELL, cell)
    }

    fn cubic(&self) -> String {
        self.within("P m -3 m", "14.1 14.1 14.1")
    }
}

fn convert(text: &str, drop_unsupported: bool) -> Result<Conversion, String> {
    let pcr = Pcr::parse(text).map_err(|issue| issue.to_string())?.pcr;
    let input = Input {
        list: Some(LIST.to_owned()),
        ..Input::default()
    };
    let options = Options {
        drop_unsupported,
        ..Options::default()
    };
    convert_with(&pcr, &[input], &options)
        .map_err(|issues| issues.iter().map(|issue| format!("{issue}\n")).collect())
}

fn project(text: &str) -> toml::Table {
    let conversion = convert(text, false).unwrap_or_else(|reasons| panic!("{reasons}"));
    conversion.files[0].1.parse().unwrap()
}

#[track_caller]
fn refused(text: &str, reason: &str) {
    let Err(reasons) = convert(text, false) else {
        panic!("converted");
    };
    assert!(reasons.contains(reason), "{reasons}");
}

fn value(project: &toml::Table, name: &str) -> f64 {
    let entry = project["parameters"].get(name);
    let entry = entry.unwrap_or_else(|| panic!("no {name} in {}", project["parameters"]));
    entry["value"].as_float().unwrap()
}

#[track_caller]
fn near(a: f64, b: f64) {
    assert!((a - b).abs() <= 1.0e-9 * b.abs(), "{a} for {b}");
}

#[test]
fn a_shell_is_read_and_written() {
    for site in [PLAIN, CUBIC, REAL] {
        let pcr = Pcr::parse(&site.cubic()).unwrap().pcr;
        let again = Pcr::parse(&pcr.to_string()).unwrap().pcr;
        assert_eq!(again.to_string(), pcr.to_string());
        let object = again.phases[0].atoms[0].object.as_ref().unwrap();
        assert_eq!(object.values.len(), 14);
        assert_eq!(object.harmonics.is_some(), site.kind == "SASH");
    }
}

#[test]
fn a_plain_shell_has_its_radius_and_all_its_atoms() {
    let plain = project(&PLAIN.cubic());
    let shell = &plain["phase"][0]["shells"]["C"];
    assert_eq!(shell["radius"].as_float(), Some(3.5));
    assert!(shell.get("order").is_none());
    let radius = &plain["parameters"]["Oxide/C/radius"];
    assert!(radius.get("refine").is_some());

    // Half the atoms with twice the coefficient of l = 0 scatter the same.
    let harmonic = project(&CUBIC.cubic());
    near(
        value(&harmonic, "Oxide/scale"),
        value(&plain, "Oxide/scale"),
    );
}

#[test]
fn a_ball_scatters_as_so_many_electrons() {
    let values = ["3.5 60 1 0 0 0 0", PLAIN.values[1], PLAIN.values[2]];
    let ball = |name| {
        Site {
            name,
            kind: "SPHE",
            values,
            ..PLAIN
        }
        .cubic()
    };
    let plain = project(&PLAIN.cubic());
    for name in ["C", "Xx"] {
        let project = project(&ball(name));
        let phase = &project["phase"][0];
        assert_eq!(
            phase["shells"][name]["ball"]["radius"].as_float(),
            Some(3.5)
        );
        let of = |project: &toml::Table, name| value(project, &format!("Oxide/{name}/occ"));
        near(of(&project, name), of(&plain, "C"));
        match phase.get("lengths") {
            Some(lengths) => assert_eq!(lengths[name].as_float(), Some(10.0)),
            None => {
                let form = &phase["form_factors"][name]["gaussians"];
                assert_eq!(form["constant"].as_float(), Some(1.0));
            }
        }
    }
}

#[test]
fn a_ball_may_thin_out_towards_its_surface() {
    let site = Site {
        kind: "SPHE",
        values: ["3.5 60 2 0 0 0 0", PLAIN.values[1], PLAIN.values[2]],
        ..PLAIN
    };
    let project = project(&site.cubic());
    let shell = &project["phase"][0]["shells"]["C"];
    assert_eq!(shell["thinning_ball"]["radius"].as_float(), Some(3.5));
    let parameters = &project["parameters"];
    assert!(parameters["Oxide/C/radius"].get("refine").is_some());
}

#[test]
fn coefficients_are_taken_relative_to_that_of_the_sphere() {
    let project = project(&CUBIC.cubic());
    assert_eq!(
        project["phase"][0]["shells"]["C"]["order"].as_integer(),
        Some(12)
    );
    near(value(&project, "Oxide/C/shell_4_0"), 0.05);
    near(value(&project, "Oxide/C/shell_12_0"), -0.1);
    near(value(&project, "Oxide/C/shell_12_4+"), 0.15);
    let parameters = &project["parameters"];
    assert!(parameters["Oxide/C/shell_4_0"].get("refine").is_some());
    assert!(parameters["Oxide/C/shell_12_0"].get("refine").is_none());
}

#[test]
fn real_harmonics_of_odd_m_change_their_sign() {
    let cell = "13.1 14.1 15.6";
    let project = project(&REAL.within("P m 1 1", cell).replace("3 1 1", "3 1 -1"));
    near(value(&project, "Oxide/C/shell_2_0"), 0.1);
    near(value(&project, "Oxide/C/shell_3_1-"), 0.2);
    near(value(&project, "Oxide/C/shell_4_2+"), 0.3);
}

#[test]
fn harmonics_with_axes_of_their_own_are_turned() {
    let of = |harmonics, group, cell| {
        let site = Site { harmonics, ..CUBIC };
        project(&site.within(group, cell))
    };
    // z along b, y against c: z² is −½ of z² and −√¾ of x² − y² there.
    let turned = "ylmp 2 1 0 0 0 0 1 0 -1 0\n 0 0 1  2 0 1\n";
    let turned = of(turned, "P m m m", "13.1 14.1 15.6");
    near(value(&turned, "Oxide/C/shell_2_0"), -0.025);
    near(
        value(&turned, "Oxide/C/shell_2_2+"),
        -0.05 * 0.75_f64.sqrt(),
    );
    // One number moves both.
    let entry = |name: &str| turned["parameters"][name].to_string();
    let [z, x] = ["Oxide/C/shell_2_0", "Oxide/C/shell_2_2+"].map(entry);
    assert!(z.contains("refine") != x.contains("refine"), "{z}\n{x}");
    assert!(z.contains("Oxide/") != x.contains("Oxide/"), "{z}\n{x}");

    // The cube on its edge: x⁴ + y⁴ + z⁴ has 7/12 and 5/12 of its square in m = 0 and 4.
    let edge = "klj 2 0.7071068 0.7071068 0 -0.7071068 0.7071068 0 0 0 1\n 0 1  4 1\n";
    let edge = of(edge, "P 4/m m m", "14.1 14.1 15.6");
    let near = |a: f64, b: f64| assert!((a - b).abs() < 1.0e-6, "{a} for {b}");
    near(
        value(&edge, "Oxide/C/shell_4_0"),
        0.05 * (7.0_f64 / 12.0).sqrt(),
    );
    near(
        value(&edge, "Oxide/C/shell_4_4+"),
        -0.05 * (5.0_f64 / 12.0).sqrt(),
    );
}

#[test]
fn coefficients_that_mix_are_refined_as_they_are_there() {
    let site = Site {
        values: ["3.5 60 1.0 0.1 0.2 0 0", "0 0 0 31 41 0 0", "0 0 0 0 0 0 0"],
        harmonics: "ylmp 3 1 0 0 0 0 1 0 -1 0\n 0 0 1  2 0 1  2 2 1\n",
        ..CUBIC
    };
    let mixed = project(&site.within("P m m m", "13.1 14.1 15.6"));
    let root = 0.75_f64.sqrt();
    let z = value(&mixed, "Oxide/C/shell_2_0");
    let x = value(&mixed, "Oxide/C/shell_2_2+");
    near(z * z + x * x, 0.05);
    near(-0.5 * z - root * x, 0.1);
    for name in ["Oxide/C/shell_2_0", "Oxide/C/shell_2_2+"] {
        let entry = &mixed["parameters"][name];
        assert_eq!(entry["refine"].as_bool(), Some(true), "{entry}");
    }
}

#[test]
fn what_is_not_the_same_shell_here_is_refused() {
    let named = |name| Site { name, ..PLAIN }.cubic();
    refused(&named("C1"), "symbol of its element");
    let kind = |kind| Site { kind, ..PLAIN }.cubic();
    refused(&kind("ELLI"), "scatters nothing in the program");
    refused(&kind("DISK"), "stops");
    refused(&kind("TORE"), "only spherical shells");
    refused(&kind("SPHE"), "f3 = 0");
    let harmonics = |harmonics| Site { harmonics, ..CUBIC }.cubic();
    refused(
        &harmonics("klj 0 1 0 0 0 1 0 0 0 1\n 0 1\n"),
        "1 to 12 coefficients",
    );
    refused(&harmonics("klj 1 1 1 0 0 1 0 0 0 1\n 0 1\n"), "no rotation");
    refused(&harmonics("klj 1 1 0 0 0 1 0 0 0 1\n 4 1\n"), "l = 0");
    refused(
        &harmonics("klj 3 1 0 0 0 1 0 0 0 1\n 0 1  6 1  4 1\n"),
        "in the order of l",
    );
    refused(
        &harmonics("klj 3 1 0 0 0 1 0 0 0 1\n 0 1  4 1  4 1\n"),
        "there twice",
    );
    refused(
        &harmonics("klj 2 1 0 0 0 1 0 0 0 1\n 0 1  6 2\n"),
        "no function 6 2",
    );
    refused(
        &harmonics("klj 2 0.6 0.8 0 -0.8 0.6 0 0 0 1\n 0 1  4 1\n"),
        "4 1 is not of the symmetry",
    );
    refused(
        &REAL.within("P m m m", "13.1 14.1 15.6"),
        "3 1 1 is not of the symmetry",
    );
}

#[test]
fn a_refined_number_of_atoms_is_the_occupancy() {
    let mut site = PLAIN;
    site.values[1] = "0 21 0 0 0 0 0";
    let project = project(&site.cubic());
    assert!(
        project["parameters"]["Oxide/C/occ"].get("refine").is_some(),
        "{}",
        project["parameters"]
    );

    site = CUBIC;
    site.values[1] = "0 0 21 0 0 0 0";
    refused(&site.cubic(), "coefficient of l = 0");
    assert!(convert(&site.cubic(), true).is_ok());
}
