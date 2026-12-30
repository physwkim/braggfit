//! Magnetic densities and flipping ratios.

use std::f64::consts::PI;

use braggfit::pcr::{Conversion, Input, Options, Pcr, convert_with};

const TABLE: &str = r#"{"Fe3+": {"j0": [0.4, 12.0, 0.6, 5.0, 0.0, 1.0, 0.0],
    "j2": [1.0, 15.0, 0.5, 6.0, 0.0, 1.0, 0.0], "j4": [0.2, 9.0, 0.1, 4.0, 0.0, 1.0, 0.0]}}"#;
const CELL: [f64; 3] = [5.0, 6.0, 7.5];
const BOHR: f64 = 0.529_177;

const MULTIPOLES: &str = "2.0 4.5 0 0 0 0 0\n 21.0 0 0 0 0 0 0\n 4.0 0 0 0.3 0 0 5.0\n \
                          0 0 0 31.0 0 0 0\n 0 0 0 0 0 0 0\n 0 0 0 0 0 0 0\n \
                          4 0 0 0 0 0 0\n 0 0 0 0 0 0 0\n 0 0 0 4\n 0 0 0 0\n \
                          4 4 4 4 4 4\n 0 0 0 1\n";

/// An atom of iron with a density beside one without a moment.
fn crystal(group: &str, kind: &str, density: &str) -> String {
    format!(
        "COMM Made up\n   1   0   1   0   0   0   0   0   0   0   0   0   0   0   1   0   0   0   0\n   \
         0   0   1   0   1   0   4   0   0   0   0   0   0   0   0   0   0\n \
         10  0.10  1.00  1.00  1.00  1.00      5.0000   0.050000   120.0000   0.000   0.000\n       \
         4\nOxide\n   2   0   0 0.0 0.0 1.0  10   4   0   0   0        0.000   0   0   0\n\
         {group}                <--Space group symbol\n\
         Fe3 {kind} 0 0 0.0 0.0 0.0 0.3 1.0 4 0\n 0 0 0 0 0\n {density}\
         O1 O 0 0 0.5 0.1 0.2 0.5 1.0 0 0\n 0 0 0 0 0\n   \
         1.500 0 0 0 0 0\n 0 0 0 0 0 0\n 0.5 0 0 0 0 0 0 1\n 0 0 0 0 0 0 0\n   \
         {} {} {} 90 90 90\n 0 0 0 0 0 0\n 0 0 0 0 0\n 0 0 0 0 0\n 5.0 120.0 1\n",
        CELL[0], CELL[1], CELL[2]
    )
}

const INDICES: [[i32; 3]; 6] = [
    [1, 0, 0],
    [0, 2, 0],
    [1, 1, 1],
    [2, 0, 1],
    [0, 1, 3],
    [1, 2, 2],
];

fn across_c(hkl: [i32; 3]) -> f64 {
    let q: [f64; 3] = std::array::from_fn(|i| f64::from(hkl[i]) / CELL[i]);
    1.0 - q[2] * q[2] / q.iter().map(|v| v * v).sum::<f64>()
}

/// A list measured with the field along c.
fn ratios(across: impl Fn([i32; 3]) -> f64) -> String {
    let mut text =
        String::from("Made up\n(3i4,2f10.6,i5,f8.5)\n! a remark\n 0.9 2 0 0.95 0.931 0 0 0\n");
    for [h, k, l] in INDICES {
        let q2 = across([h, k, l]);
        text += &format!("{h:4}{k:4}{l:4}  1.200000  0.010000    1 {q2:.5}\n");
    }
    text
}

fn convert(text: &str, list: &str) -> Result<Conversion, String> {
    convert_from(text, Some(list))
}

fn convert_from(text: &str, list: Option<&str>) -> Result<Conversion, String> {
    let input = Input {
        list: list.map(str::to_owned),
        magnetic_form_factors: Some(TABLE.to_owned()),
        ..Input::default()
    };
    convert_with(
        &Pcr::parse(text).unwrap().pcr,
        &[input],
        &Options::default(),
    )
    .map_err(|issues| issues.iter().map(|issue| format!("{issue}\n")).collect())
}

fn converted(text: &str, list: &str) -> (toml::Table, String) {
    let done = convert(text, list).unwrap_or_else(|reasons| panic!("{reasons}"));
    let notes = done.notes.iter().map(|note| format!("{note}\n")).collect();
    (done.files[0].1.parse().unwrap(), notes)
}

fn refusal(text: &str, list: &str) -> String {
    convert(text, list).map(|_| ()).unwrap_err()
}

fn value(project: &toml::Table, name: &str) -> f64 {
    let entry = project["parameters"].get(name);
    let entry = entry.unwrap_or_else(|| panic!("no {name}"));
    entry["value"].as_float().unwrap()
}

fn is_free(project: &toml::Table, name: &str) -> bool {
    project["parameters"][name].get("refine").is_some()
}

#[track_caller]
fn near(a: f64, b: f64) {
    assert!((a - b).abs() <= 2.0e-6 * b.abs(), "{a} for {b}");
}

#[test]
fn every_density_is_written_as_it_was_read() {
    let zeros = |n: usize| {
        let line = |n| format!("{}\n", " 0".repeat(n));
        format!("{0}{0}", line(7)).repeat(n)
    };
    let orbitals = |first: &str, rest: usize, end: &str| {
        format!("{first}\n{}\n{}{end}", " 0".repeat(7), zeros(rest))
    };
    for (kind, density) in [
        ("MULT", MULTIPOLES.to_owned()),
        ("MPOL", orbitals("2.0 0.3 0.1 0 0 0 0", 1, "")),
        (
            "DIPO",
            orbitals("2.0 0.5 0.4 30 0.6 0 4.0", 1, "4 -2\n 30 1 0 0\n"),
        ),
        (
            "QUAD",
            orbitals("2.0 0.5 0.4 30 0.6 0 0.1", 1, "4 3\n 1 2 Fe3 O1 O1 Fe3\n"),
        ),
        (
            "HXAP",
            orbitals("2.0 0.5 0.4 30 0.6 0 0.1", 2, "4 4\n 0 0 0 1\n"),
        ),
        (
            "DISP",
            orbitals("2.0 0.5 0.4 30 0.6 0 0.1", 1, "2 2 -1\n 0 0 0 1\n"),
        ),
    ] {
        let pcr = Pcr::parse(&crystal("P 1", kind, &density)).unwrap().pcr;
        let own = pcr.phases[0].atoms[0].density.as_ref().unwrap();
        let again = Pcr::parse(&pcr.to_string()).unwrap().pcr;
        let other = again.phases[0].atoms[0].density.as_ref().unwrap();
        assert_eq!(again.to_string(), pcr.to_string(), "{kind}");
        assert_eq!(own.values.len(), other.values.len(), "{kind}");
        assert_eq!(again.phases[0].atoms.len(), 2, "{kind}");
    }
}

#[test]
fn the_line_of_the_element_gives_the_length_of_the_nucleus() {
    let plain = crystal(
        "P m m m",
        "MPOL",
        "2.0 0 0 0 0 0 0\n 0 0 0 0 0 0 0\n 0 0 0 0 0 0 0\n 0 0 0 0 0 0 0\n",
    );
    let with = |name: &str| {
        let counted = plain.replacen("   1   0   1   0   0   0 ", "   1   0   1   0   0   1 ", 1);
        let line = format!("120.0000   0.000   0.000\n {name} 0.5 0 0\n");
        counted.replacen("120.0000   0.000   0.000\n", &line, 1)
    };
    let (project, _) = converted(&with("FE"), &ratios(across_c));
    let lengths = &project["phase"][0]["lengths"];
    assert_eq!(lengths["Fe3"].as_float(), Some(5.0));
    let refused = refusal(&with("MPOL"), &ratios(across_c));
    assert!(refused.contains("leaves its moment out"), "{refused}");
}

#[test]
fn a_density_of_multipoles_has_the_program_s_units() {
    let (p, _) = converted(&crystal("P 1", "MULT", MULTIPOLES), &ratios(across_c));
    near(value(&p, "Oxide/Fe3/c1"), 2.0 * 1.5);
    assert!(is_free(&p, "Oxide/Fe3/c1"));
    near(value(&p, "Oxide/Fe3/multipole_zeta_2"), 5.0 / BOHR);

    // The mean size of 3cos² − 1 over the sphere is 4/(3√3), the root of its mean square 2/√5.
    let mean = 4.0 / (3.0 * 3.0_f64.sqrt()) / (2.0 / 5.0_f64.sqrt());
    near(
        value(&p, "Oxide/Fe3/multipole_2_0").abs(),
        0.3 * 2.0 / mean / 2.0,
    );
    assert!(is_free(&p, "Oxide/Fe3/multipole_2_0"));
}

#[test]
fn a_list_of_ratios_gives_the_field_and_the_beam() {
    let (p, notes) = converted(&crystal("P 1", "MULT", MULTIPOLES), &ratios(across_c));
    let list = &p["data"]["intensities"];
    let field: Vec<f64> = (list["flipping"]["field"].as_array().unwrap().iter())
        .map(|v| v.as_float().unwrap().abs())
        .collect();
    assert!(field[0] < 1.0e-3 * field[2] && field[1] < 1.0e-3 * field[2]);
    near(list["flipping"]["polarization"].as_float().unwrap(), 0.95);
    near(list["flipping"]["flipper"].as_float().unwrap(), 0.98);
    assert!(!notes.contains("another angle"), "{notes}");

    let text = crystal("P 1", "MULT", MULTIPOLES);
    let partial = text.replace("0.0 1.0  10   4 ", "0.0 1.0  10  -4 ");
    assert_ne!(partial, text);
    let (other, notes) = converted(&partial, &ratios(across_c));
    assert_eq!(other, p);
    assert!(notes.contains("no partial structure factors"), "{notes}");

    // FullProf's own example has the beam better polarized with the flipper on.
    let stronger = ratios(across_c).replace("0.95 0.931", "0.90 0.945");
    let (p, _) = converted(&text, &stronger);
    near(
        p["data"]["intensities"]["flipping"]["flipper"]
            .as_float()
            .unwrap(),
        1.05,
    );
}

#[test]
fn structure_factors_of_a_list_take_the_place_of_the_atoms() {
    let mut list = String::from("Made up\n(3i4,2f10.6,i5,f8.5,2f9.4)\n 0.9 2 0 0.95 0.931 0 0 1\n");
    for [h, k, l] in INDICES {
        let q2 = across_c([h, k, l]);
        list += &format!("{h:4}{k:4}{l:4}  1.200000  0.010000    1 {q2:.5}   0.7500  -0.2500\n");
    }
    for (group, repeats) in [("P 1", 1.0), ("P -1", 2.0), ("C 1", 2.0), ("C -1", 4.0)] {
        let text = crystal(group, "MULT", MULTIPOLES);
        let done = convert(&text, &list).unwrap_or_else(|reasons| panic!("{reasons}"));
        let project: toml::Table = done.files[0].1.parse().unwrap();
        let own = &project["data"]["intensities"];
        assert_eq!(own["format"].as_str(), Some("fullprof"));
        assert_eq!(own["partial"].as_float(), Some(10.0 * repeats), "{group}");
        near(own["flipping"]["polarization"].as_float().unwrap(), 0.95);
        assert!(done.files.contains(&("list.int".into(), list.clone())));
    }
    let short = list.replace(",2f9.4", "");
    let reason = refusal(&crystal("P 1", "MULT", MULTIPOLES), &short);
    assert!(reason.contains("fewer numbers"), "{reason}");
}

#[test]
fn a_cell_without_a_volume_has_no_field() {
    let text = crystal("P 1", "MULT", MULTIPOLES);
    let flat = text.replace(" 90 90 90\n", " 20 90 150\n");
    assert_ne!(flat, text);
    let refused = refusal(&flat, &ratios(across_c));
    assert!(refused.contains("a cell without a volume"), "{refused}");
}

#[test]
fn half_the_wavelength_is_not_taken_over_to_ratios() {
    let text = crystal("P 1", "MULT", MULTIPOLES);
    let shared = text.replace(
        "90 90 90\n 0 0 0 0 0 0\n 0 0",
        "90 90 90\n 0 0 0 0 0 0\n 0.05 0",
    );
    assert_ne!(shared, text);
    let (p, notes) = converted(&shared, &ratios(across_c));
    assert_eq!(p, converted(&text, &ratios(across_c)).0);
    assert!(notes.contains("half_wavelength"), "{notes}");
}

#[test]
fn shares_of_domains_are_left_out_of_ratios() {
    let text = crystal("P 1", "MULT", MULTIPOLES);
    let shared = text.replace(
        "\nOxide\n",
        "\nOxide\nCOMMANDS\nmagdom u,v,w, 0.0 : 0.7 0.0\nmagdom -u,-v,-w, 0.0 : 0.3 0.0\n\
         END COMMANDS\n",
    );
    assert_ne!(shared, text);
    let (p, notes) = converted(&shared, &ratios(across_c));
    assert_eq!(p, converted(&text, &ratios(across_c)).0);
    assert!(notes.contains("magnetic_domains"), "{notes}");
}

#[test]
fn scales_of_domains_beside_ratios_are_told() {
    let text = crystal("P 1", "MULT", MULTIPOLES);
    let second = text.replace("   1.500 0 0 0 0 0\n", "   1.500 0.5 0 0 0 0\n");
    assert_ne!(text, second);
    let (p, notes) = converted(&second, &ratios(across_c));
    let (alone, without) = converted(&text, &ratios(across_c));
    assert_eq!(p, alone);
    assert!(notes.contains("share of the domain"), "{notes}");
    assert!(!without.contains("share of the domain"), "{without}");
}

#[test]
fn one_angle_that_contradicts_the_others_is_told() {
    let text = crystal("P 1", "MULT", MULTIPOLES);
    let odd = |hkl| {
        if hkl == [1, 1, 1] { 0.1 } else { across_c(hkl) }
    };
    let (_, notes) = converted(&text, &ratios(odd));
    assert!(notes.contains("1 of 6 reflections"), "{notes}");
    let none = |[h, k, l]: [i32; 3]| f64::from(h * 7 + k * 3 + l * 5) * 0.37 % 1.0;
    assert!(!refusal(&text, &ratios(none)).is_empty());
}

#[test]
fn an_orientation_matrix_gives_the_field() {
    let text = crystal("P 1", "MULT", MULTIPOLES);
    let matrix = format!(
        " 0.9 2 0 0.95 0.931 1 0 0\n {} 0 0\n 0 {} 0\n 0 0 {}\n",
        1.0 / CELL[0],
        1.0 / CELL[1],
        1.0 / CELL[2]
    );
    let list = ratios(across_c).replace(" 0.9 2 0 0.95 0.931 0 0 0\n", &matrix);
    let (p, _) = converted(&text, &list);
    let field = &p["data"]["intensities"]["flipping"]["field"];
    assert_eq!(field[0].as_float(), Some(0.0));
    assert!(field[2].as_float().unwrap() > 0.0);
}

#[test]
fn extinction_counts_one_of_the_repeated_structure_factors() {
    let list = ratios(across_c);
    let size = |group: &str| {
        let text = crystal(group, "MULT", MULTIPOLES);
        let apart = text.replace(" 0 0 0.0 0.0 0.0 0.3", " 0 0 0.1 0.2 0.3 0.3");
        value(&converted(&apart, &list).0, "Oxide/scale")
    };
    near(size("P -1"), size("P 1") / 4.0);
}

#[test]
fn a_refined_scale_of_ratios_is_the_moment() {
    let fixed = MULTIPOLES.replace("21.0", "0");
    let text =
        crystal("P 1", "MULT", &fixed).replace("1.500 0 0 0 0 0\n 0 0", "1.500 0 0 0 0 0\n 41.0 0");
    let (p, _) = converted(&text, &ratios(across_c));
    near(value(&p, "Oxide/Fe3/c1"), 3.0);
    assert!(is_free(&p, "Oxide/Fe3/c1"));
}

#[test]
fn functions_that_change_sign_at_a_centre_are_told() {
    let odd = MULTIPOLES.replacen("2.0 4.5 0 0 0 0 0", "2.0 4.5 0 0 0 0.2 0", 1);
    let text = crystal("P -1", "MULT", &odd)
        .replace(" 0 0 0.0 0.0 0.0 0.3 1.0 4", " 0 0 0.1 0.2 0.3 0.3 1.0 4");
    let (_, notes) = converted(&text, &ratios(across_c));
    assert!(notes.contains("l = 1"), "{notes}");
    let alone = text.replace("P -1", "P 1 ");
    let (_, notes) = converted(&alone, &ratios(across_c));
    assert!(!notes.contains("l = 1"), "{notes}");
}

#[test]
fn orbitals_have_their_shares_and_exponent() {
    let density = "2.0 0.5 0.4 30 0.6 0 4.0\n 0 0 0 0 0 0 0\n 0 0 0 0 0 0 0\n 0 0 0 0 0 0 0\n \
                   4 -2\n 0 0 0 1\n";
    let (p, _) = converted(&crystal("P 1", "DIPO", density), &ratios(across_c));
    near(value(&p, "Oxide/Fe3/c1"), 3.0);
    near(value(&p, "Oxide/Fe3/zeta"), 4.0);
    let (re, im) = (
        value(&p, "Oxide/Fe3/orbital_1-"),
        value(&p, "Oxide/Fe3/orbital_i_1-"),
    );
    near(re.hypot(im), 0.4);
    near((im / re).atan().abs(), PI / 6.0);
    near(value(&p, "Oxide/Fe3/orbital_0").abs(), 0.6);
}

#[test]
fn ratios_of_x_rays_and_impossible_beams_are_refused() {
    let text = crystal("P 1", "MULT", MULTIPOLES);
    let list = ratios(across_c);
    let rays = text.replacen("   1   0   1   0", "   0   0   1   0", 1);
    assert!(refusal(&rays, &list).contains("X-rays"));
    assert!(refusal(&text, &list.replace("0.95 0.931", "1.95 0.931")).contains("polarizations"));
}

#[test]
fn ratios_to_calculate_need_the_matrix_and_a_density() {
    let simulated = |tail: &str| {
        crystal("P 1", "MULT", MULTIPOLES)
            .replace(
                "   0   0   0   0   1   0   0   0   0\n",
                "   0   0   0   0   4   0   0   0   0\n",
            )
            .replace(" 5.0 120.0 1\n", &format!("{tail} 5.0 120.0 1\n"))
    };
    let matrix = " 0.2 0.0 0.0\n 0.0 0.0 -0.133333\n 0.0 0.166667 0.0\n";
    let done = convert_from(&simulated(&format!(" 0.9 2 0 0.95 0.76 1\n{matrix}")), None);
    let done = done.unwrap_or_else(|reasons| panic!("{reasons}"));
    let notes: String = done.notes.iter().map(|note| format!("{note}\n")).collect();
    let told = "--from 5.0 --to 120.0 --orientation=0.2,0.0,0.0,0.0,0.0,-0.133333,0.0,0.166667,0.0 \
                --polarization 0.95 --flipper 0.8";
    assert!(notes.contains(told), "{notes}");
    let p: toml::Table = done.files[0].1.parse().unwrap();
    assert!(p.get("data").is_none());
    let mode = &p["phase"][0]["magnetic"]["moments"]["modes"][0]["modes"][0];
    let along = &mode["amplitudes"][0];
    let along: Vec<f64> = (0..3).map(|i| along[i][0].as_float().unwrap()).collect();
    assert!(along[0].abs() < 1.0e-5 && along[2].abs() < 1.0e-5);
    near(along[1], 1.0);

    let refusal = |tail: &str| {
        convert_from(&simulated(tail), None)
            .map(|_| ())
            .unwrap_err()
    };
    assert!(refusal(" 0.9 2 0 0.95 0.76 0\n").contains("without UB"));
    let wrong = refusal(&format!(" 0.9 2 0 0.7 1.8 1\n{matrix}"));
    assert!(wrong.contains("above 0 and up to 1"), "{wrong}");
}

#[test]
fn operations_that_turn_the_axes_of_a_density_are_told() {
    let told = |group: &str, frame: &str| {
        let own = MULTIPOLES.replace(" 0 0 0 1\n", &format!(" {frame}\n"));
        let (_, notes) = converted(&crystal(group, "MULT", &own), &ratios(across_c));
        notes.contains("in the axes of the density")
    };
    assert!(told("P 1 2/m 1", "30 1 0 0"));
    assert!(!told("P 1 2/m 1", "30 0 1 0"));
    assert!(!told("P 1 2/m 1", "0 0 0 1"));
    assert!(!told("P -1", "30 1 0 0"));
}

#[test]
fn ratios_that_the_program_makes_zero_are_told() {
    let text = crystal("P 1", "MULT", MULTIPOLES);
    let without = text.replace(" 0.5 0 0 0 0 0 0 1\n", " 0 0 0 0 0 0 0 0\n");
    assert_ne!(text, without);
    let told = |text: &str| converted(text, &ratios(across_c)).1.contains("Ext-Model");
    assert!(told(&without) && !told(&text));
}
