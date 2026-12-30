//! Sizes, strains and shifts by direction, in a hexagonal phase (Laue class 6/mmm).

use braggfit::pcr::{Conversion, Options, Pcr, convert};

const TEXT: &str = include_str!("data/two-phases.pcr");
const LAST: &str = "   161.00     0.00     0.00     0.00     0.00     0.00     0.00     0.00\n";

fn with(text: &str, old: &str, new: &str) -> String {
    assert_eq!(text.matches(old).count(), 1, "{old}");
    text.replace(old, new)
}

struct Terms {
    str: i32,
    strain: (&'static str, i32),
    size: (&'static str, i32),
    lines: &'static str,
}

const NONE: Terms = Terms {
    str: 0,
    strain: ("0 0 0", 0),
    size: ("0", 0),
    lines: "",
};

/// The phase in the project, the parameters and what was left out.
fn converted(terms: &Terms) -> (toml::Table, toml::Table, String) {
    converted_with(terms, str::to_owned)
}

/// The same with the lines of the phase changed at the end.
fn converted_with(
    terms: &Terms,
    change: impl Fn(&str) -> String,
) -> (toml::Table, toml::Table, String) {
    let (strain, size) = (terms.strain, terms.size);
    let line = "0.0 0.0 1.0   0   0   0   0   0        0.000   0   7   0\nP 63";
    let kind = format!("0.0 0.0 1.0 0 0 0 {} 0 0.000 0 7 0\nP 63", terms.str);
    let text = with(TEXT, line, &kind);
    let at = text.find("P 63 m c").unwrap();
    let (cubic, own) = text.split_at(at);
    let own = with(
        own,
        "0.00000   0.00000   0.00000   0.00000   0.00000       0\n",
        &format!("0 0 {} {}\n", strain.0, strain.1),
    );
    let own = with(
        &own,
        "0.000000     0.000000       0\n",
        &format!("0 {} {}\n", size.0, size.1),
    );
    let own = with(&own, LAST, &format!("{LAST}{}", terms.lines));
    let pcr = Pcr::parse(&format!("{cubic}{}", change(&own))).unwrap();
    let options = Options {
        drop_unsupported: true,
        ..Options::default()
    };
    let result = convert(&pcr.pcr, None, &options).unwrap();
    let project = &result
        .files
        .iter()
        .find(|f| f.0 == "project.toml")
        .unwrap()
        .1;
    let toml: toml::Table = toml::from_str(project).unwrap();
    let phase = toml["phase"][1].as_table().unwrap().clone();
    let dropped: Vec<String> = left_out(&result);
    let parameters = toml["parameters"].as_table().unwrap().clone();
    (phase, parameters, dropped.join("\n"))
}

fn left_out(result: &Conversion) -> Vec<String> {
    let all = result.notes.iter().map(ToString::to_string);
    all.filter(|note| note.contains("left out")).collect()
}

#[track_caller]
fn check(parameters: &toml::Table, name: &str, expected: f64) {
    let entry = &parameters[&format!("Hexagonal/{name}")];
    let value = entry.get("value").unwrap_or(entry);
    let value = value.as_float().or(value.as_integer().map(|v| v as f64));
    let value = value.unwrap();
    assert!((value - expected).abs() < 1.0e-6, "{name}: {value}");
}

#[test]
fn quartic_strain() {
    let (phase, p, dropped) = converted(&Terms {
        str: 1,
        strain: ("0 0 0", 9),
        lines: "60 70 80\n271 0 0\n0.3 0\n",
        ..NONE
    });
    assert_eq!(dropped, "");
    assert!(phase.contains_key("strain"));
    check(&p, "s400", 60.0);
    check(&p, "s004", 70.0);
    check(&p, "s202", 80.0);
    check(&p, "strain_mixing", 0.3);
    let free = |name: &str| p[name].get("refine").and_then(toml::Value::as_bool);
    assert_eq!(free("Hexagonal/s400"), Some(true));
    assert_ne!(free("Hexagonal/s004"), Some(true));
}

#[test]
fn forms_of_another_symmetry_are_left_out() {
    let (phase, _, dropped) = converted(&Terms {
        str: 1,
        strain: ("0 0 0", 3),
        lines: "60 70 80 0 0 0\n0 0 0 0 0 0\n0 0\n",
        ..NONE
    });
    assert!(!phase.contains_key("strain"));
    assert!(dropped.contains("without the symmetry"), "{dropped}");
}

#[test]
fn strain_of_two_axes() {
    let (phase, p, _) = converted(&Terms {
        strain: ("8 7 0.25", 8),
        lines: "0 0\n",
        ..NONE
    });
    assert_eq!(
        forms(&phase),
        [
            [1.0, 1.0, 0.0, 0.0, 0.0, 1.0],
            [0.0, 0.0, 1.0, 0.0, 0.0, 0.0]
        ]
    );
    check(&p, "strain1", 8.0);
    check(&p, "strain2", 7.0);
    check(&p, "strain1_2", 0.25);
    check(&p, "strain_mixing", 0.0);
}

#[test]
fn products_of_a_general_size_count_twice() {
    let (phase, p, _) = converted(&Terms {
        str: 2,
        lines: "50 50 70 0 0 25\n271 271 0 0 0 270.5\n",
        ..NONE
    });
    assert_eq!(phase["size"]["shape"].as_str(), Some("quadratic"));
    check(&p, "size_200", 50.0);
    check(&p, "size_002", 70.0);
    check(&p, "size_mixing", 1.0);
    assert!(p["Hexagonal/size_200"].get("refine").is_some());
}

#[test]
fn a_plane_becomes_the_lattice_vector_across_it() {
    let (phase, p, _) = converted(&Terms {
        size: ("40", 1),
        lines: "0 0 2\n",
        ..NONE
    });
    let normal: Vec<i64> = phase["size"]["extra"][0]["platelet"]
        .as_array()
        .unwrap()
        .iter()
        .map(|v| v.as_integer().unwrap())
        .collect();
    assert_eq!(normal, [0, 0, 1]);
    check(&p, "size_0_0", 0.0);
    check(&p, "size_plate", 40.0);

    let (_, _, dropped) = converted(&Terms {
        size: ("40", 1),
        lines: "1 0 0\n",
        ..NONE
    });
    assert!(dropped.contains("equivalent reflections"), "{dropped}");
}

#[test]
fn rules_that_overlap_or_split_equivalent_reflections_are_asked_in_order() {
    let rules = |lines: &'static str| {
        converted(&Terms {
            size: ("0", -2),
            lines,
            ..NONE
        })
    };
    let (phase, p, _) = rules("0 0 0 0 0 1 2 1 40 0\n0 0 0 0 0 1 4 2 60 0\n");
    assert_eq!(phase["size"]["extra"].as_array().unwrap().len(), 2);
    check(&p, "size_rule1", 40.0);
    check(&p, "size_rule2", 60.0);
    assert!(phase["size"]["extra"][0].get("rule").is_some());
    // The first keeps its reflections from the second though it widens none.
    let (phase, p, dropped) = rules("0 0 0 0 0 1 2 0 0 0\n0 0 0 0 0 1 4 2 60 0\n");
    assert_eq!(dropped, "");
    let extra = phase["size"]["extra"].as_array().unwrap();
    assert!(extra.len() == 2 && extra.iter().all(|rule| rule.get("listed").is_some()));
    check(&p, "size_rule1", 0.0);
    check(&p, "size_rule2", 60.0);
    let (phase, p, dropped) = rules("0 0 0 0 0 1 3 1 40 0\n0 0 0 0 0 0 0 0 0 0\n");
    assert_eq!(dropped, "");
    let extra = phase["size"]["extra"].as_array().unwrap();
    assert!(extra.len() == 1 && extra[0]["listed"]["remainder"].as_integer() == Some(1));
    check(&p, "size_rule1", 40.0);
    // Signs that no reflection has, then those of the reflections 0 0 l.
    let (phase, p, dropped) = rules("1 1 0 0 0 1 2 1 40 0\n0 0 0 0 0 1 4 2 60 0\n");
    assert_eq!(dropped, "");
    assert_eq!(phase["size"]["extra"].as_array().unwrap().len(), 1);
    check(&p, "size_rule1", 60.0);
    let (phase, p, dropped) = rules("0 0 3 0 0 1 2 1 40 0\n0 0 0 0 0 1 4 2 60 0\n");
    assert_eq!(dropped, "");
    let extra = phase["size"]["extra"].as_array().unwrap();
    let signs = |i: usize| Some(extra[i]["listed"].get("signs")?.to_string());
    assert_eq!(signs(0).as_deref(), Some("[0, 0, 1]"));
    assert_eq!(signs(1), None);
    check(&p, "size_rule1", 40.0);
    check(&p, "size_rule2", 60.0);
}

#[test]
fn harmonics_are_one_at_their_highest() {
    let harmonics = |model, lines| {
        converted(&Terms {
            size: ("0", model),
            lines,
            ..NONE
        })
    };
    let (_, p, _) = harmonics(19, "60 10 0 0 10 0\n0 0 0 0 0 0\n");
    check(&p, "size_0_0", 60.0);
    // P₂ has the mean square 1/5.
    check(&p, "size_2_0", 10.0 / 5.0_f64.sqrt());
    // (1 − z²)³ cos 6φ has the mean square 1024/6006.
    check(&p, "size_6_6+", 10.0 * (1024.0_f64 / 6006.0).sqrt());
    let (phase, _, dropped) = harmonics(18, "60 10 0 0 0 0\n0 0 0 0 0 0\n");
    assert!(!phase.contains_key("size"));
    assert!(dropped.contains("another Laue class"), "{dropped}");
}

#[test]
fn harmonics_of_a_triclinic_crystal_turn_from_its_a_and_reciprocal_c_to_its_c() {
    let triclinic = |lines| {
        let terms = Terms {
            size: ("0", 22),
            lines,
            ..NONE
        };
        converted_with(&terms, |own| {
            let own = with(own, "P 63 m c", "P -1");
            let cell = "3.250000   3.250000   5.207000  90.000000  90.000000 120.000000";
            let own = with(&own, cell, "3.25 3.5 5.2 90 105 90");
            let codes = "141.00000  141.00000  151.00000    0.00000    0.00000  141.00000";
            with(&own, codes, "0 0 0 0 0 0")
        })
    };
    let (sin, cos) = 15.0_f64.to_radians().sin_cos();
    let (five, fifteen) = (5.0_f64.sqrt(), 15.0_f64.sqrt());
    let (phase, p, dropped) = triclinic("60 10 0 0 0 0\n0 251 0 0 0 0\n");
    assert_eq!(dropped, "");
    assert_eq!(phase["size"]["shape"]["harmonics"].as_integer(), Some(2));
    // (3 (z cos δ + x sin δ)² − 1) / 2, δ from c* to c.
    check(&p, "size_0_0", 60.0);
    check(&p, "size_2_0", 10.0 * (1.5 * cos * cos - 0.5) / five);
    check(&p, "size_2_1+", 10.0 * 3.0 * sin * cos / fifteen);
    check(&p, "size_2_1-", 0.0);
    check(&p, "size_2_2+", 10.0 * 1.5 * sin * sin / fifteen);
    check(&p, "size_2_2-", 0.0);
    let tied = |name: &str| p[&format!("Hexagonal/{name}")].get("tie").is_some();
    assert!(!tied("size_2_0") && tied("size_2_1+") && tied("size_2_2+"));

    let (_, p, dropped) = triclinic("60 1 2 3 4 5\n0 251 261 271 281 291\n");
    assert_eq!(dropped, "");
    for name in ["2_0", "2_1+", "2_1-", "2_2+", "2_2-"] {
        let state = &p[&format!("Hexagonal/size_{name}")];
        assert_eq!(state["refine"].as_bool(), Some(true), "{name}");
    }
    let hexagonal = Terms {
        size: ("0", 22),
        lines: "60 0 0 0 1 0\n0 0 0 0 0 0\n",
        ..NONE
    };
    assert!(converted(&hexagonal).2.contains("another Laue class"));
}

#[test]
fn shifts() {
    let sol = |lines: &str| {
        let line = "0.0 0.0 1.0   0   0   0   0   0        0.000   0   7   0\nP 63";
        let more = "0.0 0.0 1.0 0 0 0 0 0 0.000 0 7 1\n0 0 0 1 0 0 1 0 0 0 0 0 0 0\nP 63";
        let text = with(TEXT, line, more);
        let at = text.find("P 63 m c").unwrap();
        let (cubic, own) = text.split_at(at);
        let own = with(own, LAST, &format!("{LAST}{lines}"));
        let pcr = Pcr::parse(&format!("{cubic}{own}")).unwrap();
        let options = Options {
            drop_unsupported: true,
            ..Options::default()
        };
        let result = convert(&pcr.pcr, None, &options).unwrap();
        let toml: toml::Table = toml::from_str(&result.files[0].1).unwrap();
        let dropped: Vec<String> = left_out(&result);
        (toml, dropped.join("\n"))
    };
    let (toml, dropped) = sol("0.1 0 0 1\n0 0 0\n0 0 1\n");
    assert_eq!(dropped, "");
    assert_eq!(
        toml["phase"][1]["shifts"][0]["cosine"][2].as_integer(),
        Some(1)
    );
    check(toml["parameters"].as_table().unwrap(), "shift_cos", 0.1);
    let (toml, _) = sol("0 0 0 108\n0 0 0\n0.1 0.2\n0 0\n0.01 0.02 0.03\n0 0 0\n");
    let p = toml["parameters"].as_table().unwrap();
    check(p, "shift_200", 0.1);
    check(p, "shift_202", 0.03);
    let (toml, dropped) = sol("0 0 0 -2\n0 0 0\n0 0 1 2 1 0.3 0\n0 0 1 4 2 0.2 0\n");
    assert_eq!(dropped, "");
    let p = toml["parameters"].as_table().unwrap();
    check(p, "shift_rule1", 0.3);
    check(p, "shift_rule2", 0.2);
    // Of ten numbers the first seven are read.
    let ten = "0 0 0 -2\n0 0 0\n0 0 1 2 1 0.3 0 9 9 9\n0 0 1 4 2 0.2 0 9 9 9\n";
    let (toml, dropped) = sol(ten);
    assert_eq!(dropped, "");
    let p = toml["parameters"].as_table().unwrap();
    check(p, "shift_rule1", 0.3);
    check(p, "shift_rule2", 0.2);
    // Reflections with l = 0 belong to the rule but stay where they are.
    let (toml, dropped) = sol("0 0 0 -2\n0 0 0\n0 0 1 2 0 0.3 161\n0 0 1 2 1 0 0\n");
    assert_eq!(dropped, "");
    let rules = toml["phase"][1]["shifts"].as_array().unwrap();
    assert_eq!(rules.len(), 2);
    assert_eq!(rules[1]["rule"]["modulus"].as_integer(), Some(0));
    let p = toml["parameters"].as_table().unwrap();
    check(p, "shift_rule1", 0.3);
    check(p, "shift_rule2", -0.3);
    assert!(p["Hexagonal/shift_rule2"].get("tie").is_some());
    // Several are asked in their order.
    let (toml, dropped) = sol("0 0 0 -2\n0 0 0\n0 0 1 2 1 0.3 0\n0 0 1 6 3 0.2 0\n");
    assert_eq!(dropped, "");
    let rules = toml["phase"][1]["shifts"].as_array().unwrap();
    assert!(rules.len() == 2 && rules.iter().all(|rule| rule.get("listed").is_some()));
    let p = toml["parameters"].as_table().unwrap();
    check(p, "shift_rule1", 0.3);
    check(p, "shift_rule2", 0.2);
}

#[test]
fn a_lorentzian_share_below_zero_is_held_at_zero() {
    let (_, p, dropped) = converted(&Terms {
        str: 1,
        strain: ("0 0 0", 9),
        lines: "60 70 80\n0 0 0\n-0.002 271\n",
        ..NONE
    });
    assert!(dropped.contains("Lorentzian strain"), "{dropped}");
    check(&p, "strain_mixing", 0.0);
    assert!(p["Hexagonal/strain_mixing"].get("refine").is_none());
}

/// A file whose second phase has special reflections and profile function `npr`.
fn with_special(npr: i32, special: &[&str]) -> Conversion {
    let count = special.len();
    let more = format!("0 0 0 0 0 0 1.0 0 0 0 0 {count} 0 0\n");
    let text = with(
        TEXT,
        "0.000   0   7   0\nP 63",
        &format!("0.000 0 {npr} 1\n{more}P 63"),
    );
    let text = with(&text, LAST, &format!("{LAST}{}\n", special.join("\n")));
    let pcr = Pcr::parse(&text).unwrap().pcr;
    assert_eq!(
        Pcr::parse(&pcr.to_string()).unwrap().pcr.to_string(),
        pcr.to_string()
    );
    let options = Options {
        drop_unsupported: true,
        ..Options::default()
    };
    convert(&pcr, None, &options).unwrap()
}

fn single(npr: i32, special: &[&str]) -> (toml::Table, toml::Table, String) {
    let result = with_special(npr, special);
    let project = result.files.iter().find(|f| f.0 == "project.toml");
    let toml: toml::Table = toml::from_str(&project.unwrap().1).unwrap();
    (
        toml["phase"][1].as_table().unwrap().clone(),
        toml["parameters"].as_table().unwrap().clone(),
        left_out(&result).join("\n"),
    )
}

#[test]
fn widths_and_shifts_of_single_reflections() {
    let (phase, p, dropped) = single(
        7,
        &[
            "1 0 1 0 0.02 271 0.03 0 0 0 0 0 0 0",
            // Without the time of flight terms.
            "1 1 0 0 0 0 0 0 -0.05 281",
            "2 0 1 0 0 0 0 0 0 0 0 0 0 0",
            "1 0 2 0 -0.02 0 -0.03 0 0 0 0 0 0 0",
        ],
    );
    assert_eq!(dropped, "");
    assert_eq!(
        phase["single"].to_string(),
        "[[1, 0, 1], [1, 1, 0], [1, 0, 2]]"
    );
    check(&p, "variance_1_0_1", 0.02 / (8.0 * 2f64.ln()));
    check(&p, "lorentzian_1_0_1", 0.03);
    check(&p, "shift_1_1_0", -0.05);
    check(&p, "variance_1_0_2", -0.02 / (8.0 * 2f64.ln()));
    check(&p, "lorentzian_1_0_2", -0.03);
    let free = |name: &str| p[name].get("refine").and_then(toml::Value::as_bool);
    assert_eq!(free("Hexagonal/variance_1_0_1"), Some(true));
    assert_ne!(free("Hexagonal/lorentzian_1_0_1"), Some(true));
    assert_eq!(free("Hexagonal/shift_1_1_0"), Some(true));
}

#[test]
fn widths_of_a_single_reflection_that_follow_its_angle() {
    let (_, p, dropped) = single(
        7,
        &[
            "1 0 1 0 0.02 0 0.03 0 0 0 0.5 271 0.2 281",
            "1 0 2 0 0.02 291 0 0 0 0 0.5 301 0 0",
        ],
    );
    let sine = |[h, k, l]: [f64; 3]| {
        let square = 4.0 / 3.0 * (h * h + h * k + k * k) / 3.25 / 3.25 + (l / 5.207).powi(2);
        1.5406 / 2.0 * square.sqrt()
    };
    let cosine = |hkl| (1.0 - sine(hkl) * sine(hkl)).sqrt();
    let square_tangent = |hkl| (sine(hkl) / cosine(hkl)).powi(2);
    let first = [1.0, 0.0, 1.0];
    let variance = |width: f64| width / (8.0 * 2f64.ln());
    check(
        &p,
        "variance_1_0_1",
        variance(0.02 + 0.5 * square_tangent(first)),
    );
    check(&p, "lorentzian_1_0_1", 0.03 + 0.2 / cosine(first));
    check(
        &p,
        "variance_1_0_2",
        variance(0.02 + 0.5 * square_tangent([1.0, 0.0, 2.0])),
    );
    for name in ["variance_1_0_1", "lorentzian_1_0_1", "variance_1_0_2"] {
        let refine = p[&format!("Hexagonal/{name}")].get("refine");
        assert!(refine.is_some(), "{name}");
    }
    assert!(dropped.contains("both terms"), "{dropped}");
}

#[test]
fn single_reflections_the_engine_would_refuse_are_left_out() {
    for (line, reason) in [
        ("1 0 1 1 0.02 0 0 0 0 0 0 0 0 0", "satellite"),
        ("40 0 0 0 0 0 0 0 0 0 0.1 0 0 0", "Del_U"),
    ] {
        let (phase, _, dropped) = single(7, &[line]);
        assert!(!phase.contains_key("single"), "{line}");
        assert!(dropped.contains(reason), "{line}: {dropped}");
    }
    let own = " 0 0.02 0 0 0 0 0 0 0 0 0";
    let (phase, _, dropped) = single(7, &[&format!("1 0 1{own}"), &format!("1 0 1{own}")]);
    assert_eq!(phase["single"].to_string(), "[[1, 0, 1]]");
    assert!(dropped.contains("equivalent"), "{dropped}");
}

#[test]
fn single_reflections_count_with_npr_7_only() {
    let line = "1 0 1 0 0.02 0 0 0 0 0 0 0 0 0";
    let (phase, _, dropped) = single(5, &[line]);
    assert!(!phase.contains_key("single"));
    assert!(dropped.contains("Npr"), "{dropped}");
}

#[test]
fn an_absent_reflection_has_no_effect() {
    let line = "0 0 1 0 0.02 0 0 0 0 0 0 0 0 0";
    let (phase, _, dropped) = single(7, &[line]);
    assert!(!phase.contains_key("single"));
    assert_eq!(dropped, "");
    let notes = with_special(7, &[line]).notes;
    assert!((notes.iter()).any(|n| n.to_string().contains("absent in the space group")));
}

#[test]
fn indices_that_the_program_ignores_have_no_effect() {
    for (indices, counts) in [("0 1 1", false), ("1 0 1", true)] {
        let line = format!("{indices} 0 0.02 0 0 0 0 0 0 0 0 0");
        let (phase, _, dropped) = single(7, &[&line]);
        assert_eq!(phase.contains_key("single"), counts);
        assert_eq!(dropped, "");
        let notes = with_special(7, &[&line]).notes;
        let is_noted = (notes.iter()).any(|n| n.to_string().contains("equivalent of"));
        assert_ne!(is_noted, counts);
    }
}

/// Parameters of a phase of a = 4, b, c = 5 Å with a strain model.
fn strained(group: &str, b: f64, strain: &str, codes: &str, lines: &str) -> (toml::Table, String) {
    let (_, parameters, notes) = strained_phase(group, b, strain, codes, lines);
    (parameters, notes)
}

/// The same with the phase itself before them.
fn strained_phase(
    group: &str,
    b: f64,
    strain: &str,
    codes: &str,
    lines: &str,
) -> (toml::Table, toml::Table, String) {
    strained_cell(group, &format!("4 {b} 5 90 90 90"), strain, codes, lines)
}

fn strained_cell(
    group: &str,
    cell: &str,
    strain: &str,
    codes: &str,
    lines: &str,
) -> (toml::Table, toml::Table, String) {
    strained_kind(0, group, cell, strain, codes, lines)
}

fn strained_kind(
    kind: i32,
    group: &str,
    cell: &str,
    strain: &str,
    codes: &str,
    lines: &str,
) -> (toml::Table, toml::Table, String) {
    let line = "0.0 0.0 1.0   0   0   0   0   0        0.000   0   7   0\nP 63";
    let line_of_kind = format!("0.0 0.0 1.0 0 0 0 {kind} 0 0.000 0 7 0\nP 63");
    let text = with(TEXT, line, &line_of_kind);
    let at = text.find("P 63 m c").unwrap();
    let (cubic, own) = text.split_at(at);
    let cubic = with(
        cubic,
        "16    !Number of refined",
        "20    !Number of refined",
    );
    let own = with(own, "P 63 m c", group);
    let own = with(
        &own,
        "0.00000   0.00000   0.00000   0.00000   0.00000       0\n     101.00000     0.000     0.000     0.000     0.000     0.000\n",
        &format!("0 0 {strain}\n0 0 0 {codes}\n"),
    );
    let own = with(
        &own,
        "3.250000   3.250000   5.207000  90.000000  90.000000 120.000000\n  141.00000  141.00000  151.00000    0.00000    0.00000  141.00000",
        &format!("{cell}\n0 0 0 0 0 0"),
    );
    let own = with(&own, LAST, &format!("{LAST}{lines}"));
    let pcr = Pcr::parse(&format!("{cubic}{own}")).unwrap();
    let options = Options {
        drop_unsupported: true,
        ..Options::default()
    };
    let result = convert(&pcr.pcr, None, &options).unwrap();
    let toml: toml::Table = toml::from_str(&result.files[0].1).unwrap();
    let notes: Vec<String> = result.notes.iter().map(ToString::to_string).collect();
    (
        toml["phase"][1].as_table().unwrap().clone(),
        toml["parameters"].as_table().unwrap().clone(),
        notes.join("\n"),
    )
}

#[track_caller]
fn tied(p: &toml::Table, name: &str, master: &str, factor: f64) {
    let entry = &p[&format!("Hexagonal/{name}")];
    let expected = format!("{{Hexagonal/{master}}}");
    assert_eq!(entry["tie"].as_str(), Some(expected.as_str()), "{entry}");
    let given = entry["factor"].as_float().unwrap();
    assert!((given - factor).abs() < 1.0e-9, "{name}: {given}");
    assert!(entry.get("offset").is_none(), "{entry}");
}

fn is_free(p: &toml::Table, name: &str) -> bool {
    let entry = &p[&format!("Hexagonal/{name}")];
    entry.get("refine").and_then(toml::Value::as_bool) == Some(true)
}

const TETRAGONAL: &str = "P 4/m m m";
const ORTHORHOMBIC: &str = "P m m m";

fn forms(phase: &toml::Table) -> Vec<Vec<f64>> {
    let components = phase["correlated_strain"]["components"].as_array().unwrap();
    let form = |c: &toml::Value| c["form"].clone().try_into().unwrap();
    components.iter().map(form).collect()
}

#[test]
fn strain_with_one_parameter() {
    // 2·S/a² of h² − k², a = 4.
    let (phase, p, _) = strained_phase(TETRAGONAL, 4.0, "8 0 0 1", "191 0 0", "0 0\n");
    assert_eq!(forms(&phase), [[0.125, -0.125, 0.0, 0.0, 0.0, 0.0]]);
    check(&p, "strain1", 8.0);
    check(&p, "strain_mixing", 0.0);
    assert!(is_free(&p, "strain1") && !p.contains_key("Hexagonal/s400"));
}

const MONOCLINIC: &str = "P 1 1 2/m";

#[track_caller]
fn has_forms(phase: &toml::Table, expected: &[[f64; 6]]) {
    let found = forms(phase);
    assert_eq!(found.len(), expected.len());
    let pairs = found.iter().flatten().zip(expected.iter().flatten());
    for (x, y) in pairs {
        assert!((x - y).abs() < 1.0e-9, "{found:?}");
    }
}

#[test]
fn strain_along_the_diagonals() {
    let along = |strain| strained_cell(MONOCLINIC, "4 5 6 90 90 120", strain, "191 0 0", "0 0\n");
    let (phase, p, _) = along("8 0 0 3");
    // (h + k)² / (2 a² cos² γ/2)
    has_forms(&phase, &[[0.125, 0.125, 0.0, 0.0, 0.0, 0.25]]);
    check(&p, "strain1", 8.0);
    assert!(is_free(&p, "strain1"));
    let (phase, p, _) = along("8 6 0 4");
    // Half of it, and (h − k)² / (4 b² sin² γ/2)
    let x = 0.25 / 18.75;
    let other = [x, x, 0.0, 0.0, 0.0, -2.0 * x];
    has_forms(&phase, &[[0.0625, 0.0625, 0.0, 0.0, 0.0, 0.125], other]);
    check(&p, "strain2", 6.0);
    assert!(!is_free(&p, "strain2"));
    let (phase, ..) = strained_phase(TETRAGONAL, 4.0, "8 8 0 4", "191 191 0", "0 0\n");
    assert!(phase.contains_key("strain"));
}

/// Str 2 with a strain model, behind a size of 0.
fn deviating(
    group: &str,
    cell: &str,
    strain: &str,
    codes: &str,
) -> (toml::Table, toml::Table, String) {
    let lines = "0 0 0 0 0 0\n0 0 0 0 0 0\n0.3 201\n";
    strained_kind(2, group, cell, strain, codes, lines)
}

#[test]
fn deviations_of_the_cell_lengths() {
    // Δ(1/d²) = 2h²·Δa/a³ and so on, whatever the number of the model.
    for strain in ["8 7 6 2", "8 7 6 7", "8 7 6 14"] {
        let (phase, p, _) = deviating(ORTHORHOMBIC, "4 5 5 90 90 90", strain, "191 0 0");
        let own = |i: usize, x| std::array::from_fn(|j| if i == j { x } else { 0.0 });
        has_forms(&phase, &[own(0, 0.03125), own(1, 0.016), own(2, 0.016)]);
        check(&p, "strain1", 8.0);
        check(&p, "strain3", 6.0);
        check(&p, "strain_mixing", 0.3);
        assert!(is_free(&p, "strain1") && is_free(&p, "strain_mixing"));
    }
    let (phase, ..) = deviating("P 1 2/m 1", "4 5 6 90 120 90", "8 7 6 1", "0 0 0");
    let a = [1.0 / 24.0, 0.0, 0.0, 0.0, 1.0 / 72.0, 0.0];
    let c = [0.0, 0.0, 1.0 / 81.0, 0.0, 1.0 / 108.0, 0.0];
    has_forms(&phase, &[a, [0.0, 0.016, 0.0, 0.0, 0.0, 0.0], c]);
}

#[test]
fn deviations_of_hexagonal_lengths_are_correlated_by_the_sine_of_the_third() {
    let of = |codes| deviating("P 6/m m m", "3 3 5 90 90 120", "8 7 30 1", codes);
    let (phase, p, notes) = of("191 0 0");
    let x = 8.0 / 81.0;
    has_forms(
        &phase,
        &[[x, x, 0.0, 0.0, 0.0, x], [0.0, 0.0, 0.016, 0.0, 0.0, 0.0]],
    );
    check(&p, "strain1_2", 0.5);
    assert!(!notes.contains("Str3"), "{notes}");
    let (_, p, notes) = of("0 0 191");
    assert!(notes.contains("code of Str3"), "{notes}");
    assert!(!is_free(&p, "strain1_2"));
}

#[test]
fn deviations_of_unequal_lengths_need_a_group_that_allows_them() {
    let of = |strain| deviating(TETRAGONAL, "4 4 5 90 90 90", strain, "0 0 0");
    let (phase, _, notes) = of("8 7 6 1");
    assert!(!phase.contains_key("strain") && !phase.contains_key("correlated_strain"));
    assert!(notes.contains("without the symmetry"), "{notes}");
    assert!(of("8 8 6 1").0.contains_key("strain"));
}

#[test]
fn generalised_strains_have_no_effect() {
    for (kind, strain) in [(3, "0 0 0 0"), (3, "0 0 0 2"), (1, "0 0 0 0")] {
        let sizes = if kind == 3 {
            "0.2 0.2 0.2 0 0 0\n0 0 0 0 0 0\n"
        } else {
            ""
        };
        let strains = "3 2 1 0 0 0\n191 0 0 0 0 0\n";
        let lines = format!("{sizes}{strains}{strains}0.3 0\n");
        let cell = "4 5 5 90 90 90";
        let (phase, p, notes) = strained_kind(kind, ORTHORHOMBIC, cell, strain, "0 0 0", &lines);
        assert!(
            notes.contains("generalised strain: has no effect"),
            "{notes}"
        );
        assert!(notes.contains("`correlated_strain`"), "{notes}");
        assert!(phase.keys().all(|key| !key.contains("strain")));
        assert_eq!(p.contains_key("Hexagonal/size_200"), kind == 3);
    }
}

#[test]
fn the_strain_of_lanthanum_nickel() {
    let more = "0.2 0 0 0 0\n0 0 0 0 0\n0 0\n";
    let (phase, p, notes) = strained_phase(ORTHORHOMBIC, 5.0, "0.5 0.3 0 9", "191 0 0", more);
    let parts = phase["directed_strain"]["parts"].as_array().unwrap();
    let laws: Vec<_> = parts.iter().map(|p| p["law"].as_str().unwrap()).collect();
    assert_eq!(laws, ["uniform", "l4", "h2k2"]);
    let unit = 1.0e8 / (32.0 * std::f64::consts::LN_2 * 1.0_f64.to_degrees().powi(2));
    check(&p, "strain_variance1", 0.5 * unit);
    check(&p, "strain_variance3", 0.2 * unit);
    assert!(p["Hexagonal/strain_variance1"].get("refine").is_some());
    assert!(!notes.contains("differs between"), "{notes}");

    let more = "-0.2 0 0 0 0\n0 0 0 0 0\n0 0\n";
    let (_, p, _) = strained_phase(ORTHORHOMBIC, 5.0, "0.5 -0.3 0 9", "191 0 0", more);
    check(&p, "strain_variance2", -0.3 * unit);
    check(&p, "strain_variance3", -0.2 * unit);

    let more = "0 0 0 0 0\n0 0 0 0 0\n0 0\n";
    let (_, _, notes) = strained_phase(ORTHORHOMBIC, 5.0, "0 0 0.3 9", "0 0 0", more);
    assert!(notes.contains("`h2l2_k2l2`"), "{notes}");
}

#[test]
fn strain_about_an_axis() {
    let (phase, p, _) = strained_phase(ORTHORHOMBIC, 5.0, "8 0 0 7", "191 0 0", "0 0 2\n0 0\n");
    has_forms(&phase, &[[0.0, 0.0, 0.04, 0.0, 0.0, 0.0]]);
    check(&p, "strain1", 8.0);
    // (h/16 + k/25)² / (1/16 + 1/25)
    let (phase, ..) = strained_phase(MONOCLINIC, 5.0, "8 0 0 7", "0 0 0", "1 1 0\n0 0\n");
    let (x, y, whole) = (0.0625, 0.04, 0.1025);
    let form = [x * x, y * y, 0.0, 0.0, 0.0, 2.0 * x * y].map(|v| v / whole);
    has_forms(&phase, &[form]);
    let (_, notes) = strained(ORTHORHOMBIC, 5.0, "8 0 0 7", "0 0 0", "0 0 0\n0 0\n");
    assert!(notes.contains("strain model 7"), "{notes}");
}

#[test]
fn a_strain_model_has_its_lorentzian_share() {
    let extra = "0 -1 0 0 0\n0 0 0 0 0\n0.3 201\n";
    for (group, b, strain, lines, route) in [
        (
            ORTHORHOMBIC,
            5.0,
            "8 0 0 2",
            "0.3 201\n",
            "correlated_strain",
        ),
        (TETRAGONAL, 4.0, "1 1 0 11", extra, "strain"),
    ] {
        let (phase, p, _) = strained_phase(group, b, strain, "191 191 0", lines);
        assert!(phase.contains_key(route), "{group}");
        check(&p, "strain_mixing", 0.3);
        assert!(is_free(&p, "strain_mixing"));
    }
}

#[test]
fn strain_by_deviations_without_the_symmetry_of_the_group() {
    // S/8 as a standard deviation of a*² and one of b*² opposite to it.
    let extra = "0 -1 0 0 0\n0 0 0 0 0\n0 0\n";
    let (phase, p, _) = strained_phase(TETRAGONAL, 4.0, "1 1 0 11", "191 191 0", extra);
    assert!(phase.contains_key("strain") && !phase.contains_key("correlated_strain"));
    check(&p, "s400", 1.0);
    check(&p, "s220", -2.0);
    check(&p, "s004", 0.0);
    assert!(is_free(&p, "s400"));
    tied(&p, "s220", "s400", -2.0);
}

#[test]
fn a_square_follows_a_value_with_the_number_of_its_root() {
    let extra = "0 -1 0 0 0\n0 0 0 0 0\n0 0\n";
    let (_, p, notes) = strained_phase(TETRAGONAL, 4.0, "1 1 0 11", "20.5 20.5 0", extra);
    assert!(!notes.contains("without its tie"), "{notes}");
    let tie = p["Hexagonal/s400"]["tie"].as_str().unwrap();
    assert!(braggfit::engine::Formula::parse(tie).is_ok(), "{tie}");
    for (zero, square) in [(0.012, 1.0), (1.012, 2.25)] {
        let text = tie.replace("{pattern/zero}", &format!("{zero:?}"));
        let factors: Vec<f64> = (text.split(['(', ')']))
            .filter(|part| part.contains('+') && part.contains(&format!("{zero:?}")))
            .map(|part| {
                let (start, change) = part.split_once(" + ").unwrap();
                let change: Vec<f64> = change.split(" * ").map(|v| v.parse().unwrap()).collect();
                start.parse::<f64>().unwrap() + change[0] * change[1]
            })
            .collect();
        assert_eq!(factors.len(), 2, "{tie}");
        assert!((factors[0] * factors[1] - square).abs() < 1.0e-9, "{tie}");
    }
}

#[test]
fn a_strain_that_leaves_the_symmetry_is_left_out() {
    let (_, notes) = strained(TETRAGONAL, 4.0, "8 0 0 2", "191 0 0", "0 0\n");
    assert!(notes.contains("without the symmetry"), "{notes}");
    // The values have it, the parameters do not.
    let extra = "0 -1 0 0 0\n0 0 0 0 0\n0 0\n";
    let (_, notes) = strained(TETRAGONAL, 4.0, "1 1 0 11", "191 201 0", extra);
    assert!(notes.contains("without the symmetry"), "{notes}");
}

#[test]
fn strain_with_fixed_correlations() {
    let (phase, p, notes) = strained_phase(ORTHORHOMBIC, 2.0, "8 6 25 6", "191 201 0", "0 0\n");
    let expected = [
        [0.125, 0.0, 0.0, 0.0, 0.0, 0.0],
        [0.0, 0.5, 0.0, 0.0, 0.0, 0.0],
        [0.0, 0.0, 0.08, 0.0, 0.0, 0.0],
    ];
    assert_eq!(forms(&phase), expected);
    for (name, value) in [
        ("strain1", 8.0),
        ("strain2", 6.0),
        ("strain3", 25.0),
        ("strain1_2", -1.0),
        ("strain1_3", 1.0),
    ] {
        check(&p, name, value);
    }
    assert!(is_free(&p, "strain1") && is_free(&p, "strain2"));
    assert!(!is_free(&p, "strain3") && !is_free(&p, "strain1_2"));
    assert!(!notes.contains("without its tie"), "{notes}");
    // One codeword leaves one parameter.
    let (p, _) = strained(ORTHORHOMBIC, 2.0, "8 8 0 6", "191 191 0", "0 0\n");
    tied(&p, "strain2", "strain1", 1.0);
}

#[test]
fn a_negative_deviation_turns_its_correlations() {
    let (p, _) = strained(ORTHORHOMBIC, 2.0, "8 -6 25 6", "0 191 0", "0 0\n");
    check(&p, "strain2", 6.0);
    check(&p, "strain1_2", 1.0);
    check(&p, "strain1_3", 1.0);
    let extra = "0.5 -0.25 0 0 0\n201 211 0 0 0\n0 0\n";
    let (p, _) = strained(ORTHORHOMBIC, 2.0, "-1 2 3 10", "191 0 0", extra);
    check(&p, "strain1", 1.0);
    check(&p, "strain1_2", -0.5);
    check(&p, "strain1_3", 0.25);
    assert!(is_free(&p, "strain1_2") && is_free(&p, "strain1_3"));
}

#[test]
fn strain_of_a_monoclinic_reciprocal_metric() {
    let extra = "4 0.5 0.25 0.1 -0.5\n191 201 0 0 0\n0 0\n";
    let (phase, p, _) = strained_phase("P 1 1 2/m", 4.0, "1 2 3 11", "0 0 0", extra);
    assert_eq!(forms(&phase)[3], [0.0, 0.0, 0.0, 0.0, 0.0, 1.0]);
    for (name, value) in [
        ("strain1", 1.0),
        ("strain2", 2.0),
        ("strain3", 3.0),
        ("strain4", 4.0),
        ("strain1_2", 0.5),
        ("strain1_3", 0.25),
        ("strain2_3", 0.1),
        ("strain3_4", -0.5),
    ] {
        check(&p, name, value);
    }
    assert!(is_free(&p, "strain4") && is_free(&p, "strain1_2"));
    // The engine takes nothing above 1 as a correlation, but the coefficients that follow.
    let extra = "4 1.5 0.25 0.1 -0.5\n0 0 0 0 0\n0 0\n";
    let (p, _) = strained("P 1 1 2/m", 4.0, "1 2 3 11", "0 0 0", extra);
    for (name, value) in [
        ("s400", 1.0),
        ("s040", 4.0),
        ("s004", 9.0),
        // 2·S1·S2·C1 + S4².
        ("s220", 22.0),
        ("s202", 1.5),
        ("s022", 1.2),
        ("s112", -12.0),
        ("s310", 0.0),
    ] {
        check(&p, name, value);
    }
}

/// Every kind of term, the values of its lines and the line that names its model.
#[derive(Clone, Copy)]
struct Models {
    str: i32,
    strain: i32,
    size: i32,
    shift: Option<i32>,
}

struct Written {
    text: String,
    /// For each value its line and the line of its model.
    lines: Vec<[usize; 2]>,
}

fn written(models: Models, group: &str, cell: &str, changed: Option<usize>) -> Written {
    let Models {
        str,
        strain,
        size,
        shift,
    } = models;
    let at = TEXT.find("P 63 m c").unwrap();
    let (cubic, own) = TEXT.split_at(at);
    let line = "0.0 0.0 1.0   0   0   0   0   0        0.000   0   7   0\n";
    let end = cubic.rfind(line).unwrap();
    let sol = i32::from(shift.is_some());
    let more = format!("0.0 0.0 1.0 0 0 0 {str} 0 0.000 0 7 1\n0 0 0 {sol} 0 0 1 0 0 0 0 0 0 0\n");
    let mut text = format!("{}{more}", &cubic[..end]);
    let atoms = own.split_inclusive('\n').skip(1).take(4);
    text.push_str(group);
    text.push('\n');
    text.extend(atoms);
    let mut lines = Vec::new();
    let mut put = |text: &mut String, count: usize, model: Option<usize>| -> (String, usize) {
        let line = text.lines().count() + 1;
        let values: Vec<String> = (0..count)
            .map(|_| {
                let more = if changed == Some(lines.len()) {
                    0.1
                } else {
                    0.0
                };
                lines.push([line, model.unwrap_or(line)]);
                format!("{:.2}", 0.2 + 0.01 * lines.len() as f64 + more)
            })
            .collect();
        (values.join(" "), line)
    };
    let zeros = |count: usize| format!("{}\n", vec!["0"; count].join(" "));
    let (values, strain_line) = put(&mut text, 3, None);
    text += &format!("3.0E-04 0 0 {values} {strain}\n{}", zeros(6));
    let (values, size_line) = put(&mut text, 2, None);
    text += &format!("0.012 -0.01 0.009 0.05 0.04 {values} {size}\n{}", zeros(7));
    text += &format!("{cell}\n{}0.9 0 0 0 0 0 0.02 0.03\n{}", zeros(6), zeros(8));

    let mut blocks = |text: &mut String, counts: &[usize], model: usize| {
        for &count in counts {
            let (values, _) = put(text, count, Some(model));
            *text += &format!("{values}\n{}", zeros(count));
        }
    };
    if let Some(shift) = shift {
        let line = text.lines().count() + 1;
        let at = text.len();
        blocks(&mut text, &[3], line);
        let end = at + text[at..].find('\n').unwrap();
        text.insert_str(end, &format!(" {shift}"));
        let counts: &[usize] = match shift {
            101 => &[6, 5, 5, 5],
            102 | -102 => &[4, 5, 4],
            103 => &[3, 6],
            104..=107 => &[2, 4],
            108..=112 => &[2, 3],
            113 | 114 => &[1, 2],
            _ => &[],
        };
        if matches!(shift, 1 | -1) {
            text += "0 0 1\n";
        }
        blocks(&mut text, counts, line);
    }
    if matches!(size, 1 | -1) {
        text += "0 0 1\n";
    }
    let counts: &[usize] = match size {
        15 => &[6, 3],
        16 => &[6, 1],
        17 | 20 => &[5],
        18 | 19 | 22 => &[6],
        21 => &[6, 2],
        _ => &[],
    };
    blocks(&mut text, counts, size_line);
    if str == 0 && strain == 7 {
        text += "0 0 1\n";
    } else if str == 0 && strain > 8 {
        blocks(&mut text, &[5], strain_line);
    }
    if matches!(str, -1 | 2 | 3) {
        blocks(&mut text, &[6], size_line);
    }
    if matches!(str, 1 | -1) && strain != 0 {
        let counts: &[usize] = match strain {
            1 => &[5, 5, 5],
            2 | -2 => &[5, 4],
            3 => &[6],
            4..=7 => &[4],
            8..=12 => &[3],
            13 | 14 => &[2],
            _ => &[],
        };
        blocks(&mut text, counts, strain_line);
    } else if matches!(str, 1 | 3) {
        blocks(&mut text, &[6, 6], strain_line);
    }
    if strain != 0 || matches!(str, 1 | -1 | 3) {
        let (value, _) = put(&mut text, 1, Some(strain_line));
        text += &format!("{value} 0\n");
    }
    text += "20 100 1\n";
    let text = with(&text, "      16    !Number", "      10    !Number");
    Written { text, lines }
}

#[test]
fn no_term_is_left_out_in_silence() {
    let run = |text: &str| {
        let pcr = Pcr::parse(text).unwrap();
        let options = Options {
            drop_unsupported: true,
            ..Options::default()
        };
        let result = convert(&pcr.pcr, None, &options).unwrap();
        let lines: Vec<usize> = result.notes.iter().map(|n| n.line).collect();
        (result.files, lines)
    };
    let triclinic = ("P -1", "4 5 6 80 95 103");
    let hexagonal = ("P 6/m m m", "3.25 3.25 5.2 90 90 120");
    let mut all = Vec::new();
    for str in [-1, 0, 1, 2, 3] {
        for strain in (-2..=2).chain([5, 6, 7, 9, 10, 11, 13, 15]) {
            all.push((str, strain, 0, None, triclinic));
        }
    }
    all.extend([(0, 8, 0, None, hexagonal), (1, 9, 0, None, hexagonal)]);
    all.extend([2, 3].map(|str| (str, 0, 1, None, hexagonal)));
    let sizes = [-1, 0, 1, 8, 14, 15, 16, 20, 21, 22, 23];
    all.extend(sizes.map(|size| (0, 0, size, None, hexagonal)));
    all.extend([15, 16].map(|size| (0, 0, size, None, triclinic)));
    for shift in [-102, -1, 0, 1, 2, 50, 101, 103, 108, 113, 115] {
        all.push((0, 0, 0, Some(shift), hexagonal));
    }
    all.push((0, 0, 0, Some(101), triclinic));
    let silent = |&(str, strain, size, shift, (group, cell)): &_| {
        let models = Models {
            str,
            strain,
            size,
            shift,
        };
        let base = written(models, group, cell, None);
        let (files, notes) = run(&base.text);
        let is_silent = |&i: &usize| {
            !base.lines[i].iter().any(|line| notes.contains(line))
                && run(&written(models, group, cell, Some(i)).text).0 == files
        };
        let found: Vec<usize> = (0..base.lines.len()).filter(is_silent).collect();
        let what = format!("{group}: Str {str}, strain {strain}, size {size}, shift {shift:?}");
        (!found.is_empty()).then(|| format!("{what}: values {found:?}"))
    };
    let silent: Vec<String> = std::thread::scope(|scope| {
        let parts = all.chunks(all.len().div_ceil(8));
        let parts = parts.map(|part| scope.spawn(|| part.iter().filter_map(silent).collect()));
        let parts: Vec<_> = parts.collect();
        let found = parts.into_iter().map(|part| part.join().unwrap());
        found.collect::<Vec<Vec<String>>>().concat()
    });
    assert!(silent.is_empty(), "{}", silent.join("\n"));
}

#[test]
fn harmonics_of_a_strain_are_half_a_ten_thousandth_at_their_highest() {
    let harmonics = |group, b, model: i32, lines| {
        strained_kind(4, group, b, &format!("0 0 0 {model}"), "0 0 0", lines)
    };
    let (mean, second) = (0.5, 0.5 / 5.0_f64.sqrt());
    let lines = "40 6 0 0 0 0\n201 0 0 0 0 0\n0.3 0\n";
    let (phase, p, _) = harmonics(ORTHORHOMBIC, "4 4.5 5 90 90 90", 3, lines);
    assert_eq!(phase["harmonic_strain"]["order"].as_integer(), Some(4));
    check(&p, "strain_0_0", 40.0 * mean);
    check(&p, "strain_2_0", 6.0 * second);
    check(&p, "strain_mixing", 0.3);
    assert!(is_free(&p, "strain_0_0"));
    // The program counts the angle about the axis from c* to a, the engine from a.
    let monoclinic = "40 6 7 0 0\n0 0 0 0 0\n0 0 0 0\n0 0 0 0\n0 0\n";
    for (group, cell, model, sign) in [
        ("P 1 2/m 1", "4 4.5 5 90 97 90", 2, -1.0),
        ("P 1 1 2/m", "4 4.5 5 90 90 97", -2, 1.0),
    ] {
        let (_, p, _) = harmonics(group, cell, model, monoclinic);
        check(&p, "strain_2_0", 6.0 * second);
        check(
            &p,
            "strain_2_2+",
            sign * 7.0 * 0.5 * (4.0_f64 / 15.0).sqrt(),
        );
    }
    let (_, p, _) = harmonics("P m -3 m", "4 4 4 90 90 90", 14, "40 0 0 6\n0 0 0 0\n0 0\n");
    assert!(p.contains_key("Hexagonal/strain_8_0"));
    let (phase, _, notes) = harmonics(
        ORTHORHOMBIC,
        "4 4.5 5 90 90 90",
        8,
        "40 6 0 0\n0 0 0 0\n0\n0\n0 0\n",
    );
    assert!(!phase.contains_key("harmonic_strain"));
    assert!(notes.contains("another Laue class"), "{notes}");
    let (_, _, notes) = harmonics(
        "P 6/m m m",
        "4 4 5 90 90 120",
        12,
        "40 6 0 0\n0 0 0 0\n0\n0\n0 0\n",
    );
    assert!(notes.contains("finds no reflections"), "{notes}");
}

#[test]
fn a_line_stands_before_the_lorentzian_share_of_a_triclinic_harmonic_strain() {
    let lines = "40 0 0 0 0\n0 0 0 0 0\n0\n0\n5 7 1\n0.25 0\n";
    let (_, p, _) = strained_kind(4, "P -1", "4 4.5 5 85 95 100", "0 0 0 1", "0 0 0", lines);
    check(&p, "strain_mixing", 0.25);
    check(&p, "strain_0_0", 20.0);
}

#[test]
fn a_reflection_of_its_own_is_read_behind_a_strain_of_zero() {
    let line = "0.0 0.0 1.0   0   0   0   0   0        0.000   0   7   0\nP 63";
    for (kind, model, own) in [
        (0, 7, "0 0 1\n0.3 0\n"),
        (0, 1, "0.3 0\n"),
        (2, 1, "0 0 0 0 0 0\n0 0 0 0 0 0\n0.3 0\n"),
    ] {
        let more = "0 0 0 0 0 0 1.0 0 0 0 0 1 0 0";
        let special = format!("0.0 0.0 1.0 0 0 0 {kind} 0 0.000 0 7 1\n{more}\nP 63");
        let text = with(TEXT, line, &special);
        let (cubic, hexagonal) = text.split_at(text.find("P 63 m c").unwrap());
        let hexagonal = with(
            hexagonal,
            "0.00000   0.00000   0.00000   0.00000   0.00000       0\n",
            &format!("0 0 0 0 0 {model}\n"),
        );
        let last = format!("{LAST}{own}1 0 1 0 0.02 0 0 0 0 0 0 0 0 0\n");
        let pcr = Pcr::parse(&format!("{cubic}{}", with(&hexagonal, LAST, &last))).unwrap();
        let result = convert(&pcr.pcr, None, &Options::default()).unwrap();
        let project = result.files.iter().find(|f| f.0 == "project.toml").unwrap();
        let project: toml::Table = toml::from_str(&project.1).unwrap();
        assert_eq!(project["phase"][1]["single"].to_string(), "[[1, 0, 1]]");
    }
}

#[test]
fn indices_beyond_any_reflection_are_refused() {
    let (_, _, dropped) = converted(&Terms {
        size: ("40", 1),
        lines: "2147483647 2147483647 1\n",
        ..NONE
    });
    assert!(dropped.contains("integers below 1000"), "{dropped}");
    let (_, _, dropped) = single(7, &["2147483647 2147483647 1 0 0.02 0 0.03 0 0 0 0 0 0 0"]);
    assert!(dropped.contains("integers below 1000"), "{dropped}");
}
