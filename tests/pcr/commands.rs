//! Commands that write the codewords.

use std::collections::BTreeMap;

use braggfit::pcr::{Conversion, Input, Options, Pcr, convert_with};

const SINGLE: &str = include_str!("data/uncoded.pcr");
const MULTI: &str = include_str!("data/two-patterns.pcr");
const BANKS: &str = include_str!("data/flight.pcr");

fn with(text: &str, old: &str, new: &str) -> String {
    assert_eq!(text.matches(old).count(), 1, "{old}");
    text.replace(old, new)
}

struct Project {
    conversion: Conversion,
    parameters: BTreeMap<String, toml::Value>,
}

impl Project {
    fn notes(&self) -> String {
        let notes = self.conversion.notes.iter();
        notes.map(|n| format!("{n}\n")).collect()
    }

    /// The names of the free parameters that start so.
    fn free(&self, start: &str) -> Vec<&str> {
        let own = self.parameters.iter();
        own.filter(|(name, entry)| name.starts_with(start) && entry.get("refine").is_some())
            .map(|(name, _)| name.as_str())
            .collect()
    }

    /// Master and factor.
    fn tie(&self, name: &str) -> (&str, f64) {
        let entry = &self.parameters[name];
        let master = entry["tie"].as_str().unwrap();
        let master = master.trim_start_matches('{').trim_end_matches('}');
        (master, entry["factor"].as_float().unwrap())
    }
}

fn attempt(text: &str, drop_unsupported: bool) -> Result<Project, String> {
    let options = Options {
        drop_unsupported,
        ..Options::default()
    };
    let pcr = Pcr::parse(text).unwrap().pcr;
    let inputs = vec![Input::default(); pcr.patterns.len()];
    let conversion = convert_with(&pcr, &inputs, &options)
        .map_err(|issues| issues.iter().map(|i| format!("{i}\n")).collect::<String>())?;
    let toml: toml::Table = conversion.files[0].1.parse().unwrap();
    let parameters = toml["parameters"].as_table().unwrap().clone();
    let parameters = parameters.into_iter().collect();
    Ok(Project {
        conversion,
        parameters,
    })
}

fn project(text: &str) -> Project {
    attempt(text, false).unwrap_or_else(|reasons| panic!("{reasons}"))
}

fn refusal(text: &str) -> String {
    match attempt(text, false) {
        Ok(_) => panic!("converted"),
        Err(reasons) => reasons,
    }
}

/// The fixture with these commands of the hexagonal phase.
fn hexagonal(commands: &str) -> String {
    let block = format!("\nHexagonal\nCOMMANDS\n{commands}\nEND COMMANDS\n");
    with(SINGLE, "\nHexagonal\n", &block)
}

/// The fixture with these lines before `NCY`.
fn global(commands: &str) -> String {
    let lines = format!(" 0.0000   60.00    0.0000\n{commands}\n!NCY");
    with(SINGLE, " 0.0000   60.00    0.0000\n!NCY", &lines)
}

#[test]
fn a_phase_frees_what_its_symmetry_allows() {
    let p = project(&hexagonal("VARY xyz b cell scale uu"));
    assert_eq!(
        p.free(""),
        [
            "Hexagonal/O/uiso",
            "Hexagonal/O/z",
            "Hexagonal/U",
            "Hexagonal/Zn/uiso",
            "Hexagonal/Zn/z",
            "Hexagonal/a",
            "Hexagonal/c",
            "Hexagonal/scale",
        ]
    );
    assert!(!p.notes().contains("symmetry of the site"), "{}", p.notes());
}

#[test]
fn a_fix_holds_wherever_it_stands() {
    for commands in ["VARY xyz b\nFIX z_Zn", "FIX z_Zn\nVARY xyz b"] {
        let p = project(&hexagonal(commands));
        let free = ["Hexagonal/O/uiso", "Hexagonal/O/z", "Hexagonal/Zn/uiso"];
        assert_eq!(p.free(""), free, "{commands}");
    }
}

#[test]
fn the_last_word_on_a_width_counts() {
    assert!(project(&hexagonal("FIX scale\nVARY scale")).free("") == ["Hexagonal/scale"]);
    assert!(
        project(&hexagonal("VARY scale\nFIX scale"))
            .free("")
            .is_empty()
    );
}

#[test]
fn a_displacement_of_one_atom_is_not_fixed_against_all() {
    let p = project(&hexagonal("VARY b\nFIX b_O"));
    assert_eq!(p.free(""), ["Hexagonal/O/uiso", "Hexagonal/Zn/uiso"]);
    let p = project(&hexagonal("VARY b_Zn b_O\nFIX b_O"));
    assert_eq!(p.free(""), ["Hexagonal/Zn/uiso"]);
}

#[test]
fn the_name_of_a_phase_can_hold_commands() {
    let named = |name: &str| with(SINGLE, "\nHexagonal\n", &format!("\n{name}\n"));
    let free = |name: &str| project(&named(name)).free("").len();
    assert_eq!(free("Oxide VARY xyz b"), 4);
    assert_eq!(free("Oxide VARY xyz blue"), 4);
    assert_eq!(free("Oxide VARY xyz b FIX b"), 2);
    assert_eq!(free("Oxide FIX b VARY xyz b"), 0);
    assert_eq!(free("Oxide vary xyz b"), 0);
    assert_eq!(free("Oxide with xyz b"), 0);
}

#[test]
fn an_unknown_target_is_passed_over_and_named() {
    let p = project(&hexagonal("VARY xyz z_Mn"));
    assert_eq!(p.free(""), ["Hexagonal/O/z", "Hexagonal/Zn/z"]);
    assert!(p.notes().contains("\"z_Mn\" is no known target"));
    let p = project(&hexagonal(
        "MVARY Biso_Mn_ph2 1.0 Biso_O_ph7 1.0 Biso_O_ph2 1.0",
    ));
    assert_eq!(p.free(""), ["Hexagonal/O/uiso"]);
    assert!(p.notes().contains("no such atom") && p.notes().contains("no such phase"));
    let p = project(&global("VARY zero wobble"));
    assert_eq!(p.free(""), ["pattern/zero"]);
    assert!(p.notes().contains("\"wobble\""));
}

#[test]
fn a_target_is_found_inside_a_longer_word() {
    let free = |word: &str| {
        let p = project(&hexagonal(&format!("VARY {word}")));
        p.free("").join(" ")
    };
    for (long, short) in [("xyzw", "xyz"), ("biso", "b"), ("qscale", "scale")] {
        assert_eq!(free(long), free(short), "{long}");
        assert!(!free(long).is_empty());
    }
    for word in ["Biso", "xb", "b_Q", "xyz_Q", "scale_Q", "uu_2", "occ"] {
        assert_eq!(free(word), "", "{word}");
    }
}

#[test]
fn dashes_switch_a_command_off() {
    assert!(project(&hexagonal("---VARY xyz b")).free("").is_empty());
}

#[test]
fn commands_need_automatic_codewords() {
    let text = hexagonal("VARY xyz");
    let p = project(&with(
        &text,
        "0   0   0   0   1\n!Ipr",
        "0   0   0   0   0\n!Ipr",
    ));
    assert!(p.free("").is_empty());
    assert!(p.notes().contains("acts with Aut = 1 only"));
}

#[test]
fn lines_for_all_phases() {
    let p = project(&global("VARY zero Scale_Factors Cells back_2"));
    let free = p.free("");
    for name in [
        "pattern/zero",
        "Cubic/scale",
        "Hexagonal/scale",
        "Cubic/a",
        "Hexagonal/a",
        "Hexagonal/c",
    ] {
        assert!(free.contains(&name), "{name} in {free:?}");
    }
    assert!(p.notes().contains("\"back_2\" has no effect"));
    let p = project(&global("VARY zero Scale_Factors\nFIX zero"));
    assert_eq!(p.free(""), ["Cubic/scale", "Hexagonal/scale"]);
}

/// 30 to 31.5° is excluded and holds no point.
#[test]
fn a_background_by_points() {
    let p = project(&global("VARY backgd"));
    assert_eq!(p.free("").len(), p.free("pattern/background").len());
    assert!(!p.free("").is_empty());
}

#[test]
fn a_background_of_a_spline_is_free_at_all_its_points() {
    let text = with(
        &global("VARY backgd"),
        "2   4   1   1   1",
        "2   -6   1   1   1",
    );
    let from = text.find("       20.0000       100.0000").unwrap();
    let to = text.find("! Excluded regions").unwrap();
    let points: String = (0..6)
        .map(|i| format!("  {}  80.0  0.0\n", 20 + 16 * i))
        .collect();
    let p = project(&[&text[..from], &points, &text[to..]].concat());
    assert_eq!(p.free("pattern/background").len(), 6);
    assert_eq!(p.free("").len(), 6);
}

#[test]
fn the_first_wavelength_goes_by_two_names() {
    for name in ["Lambda_pat1", "Lambda_rat_pat1"] {
        let p = project(&hexagonal(&format!("MVARY {name} 1.0")));
        assert_eq!(p.free(""), ["pattern/wavelength"], "{name}");
    }
}

#[test]
fn the_ratio_of_two_wavelengths() {
    let p = project(&global("VARY ratio"));
    assert_eq!(p.free(""), ["pattern/ratio2"]);
    let start = &p.parameters["pattern/ratio2"]["value"];
    assert_eq!(start.as_float(), Some(0.5));
    let p = project(&global("VARY ratio\nFIX ratio"));
    assert!(p.free("").is_empty());
}

#[test]
fn equal_ties_values_of_two_phases() {
    let p = project(&hexagonal(
        "VARY b\nEQUAL Biso_O_ph1 Biso_O_ph2 1.0\nEQUAL Occ_Zn_ph2 Occ_O_ph2 -0.5",
    ));
    let (master, factor) = p.tie("Hexagonal/O/uiso");
    assert_eq!((master, factor), ("Cubic/O/uiso", 1.0));
    let (master, factor) = p.tie("Hexagonal/O/occ");
    assert_eq!((master, factor), ("Hexagonal/Zn/occ", -0.5));
    let free = p.free("");
    assert_eq!(
        free,
        ["Cubic/O/uiso", "Hexagonal/Zn/occ", "Hexagonal/Zn/uiso"]
    );
}

#[test]
fn equal_needs_a_multiplier() {
    let p = project(&hexagonal("EQUAL Biso_O_ph1 Biso_O_ph2"));
    assert!(p.free("").is_empty());
    assert!(p.notes().contains("no value with a multiplier follows"));
}

/// A codeword has no room for these.
#[test]
fn a_multiplier_from_ten_holds_as_written() {
    let p = project(&hexagonal("EQUAL Biso_O_ph1 Biso_O_ph2 12.0"));
    let (master, factor) = p.tie("Hexagonal/O/uiso");
    assert_eq!(master, "Cubic/O/uiso");
    assert!((factor - 12.0).abs() < 1.0e-9, "{factor}");
    assert!(p.notes().contains("as written"));
    let p = project(&hexagonal("MVARY Biso_O_ph1 25.0"));
    assert_eq!(p.free(""), ["Cubic/O/uiso"]);
    for (first, second) in [("Biso_O_ph2", "Biso_Zn_ph2"), ("Biso_Zn_ph2", "Biso_O_ph2")] {
        let p = project(&hexagonal(&format!(
            "EQUAL Biso_O_ph1 {first} 1.0\nEQUAL {first} {second} 120.0"
        )));
        let label = |name: &str| match name {
            "Biso_O_ph2" => "Hexagonal/O/uiso",
            _ => "Hexagonal/Zn/uiso",
        };
        for (name, by) in [(first, 1.0), (second, 120.0)] {
            let (master, factor) = p.tie(label(name));
            assert_eq!(master, "Cubic/O/uiso");
            assert!((factor - by).abs() < 1.0e-9, "{name}: {factor}");
        }
    }
}

#[test]
fn lists_come_after_the_rest() {
    let p = project(&hexagonal("MVARY Z_O_ph2 1.0 Biso_O_ph2 1.0\nFIX xyz"));
    assert_eq!(p.free(""), ["Hexagonal/O/uiso", "Hexagonal/O/z"]);
    let p = project(&hexagonal("MFIX Z_O_ph2 1.0\nVARY xyz"));
    assert_eq!(p.free(""), ["Hexagonal/Zn/z"]);
    let reasons = refusal(&hexagonal("MVARY Q_O_ph2 1.0"));
    assert!(reasons.contains("\"Q_O_ph2\""), "{reasons}");
}

#[test]
fn a_width_shared_by_the_phases() {
    let p = project(&hexagonal("PEQU_pha vv"));
    assert_eq!(p.free(""), ["pattern/V"]);
    let p = project(&hexagonal("PEQU_pha uu"));
    assert!(p.free("").is_empty());
    assert!(p.notes().contains("only vv without _1"));
}

#[test]
fn cells_of_several_patterns() {
    let start = MULTI.find("Cubic in the second").unwrap();
    let end = MULTI.find("       5.000      60.000").unwrap();
    let both = format!("{}{}", &MULTI[..start], &MULTI[end..]);
    let both = with(
        &both,
        "   2   0   0   0   0   0   1\n!Job",
        "   1   0   0   0   0   0   1\n!Job",
    );
    let block = |commands: &str| {
        let text = both.replace("   41.00000   41.00000   41.00000", "    0.0  0.0  0.0");
        let block = format!("\nCubic in both\nCOMMANDS\n{commands}\nEND_COMMANDS\n");
        project(&with(&text, "\nCubic in both\n", &block))
    };
    let count = |p: &Project| p.free("").iter().filter(|n| n.ends_with("/a")).count();
    assert_eq!(count(&block("VARY cell")), 2);
    assert_eq!(count(&block("PEQU_pat cell")), 1);
}

#[test]
fn times_of_flight() {
    let block = |commands: &str| {
        let block = format!("\nNickel in both\nCOMMANDS\n{commands}\nEND_COMMANDS\n");
        with(BANKS, "\nNickel in both\n", &block)
    };
    let before = project(BANKS);
    let p = project(&block("VARY sigma0_1"));
    let new: Vec<_> = (p.free("").into_iter())
        .filter(|name| !before.free("").contains(name))
        .collect();
    assert_eq!(new.len(), 1, "{new:?}");
    let p = project(&block("VARY sigma0_3"));
    assert_eq!(p.free(""), before.free(""));
    assert!(p.notes().contains("\"sigma0_3\""));
}

#[test]
fn a_file_of_magnetic_structure_factors_is_not_missed() {
    let p = project(&hexagonal("VARY scale\nSave_Mag_Strf"));
    assert_eq!(p.free(""), ["Hexagonal/scale"]);
    assert!(p.notes().contains("only writes"), "{}", p.notes());
    let p = project(&hexagonal("VARY scale\nMag_Merge"));
    assert!(p.notes().contains("--out merged.int"), "{}", p.notes());
    for (command, ours) in [
        (
            "Generate_New_IRF",
            "`braggfit resolution RESULT --out own.irf`",
        ),
        ("Multcell 2 1 1", "`braggfit draw RESULT --out cells.mcif`"),
    ] {
        let p = project(&hexagonal(&format!("VARY scale\n{command}")));
        assert!(p.notes().contains(ours), "{}", p.notes());
    }
}

#[test]
fn a_word_of_the_title_that_only_writes_a_file_is_named() {
    assert!(!project(SINGLE).notes().contains("print_pcr"));
    let notes = project(&with(SINGLE, "COMM ", "COMM print_pcr ")).notes();
    assert!(notes.contains("print_pcr"), "{notes}");
}

#[test]
fn a_smallest_spacing_belongs_to_a_phase_in_a_pattern() {
    let named = |name: &str, commands: &str| {
        let block = format!("\nNickel{name}\nCOMMANDS\nVARY scale\n{commands}\nEND_COMMANDS\n");
        with(BANKS, "\nNickel in both\n", &block)
    };
    let least = |p: &Project| {
        let toml: toml::Table = p.conversion.files[0].1.parse().unwrap();
        let patterns = toml["pattern"].as_array().unwrap().clone();
        let one = |pattern: &toml::Value| {
            let of_phases = pattern["data"].get("smallest_d")?.as_table()?;
            let mut all = of_phases.iter();
            let (name, d) = all.next()?;
            assert!(name.starts_with("Nickel") && all.next().is_none());
            d.as_float()
        };
        [one(&patterns[0]), one(&patterns[1])]
    };
    let of = |name: &str, commands: &str| least(&project(&named(name, commands)));
    assert_eq!(of("", "FIX cell"), [None, None]);
    // The zero of the second bank, -1 µs of 4500 µs/Å, makes a spacing look smaller.
    let second = Some(1.1 + 1.0 / 4500.0);
    assert_eq!(of("", "DLIM 1 0.9  DLIM 2 1.1"), [Some(0.9), second]);
    assert_eq!(of("", "dlim 2 1.1"), [None, second]);
    assert_eq!(of(" DLIM 1 0.9", "FIX cell"), [Some(0.9), None]);
    assert_eq!(of(" MDLIM 1 0.9", "FIX cell"), [Some(0.9), None]);
    assert_eq!(of(" DLIM 1 0.9", "DLIM 1 1.2"), [Some(1.2), None]);
    assert_eq!(
        of(" DLIM 1 1.2", "DLIM 1 1.1\nDLIM 1 0.9"),
        [Some(0.9), None]
    );
    assert_eq!(of("", "DLIM 7 1.2"), [None, None]);

    let p = project(&named("", "DLIM 1.2"));
    assert_eq!(least(&p), [None, None]);
    assert!(p.notes().contains("\"DLIM 1.2\" has no effect"));
    let p = project(&named("", "MDLIM 1 1.2"));
    assert_eq!(least(&p), [None, None]);
    assert!(p.notes().contains("the phase has no moments"));
}

#[test]
fn a_smallest_spacing_by_a_command_needs_automatic_codewords() {
    let block = "\nHexagonal DLIM 1 0.9\nCOMMANDS\nDLIM 1 1.2\nEND COMMANDS\n";
    let text = with(SINGLE, "\nHexagonal\n", block);
    let least = |p: &Project| {
        let toml: toml::Table = p.conversion.files[0].1.parse().unwrap();
        let of_phases = toml["data"]["smallest_d"].as_table().unwrap().clone();
        of_phases.values().next().unwrap().as_float().unwrap()
    };
    assert_eq!(least(&project(&text)), 1.2);
    let idle = with(&text, "0   0   0   0   1\n!Ipr", "0   0   0   0   0\n!Ipr");
    let p = project(&idle);
    assert_eq!(least(&p), 0.9);
    assert!(p.notes().contains("\"DLIM 1 1.2\" acts with Aut = 1 only"));
}

#[test]
fn a_smallest_spacing_counts_from_the_place_of_the_peak() {
    let text = with(SINGLE, "\nHexagonal\n", "\nHexagonal DLIM 1 0.9\n");
    let least = |zero: &str, sycos: &str| {
        let shifts = format!("  {zero}      0 {sycos}  ");
        let p = project(&with(&text, "  0.01200      0 -0.03000  ", &shifts));
        let toml: toml::Table = p.conversion.files[0].1.parse().unwrap();
        let wavelength = toml["instrument"]["line"][0]["wavelength"]
            .as_float()
            .unwrap();
        let of_phases = toml["data"]["smallest_d"].as_table().unwrap().clone();
        let d = of_phases.values().next().unwrap().as_float().unwrap();
        (
            d,
            (wavelength / 2.0 / d).asin().to_degrees() * 2.0,
            (wavelength / 1.8).asin().to_degrees() * 2.0,
        )
    };
    assert_eq!(least("-0.50000", "0.0").0, 0.9);
    let (_, angle, limit) = least("0.50000", "0.0");
    assert!((angle + 0.5 - limit).abs() < 1e-9, "{angle} {limit}");
    let (_, angle, limit) = least("0.00000", "0.5");
    let shift = 0.5 * (angle / 2.0).to_radians().cos();
    assert!((angle + shift - limit).abs() < 1e-9, "{angle} {limit}");
}

#[test]
fn an_element_is_fixed_or_given_one_displacement() {
    let both = |commands: &str| {
        let second =
            "O2      O       0.33333  0.66667  0.10000  0.70000   0.16667   0   0   0    0";
        let first = second.replace("O2 ", "O  ").replace("0.10000", "0.38200");
        let codes = "\n                  0.00     0.00        0     0.00     0.00\n";
        let atoms = format!("{first}{codes}");
        let text = with(
            &hexagonal(commands),
            &atoms,
            &format!("{atoms}{second}{codes}"),
        );
        with(
            &text,
            "   2   0   0 0.0 0.0 1.0   0",
            "   3   0   0 0.0 0.0 1.0   0",
        )
    };
    let one = project(&both("VARY xyz\nSAME_BISO O -0.9 ZN 0.8"));
    let u = |b: f64| b / (8.0 * std::f64::consts::PI.powi(2));
    let [o, o2, zn] = ["O", "O2", "Zn"].map(|atom| format!("Hexagonal/{atom}/uiso"));
    let value = |p: &Project, name: &str| p.parameters[name]["value"].as_float().unwrap();
    assert!((value(&one, &o) - u(0.9)).abs() < 1.0e-9);
    assert!((value(&one, &zn) - u(0.5)).abs() < 1.0e-9);
    assert!(one.free("Hexagonal/Zn").contains(&zn.as_str()));
    let (master, factor) = one.tie(&o2);
    assert!(master == o && (factor - 1.0).abs() < 1.0e-9);

    let fixed = project(&both("SAME_BISO O -0.9\nFIX b"));
    assert!((value(&fixed, &o2) - u(0.9)).abs() < 1.0e-9);
    assert_eq!(fixed.free("Hexagonal"), [""; 0]);

    let no_number = project(&both("SAME_BISO O x"));
    assert!((value(&no_number, &o) - u(0.7)).abs() < 1.0e-9);
    assert_eq!(no_number.free(""), [&o]);

    let of_zn = project(&both("FIX_SPC O\nVARY xyz b"));
    assert_eq!(of_zn.free("Hexagonal"), [&zn, "Hexagonal/Zn/z"]);
    let again = project(&both("FIX_SPC O\nVARY b\nMVARY Biso_O_ph2 1.0"));
    assert_eq!(again.free("Hexagonal"), [&o, &zn]);

    let notes = project(&both("FIX_SPC Zn\nCONTENT Zn 2 O 2\nMULTCELL 2 2 2")).notes();
    assert!(notes.contains("no atom") && notes.contains("reflections RESULT --out own.cdr"));
}

#[test]
fn one_displacement_leaves_a_tensor_alone() {
    let text = with(
        &hexagonal("SAME_BISO O 0.5 ZN 0.5"),
        "0.38200  0.70000   0.16667   0   0   0    0\n                  0.00     0.00        0     0.00     0.00\n",
        "0.38200  0.00000   0.16667   0   0   2    0\n 0 0 0 0 0\n 0.02 0.02 0.006 0.01 0 0\n 0 0 0 0 0 0\n",
    );
    let p = project(&text);
    assert_eq!(p.free(""), ["Hexagonal/Zn/uiso"]);
    assert!(p.notes().contains("O: its tensor stays as it is"));
}

/// The fixture with a third atom of the hexagonal phase, written after its oxygen.
fn beside_oxygen(oxygen: &str, place: &str, codes: &str) -> String {
    let text = with(
        SINGLE,
        "   2   0   0 0.0 0.0 1.0   0   0   0   0   0        0.000   0   7   0\nP 63 m c",
        "   3   0   0 0.0 0.0 1.0   0   0   0   0   0        0.000   0   7   0\nP 63 m c",
    );
    let from = "0.38200  0.70000   0.16667   0   0   0    0\n                  0.00     0.00        0     0.00     0.00\n";
    let to = format!(
        "0.38200  0.70000   0.10000   0   0   0    0\n{oxygen}\nS       S       {place}  1.50000   0.06667   0   0   0    0\n{codes}\n"
    );
    with(&text, from, &to)
}

#[test]
fn atoms_of_one_place_take_the_codewords_of_the_first() {
    let place = "0.33333  0.66667  0.38290";
    let text = beside_oxygen("0 0 31.0 41.0 0", place, "0 0 51.0 0 0");
    let p = project(&text);
    assert_eq!(p.free("Hexagonal/"), ["Hexagonal/O/uiso", "Hexagonal/O/z"]);
    assert_eq!(p.tie("Hexagonal/S/z"), ("Hexagonal/O/z", 1.0));
    assert_eq!(p.tie("Hexagonal/S/uiso").0, "Hexagonal/O/uiso");
    assert!(
        p.notes().contains("S is at the place of O"),
        "{}",
        p.notes()
    );

    let fixed = project(&beside_oxygen("0 0 0 0 0", place, "0 0 51.0 61.0 0"));
    assert!(fixed.free("Hexagonal/").is_empty());
}

#[test]
fn atoms_a_thousandth_apart_stay_apart() {
    let place = "0.33333  0.66667  0.38300";
    let p = project(&beside_oxygen("0 0 31.0 0 0", place, "0 0 51.0 0 0"));
    assert_eq!(p.free("Hexagonal/"), ["Hexagonal/O/z", "Hexagonal/S/z"]);
}

#[test]
fn atoms_of_one_place_stay_apart_without_automatic_codewords() {
    let place = "0.33333  0.66667  0.38200";
    let text = beside_oxygen("0 0 31.0 0 0", place, "0 0 51.0 0 0");
    let text = with(
        &text,
        "0   0   0   0   0   0   0   0   0   0   0   1\n!Ipr",
        "0   0   0   0   0   0   0   0   0   0   0   0\n!Ipr",
    );
    let text = with(&text, "      0    !Number", "      5    !Number");
    let p = project(&text);
    assert_eq!(p.free("Hexagonal/"), ["Hexagonal/O/z", "Hexagonal/S/z"]);
}

#[test]
fn a_free_word_of_the_first_atom_holds_for_the_place() {
    let place = "0.33333  0.66667  0.38200";
    let text = beside_oxygen("0 0 0 0 0", place, "0 0 0 0 0");
    let block = "\nHexagonal\nCOMMANDS\nVARY z_O b_S\nEND COMMANDS\n";
    let p = project(&with(&text, "\nHexagonal\n", block));
    assert_eq!(p.free("Hexagonal/"), ["Hexagonal/O/z"]);
    assert_eq!(p.tie("Hexagonal/S/z"), ("Hexagonal/O/z", 1.0));
}

#[test]
fn a_tensor_with_one_free_component_is_free_in_all() {
    let text = with(
        SINGLE,
        "0.38200  0.70000   0.16667   0   0   0    0\n                  0.00     0.00        0     0.00     0.00\n",
        "0.38200  0.00000   0.16667   0   0   2    0\n 0 0 0 0 0\n 0.02 0.02 0.006 0.01 0 0\n 0 0 31.0 0 0 0\n",
    );
    let p = project(&text);
    assert!(
        p.free("Hexagonal/O/").len() > 1,
        "{:?}",
        p.free("Hexagonal/O/")
    );
}

#[test]
fn a_phase_with_rigid_bodies_keeps_its_atoms_as_coded() {
    const BODIES: &str = include_str!("data/rigid-bodies.pcr");
    let header = BODIES.lines().nth(3).unwrap();
    let automatic = format!("{}1", header.strip_suffix('0').unwrap());
    let text = with(BODIES, header, &automatic);
    let block = |commands: &str| format!("\nMolecules\nCOMMANDS\n{commands}\nEND COMMANDS\n");
    let commanded = |commands: &str| project(&with(&text, "\nMolecules\n", &block(commands)));
    let plain = project(&text);
    let p = commanded("VARY xyz b");
    assert_eq!(p.free(""), plain.free(""));
    assert!(p.notes().contains("rigid bodies"));
    let p = commanded("MVARY X_S_ph1 1.0 X_Ma2_ph1 1.0");
    assert_eq!(p.free("").len(), plain.free("").len() + 1);
}
