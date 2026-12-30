//! Pawley refinements that a crystal file asks for.

use std::f64::consts::{LN_2, PI};

use braggfit::engine::Part;
use braggfit::pcr::{Conversion, Input, Options, Pcr, Rewritten, asks_for_pawley, convert_with};
use braggfit::pcr::{asks_for_search, rewrite_pawley};

const FILE: &str = "TITLE made up
PATTERN_One 1
  Patt_Type Neutrons Powder CW
  Format_file FREE
  PATT_FILE one.dat
  Profile_function TCH_pVoigt
  LAMBDA 1.5 1.5 0.0
  ZERO 0.02
  UVWXY 0.2 -0.1 0.1 0.03 0.05
  BACKGD
    Linear_Interpolation 2
    10.0 100.0
    60.0 90.0
  END_BACKGD
END_PATTERN_One
PHASE_Salt
  Cell 5.6 5.6 5.6 90 90 90
  Spgr F m -3 m
END_PHASE_Salt
PAWLEY
  Overlap_Fraction 0.2
  Restraint_Weight 3.0
  Ncycles 12
END_PAWLEY
COMMANDS
END_COMMANDS
";

fn with(text: &str, old: &str, new: &str) -> String {
    assert_eq!(text.matches(old).count(), 1, "{old}");
    text.replace(old, new)
}

/// `FILE` with these commands for the pattern and the phase.
fn ordered(text: &str, pattern: &str, phase: &str) -> String {
    let own = format!(
        "COMMANDS\nPATTERN_One\n{pattern}\nEND_PATTERN_One\nPHASE_Salt\n{phase}\nEND_PHASE_Salt\n"
    );
    with(
        text,
        "COMMANDS\nEND_COMMANDS",
        &format!("{own}END_COMMANDS"),
    )
}

fn rewritten(text: &str) -> Result<Rewritten, String> {
    let beside = |name: &str| (name == "held.hkl").then(|| "2 0 0 150\n2 2 0 40\n".to_owned());
    rewrite_pawley(text, &beside).map_err(|issue| issue.to_string())
}

fn converted(made: &Rewritten) -> Conversion {
    let pcr = Pcr::parse(&made.text).unwrap_or_else(|issue| panic!("{issue}\n{}", made.text));
    let data = "10 0.05 60\n".to_owned() + &"100 101 99 100 98\n".repeat(201);
    let input = Input {
        data: Some(pcr.pcr.data(0, &data).unwrap()),
        extraction: made.extraction.clone(),
        shifts_with_cos_theta: true,
        peak_forms: (made.peak_forms.iter())
            .map(|((phase, _), forms)| (*phase, forms.clone()))
            .collect(),
        size_shares: (made.sizes.iter())
            .map(|((phase, _), share)| (*phase, *share))
            .collect(),
        sample_widths: (made.sample_widths.iter())
            .map(|((phase, _), own)| (*phase, *own))
            .collect(),
        background_peaks: made.background_peaks[0].clone(),
        folded: made.folded[0],
        split_over_times: made.split_over_times[0],
        further_background: made.further_background[0].clone(),
        least_background: made.least_background,
        held_background: made.held_background,
        background_below_zero: true,
        ratio_code: made.ratio_codes[0],
        magnetic_operations: made.magnetic_operations.clone(),
        ..Input::default()
    };
    convert_with(&pcr.pcr, &[input], &Options::default())
        .unwrap_or_else(|issues| panic!("{issues:?}\n{}", made.text))
}

struct Project(toml::Table);

impl Project {
    fn of(text: &str) -> Self {
        let made = rewritten(text).unwrap();
        assert!(made.unsupported.is_empty(), "{:?}", made.unsupported);
        let files = converted(&made).files;
        let own = files.iter().find(|file| file.0 == "project.toml").unwrap();
        Self(own.1.parse().unwrap())
    }

    fn entry(&self, name: &str) -> &toml::Value {
        let own = self.0["parameters"].get(name);
        own.unwrap_or_else(|| panic!("no {name} in {}", self.0["parameters"]))
    }

    fn is(&self, name: &str, value: f64) {
        let own = self.entry(name)["value"].as_float().unwrap();
        let close = 1.0e-6 * value.abs().max(1.0e-3);
        assert!((own - value).abs() < close, "{name}: {own}, not {value}");
    }

    fn is_free(&self, name: &str) -> bool {
        let own = self.entry(name).get("refine");
        own.and_then(toml::Value::as_bool).unwrap_or(false)
    }

    fn phase(&self) -> &toml::Value {
        &self.0["phase"][0]
    }
}

fn variance(width: f64) -> f64 {
    width / (8.0 * 2.0_f64.ln())
}

#[test]
fn a_pattern_beside_a_phase_asks_for_it() {
    assert!(asks_for_pawley(FILE));
    assert!(!asks_for_search(FILE));
    assert!(!asks_for_pawley(
        "Cell 5 5 5 90 90 90\nSpgr P m -3 m\nAtom Cu Cu 0 0 0 0.4 1.0\n"
    ));
}

#[test]
fn the_numbers_of_the_file_reach_the_project() {
    let made = rewritten(FILE).unwrap();
    assert_eq!(made.data, [Some("one.dat".to_owned())]);
    let project = Project::of(FILE);
    project.is("pattern/zero", 0.02);
    project.is("pattern/U", variance(0.2));
    project.is("pattern/V", variance(-0.1));
    project.is("pattern/W", variance(0.1));
    project.is("pattern/Y", 0.03);
    project.is("pattern/X", 0.05);
    assert!(!project.is_free("pattern/zero"));
    let phase = project.phase();
    assert_eq!(phase["lebail"].as_bool(), Some(true));
    let overlap = &phase["extraction"]["overlap"];
    assert_eq!(overlap["within"].as_float(), Some(0.2));
    assert_eq!(overlap["weight"].as_float(), Some(3.0));
}

#[test]
fn commands_free_tie_and_fix() {
    let free = Project::of(&ordered(FILE, "VARY ZERO W X\nFIX W", "VARY CELL"));
    assert!(free.is_free("pattern/zero") && free.is_free("Salt/a"));
    assert!(free.is_free("pattern/Y") && !free.is_free("pattern/W"));
    let tied = Project::of(&ordered(FILE, "TIE X Y", ""));
    tied.is("pattern/X", 0.03);
    let is_tied = |name: &str| tied.entry(name).get("tie").is_some();
    assert!(is_tied("pattern/X") != is_tied("pattern/Y"));
    let bound = Project::of(&ordered(FILE, "CONSTRAIN Y = 2 * X + 0.01", ""));
    bound.is("pattern/X", 0.07);
}

#[test]
fn limits_hold_the_start_and_free_nothing() {
    let limits = "LIMITS ZERO -0.01 0.01";
    let fixed = Project::of(&ordered(FILE, limits, ""));
    fixed.is("pattern/zero", 0.01);
    assert!(!fixed.is_free("pattern/zero"));
    let free = Project::of(&ordered(FILE, &format!("VARY ZERO\n{limits}"), ""));
    let entry = free.entry("pattern/zero");
    assert_eq!(entry["min"].as_float(), Some(-0.01));
    assert_eq!(entry["max"].as_float(), Some(0.01));
}

#[test]
fn limits_of_one_number_hold_for_those_that_follow_it() {
    let tied = "VARY X\nCONSTRAIN Y = -2 * X + 0.2\nLIMITS Y 0.0 0.18\nLIMITS X 0.02 1.0";
    let project = Project::of(&ordered(FILE, tied, ""));
    let entry = |name: &str| project.entry(name).clone();
    let ends = |own: toml::Value| ["min", "max"].map(|end| own[end].as_float().unwrap());
    let [low, high] = ends(entry("pattern/Y"));
    assert!((low - 0.02).abs() < 1.0e-9 && (high - 0.1).abs() < 1.0e-9);
    assert!(entry("pattern/X").get("tie").is_some());
}

#[test]
fn a_region_and_known_intensities_are_kept() {
    let text = with(
        FILE,
        "  Spgr F m -3 m\n",
        "  Spgr F m -3 m\n  Pawley_Region 20 45\n  Fixed_Intensities held.hkl\n",
    );
    let made = rewritten(&text).unwrap();
    let files = converted(&made).files;
    let project = Project::of(&text);
    let own = &project.phase()["extraction"];
    let region = own["region"].as_array().unwrap();
    assert_eq!(region[1].as_float(), Some(45.0));
    let name = own["held"].as_str().unwrap();
    let held = &files.iter().find(|file| file.0 == name).unwrap().1;
    let areas: Vec<f64> = (held.lines())
        .filter_map(|line| line.split_whitespace().nth(3)?.parse().ok())
        .collect();
    assert_eq!(areas, [150.0, 40.0]);
}

#[test]
fn sides_of_a_split_profile_keep_their_place() {
    let text = with(FILE, "TCH_pVoigt", "Split_pVoigt");
    let text = with(
        &text,
        "  UVWXY 0.2 -0.1 0.1 0.03 0.05\n",
        "  SPV_LEFT 0.2 -0.1 0.1 0.15 0.0\n  SPV_RIGHT 0.3 -0.2 0.2 0.6 0.0\n",
    );
    let project = Project::of(&text);
    project.is("pattern/W", variance(0.1));
    let names = project.0["parameters"].as_table().unwrap();
    let of = |value: f64| -> Vec<&str> {
        let own = names.iter().filter(|(_, own)| {
            let own = own.get("value").and_then(toml::Value::as_float);
            own.is_some_and(|own| (own - value).abs() < 1.0e-9)
        });
        own.map(|(name, _)| name.as_str()).collect()
    };
    let (left, right) = (of(0.15), of(0.6));
    assert_eq!((left.len(), right.len()), (1, 1), "{left:?} {right:?}");
    assert!(!left[0].contains("right") && right[0].contains("right"));
}

#[test]
fn a_size_and_a_strain_become_widths_of_the_phase() {
    let own = "  ISO_SIZE 500\n  ISO_STRAIN 10 LORENTZ_FRACT 1.0\nEND_PHASE_Salt";
    let text = with(FILE, "END_PHASE_Salt", own);
    let project = Project::of(&ordered(&text, "", "VARY ISO_SIZE"));
    let degree = 180.0 / std::f64::consts::PI;
    project.is("pattern/X", 0.05);
    project.is("pattern/Y", 0.03);
    project.is("Salt/X", degree * 1.5 / 500.0);
    project.is("Salt/Y", degree * 1.0e-3 * (8.0 * 2.0_f64.ln()).sqrt());
    assert!(project.is_free("Salt/X") && !project.is_free("Salt/Y"));
    assert!(!project.is_free("pattern/X"));
    let twice = rewritten(&ordered(&text, "VARY Y", "VARY ISO_SIZE")).unwrap();
    assert_eq!(twice.unsupported.len(), 1);
}

#[test]
fn a_gaussian_size_is_two_variances_that_move_together() {
    let own = "  ISO_SIZE 500 GAUSS_FRACT 1.0\n  ISO_STRAIN 10\nEND_PHASE_Salt";
    let text = with(FILE, "END_PHASE_Salt", own);
    let fwhm = (8.0 * 2.0_f64.ln()).sqrt();
    let degree = 180.0 / std::f64::consts::PI;
    let size = (degree * 1.5 / 500.0 / fwhm).powi(2);
    let strain = (degree * 1.0e-3).powi(2);

    let project = Project::of(&ordered(&text, "", "VARY ISO_SIZE"));
    project.is("Salt/W", size);
    project.is("Salt/U", size + strain);
    assert!(project.is_free("Salt/W"));
    let tied = project.entry("Salt/U");
    assert_eq!(tied["tie"].as_str(), Some("{Salt/W}"));
    assert!((tied["offset"].as_float().unwrap() - strain).abs() < 1.0e-9);

    let project = Project::of(&ordered(&text, "", "VARY ISO_SIZE ISO_STRAIN"));
    assert!(project.is_free("Salt/W") && project.is_free("Salt/U"));

    let limited = "VARY ISO_SIZE ISO_STRAIN\nLIMITS ISO_STRAIN 5 20";
    let made = rewritten(&ordered(&text, "", limited)).unwrap();
    let [issue] = made.unsupported.as_slice() else {
        panic!("{:?}", made.unsupported);
    };
    assert!(issue.to_string().contains("limits"), "{issue}");
}

#[test]
fn a_size_or_strain_of_both_shapes_is_refined_as_two_widths() {
    let own = "  ISO_SIZE 500 GAUSS_FRACT 0.4\n  ISO_STRAIN 10 LORENTZ_FRACT 0.3\nEND_PHASE_Salt";
    let text = with(FILE, "END_PHASE_Salt", own);
    let degree = 180.0 / std::f64::consts::PI;
    let square = |fwhm: f64| fwhm * fwhm / (8.0 * 2.0_f64.ln());
    let size = degree * 1.5 / 500.0;
    let strain = degree * 1.0e-3 * (8.0 * 2.0_f64.ln()).sqrt();
    let starts = [
        ("X", 0.6 * size),
        ("Y", 0.3 * strain),
        ("W", square(0.4 * size)),
        ("U", square(0.4 * size) + square(0.7 * strain)),
    ];
    // What is free, with its limits, for the commands; the others move with it.
    let cases = [
        ("VARY ISO_SIZE", &["X"][..], &["W", "U"][..], None),
        ("VARY GAUSS_FRACT", &["X"], &["W", "U"], Some([0.0, size])),
        (
            "VARY GAUSS_FRACT\nLIMITS GAUSS_FRACT 0.1 0.5",
            &["X"],
            &["W", "U"],
            Some([0.5 * size, 0.9 * size]),
        ),
        ("VARY ISO_SIZE GAUSS_FRACT", &["X", "W"], &["U"], None),
        ("VARY ISO_STRAIN", &["Y"], &["U"], None),
        ("VARY LORENTZ_FRACT", &["Y"], &["U"], Some([0.0, strain])),
        ("VARY ISO_STRAIN LORENTZ_FRACT", &["Y", "U"], &[], None),
        (
            "VARY ISO_SIZE ISO_STRAIN LORENTZ_FRACT",
            &["X", "Y", "U"],
            &["W"],
            None,
        ),
        (
            "VARY GAUSS_FRACT ISO_STRAIN",
            &["X", "Y"],
            &["W", "U"],
            None,
        ),
    ];
    for (commands, free, tied, ends) in cases {
        let project = Project::of(&ordered(&text, "", commands));
        for (name, value) in starts {
            let name = format!("Salt/{name}");
            project.is(&name, value);
            let is_free = free.iter().any(|own| name.ends_with(own));
            assert_eq!(project.is_free(&name), is_free, "{commands}: {name}");
            let is_tied = tied.iter().any(|own| name.ends_with(own));
            let entry = project.entry(&name);
            assert_eq!(entry.get("tie").is_some(), is_tied, "{commands}: {name}");
        }
        for name in free {
            let entry = project.entry(&format!("Salt/{name}"));
            assert!(
                entry["min"].as_float().unwrap() >= 0.0,
                "{commands}: {name}"
            );
        }
        if let Some(ends) = ends {
            let entry = project.entry(&format!("Salt/{}", free[0]));
            for (key, end) in ["min", "max"].into_iter().zip(ends) {
                let own = entry[key].as_float().unwrap();
                assert!((own - end).abs() < 1.0e-9, "{commands}: {own} for {end}");
            }
        }
    }

    for (commands, reason) in [
        (
            "VARY ISO_SIZE GAUSS_FRACT\nLIMITS GAUSS_FRACT 0.1 0.5",
            "limits",
        ),
        ("TIE GAUSS_FRACT LORENTZ_FRACT", "tie"),
    ] {
        let made = rewritten(&ordered(&text, "", commands)).unwrap();
        let first = made.unsupported.first().expect(commands).to_string();
        assert!(first.contains(reason), "{first}");
    }
}

#[test]
fn the_shares_of_a_size_or_strain_by_direction_are_refined() {
    let width = (std::f64::consts::PI * 2.0_f64.ln()).sqrt().recip();
    let gain = |share: f64| 1.0 - share + share * width;
    let mixing = |share: f64| (1.0 - share) / gain(share);
    let near = |own: &toml::Value, value: f64| {
        let own = own.as_float().unwrap();
        assert!((own - value).abs() < 1.0e-9, "{own} for {value}");
    };
    let size = "Aniso_SIZE Platelet Gauss_Fract 0.3 Axis 0 0 1 8.0";
    let of = |line: &str, commands: &str| Project::of(&ordered(&sized(line), "", commands));

    let project = of(
        size,
        "VARY GAUSS_ANIS_FRACT\nLIMITS GAUSS_ANIS_FRACT 0.1 0.6",
    );
    project.is("Salt/size_mixing", mixing(0.3));
    let entry = project.entry("Salt/size_mixing");
    near(&entry["min"], mixing(0.6));
    near(&entry["max"], mixing(0.1));
    project.is("Salt/size_plate", 8.0 * gain(0.3));
    let tie = project.entry("Salt/size_plate")["tie"]
        .as_str()
        .unwrap()
        .to_owned();
    let (whole, rest) = tie.split_once(" / (1.0 - ").unwrap();
    let less = rest.split_once(" * {Salt/size_mixing})").unwrap().0;
    let at = |share: f64| {
        whole.parse::<f64>().unwrap() / (1.0 - less.parse::<f64>().unwrap() * mixing(share))
    };
    for share in [0.0, 0.3, 1.0] {
        assert!((at(share) - 8.0 * gain(share)).abs() < 1.0e-9, "{share}");
    }

    let both = of(size, "VARY SIZ1 GAUSS_ANIS_FRACT");
    assert!(both.is_free("Salt/size_plate") && both.is_free("Salt/size_mixing"));

    let strain = "Aniso_STRAIN Quartic_Form Lorentz_Fract 0.4 2.0 1.0 1.5 1.0 0.5 0.7";
    let project = of(strain, "VARY LORENTZ_ANIS_FRACT");
    assert!(project.is_free("Salt/strain_mixing") && !project.is_free("Salt/s400"));
    project.is("Salt/s400", 2.0);

    for (commands, reason) in [
        ("VARY SIZ1 GAUSS_ANIS_FRACT\nLIMITS SIZ1 1.0 20.0", "limits"),
        (
            "VARY GAUSS_ANIS_FRACT\nLIMITS GAUSS_ANIS_FRACT 1.0 2.0",
            "between 0 and 1",
        ),
        ("TIE GAUSS_ANIS_FRACT SIZ1", "tie"),
    ] {
        let made = rewritten(&ordered(&sized(size), "", commands)).unwrap();
        let first = made.unsupported.first().expect(commands).to_string();
        assert!(first.contains(reason), "{first}");
    }
}

#[test]
fn a_size_of_one_phase_is_refined_beside_the_width_of_all() {
    let start = FILE.find("PHASE_Salt").unwrap();
    let end = FILE.find("END_PHASE_Salt").unwrap() + "END_PHASE_Salt".len();
    let other = FILE[start..end].replace("Salt", "Other");
    let own = format!("  ISO_SIZE 500\nEND_PHASE_Salt\n{other}");
    let text = with(FILE, "END_PHASE_Salt", &own);
    let project = Project::of(&ordered(&text, "VARY Y", "VARY ISO_SIZE"));
    assert!(project.is_free("pattern/X") && project.is_free("Salt/X"));
    project.is("pattern/X", 0.05);
}

#[test]
fn limits_of_a_size_or_strain_are_of_the_width_that_it_makes() {
    let degree = 180.0 / std::f64::consts::PI;
    let ends = |line: &str, commands: &str, name: &str| {
        let text = with(FILE, "END_PHASE_Salt", &format!("  {line}\nEND_PHASE_Salt"));
        let project = Project::of(&ordered(&text, "", commands));
        let entry = project.entry(name).clone();
        ["min", "max"].map(|end| entry[end].as_float().unwrap())
    };
    let near = |found: [f64; 2], expected: [f64; 2]| {
        for (a, b) in found.into_iter().zip(expected) {
            assert!((a - b).abs() <= 1.0e-6 * b.abs(), "{a} for {b}");
        }
    };
    let size = "VARY ISO_SIZE\nLIMITS ISO_SIZE 300 1000";
    let width = |size: f64| degree * 1.5 / size;
    let linear = [1000.0, 300.0].map(width);
    near(ends("ISO_SIZE 500", size, "Salt/X"), linear);

    let strain = "VARY ISO_STRAIN\nLIMITS ISO_STRAIN 0 20";
    // A variance: the square of the width over that of a deviation of 1.
    let square = [0.0, 20.0].map(|strain| (degree * 1.0e-4 * strain).powi(2));
    near(ends("ISO_STRAIN 10", strain, "Salt/U"), square);
}

#[test]
fn limits_of_values_that_start_apart_are_of_the_one_that_was_named() {
    for limits in ["LIMITS X 0.02 0.045", "LIMITS Y 0.04 0.065"] {
        let tied = format!("VARY X\nCONSTRAIN Y = X + 0.02\n{limits}");
        let project = Project::of(&ordered(FILE, &tied, ""));
        let (y, x) = (project.entry("pattern/Y"), project.entry("pattern/X"));
        assert!((y["min"].as_float().unwrap() - 0.02).abs() < 1.0e-9);
        assert!((y["max"].as_float().unwrap() - 0.045).abs() < 1.0e-9);
        assert!(x.get("tie").is_some());
    }
}

/// `FILE` in a primitive orthorhombic cell with this line in the phase.
fn sized(line: &str) -> String {
    let text = with(FILE, "5.6 5.6 5.6 90 90 90", "5.0 5.5 6.0 90 90 90");
    let line = format!("  Spgr P m m m\n  {line}\n");
    with(&text, "  Spgr F m -3 m\n", &line)
}

#[test]
fn a_size_by_direction_keeps_its_shape_and_its_gaussian_share() {
    let mut file = sized("Aniso_SIZE Platelet Axis 0 0 1 Gauss_Fract 0.3 8.0");
    file = ordered(&file, "", "VARY ANIS_SIZE");
    let made = rewritten(&file).unwrap();
    assert!(made.unsupported.is_empty(), "{:?}", made.unsupported);
    assert_eq!(made.sizes[&(1, 0)].gaussian, 0.3);
    let project = Project::of(&file);
    assert!(project.is_free("Salt/size_plate"));
    // The breadths of a Gaussian and a Lorentzian line of one width at half height.
    let gaussian = 0.3 / (std::f64::consts::PI * 2.0_f64.ln()).sqrt();
    project.is("Salt/size_plate", 8.0 * (0.7 + gaussian));
    project.is("Salt/size_mixing", 0.7 / (0.7 + gaussian));

    let project = Project::of(&sized("Aniso_SIZE Quadratic_Form 0.4 0.1 0.2"));
    project.is("Salt/size_200", 0.4);
    project.is("Salt/size_020", 0.1);
    project.is("Salt/size_002", 0.2);
}

#[test]
fn a_size_by_direction_acts_beside_a_strain_by_direction() {
    let line = "Aniso_SIZE Needle Axis 0 0 1 8.0\n  Aniso_STRAIN Quartic_Form 1.0 0.5 0.8";
    let project = Project::of(&sized(line));
    project.is("Salt/size_needle", 8.0);
    project.is("Salt/s400", 1.0);
    project.is("Salt/s004", 0.8);
}

#[test]
fn rules_of_a_size_may_be_named_sets() {
    let numbers = sized("Aniso_SIZE Condit_HKL 0 0 1 2 1 8.0 0 0 1 4 2 5.0");
    let numbers = Project::of(&numbers);
    numbers.is("Salt/size_rule1", 8.0);
    numbers.is("Salt/size_rule2", 5.0);
    let set = sized("Aniso_SIZE Condit_HKL 00L 5.0");
    let set = Project::of(&ordered(&set, "", "VARY ANIS_SIZE"));
    set.is("Salt/size_rule1", 5.0);
    assert!(set.is_free("Salt/size_rule1"));
    assert!(set.0["parameters"].get("Salt/size_rule2").is_none());
}

#[test]
fn a_size_has_up_to_fifteen_rules() {
    let rules = |count| {
        let own: Vec<String> = (1..=count).map(|i| format!("1 0 0 40 {i} {i}.5")).collect();
        sized(&format!("Aniso_SIZE Condit_HKL {}", own.join(" ")))
    };
    let set = Project::of(&ordered(&rules(15), "", "VARY SIZ12"));
    for i in 1..=15 {
        let name = format!("Salt/size_rule{i}");
        set.is(&name, i as f64 + 0.5);
        assert_eq!(set.is_free(&name), i == 12, "{name}");
    }
    let refused = rewritten(&rules(16)).err().unwrap();
    assert!(refused.contains("more than the 15"), "{refused}");
}

#[test]
fn a_set_with_odd_h_is_one_rule() {
    let text = sized("Aniso_SIZE Condit_HKL HKL_HODD 5.0");
    let set = Project::of(&text);
    set.is("Salt/size_rule1", 5.0);
    let rule = set.0.to_string();
    assert!(
        rule.contains("[1, 0, 0]") && rule.contains("modulus = 2"),
        "{rule}"
    );
}

#[test]
fn a_set_of_a_plane_leaves_out_its_axes() {
    let set = sized("Aniso_SIZE Condit_HKL H0L 5.0 HKL_HODD 7.0");
    let refused = rewritten(&set).err().unwrap();
    assert!(refused.contains("H00 by a rule behind"), "{refused}");
    let set = sized("Aniso_SIZE Condit_HKL H0L 5.0 0K0 7.0");
    let set = Project::of(&ordered(&set, "", "VARY SIZ1"));
    let extra = set.phase()["size"]["extra"].as_array().unwrap();
    assert_eq!(extra.len(), 4);
    assert!(extra.iter().all(|rule| rule.get("listed").is_some()));
    for (i, size) in [0.0, 0.0, 5.0, 7.0].into_iter().enumerate() {
        set.is(&format!("Salt/size_rule{}", i + 1), size);
        assert_eq!(set.is_free(&format!("Salt/size_rule{}", i + 1)), i == 2);
    }
}

#[test]
fn a_rule_that_splits_equivalent_reflections_needs_the_same_list() {
    let line = "  Spgr F m -3 m\n";
    let rule = "  Aniso_SIZE Condit_HKL 1 0 0 2 1 5.0\n";
    let cubic = Project::of(&with(FILE, line, &format!("{line}{rule}")));
    cubic.is("Salt/size_rule1", 5.0);
    let lower = format!("  Spgr P m -3\n{rule}");
    let refused = rewritten(&with(FILE, line, &lower)).err().unwrap();
    assert!(refused.contains("equivalent reflections"), "{refused}");
}

#[test]
fn the_size_of_the_satellites_is_one_number() {
    let line = "  Aniso_SIZE Condit_HKL SATEL 5.0\n";
    let file = modulated(line).replace("Q_COEFF 1", "Q_COEFF 1\n  Q_COEFF 2");
    let project = Project::of(&ordered(&file, "", "VARY ANIS_SIZE"));
    project.is("Salt/satellite_size1", 5.0);
    project.is("Salt/satellite_size2", 5.0);
    let free = project.is_free("Salt/satellite_size1");
    assert!(free != project.is_free("Salt/satellite_size2"));
    let plain = sized("Aniso_SIZE Condit_HKL SATEL 5.0");
    let refused = rewritten(&plain).err().unwrap();
    assert!(refused.contains("no satellites"), "{refused}");
}

#[test]
fn harmonics_of_a_size_are_those_of_a_cubic_crystal() {
    let file = |line: &str| {
        with(
            FILE,
            "  Spgr F m -3 m\n",
            &format!("  Spgr F m -3 m\n  {line}\n"),
        )
    };
    let project = Project::of(&file("Aniso_SIZE Spherical_Harmonics 8.0 2.0"));
    project.is("Salt/size_0_0", 8.0);
    let told = rewritten(&file("Aniso_SIZE Spherical_Harmonics 8.0 0 0 2.0")).err();
    assert!(told.unwrap().contains("more than the 3 sizes"));
}

#[test]
fn harmonics_of_a_size_turn_from_c_and_a_to_the_axes_of_the_crystal() {
    // The square roots of the mean squares of (3z² − 1) / 2 and x² − y².
    let (along, across) = (5.0_f64.sqrt().recip(), 2.0 / 15.0_f64.sqrt());
    let of = |cell: &str, group: &str, sizes: &str, commands: &str| {
        let text = with(FILE, "5.6 5.6 5.6 90 90 90", cell);
        let line = format!("  Spgr {group}\n  Aniso_SIZE Spherical_Harmonics {sizes}\n");
        ordered(&with(&text, "  Spgr F m -3 m\n", &line), "", commands)
    };
    let rhombic = |sizes: &str| of("5.0 5.5 6.0 90 90 90", "P m m m", sizes, "");

    // (3y² − 1) / 2 = −(3z² − 1) / 4 − 3 (x² − y²) / 4
    let project = Project::of(&rhombic("8.0 2.0"));
    project.is("Salt/size_0_0", 8.0);
    project.is("Salt/size_2_0", -along);
    project.is("Salt/size_2_2+", -1.5 * across);
    // Along c only 4_0 is not 0, and there it is 3.
    for (sizes, along_c) in [
        ("8 0 0 9", 27.0 / 8.0),
        ("8 0 0 0 9", -7.0),
        ("8 0 0 0 0 9", 9.0),
    ] {
        Project::of(&rhombic(sizes)).is("Salt/size_4_0", along_c / 3.0);
    }

    let monoclinic = |sizes: &str| of("5.0 5.5 6.0 90 105 90", "P 1 2/m 1", sizes, "");
    let project = Project::of(&monoclinic("8.0 2.0 3.0"));
    project.is("Salt/size_2_0", 2.0 * along);
    let (sin, cos) = 210.0_f64.to_radians().sin_cos();
    project.is("Salt/size_2_2+", 3.0 * cos * across);
    project.is("Salt/size_2_2-", -3.0 * sin * across);

    let triclinic = |sizes: &str| of("5.0 5.5 6.0 90 105 90", "P -1", sizes, "");
    let project = Project::of(&triclinic("8.0 2.0"));
    project.is("Salt/size_2_0", -along);
    project.is("Salt/size_2_2+", -1.5 * across);
    let project = Project::of(&triclinic("8.0 0 0 0 2.0"));
    project.is("Salt/size_2_0", 2.0 * along);
    project.is("Salt/size_2_2+", -across);

    let cell = "5.0 5.5 6.0 90 90 90";
    let all = Project::of(&of(cell, "P m m m", "8.0 2.0", "VARY ANIS_SIZE"));
    assert!(all.is_free("Salt/size_2_0") && all.is_free("Salt/size_4_4+"));
    let told = rewritten(&of(cell, "P m m m", "8.0 2.0", "VARY SIZ2"));
    assert!(told.err().unwrap().contains("refine all or none"));

    let tetragonal =
        |sizes: &str, commands: &str| of("5.0 5.0 6.0 90 90 90", "P 4/m m m", sizes, commands);
    let project = Project::of(&tetragonal("8.0", "VARY SIZ1"));
    project.is("Salt/size_0_0", 8.0);
    assert!(project.is_free("Salt/size_0_0"));
    for text in [
        tetragonal("8.0 2.0", ""),
        tetragonal("8.0", "VARY ANIS_SIZE"),
    ] {
        let told = rewritten(&text).err().unwrap();
        assert!(told.contains("across that of the crystal"), "{told}");
    }
}

#[test]
fn coefficients_that_a_line_leaves_out_are_refined_with_the_others() {
    let strained = ordered(
        &sized("Aniso_STRAIN Quartic_Form 1.0"),
        "",
        "VARY ANIS_STRAIN",
    );
    let project = Project::of(&strained);
    project.is("Salt/s022", 0.0);
    assert!(project.is_free("Salt/s400") && project.is_free("Salt/s022"));
    let cubic = with(
        FILE,
        "  Spgr F m -3 m\n",
        "  Spgr F m -3 m\n  Aniso_SIZE Spherical_Harmonics 8.0 2.0\n",
    );
    let named = Project::of(&ordered(&cubic, "", "VARY SIZ1 SIZ2 SIZ3"));
    assert!(named.is_free("Salt/size_6_0"));
    let told = rewritten(&ordered(&cubic, "", "VARY ANIS_SIZE")).err();
    assert!(told.unwrap().contains("the fourth"));
}

/// `FILE` with this cell, group and line of a strain by direction.
fn strained(cell: &str, group: &str, strain: &str) -> String {
    let text = with(FILE, "5.6 5.6 5.6 90 90 90", cell);
    let line = format!("  Spgr {group}\n  Aniso_STRAIN {strain}\n");
    with(&text, "  Spgr F m -3 m\n", &line)
}

const ORTHORHOMBIC: &str = "5.0 5.5 6.0 90 90 90";
const TETRAGONAL: &str = "5.0 5.0 6.0 90 90 90";
const HEXAGONAL: &str = "5.0 5.0 6.0 90 90 120";

#[test]
fn a_strain_along_an_axis_falls_off_with_the_fourth_power_of_the_cosine() {
    let own = "Uniaxial_Strain Axis 0 0 1 Lorentz_Fract 0.4 12.0";
    let text = strained(TETRAGONAL, "P 4/m m m", own);
    let project = Project::of(&ordered(&text, "", "VARY STR1"));
    project.is("Salt/strain1", 12.0);
    project.is("Salt/strain_mixing", 0.4);
    assert!(project.is_free("Salt/strain1"));
    let bare = strained(TETRAGONAL, "P 4/m m m", "Uniaxial_Strain 0 0 1 -12.0");
    Project::of(&bare).is("Salt/strain1", 12.0);

    let over_times = timed("Aniso_STRAIN Uniaxial_Strain Axis 0 0 1 12.0");
    let over_times = with(&over_times, "  Spgr F m -3 m\n", "  Spgr P 4/m m m\n");
    let over_times = with(&over_times, "5.6 5.6 5.6 90 90 90", TETRAGONAL);
    Project::of(&over_times).is("Salt/strain1", 12.0);

    let across = strained(TETRAGONAL, "P 4/m m m", "Uniaxial_Strain Axis 1 0 0 12.0");
    let made = rewritten(&across).unwrap();
    let pcr = Pcr::parse(&made.text).unwrap().pcr;
    let told = convert_with(&pcr, &[Input::default()], &Options::default()).unwrap_err();
    let is_told = |issue: &braggfit::pcr::Issue| issue.to_string().contains("without the symmetry");
    assert!(told.iter().any(is_told), "{told:?}");
}

#[test]
fn harmonics_of_a_strain_have_the_axes_of_the_program() {
    // The square roots of the mean squares of harmonics that are 1 where they are highest.
    let (along, across) = (5.0_f64.sqrt().recip(), 2.0 / 15.0_f64.sqrt());
    let of = |cell: &str, group: &str, own: &str| {
        let own = format!("Spherical_Harmonics {own}");
        Project::of(&strained(cell, group, &own))
    };
    let project = of(ORTHORHOMBIC, "P m m m", "Lorentz_Fract 0.3 30 6 -8 5");
    for (name, value) in [
        ("Salt/strain_0_0", 15.0),
        ("Salt/strain_2_0", 3.0 * along),
        ("Salt/strain_2_2+", -4.0 * across),
        ("Salt/strain_4_0", 2.5 / 3.0),
        ("Salt/strain_mixing", 0.3),
    ] {
        project.is(name, value);
    }

    // From x along c to x along a, a quarter turn and the 15° of the cell further.
    let project = of("5.0 5.5 6.0 90 105 90", "P 1 2/m 1", "30 6 8");
    project.is("Salt/strain_2_0", 3.0 * along);
    let (sin, cos) = 210.0_f64.to_radians().sin_cos();
    project.is("Salt/strain_2_2+", 4.0 * cos * across);
    project.is("Salt/strain_2_2-", -4.0 * sin * across);
    let project = of("5.0 5.5 6.0 90 105 90", "P -1", "30 6");
    project.is("Salt/strain_2_0", 3.0 * along);

    // The mean square of sin³θ cosθ cos 3φ is 8/315, its highest value 3√3/16.
    let third = (8.0_f64 / 315.0).sqrt() * 16.0 / 27.0_f64.sqrt();
    let project = of(HEXAGONAL, "R -3", "Laue \"-3 R\" 30 0 0 4 6");
    project.is("Salt/strain_4_3-", 2.0 * third);
    project.is("Salt/strain_4_3+", -3.0 * third);

    let project = of(HEXAGONAL, "P -3 m 1", "Laue \"-3m1\" 30 0 -9 0 0 0 4");
    project.is("Salt/strain_4_0", -1.5);
    // That of sin⁶θ cos 6φ is 512/3003 of its highest value squared.
    project.is("Salt/strain_6_6+", -2.0 * (512.0_f64 / 3003.0).sqrt());
}

#[test]
fn refined_harmonics_of_a_strain_are_each_refined_by_themselves() {
    let text = strained(ORTHORHOMBIC, "P m m m", "Spherical_Harmonics 30 6");
    let of = |commands: &str| ordered(&text, "", commands);
    let notes = |commands: &str| rewritten(&of(commands)).unwrap().notes;
    let is_told = |commands| {
        let mut notes = notes(commands).into_iter();
        notes.any(|note| note.to_string().contains("by one amount"))
    };
    assert!(is_told("VARY ANIS_STRAIN") && !is_told("VARY STR1"));
    let project = Project::of(&of("VARY ANIS_STRAIN"));
    assert!(project.is_free("Salt/strain_0_0") && project.is_free("Salt/strain_4_4+"));
}

#[test]
fn harmonics_of_a_strain_without_a_counterpart_are_told() {
    let hexagonal = strained(HEXAGONAL, "P 6/m m m", "Spherical_Harmonics 30 6");
    let made = rewritten(&hexagonal).unwrap();
    let is_told = |note: &braggfit::pcr::Issue| note.to_string().contains("does not widen");
    assert!(made.notes.iter().any(is_told));
    assert!(
        Project::of(&hexagonal)
            .phase()
            .get("harmonic_strain")
            .is_none()
    );

    for (cell, group, own, reason) in [
        (
            HEXAGONAL,
            "P -3 m 1",
            "Laue \"-3m1\" 30 0 0 5",
            "over cos 3φ",
        ),
        (
            HEXAGONAL,
            "P -3",
            "Laue \"-3\" 30",
            "no harmonics of a strain",
        ),
        (
            TETRAGONAL,
            "P 4/m m m",
            "30 0 0 5",
            "lacks the fourfold axis",
        ),
        (ORTHORHOMBIC, "P m m m", "1 2 3 4 5 6 7", "more than the 6"),
    ] {
        let text = strained(cell, group, &format!("Spherical_Harmonics {own}"));
        let told = match rewritten(&text) {
            Err(told) => told,
            Ok(made) => {
                let pcr = Pcr::parse(&made.text).unwrap().pcr;
                let input = [Input::default()];
                let told = convert_with(&pcr, &input, &Options::default()).unwrap_err();
                format!("{told:?}")
            }
        };
        assert!(told.contains(reason), "{told}");
    }
    let cubic = strained("5.6 5.6 5.6 90 90 90", "F m -3 m", "Spherical_Harmonics 30");
    let told = rewritten(&cubic).err().unwrap();
    assert!(told.contains("of a cubic crystal"), "{told}");
}

#[test]
fn a_quadratic_size_acts_beside_every_strain_by_direction() {
    let size = "Aniso_SIZE Quadratic_Form 0.4 0.1 0.2";
    for (strain, key) in [
        ("Spherical_Harmonics 30 10", "harmonic_strain"),
        ("Uniaxial_Strain Axis 0 0 1 12.0", "directed_strain"),
    ] {
        let text = strained(ORTHORHOMBIC, "P m m m", &format!("{strain}\n  {size}"));
        let project = Project::of(&ordered(&text, "", "VARY SIZ2 STR1"));
        project.is("Salt/size_200", 0.4);
        project.is("Salt/size_020", 0.1);
        project.is("Salt/size_002", 0.2);
        assert!(project.is_free("Salt/size_020") && !project.is_free("Salt/size_200"));
        let phase = project.phase();
        assert_eq!(phase["size"]["shape"].as_str(), Some("quadratic"));
        let beside = strained(ORTHORHOMBIC, "P m m m", strain);
        assert_eq!(
            phase.get(key),
            Project::of(&beside).phase().get(key),
            "{key}"
        );
    }
}

#[test]
fn every_pattern_has_a_strain_model_of_its_own() {
    let start = FILE.find("PATTERN_One 1").unwrap();
    let end = FILE.find("PHASE_Salt").unwrap();
    let second = FILE[start..end]
        .replace("_One", "_Two")
        .replace("Two 1", "Two 2");
    let harmonics: &[_] = &[("strain_0_0", 15.0), ("strain_2_0", 5.0_f64.sqrt())];
    let laws = [
        ("Spherical_Harmonics Lorentz_Fract 0.3 30 10", harmonics),
        (
            "Uniaxial_Strain Axis 0 0 1 Lorentz_Fract 0.3 12.0",
            &[("strain1", 12.0)],
        ),
        (
            "Quartic_Form Lorentz_Fract 0.3 0.5 0.7 0.9",
            &[("s400", 0.5), ("s040", 0.7), ("s004", 0.9)],
        ),
    ];
    for (i, j) in [(0, 1), (0, 2), (1, 0), (1, 2), (2, 0), (2, 1)] {
        let own = |p: usize, i: usize| {
            let law = laws[i].0;
            format!("  PH_PATTERN {p}\n    Aniso_STRAIN {law}\n  END_PH_PATTERN\n")
        };
        let [first, other] = [own(1, i), own(2, j)];
        let of_phase = format!("  Spgr P m m m\n  Contributes_to_patterns 1 2\n{first}{other}");
        let text = with(FILE, "5.6 5.6 5.6 90 90 90", ORTHORHOMBIC);
        let text = with(&text, "  Spgr F m -3 m\n", &of_phase);
        let both = format!("{second}PHASE_Salt\n  Cell");
        let text = with(&text, "PHASE_Salt\n  Cell", &both);
        let made = rewritten(&ordered(&text, "", "VARY STR1")).unwrap();
        assert!(made.unsupported.is_empty(), "{:?}", made.unsupported);
        let pcr = Pcr::parse(&made.text).unwrap().pcr;
        let data = "10 0.05 60\n".to_owned() + &"100 101 99 100 98\n".repeat(201);
        let inputs = [0, 1].map(|p| Input {
            data: Some(pcr.data(p, &data).unwrap()),
            peak_forms: (made.peak_forms.iter())
                .filter(|own| own.0.1 == p)
                .map(|((phase, _), forms)| (*phase, forms.clone()))
                .collect(),
            size_shares: (made.sizes.iter())
                .filter(|own| own.0.1 == p)
                .map(|((phase, _), share)| (*phase, *share))
                .collect(),
            ..Input::default()
        });
        let made = convert_with(&pcr, &inputs, &Options::default()).unwrap();
        let file = made.files.iter().find(|file| file.0 == "project.toml");
        let project = Project(file.unwrap().1.parse().unwrap());
        for (p, i) in [(1, i), (2, j)] {
            let owner = format!("p{p}/Salt/");
            project.is(&format!("{owner}strain_mixing"), 0.3);
            for (at, (name, value)) in laws[i].1.iter().enumerate() {
                project.is(&format!("{owner}{name}"), *value);
                assert_eq!(
                    project.is_free(&format!("{owner}{name}")),
                    at == 0,
                    "{p} {name}"
                );
            }
            let is_strain = |name: &str| {
                let name = name.strip_prefix(&owner).unwrap_or("");
                name.starts_with("strain") || name.starts_with('s') && name.len() == 4
            };
            let all = project.0["parameters"].as_table().unwrap();
            let count = (all.iter())
                .filter(|(name, _)| is_strain(name) && !name.ends_with("mixing"))
                .count();
            assert_eq!(count, [2, 1, 6][i], "all of the law, none of the other");
        }
    }
}

#[test]
fn a_quartic_strain_needs_its_laue_class_only_where_it_is_open() {
    let line = "  Spgr F m -3 m\n  Aniso_STRAIN Quartic_Form 0.5 0.7\n";
    let project = Project::of(&with(FILE, "  Spgr F m -3 m\n", line));
    project.is("Salt/s400", 0.5);
    project.is("Salt/s220", 0.7);
    let hexagonal = with(FILE, "5.6 5.6 5.6 90 90 90", "5.6 5.6 9.1 90 90 120");
    let line = "  Spgr P -3 m 1\n  Aniso_STRAIN Quartic_Form 0.5 0.7 0.1\n";
    let told = rewritten(&with(&hexagonal, "  Spgr F m -3 m\n", line));
    assert!(told.err().unwrap().contains("Laue class"));
}

#[test]
fn two_patterns_share_the_cell_and_not_their_zero() {
    let start = FILE.find("PATTERN_One 1").unwrap();
    let end = FILE.find("PHASE_Salt").unwrap();
    let second = FILE[start..end]
        .replace("_One", "_Two")
        .replace("Two 1", "Two 2");
    let text = with(
        FILE,
        "PHASE_Salt\n  Cell",
        &format!("{second}PHASE_Salt\n  Cell"),
    );
    let made = rewritten(&ordered(&text, "VARY ZERO", "VARY CELL")).unwrap();
    assert_eq!(made.data.len(), 2);
    let pcr = Pcr::parse(&made.text).unwrap().pcr;
    let free = |at: usize| pcr.patterns[at].shifts.zero.item.is_refined();
    assert!(free(0) && !free(1));
    // Beside the two of each background.
    assert_eq!(pcr.refined.item, 6);
}

#[test]
fn issues_name_the_line_of_the_crystal_file() {
    let issue = |text: &str| rewritten(text).err().unwrap();
    for (old, new, line, word) in [
        ("TCH_pVoigt", "Lorentz", 6, "profile"),
        (
            "Neutrons Powder CW",
            "X-rays Powder TOF",
            3,
            "times of flight",
        ),
        (
            "Spgr F m -3 m",
            "Spgr F m -3 m\n Pawley_Only Magnetic",
            19,
            "none of them",
        ),
        (
            "Spgr F m -3 m",
            "Spgr F m -3 m\n Fixed_Intensities no.hkl",
            19,
            "missing",
        ),
        ("  Format_file FREE\n", "", 2, "missing"),
    ] {
        let told = issue(&with(FILE, old, new));
        let head = format!("line {line}:");
        assert!(told.starts_with(&head) && told.contains(word), "{told}");
    }
    let told = issue(&ordered(FILE, "VARY NOTHING", ""));
    assert!(told.contains("no such parameter"), "{told}");
    let told = issue(&ordered(FILE, "VARY SGAU_7", ""));
    assert!(told.contains("no such parameter"), "{told}");
}

#[test]
fn what_has_no_counterpart_is_listed() {
    for (old, new, word) in [
        ("  Ncycles 12\n", "  Unheard_Of 5\n", "not known"),
        ("  ZERO 0.02\n", "  Unheard_Of 5\n", "not known"),
    ] {
        let made = rewritten(&with(FILE, old, new)).unwrap();
        let told = made.unsupported.iter().map(ToString::to_string);
        let told: Vec<String> = told.collect();
        assert!(told.len() == 1 && told[0].contains(word), "{told:?}");
    }
}

#[test]
fn a_least_background_is_kept_from_the_first_cycle() {
    let least = |lines: &str| {
        let project = Project::of(&with(FILE, "  Ncycles 12\n", lines));
        project.0["background"]
            .get("least")
            .and_then(toml::Value::as_float)
    };
    assert_eq!(least("  Bck_Min 5\n"), Some(5.0));
    assert_eq!(least("  Bck_Positive T\n"), Some(0.0));
    assert_eq!(least("  Bck_Positive F\n"), None);
    assert_eq!(least("  Bck_Positive T\n  Bck_Min 5\n"), Some(5.0));
}

#[test]
fn a_background_is_held_for_the_first_cycles() {
    let project = |lines: &str| Project::of(&with(FILE, "  Ncycles 12\n", lines));
    let held = |project: &Project| project.0["background"].get("held").cloned();
    let own = project("  Bck_Fixed 3\n");
    assert_eq!(held(&own), Some(toml::Value::Integer(3)));
    let free = project("  Bck_Fixed F\n");
    assert_eq!(held(&free), None);
    assert_eq!(own.0["parameters"], free.0["parameters"]);
    assert_eq!(held(&project("  Bck_Fixed 0\n")), None);
}

/// `FILE` in an orthorhombic cell with satellites along c.
fn modulated(more: &str) -> String {
    let text = with(FILE, "5.6 5.6 5.6 90 90 90", "5.0 5.5 6.0 90 90 90");
    let operators = "  GENR -x,-y,-z,-t,1\n  GENLIST -x,-y,z,t,1;-x,y,-z,-t,1\n";
    let wave = "  NKVECT 1 1\n  KVECT 0.0 0.0 0.31\n  Q_COEFF 1\n  NHARM 1\n";
    let phase = format!("{more}{operators}{wave}");
    with(&text, "  Spgr F m -3 m\n", &phase)
}

#[test]
fn satellites_of_a_superspace_group_are_extracted_with_the_main_reflections() {
    let file = ordered(&modulated(""), "", "VARY KVECT\nLIMITS KZ 0.3 0.32");
    let project = Project::of(&file);
    project.is("Salt/kz", 0.31);
    assert!(project.is_free("Salt/kz") && project.0["parameters"].get("Salt/kx").is_none());
    let order = |project: &Project| {
        let own = &project.phase()["modulated"];
        assert!(own.get("atoms").is_none());
        own["period"]["incommensurate"]["order"].as_integer()
    };
    assert_eq!(order(&project), Some(1));
    for (old, new) in [
        ("Q_COEFF 1", "Q_COEFF 1\n  Q_COEFF 2"),
        ("Q_COEFF 1", "Q_COEFF 1\n  SATELLITES 2"),
    ] {
        let project = Project::of(&with(&modulated(""), old, new));
        assert_eq!(order(&project), Some(2));
    }

    let none = Project::of(&modulated("  SATELLITES 0\n"));
    assert!(none.phase().get("modulated").is_none());

    // The average group, P b m b, is not in a standard setting.
    for (more, has_wave) in [("", true), ("  SATELLITES 0\n", false)] {
        let project = Project::of(&with(&modulated(more), "-x,-y,z,t", "-x,-y+1/2,z,t"));
        let own = project.phase()["symmetry"].as_array().unwrap();
        assert!(own.contains(&"-x,-y+1/2,z".into()), "{own:?}");
        assert_eq!(project.phase().get("modulated").is_some(), has_wave);
        assert!(project.phase().get("magnetic").is_none());
    }

    let half = modulated("  GENR x+1/2,y+1/2,z,t+1/2,1\n");
    let project = Project::of(&ordered(&half, "", "VARY KZ"));
    let operations = &project.phase()["modulated"]["operations"];
    let mut operations = operations.as_array().unwrap().iter();
    assert!(operations.any(|own| own.as_str() == Some("x+1/2,y+1/2,z,x4+1/2,1")));
}

fn of_wave(symbol: &str, vector: &str) -> String {
    let text = with(
        &modulated(""),
        "  GENR -x,-y,-z,-t,1\n  GENLIST -x,-y,z,t,1;-x,y,-z,-t,1\n",
        &format!("  SSG {symbol}\n"),
    );
    with(&text, "KVECT 0.0 0.0 0.31", &format!("KVECT {vector}"))
}

/// With a second wave vector along a.
fn twice_modulated(more: &str) -> String {
    let text = with(&modulated(more), "-x,-y,-z,-t,1", "-x,-y,-z,-t,-u,1");
    let text = with(
        &text,
        "-x,-y,z,t,1;-x,y,-z,-t,1",
        "-x,-y,z,t,-u,1;-x,y,-z,-t,-u,1",
    );
    let text = with(&text, "NKVECT 1 1", "NKVECT 2 2");
    let text = with(
        &text,
        "0.0 0.0 0.31\n",
        "0.0 0.0 0.31\n  KVECT 0.21 0.0 0.0\n",
    );
    with(&text, "Q_COEFF 1", "Q_COEFF 1 0\n  Q_COEFF 0 1")
}

#[test]
fn a_phase_with_two_wave_vectors_has_the_satellites_that_are_listed() {
    let satellites = |text: &str| -> Vec<Vec<i64>> {
        let project = Project::of(text);
        let own = &project.phase()["modulated"];
        let numbers = |own: &toml::Value| -> Vec<i64> {
            let all = own.as_array().unwrap().iter();
            all.map(|n| n.as_integer().unwrap()).collect()
        };
        assert_eq!(own["wave"].as_array().unwrap()[2].as_float(), Some(0.31));
        let further = own["further_waves"].as_array().unwrap();
        assert_eq!(further[0].as_array().unwrap()[0].as_float(), Some(0.21));
        let listed = own.get("satellites").or(own.get("harmonics")).unwrap();
        listed.as_array().unwrap().iter().map(numbers).collect()
    };
    assert_eq!(satellites(&twice_modulated("")), [[1, 0], [0, 1]]);
    let sum = with(
        &twice_modulated(""),
        "Q_COEFF 0 1",
        "Q_COEFF 0 1\n  Q_COEFF -1 1\n  Q_COEFF 1 1",
    );
    assert_eq!(satellites(&sum), [[1, 0], [0, 1], [1, -1], [1, 1]]);
    let mut boxed = satellites(&twice_modulated("  SATELLITES 2 1\n"));
    boxed.sort();
    let wanted = [[0, 1], [1, -1], [1, 0], [1, 1], [2, -1], [2, 0], [2, 1]];
    assert_eq!(boxed, wanted);
}

#[test]
fn components_are_refined_in_all_wave_vectors_together() {
    let project = Project::of(&ordered(&twice_modulated(""), "", "VARY KVECT"));
    project.is("Salt/kx_2", 0.21);
    assert!(project.is_free("Salt/kz") && project.is_free("Salt/kx_2"));
    assert!(project.0["parameters"].get("Salt/kx").is_none());
    let project = Project::of(&ordered(&twice_modulated(""), "", "VARY KX"));
    assert!(project.is_free("Salt/kx_2") && project.0["parameters"].get("Salt/kz").is_none());
}

#[test]
fn known_satellites_of_two_waves_have_two_orders_in_the_file() {
    let file = twice_modulated("  Fixed_Intensities known.hkl\n");
    let beside = |_: &str| Some("1 0 2 -1 1 7.5\n".to_owned());
    let made = rewrite_pawley(&file, &beside).unwrap();
    let held = &made.extraction[&1].held[0];
    assert!((held.hkl[0] - 1.21).abs() < 1e-12 && (held.hkl[2] - 1.69).abs() < 1e-12);
    assert_eq!(held.area, 7.5);
}

/// The program calculates no lower order that is not named.
#[test]
fn a_single_harmonic_of_a_higher_order_stands_alone() {
    let project = Project::of(&with(&modulated(""), "Q_COEFF 1", "Q_COEFF 2"));
    let own = project.phase()["modulated"]["satellites"]
        .as_array()
        .unwrap();
    assert_eq!(own, &[toml::Value::from(vec![2])]);
}

#[test]
fn a_superspace_group_is_taken_by_its_symbol() {
    let is_in = |text: &str, wanted: &[&str]| {
        let project = Project::of(text);
        let own = project.phase()["modulated"]["operations"].clone();
        for one in wanted {
            let is_it = |o: &toml::Value| o.as_str() == Some(*one);
            assert!(own.as_array().unwrap().iter().any(is_it), "{one} {own:?}");
        }
    };
    let along = "0.0 0.0 0.31";
    // The second letter is that of the mirror plane.
    is_in(
        &of_wave("Pnma(0,0,g)0s0", along),
        &["x,-y+1/2,z,x4+1/2,1", "-x+1/2,y+1/2,z+1/2,x4,1"],
    );
    is_in(&of_wave("P2_1(0,0,g)s", along), &["-x,-y,z+1/2,x4+1/2,1"]);
    // Half of a* in the vector doubles the cell along a, and the lost translation moves the wave.
    is_in(
        &of_wave("Pmmm(1/2,0,g)000", along),
        &["x+1/2,y,z,x4+1/2,1", "-x,y,z,x4,1"],
    );
}

#[test]
fn a_symbol_that_leaves_the_superspace_group_open_is_refused() {
    let along = "0.0 0.0 0.31";
    for (symbol, vector, word) in [
        ("62.1.9.3", along, "not its number"),
        ("Pnma", along, "not a symbol"),
        ("Pnma(0,0,g)00", along, "one letter for each"),
        ("P4(0,0,g)t", along, "make no group"),
        ("Pnma1'(0,0,g)0s0s", along, "time reversal"),
        ("Pnma(0,0,g)0s0", "0.0 0.31 0.0", "for them in the vector"),
        ("P222(0,0,g)s00", along, "turns the wave"),
        ("Pmmm(1/2,0,g)000", "0.5 0.0 0.31", "2a, b, c"),
        ("P4nc(1/2,1/2,g)qq0", along, "which of two waves"),
        ("P4(a,0,0)0", "0.31 0.0 0.0", "another wave"),
    ] {
        let told = rewritten(&of_wave(symbol, vector)).unwrap_err();
        assert!(told.contains(word), "{symbol}: {told}");
    }
    let twice = with(
        &of_wave("Pnma(0,0,g)0s0", along),
        "  SSG",
        "  GENR -x,-y,-z,-t,1\n  SSG",
    );
    assert!(rewritten(&twice).unwrap_err().contains("twice"));
}

/// The reflections that a centring with time reversal takes away can still have moments.
#[test]
fn time_reversal_is_for_neutrons_alone() {
    let file = modulated("  GENR x+1/2,y+1/2,z,t,-1\n");
    let centring = |text: &str| {
        let project = Project::of(text);
        let all = project.phase()["modulated"]["operations"].as_array();
        let mut all = all.unwrap().iter().filter_map(|own| own.as_str());
        all.find(|own| own.starts_with("x+1/2")).unwrap().to_owned()
    };
    assert_eq!(centring(&file), "x+1/2,y+1/2,z,x4,-1");
    let rays = with(&file, "Patt_Type Neutrons", "Patt_Type X-rays");
    assert_eq!(centring(&rays), "x+1/2,y+1/2,z,x4,1");
}

#[test]
fn known_satellites_have_their_order_in_the_file() {
    let file = modulated("  Pawley_Only Satellites\n  Fixed_Intensities known.hkl\n");
    let beside = |_: &str| Some("1 0 2 -1 7.5\n0 0 2 0 3.0\n".to_owned());
    let made = rewrite_pawley(&file, &beside).unwrap();
    let own = &made.extraction[&1];
    assert_eq!(own.only, Some(braggfit::engine::Part::Satellites));
    assert_eq!((own.held[0].hkl, own.held[0].area), ([1.0, 0.0, 1.69], 7.5));
    assert_eq!(own.held[1].hkl, [0.0, 0.0, 2.0]);
}

#[test]
fn the_part_that_is_extracted_is_in_the_project() {
    let project = Project::of(&modulated("  Pawley_Only Satellites\n"));
    let own = &project.phase()["extraction"]["only"];
    assert_eq!(own.as_str(), Some("satellites"));
}

/// Counted by the program itself for the same groups.
#[test]
fn half_a_period_with_time_reversal_parts_the_satellites() {
    let grey = |more: &str| {
        let more = format!("{more}  GENR x,y,z,t+1/2,-1\n");
        let text = with(&modulated(&more), "Q_COEFF 1", "Q_COEFF 1\n  Q_COEFF 2");
        with(&text, "NHARM 1", "NHARM 2")
    };
    let of = |text: &str| {
        let project = Project::of(text);
        let phase = project.phase();
        let own = |table: &str, key: &str| Some(phase.get(table)?.get(key)?.clone());
        let period = own("modulated", "period").map(|p| p["incommensurate"]["order"].clone());
        let satellites = own("modulated", "satellites").or(period);
        let only = own("extraction", "only").map(|own| own.as_str().unwrap().to_owned());
        (satellites.map(|own| own.to_string()), only)
    };
    let satellites = Some("satellites".to_owned());
    for line in ["Reflections", "Pawley_Only"] {
        let magnetic = grey(&format!("  {line} Magnetic\n"));
        assert_eq!(of(&magnetic), (Some("1".into()), satellites.clone()));
        let nuclear = grey(&format!("  {line} Nuclear\n"));
        assert_eq!(of(&nuclear), (Some("[[2]]".into()), None));
        let rays = with(&magnetic, "Patt_Type Neutrons", "Patt_Type X-rays");
        assert_eq!(rewritten(&rays).is_err(), line == "Reflections");
    }
    for (kind, only) in [("Magnetic", Part::Satellites), ("Nuclear", Part::Main)] {
        let known = format!("  Pawley_Only {kind}\n  Fixed_Intensities known.hkl\n");
        let beside = |_: &str| Some("1 0 2 -1 7.5\n0 0 2 0 3.0\n".to_owned());
        let told = rewrite_pawley(&grey(&known), &beside).err().unwrap();
        assert!(told.to_string().contains("one kind"), "{told}");
        let text = with(&grey(&known), "\n  Q_COEFF 2", "");
        let made = rewrite_pawley(&with(&text, "NHARM 2", "NHARM 1"), &beside).unwrap();
        assert_eq!(made.extraction[&1].only, Some(only));
    }
    let of_both = |line: &str| rewritten(&modulated(&format!("  {line}\n")));
    assert!(of_both("Reflections Magnetic").is_ok() && of_both("Pawley_Only Nuclear").is_ok());
    assert!(
        of_both("Pawley_Only Magnetic")
            .unwrap_err()
            .contains("none of them")
    );
    let mixed = of_both("GENR x,y,z+1/2,t,-1\n  Reflections Nuclear");
    assert!(mixed.unwrap_err().contains("told apart"));
}

#[test]
fn components_of_waves_that_the_group_ties_move_together() {
    let text = with(FILE, "5.6 5.6 5.6 90 90 90", "5.0 5.0 6.0 90 90 90");
    let wave = "  GENR y,x,-z,t,1\n  GENR -x,-y,-z,-t,1\n  NKVECT 1 1\n  KVECT 0.21 0.21 0.0\n  \
                Q_COEFF 1\n  NHARM 1\n";
    let text = with(&text, "  Spgr F m -3 m\n", wave);
    for command in ["VARY KVECT", "VARY KX", "VARY KY"] {
        let file = ordered(&text, "", command);
        let made = rewritten(&file).unwrap();
        let told = format!("{:?}", made.notes);
        assert!(told.contains("ties to each other move together"), "{told}");
        let project = Project::of(&file);
        assert!(project.is_free("Salt/kx") && project.0["parameters"].get("Salt/ky").is_none());
    }
}

#[test]
fn a_background_has_as_many_coefficients_as_the_file_gives_it() {
    let terms = |count: usize| {
        let values: Vec<String> = (0..count).map(|i| format!("{}", 40 - i)).collect();
        let own = format!("Chebychev {}\n    {}", count - 1, values.join(" "));
        with(
            FILE,
            "Linear_Interpolation 2\n    10.0 100.0\n    60.0 90.0",
            &own,
        )
    };
    for count in [23, 24, 25, 30, 41] {
        let project = Project::of(&terms(count));
        for i in 0..count {
            let name = format!("pattern/background/{i}");
            project.is(&name, (40 - i as i32).into());
            assert!(project.is_free(&name), "{name}");
        }
    }
    let one = "Linear_Interpolation 1\n    30.0 80.0";
    let one = with(
        FILE,
        "Linear_Interpolation 2\n    10.0 100.0\n    60.0 90.0",
        one,
    );
    let project = Project::of(&one);
    project.is("pattern/background/0", 80.0);
    assert!(project.is_free("pattern/background/0"));
}

#[test]
fn a_wave_that_cannot_be_converted_is_refused() {
    let text = modulated("");
    for (old, new, word) in [
        ("Q_COEFF 1", "Q_COEFF 13", "from 0 to 12"),
        ("KVECT 0.0 0.0 0.31", "KVECT 0.1 0.0 0.31", "another wave"),
        ("  NKVECT 1 1\n", "", "one to three waves"),
        ("  NKVECT 1 1\n", "  NKVECT 4 1\n", "one to three waves"),
        (
            "  NKVECT 1 1\n",
            "  NKVECT 2 1\n",
            "one line KVECT for each",
        ),
        ("-x,-y,-z,-t,1", "-x,-y,-z,1", "without t"),
    ] {
        let told = rewritten(&with(&text, old, new)).unwrap_err();
        assert!(told.contains(word), "{told}");
    }
    let told = rewritten(&ordered(&text, "", "VARY KX2")).unwrap_err();
    assert!(told.contains("stand for all wave vectors"), "{told}");
    let told = rewritten(&ordered(FILE, "", "VARY KZ")).unwrap_err();
    assert!(told.contains("no such parameter"), "{told}");
}

#[test]
fn peaks_of_the_background_come_over_with_their_commands() {
    let round = "Peaks pvoigt 2\n    25 300 3 0.5\n    45 200 4 0.2\n  END_BACKGD";
    let round = with(FILE, "END_BACKGD", round);
    let project = Project::of(&ordered(
        &round,
        "VARY BCKPV_X_2 BCKPV_FWHM\nTIE BCKPV_FWHM\nLIMITS BCKPV_X_2 40 50",
        "",
    ));
    let peaks = project.0["background"]["peaks"].as_array().unwrap();
    assert_eq!(peaks[1]["position"].as_float(), Some(45.0));
    assert_eq!(peaks[1]["fwhm"].as_float(), Some(3.0));
    // Halves of the area: the heights are as 1/√π to √ln 2.
    let half = 1.0 / (1.0 + (std::f64::consts::PI * 2.0_f64.ln()).sqrt());
    project.is("pattern/background/eta1", half);
    let name = |own: &str| format!("pattern/background/{own}");
    assert!(project.is_free(&name("area1")) && project.is_free(&name("area2")));
    assert!(!project.is_free(&name("position1")) && !project.is_free(&name("eta1")));
    let place = project.entry(&name("position2"));
    assert_eq!(place["min"].as_float(), Some(40.0));
    let is_tied = |own: &str| project.entry(&name(own)).get("tie").is_some();
    assert!(is_tied("fwhm1") != is_tied("fwhm2"));

    let split = "Peaks split-pvoigt 1\n    25 300 3 6 0.5 0.1\n  END_BACKGD";
    let split = with(FILE, "END_BACKGD", split);
    let split = with(&split, "Ncycles 12", "Ncycles 12\n  Bck_Fixed T");
    let project = Project::of(&ordered(&split, "VARY BCKSPV_ETA_R", ""));
    project.is(&name("fwhm_right1"), 6.0);
    project.is(&name("eta_left1"), 0.5);
    assert!(project.is_free(&name("eta_right1")) && !project.is_free(&name("area1")));
}

#[test]
fn a_polynomial_background_becomes_terms_of_the_same_degree_when_refined() {
    let points = "Linear_Interpolation 2\n    10.0 100.0\n    60.0 90.0\n";
    let file = with(FILE, points, "Polynomial 2\n    100 10 5\n");
    let project = Project::of(&file);
    assert_eq!(project.0["model"]["background_terms"].as_integer(), Some(3));
    assert!(project.is_free("pattern/background/2"));
    let fixed = with(&file, "Ncycles 12", "Ncycles 12\n  Bck_Fixed T");
    assert!(rewritten(&fixed).unwrap_err().contains("fixed"));
}

#[test]
fn a_shape_of_the_instrument_is_folded_with_that_of_the_sample() {
    let variance = 1.0 / (8.0 * 2.0_f64.ln());
    let of = |own: &toml::Value, key: &str| own[key].as_float().unwrap();
    let shape = |file: &str| {
        let project = Project::of(file);
        let own = project.phase().get("shape").cloned();
        own.unwrap_or_else(|| project.0["instrument"]["shape"].clone())
    };
    let folded = |more: &str| with(FILE, "  ZERO 0.02", &format!("  ZERO 0.02\n{more}"));

    let left = "  IRF_SPV_Left 0.1 -0.1 0.2 0.3 0.001";
    let own = shape(&folded(left));
    assert_eq!(own["name"].as_str(), Some("thompson_cox_hastings"));
    let sides = &own["instrument"];
    assert!((of(&sides["left"], "V") + 0.1 * variance).abs() < 1e-12);
    assert_eq!(of(&sides["left"], "eta_slope"), 0.001);
    assert!((0.0..1e-9).contains(&of(&sides["right"], "W")));

    let split = "Split_pVoigt\n  SPV_Left 0.1 -0.1 0.12 0.2 0\n  SPV_Right 0.1 -0.1 0.09 0.4 0";
    let widths = "  IRF_UVW 0.1 -0.05 0.08\n  IRF_XY 0.05 0.07";
    let file = with(&folded(widths), "TCH_pVoigt", split);
    let file = file
        .lines()
        .filter(|line| !line.trim_start().starts_with("UVWXY"));
    let own = shape(&file.collect::<Vec<_>>().join("\n"));
    assert_eq!(own["name"].as_str(), Some("split_pseudo_voigt"));
    assert!((of(&own["instrument"], "W") - 0.08 * variance).abs() < 1e-12);
    // X goes with tan θ in the file, and with 1/cos θ in a project.
    assert_eq!(of(&own["instrument"], "X"), 0.07);

    let foreign = rewritten(&folded(widths)).unwrap_err();
    assert!(
        foreign.contains("does not go with this profile"),
        "{foreign}"
    );
}

/// `FILE` over times of flight.
fn timed(sample: &str) -> String {
    let text = with(FILE, "Powder CW", "Powder TOF");
    let text = with(&text, "TCH_pVoigt", "Jorgensen_VonDreele");
    let text = with(&text, "  LAMBDA 1.5 1.5 0.0\n  ZERO 0.02\n", "");
    let optics = "  D2TOF 2 5000 3 0\n  ALPHA 0 1.0\n  BETA 0.03 0.02\n  SIGMA 40 60 20\n  \
                  GAMMA 1 4 0\n  BANK_ANGLE 90";
    let text = with(&text, "  UVWXY 0.2 -0.1 0.1 0.03 0.05", optics);
    with(
        &text,
        "END_PHASE_Salt",
        &format!("  {sample}\nEND_PHASE_Salt"),
    )
}

/// The program too takes the region on the axis of each pattern.
#[test]
fn one_region_is_for_patterns_over_angles_and_times() {
    let timed = timed("");
    let (start, end) = ("PATTERN_One 1", "PHASE_Salt");
    let second = timed[timed.find(start).unwrap()..timed.find(end).unwrap()]
        .replace("_One", "_Two")
        .replace("Two 1", "Two 2");
    let text = with(
        FILE,
        "PHASE_Salt\n  Cell",
        &format!("{second}PHASE_Salt\n  Cell"),
    );
    let text = with(
        &text,
        "  Spgr F m -3 m\n",
        "  Spgr F m -3 m\n  Pawley_Region 20 45\n",
    );
    let made = rewritten(&text).unwrap();
    assert!(made.unsupported.is_empty(), "{:?}", made.unsupported);
    assert_eq!(made.data.len(), 2);
    assert_eq!(made.extraction[&1].region, Some([20.0, 45.0]));
}

#[test]
fn a_peak_over_times_has_two_sides() {
    let old = "ALPHA 0 1.0\n  BETA 0.03 0.02\n  SIGMA 40 60 20\n  GAMMA 1 4 0";
    let sides = "SPV_LEFT 40 200 100 0.3 0.1\n  SPV_RIGHT 60 400 300 0.6 -0.05";
    let text = with(&timed(""), "Jorgensen_VonDreele", "Split_pVoigt");
    let text = with(&text, old, sides);
    let commands = "VARY SPVL_W SPVR_W SPVR_ETAX";
    let project = Project::of(&ordered(&text, commands, ""));
    let bank = &project.0["instrument"]["time_of_flight"];
    assert_eq!(bank["pulse"].as_str(), Some("symmetric"));
    let own = &project.phase()["shape"];
    assert_eq!(own["name"].as_str(), Some("split_pseudo_voigt"));
    for (name, value) in [
        ("pattern/sigma2", variance(40.0)),
        ("pattern/sigma1", variance(200.0)),
        ("pattern/sigma0", variance(100.0)),
        ("Salt/wider_U", variance(20.0)),
        ("Salt/wider_V", variance(200.0)),
        ("Salt/wider_W", variance(200.0)),
        ("Salt/eta", 0.3),
        ("Salt/eta_slope", 0.1),
        ("Salt/eta_right", 0.6),
        ("Salt/eta_right_slope", -0.05),
    ] {
        project.is(name, value);
    }
    for (name, is_free) in [
        ("pattern/sigma0", true),
        ("Salt/wider_W", true),
        ("Salt/eta_right_slope", true),
        ("pattern/sigma2", false),
        ("Salt/eta", false),
    ] {
        assert_eq!(project.is_free(name), is_free, "{name}");
    }

    let of_bank = "  IRF_SIGMA 5 30 15 9\n  IRF_GAMMA 3 2 4\n  BANK_ANGLE 90";
    let project = Project::of(&with(&text, "  BANK_ANGLE 90", of_bank));
    let own = &project.phase()["shape"]["instrument"];
    let of = |key: &str| own[key].as_float();
    assert_eq!(
        ["sigma2", "sigma1", "sigma0", "gamma2", "gamma1", "gamma0"].map(of),
        [5.0, 30.0, 15.0, 3.0, 2.0, 4.0].map(Some)
    );
    let angles = with(&text, "  BANK_ANGLE 90", "  IRF_UVW 1 0 1\n  BANK_ANGLE 90");
    assert!(rewritten(&angles).unwrap_err().contains("for angles"));
}

#[test]
fn sizes_and_strains_by_direction_are_taken_over_times() {
    let of = |sample: &str| {
        let text = with(&timed(sample), "  Spgr F m -3 m\n", "  Spgr P m m m\n");
        Project::of(&with(&text, "5.6 5.6 5.6 90 90 90", "5.6 5.8 6.1 90 90 90"))
    };
    let both = "Aniso_SIZE Platelet Axis 0 0 1 0.5\n  \
                Aniso_STRAIN Quartic_Form Lorentz_Fract 0.4 2.0 1.0 1.5 1.0 0.5 0.7";
    let project = of(both);
    project.is("Salt/size_plate", 0.5);
    project.is("Salt/s400", 2.0);
    project.is("Salt/s004", 1.5);
    of("Aniso_SIZE Quadratic_Form 0.05 0.03 0.02").is("Salt/size_020", 0.03);
    let rules = of("Aniso_SIZE Condit_HKL 0 0 1 2 1 0.8 0 0 1 4 2 0.5");
    rules.is("Salt/size_rule1", 0.8);
    rules.is("Salt/size_rule2", 0.5);

    let forms = "Aniso_SIZE Quadratic_Form 0.05 0.03 0.02\n  Aniso_STRAIN Quartic_Form 2.0 1.0";
    let project = of(forms);
    project.is("Salt/size_020", 0.03);
    project.is("Salt/s400", 2.0);
    project.is("Salt/s040", 1.0);
}

#[test]
fn a_reflection_over_times_has_a_shift_and_widths_of_its_own() {
    let own = "SPECIAL_REFLECTIONS\n  2 0 0 3.0 10.0 6.0\n  END_SPECIAL_REFLECTIONS";
    let text = timed(own);
    let project = Project::of(&text);
    let square = 2.8f64.powi(2);
    let before = (40.0 * square + 60.0) * square + 20.0;
    let more = variance(((before / variance(1.0)).sqrt() + 10.0).powi(2)) - before;
    project.is("Salt/variance_2_0_0", more);
    project.is("Salt/lorentzian_2_0_0", 6.0);
    project.is("Salt/shift_2_0_0", 3.0);

    let plain = with(&text, "Jorgensen_VonDreele", "Jorgensen");
    let plain = with(&plain, "  GAMMA 1 4 0\n", "");
    let made = rewritten(&plain).unwrap();
    assert!(made.unsupported.is_empty(), "{:?}", made.unsupported);
    let is_told = |note: &braggfit::pcr::Issue| note.to_string().contains("no use for the widths");
    assert!(made.notes.iter().any(is_told), "{:?}", made.notes);
    Project::of(&plain).is("Salt/shift_2_0_0", 3.0);
}

#[test]
fn a_reflection_adds_to_the_eta_and_the_fwhm_of_its_profile() {
    let own = |lines: &str| {
        let lines = format!("  SPECIAL_REFLECTIONS\n{lines}\n  END_SPECIAL_REFLECTIONS\n");
        with(FILE, "END_PHASE_Salt", &(lines + "END_PHASE_Salt"))
    };
    let text = own("  2 0 0 0.1 0.2 0.05\n  2 2 0 0 -0.1 0");
    let text = with(&text, "TCH_pVoigt", "pVoigt");
    let text = with(
        &text,
        "UVWXY 0.2 -0.1 0.1 0.03 0.05",
        "UVW 0.2 -0.1 0.1\n  ETA0_X 0.4 0.0",
    );
    let project = Project::of(&ordered(
        &text,
        "",
        "VARY SGAU_1 SLOR_2\nLIMITS SLOR_2 -0.1 0.2",
    ));
    project.is("Salt/shift_2_0_0", 0.1);
    project.is("Salt/eta_2_0_0", 0.2);
    project.is("Salt/fwhm_2_0_0", 0.05);
    project.is("Salt/eta_2_2_0", -0.1);
    assert!(project.is_free("Salt/eta_2_0_0") && !project.is_free("Salt/fwhm_2_0_0"));
    assert!(project.is_free("Salt/fwhm_2_2_0") && !project.is_free("Salt/eta_2_2_0"));
    let limits = project.entry("Salt/fwhm_2_2_0");
    let end = |name: &str| limits.get(name).and_then(toml::Value::as_float);
    assert_eq!([end("min"), end("max")], [Some(-0.1), Some(0.2)]);

    let sides = own("  2 0 0 0.1 0.2 0.05 -0.1 0.03");
    let angles = with(&sides, "TCH_pVoigt", "Split_pVoigt");
    let widths = "SPV_LEFT 0.2 -0.1 0.1 0.15 0.0\n  SPV_RIGHT 0.3 -0.2 0.2 0.6 0.0";
    let angles = with(&angles, "UVWXY 0.2 -0.1 0.1 0.03 0.05", widths);
    let lines = "SPECIAL_REFLECTIONS\n  2 0 0 0.1 0.2 0.05 -0.1 0.03\n  END_SPECIAL_REFLECTIONS";
    let times = with(&timed(lines), "Jorgensen_VonDreele", "Split_pVoigt");
    let old = "ALPHA 0 1.0\n  BETA 0.03 0.02\n  SIGMA 40 60 20\n  GAMMA 1 4 0";
    let widths = "SPV_LEFT 40 200 100 0.3 0.1\n  SPV_RIGHT 60 400 300 0.6 -0.05";
    let times = with(&times, old, widths);
    for text in [angles, times] {
        let project = Project::of(&ordered(&text, "", "VARY SGAUR_1 SLOR_1"));
        for (name, value) in [
            ("shift", 0.1),
            ("eta", 0.2),
            ("fwhm", 0.05),
            ("eta_right", -0.1),
            ("fwhm_right", 0.03),
        ] {
            project.is(&format!("Salt/{name}_2_0_0"), value);
        }
        assert!(project.is_free("Salt/eta_right_2_0_0") && project.is_free("Salt/fwhm_2_0_0"));
        assert!(!project.is_free("Salt/eta_2_0_0"));
        let tie = "VARY SLOR_1\nTIE SLOR_1 SLORR_1";
        let project = Project::of(&ordered(&text, "", tie));
        let tied = project.entry("Salt/fwhm_right_2_0_0");
        assert!(tied.to_string().contains("fwhm_2_0_0"), "{tied}");
    }
}

#[test]
fn a_refined_gaussian_width_of_a_reflection_is_refined_as_its_square() {
    let own = "SPECIAL_REFLECTIONS\n  2 0 0 3.0 10.0 6.0\n  END_SPECIAL_REFLECTIONS";
    let text = ordered(&timed(own), "", "VARY SGAU_1\n  LIMITS SGAU_1 0.0 20.0");
    let project = Project::of(&text);
    assert!(project.is_free("Salt/variance_2_0_0"));
    let own = project.entry("Salt/variance_2_0_0");
    let end = |name: &str| own.get(name).and_then(toml::Value::as_float).unwrap();
    let width = (40.0 * 2.8f64.powi(4) + 60.0 * 2.8f64.powi(2) + 20.0).sqrt();
    let most = (width + 20.0 * variance(1.0).sqrt()).powi(2) - width.powi(2);
    assert!(end("min").abs() < 1.0e-6 && (end("max") - most).abs() < 1.0e-3 * most);
    let tied = text.replace("LIMITS SGAU_1 0.0 20.0", "TIE SGAU_1 SLOR_1");
    let told = &rewritten(&tied).unwrap().unsupported;
    assert!(
        told[0].to_string().contains("its square is refined"),
        "{told:?}"
    );
}

#[test]
fn a_gaussian_width_of_a_reflection_asks_for_a_lorentzian_sample() {
    let own = |sample: &str, width: &str| {
        let text = format!(
            "{sample}\n  SPECIAL_REFLECTIONS\n  2 0 0 0.0 {width} 6.0\n  END_SPECIAL_REFLECTIONS"
        );
        rewritten(&timed(&text)).unwrap().unsupported.len()
    };
    let of_strain =
        |share: &str| format!("Aniso_STRAIN Quartic_Form Lorentz_Fract {share} 2.0 1.0");
    let of_size = |share: &str| format!("Aniso_SIZE Platelet Gauss_Fract {share} Axis 0 0 1 8.0");
    assert_eq!(own(&of_strain("0.4"), "10.0"), 1);
    assert_eq!(own(&of_strain("0.4"), "0.0"), 0);
    assert_eq!(own(&of_strain("1.0"), "10.0"), 0);
    assert_eq!(own(&of_size("0.4"), "10.0"), 1);
    assert_eq!(own(&of_size("0.0"), "10.0"), 0);
}

#[test]
fn two_wavelengths_need_their_ratio() {
    let two = with(FILE, "LAMBDA 1.5 1.5 0.0", "LAMBDA 1.5 1.504");
    let said = rewritten(&two).unwrap_err();
    assert!(said.contains("the wavelengths is missing"), "{said}");
}

#[test]
fn the_ratio_of_two_wavelengths_is_refined() {
    let two = with(FILE, "LAMBDA 1.5 1.5 0.0", "LAMBDA 1.5 1.504 0.5");
    assert!(
        Project::of(&two).0["parameters"]
            .get("pattern/ratio2")
            .is_none()
    );
    let project = Project::of(&ordered(&two, "VARY RATIO ZERO", ""));
    project.is("pattern/ratio2", 0.5);
    for name in ["pattern/ratio2", "pattern/zero"] {
        assert_eq!(
            project.entry(name).get("refine"),
            Some(&true.into()),
            "{name}"
        );
    }

    let limited = ordered(&two, "VARY RATIO\nLIMITS RATIO 0.4 0.6", "");
    let entry = Project::of(&limited).entry("pattern/ratio2").clone();
    assert_eq!(entry.get("min").unwrap().as_float(), Some(0.4));
    assert_eq!(entry.get("max").unwrap().as_float(), Some(0.6));

    let tied = "VARY ZERO\nCONSTRAIN RATIO = -5.0 * ZERO + 0.3";
    let project = Project::of(&ordered(&two, tied, ""));
    let zero = project.entry("pattern/zero").get("value").unwrap();
    project.is("pattern/ratio2", 0.3 - 5.0 * zero.as_float().unwrap());
    let link = project.entry("pattern/ratio2").to_string();
    assert!(link.contains("pattern/zero"), "{link}");
    let gone = "VARY ZERO\nCONSTRAIN RATIO = -50.0 * ZERO + 0.3";
    let told = rewritten(&ordered(&two, gone, "")).unwrap_err();
    assert!(told.contains("no positive ratio"), "{told}");
    let told = rewritten(&ordered(FILE, "VARY RATIO", "")).unwrap_err();
    assert!(told.contains("no such parameter"), "{told}");
}

#[test]
fn a_factor_beyond_those_of_a_codeword_keeps_its_relation() {
    let two = with(FILE, "LAMBDA 1.5 1.5 0.0", "LAMBDA 1.5 1.504 0.5");
    let steep = "VARY ZERO\nCONSTRAIN RATIO = 50.0 * ZERO + 0.3\nLIMITS ZERO 0.01 0.03";
    let project = Project::of(&ordered(&two, steep, ""));
    project.is("pattern/ratio2", 1.3);
    let [free, tied] = ["pattern/ratio2", "pattern/zero"].map(|name| project.entry(name));
    assert_eq!(free.get("refine"), Some(&true.into()), "{free}");
    let by = tied.get("factor").and_then(toml::Value::as_float).unwrap();
    assert!((by - 0.02).abs() < 1e-12, "{tied}");
    let ends = ["min", "max"].map(|end| free.get(end).and_then(toml::Value::as_float).unwrap());
    assert!(
        (ends[0] - 0.8).abs() < 1e-9 && (ends[1] - 1.8).abs() < 1e-9,
        "{ends:?}"
    );
}

#[test]
fn a_last_number_without_use_is_left_out_over_times() {
    let text = with(&timed(""), "ALPHA 0 1.0", "ALPHA 0 1.0 0.5");
    let text = with(&text, "BETA 0.03 0.02", "BETA 0.03 0.02 0.1");
    let text = with(&text, "SIGMA 40 60 20", "SIGMA 40 60 20 90");
    let project = Project::of(&text);
    for name in ["sigma_times_d", "alphaQ", "betaQ"] {
        project.is(&format!("pattern/{name}"), 0.0);
    }
    assert_eq!(rewritten(&text).unwrap().notes.len(), 3);
}

#[test]
fn without_a_lorentzian_part_a_size_over_times_does_nothing() {
    let text = with(&timed("ISO_SIZE 500"), "Jorgensen_VonDreele", "Jorgensen");
    let project = Project::of(&with(&text, "  GAMMA 1 4 0\n", ""));
    project.is("pattern/sigma2", 40.0);
    project.is("pattern/gamma2", 0.0);
}

#[test]
fn a_size_or_strain_over_times_is_a_width_in_microseconds() {
    let of_size = 5000.0 * std::f64::consts::FRAC_2_PI;
    let of_strain = 5000.0 * 1.0e-4 * (2.0 * 2.0_f64.ln()).sqrt();
    let both = "ISO_SIZE 500 GAUSS_FRACT 0.25\n  ISO_STRAIN 20 LORENTZ_FRACT 0.4";
    let project = Project::of(&timed(both));
    project.is("Salt/gamma2", 0.75 * of_size / 500.0);
    let square = (0.25 * of_size / 500.0).powi(2);
    project.is("Salt/sigma2", variance(square));
    project.is("Salt/gamma1", 0.4 * of_strain * 20.0);
    let square = (0.6 * of_strain * 20.0).powi(2);
    project.is("Salt/sigma1", variance(square));

    let commands = "VARY ISO_SIZE\nLIMITS ISO_SIZE 0 1000";
    let project = Project::of(&ordered(&timed("ISO_SIZE 500"), "", commands));
    let entry = project.entry("Salt/gamma2");
    assert!(project.is_free("Salt/gamma2"));
    for (end, size) in [("min", 1000.0), ("max", 1.0)] {
        let own = entry[end].as_float().unwrap();
        assert!((own - of_size / size).abs() < 1.0e-6 * own, "{own}");
    }
}

const CELL: &str = "  Cell 5.6 5.6 5.6 90 90 90\n  Spgr F m -3 m\n";

/// A phase with this group.
fn magnetic(group: &str) -> String {
    with(FILE, CELL, &format!("  Cell 5 6 7 90 97 90\n{group}\n"))
}

fn operations(text: &str) -> Vec<String> {
    let project = Project::of(text);
    let own = project.phase()["magnetic"]["operations"].as_array();
    let texts = own.unwrap().iter().filter_map(|own| own.as_str());
    let mut texts: Vec<String> = texts.map(str::to_owned).collect();
    texts.sort();
    texts
}

#[test]
fn a_magnetic_group_is_read_by_its_symbol_or_its_operators() {
    let own = [
        "-x,-y,-z,-1",
        "-x,y+1/2,-z+1/2,-1",
        "x,-y+1/2,z+1/2,1",
        "x,y,z,1",
    ];
    for group in [
        "SHUB P2_1'/c",
        "GENLIST -x,y+1/2,-z+1/2,-1;-x,-y,-z,-1",
        "GENR -x,y+1/2,-z+1/2,-1\nGENR -x,-y,-z,-1",
        "NKVECT 0\nSYMM -x,y+1/2,-z+1/2,-1\nSYMM x,-y+1/2,z+1/2",
    ] {
        let file = magnetic(group);
        assert_eq!(operations(&file), own, "{group}");
        let project = Project::of(&file);
        let phase = project.phase();
        assert_eq!(phase["magnetic"]["nuclear"].as_bool(), Some(true));
        assert_eq!(phase["symmetry"].as_array().unwrap().len(), 4);
    }
}

#[test]
fn a_magnetic_group_is_read_by_its_other_names() {
    let mut cases: Vec<(String, &str)> = [
        ("14.80", "P_a2_1/c"),
        ("P2_1/c.1'_a[P2_1/c]", "P_a2_1/c"),
        ("P2_1/c.1'", "P2_1/c1'"),
        // The axis that goes with time reversal becomes a screw axis along the doubled b.
        ("P_2b2'", "P_b2_1"),
        ("P_2b2'/m", "P_b2_1/m"),
        ("P_2c3_1", "P_c3_2"),
        ("P_C4mm", "P_C4mm"),
        ("P_P4mm", "P_C4mm"),
    ]
    .map(|(name, own)| (name.to_owned(), own))
    .to_vec();
    cases.push(("P 2_1/c.1'_a[P2_1/c]".to_owned(), "P_a2_1/c"));
    for (name, own) in cases {
        let lines = |group: &str| magnetic(&format!("SHUB {group}\nReflections All"));
        let (by_name, known) = (Project::of(&lines(&name)), Project::of(&lines(own)));
        assert_eq!(
            by_name.phase().get("magnetic"),
            known.phase().get("magnetic"),
            "{name}"
        );
        assert_eq!(
            by_name.phase()["symmetry"],
            known.phase()["symmetry"],
            "{name}"
        );
        let notes = rewritten(&lines(&name)).unwrap().notes;
        let is_told = notes
            .iter()
            .any(|note| note.to_string().contains("standard axes"));
        assert_eq!(is_told, name != own, "{name}");
    }
}

/// `a` of the file along the standard `c`, `b` along `a` and `c` along `b`.
#[test]
fn the_axes_of_a_magnetic_group_are_those_of_the_file_by_the_standard_ones() {
    let file = "SHUB P2_1'/c :: c,a,b;0,0,0";
    let own = operations(&magnetic(file));
    assert!(own.contains(&"-x+1/2,-y,z+1/2,-1".to_owned()), "{own:?}");
    // The centre of the standard cell is a quarter of its a, the b of the file, away.
    let moved = operations(&magnetic("SHUB P2_1'/c :: c,a,b;1/4,0,0"));
    assert!(moved.contains(&"-x,-y+1/2,-z,-1".to_owned()), "{moved:?}");
}

#[test]
fn the_reflections_of_a_group_are_nuclear_or_magnetic_or_both() {
    let nuclear = |lines: &str| {
        let project = Project::of(&magnetic(lines));
        let own = project.phase().get("magnetic");
        own.map(|own| own["nuclear"].as_bool().unwrap())
    };
    let kinds = ["Auto", "All", "Nuclear", "Magnetic"];
    for (group, given) in [
        ("SHUB P2_1'/c", [Some(true), Some(true), None, Some(false)]),
        ("SHUB P_a2_1/c", [Some(true), Some(true), None, Some(false)]),
        ("SHUB P2_1/c", [None, Some(true), None, Some(false)]),
        ("Spgr P 21/c", [None, Some(true), None, Some(false)]),
    ] {
        for (kind, own) in kinds.iter().zip(given) {
            let lines = format!("{group}\nReflections {kind}");
            assert_eq!(nuclear(&lines), own, "{lines}");
        }
        assert_eq!(nuclear(group), given[0], "{group}");
    }
    for kind in ["Auto", "All", "Nuclear"] {
        let lines = format!("SHUB P2_1/c1'\nReflections {kind}");
        assert_eq!(nuclear(&lines), None, "{lines}");
    }
}

#[test]
fn either_part_of_a_magnetic_group_can_be_extracted_alone() {
    for (kind, part) in [("Magnetic", "magnetic"), ("Nuclear", "main")] {
        let file = magnetic(&format!("SHUB P_a2_1/c\nPawley_Only {kind}"));
        let project = Project::of(&file);
        let own = &project.phase()["extraction"]["only"];
        assert_eq!(own.as_str(), Some(part));
    }
}

#[test]
fn a_magnetic_group_that_cannot_be_converted_is_refused() {
    for (group, word) in [
        ("SHUB P_2s2_1/c", "Genr"),
        ("SHUB P_2amm'2", "Genr"),
        ("SHUB I_Pa-3d", "Genr"),
        ("SHUB 14.90", "Genr"),
        ("SHUB P2_1'/c :: a,b", "axes and an origin"),
        ("SHUB P2_1/c1'\nReflections Magnetic", "time reversal"),
        ("SHUB P2_1'/c\nReflections Some", "Auto, All"),
        ("GENR x,y+1/3,-z,-1,1", "x,y,z and 1 or -1"),
        ("SHUB P2_1/c\nPawley_Only Magnetic", "none of them"),
    ] {
        let issue = rewritten(&magnetic(group)).unwrap_err();
        assert!(issue.contains(word), "{group}: {issue}");
    }
    let file = magnetic("SHUB P2_1'/c\nReflections Magnetic");
    let rays = with(&file, "Patt_Type Neutrons", "Patt_Type X-rays");
    let issue = rewritten(&rays).unwrap_err();
    assert!(issue.contains("for neutrons"), "{issue}");
}

#[test]
fn a_size_of_the_satellites_takes_its_place_among_the_rules() {
    let of = |rules: &str| {
        let line = format!("  Aniso_SIZE Condit_HKL {rules}\n");
        ordered(&modulated(&line), "", "VARY SIZ1")
    };
    let places = |rules: &str| {
        let project = Project::of(&of(rules));
        let extra = project.phase()["size"]["extra"].as_array().unwrap();
        let place = extra.iter().position(|own| own.as_str().is_some());
        (place, extra.len(), project)
    };
    let (place, count, project) = places("SATEL 20.0 00L 5.0");
    assert_eq!((place, count), (Some(0), 2));
    project.is("Salt/size_rule1", 20.0);
    project.is("Salt/size_rule2", 5.0);
    assert!(project.is_free("Salt/size_rule1") && !project.is_free("Salt/size_rule2"));
    let (place, count, _) = places("00L 5.0 SATEL 20.0");
    assert_eq!((place, count), (Some(1), 2));
    let (place, count, project) = places("Gauss_Fract 0.4 SATEL 20.0");
    assert_eq!((place, count), (Some(0), 1));
    // The share is one of the widths at half height, ours one of the breadths.
    let (lorentzian, gaussian) = (0.6 * PI / 2.0, 0.4 * (PI / (4.0 * LN_2)).sqrt());
    project.is("Salt/size_mixing", lorentzian / (lorentzian + gaussian));
    let refused = rewritten(&of("HK0 5.0 SATEL 20.0")).err().unwrap();
    assert!(refused.contains("behind that of a plane"), "{refused}");
}
