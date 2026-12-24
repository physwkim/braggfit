//! Pawley refinements that a crystal file asks for.

use hrpd_pcr::{Conversion, Input, Options, Pcr, Rewritten, asks_for_pawley, convert_with};
use hrpd_pcr::{asks_for_search, rewrite_pawley};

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
fn a_size_and_a_strain_become_widths() {
    let own = "  ISO_SIZE 500\n  ISO_STRAIN 10 LORENTZ_FRACT 1.0\nEND_PHASE_Salt";
    let text = with(FILE, "END_PHASE_Salt", own);
    let project = Project::of(&ordered(&text, "", "VARY ISO_SIZE"));
    let degree = 180.0 / std::f64::consts::PI;
    project.is("pattern/X", 0.05 + degree * 1.5 / 500.0);
    project.is(
        "pattern/Y",
        0.03 + degree * 1.0e-3 * (8.0 * 2.0_f64.ln()).sqrt(),
    );
    assert!(project.is_free("pattern/X") && !project.is_free("pattern/Y"));
    let twice = rewritten(&ordered(&text, "VARY Y", "VARY ISO_SIZE")).unwrap();
    assert_eq!(twice.unsupported.len(), 1);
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
        ("  Ncycles 12\n", "  Bck_Min 5\n", "least background"),
        ("  Ncycles 12\n", "  Unheard_Of 5\n", "not known"),
        ("  ZERO 0.02\n", "  Unheard_Of 5\n", "not known"),
    ] {
        let made = rewritten(&with(FILE, old, new)).unwrap();
        let told = made.unsupported.iter().map(ToString::to_string);
        let told: Vec<String> = told.collect();
        assert!(told.len() == 1 && told[0].contains(word), "{told:?}");
    }
    let tied = "CONSTRAIN Y = 2 * X\nLIMITS Y 0.0 0.5";
    let made = rewritten(&ordered(FILE, tied, "")).unwrap();
    assert_eq!(made.unsupported.len(), 1);
}
