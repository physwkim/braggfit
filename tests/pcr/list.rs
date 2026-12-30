//! Control files of integrated intensities.

use std::f64::consts::PI;

use braggfit::io::{Intensities, IntensityFormat};
use braggfit::pcr::{Conversion, Input, Options, Pcr, convert_with};

const CRYSTAL: &str = include_str!("data/list.pcr");
const TWINNED: &str = "Made up\n(3i4,2f8.1,i4)\n 1.5000 0 1\n   \
                       1   0   0   -90.0     3.0   1\n   \
                       0   1   0    90.0     3.0   2\n   \
                       0   0   2   120.0     4.0   1\n";
const POWDER: &str = "Made up\n(3i4,2f8.1,i4)\n 1.5000 0 2\n   \
                      1   0   0    90.0     3.0   1\n   \
                      0   0   2   120.0     4.0   1\n";

fn with(text: &str, old: &str, new: &str) -> String {
    assert_eq!(text.matches(old).count(), 1, "{old}");
    text.replace(old, new)
}

fn convert(text: &str, list: Option<&str>, drop_unsupported: bool) -> Result<Conversion, String> {
    let pcr = Pcr::parse(text).unwrap().pcr;
    let input = Input {
        list: list.map(str::to_owned),
        ..Input::default()
    };
    let options = Options {
        drop_unsupported,
        ..Options::default()
    };
    convert_with(&pcr, &[input], &options)
        .map_err(|issues| issues.iter().map(|issue| format!("{issue}\n")).collect())
}

fn project(text: &str, list: &str) -> toml::Table {
    let conversion = convert(text, Some(list), false).unwrap_or_else(|reasons| panic!("{reasons}"));
    conversion.files[0].1.parse().unwrap()
}

fn refusal(text: &str, list: &str) -> String {
    match convert(text, Some(list), false) {
        Ok(_) => panic!("converted"),
        Err(reasons) => reasons,
    }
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
    assert!((a - b).abs() <= 1.0e-9 * b.abs(), "{a} for {b}");
}

#[test]
fn a_list_is_read_and_written() {
    let pcr = Pcr::parse(CRYSTAL).unwrap().pcr;
    let again = Pcr::parse(&pcr.to_string()).unwrap().pcr;
    assert_eq!(again.to_string(), pcr.to_string());
    let weights = again.patterns[0].weights.as_ref().unwrap();
    assert!(weights.item.contains("0.05"));
}

#[test]
fn special_reflections_of_a_list_are_noted() {
    let text = with(
        CRYSTAL,
        "    1      0      0      0\n",
        "    1      1      0      0\n",
    );
    let special = " 1 0 0 0 0.1 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0\n!  2Th1/TOF1";
    let text = with(&text, "!  2Th1/TOF1", special);
    let conversion = convert(&text, Some(TWINNED), false).unwrap();
    let mut notes = conversion.notes.iter().map(|note| note.to_string());
    assert!(notes.any(|note| note.contains("Nsp_Ref")));
    let plain = convert(CRYSTAL, Some(TWINNED), false).unwrap();
    assert_eq!(conversion.files, plain.files);
}

#[test]
fn a_twinned_crystal_has_a_scale_for_each_domain() {
    let p = project(CRYSTAL, TWINNED);
    near(value(&p, "Oxide/scale"), 0.03);
    near(value(&p, "Oxide/scale2"), 0.01);
    near(value(&p, "Oxide/extinction"), 0.005);
    near(value(&p, "pattern/half_wavelength"), 0.002);
    for name in [
        "Oxide/scale",
        "Oxide/scale2",
        "Oxide/extinction",
        "pattern/half_wavelength",
        "Oxide/Ni/uiso",
    ] {
        assert!(is_free(&p, name), "{name}");
    }
    let data = &p["data"];
    assert_eq!(data["weighting"]["shelx"]["a"].as_float(), Some(0.05));
    assert_eq!(data["weighting"]["shelx"]["b"].as_float(), Some(0.3));
    let list = &data["intensities"];
    assert_eq!(list["format"].as_str(), Some("fullprof"));
    assert_eq!(list["min_over_sigma"].as_float(), Some(3.0));
    assert_eq!(list["half_wavelength"].as_bool(), Some(true));
    assert_eq!(list["domain_scales"].as_bool(), Some(true));
}

#[test]
fn a_scale_of_a_domain_is_tied_or_fixed_by_its_codeword() {
    let codes = |second: &str| {
        let line = format!("       31.00       {second} ");
        with(CRYSTAL, "       31.00       41.00 ", &line)
    };
    let p = project(&codes("30.50"), TWINNED);
    let own = &p["parameters"]["Oxide/scale2"];
    assert!(is_free(&p, "Oxide/scale") && own.get("tie").is_some());
    near(own["factor"].as_float().unwrap(), 0.5);

    let p = project(&codes(" 0.00"), TWINNED);
    assert!(is_free(&p, "Oxide/scale") && !is_free(&p, "Oxide/scale2"));
    near(value(&p, "Oxide/scale2"), 0.01);

    let none = with(CRYSTAL, "   3.000       1.000 ", "   3.000      -1.000 ");
    let refused = refusal(&none, TWINNED);
    assert!(refused.contains("above zero"), "{refused}");
}

const SCALES: &str = "   3.000       1.000       0.000       0.000       0.000       0.000
       31.00       41.00        0.00        0.00        0.00        0.00
";

fn of_domains(count: usize) -> String {
    let lines = (1..=count).map(|i| format!("{:4}{:4}{:4}{:8.1}{:8.1}{i:4}\n", 1, 0, 0, 90.0, 3.0));
    format!(
        "Made up\n(3i4,2f8.1,i4)\n 1.5000 0 1\n{}",
        lines.collect::<String>()
    )
}

#[test]
fn more_than_six_scales_take_further_lines() {
    let eight = "1 2 3 4 5 6 8\n11 21 31 41 51 61\n7 12\n71 81\n";
    let codes = [
        (" 11.00", "  0.00"),
        (" 21.00", "  0.00"),
        ("61.00", " 0.00"),
    ];
    let bare = codes
        .iter()
        .fold(CRYSTAL.to_owned(), |t, (old, new)| with(&t, old, new));
    let text = with(&bare, SCALES, eight);
    let text = with(&text, "       6    !Number", "       8    !Number");
    let text = with(&text, "      51.00       0.00", "       0.00       0.00");
    let written = Pcr::parse(&text).unwrap().pcr.to_string();
    for text in [text, written] {
        let p = project(&text, &of_domains(8));
        near(value(&p, "Oxide/scale7"), 0.07);
        near(value(&p, "Oxide/scale8"), 0.12);
        assert!(is_free(&p, "Oxide/scale") && is_free(&p, "Oxide/scale8"));
    }
    let refused = refusal(CRYSTAL, &of_domains(8));
    assert!(refused.contains("8 domains"), "{refused}");
}

#[test]
fn the_share_of_the_last_domain_is_the_rest() {
    let head = "0.0000    1      0      0      0\n";
    let shares = |codes: &str| {
        let text = with(CRYSTAL, head, "0.0000    1      0      0      3\n");
        let text = with(&text, "       6    !Number", "       7    !Number");
        with(&text, SCALES, &format!("2 0.2 0.3 0.9\n{codes}\n"))
    };
    let all = shares("31 41 71");
    let written = Pcr::parse(&all).unwrap().pcr.to_string();
    for text in [all, written] {
        let p = project(&text, &of_domains(3));
        near(value(&p, "Oxide/twin2"), 0.3);
        near(value(&p, "Oxide/twin3"), 0.5);
        for name in ["Oxide/scale", "Oxide/twin2", "Oxide/twin3"] {
            assert!(is_free(&p, name), "{name}");
        }
    }
    let p = project(&shares("31 0 41"), &of_domains(3));
    assert_ne!(is_free(&p, "Oxide/twin2"), is_free(&p, "Oxide/twin3"));
    let is_tied = |name: &str| p["parameters"][name].get("tie").is_some();
    assert!(is_tied("Oxide/twin2") || is_tied("Oxide/twin3"));
    let p = project(&shares("31 41 0"), &of_domains(3));
    assert!(!is_free(&p, "Oxide/twin2") && is_free(&p, "Oxide/twin3"));
    let refused = refusal(&shares("31 0 0"), TWINNED);
    assert!(refused.contains("N_Domains"), "{refused}");
}

#[test]
fn shares_of_many_domains_take_further_lines() {
    // Six numbers a line, and a seventh rather than one alone, as FullProf writes them.
    let layouts = [
        (6, "2 .1 .1 .1 .1 .1 .5\n31 41 0 0 0 0\n"),
        (7, "2 .1 .1 .1 .1 .1\n31 41 0 0 0 0\n.2 .3\n71\n"),
        (
            12,
            "2 .1 .1 .1 .1 .1\n31 41 0 0 0 0\n.2 .05 .05 .05 .05 .05 .05\n71 0 0 0 0 0\n",
        ),
    ];
    for (count, own) in layouts {
        let head = "0.0000    1      0      0      0\n";
        let text = with(
            CRYSTAL,
            head,
            &format!("0.0000    1      0      0      {count}\n"),
        );
        let text = with(&text, "       6    !Number", "       7    !Number");
        let text = with(&text, SCALES, own);
        let written = Pcr::parse(&text).unwrap().pcr.to_string();
        for text in [text, written] {
            let p = project(&text, &of_domains(count));
            near(value(&p, "Oxide/twin5"), 0.1);
            let last = if count == 12 {
                0.05
            } else {
                0.5 - 0.2 * f64::from(count > 6)
            };
            near(value(&p, &format!("Oxide/twin{count}")), last);
            assert!(is_free(&p, "Oxide/scale"), "{count}");
        }
    }
}

#[test]
fn shares_beside_scales_become_scales() {
    let head = "0.0000    1      0      0      0\n";
    let film = |codes: &str| {
        two_phases(0, |second| {
            let second = with(second, head, "0.0000    1      0      0      2\n");
            let scales = SCALES.replace("31.00       41.00", "71.00       81.00");
            with(&second, &scales, &format!("4 0.25 0.75\n{codes}\n"))
        })
    };
    let more = "   1   1   0    90.0     3.0   1   2\n   0   0   0     0.0";
    let list = MIXED.replace("   0   0   0     0.0", more);
    let conversion = convert(&film("71 81"), Some(&list), false).unwrap();
    let p: toml::Table = conversion.files[0].1.parse().unwrap();
    let intensities = &p["data"]["intensities"];
    assert_eq!(intensities["domain_scales"].as_bool(), Some(true));
    let unit = value(&p, "Oxide/scale") / 3.0;
    near(value(&p, "Film/scale"), unit);
    near(value(&p, "Film/scale2"), 3.0 * unit);
    assert!(is_free(&p, "Film/scale") && is_free(&p, "Film/scale2"));
    // With the shares held, one scale follows the other.
    let conversion = convert(&film("71 0"), Some(&list), false).unwrap();
    let p: toml::Table = conversion.files[0].1.parse().unwrap();
    near(value(&p, "Film/scale2"), 3.0 * unit);
    assert_ne!(is_free(&p, "Film/scale"), is_free(&p, "Film/scale2"));
}

#[test]
fn powder_lines_have_half_the_factor_and_no_extinction() {
    let row = "   1   0   1   0   0   0   0   0   3   0   0   0   0 ";
    let thinned = with(
        CRYSTAL,
        row,
        &row.replace("   0   0   0   0 ", "   0   0   0   3 "),
    );
    let made = convert(&thinned, Some(POWDER), false).unwrap_or_else(|r| panic!("{r}"));
    for item in ["Ste", "x-Lambda/2", "Ext1"] {
        assert!(made.notes.iter().any(|n| n.item == item), "{item}");
    }
    let p: toml::Table = made.files[0].1.parse().unwrap();
    assert!(p["parameters"].get("pattern/half_wavelength").is_none());
    assert!(p["parameters"].get("Oxide/extinction").is_none());
    let plain = with(CRYSTAL, "  0.500      0.000", "  0.000      0.000");
    let plain = with(&plain, "      51.00       0.00", "       0.00       0.00");
    let plain = with(&plain, "     0.00200 ", "     0.00000 ");
    let plain = with(&plain, "       61.00 ", "        0.00 ");
    let p = project(&plain, POWDER);
    near(value(&p, "Oxide/scale"), 0.015);
    assert!(p["parameters"].get("Oxide/twin2").is_none());

    let tube = with(&plain, "\n   1   0   1   0 ", "\n   0   0   1   0 ");
    let tube = with(&tube, "0.0000    1      0", "0.0000    0      0");
    let scale = |line: &str| {
        let list = with(POWDER, " 1.5000 0 2\n", &format!(" 1.5000 0 2\n {line}\n"));
        let conversion = convert(&tube, Some(&list), false).unwrap_or_else(|r| panic!("{r}"));
        let project = conversion.files[0].1.parse().unwrap();
        let is_told = conversion.notes.iter().any(|n| n.reason.contains("Cthm"));
        (value(&project, "Oxide/scale"), is_told)
    };
    let (tube, is_told) = scale("0.6 0.0");
    assert!(!is_told);
    let (synchrotron, is_told) = scale("0.6 0.25");
    assert!(is_told);
    assert!(!scale("1.0 0.25").1);
    near(tube, 1.6 * synchrotron);
}

#[test]
fn a_partial_structure_factor() {
    let p = project(
        &with(CRYSTAL, "1.0   0   4   0", "1.0   0  -4   0"),
        TWINNED,
    );
    let list = &p["data"]["intensities"];
    assert_eq!(list["partial"].as_float(), Some(10.0));
}

/// The program corrects nothing for these two models.
#[test]
fn a_model_of_becker_and_coppens_is_left_off() {
    let text = with(CRYSTAL, "       1\n      51.00", "       2\n      51.00");
    let done = convert(&text, Some(TWINNED), false).unwrap();
    let mut notes = done.notes.iter().filter(|n| n.item == "Ext-Model");
    assert!(notes.any(|n| n.reason.contains("becker_coppens")));
    let own = project(&text, TWINNED);
    assert!(
        !own["phase"][0]
            .as_table()
            .unwrap()
            .contains_key("extinction")
    );
}

/// The program only reads the coordinate across the layer in Å there.
#[test]
fn a_layer_with_a_list_scatters_as_a_crystal() {
    let block = "\nOxide\nCOMMANDS\nLAYER_C 2\nEND_COMMANDS\n";
    let text = with(CRYSTAL, "\nOxide\n", block);
    let text = with(
        &text,
        "0.50000  0.00000  0.00000  0.50000",
        "0.50000  0.00000  2.60000  0.50000",
    );
    let done = convert(&text, Some(TWINNED), false).unwrap();
    assert!(
        done.notes
            .iter()
            .any(|n| n.reason.contains("leaves no reflection out"))
    );
    assert!(!done.files[0].1.contains("turbostratic"));
    let cif = &done.files.iter().find(|f| f.0.ends_with(".cif")).unwrap().1;
    let atom = cif.lines().find(|l| l.starts_with("O ")).unwrap();
    assert!(atom.contains(" 0.5 0.0 0.5 "), "{atom}");
}

#[test]
fn what_a_list_cannot_say_is_refused_by_name() {
    let missing = convert(CRYSTAL, None, false).err().unwrap();
    assert!(missing.contains("is missing"), "{missing}");
    let broken = refusal(CRYSTAL, "Made up\n(3i4,2f8.1,i4)\n");
    assert!(broken.contains("the list of intensities"), "{broken}");
    let countless = format!("Made up\n(3i4,2f8.1,i4)\n 1.5000 0 1\n {}\n", u64::MAX);
    let broken = refusal(CRYSTAL, &countless);
    assert!(broken.contains("the list of intensities"), "{broken}");
    for (old, new, item) in [
        ("1.0   0   4   0", "1.0   0   0   0", "Irf"),
        ("  3.0000  0.0000    1 ", "  3.0000  0.0000    2 ", "Jtyp"),
    ] {
        let text = with(CRYSTAL, old, new);
        match convert(&text, Some(TWINNED), false) {
            Err(reasons) => assert!(reasons.contains(item), "{reasons}"),
            Ok(_) => panic!("{item}"),
        }
    }
    let heavier = with(CRYSTAL, "  1.0000  3.0000", "  2.0000  3.0000");
    let done = convert(&heavier, Some(TWINNED), false).unwrap();
    assert!(done.notes.iter().any(|n| n.item == "RMua"));
    assert!(!done.files[0].1.contains("weights ="));

    let held = with(
        &heavier,
        "   2   0   0 0.0 0.0 1.0",
        "   2   1   0 0.0 0.0 1.0",
    );
    let end = "       61.00        0.00        0.00        0.00        0.00\n";
    let restraint = "! Soft distance constraints:\n\
                     Ni   O      1  0.00000  0.00000  0.00000  2.0500  0.00200\n";
    let held = with(&held, end, &format!("{end}{restraint}"));
    let done = convert(&held, Some(TWINNED), false).unwrap_or_else(|r| panic!("{r}"));
    let p: toml::Table = done.files[0].1.parse().unwrap();
    let own = &p["data"]["intensities"]["weights"];
    assert_eq!(*own, toml::Value::Table("Oxide = 2.0".parse().unwrap()));
    assert!(done.notes.iter().any(|n| n.to_string().contains("by χ²")));
}

const LIMITED: [(&str, &str); 4] = [
    (
        "0.50000  0.00000  0.00000  0.50000   0.12500",
        "0.50000  0.12000  0.30000  0.50000   0.50000",
    ),
    (
        "0.00     0.00     0.00    21.00     0.00",
        "0.00    71.00     0.00    21.00     0.00",
    ),
    ("       6    !Number", "       7    !Number"),
    (
        "!  2Th1",
        "! Limits\n   7   0.0   1.0   0.0   1   Y_O\n!  2Th1",
    ),
];

/// With a coordinate that is searched between limits, and one at rest.
fn searching(kind: &str, settings: &str) -> String {
    let old = "   0   0   1   0   0   0   0\nWGHT";
    let new = format!("   0   1   {kind}   0   0   0   0\nWGHT");
    let text = with(CRYSTAL, old, &new);
    let text = (LIMITED.iter()).fold(text, |text, (old, new)| with(&text, old, new));
    with(&text, "!  2Th1", &format!("{settings}!  2Th1"))
}

const ANNEALING: &str = "6.0 0.9 0.0003 60 0 0 12345\n40 1 10 1 0\n0 0\n";

#[test]
fn an_annealing_keeps_its_limits_and_settings() {
    let p = project(&searching("3", ANNEALING), TWINNED);
    let expected = "fixed = [\"Oxide/O/z\"]\nperiodic = [\"Oxide/O/y\"]\n\
                    options = { cooling = 0.9, cycles = 40, seed = 12345 }\n\
                    overlap = { equal = true }";
    assert_eq!(p["search"], toml::Value::Table(expected.parse().unwrap()));
    let y = &p["parameters"]["Oxide/O/y"];
    assert_eq!(
        (y["min"].as_float(), y["max"].as_float()),
        (Some(0.0), Some(1.0))
    );

    // With a lowest acceptance below 0 the cost is χ².
    let p = project(
        &searching("3", &with(ANNEALING, "0.0003", "-0.0003")),
        TWINNED,
    );
    assert!(p["search"].get("overlap").is_none());

    // A profile is compared as sums over the reflections of the list.
    let text = with(
        &searching("3", ANNEALING),
        "   0   0   1   0   1   0   4   0",
        "  -1   0   1   0   1   0   4   0",
    );
    let missing = convert(&text, Some(TWINNED), false).unwrap_err();
    assert!(
        missing.contains("points of the profile is missing"),
        "{missing}"
    );
    let made = " 1 0 0\n 1 9 1 2 50.0 4.0 48.0 30.0\n 0.5 1.5\n";
    let input = Input {
        list: Some(TWINNED.into()),
        points: Some(made.into()),
        ..Input::default()
    };
    let pcr = Pcr::parse(&text).unwrap().pcr;
    let files = convert_with(&pcr, &[input], &Options::default())
        .unwrap()
        .files;
    let p: toml::Table = files[0].1.parse().unwrap();
    assert_eq!(p["search"]["points"].as_str(), Some("points.spr"));
    assert_eq!(p["search"]["intensities"].as_str(), Some("list.int"));
    let file = files.iter().find(|(name, _)| name == "points.spr");
    assert_eq!(file.unwrap().1, made);

    // The search takes no list of a powder unless it is named.
    let p = project(&searching("3", ANNEALING), POWDER);
    assert_eq!(p["search"]["intensities"].as_str(), Some("list.int"));
}

#[test]
fn random_trials_become_an_annealing() {
    let text = searching("2", "!Nconfg Nsolu Num_Ref Nscalef\n   500   1   10   0\n");
    let conversion = convert(&text, Some(TWINNED), false).unwrap_or_else(|r| panic!("{r}"));
    let p: toml::Table = conversion.files[0].1.parse().unwrap();
    assert!(p["search"].get("options").is_none());
    let note = conversion.notes.iter().find(|note| note.item == "Cry");
    assert!(note.unwrap().to_string().contains("random trials"));
}

#[test]
fn a_random_search_keeps_its_restrained_sums_for_the_refinement() {
    let settings = "   500   1   10   0\nBound 2 0.0 0.01\n1.0 6 -0.5 7\n";
    let text = with(
        &searching("2", settings),
        "   0   0   1   0   1   0   4   0   0",
        "   0   0   1   0   1   0   4   0   1",
    );
    let conversion = convert(&text, Some(TWINNED), false).unwrap_or_else(|r| panic!("{r}"));
    let p: toml::Table = conversion.files[0].1.parse().unwrap();
    assert!(p.contains_key("search"));
    assert_eq!(p["restraint"].as_array().unwrap().len(), 1);
    let notes: Vec<_> = conversion.notes.iter().map(|n| n.to_string()).collect();
    assert!(
        notes
            .iter()
            .any(|n| n.contains("the search does not follow them")),
        "{notes:?}"
    );
}

#[test]
fn a_search_of_nothing_is_left_out_with_a_note() {
    let conversion = convert(&annealed(&[]), Some(TWINNED), false);
    let conversion = conversion.unwrap_or_else(|r| panic!("{r}"));
    let p: toml::Table = conversion.files[0].1.parse().unwrap();
    assert!(!p.contains_key("search"));
    let note = conversion.notes.iter().find(|note| note.item == "Cry");
    assert!(
        note.unwrap()
            .to_string()
            .contains("positions are all fixed")
    );
}

fn annealed(constraints: &[&str]) -> String {
    let count = constraints.len();
    let text = with(
        CRYSTAL,
        "   0   0   0   0   0   1   0   0   0   0\nWGHT",
        "   0   0   0   0   0   3   0   0   0   0\nWGHT",
    );
    let text = with(
        &text,
        "   0   0   1   0   1   0   4   0   0 ",
        &format!("   0   0   1   0   1   0   4   0   {count} "),
    );
    let lines: String = (constraints.iter())
        .map(|line| format!("Bound {}\n{line}\n", line.split_whitespace().count() / 2))
        .collect();
    let search = "6.0 0.95 0.0003 6 0 0 12345\n40 1 10 1 0\n0 0\n";
    with(&text, "!  2Th1", &format!("{search}{lines}!  2Th1"))
}

#[test]
fn a_constraint_of_annealing_is_of_the_first_value_alone() {
    let text = with(&annealed(&["2 = 2.0 1"]), "61.00", "21.00");
    let p = project(&text, TWINNED);
    assert!(p["parameters"]["Oxide/O/uiso"]["tie"].as_str().is_some());
    let other = p["parameters"]["pattern/half_wavelength"]
        .as_table()
        .unwrap();
    assert_eq!(other.keys().collect::<Vec<_>>(), ["value"]);
    near(value(&p, "pattern/half_wavelength"), 0.002);
}

#[test]
fn a_constraint_of_annealing_becomes_a_tie() {
    let p = project(&annealed(&["2 = 2.0 1 0.25 6"]), TWINNED);
    let uiso = |b: f64| b / (8.0 * PI * PI);
    let start = 2.0 * 0.3 + 0.25 * 0.002;
    near(value(&p, "Oxide/O/uiso"), uiso(start));
    let tie = p["parameters"]["Oxide/O/uiso"]["tie"].as_str().unwrap();
    assert!(tie.contains("{Oxide/Ni/uiso}") && tie.contains("{pattern/half_wavelength}"));
    assert!(is_free(&p, "Oxide/Ni/uiso"));

    let chained = project(&annealed(&["1 = 0.5 2", "2 = 0.5 6"]), TWINNED);
    near(value(&chained, "Oxide/Ni/uiso"), uiso(0.0005));
    let tie = chained["parameters"]["Oxide/Ni/uiso"]["tie"].as_str();
    assert!(tie.unwrap().contains("{pattern/half_wavelength}"));

    let circle = refusal(&annealed(&["1 = 0.5 2", "2 = 0.5 1"]), TWINNED);
    assert!(circle.contains("depend on it"), "{circle}");
    for (from, to) in [("   11.00", "   10.50"), ("   21.00", "   20.50")] {
        let half = project(&with(&annealed(&["2 = 2.0 1"]), from, to), TWINNED);
        near(value(&half, "Oxide/O/uiso"), uiso(0.6));
        let tie = half["parameters"]["Oxide/O/uiso"]["tie"].as_str().unwrap();
        assert!(tie.contains("2.0 * {Oxide/Ni/uiso}"), "{tie}");
    }
}

#[test]
fn the_constraints_of_annealing_are_written() {
    let pcr = Pcr::parse(&annealed(&["2 = 2.0 1 0.25 6"])).unwrap().pcr;
    let again = Pcr::parse(&pcr.to_string()).unwrap().pcr;
    assert_eq!(again.constraints[0].item, pcr.constraints[0].item);
    assert_eq!(again.constraints[0].item.terms.len(), 2);

    let old = annealed(&["2 = 2.0 1"]).replace("Bound 2\n2 = 2.0 1\n", "");
    let read = Pcr::parse(&old).unwrap();
    assert!(read.pcr.constraints.is_empty());
}

#[test]
fn an_uncertainty_of_zero_is_two() {
    let list = with(TWINNED, "    90.0     3.0   2", "    90.0     0.0   2");
    let list = with(&list, "   -90.0     3.0", "   -90.0     0.0");
    let done = convert(CRYSTAL, Some(&list), false).unwrap();
    let written = &done
        .files
        .iter()
        .find(|file| file.0 == "list.int")
        .unwrap()
        .1;
    assert!(written.contains("    90.0     2.0   2"), "{written}");
    assert!(written.contains("   -90.0     0.0   1"), "{written}");
    assert!(
        done.notes
            .iter()
            .any(|n| n.to_string().contains("1 with an uncertainty of zero"))
    );
}

/// Two phases, the second of its own domains; `irf` is that of both.
fn two_phases(irf: i32, change: impl Fn(&str) -> String) -> String {
    let start = CRYSTAL.find("Oxide\n").unwrap();
    let end = CRYSTAL.find("!  2Th1").unwrap();
    let kind = "Jbt Irf Isy Str Furth       ATZ    Nvk Npr More\n   2   0   0 0.0 0.0 1.0   0   ";
    let first = with(
        &CRYSTAL[start..end],
        &format!("{kind}4"),
        &format!("{kind}{irf}"),
    );
    let second = with(&first, "Oxide\n", "Film\n");
    let second = with(&second, "31.00       41.00", "71.00       81.00");
    let head = with(&CRYSTAL[..start], "Aut\n   1   0   1", "Aut\n   1   0   2");
    let head = with(&head, "       6    !Number", "       8    !Number");
    format!("{head}{first}{}{}", change(&second), &CRYSTAL[end..])
}

const MIXED: &str = "Made up\ndim 3\n(3i4,2f8.1,2i4)\nlambda 1.5\n   \
                     1   0   0   -90.0     3.0   1   1\n   \
                     0   1   0    90.0     3.0   2   2\n   \
                     0   0   2   120.0     0.0   1   1\n   \
                     0   0   0     0.0     0.0   1   0\n";

#[test]
fn a_mixed_list_has_the_domains_of_each_phase() {
    let conversion = convert(&two_phases(0, str::to_owned), Some(MIXED), false).unwrap();
    let p: toml::Table = conversion.files[0].1.parse().unwrap();
    let list = &p["data"]["intensities"];
    assert_eq!(list["format"].as_str(), Some("fullprof"));
    assert!(list.get("phase").is_none());
    near(value(&p, "Film/scale2"), 0.01);
    assert!(p["parameters"].get("Oxide/scale2").is_none());
    near(value(&p, "pattern/half_wavelength"), 0.002);
    let (_, text) = conversion.files.iter().find(|f| f.0 == "list.int").unwrap();
    assert_eq!(text.lines().count(), 7);
    assert!(text.lines().nth(6).unwrap().contains(" 2.0"));
}

#[test]
fn a_mixed_list_is_refused_where_it_does_not_fit() {
    let third = with(MIXED, "3.0   2   2", "3.0   3   2");
    let reason = refusal(&two_phases(0, str::to_owned), &third);
    assert!(reason.contains("phase 3"), "{reason}");
    let other_half = |phase: &str| with(phase, "     0.00200", "     0.00300");
    let reason = refusal(&two_phases(0, other_half), MIXED);
    assert!(reason.contains("x-Lambda/2"), "{reason}");
    let missing = convert(&two_phases(4, str::to_owned), None, false);
    let reason = missing.err().unwrap();
    assert!(
        reason.contains("the list of this phase is missing"),
        "{reason}"
    );
}

#[test]
fn a_list_of_one_phase_has_a_pattern_of_its_own() {
    let own = |phase: &str| with(phase, "  1.0000  3.0000", "  4.0000  2.0000");
    let own = |phase: &str| with(&own(phase), "0.00200", "0.00000").replace("61.00", " 0.00");
    let own = |phase: &str| {
        with(
            &own(phase),
            "       1\n      51.00",
            "       0\n       0.00",
        )
        .replace("0.500 ", "0.000 ")
    };
    let pcr = Pcr::parse(&two_phases(4, own)).unwrap().pcr;
    let attempt = |second: &str| {
        let input = Input {
            list: Some(TWINNED.into()),
            intensities: [(1, TWINNED.into()), (2, second.into())].into(),
            ..Input::default()
        };
        let made = convert_with(&pcr, &[input], &Options::default());
        made.unwrap_or_else(|issues| panic!("{issues:?}"))
    };
    let conversion = attempt(&with(TWINNED, "1.5000", "1.6000"));
    let p: toml::Table = conversion.files[0].1.parse().unwrap();
    let patterns = p["pattern"].as_array().unwrap();
    let expected = [("Oxide", 1.0, 3.0, 1.5), ("Film", 4.0, 2.0, 1.6)];
    assert_eq!(patterns.len(), 2);
    for (pattern, (phase, weight, least, wavelength)) in patterns.iter().zip(expected) {
        let given = &pattern["data"]["intensities"];
        assert_eq!(given["phase"].as_str(), Some(phase));
        near(pattern["weight"].as_float().unwrap(), weight);
        near(given["min_over_sigma"].as_float().unwrap(), least);
        assert_eq!(given.get("half_wavelength").is_some(), phase == "Oxide");
        let name = pattern["data"]["file"].as_str().unwrap();
        let (_, list) = conversion.files.iter().find(|f| f.0 == name).unwrap();
        let read = Intensities::parse(list, IntensityFormat::Fullprof).unwrap();
        assert_eq!(read.wavelength, Some(wavelength));
    }
    near(value(&p, "p1/Oxide/scale2"), 0.01);
    near(value(&p, "p2/Film/scale2"), 0.01);

    let conversion = attempt(POWDER);
    let powder = conversion
        .files
        .iter()
        .filter(|f| f.1.contains("1.5000 0 2"));
    assert_eq!(powder.count(), 1);
}

const SINGLE: &str = "Made up\n(3i4,2f8.1,i4)\n 0.0251 0 0\n   \
                      1   0   0    90.0     3.0   1\n   \
                      0   0   2   120.0     0.0   2\n";
const WHITE: &str = "Made up\n! h k l F2 sigma scale lambda 2theta absorption path\n\
                     (3i4,2f8.1,i4,4f8.4)\n   \
                     1   0   0    90.0     3.0   1  1.5000 21.0600  0.9000  0.1000\n   \
                     0   0   2   120.0     0.0   2  0.9000 19.9000  0.8000  0.1000\n";

fn of_job(job: i32) -> String {
    let text = with(
        CRYSTAL,
        "\n   1   0   1   0   0   0   0   0   3",
        &format!("\n{job:4}   0   1   0   0   0   0   0   3"),
    );
    with(
        &text,
        "0.0000    1      0      0",
        &format!("0.0000 {job:4}      0      0"),
    )
}

#[test]
fn a_list_of_electrons_has_their_mass_in_the_scale() {
    let p = project(&of_job(4), SINGLE);
    assert_eq!(p["instrument"]["radiation"].as_str(), Some("electron"));
    assert!(p["instrument"].get("polarization").is_none());
    let phase = p["phase"][0].as_table().unwrap();
    assert!(!phase.contains_key("anomalous") && !phase.contains_key("form_factors"));
    // γ from the energy of electrons of this wavelength, 200.7 keV: 1 + E/511 keV.
    let energy: f64 = 511.0 * ((1.0 + (0.024_263_1_f64 / 0.0251).powi(2)).sqrt() - 1.0);
    let mass = 1.0 + energy / 511.0;
    let scale = value(&p, "Oxide/scale");
    assert!(
        (scale / (3.0 / mass.powi(2)) - 1.0).abs() < 1.0e-5,
        "{scale}"
    );
}

#[test]
fn a_form_factor_given_for_electrons_is_kept_without_its_dispersion() {
    let text = with(
        &of_job(4),
        "\n   4   0   1   0   0   0",
        "\n   4   0   1   0   0   1",
    );
    let text = with(
        &text,
        "       6    !Number",
        "NI  -3.0 0.5 0\n  12.0 4.0  8.0 1.0  5.0 0.3  2.0 20.0  1.0\n       6    !Number",
    );
    let p = project(&text, SINGLE);
    let phase = &p["phase"][0];
    assert!(phase["form_factors"].get("Ni").is_some());
    assert!(phase.get("anomalous").is_none());
}

#[test]
fn a_crystal_in_a_white_beam_has_a_wavelength_for_each_reflection() {
    let text = with(&of_job(-1), "     0.00200", "     0.00000");
    let text = with(&text, "61.00", " 0.00");
    let text = with(&text, "       6    !Number", "       5    !Number");
    let conversion = convert(&text, Some(WHITE), false).unwrap();
    let p: toml::Table = conversion.files[0].1.parse().unwrap();
    let given = &p["data"]["intensities"];
    assert_eq!(given["format"].as_str(), Some("white"));
    assert_eq!(given["transmission"].as_bool(), Some(true));
    assert!(given.get("half_wavelength").is_none());
    assert!(p["instrument"].get("wavelength").is_none());
    near(value(&p, "Oxide/scale2"), 0.01);
    let is_list = |file: &&(String, String)| p["data"]["file"].as_str() == Some(&file.0);
    let list = &conversion.files.iter().find(is_list).unwrap().1;
    let read = Intensities::parse(list, IntensityFormat::White).unwrap();
    assert_eq!(read.observations[1].sigma, 2.0);

    let bare = WHITE.replace("0.9000  0.1", "0.0000  0.1");
    let conversion = convert(&text, Some(&bare), false).unwrap();
    let lists = conversion.files.iter().skip(1);
    let mut lists = lists.filter_map(|f| Intensities::parse(&f.1, IntensityFormat::White).ok());
    let read = lists.next().unwrap();
    let absorption = |n: usize| read.observations[n].reflections[0].beam.unwrap().absorption;
    assert_eq!([absorption(0), absorption(1)], [Some(1.0), Some(0.8)]);
    let bare = bare.replace("0.8000  0.1", "0.0000  0.1");
    let p = project(&text, &bare);
    assert!(p["data"]["intensities"].get("transmission").is_none());
}

#[test]
fn each_phase_in_a_white_beam_has_a_list_of_its_own() {
    let text = two_phases(4, str::to_owned);
    let text = with(
        &text,
        "\n   1   0   2   0   0   0   0   0   3",
        "\n  -1   0   2   0   0   0   0   0   3",
    );
    let text = text.replace("0.0000    1      0      0", "0.0000   -1      0      0");
    let text = text.replace("     0.00200", "     0.00000");
    let text = text.replace("61.00", " 0.00");
    let pcr = Pcr::parse(&text).unwrap().pcr;
    let attempt = |list: Option<&str>, own: &[(usize, &str)]| {
        let own = own.iter().map(|(number, list)| (*number, (*list).into()));
        let input = Input {
            list: list.map(str::to_owned),
            intensities: own.collect(),
            ..Input::default()
        };
        convert_with(&pcr, &[input], &Options::default())
    };
    let second = with(WHITE, "19.9000  0.8000", "19.9000  0.0000");
    let second = with(&second, "21.0600  0.9000", "21.0600  0.0000");
    let second = with(&second, "1.5000", "1.7000");
    let conversion = attempt(Some(WHITE), &[(1, WHITE), (2, &second)]).unwrap();
    let p: toml::Table = conversion.files[0].1.parse().unwrap();
    let patterns = p["pattern"].as_array().unwrap();
    assert_eq!(patterns.len(), 2);
    for (pattern, (phase, wavelength)) in patterns.iter().zip([("Oxide", 1.5), ("Film", 1.7)]) {
        let given = &pattern["data"]["intensities"];
        assert_eq!(given["format"].as_str(), Some("white"));
        assert_eq!(given["phase"].as_str(), Some(phase));
        assert_eq!(given.get("transmission").is_some(), phase == "Oxide");
        let name = pattern["data"]["file"].as_str().unwrap();
        let (_, list) = conversion.files.iter().find(|f| f.0 == name).unwrap();
        let read = Intensities::parse(list, IntensityFormat::White).unwrap();
        let beam = read.observations[0].reflections[0].beam.unwrap();
        near(beam.wavelength, wavelength);
    }
    let of = |i: usize| p["phase"][i]["patterns"].as_array().unwrap().clone();
    assert_eq!(of(0), ["p1".into()]);
    assert_eq!(of(1), ["p2".into()]);
    near(value(&p, "p1/Oxide/scale2"), 0.01);
    near(value(&p, "p2/Film/scale2"), 0.01);

    let told = |conversion: &Conversion| {
        let common = |note: &&braggfit::pcr::Issue| note.to_string().contains("the common one");
        conversion.notes.iter().filter(common).count()
    };
    assert_eq!(told(&conversion), 0);
    assert_eq!(told(&attempt(Some(WHITE), &[]).unwrap()), 2);
    let issues = attempt(None, &[(1, WHITE)]).err().unwrap();
    assert!(issues.iter().any(|i| i.to_string().contains("is missing")));
    let issues = attempt(Some(MIXED), &[]).err().unwrap();
    assert!(
        issues
            .iter()
            .any(|i| i.to_string().contains("one wavelength"))
    );
}

#[test]
fn half_of_the_wavelength_of_each_reflection_has_a_share() {
    let p = project(&of_job(-1), WHITE);
    let given = &p["data"]["intensities"];
    assert_eq!(given["half_wavelength"].as_bool(), Some(true));
    near(value(&p, "pattern/half_wavelength"), 0.002);
    assert!(is_free(&p, "pattern/half_wavelength"));
}

#[test]
fn weights_divided_by_the_misfit_are_left_off() {
    let text = with(CRYSTAL, "  3.0000  0.0000    1 ", "  3.0000  1.0000    1 ");
    let plain = with(&text, "WGHT 0.05 0.3 0.0 0.0 0.0 0.33333 fixed\n", "");
    let sigma = with(
        &plain,
        "   0   3   0   0   0   0 ",
        "   0   0   0   0   0   0 ",
    );
    let done = convert(&sigma, Some(TWINNED), false).unwrap();
    assert!(!done.files[0].1.contains("weighting"));
    assert!(done.notes.iter().any(|n| n.item == "RMuc"));
}

#[test]
fn a_mixed_list_has_the_weight_and_the_limit_of_each_phase() {
    let own = |phase: &str| with(phase, "  1.0000  3.0000", "  4.0000  0.0000");
    let text = two_phases(0, own);
    let equal = with(
        &text,
        "   0   3   0   0   0   0 ",
        "   0   1   0   0   0   0 ",
    );
    let equal = with(&equal, "WGHT 0.05 0.3 0.0 0.0 0.0 0.33333 fixed\n", "");
    for (text, is_told) in [(text, false), (equal, true)] {
        let done = convert(&text, Some(MIXED), false).unwrap_or_else(|r| panic!("{r}"));
        let p: toml::Table = done.files[0].1.parse().unwrap();
        let list = &p["data"]["intensities"];
        assert_eq!(
            list["weights"],
            toml::Value::Table("Film = 4.0".parse().unwrap())
        );
        let least = toml::Value::Table("Oxide = 3.0".parse().unwrap());
        assert_eq!(list["min_over_sigma"], least);
        assert!(p.get("weight").is_none());
        assert_eq!(p["data"].get("weighting").is_none(), is_told);
        assert_eq!(done.notes.iter().any(|n| n.item == "Iwg"), is_told);
    }
}

#[test]
fn the_weights_of_a_list_are_those_that_fullprof_takes() {
    let of = |iwg: &str, line: &str| {
        let text = with(CRYSTAL, "WGHT 0.05 0.3 0.0 0.0 0.0 0.33333 fixed\n", line);
        let own = format!("   0   {iwg}   0   0   0   0 ");
        let text = with(&text, "   0   3   0   0   0   0 ", &own);
        let done = convert(&text, Some(TWINNED), false).unwrap_or_else(|r| panic!("{r}"));
        let p: toml::Table = done.files[0].1.parse().unwrap();
        let shelx = &p["data"]["weighting"]["shelx"];
        let is_told = done.notes.iter().any(|n| n.item == "WGHT");
        ([shelx["a"].as_float(), shelx["b"].as_float()], is_told)
    };
    assert_eq!(of("2", ""), ([Some(0.1), Some(0.0)], false));
    assert_eq!(of("3", ""), ([Some(0.2), Some(0.0)], false));
    let short = "WGHT 0.05 0.3 0.0 0.0 0.0 0.33333\n";
    assert_eq!(of("3", short), ([Some(0.1), Some(0.0)], true));
}

#[test]
fn a_list_to_calculate_is_a_project_without_data() {
    let last = "       61.00        0.00        0.00        0.00        0.00\n";
    let asked = "  0.7100       0       0   0.90000   0.80000    1\n 0.0 0.243902 0.0\n \
                 0.243902 0.0 0.0\n 0.0 0.0 0.192308\n";
    let text = with(CRYSTAL, last, &format!("{last}{asked}"));
    assert!(convert(&text, None, false).is_err());
    let text = with(
        &text,
        "0   0   1   0   0   0   0\nWGHT",
        "0   0   4   0   0   0   0\nWGHT",
    );
    let pcr = Pcr::parse(&text).unwrap().pcr;
    let own = pcr.phases[0].contributions[0].as_ref().unwrap();
    let own = own.list.as_ref().unwrap().simulated.unwrap().item;
    assert_eq!(own.orientation.unwrap()[2][2].get(), 0.192308);
    let again = Pcr::parse(&pcr.to_string()).unwrap().pcr;
    assert_eq!(again.to_string(), pcr.to_string());

    let done = convert(&text, None, false).unwrap_or_else(|reasons| panic!("{reasons}"));
    let p: toml::Table = done.files[0].1.parse().unwrap();
    assert!(p.get("data").is_none() && p["phase"][0].get("extinction").is_none());
    near(p["instrument"]["wavelength"].as_float().unwrap(), 0.71);
    near(value(&p, "Oxide/scale"), 1.0);
    let notes: String = done.notes.iter().map(|note| format!("{note}\n")).collect();
    for told in [
        "simulate-crystal with --from 5.0 --to 120.0",
        "x-Lambda/2",
        "Ext1",
    ] {
        assert!(notes.contains(told), "{told}: {notes}");
    }
    assert!(p["instrument"].get("polarization").is_none());

    let job = "Opt Aut\n   ";
    let rays = with(&text, &format!("{job}1"), &format!("{job}0"));
    let rays = with(&rays, "0.0000    1 ", "0.0000    0 ");
    let done = convert(&rays, None, false).unwrap_or_else(|reasons| panic!("{reasons}"));
    let p: toml::Table = done.files[0].1.parse().unwrap();
    assert!(p["instrument"].get("polarization").is_some());
}
