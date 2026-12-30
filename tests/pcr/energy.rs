//! X-rays by energy at a fixed angle.

use std::f64::consts::LN_2;

use braggfit::pcr::{Conversion, Input, Options, Pcr, convert_with};

const BEAM: &str = include_str!("data/energies.pcr");
const LINE: &str = "    0.0500   11.0   80.0000   21.0    0.1000   31.0    9.000\n";
const WIDTHS: &str = "   0.00001  0.001  0.030  0.0004  0.0200  0.0100  0.0 0\n";
const HC: f64 = 12.398_419_84;
const FILE: &str = "\
A made-up detector
! X-rays by energy
PROF 7 0 0 0
ENRG 10 0.1 120
S2ENRG 5.0 0.02 0.3
TWOTH 10.0
0.0001 0.002 0.010 0.0001 0.004 0.003
END
";

fn with(text: &str, old: &str, new: &str) -> String {
    assert_eq!(text.matches(old).count(), 1, "{old}");
    text.replace(old, new)
}

struct Project {
    conversion: Conversion,
    toml: toml::Table,
}

impl Project {
    fn entry(&self, name: &str) -> &toml::Value {
        let parameters = &self.toml["parameters"];
        parameters.get(name).unwrap_or_else(|| panic!("no {name}"))
    }

    #[track_caller]
    fn is(&self, name: &str, value: f64) {
        let entry = self.entry(name);
        let ours = entry.get("value").unwrap_or(entry).as_float().unwrap();
        let slack = 1.0e-9 * value.abs().max(1.0e-3);
        assert!((ours - value).abs() < slack, "{name}: {ours} for {value}");
    }

    fn is_free(&self, name: &str) -> bool {
        self.entry(name).get("refine").is_some()
    }
}

fn attempt(text: &str, file: Option<&str>) -> Result<Project, String> {
    let reading = Pcr::parse(text).map_err(|issue| issue.to_string())?;
    assert_eq!(
        Pcr::parse(&reading.pcr.to_string()).unwrap().pcr,
        reading.pcr
    );
    let input = Input {
        resolution: file.map(str::to_owned),
        ..Input::default()
    };
    let conversion = convert_with(&reading.pcr, &[input], &Options::default())
        .map_err(|issues| issues.iter().map(|i| format!("{i}\n")).collect::<String>())?;
    let toml = conversion.files[0].1.parse().unwrap();
    Ok(Project { conversion, toml })
}

fn project(text: &str) -> Project {
    attempt(text, None).unwrap_or_else(|reasons| panic!("{reasons}"))
}

fn refusal(text: &str) -> String {
    attempt(text, None).err().expect("converted")
}

/// 2 sin θ.
fn wavelengths(two_theta: f64) -> f64 {
    2.0 * (two_theta.to_radians() / 2.0).sin()
}

#[test]
fn a_calibration_in_1_over_d_is_one_in_energy() {
    let p = project(BEAM);
    let instrument = &p.toml["instrument"];
    assert_eq!(instrument["radiation"].as_str(), Some("xray"));
    assert!(instrument.get("wavelength").is_none());
    let detector = &instrument["energy_dispersive"];
    assert_eq!(detector["two_theta"].as_float(), Some(9.0));
    let unit = wavelengths(9.0) / HC;
    p.is("pattern/zero", 0.05);
    p.is("pattern/gain", 80.0 * unit);
    p.is("pattern/gain2", 0.1 * unit * unit);
    for name in ["zero", "gain", "gain2"] {
        assert!(p.is_free(&format!("pattern/{name}")), "{name}");
    }
}

#[test]
fn without_a_calibration_energies_are_those_of_the_angle() {
    let p = project(&with(
        BEAM,
        LINE,
        "    0.0   0.0   0.0   0.0    0.0   0.0    9.000\n",
    ));
    p.is("pattern/gain", 1.0);
    let half = format!(
        "    0.0   0.0   0.0   0.0    0.0   0.0    {}\n",
        wavelengths(9.0)
    );
    let p = project(&with(BEAM, LINE, &half));
    let angle = p.toml["instrument"]["energy_dispersive"]["two_theta"].as_float();
    assert!((angle.unwrap() - 9.0).abs() < 1.0e-9);
}

#[test]
fn widths_are_of_energy() {
    let p = project(BEAM);
    let variance = 8.0 * LN_2;
    let gain = 80.0 * wavelengths(9.0) / HC;
    p.is("pattern/sigma0", 0.04 / variance);
    p.is("pattern/sigma1", 0.001 * gain / variance);
    p.is("pattern/sigma2", 0.00001 * gain * gain / variance);
    p.is("pattern/gamma0", 0.02);
    p.is("pattern/gamma1", 0.0004 * gain);
    assert!(p.is_free("pattern/sigma1") && p.is_free("pattern/gamma1"));
    assert!(!p.is_free("pattern/sigma2"));
}

#[test]
fn a_size_and_the_width_it_adds_to_are_one_value() {
    let old = "   0.0      41.0   51.0   61.0    0.0     0.0     0.0";
    let new = "   0.0      41.0   51.0   61.0    0.0    71.0     0.0";
    let p = project(&BEAM.replace(old, new));
    p.is("pattern/sigma0", 0.04 / (8.0 * LN_2));
    assert!(p.is_free("pattern/sigma0"));
}

#[test]
fn a_strain_grows_with_the_calibration() {
    let p = project(BEAM);
    let gain = 80.0 / (2.0 * LN_2);
    p.is("First/s400", 0.3 * gain);
    p.is("First/s220", 0.1 * gain);
    p.is("First/strain_mixing", 0.25);
    assert!(p.is_free("First/s400") && !p.is_free("First/s220"));
}

#[test]
fn a_strain_by_laws_is_a_share_of_the_energy() {
    let text = with(BEAM, "1.0   2   0   0   1 ", "1.0   2   0   0   0 ");
    let text = with(
        &text,
        "0.0 0.0 0.0 0.0 0.0 14\n  0.0 0.0 0.0 0.0",
        "0.0 0.0 1e-5 0.0 0.0 9\n  0.0 0.0 0.0 81.0",
    );
    let text = with(
        &text,
        "   0.3000   0.1000\n   81.0     0.0\n",
        "   0.0 0 0 0 0\n   0 0 0 0 0\n",
    );
    let p = project(&text);
    // The square of the width at half height over the energy, as a variance of 10⁻⁴.
    p.is("First/strain_variance1", 1.0e3 / (8.0 * LN_2));
    assert!(p.is_free("First/strain_variance1"));
}

/// With the file of the detector.
fn filed(text: &str) -> String {
    let text = with(
        text,
        "   0   7   2   2   0   0   1   0   0   0   1   0 ",
        "   0   7   2   2   0   0   1   0   0   0   1   1 ",
    );
    with(
        &text,
        "!Ipr Ppl",
        "! Resolution file for Pattern#  1\nown.irf\n!Ipr Ppl",
    )
}

#[test]
fn the_file_of_the_detector_adds_to_the_control_file() {
    let text = filed(BEAM);
    let p = attempt(&text, Some(FILE)).unwrap_or_else(|reasons| panic!("{reasons}"));
    let unit = wavelengths(10.0) / HC;
    let variance = 8.0 * LN_2;
    p.is("pattern/zero", 0.05);
    p.is("pattern/gain", 85.0 * unit);
    p.is("pattern/gain2", 0.12 * unit * unit);
    p.is("pattern/sigma0", 0.05 / variance);
    p.is("pattern/sigma1", 0.003 * 85.0 * unit / variance);
    p.is("pattern/gamma0", 0.027);
    p.is("pattern/gamma1", 0.0005 * 85.0 * unit);
    assert!(p.conversion.files.iter().all(|f| f.0 != "resolution.irf"));
    let broken = FILE.replace("S2ENRG 5.0 0.02 0.3", "S2ENRG 5.0");
    assert!(
        attempt(&text, Some(&broken))
            .err()
            .unwrap()
            .contains("S2ENRG")
    );
}

#[test]
fn what_the_program_or_the_engine_lacks_is_refused() {
    let job = "   0   7   2   2   0   0   1";
    let neutrons = refusal(&with(BEAM, job, "   1   7   2   2   0   0   1"));
    assert!(neutrons.contains("X-rays"), "{neutrons}");
    let shape = refusal(&with(BEAM, job, "   0   6   2   2   0   0   1"));
    assert!(shape.contains("Npr"), "{shape}");
}

#[test]
fn the_calibration_has_words_and_names_in_commands() {
    let fixed = LINE.replace("11.0", " 0.0").replace("21.0", " 0.0");
    let fixed = with(BEAM, LINE, &fixed.replace("31.0", " 0.0"));
    for (word, name) in [
        ("zero", "pattern/zero"),
        ("dtt1", "pattern/gain"),
        ("sycos", "pattern/gain"),
        ("dtt2", "pattern/gain2"),
        ("sysin", "pattern/gain2"),
    ] {
        let p = project(&with(&fixed, "!NCY", &format!("VARY {word}\n!NCY")));
        for other in ["pattern/zero", "pattern/gain", "pattern/gain2"] {
            assert_eq!(p.is_free(other), other == name, "{word}: {other}");
        }
    }
    let text = with(
        BEAM,
        "\nFirst\n",
        "\nFirst\nCOMMANDS\nEQUAL Zero_pat1 Dtt2_pat1 0.5\nEND_COMMANDS\n",
    );
    let p = project(&text);
    assert!(p.is_free("pattern/zero") && p.entry("pattern/gain2").get("tie").is_some());
}

#[test]
fn areas_of_a_list_over_energies() {
    let line = |jbt, irf| format!("0.0 0.0 1.0   {jbt}   {irf}   0   1   0");
    let input = Input {
        intensities: [(1, "one\ntwo\n 1 1 1 8 40.0\n 2 0 0 6 30.0\n".to_owned())].into(),
        ..Input::default()
    };
    let convert = |jbt| {
        let text = with(BEAM, &line(2, 0), &line(jbt, 2));
        convert_with(
            &Pcr::parse(&text).unwrap().pcr,
            std::slice::from_ref(&input),
            &Options::default(),
        )
    };
    let made = convert(3).unwrap();
    let project: toml::Table = made.files[0].1.parse().unwrap();
    let given = &project["phase"][0]["intensities"];
    assert_eq!(given["amount"].as_str(), Some("area"));
    let parameters = &project["parameters"];
    assert_eq!(parameters["First/scale"]["value"].as_float(), Some(1.0));
    let issues = convert(-3).unwrap_err();
    assert!(
        issues
            .iter()
            .any(|i| i.to_string().contains("no intensities"))
    );
}

#[test]
fn a_file_of_corrections_acts_on_measured_points_alone() {
    let old = "   0   7   2   2   0   0   1   0   0   0   1   0   0   0   0   2   0";
    let text = with(
        BEAM,
        old,
        "   0   7   2   2   0   0   1   0   0   0   1   0   0   0   0   2   2",
    );
    let pcr = Pcr::parse(&text).unwrap().pcr;
    let made = |file: &str| {
        let input = Input {
            correction: Some(file.into()),
            ..Input::default()
        };
        let made = convert_with(&pcr, &[input], &Options::default());
        let made = made.unwrap_or_else(|issues| panic!("{issues:?}"));
        let toml: toml::Table = made.files[0].1.parse().unwrap();
        assert!(toml["instrument"].get("intensity_curve").is_none());
        made.notes
            .iter()
            .map(|n| format!("{n}\n"))
            .collect::<String>()
    };
    let notes = made("own\n1 1 2\n1.5\n0.01\n");
    assert!(notes.contains("its file changes nothing"), "{notes}");
    let notes = made("own\n2 1 2\n1.5 0\n0.01 0\n");
    assert!(!notes.contains("its file changes nothing"), "{notes}");
}

#[test]
fn a_diffuse_background_stands_over_energies_too() {
    let text = with(BEAM, "   0   7   2   2   0 ", "   0   7   2  -1   0 ");
    let none = " 0 0 0 0 0 0\n";
    let rows = format!(" 50 0 0 0 0 0\n{none} 7 0 0 0 0 0\n 121 0 0 0 0 0\n 2.5 0 0 0 0 0\n{none}");
    let text = with(&text, "  20.0  10.0  0.0\n  110.0 12.0  0.0\n", "");
    let text = with(&text, LINE, &format!("{LINE}{rows}"));
    let text = with(&text, "      10    !", "      12    !");
    let p = project(&text);
    let distances = &p.toml["background"]["distances"];
    assert_eq!(distances[0].as_float(), Some(2.5));
    p.is("pattern/background/debye1", 7.0);
    assert!(p.is_free("pattern/background/debye1"));
}

#[test]
fn a_shift_by_indices_is_a_share_of_the_energy() {
    let shifted = |lines: &str| {
        let old =
            "Second\n!\n   0   0   0 0.0 0.0 1.0   2   0   0   0   0        100.000   0   7   0\n";
        let more = " 0 0 0 1 0 0 1.0 0 0 0 0 0 0\n";
        let new = old.replace("7   0\n", &format!("7   1\n{more}"));
        let text = with(BEAM, old, &new);
        let end = "  0.0  0.0  0.0 0.0 0.0 0.0  0.0  0.0\n!  2Th1/TOF1";
        let new = end.replace("!", &format!("{lines}!"));
        project(&with(&text, end, &new))
    };
    let unit = 0.5_f64.to_degrees();
    let p = shifted(" 0 0 0 114\n 0 0 0\n 0\n 0\n 0.03 0.01\n 0 0\n");
    p.is("Second/shift_400", 0.03 * unit);
    let p = shifted(" 0 0 0 -2\n 0 0 0\n 1 1 1 2 1 0.3 0\n 0 0 0 1 0 0 0\n");
    p.is("Second/shift_rule1", 0.3 * unit);
}

/// The second phase with another line of widths, or another function.
fn second(widths: &str, function: i32, shape1: f64) -> String {
    let (first, second) = BEAM.split_once("\nSecond\n").unwrap();
    let second = with(second, WIDTHS, widths);
    let second = with(
        &second,
        "100.000   0   7   0",
        &format!("100.000   0   {function}   0"),
    );
    let second = with(
        &second,
        "  1.0 0.0 0.0 0.0 0.0 0.0 0\n",
        &format!("  1.0 {shape1} 0.0 0.0 0.0 0.0 0\n"),
    );
    format!("{first}\nSecond\n{second}")
}

#[test]
fn phases_of_different_widths_have_their_own() {
    let own = "   0.00002  0.0  0.060  0.0010  0.0000  0.0100  0.0 0\n";
    let p = attempt(&filed(&second(own, 7, 0.0)), Some(FILE))
        .unwrap_or_else(|reasons| panic!("{reasons}"));
    let shared = attempt(&filed(BEAM), Some(FILE)).unwrap_or_else(|reasons| panic!("{reasons}"));
    let variance = 1.0 / (8.0 * LN_2);
    for name in ["sigma2", "sigma1", "sigma0", "gamma1", "gamma0"] {
        let of_all = shared.entry(&format!("pattern/{name}"));
        let of_all = of_all.get("value").unwrap_or(of_all).as_float().unwrap();
        p.is(&format!("First/{name}"), of_all);
        p.is(&format!("pattern/{name}"), 0.0);
    }
    p.is("Second/sigma0", variance * (0.060 + 0.010 + 0.010));
    p.is("Second/gamma0", 0.004 + 0.003);
    assert!(p.is_free("First/sigma1"));
    for phase in p.toml["phase"].as_array().unwrap() {
        assert_eq!(phase["own_widths"].as_bool(), Some(true));
    }
}

#[test]
fn a_phase_may_have_another_function() {
    let p = project(&second(WIDTHS, 5, 0.3));
    let phases = p.toml["phase"].as_array().unwrap();
    assert!(phases[0].get("shape").is_none());
    assert_eq!(phases[1]["shape"]["name"].as_str(), Some("pseudo_voigt"));
    p.is("Second/eta", 0.3);
    p.is("Second/eta_slope", 0.0004);
    p.is("Second/gamma1", 0.0);
    p.is("Second/gamma0", 0.0);
    assert!(p.is_free("First/gamma1"));

    for (function, name) in [
        (1, "lorentzian"),
        (2, "modified_lorentzian"),
        (3, "intermediate_lorentzian"),
    ] {
        let p = project(&second(WIDTHS, function, 0.0));
        let shape = &p.toml["phase"][1]["shape"]["name"];
        assert_eq!(shape.as_str(), Some(name));
    }
    let reason = refusal(&second(WIDTHS, 6, 2.0));
    assert!(
        reason.contains("draws no peaks with it over energies"),
        "{reason}"
    );
}

#[test]
fn functions_that_become_gaussian_over_energies_say_so() {
    let input = Input {
        intensities: [(2, "one\ntwo\n 1 1 1 8 40.0\n 2 0 0 6 30.0\n".to_owned())].into(),
        ..Input::default()
    };
    let areas = |text: &str| {
        let text = with(
            text,
            "Second\n!\n   0   0   0 0.0 0.0 1.0   2   0",
            "Second\n!\n   0   0   0 0.0 0.0 1.0   3   2",
        );
        let pcr = Pcr::parse(&text).unwrap().pcr;
        convert_with(&pcr, std::slice::from_ref(&input), &Options::default()).unwrap()
    };
    let codes = "   0.0      41.0   51.0   61.0    0.0     0.0     0.0\n";
    let right = "   0.00001  0.001  0.090  0.0004  0.02\n   0.0  0.0  0.0  0.0  0.0\n";
    let end = "  0.0  0.0  0.0 0.0 0.0 0.0  0.0  0.0\n!  2Th1";
    let more = "  0.0  0.0  0.0 0.0 0.0 0.0  0.0  0.0\n  0.01 0.02 0.0 0.0\n!  2Th1";
    for (function, scale) in [(4, 1.0), (11, 2.0), (12, 1.0)] {
        let mut text = with(&second(WIDTHS, function, 0.0), end, more);
        if function == 11 {
            let (first, second) = text.split_once("\nSecond\n").unwrap();
            let second = with(second, codes, &format!("{codes}{right}"));
            text = format!("{first}\nSecond\n{second}");
        }
        let made = areas(&text);
        let project: toml::Table = made.files[0].1.parse().unwrap();
        let shape = &project["phase"][1]["shape"]["name"];
        assert_eq!(shape.as_str(), Some("gaussian"));
        let parameters = &project["parameters"];
        assert_eq!(parameters["Second/scale"]["value"].as_float(), Some(scale));
        let mut notes = made.notes.iter().map(ToString::to_string);
        assert!(notes.any(|note| note.contains("plain Gaussian peaks")));
    }
}
