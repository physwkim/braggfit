//! Neutron times of flight.

use std::f64::consts::PI;

use braggfit::pcr::{Conversion, Input, Options, Pcr, convert_with};

const BANKS: &str = include_str!("data/flight.pcr");

fn with(text: &str, old: &str, new: &str) -> String {
    assert_eq!(text.matches(old).count(), 1, "{old}");
    text.replace(old, new)
}

fn read(text: &str) -> Pcr {
    let reading = Pcr::parse(text).unwrap_or_else(|issue| panic!("{issue}"));
    assert_eq!(
        Pcr::parse(&reading.pcr.to_string()).unwrap().pcr,
        reading.pcr
    );
    reading.pcr
}

fn unread(text: &str) -> String {
    Pcr::parse(text).unwrap_err().to_string()
}

struct Project {
    conversion: Conversion,
    toml: toml::Table,
}

impl Project {
    fn notes(&self) -> String {
        let notes = self.conversion.notes.iter();
        notes.map(|n| format!("{n}\n")).collect()
    }

    fn entry(&self, name: &str) -> &toml::Value {
        let parameters = &self.toml["parameters"];
        parameters.get(name).unwrap_or_else(|| panic!("no {name}"))
    }

    #[track_caller]
    fn is(&self, name: &str, value: f64) {
        let ours = self.entry(name)["value"].as_float().unwrap();
        assert!((ours - value).abs() < 1.0e-9, "{name}: {ours} for {value}");
    }

    fn is_free(&self, name: &str) -> bool {
        self.entry(name).get("refine").is_some()
    }
}

fn attempt(text: &str, options: &Options) -> Result<Project, String> {
    let conversion = convert_with(&read(text), &[Input::default()], options)
        .map_err(|issues| issues.iter().map(|i| format!("{i}\n")).collect::<String>())?;
    let toml = conversion.files[0].1.parse().unwrap();
    Ok(Project { conversion, toml })
}

fn project(text: &str) -> Project {
    attempt(text, &Options::default()).unwrap_or_else(|reasons| panic!("{reasons}"))
}

fn dropping(text: &str) -> Project {
    let options = Options {
        drop_unsupported: true,
        ..Options::default()
    };
    attempt(text, &options).unwrap_or_else(|reasons| panic!("{reasons}"))
}

fn refusal(text: &str) -> String {
    attempt(text, &Options::default()).err().expect("converted")
}

#[test]
fn both_banks_are_read() {
    let pcr = read(BANKS);
    let flight = pcr.patterns[0].flight.unwrap();
    assert_eq!(flight.law.dtt_1overd.item.value.get(), 0.25);
    assert_eq!(flight.two_theta.item.get(), 150.0);
    assert_eq!(flight.iabscor.item, 1);
    let phase = |phase: usize, pattern: usize| {
        let contribution = pcr.phases[phase].contributions[pattern].as_ref().unwrap();
        contribution.flight.unwrap()
    };
    assert_eq!(phase(0, 0).alph1.item.parameter(), 10);
    assert_eq!(phase(0, 0).l_siz.item.value.get(), 0.125);
    // Without alphQ and betaQ.
    assert_eq!(phase(0, 1).beta1.item.value.get(), 0.015);
}

#[test]
fn an_older_calibration_has_no_term_in_1_over_d() {
    let old = "    -1.000    0.00  4500.000   41.00     0.000    0.00     0.000   0.00    90.000\n";
    let line = "    -1.000    0.00  4500.000   41.00     0.000    0.00    90.000\n";
    assert_eq!(read(&with(BANKS, old, line)), read(BANKS));
    let line = "    -1.000    0.00  4500.000   41.00     0.000    0.00    0.0  90.000\n";
    assert!(unread(&with(BANKS, old, line)).contains("2ThetaBank"));
}

#[test]
fn banks_have_a_calibration_in_place_of_a_wavelength() {
    let p = project(BANKS);
    let patterns = p.toml["pattern"].as_array().unwrap();
    let instrument = &patterns[1]["instrument"];
    assert_eq!(instrument["radiation"].as_str(), Some("neutron"));
    assert!(instrument.get("wavelength").is_none());
    let bank = &instrument["time_of_flight"];
    assert_eq!(bank["two_theta"].as_float(), Some(90.0));
    assert_eq!(bank["dif_c"].as_float(), Some(4500.0));
    for (name, value) in [
        ("p1/zero", 2.5),
        ("p1/difC", 6000.0),
        ("p1/difA", -1.5),
        ("p1/difB", 0.25),
        ("p2/difC", 4500.0),
    ] {
        p.is(name, value);
    }
    let free = ["p1/zero", "p1/difA", "p2/difC"];
    assert!(free.iter().all(|name| p.is_free(name)));
    assert!(!p.is_free("p1/difC"));
}

#[test]
fn widths_of_the_sample_add_to_those_of_the_instrument() {
    let p = project(BANKS);
    for (name, value) in [
        ("sigma2", 5.0),
        ("sigma1", 35.0),
        ("sigma0", 2.0),
        ("gamma2", 0.625),
        ("gamma1", 4.0),
        ("gamma0", 0.25),
        ("alpha0", 0.1),
        ("alpha1", 0.2),
        ("beta0", 0.03),
        ("beta1", 0.01),
    ] {
        p.is(&format!("p1/{name}"), value);
    }
    let free = ["p1/sigma1", "p1/gamma1", "p1/alpha1"];
    assert!(free.iter().all(|name| p.is_free(name)));
    assert!(!p.is_free("p1/sigma2"));
}

#[test]
fn scales_are_a_hundredth() {
    let p = project(BANKS);
    p.is("p1/Nickel_in_both/scale", 0.5);
    p.is("p2/Nickel_in_both/scale", 0.2);
    let phases = p.toml["phase"].as_array().unwrap();
    let of = |i: usize| phases[i].get("patterns").map(ToString::to_string);
    assert_eq!([of(0), of(1)], [None, Some(r#"["p2"]"#.into())]);
    assert!(
        !p.toml["parameters"]
            .as_table()
            .unwrap()
            .keys()
            .any(|name| name.starts_with("p1/Cubic"))
    );
}

#[test]
fn absorption_depends_on_the_wavelength() {
    let p = project(BANKS);
    let patterns = p.toml["pattern"].as_array().unwrap();
    let bank = |i: usize| &patterns[i]["instrument"]["time_of_flight"]["absorption"];
    assert!(bank(0).get("plate_backwards").is_some());
    p.is("p1/muT", 0.02);
    p.is("p1/muT_per_A", 0.05);
    assert!(p.is_free("p1/muT_per_A") && !p.is_free("p1/muT"));
    assert_eq!(bank(1)["cylinder"]["per_angstrom"].as_float(), Some(0.06));
    p.is("p2/muR_per_A", 0.06);
    assert!(p.is_free("p2/muR_per_A"));
}

#[test]
fn a_bank_has_the_absorption_of_its_kind() {
    let of = |kind: &str| {
        let text = with(BANKS, "40.00     1\n", &format!("40.00     {kind}\n"));
        let p = project(&text);
        let bank = &p.toml["pattern"].as_array().unwrap()[0];
        (
            bank["instrument"]["time_of_flight"]["absorption"].clone(),
            p,
        )
    };
    let (exponential, p) = of("3");
    let coefficient = &exponential["exponential_linear"]["coefficient"];
    assert_eq!(coefficient.as_float(), Some(0.05));
    assert!(p.is_free("p1/absorption"));
    let (cylinder, _) = of("4");
    assert_eq!(cylinder["cylinder"]["per_angstrom"].as_float(), Some(0.05));
    let (annulus, p) = of("5");
    assert_eq!(annulus["annulus"]["inner"].as_float(), Some(0.02));
    assert!(p.is_free("p1/muR_per_A"));
    let text = with(BANKS, "40.00     1\n", "40.00     5\n");
    assert!(!p.is_free("p1/inner"));
    let refined = project(&with(&text, "0.02000    0.00", "0.02000   51.00"));
    refined.is("p1/inner", 0.02);
    assert!(refined.is_free("p1/inner") && refined.notes().contains("the program cannot do"));
    let text = with(&text, "0.02000    0.00", "1.20000    0.00");
    assert!(refusal(&text).contains("whose hollow all phases share"));
}

#[test]
fn the_transmission_of_a_cylinder_has_a_least_value() {
    let of = |least: &str| {
        let kind = with(BANKS, "40.00     1\n", "40.00     4\n");
        with(&kind, "0.02000    0.00", least)
    };
    let smallest = |p: &Project| {
        let bank = &p.toml["pattern"].as_array().unwrap()[0];
        let own = &bank["instrument"]["time_of_flight"]["absorption"]["cylinder"];
        own.get("smallest").and_then(toml::Value::as_float)
    };
    let p = project(&of("0.02000    0.00"));
    assert_eq!(smallest(&p), Some(0.02));
    assert!(!p.notes().contains("ABS2"));
    let refined = project(&of("0.02000   51.00"));
    assert_eq!(smallest(&refined), Some(0.02));
    assert!(refined.notes().contains("stays at its value"));
    for without_effect in ["0.00000    0.00", "-0.0200    0.00"] {
        assert_eq!(smallest(&project(&of(without_effect))), None);
    }
    let above = of("1.50000    0.00");
    assert!(refusal(&above).contains("above 1"));
    let alone = with(&above, "0.05000  111.00", "0.00000    0.00");
    assert!(refusal(&alone).contains("above 1"));
}

#[test]
fn a_cosine_background_ends_at_half_a_turn() {
    let text = with(
        BANKS,
        "  -1   9   0   0   0   1",
        "  -1   9  -4   0   0   1",
    );
    let zeros = "0.0 0.0 0.0 0.0 0.0 0.0\n";
    let more = format!("{}\n", [zeros; 4].concat());
    let text = with(
        &text,
        "       31.00        0.00        0.00        0.00        0.00        0.00\n",
        &format!("{zeros}{more}"),
    );
    let options = Options {
        pattern: Some(1),
        ..Options::default()
    };
    let p = attempt(&text, &options).unwrap_or_else(|reasons| panic!("{reasons}"));
    let background = |t: f64| {
        let x = (2.0 * t - 21000.0) / 15000.0;
        let terms = p.toml["model"]["background_terms"].as_integer().unwrap();
        let term = |k: i64| {
            let name = format!("pattern/background/{k}");
            p.entry(&name)["value"].as_float().unwrap() * (k as f64 * x.acos()).cos()
        };
        (0..terms).map(term).sum::<f64>()
    };
    for t in [3000.0, 7000.0, 12000.0, 18000.0] {
        let turn = PI * t / 18000.0;
        let program = 30.0 - 5.0 * turn.cos() + 2.0 * (2.0 * turn).cos();
        assert!((background(t) - program).abs() < 0.1, "{t}");
    }
}

#[test]
fn what_differs_between_the_phases_belongs_to_each() {
    let phase = BANKS.find("Cubic in the second").unwrap();
    let (before, after) = BANKS.split_at(phase);
    let mut after = with(after, "       60.0000", "       70.0000");
    after = with(&after, "0.250000    0.015000", "0.350000    0.015000");
    after = with(&after, "    0.06000  131.00", "    0.07000    0.00");
    let p = project(&format!("{before}{after}"));
    let phases = p.toml["phase"].as_array().unwrap();
    assert!(phases.iter().all(|p| p["own_widths"].as_bool().unwrap()));
    for (name, of_pattern, first, second) in [
        ("sigma1", 0.0, 60.0, 70.0),
        ("alpha1", 0.0, 0.25, 0.35),
        ("muR_per_A", 0.0, 0.06, 0.07),
    ] {
        p.is(&format!("p2/{name}"), of_pattern);
        p.is(&format!("p2/Nickel_in_both/{name}"), first);
        p.is(&format!("p2/Cubic_in_the_second/{name}"), second);
    }
    assert!(p.is_free("p2/Nickel_in_both/muR_per_A"));
    assert!(!p.is_free("p2/Cubic_in_the_second/muR_per_A"));
    // What they share stays with the pattern, in which one phase alone shares all.
    p.is("p2/beta0", 0.04);
    p.is("p1/sigma1", 35.0);
    let parameters = p.toml["parameters"].as_table().unwrap();
    assert!(!parameters.contains_key("p2/Nickel_in_both/beta0"));
}

#[test]
fn extinction_belongs_to_a_phase_in_a_bank() {
    let mut text = with(BANKS, "   50.000        0.0000", "   50.000        3.0000");
    for (old, new) in [
        ("   61.00000      0.00", "   61.00000    141.00"),
        ("   13    !Number", "   14    !Number"),
    ] {
        text = with(&text, old, new);
    }
    let p = project(&text);
    let phase = &p.toml["phase"][0];
    assert_eq!(phase["extinction"]["model"].as_str(), Some("sabine"));
    p.is("p1/Nickel_in_both/extinction", 3.0);
    p.is("p2/Nickel_in_both/extinction", 0.0);
    assert!(p.is_free("p1/Nickel_in_both/extinction"));

    // Occupancies twice as large make the program's |F|² four times ours.
    let double = with(
        &text,
        "0.30000   0.02083   0   0   0    0",
        "0.30000   0.04166   0   0   0    0",
    );
    let scale = |p: &Project| {
        p.entry("p1/Nickel_in_both/scale")["value"]
            .as_float()
            .unwrap()
    };
    let twice = project(&double);
    let ratio = scale(&twice) / scale(&p);
    assert!((ratio - 4.0).abs() < 0.01, "{ratio}");
    twice.is("p1/Nickel_in_both/extinction", 3.0 * ratio);
}

#[test]
fn single_reflections_of_a_bank_have_widths_in_time() {
    let control = "   0   9   -1      0      0\n";
    let special = control.replace("  0      0\n", "  1      0\n");
    let mut parts = BANKS.splitn(3, control);
    let mut part = || parts.next().unwrap();
    let text = [part(), &special, part(), &special, part()].concat();
    let first = "    0.05000  111.00  0.02000    0.00\n";
    let text = with(
        &text,
        first,
        &format!("{first}1 1 1 0 400.0 201.0 30.0 0 -20.0 0 0 0 0 0\n"),
    );
    let second = "    0.06000  131.00  0.00000    0.00\nCubic in the second\n";
    let text = with(
        &text,
        second,
        &second.replace("Cubic", "2 0 0 0 900.0 0 0 0 0 0 0 0 0 0\nCubic"),
    );
    let p = project(&text);
    let phase = &p.toml["phase"][0];
    assert_eq!(phase["single"].to_string(), "[[1, 1, 1], [2, 0, 0]]");
    p.is("p1/Nickel_in_both/variance_1_1_1", 400.0);
    p.is("p1/Nickel_in_both/lorentzian_1_1_1", 30.0);
    p.is("p1/Nickel_in_both/shift_1_1_1", -20.0);
    assert!(p.is_free("p1/Nickel_in_both/variance_1_1_1"));
    p.is("p1/Nickel_in_both/variance_2_0_0", 0.0);
    p.is("p2/Nickel_in_both/variance_1_1_1", 0.0);
    p.is("p2/Nickel_in_both/variance_2_0_0", 900.0);
    let pulse = "900.0 0 0 0 0 0 0.02 0 -0.01 0";
    let p = project(&with(&text, "900.0 0 0 0 0 0 0 0 0 0", pulse));
    p.is("p2/Nickel_in_both/rise_2_0_0", 0.02);
    p.is("p2/Nickel_in_both/fall_2_0_0", -0.01);
    p.is("p1/Nickel_in_both/rise_2_0_0", 0.0);
}

#[test]
fn the_pulse_and_the_variance_have_their_later_terms() {
    let mut text = BANKS.to_owned();
    for (old, new) in [
        (
            "    0.010000    0.000000    0.000000",
            "    0.010000    0.100000   -0.002000",
        ),
        (
            "      101.00        0.00        0.00        0.00",
            "      101.00        0.00      151.00      141.00",
        ),
        (
            "        2.0000        0.0000        5.0000",
            "        2.0000        9.0000        5.0000",
        ),
        ("      13    !", "      15    !"),
    ] {
        text = with(&text, old, new);
    }
    let p = project(&text);
    for (name, value) in [("betaQ", -0.002), ("alphaQ", 0.1), ("sigma_times_d", 9.0)] {
        p.is(&format!("p1/{name}"), value);
        p.is(&format!("p2/{name}"), 0.0);
    }
    assert!(p.is_free("p1/betaQ") && p.is_free("p1/alphaQ"));
    assert!(!p.is_free("p1/sigma_times_d"));
}

#[test]
fn an_absorption_the_program_does_not_have_is_noted() {
    let p = project(&with(BANKS, "40.00     1\n", "40.00     6\n"));
    assert!(p.notes().contains("6: without effect"));
    let bank = &p.toml["pattern"][0]["instrument"]["time_of_flight"];
    assert!(bank.get("absorption").is_none());
}

#[test]
fn terms_without_a_counterpart_are_left_out_on_request() {
    let text = with(BANKS, "   50.000        0.0000", "   50.000       -3.0000");
    assert!(refusal(&text).contains("Extinc"));
    assert!(dropping(&text).notes().contains("Extinc"));
}

#[test]
fn other_kinds_of_pattern_are_refused() {
    let first = "  -1   9   0   0   0   1   0   0   0   0   1";
    for (new, item) in [
        ("  -1  12   0   0   0   1   0   0   0   0   1", "Npr"),
        ("  -1  13   0   0   0   1   0   0   0   0   1", "Npr"),
        ("   1   9   0   0   0   1   0   0   0   0   1", "Job"),
        ("  -1   9   0   0   0   1   0   0   0   0   0", "Job"),
        ("  -1   9   0   0   0   1   0   0   0   0   3", "Uni"),
        ("  -1   9   0   0   0   1   0   0   0   0   2", "Job"),
        ("   1   9   0   0   0   1   0   0   0   0   0", "Npr"),
    ] {
        let reason = unread(&with(BANKS, first, new));
        assert!(reason.contains(item), "{reason}");
    }
}

#[test]
fn the_radiation_of_a_phase_without_a_list_does_nothing() {
    let own = "   0   9   -1      0      0\n     0.000  0.000  1.000  1.000";
    let other = own.replace("-1", " 1");
    let text = BANKS.replace(own, &other);
    assert_ne!(text, BANKS);
    let (as_is, changed) = (project(BANKS), project(&text));
    assert_eq!(as_is.toml, changed.toml);
}

/// The first bank of [`BANKS`] and its phase, with the function and what stands in its place.
fn alone(npr: i32, law: &str, pulse: &str) -> String {
    format!(
        "One bank\n\
         NPATT 1 1\n\
         W_PAT 1.0\n\
         1 0 0 0 0 0 1\n\
         -1 {npr} 0 0 0 1 0 0 0 0 1 0 0 0\n\
         one.dat\n\
         1 0 0 0 0 0\n\
         0 0 0 0 0 0 1 10 0 0 0\n\
         6000.0 40.0 0\n\
         5 0.10 1.0 1.0 1.0 1.0\n\
         3000.0 5.0 18000.0\n\
         4\n\
         {law}\
         30.0 0 0 0 0 0\n\
         0 0 0 0 0 0\n\
         Nickel\n\
         1 0 0 0 0 0 0 0.0 0 0\n\
         1\n\
         0 {npr} -1 0 0\n\
         0 0 1 1 0 0 0\n\
         F m -3 m\n\
         Ni NI 0 0 0 0.3 0.02083 0 0 0 0\n\
         0 0 0 0 0\n\
         50.0 0 0 0 0 0 0\n\
         11.0 0 0 0 0 0\n\
         0 60 2 0 0 0 0 0\n\
         0 0 0 0 0 0 0\n\
         0 3 0.25 0 0\n\
         0 0 0 0 0\n\
         3.524 3.524 3.524 90 90 90\n\
         0 0 0 0 0 0\n\
         {pulse}\
         0 0 0 0\n"
    )
}

const TWO_LAWS: &str = "2.5 0 6000 0 -1.5 0 150\n\
                        5 5990 10 0.6 2.4\n\
                        0 0 21 31 0\n";
const TWO_PULSES: &str = "1 0 1.5 3 2.5 9 0 0\n\
                          0 0 0 0 0 0 0 0\n\
                          7 27 1.25 5\n\
                          0 41 0 0\n";

#[test]
fn thermal_and_epithermal_neutrons_cross_over() {
    let text = alone(10, TWO_LAWS, TWO_PULSES);
    let p = project(&text);
    let bank = &p.toml["instrument"]["time_of_flight"];
    assert_eq!(bank["pulse"].as_str(), Some("crossover"));
    for (name, value) in [
        ("zero_e", 2.5),
        ("difC_e", 6000.0),
        ("zero", 5.0),
        ("difC", 5990.0),
        ("difA", 0.0),
        ("difB", -10.0),
        ("crossover", 0.6),
        ("crossover_width", 2.4),
        ("alpha0_e", 1.5),
        ("beta0_e", 3.0),
        ("alpha1_e", 2.5),
        ("beta1_e", 9.0),
        ("alpha0_t", 7.0),
        ("beta0_t", 27.0),
        ("alpha1_t", 1.25),
        ("beta1_t", 5.0),
    ] {
        p.is(&format!("pattern/{name}"), value);
    }
    for name in ["difB", "crossover", "beta0_t"] {
        assert!(p.is_free(&format!("pattern/{name}")), "{name}");
    }
    assert!(!p.is_free("pattern/difC"));
    assert!(p.notes().contains("Dtt2"), "{}", p.notes());
}

#[test]
fn the_pulse_of_ikeda_and_carpenter_has_kappa_for_beta1() {
    let law = "2.5 0 6000 0 -1.5 21 0.25 0 150\n";
    let pulse = "1 0 2 30 3 46 0.5 0\n0 0 0 0 0 31 0 0\n";
    let p = project(&alone(13, law, pulse));
    let bank = &p.toml["instrument"]["time_of_flight"];
    assert_eq!(bank["pulse"].as_str(), Some("ikeda_carpenter"));
    for (name, value) in [
        ("difA", -1.5),
        ("difB", 0.0),
        ("alpha0", 2.0),
        ("alpha1", 3.0),
        ("beta0", 30.0),
        ("kappa", 46.0),
    ] {
        p.is(&format!("pattern/{name}"), value);
    }
    assert!(p.is_free("pattern/kappa") && p.is_free("pattern/difA"));
    for unused in ["Dtt_1overd", "alphQ"] {
        assert!(p.notes().contains(unused), "{}", p.notes());
    }
    assert!(!p.notes().contains("betaQ"), "{}", p.notes());
}

#[test]
fn a_phase_keeps_to_the_function_of_its_pattern() {
    let text = alone(10, TWO_LAWS, TWO_PULSES).replace("\n0 10 -1 0 0\n", "\n0 9 -1 0 0\n");
    let reason = unread(&text);
    assert!(reason.contains("Npr"), "{reason}");
}

#[test]
fn commands_reach_the_terms_of_both_spectra() {
    let commands = |words: &str| {
        let text = alone(10, TWO_LAWS, TWO_PULSES);
        project(&with(
            &text,
            "5 0.10 1.0",
            &format!("VARY {words}\n!NCY\n5 0.10 1.0"),
        ))
    };
    let freed = |words: &str| {
        let p = commands(words);
        let names = ["zero", "zero_e", "difC", "difC_e", "crossover_width"];
        names.map(|name| p.is_free(&format!("pattern/{name}")))
    };
    assert_eq!(freed("Zt"), [true, false, false, false, false]);
    assert_eq!(freed("zero"), [false, true, false, false, false]);
    assert_eq!(freed("dtt1"), [false, false, false, true, false]);
    assert_eq!(freed("dtt1t"), [false, false, true, true, false]);
    assert_eq!(freed("width"), [false, false, false, false, true]);
}

#[test]
fn a_limit_counts_from_the_place_between_both_calibrations() {
    let limited = |limit: f64| {
        let law = "0 0 6600 0 0 0 150\n0 6000 0 0.6 2.4\n0 0 0 0 0\n";
        let text = alone(10, law, TWO_PULSES);
        let p = project(&with(
            &text,
            "\nNickel\n",
            &format!("\nNickel DLIM 1 {limit}\n"),
        ));
        let of_phases = p.toml["data"]["smallest_d"].as_table().unwrap();
        of_phases.values().next().unwrap().as_float().unwrap()
    };
    // The share of the epithermal neutrons at the spacing found places the peak at the limit.
    let d = limited(1.9);
    let share = 0.5 * libm::erfc(2.4 * (0.6 - 1.0 / d));
    let time = share * 6600.0 * d + (1.0 - share) * 6000.0 * d;
    assert!((time / 6600.0 - 1.9).abs() < 1.0e-6, "{d}");
}

#[test]
fn patterns_in_a_row_take_the_banks_of_one_file_in_its_order() {
    let named = |names: [&str; 2], ins: &str| {
        let files = format!("{}\n{}\n", names[0], names[1]);
        let row = "   0   0   0   0   0   0   1  10   0   0   0";
        let text = with(BANKS, "back.dat\nside.dat\n", &files);
        Pcr::parse(&text.replace(row, &row.replace("  10", ins)))
            .unwrap()
            .pcr
    };
    let one = ["all.gsa", "all.gsa"];
    let first = |pcr: &Pcr, text: &str| {
        [0, 1].map(|index| {
            let data = pcr.data(index, text).unwrap();
            (data.two_theta[1], data.intensity[0])
        })
    };

    let columns = "t\nBANK 7\n10 1 1\n30 2 1\nBANK 3\n10 5 1\n40 6 1\n";
    let expected = [(30.0, 1000.0), (40.0, 5000.0)];
    assert_eq!(first(&named(one, "  14"), columns), expected);
    let apart = named(["a.gsa", "b.gsa"], "  14");
    assert_eq!(first(&apart, columns), [expected[0]; 2]);
    let single = columns.split("BANK 3").next().unwrap();
    let error = named(one, "  14").data(1, single).unwrap_err().to_string();
    assert!(error.contains("needs number 2"), "{error}");

    let bank = |n: usize, y: usize| {
        format!(
            "BANK {n} 2 1 CONST 3000.0 20.0 0 0 ESD\n{y:8}{:8}{y:8}{:8}\n",
            3, 3
        )
    };
    let steps = format!("t\n{}{}", bank(1, 100), bank(2, 200));
    let expected = [(3020.0, 100.0), (3020.0, 200.0)];
    assert_eq!(first(&named(one, "  12"), &steps), expected);

    let bank = |n: usize, y: usize| {
        let head = format!("BANK {n}  {:>30}", 2);
        format!("{head:46}{:20}{:20}\n{y:8}{y:8}\n", 3000.0, 20.0)
    };
    let raw = format!("t\n{}{}", bank(1, 100), bank(2, 200));
    assert_eq!(first(&named(one, "   0"), &raw), expected);
    let broken = raw.replace("20\n", "\n");
    assert!(named(one, "   0").data(0, &broken).is_err());
}

const FIRST_ABSORPTION: &str = "    0.05000  111.00  0.02000    0.00\n";

/// The first bank with the numbers of a size and a strain model and the lines of both.
fn directed(size: &str, strain: &str, lines: &str) -> String {
    let widths = "        5.0000        1.0000        0.0000    0\n          0.00         71.00";
    let text = with(
        BANKS,
        widths,
        &widths.replace("0.0000    0\n", &format!("{size}\n")),
    );
    let scale = "   50.000        0.0000    0.0000    0.0000    0.0000    0.0000         0\n";
    let text = with(&text, scale, &format!("   50.000 0 0 {strain}\n"));
    with(
        &text,
        FIRST_ABSORPTION,
        &format!("{FIRST_ABSORPTION}{lines}"),
    )
}

#[test]
fn a_size_by_harmonics_leaves_the_widths_of_the_bank() {
    let lines = "3.0 0.5 0 0 0\n201.0 0 0 0 0\n";
    let p = project(&directed("0.0 17", "0 0 0 0", lines));
    p.is("p1/Nickel_in_both/size_0_0", 3.0);
    assert!(p.is_free("p1/Nickel_in_both/size_0_0"));
    let plain = project(BANKS);
    for name in ["p1/gamma2", "p1/sigma2"] {
        assert_eq!(p.entry(name)["value"], plain.entry(name)["value"], "{name}");
    }
}

#[test]
fn a_general_size_stands_behind_the_absorption() {
    let text = with(
        BANKS,
        "Nickel in both\n!Nat Dis Ang Jbt Isy Str Furth        ATZ     Nvk More\n   1   0   0   0   0   0   0",
        "Nickel in both\n   1   0   0   0   0   2   0",
    );
    let sizes = "0.2 0.2 0.2 0 0 0\n0 0 0 0 0 0\n";
    let text = with(
        &text,
        FIRST_ABSORPTION,
        &format!("{FIRST_ABSORPTION}{sizes}"),
    );
    let second = "    0.06000  131.00  0.00000    0.00\nCubic";
    let sized = second.replace("Cubic", &format!("{sizes}Cubic"));
    let p = project(&with(&text, second, &sized));
    p.is("p1/Nickel_in_both/size_200", 0.2);
    p.is("p2/Nickel_in_both/size_200", 0.2);
}

#[test]
fn a_strain_of_model_9_is_a_variance_of_the_time() {
    let p = project(&directed(
        "0.0 0",
        "20.0 10.0 5.0 9",
        "3.0 0 0 0 0\n0 0 0 0 0\n0 0\n",
    ));
    let unit = 1.0e8 / 6000.0_f64.powi(2);
    for (i, value) in [20.0, 10.0, 5.0, 3.0].into_iter().enumerate() {
        let name = format!("p1/Nickel_in_both/strain_variance{}", i + 1);
        p.is(&name, value * unit);
    }
}

#[test]
fn rules_of_a_size_do_nothing_over_times() {
    let rules = "1 0 0 2 1 5.0 0\n1 0 0 2 0 3.0 0\n";
    let p = project(&directed("0.0 -2", "0 0 0 0", rules));
    assert!(
        p.notes().contains("widens nothing by them"),
        "{}",
        p.notes()
    );
    assert!(!p.conversion.files[0].1.contains("size_rule"));
}

#[test]
fn a_general_strain_without_a_model_is_left_out_over_times() {
    for (own, lines) in [(1, 2), (3, 3)] {
        let text = with(
            BANKS,
            "Nickel in both\n!Nat Dis Ang Jbt Isy Str Furth        ATZ     Nvk More\n   1   0   0   0   0   0   0",
            &format!("Nickel in both\n   1   0   0   0   0   {own}   0"),
        );
        let block = "0.2 0.2 0.2 0 0 0\n0 0 0 0 0 0\n".repeat(lines) + "0 0\n";
        let text = with(
            &text,
            FIRST_ABSORPTION,
            &format!("{FIRST_ABSORPTION}{block}"),
        );
        let second = "    0.06000  131.00  0.00000    0.00\nCubic";
        let own_lines = second.replace("Cubic", &format!("{block}Cubic"));
        let p = project(&with(&text, second, &own_lines));
        assert!(p.notes().contains("generalised strain"), "{}", p.notes());
        assert!(!p.conversion.files[0].1.contains("Nickel_in_both/strain"));
    }
}

#[test]
fn a_general_size_beside_a_general_strain_is_left_out_over_times() {
    let text = with(
        BANKS,
        "Nickel in both\n!Nat Dis Ang Jbt Isy Str Furth        ATZ     Nvk More\n   1   0   0   0   0   0   0",
        "Nickel in both\n   1   0   0   0   0  -1   0",
    );
    let sizes = "0.2 0.2 0.2 0 0 0\n0 0 0 0 0 0\n0 0\n";
    let text = with(
        &text,
        FIRST_ABSORPTION,
        &format!("{FIRST_ABSORPTION}{sizes}"),
    );
    let second = "    0.06000  131.00  0.00000    0.00\nCubic";
    let sized = second.replace("Cubic", &format!("{sizes}Cubic"));
    let p = project(&with(&text, second, &sized));
    assert!(
        p.notes().contains("no use of the generalised size"),
        "{}",
        p.notes()
    );
    assert!(p.notes().contains("\"quadratic\""), "{}", p.notes());
    assert!(!p.conversion.files[0].1.contains("Nickel_in_both/size"));
}

#[test]
fn directions_of_orientation_stand_before_the_absorption() {
    let kind = "  -1   9   0   0   0   1   0   0   0   0   1";
    let text = with(BANKS, kind, "  -1   9   0   0   0   2   0   0   0   0   1");
    let poles = "   1\n 0 0 1 0.6 0.0 1.0 0.0\n";
    let text = with(
        &text,
        FIRST_ABSORPTION,
        &format!("{poles}{FIRST_ABSORPTION}"),
    );
    let pcr = read(&text);
    let own = pcr.phases[0].contributions[0].as_ref().unwrap();
    assert_eq!(own.poles.as_ref().unwrap().parts.len(), 1);
}

fn with_file(text: &str, file: &str) -> Result<Project, String> {
    let input = Input {
        resolution: Some(file.to_owned()),
        ..Input::default()
    };
    let conversion = convert_with(&read(text), &[input.clone(), input], &Options::default())
        .map_err(|issues| issues.iter().map(|i| format!("{i}\n")).collect::<String>())?;
    let toml = conversion.files[0].1.parse().unwrap();
    Ok(Project { conversion, toml })
}

fn naming(first: &str, second: &str) -> String {
    let text = with(
        BANKS,
        "  -1   9   0   0   0   1   0   0   0",
        "  -1   9   0   0   0   1   0   0   5",
    );
    let text = with(
        &text,
        "  -1   9   2   1   0   1   0   0   0",
        "  -1   9   2   1   0   1   0   0   5",
    );
    with(
        &text,
        "side.dat\n",
        &format!("side.dat\n{first}\n{second}\n"),
    )
}

const FILE: &str = "Made up\n\
    D2TOF 100 0.5 0.05 1.5\nTWOTH 151\nSIGMA 1 2 3 4\nALFBE 0.1 0.02 0.03 0.004 0.5 0.25\nEND\n\
    ZD2TOF 1 50 0\nTWOTH 90\nTOFRG 3000 5 9000\nEND\n";

#[test]
fn a_resolution_file_adds_to_the_calibration_and_gives_the_angle() {
    let p = with_file(&naming("one.irf", "one.irf"), FILE).unwrap();
    p.is("p1/zero", 4.0);
    p.is("p1/difC", 6100.0);
    p.is("p1/difA", -1.0);
    p.is("p1/difB", 0.3);
    p.is("p2/zero", 0.0);
    p.is("p2/difC", 4550.0);
    let patterns = p.toml["pattern"].as_array().unwrap();
    for (place, two_theta) in [(0, 151.0), (1, 90.0)] {
        let instrument = &patterns[place]["instrument"];
        let bank = &instrument["time_of_flight"];
        assert_eq!(bank["two_theta"].as_float(), Some(two_theta));
        let file = &instrument["resolution"];
        assert_eq!(file["res"].as_integer(), Some(5));
        assert_eq!(file["bank"].as_integer(), Some(place as i64));
        let name = file["file"].as_str().unwrap();
        let written = p.conversion.files.iter().find(|f| f.0 == name).unwrap();
        assert_eq!(written.1, FILE);
    }
    let data = patterns[1]["data"]["file"].as_str().unwrap();
    let data = p.conversion.files.iter().find(|f| f.0 == data).unwrap();
    let last = data.1.lines().last().unwrap();
    assert!(last.trim_start().starts_with("9000"), "{last}");
    let notes = p.notes();
    assert!(notes.contains("TWOTH of the resolution file"), "{notes}");
}

#[test]
fn limits_hold_for_a_value_without_the_share_of_the_file() {
    let text = with(
        &naming("one.irf", "one.irf"),
        "   2   0   0   0   0   0   1",
        "   2   0   0   1   0   0   1",
    );
    let text = format!("{text}\n! Limits\n  1  2.0  3.0  0.0  0  Zero\n");
    let p = with_file(&text, FILE).unwrap();
    let zero = p.entry("p1/zero");
    assert_eq!(zero["value"].as_float(), Some(4.0));
    assert_eq!(zero["min"].as_float(), Some(3.5));
    assert_eq!(zero["max"].as_float(), Some(4.5));
    // The zeros of both banks move together, and the file adds 1.5 to one and 1 to the other.
    let shared = with(
        &text,
        "-1.000    0.00  4500.000",
        "-1.000   11.00  4500.000",
    );
    let refused = with_file(&shared, FILE).err().unwrap();
    assert!(refused.contains("of several values"), "{refused}");
}

#[test]
fn a_file_of_another_name_starts_with_its_first_bank() {
    let p = with_file(&naming("one.irf", "two.irf"), FILE).unwrap();
    let patterns = p.toml["pattern"].as_array().unwrap();
    let file = &patterns[1]["instrument"]["resolution"];
    assert_eq!(file["bank"].as_integer(), Some(0));
    p.is("p2/difC", 4600.0);
    let single = FILE.split_inclusive("END\n").next().unwrap();
    let refused = with_file(&naming("one.irf", "one.irf"), single).err();
    assert!(refused.unwrap().contains("bank 2 of a file with 1"));
}

fn symmetric(text: &str) -> String {
    let text = with(text, "  -1   9   0   0   0", "  -1   7   0   0   0");
    let text = with(&text, "  -1   9   2   1   0", "  -1   7   2   1   0");
    text.replace("   0   9   -1      0", "   0   7   -1      0")
}

#[test]
fn a_symmetric_peak_has_no_rates() {
    let p = project(&symmetric(BANKS));
    let patterns = p.toml["pattern"].as_array().unwrap();
    for pattern in patterns {
        let bank = &pattern["instrument"]["time_of_flight"];
        assert_eq!(bank["pulse"].as_str(), Some("symmetric"));
    }
    let parameters = p.toml["parameters"].as_table().unwrap();
    assert!(!parameters.keys().any(|name| name.contains("alpha")));
    assert!(p.notes().contains("alph0"), "{}", p.notes());
}

#[test]
fn rates_of_a_resolution_file_are_left_out_of_a_symmetric_peak() {
    let text = symmetric(&naming("one.irf", "one.irf"));
    let p = with_file(&text, FILE).unwrap();
    let written = &p.conversion.files.iter().find(|f| f.0.ends_with(".irf"));
    let written = &written.unwrap().1;
    assert!(!written.contains("ALFBE") && written.contains("SIGMA 1 2 3 4"));
    assert!(p.notes().contains("ALFBE of the resolution file"));
    let list = "Made up\nTWOTH 150\nLISTALFBET 1\n1 0.2 0.1\nSIGMA 1 2 3 4\nEND\nTWOTH 90\nEND\n";
    let p = with_file(&symmetric(&naming("one.irf", "one.irf")), list).unwrap();
    let written = &p.conversion.files.iter().find(|f| f.0.ends_with(".irf"));
    assert_eq!(
        written.unwrap().1,
        "Made up\nTWOTH 150\nSIGMA 1 2 3 4\nEND\nTWOTH 90\nEND\n"
    );
    assert!(
        p.notes()
            .contains("LISTALFBET of the resolution file: left out")
    );
}

#[test]
fn rates_by_d_of_a_moderator_pulse_are_refused() {
    let file = "Made up\nTWOTH 150\nLISTALFBET 1\n1 0.2 0.1\nEND\n";
    let text = naming("one.irf", "two.irf");
    assert!(with_file(&text, file).is_ok());
    let text = with(&text, "  -1   9   0   0   0", "  -1  13   0   0   0");
    let text = text.replacen("   0   9   -1      0", "   0  13   -1      0", 1);
    let refused = with_file(&text, file).err().unwrap();
    assert!(refused.contains("a list of rates"), "{refused}");
    let crossed = with(
        &naming("one.irf", "two.irf"),
        "  -1   9   0   0   0   1   0   0   5",
        "  -1   9   0   0   0   1   0   0   6",
    );
    let refused = with_file(&crossed, file).err().unwrap();
    assert!(refused.contains("6 with Npr 9"), "{refused}");
}

#[test]
fn shifts_by_d_are_noted_where_the_program_applies_them_otherwise() {
    let file = "Made up\nTWOTH 150\nLIST_SHIFT 1\n1 2\nEND\n";
    let p = with_file(&naming("one.irf", "two.irf"), file).unwrap();
    assert!(p.notes().contains("LIST_SHIFT of the resolution file"));
}

/// The FWHM of a point is once the distance to the next one, where it is twice by angle.
#[test]
fn a_layer_over_times() {
    let command = "Cubic in the second\nCOMMANDS\nLAYER_C 10\nEND_COMMANDS\n";
    let p = project(&with(BANKS, "Cubic in the second\n", command));
    let phases = p.toml["phase"].as_array().unwrap();
    let layers = phases[1]["turbostratic"].as_table().unwrap();
    assert_eq!(layers["layers"].as_integer(), Some(10));
    assert_eq!(layers["broadening"].as_integer(), Some(1));
}

#[test]
fn intensities_of_a_list_over_times() {
    let atom = "Ni      NI      0.00000  0.00000  0.00000  0.30000   0.02083   0   0   0    0\n                  0.00     0.00     0.00    51.00     0.00\n";
    let list = "one\ntwo\n 1 1 1 8 40.0\n 2 0 0 6 30.0\n";
    let inputs = [1, 2].map(|_| Input {
        intensities: [(1, list.to_owned())].into(),
        ..Input::default()
    });
    // A crystal of eight reduced cells to the conventional one.
    for (jbt, amount, gain) in [("3", "area", 1.0), ("-3", "reduced_amplitude", 1.0 / 64.0)] {
        let phase = "Nickel in both\n!Nat Dis Ang Jbt Isy Str Furth        ATZ     Nvk More\n";
        let text = with(BANKS, atom, "");
        let text = with(
            &text,
            &format!("{phase}   1   0   0   0"),
            &format!("{phase}   0   0   0  {jbt}"),
        );
        let text = text.replacen("   0   9   -1      0", "   2   9   -1      0", 2);
        let conversion = convert_with(&read(&text), &inputs, &Options::default()).unwrap();
        let toml: toml::Table = conversion.files[0].1.parse().unwrap();
        let p = Project { conversion, toml };
        for (place, scale) in [50.0, 20.0].into_iter().enumerate() {
            p.is(
                &format!("p{}/Nickel_in_both/scale", place + 1),
                scale * gain,
            );
            let given = &p.toml["pattern"][place]["intensities"]["Nickel_in_both"];
            assert_eq!(given["amount"].as_str(), Some(amount));
        }
    }
}

#[test]
fn a_file_of_corrections_counts_in_microseconds() {
    let old = "  -1   9   0   0   0   1   0   0   0   0   1   0   0   0\n";
    let text = with(
        BANKS,
        old,
        "  -1   9   0   0   0   1   0   0   0   0   1   1   0   0\n",
    );
    let input = Input {
        correction: Some("own\n 100 1.5\n 90000 0.5\n".into()),
        ..Input::default()
    };
    let inputs = [input, Input::default()];
    let made = convert_with(&read(&text), &inputs, &Options::default());
    let made = made.unwrap_or_else(|issues| panic!("{issues:?}"));
    let toml: toml::Table = made.files[0].1.parse().unwrap();
    let points = &toml["pattern"][0]["instrument"]["intensity_curve"]["points"];
    assert_eq!(points[1][0].as_float(), Some(90000.0));
    assert!(
        toml["pattern"][1]["instrument"]
            .get("intensity_curve")
            .is_none()
    );
}

/// The first phase with these lines of shifts in the first bank and without a shift in the second.
fn shifted(lines: &str) -> String {
    let more = "Nickel in both\n!Nat Dis Ang Jbt Isy Str Furth        ATZ     Nvk More\n   \
                1   0   0   0   0   0   0        0.0000   0   ";
    let text = with(
        BANKS,
        &format!("{more}0\n"),
        &format!("{more}1\n 0 0 0 1 0 0 0\n"),
    );
    let first = format!("{FIRST_ABSORPTION}{lines}");
    let text = with(&text, FIRST_ABSORPTION, &first);
    let second = "    0.06000  131.00  0.00000    0.00\nCubic";
    let shift = " 0 0 0 0\n 0 0 0\nCubic";
    with(&text, second, &second.replace("Cubic", shift))
}

#[test]
fn a_shift_by_indices_is_a_share_of_the_time() {
    let unit = 1.0_f64.to_degrees();
    let p = project(&shifted(" 0 0 0 114\n 0 0 0\n 0\n 0\n 0.03 0.01\n 201 0\n"));
    p.is("p1/Nickel_in_both/shift_400", 0.03 * unit);
    assert!(p.is_free("p1/Nickel_in_both/shift_400"));
    let parameters = &p.toml["parameters"];
    assert!(parameters.get("p2/Nickel_in_both/shift_400").is_none());

    let p = project(&shifted(
        " 0 0 0 -2\n 0 0 0\n 1 1 1 2 1 0.3 201\n 0 0 0 1 0 0 0\n",
    ));
    p.is("p1/Nickel_in_both/shift_rule1", 0.3 * unit);
}

#[test]
fn shifts_of_a_phase_as_a_whole_move_nothing_over_times() {
    let control = "   0   9   -1      0      0\n     0.000  0.000  1.000  1.000    0.000    \
                   0.000    0.000\n";
    let old = format!("!Irf Npr Jtyp  Nsp_Ref Ph_Shift for Pattern#  1\n{control}");
    let new = old.replacen("0      0\n", "0      1\n", 1);
    let codes = "        0.00        0.00        0.00        0.00      101.00        0.00        0.00        0.00\n";
    let text = with(
        &with(BANKS, &old, &new),
        codes,
        &format!("{codes} 12 3 4\n 0 0 0\n"),
    );
    let p = project(&text);
    let notes = p.notes();
    assert!(notes.contains("they move no line over times"), "{notes}");
    assert_eq!(p.toml, project(BANKS).toml);
}

#[test]
fn a_shift_by_an_angle_keeps_its_microseconds_and_the_pulse() {
    // No direction of a cubic crystal is its own, so the space group is an orthorhombic one.
    let text = shifted(" 2.5 0 0 1\n 201 0 0\n 0 0 1\n");
    let p = project(&with(&text, "F m -3 m", "F m m m"));
    p.is("p1/Nickel_in_both/shift_cos", 2.5);
    assert!(p.is_free("p1/Nickel_in_both/shift_cos"));
    assert!(
        p.notes().contains("rise and fall of the pulse"),
        "{}",
        p.notes()
    );
    assert_eq!(p.entry("p1/alpha0"), project(BANKS).entry("p1/alpha0"));
}
