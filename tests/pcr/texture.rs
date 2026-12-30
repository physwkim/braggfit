use braggfit::pcr::{Geometry, Input, Options, Pcr, convert_with};

const SINGLE: &str = include_str!("data/two-phases.pcr");
const END: &str = "   161.00     0.00     0.00     0.00     0.00     0.00     0.00     0.00\n";
const CUBIC: &str = "     0.00     0.00     0.00     0.00     0.00     0.00     0.00     0.00\n\
                     Hexagonal\n";

/// The fixture with a series for each phase, `Nterms` ahead of the terms.
fn text(cubic: &str, hexagonal: &str) -> String {
    let mut text = SINGLE.to_owned();
    for (old, new) in [
        ("2   4   1   1   1", "2   4   1   1   4".to_owned()),
        (
            CUBIC,
            CUBIC.replace("Hexagonal", &format!("{cubic}Hexagonal")),
        ),
        (
            END,
            format!("{}{hexagonal}", END.replace("161.00", "  0.00")),
        ),
    ] {
        assert_eq!(text.matches(old).count(), 1, "{old}");
        text = text.replace(old, &new);
    }
    text
}

fn attempt(text: &str, geometry: Geometry) -> Result<toml::Table, String> {
    let input = Input {
        geometry: Some(geometry),
        ..Input::default()
    };
    let pcr = Pcr::parse(text).unwrap().pcr;
    match convert_with(&pcr, &[input], &Options::default()) {
        Ok(conversion) => Ok(conversion.files[0].1.parse().unwrap()),
        Err(issues) => Err(issues.iter().map(|issue| format!("{issue}\n")).collect()),
    }
}

fn near(toml: &toml::Table, name: &str, value: f64) {
    let found = toml["parameters"][name]["value"].as_float().unwrap();
    assert!(
        (found - value).abs() < 1.0e-6,
        "{name}: {found} for {value}"
    );
}

const NONE: &str = " 4 1\n 4 1 0.0 0.0\n";

#[test]
fn a_series_becomes_the_harmonics_of_a_plate() {
    let own = " 6 3\n 2 1 0.10 161.0\n 4 1 -0.20 0.0\n 6 2 0.05 0.0\n";
    let toml = attempt(&text(NONE, own), Geometry::Plate).unwrap();
    assert!(toml["specimen"].get("plate").is_some());
    let phases = toml["phase"].as_array().unwrap();
    assert!(phases[0].get("texture_order").is_none());
    assert_eq!(phases[1]["texture_order"].as_integer(), Some(6));
    near(&toml, "Hexagonal/texture_2_0", 0.1);
    near(&toml, "Hexagonal/texture_4_0", -0.2);
    near(&toml, "Hexagonal/texture_6_0", 0.0);
    let free = |name: &str| toml["parameters"][name].get("refine").is_some();
    assert!(free("Hexagonal/texture_2_0"));
    assert!(!free("Hexagonal/texture_4_0"));
}

/// About the axis of a turning specimen the share of degree l in what is seen is P_l(0).
#[test]
fn in_a_capillary_the_series_is_about_the_spindle() {
    let own = " 4 2\n 2 1 0.10 0.0\n 4 1 -0.30 0.0\n";
    let toml = attempt(&text(NONE, own), Geometry::Capillary).unwrap();
    assert!(toml["specimen"].get("capillary").is_some());
    near(&toml, "Hexagonal/texture_2_0", -0.2);
    near(&toml, "Hexagonal/texture_4_0", -0.8);
}

#[test]
fn a_harmonic_that_the_class_does_not_have_is_refused() {
    for (own, reason) in [
        (" 4 1\n 4 2 0.1 0.0\n", "has 1 harmonics of degree 4, not 2"),
        (" 4 1\n 3 1 0.1 0.0\n", "no harmonic 3 1"),
        (" 4 2\n 2 1 0.1 0.0\n 2 1 0.2 0.0\n", "2 1 is there twice"),
    ] {
        let refused = attempt(&text(NONE, own), Geometry::Plate).unwrap_err();
        assert!(refused.contains(reason), "{refused}");
    }
}

#[test]
fn a_series_is_written_as_it_was_read() {
    let own = " 4 2\n 2 1 0.10 161.0\n 4 1 -0.30 0.0\n";
    let pcr = Pcr::parse(&text(NONE, own)).unwrap().pcr;
    let again = Pcr::parse(&pcr.to_string()).unwrap().pcr;
    assert_eq!(pcr.to_string(), again.to_string());
    assert!(pcr.to_string().contains("\n 4 2\n 2 1 "));
}

/// The second phase of the fixture with `Nor`, its axis, `Pref1 Pref2` and their codes, and each
/// phase with the lines that come after them.
fn poles(nor: i32, axis: &str, pref: &str, codes: &str, after: [&str; 2]) -> String {
    let mut text = SINGLE.to_owned();
    let head = text.rfind("0   0 0.0 0.0 1.0").unwrap() + 5;
    text.replace_range(head..head + 12, axis);
    for (old, new) in [
        ("2   4   1   1   1", format!("2   4   1   1   {nor}")),
        (
            CUBIC,
            CUBIC.replace("Hexagonal", &format!("{}Hexagonal", after[0])),
        ),
        ("  0.90000  0.00000", pref.to_owned()),
        (
            END,
            format!("{}{}", END.replace("   161.00     0.00", codes), after[1]),
        ),
    ] {
        assert_eq!(text.matches(old).count(), 1, "{old}");
        text = text.replace(old, &new);
    }
    text
}

fn is_free(toml: &toml::Table, name: &str) -> bool {
    toml["parameters"][name].get("refine").is_some()
}

fn whole(value: &toml::Value) -> Vec<i64> {
    let items = value.as_array().unwrap().iter();
    items.map(|v| v.as_integer().unwrap()).collect()
}

#[test]
fn an_untextured_part_is_a_share() {
    let text = poles(1, " 1.0 0.5 2.3", " 0.7 0.3", " 161.0 -171.0", [""; 2]);
    let text = text.replace("     16 ", "     17 ");
    let toml = attempt(&text, Geometry::Plate).unwrap();
    let texture = &toml["phase"][1]["texture"];
    assert_eq!(texture["density"].as_str(), Some("march"));
    assert!(texture.get("rest").is_none());
    assert_eq!(whole(&texture["parts"][0]["direction"]), [10, 5, 23]);
    near(&toml, "Hexagonal/pole1", 0.7);
    near(&toml, "Hexagonal/pole_share1", 0.7);
    assert!(is_free(&toml, "Hexagonal/pole1"));
}

/// The mean over the sphere of exp(2 α²), here by the midpoints of steps in α, goes to the scale.
#[test]
fn the_mean_of_the_exponential_function_goes_to_the_scale() {
    let scale = |toml: &toml::Table| {
        let scale = &toml["parameters"]["Hexagonal/scale"]["value"];
        scale.as_float().unwrap()
    };
    let of = |pref: &str| {
        let text = poles(0, " 0.0 0.0 1.0", pref, "     0.00     0.00", [""; 2]);
        attempt(&text, Geometry::Plate).unwrap()
    };
    let none = of(" 0.8 0.4");
    assert!(none["phase"][1].get("texture").is_none());
    let step = std::f64::consts::FRAC_PI_2 / 1.0e4;
    let steps = (0..10_000).map(|i| (f64::from(i) + 0.5) * step);
    let mean: f64 = steps.map(|a| (2.0 * a * a).exp() * a.sin() * step).sum();
    let toml = of(" 2.0 0.4");
    let sum = 0.4 + 0.6 * mean;
    assert!((scale(&toml) / scale(&none) / sum - 1.0).abs() < 1.0e-6);
    near(&toml, "Hexagonal/pole1", 2.0);
    near(&toml, "Hexagonal/pole_share1", 0.6 * mean / sum);
    let oriented = of(" 150.0 0.0");
    assert_eq!(whole(&oriented["phase"][1]["oriented"]), [0, 0, 1]);
}

#[test]
fn the_last_of_several_directions_has_what_is_left() {
    let own = " 2\n 0 0 1 0.7 161.0 0.6 0.0\n 1 1 0 1.4 0.0 0.9 0.0\n";
    let one = " 1\n 0 0 1 1.0 0.0 1.0 0.0\n";
    let codes = "     0.00     0.00";
    let of = |nor, [one, own]: [&str; 2]| poles(nor, " 0.0 0.0 1.0", " 0.0 0.0", codes, [one, own]);
    let text = of(2, [one, own]);
    let toml = attempt(&text, Geometry::Plate).unwrap();
    let texture = &toml["phase"][1]["texture"];
    assert_eq!(texture["axis"].as_str(), Some("scattering_vector"));
    assert_eq!(whole(&texture["rest"]["direction"]), [1, 1, 0]);
    near(&toml, "Hexagonal/pole_share1", 0.6);
    near(&toml, "Hexagonal/pole2", 1.4);
    assert!(is_free(&toml, "Hexagonal/pole1"));

    let with_steps = own.replacen(" 2", " 2 30", 1);
    let text = of(3, [one, &with_steps]);
    let toml = attempt(&text, Geometry::Plate).unwrap();
    let axis = |i: usize, key: &str| toml["phase"][i][key]["axis"].as_str();
    assert_eq!(
        (axis(0, "march"), axis(1, "texture")),
        (Some("beam"), Some("beam"))
    );

    let pcr = Pcr::parse(&text).unwrap().pcr;
    let again = Pcr::parse(&pcr.to_string()).unwrap().pcr;
    assert_eq!(pcr.to_string(), again.to_string());
    assert!(pcr.to_string().contains("\n 2 30\n"));
}
