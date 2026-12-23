use hrpd_pcr::{Geometry, Input, Options, Pcr, convert_with};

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
