//! Numbers as people read them.

/// `value` with its uncertainty in brackets, to two digits of the uncertainty below 20.
pub fn with_esd(value: f64, esd: Option<f64>) -> String {
    rounded(value, esd, 0)
}

/// With `least` or more decimal places if there is an uncertainty; otherwise to seven digits, or to
/// one more than `least`.
pub fn rounded(value: f64, esd: Option<f64>, least: i32) -> String {
    // Where symmetry fixes a value, its uncertainty is what rounding left of zero.
    let least_esd = 1e-12 * value.abs();
    let Some(esd) = esd.filter(|esd| esd.is_finite() && *esd > least_esd) else {
        return significant(value, 7.max(least + 1));
    };
    let mut places = -(esd.log10().floor() as i32);
    let digits = |places: i32| (esd * 10f64.powi(places)).round();
    if digits(places) < 2.0 || digits(places) >= 10.0 {
        places += 1;
    }
    let places = places.max(least);
    format!("{value:.*}({})", places as usize, digits(places))
}

/// For people: seven significant digits at most.
pub fn number(value: f64) -> String {
    significant(value, 7)
}

fn significant(value: f64, digits: i32) -> String {
    if value == 0.0 || !value.is_finite() {
        return value.to_string();
    }
    let rounded: f64 = format!("{value:.*e}", digits as usize - 1)
        .parse()
        .unwrap_or(value);
    match rounded.abs() {
        1e-4..1e9 => rounded.to_string(),
        _ => format!("{rounded:e}"),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_value_without_an_esd_has_no_digits_of_the_machine() {
        for (value, short, long) in [
            (0.999_840_000_000_000_1, "0.99984", "0.99984"),
            (1.0 / 3.0, "0.3333333", "0.3333333333333"),
            (-2.0 / 3.0, "-0.6666667", "-0.6666666666667"),
            (90.0, "90", "90"),
            (0.0, "0", "0"),
            (1.25e-5, "1.25e-5", "1.25e-5"),
        ] {
            assert_eq!(with_esd(value, None), short);
            assert_eq!(rounded(value, Some(0.0), 12), long);
        }
        assert_eq!(with_esd(0.999_84, Some(0.0012)), "0.9998(12)");
        assert_eq!(with_esd(79.781_010_740_979, Some(4e-19)), "79.78101");
        assert_eq!(with_esd(0.0, Some(0.0012)), "0.0000(12)");
    }
}
