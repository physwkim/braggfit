//! Numbers as people read them.

/// `value` with its uncertainty in brackets, to two digits of the uncertainty below 20.
pub fn with_esd(value: f64, esd: Option<f64>) -> String {
    rounded(value, esd, 0)
}

/// With `least` or more decimal places if there is an uncertainty.
pub fn rounded(value: f64, esd: Option<f64>, least: i32) -> String {
    let Some(esd) = esd.filter(|esd| esd.is_finite() && *esd > 0.0) else {
        return value.to_string();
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
    if value == 0.0 || !value.is_finite() {
        return value.to_string();
    }
    let rounded: f64 = format!("{value:.6e}").parse().unwrap_or(value);
    match rounded.abs() {
        1e-4..1e9 => rounded.to_string(),
        _ => format!("{rounded:e}"),
    }
}
