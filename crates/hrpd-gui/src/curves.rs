//! Scattering curves and scattering lengths of atoms as one line of text.

use hrpd_engine::{FormFactor, ScatteringLength, Shell};

use crate::cells::{number, parse_value};

pub const EXAMPLE: &str = "O1: gaussians 3 13.3, 2.3 5.7 + 0.25 is Σ a exp(−b s²) + c with s = \
                           sin θ/λ; O1: table 0 8, 0.5 2.3, 2 0.5 has pairs of s and f₀";

pub const LENGTH: &str = "O1: 5.803 is a scattering length in fm; Gd1: 6.5 - 13.82i has an \
                          imaginary part, negative where the nucleus absorbs";

pub const SHELL: &str = "C1: 3.55 10 spreads the atom over a sphere of 3.55 Å about its site, with \
                         harmonics up to order 10; C1: 3.55 spreads it evenly";

pub const ANOMALOUS: &str = "Pb1: -4 8.5 is f′ and f″ in electrons for every emission line; \
                             Pb1: -4 8.5, -3.9 8.4 has a pair for each line";

pub const ANOMALOUS_OF_ENERGIES: &str = "Pb1: -4 8.5 is f′ and f″ in electrons at every energy";

pub fn anomalous_text(label: &str, by_line: &[[f64; 2]]) -> String {
    format!("{label}: {}", pairs_text(by_line))
}

/// Reads what [`anomalous_text`] writes.
pub fn parse_anomalous(text: &str) -> Result<(String, Vec<[f64; 2]>), String> {
    let form = || format!("“{text}” is not of the form {ANOMALOUS}");
    let (label, pairs) = text.split_once(':').ok_or_else(form)?;
    match (label.trim(), parse_pairs(pairs)) {
        ("", _) | (_, None) => Err(form()),
        (label, Some(pairs)) => Ok((label.to_owned(), pairs)),
    }
}

fn pairs_text(pairs: &[[f64; 2]]) -> String {
    let pairs: Vec<String> = pairs
        .iter()
        .map(|[a, b]| format!("{} {}", number(*a), number(*b)))
        .collect();
    pairs.join(", ")
}

pub fn parse_pairs(text: &str) -> Option<Vec<[f64; 2]>> {
    let pair = |pair: &str| {
        let mut numbers = pair.split_whitespace();
        match (numbers.next(), numbers.next(), numbers.next()) {
            (Some(a), Some(b), None) => Some([parse_value(a).ok()?, parse_value(b).ok()?]),
            _ => None,
        }
    };
    text.split(',').map(pair).collect()
}

pub fn text(label: &str, curve: &FormFactor) -> String {
    match curve {
        FormFactor::Gaussians { terms, constant } => {
            let constant = number(*constant);
            format!("{label}: gaussians {} + {constant}", pairs_text(terms))
        }
        FormFactor::Table(table) => format!("{label}: table {}", pairs_text(table)),
    }
}

/// Reads what [`text`] writes.
pub fn parse(text: &str) -> Result<(String, FormFactor), String> {
    let form = || format!("“{text}” is not of the form {EXAMPLE}");
    let pairs = |text: &str| parse_pairs(text).ok_or_else(form);
    let (label, curve) = text.split_once(':').ok_or_else(form)?;
    let (kind, numbers) = curve.trim().split_once(' ').ok_or_else(form)?;
    let curve = match kind {
        "gaussians" => {
            let (terms, constant) = numbers.rsplit_once(" + ").unwrap_or((numbers, "0"));
            FormFactor::Gaussians {
                terms: pairs(terms)?,
                constant: parse_value(constant)?,
            }
        }
        "table" => FormFactor::Table(pairs(numbers)?),
        _ => return Err(form()),
    };
    match label.trim() {
        "" => Err(form()),
        label => Ok((label.to_owned(), curve)),
    }
}

pub fn length_text(label: &str, length: ScatteringLength) -> String {
    let ScatteringLength { real, imaginary } = length;
    let real = number(real);
    match imaginary {
        0.0 => format!("{label}: {real}"),
        _ => {
            let sign = if imaginary < 0.0 { '-' } else { '+' };
            format!("{label}: {real} {sign} {}i", number(imaginary.abs()))
        }
    }
}

pub fn shell_text(label: &str, shell: &Shell) -> String {
    format!("{label}: {} {}", number(shell.radius), shell.order)
}

/// Reads what [`shell_text`] writes, or without the order an even density.
pub fn parse_shell(text: &str) -> Result<(String, Shell), String> {
    let form = || format!("“{text}” is not of the form {SHELL}");
    let (label, numbers) = text.split_once(':').ok_or_else(form)?;
    let numbers: Vec<&str> = numbers.split_whitespace().collect();
    let (radius, order) = match numbers[..] {
        [radius] => (radius, "0"),
        [radius, order] => (radius, order),
        _ => return Err(form()),
    };
    let radius = parse_value(radius).map_err(|_| form())?;
    let order = order.parse().map_err(|_| form())?;
    match label.trim() {
        "" => Err(form()),
        label => Ok((label.to_owned(), Shell { radius, order })),
    }
}

/// Reads what [`length_text`] writes, with or without spaces.
pub fn parse_length(text: &str) -> Result<(String, ScatteringLength), String> {
    let form = || format!("“{text}” is not of the form {LENGTH}");
    let (label, length) = text.split_once(':').ok_or_else(form)?;
    let label = label.trim();
    if label.is_empty() {
        return Err(form());
    }
    let length = length.trim().replace('−', "-");
    let Some(whole) = length.strip_suffix('i') else {
        let real = parse_value(&length).map_err(|_| form())?;
        return Ok((label.to_owned(), real.into()));
    };
    // The sign between the parts or at the start, not that of an exponent.
    let sign = whole
        .char_indices()
        .rev()
        .find(|&(at, c)| matches!(c, '+' | '-') && !whole[..at].ends_with(['e', 'E']));
    let part = |text: &str| parse_value(text).map_err(|_| form());
    let (real, imaginary) = match sign {
        Some((at, sign)) => {
            let size = part(&whole[at + 1..])?;
            let real = whole[..at].trim();
            let real = if real.is_empty() { 0.0 } else { part(real)? };
            (real, if sign == '-' { -size } else { size })
        }
        None => (0.0, part(whole)?),
    };
    Ok((label.to_owned(), [real, imaginary].into()))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_shell_is_a_radius_and_an_order() {
        let (label, shell) = parse_shell("C1: 3.55 10").unwrap();
        assert_eq!(shell_text(&label, &shell), "C1: 3.55 10");
        assert_eq!(parse_shell("C1: 3.55").unwrap().1.order, 0);
        for wrong in ["3.55 10", ": 3.55 10", "C1: 3.55 1.5", "C1: 1 2 3", "C1:"] {
            assert!(
                parse_shell(wrong)
                    .unwrap_err()
                    .contains("is not of the form")
            );
        }
    }

    #[test]
    fn what_is_written_is_read_again() {
        for line in [
            "O1: gaussians 3 13.3, 2.3 5.7 + 0.25",
            "O1: gaussians 3 13.3 + -1",
            "O1: table 0 8, 0.5 2.3, 2 0.5",
        ] {
            let (label, curve) = parse(line).unwrap();
            assert_eq!(text(&label, &curve), line);
        }
        let (_, curve) = parse("O: gaussians 3 1").unwrap();
        assert_eq!(text("O", &curve), "O: gaussians 3 1 + 0");
    }

    #[test]
    fn a_length_is_read_as_it_is_written() {
        for line in [
            "O1: 5.803",
            "H1: -3.739",
            "Gd1: 6.5 - 13.82i",
            "X: -1 + 0.5i",
        ] {
            let (label, length) = parse_length(line).unwrap();
            assert_eq!(length_text(&label, length), line);
        }
        for (line, expected) in [
            ("O1:5-2i", [5.0, -2.0]),
            ("O1: 1e-3 + 2e-4i", [1e-3, 2e-4]),
            ("O1: -2i", [0.0, -2.0]),
            ("O1: 5 − 2i", [5.0, -2.0]),
        ] {
            assert_eq!(parse_length(line).unwrap().1, expected.into(), "{line}");
        }
        for line in [
            "",
            "O1",
            "O1:",
            ": 5",
            "O1: i",
            "O1: 5 + i2",
            "O1: 5 2",
            "O1: 5 2i",
            "O1: 5 - - 2i",
            "O1: 5 + 2",
        ] {
            assert!(parse_length(line).is_err(), "{line}");
        }
    }

    #[test]
    fn f_prime_and_f_double_prime_are_read_as_they_are_written() {
        for line in ["Pb1: -4 8.5", "Pb1: -4 8.5, -3.9 8.4"] {
            let (label, pairs) = parse_anomalous(line).unwrap();
            assert_eq!(anomalous_text(&label, &pairs), line);
        }
        for line in [
            "",
            "Pb1",
            "Pb1:",
            ": 1 2",
            "Pb1: 1",
            "Pb1: 1 2 3",
            "Pb1: 1 2,",
        ] {
            assert!(parse_anomalous(line).is_err(), "{line}");
        }
    }

    #[test]
    fn what_is_no_curve_is_refused() {
        for line in [
            "",
            "O1",
            "O1: table",
            "O1: table 1",
            "O1: spline 1 2",
            ": table 0 1, 1 1",
        ] {
            assert!(parse(line).is_err(), "{line}");
        }
    }
}
