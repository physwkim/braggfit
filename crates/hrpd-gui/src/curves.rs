//! Scattering curves of atoms as one line of text.

use hrpd_engine::FormFactor;

use crate::cells::{number, parse_value};

pub const EXAMPLE: &str = "O1: gaussians 3 13.3, 2.3 5.7 + 0.25 is Σ a exp(−b s²) + c with s = \
                           sin θ/λ; O1: table 0 8, 0.5 2.3, 2 0.5 has pairs of s and f₀";

pub fn text(label: &str, curve: &FormFactor) -> String {
    let pairs = |pairs: &[[f64; 2]]| {
        let pairs: Vec<String> = pairs
            .iter()
            .map(|[a, b]| format!("{} {}", number(*a), number(*b)))
            .collect();
        pairs.join(", ")
    };
    match curve {
        FormFactor::Gaussians { terms, constant } => {
            let constant = number(*constant);
            format!("{label}: gaussians {} + {constant}", pairs(terms))
        }
        FormFactor::Table(table) => format!("{label}: table {}", pairs(table)),
    }
}

/// Reads what [`text`] writes.
pub fn parse(text: &str) -> Result<(String, FormFactor), String> {
    let form = || format!("“{text}” is not of the form {EXAMPLE}");
    let pairs = |text: &str| -> Result<Vec<[f64; 2]>, String> {
        let pair = |pair: &str| {
            let mut numbers = pair.split_whitespace();
            match (numbers.next(), numbers.next(), numbers.next()) {
                (Some(a), Some(b), None) => Ok([parse_value(a)?, parse_value(b)?]),
                _ => Err(form()),
            }
        };
        text.split(',').map(pair).collect()
    };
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

#[cfg(test)]
mod tests {
    use super::*;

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
