//! Numbers as a person writes them.

use crate::{Matrix, Vector};

pub fn number(text: &str) -> Option<f64> {
    let value = match text.split_once('/') {
        Some((above, below)) => above.parse::<f64>().ok()? / below.parse::<f64>().ok()?,
        None => text.parse().ok()?,
    };
    value.is_finite().then_some(value)
}

/// As many numbers or fractions, with blanks, commas or semicolons between them.
pub fn numbers<const N: usize>(text: &str) -> Result<[f64; N], String> {
    let parts = text.split(|c: char| c.is_whitespace() || matches!(c, ',' | ';'));
    let found: Option<Vec<f64>> = parts.filter(|own| !own.is_empty()).map(number).collect();
    let found = found.and_then(|own| own.try_into().ok());
    found.ok_or_else(|| format!("“{text}” is not {N} numbers"))
}

/// a b c α β γ
pub fn cell(text: &str) -> Result<[f64; 6], String> {
    numbers(text)
}

/// Whole numbers, one for each wave.
pub fn orders(text: &str) -> Result<Vec<i32>, String> {
    let parts = text.split(|c: char| c.is_whitespace() || c == ',');
    let found: Option<Vec<i32>> = (parts.filter(|own| !own.is_empty()))
        .map(|own| own.parse().ok())
        .collect();
    let found = found.filter(|own| !own.is_empty());
    found.ok_or_else(|| format!("“{text}” are no whole numbers"))
}

pub fn vector(text: &str) -> Result<Vector, String> {
    numbers(text)
}

/// Row by row, `0 1 0; 1 0 0; 0 0 -1`.
pub fn matrix(text: &str) -> Result<Matrix, String> {
    let own: [f64; 9] = numbers(text)?;
    Ok(std::array::from_fn(|i| {
        std::array::from_fn(|j| own[3 * i + j])
    }))
}

/// A whole number or a fraction of small ones where it is one.
pub fn fraction(value: f64) -> String {
    let near = |n: &i32| {
        let above = value * f64::from(*n);
        (above - above.round()).abs() < 1.0e-6
    };
    // Origins of subgroups have such large ones; a value that a person typed seldom does.
    let exact = |n: &i32| {
        let above = value * f64::from(*n);
        (above - above.round()).abs() < 1.0e-9
    };
    match (1..=30).find(near).or_else(|| (31..=144).find(exact)) {
        Some(1) => format!("{}", value.round() as i64),
        Some(n) => format!("{}/{n}", (value * f64::from(n)).round() as i64),
        None => format!("{value:.4}"),
    }
}

/// As [`matrix`] reads them.
pub fn rows(m: &Matrix) -> String {
    m.map(|row| row.map(fraction).join(" ")).join("; ")
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fractions_and_rows() {
        let own = matrix("0 1 0; -1/2, 0 0;0 0 1.5").unwrap();
        assert_eq!(own, [[0.0, 1.0, 0.0], [-0.5, 0.0, 0.0], [0.0, 0.0, 1.5]]);
        assert_eq!(rows(&own), "0 1 0; -1/2 0 0; 0 0 3/2");
        assert_eq!(fraction(0.12345), "0.1235");
        assert!(vector("1 0").is_err() && vector("1 0 1/0").is_err() && vector("1 0 x").is_err());
    }
}
