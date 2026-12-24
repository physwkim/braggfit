//! Numbers as a person writes them.

use crate::{Matrix, Vector};

fn number(text: &str) -> Option<f64> {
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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fractions_and_rows() {
        let own = matrix("0 1 0; -1/2, 0 0;0 0 1.5").unwrap();
        assert_eq!(own, [[0.0, 1.0, 0.0], [-0.5, 0.0, 0.0], [0.0, 0.0, 1.5]]);
        assert!(vector("1 0").is_err() && vector("1 0 1/0").is_err() && vector("1 0 x").is_err());
    }
}
