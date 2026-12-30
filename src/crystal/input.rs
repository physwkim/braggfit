//! Numbers as a person writes them.

use crate::crystal::lattice::{inverse, product};
use crate::crystal::{Matrix, Vector};

pub fn number(text: &str) -> Option<f64> {
    let value = match text.split_once('/') {
        Some((above, below)) => above.parse::<f64>().ok()? / below.parse::<f64>().ok()?,
        None => text.parse().ok()?,
    };
    value.is_finite().then_some(value)
}

/// Numbers or fractions with blanks, commas or semicolons between them.
pub fn list(text: &str) -> Result<Vec<f64>, String> {
    let parts = text.split(|c: char| c.is_whitespace() || matches!(c, ',' | ';'));
    let found: Option<Vec<f64>> = parts.filter(|own| !own.is_empty()).map(number).collect();
    found.ok_or_else(|| format!("“{text}” is not a list of numbers"))
}

/// As many as are asked for.
pub fn numbers<const N: usize>(text: &str) -> Result<[f64; N], String> {
    let found = list(text).ok().and_then(|own| own.try_into().ok());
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

/// Row by row, `0 1 0; 1 0 0; 0 0 -1`, or by a name: `I` and `-I`, axes as `b a -c` or
/// `a+b -1/2a c`, and two lattices as `P F`, which takes the axes of the first to a cell of the
/// second.
pub fn matrix(text: &str) -> Result<Matrix, String> {
    if let Some(own) = named(text) {
        return Ok(own);
    }
    let own: [f64; 9] = numbers(text)?;
    Ok(std::array::from_fn(|i| {
        std::array::from_fn(|j| own[3 * i + j])
    }))
}

fn named(text: &str) -> Option<Matrix> {
    let parts = text.split(|c: char| c.is_whitespace() || matches!(c, ',' | ';'));
    let parts: Vec<_> = parts.filter(|own| !own.is_empty()).collect();
    match parts[..] {
        ["I"] => Some(UNIT),
        ["-I"] => Some(UNIT.map(|row| row.map(|v| -v))),
        [from, to] => Some(product(&inverse(&primitive(to)?), &primitive(from)?)),
        [a, b, c] => Some([sum(a)?, sum(b)?, sum(c)?]),
        _ => None,
    }
}

const UNIT: Matrix = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];

/// Axes of a right-handed primitive cell in those of the centred one.
fn primitive(lattice: &str) -> Option<Matrix> {
    let own = |rows: [[i8; 3]; 3], below: f64| rows.map(|row| row.map(|v| f64::from(v) / below));
    Some(match lattice {
        "P" => UNIT,
        "A" => own([[2, 0, 0], [0, 1, -1], [0, 1, 1]], 2.0),
        "B" => own([[1, 0, -1], [0, 2, 0], [1, 0, 1]], 2.0),
        "C" => own([[1, -1, 0], [1, 1, 0], [0, 0, 2]], 2.0),
        "I" => own([[-1, 1, 1], [1, -1, 1], [1, 1, -1]], 2.0),
        "F" => own([[0, 1, 1], [1, 0, 1], [1, 1, 0]], 2.0),
        "R_obv" => own([[2, 1, 1], [-1, 1, 1], [-1, -2, 1]], 3.0),
        "R_rev" => own([[1, -1, 1], [1, 2, 1], [-2, -1, 1]], 3.0),
        _ => return None,
    })
}

/// `a`, `-b`, `a+1/2c`
fn sum(text: &str) -> Option<Vector> {
    let mut found = [0.0; 3];
    let mut rest = text;
    while !rest.is_empty() {
        let end = rest.find(['a', 'b', 'c'])?;
        let axis = usize::from(rest.as_bytes()[end] - b'a');
        found[axis] += match rest[..end].trim_end_matches('*') {
            "" if rest.len() == text.len() => 1.0,
            "+" => 1.0,
            "-" => -1.0,
            own if rest.len() == text.len() || own.starts_with(['+', '-']) => number(own)?,
            _ => return None,
        };
        rest = &rest[end + 1..];
    }
    Some(found)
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
        let axes = matrix("a+1/2c, -b -2a-c").unwrap();
        assert_eq!(rows(&axes), "1 0 1/2; 0 -1 0; -2 0 -1");
        assert!(matrix("a b").is_err() && matrix("a b 2").is_err() && matrix("a2b b c").is_err());
        assert_eq!(rows(&matrix("P F").unwrap()), "-1 1 1; 1 -1 1; 1 1 -1");
        for lattice in ["P", "A", "B", "C", "I", "F", "R_obv", "R_rev"] {
            let there = matrix(&format!("P {lattice}")).unwrap();
            let back = matrix(&format!("{lattice} P")).unwrap();
            assert_eq!(rows(&product(&there, &back)), "1 0 0; 0 1 0; 0 0 1");
            let whole = there
                .iter()
                .flatten()
                .all(|v| (v - v.round()).abs() < 1.0e-9);
            assert!(
                whole && crate::crystal::lattice::determinant(&there) > 0.9,
                "{lattice}"
            );
        }
        assert!(vector("1 0").is_err() && vector("1 0 1/0").is_err() && vector("1 0 x").is_err());
    }
}
