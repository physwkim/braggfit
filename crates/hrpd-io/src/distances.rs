//! Files of G(r) with the settings of PDFgetX2, PDFgetX3 or PDFgetN3 before the points, which are
//! r and G, or r, G and the uncertainties of both.

use std::path::Path;

use crate::{PatternError, Row};

/// What a file of G(r) says besides the points.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Distances {
    /// Å⁻¹, where the measurement was cut off.
    pub qmax: Option<f64>,
    /// In the words of [`crate::Azint::probe`].
    pub probe: Option<&'static str>,
}

impl Distances {
    /// `None` for a file that is not known to be of G(r): one with the name `.gr`, or with the
    /// settings of such a program.
    #[must_use]
    pub fn of(path: &Path) -> Option<Self> {
        let named = path
            .extension()
            .is_some_and(|own| own.eq_ignore_ascii_case("gr"));
        let text = std::fs::read(path).ok()?;
        let text = String::from_utf8_lossy(&text);
        let start = start(&text);
        (named || start.is_some()).then(|| Self::said(&text, start.unwrap_or(0)))
    }

    fn said(text: &str, start: usize) -> Self {
        let mut own = Self::default();
        for line in text.lines().take(start) {
            let line = line.replace('=', " = ");
            let words: Vec<&str> = line.split_whitespace().collect();
            for three in words.windows(3) {
                match three {
                    ["qmax", "=", value] => {
                        let value = value.parse().ok();
                        own.qmax = value.filter(|q: &f64| q.is_finite() && *q > 0.0);
                    }
                    ["mode", "=", "xray"] => own.probe = Some("x-ray"),
                    ["mode", "=", "neutron"] => own.probe = Some("neutron"),
                    _ => {}
                }
            }
        }
        own
    }
}

fn numbers(line: &str) -> Option<Vec<f64>> {
    let words = line.split_whitespace();
    words.map(|word| word.parse().ok()).collect()
}

/// The index of the line that the points start at or after.
fn start(text: &str) -> Option<usize> {
    let marked = |line: &str| {
        line.strip_prefix('#')
            .is_some_and(|rest| rest.trim_matches('#').trim() == "start data")
    };
    if let Some(index) = text.lines().position(marked) {
        return Some(index + 1);
    }
    let first = text.lines().find(|line| !line.trim().is_empty())?;
    let point = |line| numbers(line).is_some_and(|values| values.len() > 1);
    (first.trim() == "[DEFAULT]")
        .then(|| text.lines().position(point))
        .flatten()
}

/// `None` for text without the settings of such a program.
pub(crate) fn rows(text: &str) -> Option<Result<Vec<Row>, PatternError>> {
    let start = start(text)?;
    let lines = text.lines().enumerate().skip(start);
    let lines = lines.filter(|(_, line)| !line.trim().is_empty() && !line.starts_with('#'));
    let rows = lines.map(|(index, line)| match numbers(line).as_deref() {
        Some([r, g, _, sigma]) => Ok((index + 1, vec![*r, *g, *sigma])),
        Some([r, g]) => Ok((index + 1, vec![*r, *g])),
        _ => Err(PatternError::Line {
            line: index + 1,
            reason: "expected r and G, or these and the uncertainties of both",
        }),
    });
    Some(rows.collect::<Result<Vec<Row>, _>>().map(|mut rows| {
        if rows.iter().all(|(_, row)| row.get(2) == Some(&0.0)) {
            rows.iter_mut().for_each(|(_, row)| row.truncate(2));
        }
        rows
    }))
}
