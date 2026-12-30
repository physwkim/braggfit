use crate::magnetic::{Error, RadialIntegral};
use std::collections::BTreeMap;

/// Radial integrals of ions, from a file that the user supplies: BraggFit ships none.
///
/// The file has one integral on a line, `ion n A a B b C c D`, with n = 0, 2, 4 or 6 and a, b, c
/// in Å²; `#` starts a comment. It may instead be neutronpy's `magnetic_form_factors.json`, which
/// `scripts/fetch-magnetic-form-factors.sh` downloads: an object of ions with lists `j0`, `j2`, …
/// of A, a, B, b, C, c, D and, for most ions, the error of the fit.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Table(BTreeMap<(Ion, u8), RadialIntegral>);

/// Element in small letters, and charge.
type Ion = (String, i32);

impl Table {
    pub fn parse(text: &str) -> Result<Self, Error> {
        if text.trim_start().starts_with('{') {
            Self::from_json(text)
        } else {
            Self::from_lines(text)
        }
    }

    /// ⟨jₙ⟩ of an ion written `Mn2+`, `Mn+2` or `MN2`; `Mn` is the neutral atom.
    pub fn integral(&self, ion: &str, order: u8) -> Result<RadialIntegral, Error> {
        key(ion)
            .and_then(|ion| self.0.get(&(ion, order)))
            .copied()
            .ok_or_else(|| Error::MissingIntegral {
                ion: ion.to_owned(),
                order,
            })
    }

    fn from_lines(text: &str) -> Result<Self, Error> {
        let mut table = Self::default();
        for (number, line) in text.lines().enumerate() {
            let line = line.split('#').next().unwrap_or_default();
            let mut words = line.split_whitespace();
            let Some(ion) = words.next() else { continue };
            let entry = || Error::Table(format!("line {}", number + 1));
            let order: u8 = words
                .next()
                .and_then(|n| n.parse().ok())
                .ok_or_else(entry)?;
            let values: Result<Vec<f64>, _> = words.map(str::parse).collect();
            let values: [f64; 7] = values
                .ok()
                .and_then(|values| values.try_into().ok())
                .ok_or_else(entry)?;
            table.insert(ion, order, values).ok_or_else(entry)?;
        }
        Ok(table)
    }

    fn from_json(text: &str) -> Result<Self, Error> {
        let ions: BTreeMap<String, BTreeMap<String, Vec<f64>>> =
            serde_json::from_str(text).map_err(|e| Error::Table(e.to_string()))?;
        let mut table = Self::default();
        for (ion, integrals) in &ions {
            for (name, values) in integrals {
                let entry = || Error::Table(format!("{name} of {ion}"));
                let order = name.strip_prefix('j').and_then(|n| n.parse().ok());
                let order = order.ok_or_else(entry)?;
                let ([a, b, c, d, e, f, g] | [a, b, c, d, e, f, g, _]) = values[..] else {
                    return Err(entry());
                };
                table
                    .insert(ion, order, [a, b, c, d, e, f, g])
                    .ok_or_else(entry)?;
            }
        }
        Ok(table)
    }

    /// None for a name, an order or a number that cannot be, and for a second entry.
    fn insert(&mut self, ion: &str, order: u8, values: [f64; 7]) -> Option<()> {
        let [a, b, c, d, e, f, constant] = values;
        let is_order = matches!(order, 0 | 2 | 4 | 6);
        if !is_order || values.iter().any(|v| !v.is_finite()) {
            return None;
        }
        let integral = RadialIntegral {
            order,
            gaussians: [[a, b], [c, d], [e, f]],
            constant,
        };
        self.0
            .insert((key(ion)?, order), integral)
            .is_none()
            .then_some(())
    }
}

fn key(text: &str) -> Option<Ion> {
    let end = text
        .find(|c: char| !c.is_ascii_alphabetic())
        .unwrap_or(text.len());
    let (element, charge) = text.split_at(end);
    if element.is_empty() || element.len() > 2 {
        return None;
    }
    let digits = charge.trim_matches(['+', '-']);
    let signs = charge.len() - digits.len();
    let size: i32 = match (digits, signs) {
        ("", 0) => 0,
        ("", 1) => 1,
        (digits, 0 | 1) => digits.parse().ok()?,
        _ => return None,
    };
    let charge = if charge.contains('-') { -size } else { size };
    Some((element.to_ascii_lowercase(), charge))
}
