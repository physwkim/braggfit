//! Bound coherent scattering lengths of nuclei.

use serde::{Deserialize, Serialize};

use crate::engine::nuclides::{TabulatedLength, tabulated_length};
use crate::engine::{EngineError, Phase};

/// Bound coherent scattering length (fm), written as a number or as `[real, imaginary]`.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(from = "Written", into = "Written")]
pub struct ScatteringLength {
    pub real: f64,
    /// With either sign: tables print b = b′ − ib″ (Sears, Neutron News 3 (1992) 26) or b″ itself,
    /// and since every nucleus absorbs, only its size has a meaning.
    pub imaginary: f64,
}

#[derive(Serialize, Deserialize)]
#[serde(untagged)]
enum Written {
    Real(f64),
    Complex([f64; 2]),
}

impl From<f64> for ScatteringLength {
    fn from(real: f64) -> Self {
        [real, 0.0].into()
    }
}

impl From<[f64; 2]> for ScatteringLength {
    fn from([real, imaginary]: [f64; 2]) -> Self {
        Self { real, imaginary }
    }
}

impl From<Written> for ScatteringLength {
    fn from(written: Written) -> Self {
        match written {
            Written::Real(real) => real.into(),
            Written::Complex(both) => both.into(),
        }
    }
}

impl From<ScatteringLength> for Written {
    fn from(ScatteringLength { real, imaginary }: ScatteringLength) -> Self {
        match imaginary == 0.0 {
            true => Self::Real(real),
            false => Self::Complex([real, imaginary]),
        }
    }
}

pub(crate) struct Lengths {
    /// In fm by site, or why the phase cannot be calculated before some are given.
    pub by_site: Result<Vec<ScatteringLength>, String>,
    pub warnings: Vec<String>,
}

/// The length the phase gives for a site, or that of the isotope or the natural element in the table
/// of periodictable (Atominstitut der Österreichischen Universitäten).
pub(crate) fn lengths(phase: &Phase) -> Result<Lengths, EngineError> {
    let sites = &phase.structure.sites;
    for (label, ScatteringLength { real, imaginary }) in &phase.lengths {
        let finite = real.is_finite() && imaginary.is_finite();
        if !finite || !sites.iter().any(|site| site.site_id == *label) {
            return Err(EngineError::Unsupported(format!(
                "scattering length [{real}, {imaginary}] fm of {}/{label}: not a number or not an atom of the \
                 phase",
                phase.name
            )));
        }
    }
    let mut known = Vec::new();
    let mut told: Vec<(String, Vec<&str>)> = Vec::new();
    let mut refused = told.clone();
    for site in sites {
        if let Some(length) = phase.lengths.get(&site.site_id) {
            known.push(*length);
            continue;
        }
        let (what, list) = match tabulated_length(&site.element_symbol, site.isotope) {
            TabulatedLength::Agreed(length) => {
                known.push(length.into());
                continue;
            }
            TabulatedLength::Disputed(length, note) => {
                known.push(length.into());
                (note, &mut told)
            }
            TabulatedLength::Refused(reason) => (reason, &mut refused),
        };
        match list.iter_mut().find(|(other, _)| *other == what) {
            Some((_, labels)) => labels.push(site.site_id.as_str()),
            None => list.push((what, vec![site.site_id.as_str()])),
        }
    }
    let said = |list: &[(String, Vec<&str>)]| -> Vec<String> {
        let lines = list.iter();
        lines
            .map(|(what, labels)| format!("{}/{}: {what}", phase.name, labels.join(", ")))
            .collect()
    };
    let by_site = match refused.first() {
        None => Ok(known),
        Some((_, labels)) => Err(format!(
            "{}. Give the length of each of these atoms at your wavelength in fm: in the window as \
             the length of the atom, in an input file as lengths = {{ {} = [real, imaginary] }} \
             under [[phase]], over MCP as scattering_lengths",
            said(&refused).join("; "),
            labels[0]
        )),
    };
    Ok(Lengths {
        by_site,
        warnings: said(&told),
    })
}

#[cfg(test)]
mod tests {
    use std::path::Path;

    use super::*;

    #[test]
    fn a_given_length_takes_the_place_of_the_table() {
        let cif = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/engine/data/general.cif");
        let mut phase = Phase::from_cif("g", &cif).unwrap();
        let first = |phase: &Phase| lengths(phase).unwrap().by_site.unwrap()[..2].to_vec();
        assert_eq!(first(&phase), [9.4024.into(), 2.847.into()]);
        phase.lengths.insert("Pb1".into(), [9.5, -0.2].into());
        assert_eq!(first(&phase), [[9.5, -0.2].into(), 2.847.into()]);
        phase.lengths.insert("Q".into(), 1.0.into());
        let error = lengths(&phase).err().unwrap().to_string();
        assert!(error.contains("g/Q"), "{error}");
        phase.lengths.clear();
        phase.structure.sites[0].element_symbol = "H".into();
        phase.structure.sites[0].isotope = Some(2);
        assert_eq!(first(&phase)[0], 6.6681.into());
    }

    #[test]
    fn atoms_of_an_element_are_told_together_and_those_with_a_length_not_at_all() {
        let cif = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/engine/data/general.cif");
        let mut phase = Phase::from_cif("g", &cif).unwrap();
        for site in &mut phase.structure.sites {
            site.element_symbol = "Ho".into();
        }
        let found = lengths(&phase).unwrap();
        assert!(found.by_site.is_ok());
        let [note] = &found.warnings[..] else {
            panic!("{:?}", found.warnings);
        };
        assert!(note.starts_with("g/Pb1, S1, O1: "), "{note}");

        phase.structure.sites[0].element_symbol = "Gd".into();
        phase.structure.sites[1].element_symbol = "Sm".into();
        let error = lengths(&phase).unwrap().by_site.unwrap_err();
        for part in ["g/Pb1: ", "g/S1: ", "of Gd", "of Sm", "lengths = { Pb1 ="] {
            assert!(error.contains(part), "{error}");
        }
        for site in ["Pb1", "S1", "O1"] {
            phase.lengths.insert(site.into(), 6.5.into());
        }
        let found = lengths(&phase).unwrap();
        assert_eq!(found.by_site.unwrap(), [6.5.into(); 3]);
        assert!(found.warnings.is_empty());
    }

    #[test]
    fn a_length_is_a_number_or_a_pair() {
        for (text, length) in [("-2.22", [-2.22, 0.0]), ("[6.5,-13.82]", [6.5, -13.82])] {
            let read: ScatteringLength = serde_json::from_str(text).unwrap();
            assert_eq!(read, length.into());
            assert_eq!(serde_json::to_string(&read).unwrap(), text);
        }
    }
}
