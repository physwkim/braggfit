//! Bound coherent scattering lengths of nuclei.

use phasesmith_crystallography::PreparedNeutronScattering;
use serde::{Deserialize, Serialize};

use crate::{EngineError, Phase};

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

/// Length (fm) by site: the one the phase gives, or that of the isotope or the natural element in
/// the table of periodictable (Atominstitut der Österreichischen Universitäten).
pub(crate) fn lengths(phase: &Phase) -> Result<Vec<ScatteringLength>, EngineError> {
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
    let tabulated = |element: &str, isotope: Option<u32>| {
        let key = match isotope {
            Some(mass) => format!("{element}-{mass}"),
            None => element.to_owned(),
        };
        let found = PreparedNeutronScattering::new([&key]);
        let batch = found.and_then(|found| found.evaluate(&[0.0]));
        batch.map(|batch| batch.real[0].into()).map_err(|error| {
            EngineError::Unsupported(format!(
                "no constant scattering length of {key} in the table ({error}); give it in the \
                 project file"
            ))
        })
    };
    sites
        .iter()
        .map(|site| match phase.lengths.get(&site.site_id) {
            Some(length) => Ok(*length),
            None => tabulated(&site.element_symbol, site.isotope),
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use std::path::Path;

    use super::*;

    #[test]
    fn a_given_length_takes_the_place_of_the_table() {
        let cif = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/general.cif");
        let mut phase = Phase::from_cif("g", &cif).unwrap();
        let first = |phase: &Phase| lengths(phase).unwrap()[..2].to_vec();
        assert_eq!(first(&phase), [9.4024.into(), 2.847.into()]);
        phase.lengths.insert("Pb1".into(), [9.5, -0.2].into());
        assert_eq!(first(&phase), [[9.5, -0.2].into(), 2.847.into()]);
        phase.lengths.insert("Q".into(), 1.0.into());
        assert!(lengths(&phase).unwrap_err().to_string().contains("g/Q"));
        phase.lengths.clear();
        phase.structure.sites[0].element_symbol = "Gd".into();
        assert!(lengths(&phase).unwrap_err().to_string().contains("Gd"));
        phase.structure.sites[0].element_symbol = "H".into();
        phase.structure.sites[0].isotope = Some(2);
        assert_eq!(first(&phase)[0], 6.6681.into());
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
