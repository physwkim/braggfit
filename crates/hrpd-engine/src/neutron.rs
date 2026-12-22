//! Bound coherent scattering lengths of nuclei.

use phasesmith_crystallography::PreparedNeutronScattering;

use crate::{EngineError, Phase};

/// Length (fm) by site: the one the phase gives, or that of the isotope or the natural element in
/// the table of periodictable (Atominstitut der Österreichischen Universitäten).
pub(crate) fn lengths(phase: &Phase) -> Result<Vec<f64>, EngineError> {
    let sites = &phase.structure.sites;
    for (label, length) in &phase.lengths {
        if !sites.iter().any(|site| site.site_id == *label) || !length.is_finite() {
            return Err(EngineError::Unsupported(format!(
                "scattering length {length} fm of {}/{label}: not a number or not an atom of the \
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
        batch.map(|batch| batch.real[0]).map_err(|error| {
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
        assert_eq!(lengths(&phase).unwrap()[..2], [9.4024, 2.847]);
        phase.lengths.insert("Pb1".into(), 9.5);
        assert_eq!(lengths(&phase).unwrap()[..2], [9.5, 2.847]);
        phase.lengths.insert("Q".into(), 1.0);
        assert!(lengths(&phase).unwrap_err().to_string().contains("g/Q"));
        phase.lengths.clear();
        phase.structure.sites[0].element_symbol = "Gd".into();
        assert!(lengths(&phase).unwrap_err().to_string().contains("Gd"));
        phase.structure.sites[0].element_symbol = "H".into();
        phase.structure.sites[0].isotope = Some(2);
        assert_eq!(lengths(&phase).unwrap()[0], 6.6681);
    }
}
