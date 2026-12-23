//! Which bound coherent scattering lengths of the table are good for any thermal neutron, and on
//! which the published compilations disagree.

use phasesmith_crystallography::neutron_species_metadata;

/// Not marked in the table, as Sm, Eu, Gd, Cd and others are, though their lengths change with the
/// wavelength too: Lynn & Seeger, At. Data Nucl. Data Tables 44 (1990) 191.
const RESONANT: [&str; 2] = ["Er-167", "Lu-176"];

const VIENNA: &str = "Rauch & Waschkowski, table of the Atominstitut, Vienna";

/// Natural elements whose length is more than 1 % from that in Sears, Neutron News 3 (1992) 26,
/// with the source of ours.
const DISPUTED: [(&str, &str); 13] = [
    ("He", "Haun et al., Phys. Rev. Lett. 124 (2020) 012501"),
    ("Li", "Gehlhaar et al. (2025), doi:10.1088/1361-648X/add3a6"),
    ("Sc", VIENNA),
    ("Ti", VIENNA),
    ("V", VIENNA),
    ("Te", VIENNA),
    ("Xe", VIENNA),
    ("Pr", "Gehlhaar et al. (2026), doi:10.1088/1361-648X/ae1ec0"),
    ("Nd", "Gehlhaar et al. (2026), doi:10.1088/1361-648X/ae1ec0"),
    ("Ho", "Knopf & Waschkowski, Z. Phys. A 357 (1997) 297"),
    ("W", VIENNA),
    ("Au", VIENNA),
    ("Pu", VIENNA),
];

/// How the table serves a nucleus whose length nobody gave.
#[derive(Clone, Debug, PartialEq)]
pub enum TabulatedLength {
    /// In fm.
    Agreed(f64),
    /// In fm, with what to tell of it.
    Disputed(f64, String),
    /// Why there is no number for it.
    Refused(String),
}

/// Of an isotope, or of the natural element without one.
#[must_use]
pub fn tabulated_length(element: &str, isotope: Option<u32>) -> TabulatedLength {
    let key = match isotope {
        Some(mass) => format!("{element}-{mass}"),
        None => element.to_owned(),
    };
    let Some(found) = neutron_species_metadata(&key) else {
        return TabulatedLength::Refused(format!(
            "the table has no neutron scattering length of {key}"
        ));
    };
    if found.energy_dependent || RESONANT.contains(&found.key) {
        return TabulatedLength::Refused(format!(
            "the neutron scattering length of {key} changes with the wavelength because of a \
             resonance near thermal energies, so that none is taken from the table"
        ));
    }
    let length = found.b_c_fm;
    match DISPUTED.iter().find(|(element, _)| *element == key) {
        None => TabulatedLength::Agreed(length),
        Some((_, source)) => {
            let error = found.uncertainty_fm.map(|error| format!(" ± {error}"));
            let error = error.unwrap_or_default();
            TabulatedLength::Disputed(
                length,
                format!(
                    "the neutron scattering length of {key} is taken as {length}{error} fm \
                     ({source}); published values differ by more than 1 %"
                ),
            )
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_resonance_near_thermal_energies_is_refused() {
        let natural = ["Cd", "Eu", "Gd", "Sm"].map(|element| (element, None));
        let isotopes = [
            ("Cd", 113),
            ("Eu", 151),
            ("Gd", 155),
            ("Gd", 157),
            ("Hg", 199),
            ("Sm", 149),
            ("Yb", 168),
            ("Er", 167),
            ("Lu", 176),
        ];
        let isotopes = isotopes.map(|(element, mass)| (element, Some(mass)));
        for (element, isotope) in natural.into_iter().chain(isotopes) {
            let TabulatedLength::Refused(reason) = tabulated_length(element, isotope) else {
                panic!("{element} {isotope:?} has a length");
            };
            assert!(reason.contains(&format!("of {element}")), "{reason}");
            assert!(reason.contains("wavelength"), "{reason}");
        }
    }

    #[test]
    fn their_other_isotopes_and_diluted_resonances_are_not() {
        for (element, isotope) in [
            ("Cd", Some(114)),
            ("Eu", Some(153)),
            ("Gd", Some(160)),
            ("Sm", Some(152)),
            ("Sm", Some(154)),
            ("Dy", None),
            ("Dy", Some(164)),
            ("Er", None),
            ("Yb", None),
            ("Lu", None),
            ("Fe", None),
            ("Ti", Some(48)),
        ] {
            let found = tabulated_length(element, isotope);
            assert!(
                matches!(found, TabulatedLength::Agreed(_)),
                "{element}: {found:?}"
            );
        }
    }

    #[test]
    fn every_disputed_element_is_told_with_its_value_and_source() {
        for (element, source) in DISPUTED {
            let TabulatedLength::Disputed(length, note) = tabulated_length(element, None) else {
                panic!("{element} is not disputed");
            };
            for part in [element, source, &length.to_string()] {
                assert!(note.contains(part), "{note}");
            }
        }
    }

    #[test]
    fn a_nucleus_the_table_lacks_is_refused() {
        let found = tabulated_length("Fe", Some(99));
        assert!(matches!(found, TabulatedLength::Refused(reason) if reason.contains("Fe-99")));
    }
}
