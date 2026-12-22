//! Which X-ray form factor an atom takes.

use phasesmith_crystallography::xray_species_metadata;

/// The entry for an atom of this charge in the built-in table of Waasmaier & Kirfel, Acta Cryst.
/// A51 (1995) 416: `Ti4+` for `Ti` and 4. `None` where the table does not have that state.
#[must_use]
pub fn form_factor(element: &str, charge: Option<i32>) -> Option<String> {
    let key = match charge {
        None | Some(0) => element.to_owned(),
        Some(charge) => {
            let sign = if charge > 0 { '+' } else { '-' };
            format!("{element}{}{sign}", charge.unsigned_abs())
        }
    };
    xray_species_metadata(&key).map(|_| key)
}

#[cfg(test)]
mod tests {
    use phasesmith_crystallography::PreparedXrayScattering;

    use super::*;

    #[test]
    fn the_table_has_common_ions_and_no_others() {
        let key = |element, charge| form_factor(element, charge);
        assert_eq!(key("Ti", Some(4)).as_deref(), Some("Ti4+"));
        assert_eq!(key("O", Some(-2)).as_deref(), Some("O2-"));
        assert_eq!(key("Na", Some(1)).as_deref(), Some("Na1+"));
        assert_eq!(key("Ti", None).as_deref(), Some("Ti"));
        assert_eq!(key("Ti", Some(0)).as_deref(), Some("Ti"));
        assert_eq!(key("P", Some(5)), None);
        assert_eq!(key("Qq", None), None);
    }

    /// At sin θ/λ = 0 it is the number of electrons; the fit is off by 0.05 % for Zr4+.
    #[test]
    fn an_ion_scatters_with_its_own_electrons() {
        for (element, charge, electrons) in [
            ("Ti", None, 22.0),
            ("Ti", Some(4), 18.0),
            ("O", None, 8.0),
            ("O", Some(-2), 10.0),
            ("Al", Some(3), 10.0),
            ("Zr", Some(4), 36.0),
        ] {
            let key = form_factor(element, charge).unwrap();
            let table = PreparedXrayScattering::new([key]).unwrap();
            let forward = table.evaluate(&[0.0]).unwrap().real[0];
            assert!(
                (forward - electrons).abs() < 1.0e-3 * electrons,
                "{element}: {forward}"
            );
        }
    }
}
