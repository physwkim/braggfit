//! Which warnings of the engine speak against a result, and which only tell what it rests on.

use hrpd_engine::{Experiment, Radiation, TabulatedLength, tabulated_length};

use crate::moments::read_cif;

/// The `warnings` of a calculation of `experiment` that speak against its result, and then those
/// that only name the source of a number, so that nothing is wrong and there is nothing to do.
#[must_use]
pub fn sorted(warnings: &[String], experiment: &Experiment) -> (Vec<String>, Vec<String>) {
    if warnings.is_empty() {
        return Default::default();
    }
    let members = experiment.patterns.iter();
    let phases = members.flat_map(|member| &member.setup.phases);
    let sites = phases.flat_map(|phase| read_cif(phase).map_or_else(|_| Vec::new(), |s| s.sites));
    let disputed: Vec<String> = sites
        .filter_map(
            |site| match tabulated_length(&site.element_symbol, site.isotope) {
                TabulatedLength::Disputed(_, note) => Some(note),
                TabulatedLength::Agreed(_) | TabulatedLength::Refused(_) => None,
            },
        )
        .collect();
    let all = warnings.iter().cloned();
    all.partition(|warning| !disputed.iter().any(|note| warning.ends_with(note)))
}

/// Whether an atom of a neutron pattern has no length in the table and none of its own, so that
/// nothing can be calculated from the structure.
#[must_use]
pub fn lacks_length(experiment: &Experiment) -> bool {
    let members = experiment.patterns.iter().map(|member| &member.setup);
    let neutrons = members.filter(|setup| setup.radiation == Radiation::Neutron);
    neutrons.flat_map(|setup| &setup.phases).any(|phase| {
        let sites = read_cif(phase).map_or_else(|_| Vec::new(), |structure| structure.sites);
        sites.iter().any(|site| {
            let tabulated = || tabulated_length(&site.element_symbol, site.isotope);
            !phase.lengths.contains_key(&site.site_id)
                && matches!(tabulated(), TabulatedLength::Refused(_))
        })
    })
}
