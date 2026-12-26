//! Which warnings of the engine speak against a result, and which only tell what it rests on.

use hrpd_engine::{EngineError, Experiment, Radiation, TabulatedLength, tabulated_length};

use crate::beside_lines::LEFT_OUT;
use crate::moments::read_cif;

const NOT_REFINED: &str = "not refined, as the intensities are taken from the data: ";

/// Says which refined parameters a fit held; see [`crate::bragg::held`].
pub(crate) fn not_refined(held: &[String]) -> Option<String> {
    const SHOWN: usize = 6;
    let more = match held.len().saturating_sub(SHOWN) {
        0 => String::new(),
        more => format!(" and {more} more"),
    };
    let names = held[..held.len().min(SHOWN)].join(", ");
    (!held.is_empty()).then(|| format!("{NOT_REFINED}{names}{more}"))
}

/// The engine's words for a model with nothing to refine, with what to do about it.
pub(crate) fn nothing_free(error: EngineError) -> EngineError {
    match error {
        EngineError::Unsupported(text) if text == "no free parameter" => EngineError::Unsupported(
            "nothing is free to refine: free some parameters first, such as the scale and the \
             background"
                .into(),
        ),
        error => error,
    }
}

/// The `warnings` of a calculation of `experiment` that speak against its result, and then those
/// that only name the source of a number or what the fit held, so that nothing is wrong and there is nothing to do.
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
    all.partition(|warning| {
        !warning.starts_with(NOT_REFINED)
            && !warning.contains(LEFT_OUT)
            && !disputed.iter().any(|note| warning.ends_with(note))
    })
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
