//! The pairs of atoms whose peaks make a G(r).

use std::fmt::Write;

use crate::engine::PairPeak;

use crate::project::axis::Axis;
use crate::project::{Snapshot, numbers::number};

/// Å.
const USUAL: f64 = 20.0;
const FARTHEST: f64 = 50.0;

pub const ABOUT: &str = "count: such pairs in the cell; area: of the peak in the radial \
     distribution function, whose peaks have the mean number of neighbours when all atoms scatter \
     alike; fwhm in Å without the cut-off at Qmax; factor: what the width of a near pair is times, \
     which fwhm has in it";

pub struct Pairs {
    pub pattern: String,
    /// Å.
    pub reach: f64,
    /// By distance, phase by phase.
    pub list: Vec<PairPeak>,
}

/// The pairs of all phases or of one, up to `reach` (Å) or, without it, to the end of the data
/// but not beyond 20 Å.
pub fn listed(
    snapshot: &Snapshot,
    pattern: &str,
    phase: Option<&str>,
    reach: Option<f64>,
) -> Result<Pairs, String> {
    let mut members = snapshot.experiment.patterns.iter();
    let place = members.position(|own| own.name == pattern);
    let place = place.ok_or_else(|| format!("there is no pattern {pattern}"))?;
    let setup = &snapshot.experiment.patterns[place].setup;
    if Axis::of(setup) != Axis::Distance {
        return Err(format!("{pattern} is no G(r), whose pairs are listed"));
    }
    if let Some(name) = phase.filter(|name| setup.phases.iter().all(|own| own.name != **name)) {
        return Err(format!("{pattern} has no phase {name}"));
    }
    let end = setup.data.two_theta.last().copied().unwrap_or(USUAL);
    let reach = reach.unwrap_or(end.min(USUAL));
    if !(reach > 0.0 && reach <= FARTHEST) {
        return Err(format!(
            "pairs are listed up to a distance above 0 and of at most {FARTHEST} Å"
        ));
    }
    let found = crate::engine::pair_peaks(&*snapshot.experiment, &snapshot.params, reach);
    let mut list = found.map_err(|error| error.to_string())?.swap_remove(place);
    let list = list.take().unwrap_or_default().into_iter();
    Ok(Pairs {
        pattern: pattern.into(),
        reach,
        list: (list.filter(|own| phase.is_none_or(|name| own.phase == name))).collect(),
    })
}

pub fn text(found: &Pairs) -> String {
    let mut text = format!(
        "# {}, up to {} Å\n# {ABOUT}\n# distance atom atom count area fwhm factor\n",
        found.pattern,
        number(found.reach)
    );
    let mut last = None;
    for own in &found.list {
        if last != Some(&own.phase) {
            let _ = writeln!(text, "# phase {}", own.phase);
            last = Some(&own.phase);
        }
        let [one, other] = &own.atoms;
        let [distance, count, area, fwhm, factor] =
            [own.distance, own.count, own.area, own.fwhm, own.factor].map(number);
        let _ = writeln!(
            text,
            "{distance} {one} {other} {count} {area} {fwhm} {factor}"
        );
    }
    text
}
