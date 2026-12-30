//! From a cell straight to a Le Bail fit.

use std::fmt::Write as _;
use std::sync::Arc;

use crate::engine::{EngineError, PeakShape, Phase, State, Symmetric};
use crate::index::Peak;
use crate::index::resolution::divided;
use phasesmith_io::{SpaceGroupInfo, space_group_by_hall_symbol, space_group_by_symbol};
use serde::{Deserialize, Serialize};

use crate::project::axis::Axis;
use crate::project::compare::{Trial, has_lattice, settings, symbol};
use crate::project::{Snapshot, index, member, mirror, renew, set_background, specs};

/// What [`crate::project::Command::AddCell`] adds.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct AddCell {
    /// Of the new phase. One of this name without atoms gives way to it.
    pub name: String,
    pub cell: Trial,
    /// A Hall or Hermann-Mauguin symbol; if left out, the group of the highest symmetry that
    /// forbids nothing but what the lattice does.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub group: Option<String>,
    /// The one whose peaks the cell comes from; the only one if left out.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub pattern: Option<String>,
}

const BACKGROUND_TERMS: usize = 8;

fn refuse<T>(reason: impl Into<String>) -> Result<T, EngineError> {
    Err(EngineError::Unsupported(reason.into()))
}

fn group(trial: &Trial, wanted: Option<&str>) -> Result<SpaceGroupInfo, String> {
    let mut settings = settings(trial)?;
    let order = |own: &SpaceGroupInfo| own.space_group.operations().len();
    let Some(wanted) = wanted else {
        let near =
            || (-4..=4).flat_map(|h| (-4..=4).flat_map(move |k| (-4..=4).map(move |l| [h, k, l])));
        let forbids = |own: &SpaceGroupInfo| {
            let lattice = near().filter(|hkl| trial.lattice.allows(*hkl));
            let absent = |hkl| {
                own.space_group
                    .is_systematically_absent(hkl)
                    .unwrap_or(true)
            };
            lattice.filter(|hkl| absent(*hkl)).count()
        };
        let best = settings
            .into_iter()
            .filter(|own| has_lattice(&own.space_group, trial.lattice))
            .min_by_key(|own| (forbids(own), std::cmp::Reverse(order(own))));
        return best.ok_or_else(|| "no space group has this cell".into());
    };
    let plain = |text: &str| text.split_whitespace().collect::<String>();
    let known = space_group_by_hall_symbol(wanted).or_else(|_| space_group_by_symbol(wanted));
    let hall = known.ok().map(|own| own.hall_symbol);
    let is = |own: &SpaceGroupInfo| own.hall_symbol == wanted;
    let named = |own: &SpaceGroupInfo| plain(&symbol(own)) == plain(wanted);
    let same = |own: &SpaceGroupInfo| Some(&own.hall_symbol) == hall.as_ref();
    let place = (settings.iter().position(is))
        .or_else(|| settings.iter().position(named))
        .or_else(|| settings.iter().position(same));
    match place {
        Some(place) => Ok(settings.swap_remove(place)),
        None => Err(format!(
            "no space group {wanted} goes with a {} cell of lattice {}",
            format!("{:?}", trial.system).to_lowercase(),
            trial.lattice.letter()
        )),
    }
}

/// A phase with a cell and a group and no atoms: all that a Le Bail fit needs.
fn empty_phase(name: &str, cell: [f64; 6], group: &SpaceGroupInfo) -> Result<Phase, EngineError> {
    let mut text = format!("data_{name}\n");
    let names = ["length_a", "length_b", "length_c"];
    let names = (names.into_iter()).chain(["angle_alpha", "angle_beta", "angle_gamma"]);
    for (name, value) in names.zip(cell) {
        let _ = writeln!(text, "_cell_{name} {value}");
    }
    let _ = writeln!(text, "_space_group_name_Hall '{}'", group.hall_symbol);
    Phase::from_cif_text(name, Arc::from(text))
}

fn median(values: impl Iterator<Item = f64>) -> f64 {
    let mut values: Vec<f64> = values.collect();
    values.sort_by(f64::total_cmp);
    values.get(values.len() / 2).copied().unwrap_or(0.0)
}

/// W and X of a typical one of `peaks`, which are over 2θ.
pub(crate) fn typical(peaks: &[&Peak]) -> [f64; 2] {
    let parts = peaks.iter().map(|peak| divided(peak.fwhm, peak.eta));
    let (gauss, lorentz): (Vec<f64>, Vec<f64>) = parts.map(|[g, l]| (g, l)).unzip();
    let cosine = median(peaks.iter().map(|own| (0.5 * own.at).to_radians().cos()));
    [
        median(gauss.into_iter()),
        median(lorentz.into_iter()) * cosine,
    ]
}

impl AddCell {
    pub(crate) fn apply(&self, next: &mut Snapshot, current: &Snapshot) -> Result<(), EngineError> {
        let name = &self.name;
        let pattern = index::pattern(self.pattern.as_deref(), current).or_else(refuse)?;
        let group = group(&self.cell, self.group.as_deref()).or_else(refuse)?;
        let phase = empty_phase(name, self.cell.cell, &group)?;
        let mut alone = true;
        for member in &mut Arc::make_mut(&mut next.experiment).patterns {
            let phases = &mut member.setup.phases;
            if phases
                .iter()
                .any(|own| own.name == *name && !own.sites().is_empty())
            {
                return refuse(format!("there is a phase named {name}, with atoms"));
            }
            phases.retain(|own| own.name != *name);
            alone &= phases.is_empty();
        }
        let common = Arc::clone(&next.experiment);
        for member in &mut Arc::make_mut(&mut next.experiment).patterns {
            let setup = &mut member.setup;
            setup.phases.push(phase.clone());
            let terms = specs(setup)?
                .into_iter()
                .map(|spec| spec.build(&setup.phases));
            setup.terms = terms.collect::<Result<_, _>>()?;
        }
        renew(next, current, &common)?;
        for constant in ["a", "b", "c", "alpha", "beta", "gamma"] {
            free(next, &format!("{name}/{constant}"), None);
        }
        // A pattern that has phases has its values from them.
        if alone {
            self.start(next, current, pattern)
        } else {
            Ok(())
        }
    }

    fn start(
        &self,
        next: &mut Snapshot,
        current: &Snapshot,
        pattern: &str,
    ) -> Result<(), EngineError> {
        let owner = mirror::owner(&current.experiment, pattern);
        let setup = &member(next, pattern)?.setup;
        let angles = Axis::of(setup) == Axis::Angle;
        let shape = (setup.shape.as_ref())
            .is_none_or(|own| *own == PeakShape::Symmetric(Symmetric::ThompsonCoxHastings, None));
        if setup.background_parts.is_empty() && setup.background_filter.is_none() {
            let terms = setup.background_terms.max(BACKGROUND_TERMS);
            let least = setup.background_least;
            set_background(next, current, pattern, terms, Vec::new(), (None, least))?;
            for i in 0..terms {
                free(next, &format!("{owner}/background/{i}"), None);
            }
        }
        let zero = format!("{owner}/zero");
        if let Some(own) = next.params.get_mut(&zero) {
            own.value += self.cell.zero;
        }
        free(next, &zero, None);
        let used = current.peaks(pattern).iter().filter(|own| own.used);
        let peaks: Vec<&Peak> = used.map(|own| &own.peak).collect();
        if angles && shape && !peaks.is_empty() {
            let [w, x] = typical(&peaks);
            let most = 2.0 * median(peaks.iter().map(|own| own.fwhm));
            let starts = [
                ("U", 0.0, most * most),
                ("V", 0.0, 0.0),
                ("W", w, most * most),
                ("X", x, most),
                ("Y", 0.0, most),
            ];
            for (width, value, most) in starts {
                let width = format!("{owner}/{width}");
                if let Some(own) = next.params.get_mut(&width) {
                    own.value = value;
                    own.state = State::Fixed;
                }
                // With U and W, V leaves the fit no single minimum on a short range.
                if most > 0.0 {
                    free(next, &width, Some([0.0, most]));
                }
            }
        }
        Ok(())
    }
}

/// One that the symmetry ties, or that there is not, stays as it is.
fn free(next: &mut Snapshot, name: &str, limits: Option<[f64; 2]>) {
    if let Some(own) = next.params.get_mut(name)
        && own.state == State::Fixed
    {
        let [min, max] = limits.map_or([None; 2], |own| own.map(Some));
        own.state = State::Free { min, max };
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_start_widths_are_those_that_make_the_peak() {
        for [variance, lorentz] in [[4e-4, 0.01], [1e-4, 0.05], [2e-3, 0.0]] {
            let [fwhm, eta] = crate::index::resolution::voigt(variance, lorentz);
            let peak = Peak {
                at: 20.0,
                at_esd: 0.0,
                height: 1.0,
                height_esd: 0.0,
                fwhm,
                fwhm_esd: 0.0,
                area: 1.0,
                eta,
                skew: 0.0,
                base: [0.0; 2],
            };
            let [w, x] = typical(&[&peak]);
            assert!((w / variance - 1.0).abs() < 0.05, "{w} {variance}");
            let wanted = lorentz * 10_f64.to_radians().cos();
            assert!((x - wanted).abs() < 0.01 * fwhm, "{x} {wanted}");
        }
    }
}
