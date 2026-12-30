//! The structure of a phase searched from its intensities, without a change of the project.

mod fitted;
mod joint;
mod moments;
mod waves;

use std::collections::{BTreeMap, BTreeSet};
use std::path::{Path, PathBuf};
use std::sync::Arc;

use crate::engine::{
    Body, Control, EngineError, Image, IntensityList, ListKind, Member, Outcome, Params, Phase,
    Quantity, RFactors, Restraint, Setup, State,
};
use crate::search::{
    Around, Contact, Cost, Observed, Options, Overlap, Problem, Reflection, Run, Scale, Sum, group,
    observed_points, positions, read_intensities, search_several,
};
use serde::{Deserialize, Serialize};

use crate::project::axis::Axis;
pub use moments::{FoundMoment, SearchMoments, names as moment_names};
pub use waves::{SearchWaves, is_wave};

use crate::project::{Change, Command, Content, Origin, ProjectError, Snapshot, changed};
use fitted::LeBail;

/// What a Le Bail fit refines to put the lines where they are, next to the cell.
const SHIFTS: [&str; 12] = [
    "zero",
    "zero_e",
    "displacement",
    "offset_across",
    "offset_along",
    "wavelength",
    "difC",
    "difC_e",
    "difA",
    "difB",
    "gain",
    "gain2",
];
const CELL: [&str; 6] = ["a", "b", "c", "alpha", "beta", "gamma"];

/// Every position of the phase, or every moment, is searched, whatever its state in the project. Ties of the project
/// hold, and limits of free parameters bound them.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct Search {
    /// May be left out if there is only one, as the pattern.
    pub phase: Option<String>,
    /// Whose Le Bail fit gives the intensities, and whose radiation the listed ones have. One that
    /// is itself a list of a crystal gives its own, without a fit and without its extinction.
    pub pattern: Option<String>,
    /// A list in place of those, see [`crate::search::read_intensities`].
    pub intensities: Option<PathBuf>,
    /// The points of a profile as sums over the reflections of `intensities`, or for moments over
    /// those of the list that the pattern is, compared in place of its values, see [`crate::search::read_points`].
    pub points: Option<PathBuf>,
    /// Searches the magnetic moments, or the amplitudes of their basis vectors, in place of the
    /// atoms or together with them. The fields for parameters are then for theirs, in μB.
    pub moments: Option<SearchMoments>,
    /// Searches the waves of a modulated phase in place of the atoms, and with their moments those
    /// of the moments. The fields for parameters are then for the coefficients of waves.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub waves: Option<SearchWaves>,
    /// In place of the rigid bodies of the project.
    pub bodies: Option<Vec<Body>>,
    /// By name of a position parameter, in place of those of the project. A distance or angle
    /// within a body is only searched if it has limits.
    pub limits: BTreeMap<String, [f64; 2]>,
    /// Searches near the present values, in place of everywhere, what has no limits of its own.
    pub around: Option<Around>,
    /// Position parameters with limits that are one place, where a move goes on from the other end;
    /// at the limits of the others it turns back.
    pub periodic: Vec<String>,
    /// Position parameters that stay.
    pub fixed: Vec<String>,
    pub contacts: Vec<Contact>,
    pub overlap: Overlap,
    /// Compares the structures with every point of the pattern, not with the intensities of the
    /// fit: what overlaps needs no `overlap` then.
    pub profile: bool,
    /// Left out: absolute deviations for flipping ratios, and otherwise squares.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub cost: Option<Cost>,
    /// Of atoms alone: `kept` compares the intensities times the scale of the phase in the project,
    /// where the best scale is found for each trial otherwise. For moments it is in [`Self::moments`],
    /// and for waves in [`Self::waves`].
    #[serde(skip_serializing_if = "Option::is_none")]
    pub scale: Option<Scale>,
    /// Patterns that the structure has to explain together with [`Self::pattern`].
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub beside: Vec<Beside>,
    pub options: Options,
}

/// Another pattern of one search. The fields are those of [`Search`], but for this pattern.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Beside {
    pub pattern: String,
    /// How much it counts where [`Search::pattern`] counts 1. The misfit of each is 1 for no
    /// structure at all, so that patterns of the weight 1 count alike, whatever their points.
    #[serde(default = "one")]
    pub weight: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub intensities: Option<PathBuf>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub points: Option<PathBuf>,
    #[serde(default)]
    pub overlap: Overlap,
    #[serde(default)]
    pub profile: bool,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub cost: Option<Cost>,
    /// In a search for moments as well.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub scale: Option<Scale>,
}

fn one() -> f64 {
    1.0
}

impl Beside {
    #[must_use]
    pub fn new(pattern: impl Into<String>) -> Self {
        Self {
            pattern: pattern.into(),
            weight: 1.0,
            intensities: None,
            points: None,
            overlap: Overlap::default(),
            profile: false,
            cost: None,
            scale: None,
        }
    }
}

/// A pattern of the search, by position, with what the search says of it.
struct Part<'a> {
    member: usize,
    weight: f64,
    intensities: Option<&'a Path>,
    points: Option<&'a Path>,
    overlap: Overlap,
    profile: bool,
    cost: Option<Cost>,
    scale: Option<Scale>,
}

/// A structure that a search found, for [`Command::TakeSolution`].
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Solved {
    /// Of the positions or the moments, and of what the Le Bail fit of the search refined of the cells, the zero
    /// and other shifts of the lines. A scale is among them if the sizes of moments go with it.
    pub values: BTreeMap<String, f64>,
    /// As in [`Command::SetBodies`]; `None` leaves them.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub bodies: Option<Vec<Body>>,
    /// What the contacts of the search come to. They join the restraints of the project, in place
    /// of those of the same distances and of a solution of this phase that was taken before.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub restraints: Option<Vec<Restraint>>,
}

/// What the spread of a [`Candidate`] is of.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum SpreadIn {
    /// Between atoms.
    Angstrom,
    /// Between moments, where the atoms stay.
    Magneton,
    /// Of one parameter, as a part of the way between its limits.
    Range,
}

/// Runs that ended at one structure.
#[derive(Clone, Debug)]
pub struct Candidate {
    /// Positions in [`Found::runs`], the best first, whose structure this is.
    pub runs: Vec<usize>,
    pub cost: f64,
    /// How far the best run and the farthest of the others are apart.
    pub spread: f64,
    pub spread_in: SpreadIn,
    /// Coordinates by label, empty where they stay.
    pub atoms: BTreeMap<String, [f64; 3]>,
    /// Empty where the search was for atoms alone.
    pub moments: Vec<FoundMoment>,
    /// Of the phase: a, b, c in Å and the angles, as the Le Bail fit left them.
    pub cell: [f64; 6],
    pub solved: Solved,
}

/// What the structures have to explain of one pattern.
#[derive(Clone, Debug)]
pub struct Explained {
    pub pattern: String,
    /// As it was given, 1 for that of the search.
    pub weight: f64,
    /// How many intensities, or sums of those that overlap.
    pub observed: usize,
    /// Of the Le Bail fit.
    pub factors: Option<RFactors>,
}

#[derive(Clone, Debug, Default)]
pub struct Found {
    /// The finished ones, by number.
    pub runs: Vec<Run>,
    /// The best first.
    pub candidates: Vec<Candidate>,
    /// In the order of [`Run::misfits`].
    pub patterns: Vec<Explained>,
    pub warnings: Vec<String>,
}

impl Found {
    /// The misfit of a solution to each pattern, where there are several.
    pub fn misfits<'a>(&'a self, one: &Candidate) -> impl Iterator<Item = (&'a str, f64)> {
        let best = one.runs.first().map(|run| &self.runs[*run].misfits);
        let patterns = self.patterns.iter().map(|own| &*own.pattern);
        patterns.zip(best.into_iter().flatten().copied())
    }

    /// Of all patterns, see [`Explained::observed`].
    #[must_use]
    pub fn observed(&self) -> usize {
        self.patterns.iter().map(|own| own.observed).sum()
    }
}

/// What a search goes on, once it is known to be one that can be run.
struct Inputs<'a> {
    start: &'a Snapshot,
    /// The names of what is searched are those in the first.
    parts: &'a [Part<'a>],
    /// Of the phase.
    name: &'a str,
    /// What is searched.
    params: &'a Params,
    control: &'a Control,
    finished: &'a (dyn Fn(&Run) + Sync),
}

impl Inputs<'_> {
    fn pattern(&self, part: &Part<'_>) -> &str {
        &self.start.experiment.patterns[part.member].name
    }

    /// `all` of the parts, each once, with the pattern where it is not of all of them.
    fn said(&self, all: &[&[String]]) -> Vec<String> {
        let mut told: Vec<String> = Vec::new();
        for text in all.iter().copied().flatten() {
            let of: Vec<&str> = (self.parts.iter().zip(all))
                .filter(|(_, own)| own.contains(text))
                .map(|(part, _)| self.pattern(part))
                .collect();
            let text = match of.len() == all.len() {
                true => text.clone(),
                false => format!("{}: {text}", of.join(", ")),
            };
            if !told.contains(&text) {
                told.push(text);
            }
        }
        told
    }

    fn of_part(&self, part: &Part<'_>, reason: String) -> String {
        match self.parts {
            [_] => reason,
            _ => format!("{}: {reason}", self.pattern(part)),
        }
    }

    fn explained(&self, part: &Part<'_>, observed: usize, fit: Option<&LeBail>) -> Explained {
        Explained {
            pattern: self.pattern(part).to_owned(),
            weight: part.weight,
            observed,
            factors: fit.and_then(|fit| Some(fit.of(part)?.fitted.factors)),
        }
    }
}

/// Whether it was cancelled, and what it had found by then.
type Ended = (bool, Found);

fn places_lines(name: &str) -> bool {
    let last = name.rsplit('/').next().unwrap_or(name);
    SHIFTS.contains(&last) || CELL.contains(&last) || last.starts_with("shift_")
}

impl Solved {
    /// The phases whose atoms it moves.
    pub(crate) fn phases(&self) -> BTreeSet<&str> {
        let atoms = self.values.keys().filter(|name| !places_lines(name));
        atoms.filter_map(|name| name.split('/').next()).collect()
    }

    /// The restraints of `next`, which has the values, with those of the solution.
    pub(crate) fn join(&self, next: &Snapshot) -> Result<Vec<Restraint>, EngineError> {
        let mut all = next.experiment.restraints.clone();
        let Some(own) = &self.restraints else {
            return Ok(all);
        };
        let mut kept = Vec::new();
        for old in all.drain(..) {
            let mut found = false;
            for new in own {
                found = found || same(&old.quantity, &new.quantity, next)?;
            }
            if !found {
                kept.push(old);
            }
        }
        kept.extend(own.iter().cloned());
        Ok(kept)
    }

    /// `current` without the restraints that solutions taken on the way to it brought for the same
    /// phases: their images are those nearest in another structure.
    pub(crate) fn instead(&self, history: &[&Snapshot], current: &Snapshot) -> Snapshot {
        let phases = self.phases();
        let mut brought: Vec<&Restraint> = Vec::new();
        let line = crate::project::steps::lineage(history);
        for (made, before) in line.iter().zip(line.iter().skip(1)) {
            if let Origin::Changed(Command::TakeSolution(_)) = &made.origin {
                let new = made.experiment.restraints.iter();
                brought.extend(new.filter(|r| !before.experiment.restraints.contains(r)));
            }
        }
        let gone = |restraint: &Restraint| {
            matches!(&restraint.quantity, Quantity::Distance { phase, .. }
                if phases.contains(phase.as_str()))
                && brought.contains(&restraint)
        };
        let mut cleared = current.clone();
        if cleared.experiment.restraints.iter().any(gone) {
            let experiment = Arc::make_mut(&mut cleared.experiment);
            experiment.restraints.retain(|restraint| !gone(restraint));
        }
        cleared
    }
}

/// Whether these are one quantity: of two distances also by symmetry, whichever atom of the pair
/// comes first.
fn same(a: &Quantity, b: &Quantity, of: &Snapshot) -> Result<bool, EngineError> {
    if a == b {
        return Ok(true);
    }
    let (
        Quantity::Distance { phase, atoms },
        Quantity::Distance {
            phase: other_phase,
            atoms: others,
        },
    ) = (a, b)
    else {
        return Ok(false);
    };
    let pair = |[a, b]: &[Image; 2]| {
        let mut labels = [a.label.clone(), b.label.clone()];
        labels.sort();
        labels
    };
    if phase != other_phase || pair(atoms) != pair(others) {
        return Ok(false);
    }
    let mut setups = of.experiment.patterns.iter().map(|member| &member.setup);
    let Some(setup) = setups.find(|setup| setup.phases.iter().any(|own| own.name == *phase)) else {
        return Ok(false);
    };
    let length = |quantity: &Quantity| quantity.measure(&setup.phases, &of.params);
    let (a, b) = (length(a)?, length(b)?);
    Ok((a.value - b.value).abs() < 1.0e-6)
}

fn limited(state: &State) -> bool {
    matches!(
        state,
        State::Free {
            min: Some(_),
            max: Some(_)
        }
    )
}

fn refuse<T>(reason: String) -> Result<T, String> {
    Err(reason)
}

/// Of the phase in the project; where the domains have their own, the largest of them.
fn scale(start: &Snapshot, member: usize, phase: &str) -> f64 {
    let first = joint::outside(&format!("{phase}/scale"), start, member);
    let value = |name: &String| start.params.get(name).map(|own| own.value);
    let list = IntensityList::of(&start.experiment.patterns[member].setup);
    let others = (2..).map_while(|n| value(&format!("{first}{n}")));
    let own = value(&first).unwrap_or(0.0);
    match list.is_some_and(|list| list.domain_scales) {
        true => others.fold(own, f64::max),
        false => own,
    }
}

/// The intensities that a list of a crystal has of the phase alone.
fn listed(
    list: &IntensityList,
    snapshot: &Snapshot,
    member: usize,
    name: &str,
    overlap: Overlap,
) -> Result<Vec<Observed>, String> {
    if !(overlap.error >= 0.0 && overlap.error.is_finite()) {
        return refuse("the error of the intensities must be a number from zero on".into());
    }
    let patterns = &snapshot.experiment.patterns;
    let Member {
        name: pattern,
        setup,
        ..
    } = &patterns[member];
    if list.flipping.is_some() {
        return refuse(
            "flipping ratios are no intensities to find atoms with: search the moments with them"
                .into(),
        );
    }
    let Some(sigma) = setup.data.sigma.clone().or_else(|| setup.sigma()) else {
        return refuse("the intensities of the list have no σ: choose the weights".into());
    };
    let value = |own: String| snapshot.params.get(&own).map(|param| param.value);
    let (of_phase, of_pattern) = match patterns.len() {
        1 => (name.to_owned(), "pattern"),
        _ => (format!("{pattern}/{name}"), pattern.as_str()),
    };
    // Times one scale, which is the search's to find.
    let numbered = |last: &str| -> Vec<f64> {
        let own = (2..).map_while(|n| value(format!("{of_phase}/{last}{n}")));
        own.collect()
    };
    let shares: Vec<f64> = if list.domain_scales {
        let mut all = vec![value(format!("{of_phase}/scale")).unwrap_or(1.0)];
        all.extend(numbered("scale"));
        let largest = all.iter().copied().fold(0.0, f64::max);
        if largest <= 0.0 {
            return refuse(format!("the scales of the domains of {name} are zero"));
        }
        all.into_iter().map(|own| own / largest).collect()
    } else {
        let twins = numbered("twin");
        let first = 1.0 - twins.iter().sum::<f64>();
        [first].into_iter().chain(twins).collect()
    };
    let half = match list.half_wavelength {
        true => value(format!("{of_pattern}/half_wavelength")),
        false => None,
    };
    let mut observed = Vec::new();
    let points = setup.data.two_theta.iter().zip(&setup.data.intensity);
    for ((number, value), sigma) in points.zip(sigma) {
        let components = &list.observations[*number as usize - 1];
        if components
            .iter()
            .any(|own| setup.phases[own.phase].name != name)
        {
            continue;
        }
        if components.iter().any(|own| own.partial != [0.0; 2]) {
            return refuse(
                "the list has partial structure factors, which the search does not add; load it \
                 without them, or name a file in `intensities`"
                    .into(),
            );
        }
        let reflections = components.iter().flat_map(|own| {
            let transmission = own.beam.map_or(1.0, |beam| beam.transmission);
            let factor =
                transmission * shares[own.domain] * f64::from(own.multiplicity.unwrap_or(1));
            let of = |hkl, factor| Reflection { hkl, factor };
            let second = half.map(|half| of(own.hkl.map(|h| 2 * h), half * factor));
            [Some(of(own.hkl, factor)), second].into_iter().flatten()
        });
        observed.push(Observed {
            reflections: reflections.collect(),
            sum: Sum::Intensities,
            value: *value,
            sigma: overlap.sigma(*value, sigma),
        });
    }
    match observed[..] {
        [] => refuse(format!("the list has no intensity that is of {name} alone")),
        _ => Ok(observed),
    }
}

fn text(path: &Path) -> Result<String, String> {
    crate::io::text(path).map_err(|error| format!("{}: {error}", path.display()))
}

fn named<'a>(setup: &'a Setup, name: &str) -> Result<&'a Phase, String> {
    match setup.phases.iter().find(|phase| phase.name == name) {
        Some(phase) => Ok(phase),
        None => refuse(format!("no phase is named {name}")),
    }
}

fn words(error: impl std::fmt::Display) -> String {
    error.to_string()
}

impl Search {
    fn member(&self, snapshot: &Snapshot) -> Result<usize, String> {
        let patterns = &snapshot.experiment.patterns;
        match (&self.pattern, &patterns[..]) {
            (None, [_]) => Ok(0),
            (None, _) => refuse(
                "name the pattern of the search, and in `beside` the others that the structure is \
                 to explain with it"
                    .into(),
            ),
            (Some(name), patterns) => match patterns.iter().position(|m| m.name == *name) {
                Some(position) => Ok(position),
                None => refuse(format!("no pattern is named {name}")),
            },
        }
    }

    /// The phase, and the patterns: the first is the one that is asked for, or of those with
    /// moments to search the first that has a magnetic structure.
    fn parts(&self, snapshot: &Snapshot) -> Result<(String, Vec<Part<'_>>), String> {
        let patterns = &snapshot.experiment.patterns;
        let member = self.member(snapshot)?;
        let name = self.phase(&patterns[member].setup)?.name.clone();
        let mut all = vec![Part {
            member,
            weight: 1.0,
            intensities: self.intensities.as_deref(),
            points: self.points.as_deref(),
            overlap: self.overlap,
            profile: self.profile,
            cost: self.cost,
            scale: match (&self.moments, &self.waves) {
                (Some(moments), _) => moments.scale,
                (None, Some(waves)) => waves.scale,
                (None, None) => self.scale,
            },
        }];
        for own in &self.beside {
            let pattern = &own.pattern;
            let Some(member) = patterns.iter().position(|m| m.name == *pattern) else {
                return refuse(format!("no pattern is named {pattern}"));
            };
            if all.iter().any(|part| part.member == member) {
                return refuse(format!("{pattern} is twice in one search"));
            }
            if !(own.weight > 0.0 && own.weight.is_finite()) {
                return refuse(format!(
                    "the weight of {pattern} is a number above 0: leave it out if it is not to \
                     count"
                ));
            }
            if !patterns[member].setup.phases.iter().any(|p| p.name == name) {
                return refuse(format!("{pattern} does not have the phase {name}"));
            }
            all.push(Part {
                member,
                weight: own.weight,
                intensities: own.intensities.as_deref(),
                points: own.points.as_deref(),
                overlap: own.overlap,
                profile: own.profile,
                cost: own.cost,
                scale: own.scale,
            });
        }
        if self.moments.is_some() {
            let magnetic = |part: &Part<'_>| {
                let phase = named(&patterns[part.member].setup, &name);
                phase.is_ok_and(|phase| phase.magnetic.is_some())
            };
            if let Some(lead) = all.iter().position(magnetic) {
                all[..=lead].rotate_right(1);
            }
        }
        Ok((name, all))
    }

    fn phase<'a>(&self, setup: &'a Setup) -> Result<&'a Phase, String> {
        match (&self.phase, &setup.phases[..]) {
            (None, [phase]) => Ok(phase),
            (_, []) => refuse("there is no phase to search the structure of".into()),
            (None, _) => refuse("name the phase that the search is for".into()),
            (Some(name), _) => named(setup, name),
        }
    }

    /// The list that the pattern is, where that gives the intensities.
    fn own_list(
        &self,
        snapshot: &Snapshot,
        part: &Part<'_>,
    ) -> Result<Option<IntensityList>, String> {
        if part.intensities.is_some() {
            return Ok(None);
        }
        let Member { name, setup, .. } = &snapshot.experiment.patterns[part.member];
        let list = IntensityList::of(setup);
        if list
            .as_ref()
            .is_some_and(|list| list.kind == ListKind::Powder)
            && self.moments.is_none()
            && self.waves.is_none()
        {
            return refuse(format!(
                "{name} is a list of a powder; the search takes only one of a crystal over: name \
                 a file in `intensities`"
            ));
        }
        if list.is_none() && Axis::of(setup) == Axis::Distance {
            return refuse(format!(
                "{name} is a G(r), which gives no intensities: search without it, or name a file \
                 in `intensities`"
            ));
        }
        Ok(list)
    }

    fn is_fitted(&self, snapshot: &Snapshot, part: &Part<'_>) -> Result<bool, String> {
        Ok(part.intensities.is_none() && self.own_list(snapshot, part)?.is_none())
    }

    /// Whether the intensities come from a Le Bail fit, which has to fit first.
    pub fn needs_fit(&self, snapshot: &Snapshot) -> Result<bool, ProjectError> {
        let any = || {
            let (_, parts) = self.parts(snapshot)?;
            let mut own = parts.iter().map(|part| self.is_fitted(snapshot, part));
            own.try_fold(false, |any, own| Ok(any | own?))
        };
        any().map_err(ProjectError::Refused)
    }

    /// The snapshot with the bodies of the search.
    fn start(&self, snapshot: &Snapshot) -> Result<Snapshot, String> {
        let Some(bodies) = &self.bodies else {
            return Ok(snapshot.clone());
        };
        let change = Change {
            command: Command::SetBodies(bodies.clone()),
            content: Content::None,
        };
        changed(snapshot, &change).map_err(words)
    }

    /// The position parameters of the phase, or those of its moments, as they are to be searched.
    pub fn variables(&self, snapshot: &Snapshot) -> Result<Params, String> {
        let start = self.start(snapshot)?;
        let (name, parts) = self.parts(&start)?;
        let patterns = &start.experiment.patterns;
        let member = parts[0].member;
        let phase = named(&patterns[member].setup, &name)?;
        let params = match (&self.moments, &self.waves) {
            (_, Some(waves)) => waves.params(self, &start, member, phase),
            (Some(moments), _) if moments.atoms => moments.all(self, &start, &parts, phase),
            (Some(moments), _) => moments.params(self, &start, &parts, phase),
            (None, None) => self.params(&start, phase),
        }?;
        for part in &parts {
            // The solution would go to the shared one, which this pattern does not follow.
            let name = &patterns[part.member].name;
            let of_its_own = |key: &&String| start.params.contains_key(&format!("{name}/{key}"));
            if let Some(own) = params.keys().find(of_its_own) {
                return refuse(format!(
                    "{name} has {own} of its own, but a search moves what the patterns share: \
                     share {name}/{own} first"
                ));
            }
        }
        Ok(params)
    }

    fn params(&self, start: &Snapshot, phase: &Phase) -> Result<Params, String> {
        let (mut params, others) = self.places(start, phase)?;
        let what = format!("position parameter of {}", phase.name);
        self.limit(&mut params, &what)?;
        self.bound(start, phase, &mut params, &others)?;
        self.periods(&params)?;
        Ok(params)
    }

    /// The parameters that place the atoms as the project has them, and the names of those among
    /// them that are no positions but move some, as the amplitudes of displacement modes.
    fn places(&self, start: &Snapshot, phase: &Phase) -> Result<(Params, Vec<String>), String> {
        let mut params = positions(phase, &start.experiment.bodies).map_err(words)?;
        for (name, param) in &mut params {
            let Some(own) = start.params.get(name) else {
                continue;
            };
            param.value = own.value;
            match &own.state {
                State::Tied(_) => param.state = own.state.clone(),
                state @ State::Free { .. } if limited(state) || self.around.is_some() => {
                    param.state = state.clone();
                }
                _ => {}
            }
        }
        let mut others = Vec::new();
        loop {
            let ties: Vec<String> = (params.values())
                .filter_map(|param| match &param.state {
                    State::Tied(formula) => Some(formula.to_string()),
                    _ => None,
                })
                .collect();
            let more: Vec<_> = (start.params.iter())
                .filter(|(name, _)| !params.contains_key(*name))
                .filter(|(name, _)| ties.iter().any(|tie| tie.contains(&format!("{{{name}}}"))))
                .map(|(name, param)| (name.clone(), param.clone()))
                .collect();
            if more.is_empty() {
                break;
            }
            others.extend(more.iter().map(|(name, _)| name.clone()));
            params.extend(more);
        }
        Ok((params, others))
    }

    /// Gives what [`Self::places`] found the limits that are left to [`Self::around`].
    fn bound(
        &self,
        start: &Snapshot,
        phase: &Phase,
        params: &mut Params,
        others: &[String],
    ) -> Result<(), String> {
        let open = |name: &&String| match &params[*name].state {
            state @ State::Free { .. } => !limited(state),
            _ => false,
        };
        if let Some(name) = others.iter().find(open) {
            return refuse(format!(
                "{name} moves atoms, and needs limits to be searched"
            ));
        }
        if let Some(around) = &self.around {
            let limited = around.limit(phase, &start.experiment.bodies, params);
            limited.map_err(words)?;
        }
        Ok(())
    }

    /// What the search itself says of `params`, each a `what`.
    fn limit(&self, params: &mut Params, what: &str) -> Result<(), String> {
        let free = self.limits.iter().map(|(name, [low, high])| {
            let state = State::Free {
                min: Some(*low),
                max: Some(*high),
            };
            (name, state)
        });
        for (name, state) in free.chain(self.fixed.iter().map(|name| (name, State::Fixed))) {
            let Some(param) = params.get_mut(name) else {
                let last = name.rsplit('/').next().unwrap_or_default();
                let number = last.strip_prefix("domain").unwrap_or_default();
                if number.parse::<usize>().is_ok() {
                    return refuse(format!(
                        "{name} is the share of a domain, which a search for moments moves only \
                         with `shares`"
                    ));
                }
                return refuse(format!("{name} is no {what}"));
            };
            if let State::Tied(formula) = &param.state {
                return refuse(format!("{name} is tied to {formula}"));
            }
            param.state = state;
        }
        Ok(())
    }

    fn periods(&self, params: &Params) -> Result<(), String> {
        for name in &self.periodic {
            let state = params.get(name).map(|param| &param.state);
            if !state.is_some_and(limited) {
                return refuse(format!("{name} is periodic between limits, but has none"));
            }
        }
        Ok(())
    }

    pub(crate) fn check(&self, snapshot: &Snapshot) -> Result<(), ProjectError> {
        let check = || {
            if let Some(moments) = &self.moments {
                moments.check(self)?;
            }
            if let Some(waves) = &self.waves {
                waves.check(self)?;
            }
            let parts = self.parts(snapshot)?.1;
            for part in &parts {
                let name = &snapshot.experiment.patterns[part.member].name;
                (self.check_part(snapshot, part)).map_err(|reason| match parts.len() {
                    1 => reason,
                    _ => format!("{name}: {reason}"),
                })?;
            }
            self.options.check().map_err(words)?;
            if self.scale.is_some() && self.moments.is_some() {
                return refuse("the `scale` of a search for moments is in `moments`".into());
            }
            if self.scale.is_some() && self.waves.is_some() {
                return refuse("the `scale` of a search for waves is in `waves`".into());
            }
            self.variables(snapshot).map(|_| ())
        };
        check().map_err(ProjectError::Refused)?;
        match self.needs_fit(snapshot)? {
            true => snapshot.need_data("a search without a list in `intensities`"),
            false => Ok(()),
        }
    }

    fn check_part(&self, snapshot: &Snapshot, part: &Part<'_>) -> Result<(), String> {
        let list = self.own_list(snapshot, part)?;
        if part.points.is_some() {
            match &self.moments {
                None if part.intensities.is_none() => {
                    return refuse(
                        "`points` counts the reflections of `intensities`, which is missing".into(),
                    );
                }
                Some(_) if list.is_none() => {
                    return refuse(
                        "`points` counts the reflections of a list, but the pattern is none".into(),
                    );
                }
                _ => {}
            }
        }
        if part.profile && (part.intensities.is_some() || list.is_some()) {
            return refuse("a list of intensities has no profile to search with".into());
        }
        if part.points.is_some() && part.overlap.first.is_some() {
            return refuse("`first` counts intensities, not `points` of a profile".into());
        }
        if part.profile && part.cost == Some(Cost::Absolute) {
            return refuse(
                "the points of a profile are compared by squares: absolute deviations are of \
                 intensities"
                    .into(),
            );
        }
        if part.profile && part.overlap != Overlap::default() {
            return refuse("a search with the whole profile has no use for `overlap`".into());
        }
        Ok(())
    }

    pub(crate) fn run(
        &self,
        snapshot: &Snapshot,
        control: &Control,
        fit: impl Fn(&Snapshot) -> Result<Outcome, EngineError>,
        finished: &(dyn Fn(&Run) + Sync),
    ) -> Result<Ended, String> {
        let start = self.start(snapshot)?;
        let (name, parts) = self.parts(&start)?;
        let params = self.variables(snapshot)?;
        let mut of = Vec::new();
        let mut searched: Vec<String> = params.keys().cloned().collect();
        for part in &parts {
            let as_there = params.keys().map(|name| {
                let name = joint::inside(name, &start, parts[0].member);
                joint::outside(&name, &start, part.member)
            });
            searched.extend(as_there);
            if self.is_fitted(&start, part)? {
                of.push(part);
            }
        }
        let fitted = match of.is_empty() {
            true => None,
            false => match LeBail::of_parts(&start, &of, &name, &searched, fit)? {
                None => return Ok((true, Found::default())),
                fitted => fitted,
            },
        };
        let inputs = Inputs {
            start: &start,
            parts: &parts,
            name: &name,
            params: &params,
            control,
            finished,
        };
        match (&self.moments, &self.waves) {
            (_, Some(waves)) => waves.run(self, &inputs, fitted.as_ref()),
            (Some(moments), _) => moments.run(self, &inputs, fitted.as_ref()),
            (None, None) => self.atoms(&inputs, fitted.as_ref()),
        }
    }

    /// `contacts` with the sums that the runs held, for the refinement after them.
    fn held(&self, contacts: Vec<Restraint>) -> Option<Vec<Restraint>> {
        if self.contacts.is_empty() && self.options.sums.is_empty() {
            return None;
        }
        let sums = self.options.sums.iter().map(|own| Restraint {
            quantity: Quantity::Sum(
                (own.sum.iter())
                    .map(|(name, factor)| (*factor, name.clone()))
                    .collect(),
            ),
            target: own.value,
            sigma: own.sigma,
        });
        Some(contacts.into_iter().chain(sums).collect())
    }

    /// What one pattern asks of the atoms, and how many intensities it has.
    fn problem(
        &self,
        inputs: &Inputs<'_>,
        part: &Part<'_>,
        fit: Option<&LeBail>,
    ) -> Result<(Problem, usize), String> {
        let Inputs {
            start,
            name,
            params,
            ..
        } = *inputs;
        let setup = fitted::setup(start, part, name, fit)?;
        let phase = named(&setup, name)?;
        let of_fit = fit.and_then(|fit| fit.of(part));
        let squares = of_fit.and_then(|own| own.squares.as_ref());
        let observed: Vec<Observed> = if let Some(own) = of_fit {
            match squares {
                Some(_) => Vec::new(),
                None => group(&own.fitted.extracted, name, part.overlap).map_err(words)?,
            }
        } else if let Some(path) = part.intensities {
            let list = read_intensities(&text(path)?, phase)
                .map_err(|error| format!("{}: {error}", path.display()))?;
            let mut list = match part.points {
                Some(path) => observed_points(&text(path)?, &list)
                    .map_err(|error| format!("{}: {error}", path.display()))?,
                None => list,
            };
            if part.overlap.equal {
                list.iter_mut().for_each(|own| own.sigma = 1.0);
            }
            part.overlap.cut(&mut list);
            list
        } else {
            let list = self
                .own_list(start, part)?
                .ok_or("the search has no intensities")?;
            let mut list = listed(&list, start, part.member, name, part.overlap)?;
            part.overlap.cut(&mut list);
            list
        };
        let bodies = &start.experiment.bodies;
        let contacts = &self.contacts;
        let problem = match squares {
            Some(own) => Problem::of_profile(&setup, name, bodies, params, own, contacts),
            None => Problem::new(&setup, name, bodies, params, &observed, contacts),
        };
        let problem = problem.and_then(|own| own.joined(&self.periodic));
        let mut problem = problem.map_err(words)?;
        if let Some(cost) = part.cost {
            problem = problem.costing(cost).map_err(words)?;
        }
        if part.scale == Some(Scale::Kept) {
            let kept = scale(start, part.member, name);
            problem = problem.scaled(kept).map_err(words)?;
        }
        let count = squares.map_or(observed.len(), |own| own.reflections.len());
        Ok((problem, count))
    }

    fn atoms(&self, inputs: &Inputs<'_>, fit: Option<&LeBail>) -> Result<Ended, String> {
        let Inputs {
            start, parts, name, ..
        } = *inputs;
        let mut lines = fit.map(|own| own.lines.clone()).unwrap_or_default();
        let (mut problems, mut patterns) = (Vec::new(), Vec::new());
        for part in parts {
            let (problem, observed) =
                (self.problem(inputs, part, fit)).map_err(|reason| inputs.of_part(part, reason))?;
            patterns.push(inputs.explained(part, observed, fit));
            problems.push(problem);
            if part.scale == Some(Scale::Kept) {
                lines.extend(kept(start, part.member, name));
            }
        }
        let all: Vec<_> = (parts.iter().zip(&problems))
            .map(|(part, problem)| (part.weight, problem))
            .collect();
        let report = search_several(&all, &self.options, inputs.control, inputs.finished);
        let report = report.map_err(words)?;
        let problem = &problems[0];
        let cell = named(&fitted::setup(start, &parts[0], name, fit)?, name)?.cell();
        let candidates = (report.solutions.into_iter())
            .map(|solution| {
                let values = &report.runs[solution.runs[0]].values;
                let restraints = self.held(problem.restraints(values)?);
                let mut all = lines.clone();
                all.extend(values.clone());
                Ok(Candidate {
                    atoms: problem.atoms(values)?,
                    moments: Vec::new(),
                    cell,
                    solved: Solved {
                        values: all,
                        bodies: self.bodies.clone(),
                        restraints,
                    },
                    runs: solution.runs,
                    cost: solution.cost,
                    spread: solution.spread,
                    spread_in: SpreadIn::Angstrom,
                })
            })
            .collect::<Result<_, crate::search::SearchError>>()
            .map_err(words)?;
        let warnings: Vec<&[String]> = problems.iter().map(|own| own.warnings()).collect();
        let found = Found {
            runs: report.runs,
            candidates,
            patterns,
            warnings: inputs.said(&warnings),
        };
        Ok((report.cancelled, found))
    }
}

/// The scale of the phase, for [`Command::TakeSolution`] to keep.
fn kept(start: &Snapshot, member: usize, phase: &str) -> Option<(String, f64)> {
    let name = joint::outside(&format!("{phase}/scale"), start, member);
    let own = start.params.get(&name)?;
    (!matches!(own.state, State::Tied(_))).then_some((name, own.value))
}
