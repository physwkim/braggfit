//! The search of [`super::Search`] for the waves of a modulated phase whose average is known.

use std::collections::BTreeMap;

use crate::engine::{Params, Phase, State};
use crate::search::{Intensities, Scale, Solution, WaveProblem, search_waves};
use serde::{Deserialize, Serialize};

use super::moments::{alike, local};
use super::{
    Candidate, Ended, Found, FoundMoment, Inputs, LeBail, Search, Solved, SpreadIn, kept, limited,
    refuse, words,
};
use crate::project::Snapshot;
use crate::project::moments::{entries, largest};

const CENTRE: &str = "crenel_centre";

/// Coefficients without limits of their own are searched up to the largest of their kind on either
/// side of 0; those of displacement parameters stay.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct SearchWaves {
    /// Of positions, as a part of the cell edge.
    pub shift: f64,
    pub occupancy: f64,
    /// Of moments, μB.
    pub moment: f64,
    /// Left out: fitted if some of the intensities are of main reflections, and otherwise kept.
    pub scale: Option<Scale>,
    /// Runs end at one solution where no coefficient differs by more than this part of its range.
    pub same_within: f64,
}

impl Default for SearchWaves {
    fn default() -> Self {
        Self {
            shift: 0.05,
            occupancy: 0.5,
            moment: 10.0,
            scale: None,
            same_within: 0.1,
        }
    }
}

fn last(name: &str) -> &str {
    name.rsplit('/').next().unwrap_or(name)
}

/// Whether the parameter is a coefficient of a wave or an end of a crenel.
#[must_use]
pub fn is_wave(name: &str) -> bool {
    let last = last(name);
    let harmonic = |part: &str| {
        let number = part.strip_prefix(['c', 's', 'l']);
        number.is_some_and(|n| n.parse::<usize>().is_ok())
    };
    last.starts_with("crenel_")
        || last
            .rsplit_once('_')
            .is_some_and(|(_, part)| harmonic(part))
}

fn told(phase: &Phase, values: &BTreeMap<String, f64>) -> Result<Vec<FoundMoment>, String> {
    let entries = entries(phase);
    let moments: BTreeMap<&str, f64> = (entries.iter().map(|own| own.name))
        .zip(largest(phase)?)
        .collect();
    let mut found: Vec<FoundMoment> = Vec::new();
    for (name, value) in values {
        let own = name.strip_prefix(&phase.name).unwrap_or(name);
        let (site, last) = own.rsplit_once('/').unwrap_or_default();
        let site = site.trim_start_matches('/');
        if found.last().is_none_or(|own| own.name != site) {
            found.push(FoundMoment {
                name: site.to_owned(),
                largest: None,
                values: Vec::new(),
            });
        }
        let Some(own) = found.last_mut() else {
            continue;
        };
        if last.starts_with('m') {
            own.largest = moments.get(site).copied();
        }
        own.values.push((last.to_owned(), *value));
    }
    Ok(found)
}

impl SearchWaves {
    /// What the other fields of the search ask that has no meaning for waves.
    pub(super) fn check(&self, search: &Search) -> Result<(), String> {
        let not = [
            (search.moments.is_some(), "`moments`"),
            (search.bodies.is_some(), "`bodies`"),
            (search.around.is_some(), "`around`"),
            (!search.contacts.is_empty(), "`contacts`"),
            (!search.beside.is_empty(), "`beside`"),
            (search.points.is_some(), "`points`"),
        ];
        if let Some((_, what)) = not.iter().find(|(given, _)| *given) {
            return refuse(format!("a search for waves has no use for {what}"));
        }
        if search.intensities.is_some() {
            return refuse(
                "a search for waves has no use for a file with `intensities`: make it a pattern"
                    .into(),
            );
        }
        if search.options.same_within != crate::search::Options::default().same_within {
            return refuse("the `same_within` of a search for waves is in `waves`".into());
        }
        let own = [
            (self.shift, "shift"),
            (self.occupancy, "occupancy"),
            (self.moment, "moment"),
            (self.same_within, "same_within"),
        ];
        match own.iter().find(|(own, _)| !(*own > 0.0 && own.is_finite())) {
            Some((_, name)) => refuse(format!("`{name}` must be a number above zero")),
            None => Ok(()),
        }
    }

    fn range(&self, last: &str) -> Option<[f64; 2]> {
        let largest = match last.split_once('_') {
            _ if last == CENTRE => return Some([0.0, 1.0]),
            _ if last == "crenel_width" => return Some([0.05, 1.0]),
            Some(("occ", _)) => self.occupancy,
            Some(("x" | "y" | "z", _)) => self.shift,
            Some(("mx" | "my" | "mz", _)) | None if last.starts_with('m') => self.moment,
            _ => return None,
        };
        Some([-largest, largest])
    }

    pub(super) fn params(
        &self,
        search: &Search,
        start: &Snapshot,
        member: usize,
        phase: &Phase,
    ) -> Result<Params, String> {
        let setup = &start.experiment.patterns[member].setup;
        let values = local(&start.params, start, member);
        let mut params = crate::search::waves(setup, &phase.name, &values).map_err(words)?;
        for (name, param) in &mut params {
            param.state = match start.params.get(name).map(|own| &own.state) {
                Some(State::Tied(formula)) => State::Tied(formula.clone()),
                Some(state) if limited(state) => state.clone(),
                _ => match self.range(last(name)) {
                    Some([low, high]) => State::Free {
                        min: Some(low),
                        max: Some(high),
                    },
                    None => State::Fixed,
                },
            };
        }
        search.limit(&mut params, &format!("wave parameter of {}", phase.name))?;
        search.periods(&params)?;
        Ok(params)
    }

    pub(super) fn run(
        &self,
        search: &Search,
        inputs: &Inputs<'_>,
        fit: Option<&LeBail>,
    ) -> Result<Ended, String> {
        let Inputs {
            start,
            parts,
            name,
            params,
            control,
            finished,
        } = *inputs;
        let part = &parts[0];
        let setup = super::fitted::setup(start, part, name, fit)?;
        let all = fit.map_or(&start.params, |own| &own.params);
        let values = local(all, start, part.member);
        let intensities = match fit.and_then(|fit| fit.of(part)) {
            Some(own) => match &own.squares {
                Some(squares) => Intensities::Profile(&own.fitted.extracted, squares),
                None => Intensities::Areas(&own.fitted.extracted, part.overlap),
            },
            None => Intensities::List(part.overlap),
        };
        // A whole period has no ends.
        let whole = |state: &State| {
            matches!(state, State::Free { min: Some(low), max: Some(high) }
                if (high - low - 1.0).abs() < 1.0e-9)
        };
        let periods = params.iter().filter(|(name, own)| {
            last(name) == CENTRE && whole(&own.state) && !search.periodic.contains(name)
        });
        let problem = WaveProblem::new(&setup, name, &values, params, intensities, part.scale)
            .and_then(|own| own.costing(part.cost))
            .map_err(words)?;
        let warnings = problem.warnings().to_vec();
        let is_searched = |name: &&String| {
            // Named in a warning instead, as nothing goes with it.
            !(warnings.iter()).any(|text| text.starts_with(&format!("{name} changes none")))
        };
        let periods = periods.map(|(name, _)| name).filter(is_searched);
        let joined: Vec<String> = search.periodic.iter().chain(periods).cloned().collect();
        let problem = problem.joined(&joined).map_err(words)?;
        let mut options = search.options.clone();
        options.same_within = self.same_within;
        let report = search_waves(&problem, &options, control, finished).map_err(words)?;
        let mut warnings = inputs.said(&[&warnings]);
        warnings.extend(alike(&report.solutions, false));
        let mut lines = fit.map(|own| own.lines.clone()).unwrap_or_default();
        if problem.scale() == Scale::Kept {
            lines.extend(kept(start, part.member, name));
        }
        let candidate = |solution: Solution| {
            let values = &report.runs[solution.runs[0]].values;
            let phase = problem.phase(values).map_err(words)?;
            let mut all = lines.clone();
            all.extend(values.clone());
            Ok(Candidate {
                atoms: BTreeMap::new(),
                moments: told(&phase, values)?,
                cell: phase.cell(),
                solved: Solved {
                    values: all,
                    bodies: None,
                    restraints: search.held(Vec::new()),
                },
                runs: solution.runs,
                cost: solution.cost,
                spread: solution.spread,
                spread_in: SpreadIn::Range,
            })
        };
        let candidates = report.solutions.into_iter().map(candidate);
        let found = Found {
            candidates: candidates.collect::<Result<_, String>>()?,
            patterns: vec![inputs.explained(part, problem.observed(), fit)],
            runs: report.runs,
            warnings,
        };
        Ok((report.cancelled, found))
    }
}
