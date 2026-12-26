//! The search of [`super::Search`] for the magnetic moments of a phase whose atoms are known.

use std::collections::BTreeMap;

use hrpd_engine::{IntensityList, Member, Param, Params, Phase, State};
use hrpd_search::{Intensities, Scale, Solution, read_points};
use serde::{Deserialize, Serialize};

use super::joint::{Either, Problems, outside};
use super::{
    Candidate, Ended, Found, Inputs, LeBail, Part, Search, Solved, kept, limited, named, refuse,
    text, words,
};
use crate::Snapshot;
use crate::moments::{entries, largest};

/// Solutions whose costs differ by less than this part explain the data equally well.
const ALIKE: f64 = 1.0e-3;
/// A misfit below this is rounding.
const EXACT: f64 = 1.0e-9;

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct SearchMoments {
    /// Moves the atoms and rigid bodies as well, and the extinction of a crystal where it has
    /// limits.
    pub atoms: bool,
    /// Components and amplitudes without limits of their own are searched up to this on either
    /// side of 0.
    pub largest: f64,
    /// Searches the shares of the magnetic domains as well: none below 0, and 1 in total.
    pub shares: bool,
    /// Left out: fitted if some of the intensities are of nuclei, and otherwise kept.
    pub scale: Option<Scale>,
    /// Pairs of parameters of which one at a time is not 0, as the real and the imaginary part of
    /// a coefficient that is one or the other.
    pub either: Vec<[String; 2]>,
}

impl Default for SearchMoments {
    fn default() -> Self {
        Self {
            atoms: false,
            largest: 10.0,
            shares: false,
            scale: None,
            either: Vec::new(),
        }
    }
}

/// What a solution makes of one atom, or of the atoms that basis vectors are for.
#[derive(Clone, Debug, PartialEq)]
pub struct FoundMoment {
    /// Of the entry of the magnetic structure; of a parameter that belongs to none, its own.
    pub name: String,
    /// The largest moment in the crystal, μB.
    pub largest: Option<f64>,
    /// By the last part of the names of the parameters.
    pub values: Vec<(String, f64)>,
}

/// `all` by the names that the pattern alone has.
pub(super) fn local(all: &Params, start: &Snapshot, member: usize) -> Params {
    let patterns = &start.experiment.patterns;
    if patterns.len() == 1 {
        return all.clone();
    }
    // What the pattern has of its own takes the place of what the patterns share.
    let mut local = all.clone();
    let own =
        |(key, param): (&String, &Param)| Some((local_name(key, start, member)?, param.clone()));
    local.extend(all.iter().filter_map(own));
    local
}

/// The name that the pattern alone has for `name`, where it is of nothing but this pattern.
pub(super) fn local_name(name: &str, start: &Snapshot, member: usize) -> Option<String> {
    let Member {
        name: own, setup, ..
    } = &start.experiment.patterns[member];
    let rest = name.strip_prefix(own)?.strip_prefix('/')?;
    let phase = rest.split('/').next();
    Some(
        match setup.phases.iter().any(|own| phase == Some(&*own.name)) {
            true => rest.to_owned(),
            false => format!("pattern/{rest}"),
        },
    )
}

fn told(phase: &Phase, values: &BTreeMap<String, f64>) -> Result<Vec<FoundMoment>, String> {
    let mut left: BTreeMap<String, f64> = (values.iter())
        .filter_map(|(name, value)| {
            // What is of one pattern alone has the name of this before that of the phase.
            let own = match name.strip_prefix(&phase.name) {
                Some(own) => own.strip_prefix('/')?.to_owned(),
                None => {
                    let (pattern, own) = name.split_once(&format!("/{}/", phase.name))?;
                    format!("{pattern}/{own}")
                }
            };
            Some((own, *value))
        })
        .collect();
    let mut found = Vec::new();
    for (entry, largest) in entries(phase).iter().zip(largest(phase)?) {
        let of = |last: &String| {
            Some((
                last.clone(),
                left.remove(&*format!("{}/{last}", entry.name))?,
            ))
        };
        found.push(FoundMoment {
            name: entry.name.to_owned(),
            largest: Some(largest),
            values: entry.numbers.iter().filter_map(of).collect(),
        });
    }
    found.extend(left.into_iter().map(|(name, value)| FoundMoment {
        name: name.clone(),
        largest: None,
        values: vec![(name, value)],
    }));
    Ok(found)
}

impl SearchMoments {
    /// What the other fields of the search ask that has no meaning for moments.
    pub(super) fn check(&self, search: &Search) -> Result<(), String> {
        if search.intensities.is_some() {
            return refuse(
                "a search for moments has no use for a file with `intensities`: make it a pattern"
                    .into(),
            );
        }
        let not = [
            (search.bodies.is_some(), "`bodies`"),
            (search.around.is_some(), "`around`"),
            (!search.contacts.is_empty(), "`contacts`"),
        ];
        if let Some((_, what)) = not.iter().find(|(given, _)| *given && !self.atoms) {
            return refuse(format!(
                "a search for moments has no use for {what} unless the `atoms` move as well"
            ));
        }
        if !(self.largest > 0.0 && self.largest.is_finite()) {
            return refuse("the largest moment must be a number above zero".into());
        }
        Ok(())
    }

    pub(super) fn params(
        &self,
        search: &Search,
        start: &Snapshot,
        parts: &[Part<'_>],
        phase: &Phase,
    ) -> Result<Params, String> {
        let member = parts[0].member;
        for part in &parts[1..] {
            let Member { name, setup, .. } = &start.experiment.patterns[part.member];
            if named(setup, &phase.name)?.magnetic.is_none() {
                return refuse(format!(
                    "{name} says nothing of the moments of {}: leave it out, or search the \
                     `atoms` as well",
                    phase.name
                ));
            }
        }
        let mut params = self.components(start, member, phase)?;
        params.extend(self.domains(start, parts, phase)?);
        search.limit(&mut params, &format!("moment parameter of {}", phase.name))?;
        search.periods(&params)?;
        Ok(params)
    }

    /// The moments as the project has them, within [`Self::largest`].
    pub(super) fn components(
        &self,
        start: &Snapshot,
        member: usize,
        phase: &Phase,
    ) -> Result<Params, String> {
        let setup = &start.experiment.patterns[member].setup;
        let values = local(&start.params, start, member);
        let mut params = hrpd_search::moments(setup, &phase.name, &values).map_err(words)?;
        for name in names(phase) {
            if let Some(Param {
                state: State::Tied(formula),
                ..
            }) = start.params.get(&name)
                && !params.contains_key(&name)
            {
                return refuse(format!(
                    "{name} is tied to {formula}, but the search takes moments by their \
                     components: give them so"
                ));
            }
        }
        for (name, param) in &mut params {
            let own = start.params.get(name).map(|own| &own.state);
            param.state = match own {
                Some(State::Tied(formula)) => State::Tied(formula.clone()),
                Some(
                    state @ State::Free {
                        min: Some(_),
                        max: Some(_),
                    },
                ) => state.clone(),
                _ => State::Free {
                    min: Some(-self.largest),
                    max: Some(self.largest),
                },
            };
        }
        for name in self.either.iter().flatten() {
            if !params.contains_key(name) {
                return refuse(format!("{name} is no moment parameter of {}", phase.name));
            }
        }
        Ok(params)
    }

    /// The shares of the domains, where they are to be searched, from 0 to 1 where the project
    /// gives no narrower limits. The patterns have them in common, by the names of the first.
    pub(super) fn domains(
        &self,
        start: &Snapshot,
        parts: &[Part<'_>],
        phase: &Phase,
    ) -> Result<Params, String> {
        if !self.shares {
            return Ok(Params::new());
        }
        let of = |part: &Part<'_>| {
            let setup = &start.experiment.patterns[part.member].setup;
            let values = local(&start.params, start, part.member);
            hrpd_search::domain_shares(setup, &phase.name, &values).map_err(words)
        };
        let member = parts[0].member;
        let own = of(&parts[0])?;
        if own.is_empty() {
            return refuse(format!(
                "{} has no magnetic domains whose shares could be searched",
                phase.name
            ));
        }
        for part in &parts[1..] {
            let Member { name, setup, .. } = &start.experiment.patterns[part.member];
            if named(setup, &phase.name)?.magnetic.is_some() && !of(part)?.keys().eq(own.keys()) {
                return refuse(format!(
                    "{name} does not have the same magnetic domains as {}, so that the patterns \
                     have no shares in common",
                    start.experiment.patterns[member].name
                ));
            }
        }
        let given = |(name, mut param): (String, Param)| {
            let name = outside(&name, start, member);
            param.state = match start.params.get(&name).map(|own| &own.state) {
                Some(state) if limited(state) || matches!(state, State::Tied(_)) => state.clone(),
                _ => State::Free {
                    min: Some(0.0),
                    max: Some(1.0),
                },
            };
            (name, param)
        };
        Ok(own.into_iter().map(given).collect())
    }

    /// What `part` asks of the moments, and of the atoms where they move.
    fn part(
        &self,
        search: &Search,
        inputs: &Inputs<'_>,
        part: &Part<'_>,
        fit: Option<&LeBail>,
    ) -> Result<Either, String> {
        if let Some(own) = fit.and_then(|fit| fit.of(part)) {
            let areas = &own.fitted.extracted;
            let given = match &own.squares {
                Some(squares) => Intensities::Profile(areas, squares),
                None => Intensities::Areas(areas, part.overlap),
            };
            return self.problem(search, inputs, part, given, fit);
        }
        let Some(path) = part.points else {
            return self.problem(search, inputs, part, Intensities::List(part.overlap), fit);
        };
        let list = IntensityList::of(&inputs.start.experiment.patterns[part.member].setup);
        let list = list.ok_or("the pattern is no list of intensities")?;
        let count = list.observations.iter().map(Vec::len).sum();
        let mut points = read_points(&text(path)?, count)
            .map_err(|error| format!("{}: {error}", path.display()))?;
        if part.overlap.equal {
            points.iter_mut().for_each(|own| own.sigma = 1.0);
        }
        self.problem(search, inputs, part, Intensities::Points(&points), fit)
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
            control,
            finished,
            ..
        } = *inputs;
        // The names of the runs are those of the first.
        let member = parts[0].member;
        let inside = |name: &String| inputs.within(name);
        let periodic: Vec<String> = search.periodic.iter().map(inside).collect();
        let mut problems = Vec::new();
        for part in parts {
            let problem = self.part(search, inputs, part, fit);
            problems.push(problem.map_err(|reason| inputs.of_part(part, reason))?);
        }
        let problems = Problems::new(problems, |i, own| {
            own.joined(&periodic)?
                .switched(&self.either)?
                .costing(parts[i].cost)
        });
        let problems = problems.map_err(words)?;
        let mut options = search.options.clone();
        let steps = search.options.steps.iter();
        options.steps = steps.map(|(name, step)| (inside(name), *step)).collect();
        for held in &mut options.sums {
            let sum = held.sum.iter();
            held.sum = sum.map(|(name, factor)| (inside(name), *factor)).collect();
        }
        let weights: Vec<f64> = parts.iter().map(|part| part.weight).collect();
        let report = (problems.search(&weights, &options, control, finished)).map_err(words)?;
        let all = &problems.0;
        let problem = &all[0];
        let warnings: Vec<Vec<String>> = all.iter().map(Either::warnings).collect();
        let warnings: Vec<&[String]> = warnings.iter().map(Vec::as_slice).collect();
        let mut warnings = inputs.said(&warnings);
        warnings.extend(self.held(search, inputs)?);
        warnings.extend(alike(&report.solutions, self.shares));
        for (i, solution) in report.solutions.iter().enumerate() {
            let open = &report.runs[solution.runs[0]].undetermined;
            if !open.is_empty() {
                let open: Vec<String> = (open.iter())
                    .map(|name| outside(name, start, member))
                    .collect();
                warnings.push(format!(
                    "the data do not determine {} at solution {}: another value explains them as \
                     well",
                    open.join(", "),
                    i + 1
                ));
            }
        }
        let mut lines = fit.map(|own| own.lines.clone()).unwrap_or_default();
        let mut patterns = Vec::new();
        for (part, own) in parts.iter().zip(all) {
            patterns.push(inputs.explained(part, own.observed(), fit));
            if own.scale() == Scale::Kept {
                lines.extend(kept(start, part.member, name));
            }
        }
        let of = super::named(&start.experiment.patterns[member].setup, name)?;
        let places = match self.atoms {
            true => search.places(start, of)?.0,
            false => Params::new(),
        };
        let candidate = |solution: Solution| {
            let values = &report.runs[solution.runs[0]].values;
            let phase = problem.phase(values).map_err(words)?;
            let named = problem.named(values).map_err(words)?;
            let mut beside = named.clone();
            beside.retain(|name, _| !places.contains_key(name));
            let moments = told(&phase, &beside)?;
            let mut all = lines.clone();
            for part in parts {
                // The shares of the domains are written with each pattern that has them.
                let own = named.iter().filter_map(|(name, value)| {
                    let name = outside(name, start, part.member);
                    let known = part.member == member || start.params.contains_key(&name);
                    known.then_some((name, *value))
                });
                all.extend(own);
            }
            let contacts = problem.restraints(values).map_err(words)?;
            let restraints = search.held(contacts);
            Ok(Candidate {
                atoms: problem.atoms(values).map_err(words)?,
                moments,
                cell: phase.cell(),
                solved: Solved {
                    values: all,
                    bodies: search.bodies.clone(),
                    restraints,
                },
                runs: solution.runs,
                cost: solution.cost,
                spread: solution.spread,
            })
        };
        let candidates = report.solutions.into_iter().map(candidate);
        let candidates = candidates.collect::<Result<_, String>>()?;
        let found = Found {
            candidates,
            patterns,
            runs: report.runs,
            warnings,
        };
        Ok((report.cancelled, found))
    }
}

fn alike(solutions: &[Solution], shares: bool) -> Option<String> {
    let best = solutions.first()?.cost;
    let same = |own: &&Solution| own.cost - best <= ALIKE * best + EXACT;
    let count = solutions.iter().take_while(same).count();
    (count > 1).then(|| {
        let domains = match shares {
            true => "; they may differ only in which of the domains is called the first",
            false => "",
        };
        format!(
            "the first {count} solutions explain the intensities equally well: these data do not \
             tell them apart{domains}"
        )
    })
}

/// Of all moment parameters of the phase, as the project has them.
pub fn names(phase: &Phase) -> Vec<String> {
    let own = entries(phase);
    let own = own.iter().flat_map(|entry| {
        let of = |last| format!("{}/{}/{last}", phase.name, entry.name);
        entry.numbers.iter().map(of).collect::<Vec<_>>()
    });
    own.collect()
}
