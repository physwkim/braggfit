//! The search of [`super::Search`] for the magnetic moments of a phase whose atoms are known.

use std::collections::BTreeMap;

use hrpd_engine::{IntensityList, Member, Param, Params, Phase, State};
use hrpd_search::{Intensities, Scale, Solution, read_points};
use serde::{Deserialize, Serialize};

use super::joint::{inside, outside};
use super::{
    Candidate, Ended, Found, Inputs, LeBail, Search, Solved, limited, refuse, text, words,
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
    let Member { name, setup, .. } = &patterns[member];
    if patterns.len() == 1 {
        return all.clone();
    }
    let own = |(key, param): (&String, &Param)| {
        let rest = key.strip_prefix(name).and_then(|v| v.strip_prefix('/'));
        let key = match rest {
            None => key.clone(),
            Some(rest) => {
                let phase = rest.split('/').next();
                match setup.phases.iter().any(|own| phase == Some(&*own.name)) {
                    true => rest.to_owned(),
                    false => format!("pattern/{rest}"),
                }
            }
        };
        (key, param.clone())
    };
    all.iter().map(own).collect()
}

pub(super) fn is_moment(phase: &Phase, name: &str) -> bool {
    names(phase).iter().any(|own| own == name)
}

fn told(phase: &Phase, values: &BTreeMap<String, f64>) -> Result<Vec<FoundMoment>, String> {
    let mut left: BTreeMap<&str, f64> = (values.iter())
        .filter_map(|(name, value)| {
            let own = name.strip_prefix(&phase.name)?.strip_prefix('/')?;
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
        name: name.to_owned(),
        largest: None,
        values: vec![(name.to_owned(), value)],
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
        member: usize,
        phase: &Phase,
    ) -> Result<Params, String> {
        let mut params = self.components(start, member, phase)?;
        params.extend(self.domains(start, member, phase)?);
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
    /// gives no narrower limits.
    pub(super) fn domains(
        &self,
        start: &Snapshot,
        member: usize,
        phase: &Phase,
    ) -> Result<Params, String> {
        if !self.shares {
            return Ok(Params::new());
        }
        let setup = &start.experiment.patterns[member].setup;
        let values = local(&start.params, start, member);
        let own = hrpd_search::domain_shares(setup, &phase.name, &values).map_err(words)?;
        if own.is_empty() {
            return refuse(format!(
                "{} has no magnetic domains whose shares could be searched",
                phase.name
            ));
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

    pub(super) fn run(
        &self,
        search: &Search,
        inputs: &Inputs<'_>,
        fitted: Option<LeBail>,
    ) -> Result<Ended, String> {
        let Inputs {
            start,
            member,
            name,
            params,
            control,
            finished,
        } = *inputs;
        let of = (start, member, name);
        let mut lines = BTreeMap::new();
        let mut factors = None;
        let problem = match &fitted {
            None => {
                let points = match &search.points {
                    Some(path) => {
                        let list = IntensityList::of(&start.experiment.patterns[member].setup);
                        let list = list.ok_or("the pattern is no list of intensities")?;
                        let count = list.observations.iter().map(Vec::len).sum();
                        let mut points = read_points(&text(path)?, count)
                            .map_err(|error| format!("{}: {error}", path.display()))?;
                        if search.overlap.equal {
                            points.iter_mut().for_each(|own| own.sigma = 1.0);
                        }
                        Some(points)
                    }
                    None => None,
                };
                let given = match &points {
                    Some(points) => Intensities::Points(points),
                    None => Intensities::List(search.overlap),
                };
                self.problem(search, of, params, given, None)
            }
            Some(own) => {
                lines.clone_from(&own.lines);
                factors = Some(own.fitted.factors);
                let areas = &own.fitted.extracted;
                let given = match &own.squares {
                    Some(squares) => Intensities::Profile(areas, squares),
                    None => Intensities::Areas(areas, search.overlap),
                };
                self.problem(search, of, params, given, Some(own))
            }
        };
        let inside = |name: &String| inside(name, start, member);
        let periodic: Vec<String> = search.periodic.iter().map(inside).collect();
        let problem = problem?
            .joined(&periodic)
            .and_then(|own| own.switched(&self.either))
            .and_then(|own| own.costing(search.cost))
            .map_err(words)?;
        let mut options = search.options.clone();
        let steps = search.options.steps.iter();
        options.steps = steps.map(|(name, step)| (inside(name), *step)).collect();
        for held in &mut options.sums {
            let sum = held.sum.iter();
            held.sum = sum.map(|(name, factor)| (inside(name), *factor)).collect();
        }
        let report = (problem.search(&options, control, finished)).map_err(words)?;
        let mut warnings = problem.warnings();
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
        // What the sizes of the moments go with, for [`crate::Command::TakeSolution`] to keep.
        let scale = outside(&format!("{name}/scale"), start, member);
        if problem.scale() == Scale::Kept
            && let Some(own) = start.params.get(&scale)
            && !matches!(own.state, State::Tied(_))
        {
            lines.insert(scale, own.value);
        }
        let of = search.phase(&start.experiment.patterns[member].setup)?;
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
            let named = named.into_iter();
            all.extend(named.map(|(name, value)| (outside(&name, start, member), value)));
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
            observed: problem.observed(),
            runs: report.runs,
            factors,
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
