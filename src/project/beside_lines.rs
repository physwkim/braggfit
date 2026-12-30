//! The patterns with lines on their own: a Le Bail fit leaves out those that have none.

use std::collections::BTreeMap;
use std::sync::Arc;

use crate::engine::{
    Covariance, EngineError, Experiment, Extracted, Formula, IntensityList, Member, Outcome,
    Params, Quantity, Restraint, State, parameters, resolve,
};

use crate::project::axis::Axis;
use crate::project::{Method, Snapshot};

/// The patterns that a Le Bail fit can have, by position: no lists and no G(r).
pub(crate) fn with_lines(experiment: &Experiment) -> Vec<usize> {
    let patterns = experiment.patterns.iter().enumerate();
    let own = patterns.filter(|(_, own)| {
        IntensityList::of(&own.setup).is_none() && Axis::of(&own.setup) != Axis::Distance
    });
    own.map(|(i, _)| i).collect()
}

/// The name that the pattern alone has for `name`, where it is of nothing but this pattern.
pub(crate) fn local_name(name: &str, start: &Snapshot, member: usize) -> Option<String> {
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

/// Some patterns of a project without the others.
pub(crate) struct Apart {
    pub snapshot: Snapshot,
    /// By position in the project.
    pub members: Vec<usize>,
    /// The parameters that they have, by the names of the project, with those here.
    names: Vec<(String, String)>,
}

impl Apart {
    /// What a fit by `method` has of `start`, where it leaves something out.
    pub fn of(start: &Snapshot, method: Method) -> Result<Option<Self>, EngineError> {
        let members = with_lines(&start.experiment);
        if method == Method::Rietveld
            || members.is_empty()
            || members.len() == start.experiment.patterns.len()
        {
            return Ok(None);
        }
        Self::new(start, members).map(Some)
    }

    pub fn new(start: &Snapshot, members: Vec<usize>) -> Result<Self, EngineError> {
        if members.len() == start.experiment.patterns.len() {
            let names = start.params.keys();
            return Ok(Self {
                snapshot: start.clone(),
                members,
                names: names.map(|name| (name.clone(), name.clone())).collect(),
            });
        }
        let mut experiment = Experiment {
            patterns: (members.iter())
                .map(|i| start.experiment.patterns[*i].clone())
                .collect(),
            // Those with a say in a Le Bail fit need the names here.
            restraints: Vec::new(),
            restraints_by_chi2: start.experiment.restraints_by_chi2,
            bodies: Vec::new(),
        };
        let known = parameters(&experiment)?;
        let own = |name: &str, i: usize| {
            local_name(name, start, i).filter(|own| match members[..] {
                [_] => known.contains_key(own),
                // A cell of its own is none of the parameters that every pattern has.
                _ => known.contains_key(name) || known.contains_key(own),
            })
        };
        let mut names: BTreeMap<String, String> = (start.params.keys())
            .filter(|name| known.contains_key(*name))
            .map(|name| (name.clone(), name.clone()))
            .collect();
        for name in start.params.keys() {
            if let Some(own) = members.iter().find_map(|i| own(name, *i)) {
                let now = match members[..] {
                    [_] => own,
                    _ => name.clone(),
                };
                names.retain(|_, taken| *taken != now);
                names.insert(name.clone(), now);
            }
        }
        let names: Vec<(String, String)> = names.into_iter().collect();
        let mut params = known;
        for (name, now) in &names {
            let mut own = start.params[name].clone();
            if let State::Tied(formula) = &own.state {
                own.state = tied(formula, &names)?.map_or(State::Fixed, State::Tied);
            }
            params.insert(now.clone(), own);
        }
        experiment.restraints = (start.experiment.restraints.iter())
            .filter_map(|own| summed(own, |name| new_name(name, &names).cloned()))
            .collect();
        let mut snapshot = start.clone();
        snapshot.experiment = Arc::new(experiment);
        snapshot.params = params;
        Ok(Self {
            snapshot,
            members,
            names,
        })
    }

    /// Whether they have the parameter `name` of the project.
    pub fn has(&self, name: &str) -> bool {
        self.names.iter().any(|(own, _)| own == name)
    }

    /// The parameter `now` here, as the project calls it.
    fn name(&self, now: &str) -> String {
        let own = self.names.iter().find(|(_, own)| own == now);
        own.map_or(now, |(name, _)| name).to_owned()
    }

    /// `text` about parameters here, by the names of the project.
    fn told(&self, text: &str) -> String {
        let of_name = |c: char| c.is_alphanumeric() || "/_-+'".contains(c);
        let mut told = String::new();
        let mut rest = text;
        while let Some(first) = rest.chars().next() {
            let own = self.names.iter().filter(|(name, now)| {
                name != now
                    && !told.ends_with(of_name)
                    && (rest.strip_prefix(&**now)).is_some_and(|after| !after.starts_with(of_name))
            });
            let (new, length) = match own.max_by_key(|(_, now)| now.len()) {
                Some((name, now)) => (name.clone(), now.len()),
                None => (first.to_string(), first.len_utf8()),
            };
            told += &new;
            rest = &rest[length..];
        }
        told
    }

    /// Those of the project, with the values of `fitted` here.
    pub fn params(&self, start: &Snapshot, fitted: &Params) -> Params {
        let mut params = start.params.clone();
        for (name, now) in &self.names {
            if let (Some(own), Some(fitted)) = (params.get_mut(name), fitted.get(now)) {
                own.value = fitted.value;
            }
        }
        // One of a pattern left out may follow one that was fitted.
        resolve(&*start.experiment, &params).unwrap_or(params)
    }

    /// `own` of each pattern here, by position in the project.
    pub fn placed(&self, start: &Snapshot, own: &[Vec<Extracted>]) -> Vec<Vec<Extracted>> {
        let mut all = vec![Vec::new(); start.experiment.patterns.len()];
        for (member, own) in self.members.iter().zip(own) {
            all[*member].clone_from(own);
        }
        all
    }

    /// The outcome of a fit here as one of the project. The patterns that it left out are not in
    /// it.
    pub fn whole(&self, start: &Snapshot, mut outcome: Outcome) -> Result<Outcome, EngineError> {
        for value in &mut outcome.values {
            value.name = self.name(&value.name);
            value.held_by.iter_mut().for_each(|by| *by = self.told(by));
        }
        if let Some(own) = &outcome.covariance {
            let names = own.names().iter().map(|name| self.name(name)).collect();
            outcome.covariance = Some(Covariance::new(names, own.matrix().to_vec())?);
        }
        for own in &mut outcome.restraints {
            if let Some(named) = summed(&own.restraint, |now| Some(self.name(now))) {
                own.restraint = named;
            }
        }
        for (a, b) in &mut outcome.unresolved {
            (*a, *b) = (self.name(a), self.name(b));
        }
        let many = outcome.undetermined.iter();
        outcome.undetermined = many
            .map(|(name, by)| (self.name(name), by.iter().map(|n| self.name(n)).collect()))
            .collect();
        let mut warnings: Vec<String> = self.left_out(start).collect();
        warnings.extend(self.unfollowed(start));
        warnings.extend(outcome.warnings.iter().map(|text| self.told(text)));
        outcome.warnings = warnings;
        outcome.params = self.params(start, &outcome.params);
        Ok(outcome)
    }

    /// Of the parameters of the project that are not fixed, `held` here and those that only the
    /// others have.
    pub fn held(&self, start: &Snapshot, held: Vec<String>) -> Vec<String> {
        let held: Vec<String> = held.iter().map(|now| self.name(now)).collect();
        let all = start
            .params
            .iter()
            .filter(|(_, own)| own.state != State::Fixed);
        let all = all.filter(|(name, _)| !self.has(name) || held.contains(name));
        all.map(|(name, _)| name.clone()).collect()
    }

    /// The words of the engine by the names of the project.
    pub fn refused(&self, error: EngineError) -> EngineError {
        match error {
            EngineError::Unsupported(text) => EngineError::Unsupported(self.told(&text)),
            EngineError::UnknownParameter(name) => EngineError::UnknownParameter(self.name(&name)),
            error => error,
        }
    }

    fn left_out(&self, start: &Snapshot) -> impl Iterator<Item = String> {
        let all = start.experiment.patterns.iter().enumerate();
        let others = all.filter(|(i, _)| !self.members.contains(i));
        others.map(|(_, Member { name, setup, .. })| {
            let what = match Axis::of(setup) {
                Axis::Distance => "G(r)",
                _ => "a list of intensities",
            };
            format!("{name}{LEFT_OUT}{what} has no lines to take intensities from")
        })
    }

    /// Of the parameters that follow others, those that follow one that only the others have.
    fn unfollowed(&self, start: &Snapshot) -> Option<String> {
        let held = self.names.iter().filter(|(name, now)| {
            matches!(start.params[name].state, State::Tied(_))
                && self.snapshot.params[now].state == State::Fixed
        });
        let held: Vec<&str> = held.map(|(name, _)| &**name).collect();
        (!held.is_empty()).then(|| {
            let names = held.join(", ");
            format!("held, as the pattern that has what they follow is left out: {names}")
        })
    }
}

/// Between the name of a pattern and the reason.
pub(crate) const LEFT_OUT: &str = " is left out of the Le Bail fit: ";

fn new_name<'a>(name: &str, names: &'a [(String, String)]) -> Option<&'a String> {
    let own = names.iter().find(|(old, _)| old == name);
    own.map(|(_, now)| now)
}

/// The restraint of a sum with other names, `None` where one has none or it is of no sum.
fn summed(restraint: &Restraint, new: impl Fn(&str) -> Option<String>) -> Option<Restraint> {
    let Quantity::Sum(terms) = &restraint.quantity else {
        return None;
    };
    let terms = terms
        .iter()
        .map(|(factor, name)| new(name).map(|name| (*factor, name)));
    Some(Restraint {
        quantity: Quantity::Sum(terms.collect::<Option<_>>()?),
        ..restraint.clone()
    })
}

/// `formula` by the new names, `None` where it needs a parameter that is not among them.
fn tied(formula: &Formula, names: &[(String, String)]) -> Result<Option<Formula>, EngineError> {
    let text = formula.to_string();
    let new = |name: &str| new_name(name, names);
    if !text.contains('{') {
        return new(&text).map(|now| Formula::parse(now)).transpose();
    }
    let mut parts = text.split('{');
    let mut own = parts.next().unwrap_or_default().to_owned();
    for part in parts {
        let Some((name, rest)) = part.split_once('}') else {
            return Ok(None);
        };
        let Some(now) = new(name) else {
            return Ok(None);
        };
        own += &format!("{{{now}}}{rest}");
    }
    Formula::parse(&own).map(Some)
}
