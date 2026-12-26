//! What the search for moments asks of its problem, whether the atoms move as well or not.

use std::collections::BTreeMap;

use hrpd_engine::{Control, Member, Params, Phase, Restraint, State};
use hrpd_search::{
    Cost, Intensities, JointProblem, MomentProblem, Options, Report, Run, Scale, SearchError,
    beside_positions, domain_shares, search_joint, search_moments,
};

use super::{LeBail, Search, SearchMoments, limited, refuse, words};
use crate::Snapshot;

type Values = BTreeMap<String, f64>;

#[expect(clippy::large_enum_variant)]
pub(super) enum Either {
    Moments(MomentProblem),
    Joint(JointProblem),
}

impl Either {
    pub fn joined(self, names: &[String]) -> Result<Self, SearchError> {
        match self {
            Self::Moments(own) => own.joined(names).map(Self::Moments),
            Self::Joint(own) => own.joined(names).map(Self::Joint),
        }
    }

    pub fn switched(self, pairs: &[[String; 2]]) -> Result<Self, SearchError> {
        match self {
            Self::Moments(own) => own.switched(pairs).map(Self::Moments),
            Self::Joint(own) => own.switched(pairs).map(Self::Joint),
        }
    }

    pub fn costing(self, cost: Option<Cost>) -> Result<Self, SearchError> {
        match self {
            Self::Moments(own) => own.costing(cost).map(Self::Moments),
            Self::Joint(own) => own.costing(cost).map(Self::Joint),
        }
    }

    pub fn search(
        &self,
        options: &Options,
        control: &Control,
        finished: &(dyn Fn(&Run) + Sync),
    ) -> Result<Report, SearchError> {
        match self {
            Self::Moments(own) => search_moments(own, options, control, finished),
            Self::Joint(own) => search_joint(own, options, control, finished),
        }
    }

    pub fn warnings(&self) -> Vec<String> {
        match self {
            Self::Moments(own) => own.warnings().to_vec(),
            Self::Joint(own) => own.warnings(),
        }
    }

    pub fn scale(&self) -> Scale {
        match self {
            Self::Moments(own) => own.scale(),
            Self::Joint(own) => own.scale(),
        }
    }

    pub fn observed(&self) -> usize {
        match self {
            Self::Moments(own) => own.observed(),
            Self::Joint(own) => own.observed(),
        }
    }

    pub fn phase(&self, values: &Values) -> Result<Phase, SearchError> {
        match self {
            Self::Moments(own) => own.phase(values),
            Self::Joint(own) => own.phase(values),
        }
    }

    pub fn named(&self, values: &Values) -> Result<Values, SearchError> {
        match self {
            Self::Moments(own) => own.named(values),
            Self::Joint(own) => own.named(values),
        }
    }

    /// Empty where they stay.
    pub fn atoms(&self, values: &Values) -> Result<BTreeMap<String, [f64; 3]>, SearchError> {
        match self {
            Self::Moments(_) => Ok(BTreeMap::new()),
            Self::Joint(own) => own.atoms(values),
        }
    }

    pub fn restraints(&self, values: &Values) -> Result<Vec<Restraint>, SearchError> {
        match self {
            Self::Moments(_) => Ok(Vec::new()),
            Self::Joint(own) => own.restraints(values),
        }
    }
}

/// The name in the project of what the pattern alone calls `name`.
pub(super) fn outside(name: &str, start: &Snapshot, member: usize) -> String {
    let long = format!("{}/{name}", start.experiment.patterns[member].name);
    match start.params.contains_key(name) || !start.params.contains_key(&long) {
        true => name.to_owned(),
        false => long,
    }
}

/// The name that the pattern alone has for `name` of the project.
pub(super) fn inside(name: &str, start: &Snapshot, member: usize) -> String {
    let prefix = format!("{}/", start.experiment.patterns[member].name);
    match name.strip_prefix(&prefix) {
        Some(own) if outside(own, start, member) == *name => own.to_owned(),
        _ => name.to_owned(),
    }
}

impl SearchMoments {
    /// The positions, the moments and the extinction of the phase, as they are to be searched.
    pub(super) fn all(
        &self,
        search: &Search,
        start: &Snapshot,
        member: usize,
        phase: &Phase,
    ) -> Result<Params, String> {
        let (mut params, others) = search.places(start, phase)?;
        params.extend(self.components(start, member, phase)?);
        params.extend(self.domains(start, member, phase)?);
        let Member { setup, .. } = &start.experiment.patterns[member];
        let values = super::moments::local(&start.params, start, member);
        let beside = beside_positions(setup, &phase.name, &values).map_err(words)?;
        for (name, mut own) in beside {
            let name = outside(&name, start, member);
            if params.contains_key(&name) || super::moments::is_moment(phase, &name) {
                continue;
            }
            // What weakens the reflections is searched only where it is given limits.
            if matches!(&own.state, State::Free { .. }) || !start.params.contains_key(&name) {
                own.state = State::Fixed;
            }
            if let Some(given) = start.params.get(&name)
                && (limited(&given.state) || matches!(given.state, State::Tied(_)))
            {
                own.state = given.state.clone();
            }
            params.insert(name, own);
        }
        let what = format!(
            "position, moment, share or extinction parameter of {}",
            phase.name
        );
        search.limit(&mut params, &what)?;
        search.bound(start, phase, &mut params, &others)?;
        search.periods(&params)?;
        Ok(params)
    }

    pub(super) fn problem(
        &self,
        search: &Search,
        (start, member, name): (&Snapshot, usize, &str),
        params: &Params,
        intensities: Intensities<'_>,
        fitted: Option<&LeBail>,
    ) -> Result<Either, String> {
        let mut setup = start.experiment.patterns[member].setup.clone();
        let mut values = &start.params;
        if let Some(own) = fitted {
            setup.phases.clone_from(&own.fitted.phases);
            values = &own.params;
        }
        let values = super::moments::local(values, start, member);
        if !self.atoms {
            let own = params.iter();
            let own = own.map(|(name, param)| (inside(name, start, member), param.clone()));
            let own = own.collect();
            let own = MomentProblem::new(&setup, name, &values, &own, intensities, self.scale);
            return own.map(Either::Moments).map_err(words);
        }
        let mut beside = beside_positions(&setup, name, &values).map_err(words)?;
        if self.shares {
            beside.extend(domain_shares(&setup, name, &values).map_err(words)?);
        }
        let mut places = params.clone();
        let mut own = Params::new();
        for (inside, param) in beside {
            let moved = places.remove(&outside(&inside, start, member));
            own.insert(inside, moved.unwrap_or(param));
        }
        if !places
            .values()
            .any(|p| matches!(p.state, State::Free { .. }))
        {
            return refuse(format!(
                "no atom of {name} is left to move; search the moments without `atoms`"
            ));
        }
        JointProblem::new(
            &setup,
            name,
            &start.experiment.bodies,
            &values,
            [&places, &own],
            intensities,
            &search.contacts,
            self.scale,
        )
        .map(Either::Joint)
        .map_err(words)
    }
}
