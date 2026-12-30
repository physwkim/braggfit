//! What the search for moments asks of its problem, whether the atoms move as well or not.

use std::collections::BTreeMap;

use crate::engine::{Control, Member, Params, Phase, Restraint, State};
use crate::search::{
    Cost, Intensities, JointProblem, MomentProblem, Options, Report, Run, Scale, SearchError,
    domain_shares, extinctions, moments, search_several_joint, search_several_moments,
};

use super::{Inputs, LeBail, Part, Search, SearchMoments, limited, refuse, words};
use crate::project::Snapshot;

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

/// One for each pattern of the search, all of one kind.
pub(super) struct Problems(pub Vec<Either>);

impl Problems {
    /// `finish` is to do what has to wait until the patterns agree on what moves.
    pub fn new(
        all: Vec<Either>,
        finish: impl Fn(usize, Either) -> Result<Either, SearchError>,
    ) -> Result<Self, SearchError> {
        let (mut moments, mut joint) = (Vec::new(), Vec::new());
        for own in all {
            match own {
                Either::Moments(own) => moments.push(own),
                Either::Joint(own) => joint.push(own),
            }
        }
        if moments.len() > 1 {
            MomentProblem::agree(&mut moments)?;
        }
        if joint.len() > 1 {
            JointProblem::agree(&mut joint)?;
        }
        let moments = moments.into_iter().map(Either::Moments);
        let all = moments.chain(joint.into_iter().map(Either::Joint));
        let all = all.enumerate().map(|(i, own)| finish(i, own));
        all.collect::<Result<_, _>>().map(Self)
    }

    pub fn search(
        &self,
        weights: &[f64],
        options: &Options,
        control: &Control,
        finished: &(dyn Fn(&Run) + Sync),
    ) -> Result<Report, SearchError> {
        let (mut moments, mut joint) = (Vec::new(), Vec::new());
        for (own, weight) in self.0.iter().zip(weights) {
            match own {
                Either::Moments(own) => moments.push((*weight, own)),
                Either::Joint(own) => joint.push((*weight, own)),
            }
        }
        match joint.is_empty() {
            true => search_several_moments(&moments, options, control, finished),
            false => search_several_joint(&joint, options, control, finished),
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

/// The extinctions of the phase in all of `parts`, held at their values, by the names of the
/// project.
fn weakening(start: &Snapshot, parts: &[Part<'_>], phase: &str) -> Result<Params, String> {
    let mut all = Params::new();
    for part in parts {
        let Member { setup, .. } = &start.experiment.patterns[part.member];
        let values = super::moments::local(&start.params, start, part.member);
        let own = extinctions(setup, phase, &values).map_err(words)?;
        let own = own.into_iter().map(|(name, mut param)| {
            param.state = State::Fixed;
            (outside(&name, start, part.member), param)
        });
        all.extend(own);
    }
    Ok(all)
}

impl Inputs<'_> {
    /// What the problems call `name` of the project: as the first pattern does, but of several
    /// patterns each extinction is that of one alone and stays with its name.
    pub(super) fn within(&self, name: &str) -> String {
        let inside = inside(name, self.start, self.parts[0].member);
        let last = inside.rsplit('/').next().unwrap_or_default();
        match self.parts.len() > 1 && last.starts_with("extinction") {
            true => name.to_owned(),
            false => inside,
        }
    }
}

impl SearchMoments {
    /// The positions, the moments and the extinction of the phase, as they are to be searched.
    pub(super) fn all(
        &self,
        search: &Search,
        start: &Snapshot,
        parts: &[Part<'_>],
        phase: &Phase,
    ) -> Result<Params, String> {
        let (mut params, others) = search.places(start, phase)?;
        params.extend(self.components(start, parts[0].member, phase)?);
        params.extend(self.domains(start, parts, phase)?);
        let mut weaken = weakening(start, parts, &phase.name)?;
        for (name, own) in &mut weaken {
            // It is searched only where it is given limits.
            if let Some(given) = start.params.get(name)
                && (limited(&given.state) || matches!(given.state, State::Tied(_)))
            {
                own.state = given.state.clone();
            }
        }
        params.extend(weaken.clone());
        let what = format!(
            "position, moment, share or extinction parameter of {}",
            phase.name
        );
        search.limit(&mut params, &what)?;
        for name in weaken.keys() {
            if let Some(own) = params.get_mut(name)
                && matches!(own.state, State::Tied(_))
            {
                own.state = State::Fixed;
            }
        }
        search.bound(start, phase, &mut params, &others)?;
        search.periods(&params)?;
        Ok(params)
    }

    /// Of an extinction that is held where it could move, for the reader.
    pub(super) fn held(
        &self,
        search: &Search,
        inputs: &Inputs<'_>,
    ) -> Result<Option<String>, String> {
        let Inputs { start, parts, .. } = *inputs;
        if !self.atoms {
            return Ok(None);
        }
        let mut held = weakening(start, parts, inputs.name)?;
        held.retain(|name, _| {
            let state = start.params.get(name).map(|own| &own.state);
            matches!(state, Some(State::Free { .. } | State::Tied(_)))
                && matches!(inputs.params[name].state, State::Fixed)
                && !search.fixed.contains(name)
        });
        let held: Vec<String> = held.into_keys().collect();
        Ok((!held.is_empty()).then(|| {
            format!(
                "the search holds {}: it moves an extinction that has two limits and no tie; \
                 refine the others after it",
                held.join(", ")
            )
        }))
    }

    pub(super) fn problem(
        &self,
        search: &Search,
        inputs: &Inputs<'_>,
        part: &Part<'_>,
        intensities: Intensities<'_>,
        fit: Option<&LeBail>,
    ) -> Result<Either, String> {
        let Inputs {
            start,
            parts,
            name,
            params,
            ..
        } = *inputs;
        let lead = parts[0].member;
        let all = fit.map_or(&start.params, |own| &own.params);
        let of = |part: &Part<'_>| {
            let setup = super::fitted::setup(start, part, name, fit)?;
            Ok::<_, String>((setup, super::moments::local(all, start, part.member)))
        };
        let (setup, values) = of(part)?;
        if !self.atoms {
            let own = params.iter();
            let own = own.map(|(name, param)| (inside(name, start, lead), param.clone()));
            let own = own.collect();
            let own = MomentProblem::new(&setup, name, &values, &own, intensities, part.scale);
            return own.map(Either::Moments).map_err(words);
        }
        // One set of moments and of shares for all, also where a pattern shows none.
        let (of_lead, known) = of(&parts[0])?;
        let mut beside = moments(&of_lead, name, &known).map_err(words)?;
        if self.shares {
            beside.extend(domain_shares(&of_lead, name, &known).map_err(words)?);
        }
        let mut places = params.clone();
        let mut own = Params::new();
        for (inside, param) in beside {
            let moved = places.remove(&outside(&inside, start, lead));
            own.insert(inside, moved.unwrap_or(param));
        }
        for (outside, param) in weakening(start, parts, name)? {
            let moved = places.remove(&outside);
            own.insert(inputs.within(&outside), moved.unwrap_or(param));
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
            part.scale,
            (parts.len() > 1).then_some(&*start.experiment.patterns[part.member].name),
        )
        .map(Either::Joint)
        .map_err(words)
    }
}
