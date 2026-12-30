//! What is known of the atoms beside the patterns: rigid bodies, restraints, distances and angles.

use std::borrow::Cow;
use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use serde::{Deserialize, Serialize};

use crate::engine::experiment::Patterns;
use crate::engine::model::{Params, Phase, State};
use crate::engine::pattern::density::given;
use crate::engine::pattern::{Coefficients, Density, Synthesis};
use crate::engine::restraints::polyhedra::{Coordination, Polyhedra};
use crate::engine::restraints::{
    Covariance, Estimate, Quantity, Restrained, Restraint, Soft, around, as_given, given_esds,
    volume,
};
use crate::engine::rigid::Body;
use crate::engine::terms::Parameter;
use crate::engine::tie::Resolved;
use crate::engine::valence::charges::{Charges, charges as found_charges};
use crate::engine::valence::landscape::{Landscape, Probe};
use crate::engine::valence::{BondValences, Valences};
use crate::engine::{EngineError, unsupported};

/// The bodies and restraints of an experiment, with the phases of all its patterns.
pub(crate) struct Known<'a> {
    /// Empty if there is nothing to know of them.
    phases: Vec<Phase>,
    pub restraints: Vec<&'a Restraint>,
    bodies: &'a [Body],
    /// Of the bodies.
    pub parameters: Vec<Parameter>,
    /// Names of the patterns, if there are several.
    members: Vec<&'a str>,
}

/// The parameters with what every pattern has of its own also under the name all would share,
/// taken from the first of them.
struct Shared<'b> {
    params: Cow<'b, Params>,
    /// From the name all would share.
    renamed: BTreeMap<String, String>,
}

impl Shared<'_> {
    fn original(&self, by: BTreeMap<String, f64>) -> BTreeMap<String, f64> {
        let names = by.into_iter();
        names
            .map(|(name, slope)| (self.renamed.get(&name).cloned().unwrap_or(name), slope))
            .collect()
    }
}

/// What esds come from: a fit, or the CIF of each phase that still is as its CIF says.
struct Uncertain<'c> {
    covariance: Cow<'c, Covariance>,
    /// The parameters that vary in `covariance`.
    now: Resolved,
    /// Phases without an esd.
    unknown: BTreeSet<String>,
}

impl Uncertain<'_> {
    fn esd(
        &self,
        phase: &str,
        shared: &Shared,
        by: BTreeMap<String, f64>,
    ) -> Result<Option<f64>, EngineError> {
        if self.unknown.contains(phase) {
            return Ok(None);
        }
        let slopes = self.now.gradient(&shared.original(by))?;
        Ok(Some(self.covariance.esd(&self.now.free, &slopes)))
    }
}

impl<'a> Known<'a> {
    pub fn new(patterns: &Patterns<'a>) -> Result<Self, EngineError> {
        let mut known = Self {
            phases: Vec::new(),
            restraints: patterns.restraints.iter().collect(),
            bodies: patterns.bodies,
            parameters: Vec::new(),
            members: Vec::new(),
        };
        if !known.is_empty() {
            known.include_phases(patterns);
        }
        (known.restraints.iter()).try_for_each(|restraint| restraint.check())?;
        let mut names = BTreeSet::new();
        for body in known.bodies {
            let own = body.parameters(&known.phases)?;
            if let Some(twice) = own.iter().find(|p| !names.insert(p.name.clone())) {
                return Err(unsupported(format!("two rigid bodies have {}", twice.name)));
            }
            known.parameters.extend(own);
        }
        Ok(known)
    }

    /// For an extraction, in which the atoms take no part, and no parameter that is `idle` there.
    /// The parameters keep their names.
    pub fn without_atoms(&mut self, idle: impl Fn(&str) -> bool) {
        self.bodies = &[];
        self.restraints
            .retain(|restraint| match &restraint.quantity {
                Quantity::Sum(terms) => !terms.iter().any(|(_, name)| idle(name)),
                _ => false,
            });
    }

    pub fn is_empty(&self) -> bool {
        self.restraints.is_empty() && self.bodies.is_empty()
    }

    fn include_phases(&mut self, patterns: &Patterns<'a>) {
        for phase in patterns.setups().flat_map(|setup| &setup.phases) {
            if self.phases.iter().all(|other| other.name != phase.name) {
                self.phases.push(phase.clone());
            }
        }
        let names: Vec<_> = patterns.names().collect();
        self.members = if names.len() > 1 { names } else { Vec::new() };
    }

    fn with_atoms(&self, name: &str) -> Result<&Phase, EngineError> {
        (self.phases.iter())
            .find(|own| own.name == name && !own.atoms().is_empty())
            .ok_or_else(|| unsupported(format!("no phase {name} with atoms")))
    }

    fn shared<'b>(&self, params: &'b Params) -> Shared<'b> {
        let mut renamed = BTreeMap::new();
        for member in &self.members {
            for phase in &self.phases {
                let prefix = format!("{member}/{}/", phase.name);
                let own = params.range(prefix.clone()..);
                for (name, _) in own.take_while(|(name, _)| name.starts_with(&prefix)) {
                    let local = &name[member.len() + 1..];
                    if !params.contains_key(local) {
                        (renamed.entry(local.to_owned())).or_insert_with(|| name.clone());
                    }
                }
            }
        }
        let mut all = Cow::Borrowed(params);
        for (local, name) in &renamed {
            all.to_mut().insert(local.clone(), params[name].clone());
        }
        Shared {
            params: all,
            renamed,
        }
    }

    /// The parameters with tied ones calculated and the atoms of the bodies in their places.
    pub fn resolve(&self, params: &Params) -> Result<Resolved, EngineError> {
        Ok(self.place(params)?.0)
    }

    /// Besides, the parameters that the bodies give, with the name of the body.
    fn place(&self, params: &Params) -> Result<(Resolved, BTreeMap<String, &str>), EngineError> {
        let mut now = Resolved::new(params)?;
        let mut taken: BTreeMap<String, &str> = BTreeMap::new();
        for body in self.bodies {
            let shared = self.shared(&now.params);
            let placed = body.place(&self.phases, &shared.params)?;
            let refuse = |text: String| unsupported(format!("rigid body {}: {text}", body.name));
            for (name, atom) in &placed.held {
                let name = shared.renamed.get(name).unwrap_or(name);
                if now.slopes(name).iter().any(|slope| *slope != 0.0) {
                    return Err(refuse(format!(
                        "{name} would take {atom} off its special position and has to stay fixed"
                    )));
                }
            }
            let mut found = Vec::new();
            for (name, estimate) in placed.atoms {
                let param = params.get(&name).ok_or_else(|| {
                    refuse(format!(
                        "no pattern has the {name} it gives: the phase has intensities in place \
                         of atoms, or every pattern atoms of its own"
                    ))
                })?;
                if let Some(other) = taken.insert(name.clone(), &body.name) {
                    return Err(refuse(format!("{other} has {name} as well")));
                }
                if param.state != State::Fixed {
                    return Err(refuse(format!("it gives {name}, which has to stay fixed")));
                }
                let slopes = now.gradient(&shared.original(estimate.by))?;
                found.push((name, estimate.value, slopes));
            }
            for (name, value, slopes) in found {
                now.params.get_mut(&name).expect("found above").value = value;
                if slopes.iter().any(|slope| *slope != 0.0) {
                    now.slopes.insert(name, slopes);
                }
            }
        }
        for (name, param) in params {
            if let State::Tied(formula) = &param.state
                && let Some(source) = formula.names().into_iter().find(|n| taken.contains_key(*n))
            {
                return Err(unsupported(format!(
                    "{name} is tied to {source}, which rigid body {} gives: tie it to the \
                     parameters of the body",
                    taken[source]
                )));
            }
        }
        Ok((now, taken))
    }

    /// Without the `covariance` of a fit, the esds that the CIFs give, taken as independent.
    fn uncertain<'c>(
        &self,
        now: Resolved,
        shared: &Shared,
        covariance: Option<&'c Covariance>,
    ) -> Result<Uncertain<'c>, EngineError> {
        if let Some(own) = covariance {
            return Ok(Uncertain {
                covariance: Cow::Borrowed(own),
                now,
                unknown: BTreeSet::new(),
            });
        }
        let mut params = now.params;
        let mut variances = BTreeMap::new();
        let mut unknown = BTreeSet::new();
        for phase in &self.phases {
            let mut read = Phase::from_cif_text(&phase.name, Arc::clone(phase.cif()))?;
            read.structure.space_group = phase.structure.space_group.clone();
            let esds = given_esds(&read);
            let same = as_given(&read)?.iter().all(|(name, given)| {
                (shared.params.get(name)).is_some_and(|own| own.value == given.value)
            });
            if esds.is_empty() || !same {
                unknown.insert(phase.name.clone());
                continue;
            }
            for (name, esd) in esds {
                let name = shared.renamed.get(&name).unwrap_or(&name);
                // One that symmetry gives has no entry, and a tied one follows its sources.
                let Some(param) = params.get_mut(name) else {
                    continue;
                };
                if !matches!(param.state, State::Tied(_)) {
                    param.state = State::Free {
                        min: None,
                        max: None,
                    };
                    variances.insert(name.clone(), esd * esd);
                }
            }
        }
        Ok(Uncertain {
            covariance: Cow::Owned(Covariance::independent(variances)),
            now: Resolved::new(&params)?,
            unknown,
        })
    }

    /// The value with its derivatives by the free parameters.
    fn measure(
        &self,
        quantity: &Quantity,
        now: &Resolved,
        shared: &Shared,
    ) -> Result<(f64, Vec<f64>), EngineError> {
        // A sum names its parameters as they are.
        let params = match quantity {
            Quantity::Sum(_) => &now.params,
            Quantity::Distance { .. }
            | Quantity::Angle { .. }
            | Quantity::Torsion { .. }
            | Quantity::Difference { .. }
            | Quantity::Moment { .. }
            | Quantity::RealPart { .. } => &*shared.params,
        };
        let estimate = quantity.at(&self.phases, params)?;
        let slopes = now.gradient(&shared.original(estimate.by))?;
        Ok((estimate.value, slopes))
    }

    /// The restraints with their derivatives by the free parameters.
    pub fn restrain(&self, now: &Resolved) -> Result<Vec<(Restrained, Vec<f64>)>, EngineError> {
        let shared = self.shared(&now.params);
        (self.restraints.iter())
            .map(|restraint| {
                let (value, slopes) = self.measure(&restraint.quantity, now, &shared)?;
                let value = restraint.beside_target(value);
                let restraint = Restraint::clone(restraint);
                Ok((Restrained { restraint, value }, slopes))
            })
            .collect()
    }
}

/// The parameters with tied ones calculated and the atoms of rigid bodies in their places.
pub fn resolve<'a>(
    patterns: impl Into<Patterns<'a>>,
    params: &Params,
) -> Result<Params, EngineError> {
    Ok(Known::new(&patterns.into())?.resolve(params)?.params)
}

/// The parameters that rigid bodies give, with the name of the body.
pub fn placed<'a>(
    patterns: impl Into<Patterns<'a>>,
    params: &Params,
) -> Result<BTreeMap<String, String>, EngineError> {
    let patterns = patterns.into();
    if patterns.bodies.is_empty() {
        return Ok(BTreeMap::new());
    }
    let known = Known::new(&patterns)?;
    let (_, taken) = known.place(params)?;
    let names = taken.into_iter().map(|(name, body)| (name, body.into()));
    Ok(names.collect())
}

/// What the restraints say of a structure. An error if one of them or a rigid body has no meaning
/// in it.
pub fn restrained<'a>(
    patterns: impl Into<Patterns<'a>>,
    params: &Params,
) -> Result<Vec<Restrained>, EngineError> {
    let known = Known::new(&patterns.into())?;
    if known.is_empty() {
        return Ok(Vec::new());
    }
    let all = known.restrain(&known.resolve(params)?)?;
    Ok(all.into_iter().map(|(restrained, _)| restrained).collect())
}

/// A distance or an angle in the refined structure.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Found {
    pub quantity: Quantity,
    pub value: f64,
    pub esd: Option<f64>,
}

fn check_reach(reach: f64) -> Result<(), EngineError> {
    if reach > 0.0 && reach <= 5.0 {
        return Ok(());
    }
    Err(unsupported(format!(
        "distances up to {reach} Å: above 0 and up to 5 can be listed"
    )))
}

/// The distances up to `reach` (Å) from every atom of every phase, and the angles between them.
/// Their esds are by the covariance of the fit that ended at `params`. Without one they are by the
/// esds of the CIF, as long as cell, coordinates and occupancies of the phase are those of the CIF.
pub fn geometry<'a>(
    patterns: impl Into<Patterns<'a>>,
    params: &Params,
    covariance: Option<&Covariance>,
    reach: f64,
) -> Result<Vec<Found>, EngineError> {
    check_reach(reach)?;
    let patterns = patterns.into();
    let mut known = Known::new(&patterns)?;
    let now = known.resolve(params)?;
    known.include_phases(&patterns);
    let params = now.params.clone();
    let shared = known.shared(&params);
    let uncertain = known.uncertain(now, &shared, covariance)?;
    let mut found = Vec::new();
    for phase in (known.phases.iter()).filter(|phase| !phase.atoms().is_empty()) {
        let list = around(phase, &shared.params, reach)?;
        for (quantity, Estimate { value, by }) in list.into_iter().flatten() {
            found.push(Found {
                quantity,
                value,
                esd: uncertain.esd(&phase.name, &shared, by)?,
            });
        }
    }
    Ok(found)
}

/// The esds, after the fit that ended at `params`, of quantities with these derivatives by any
/// parameters of the phases.
pub fn esds<'a>(
    patterns: impl Into<Patterns<'a>>,
    params: &Params,
    covariance: &Covariance,
    quantities: Vec<BTreeMap<String, f64>>,
) -> Result<Vec<f64>, EngineError> {
    let patterns = patterns.into();
    let mut known = Known::new(&patterns)?;
    let now = known.resolve(params)?;
    known.include_phases(&patterns);
    let shared = known.shared(&now.params);
    (quantities.into_iter())
        .map(|by| {
            let slopes = now.gradient(&shared.original(by))?;
            Ok(covariance.esd(&now.free, &slopes))
        })
        .collect()
}

/// The volume of the cell of a phase.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Volume {
    /// `<pattern>/<phase>` where the cell is that of one pattern among several.
    pub phase: String,
    /// In Å³.
    pub value: f64,
    pub esd: Option<f64>,
}

/// The volumes of the cells that a free parameter changes, with esds as [`geometry`] has them.
pub fn volumes<'a>(
    patterns: impl Into<Patterns<'a>>,
    params: &Params,
    covariance: Option<&Covariance>,
) -> Result<Vec<Volume>, EngineError> {
    let patterns = patterns.into();
    let now = Known::new(&patterns)?.resolve(params)?;
    let mut all: Vec<Volume> = Vec::new();
    for (member, setup) in patterns.names().zip(patterns.setups()) {
        for phase in &setup.phases {
            let prefix = format!("{member}/");
            let own = format!("{prefix}{}/", phase.name);
            let mut local = now.params.clone();
            for (name, param) in now.params.range(own.clone()..) {
                if !name.starts_with(&own) {
                    break;
                }
                local.insert(name[prefix.len()..].to_owned(), param.clone());
            }
            let Estimate { value, by } = volume(phase, &local)?;
            let mut label = phase.name.clone();
            let mut named = BTreeMap::new();
            for (name, slope) in by {
                let of_member = format!("{prefix}{name}");
                if now.params.contains_key(&of_member) {
                    label = own.trim_end_matches('/').to_owned();
                    named.insert(of_member, slope);
                } else {
                    named.insert(name, slope);
                }
            }
            let slopes = now.gradient(&named)?;
            let moves = slopes.iter().any(|slope| *slope != 0.0);
            if moves && all.iter().all(|other| other.phase != label) {
                all.push(Volume {
                    phase: label,
                    value,
                    esd: covariance.map(|own| own.esd(&now.free, &slopes)),
                });
            }
        }
    }
    Ok(all)
}

/// Restraints made of the distances and angles that [`geometry`] lists, each to its present value.
pub fn restraints<'a>(
    patterns: impl Into<Patterns<'a>>,
    params: &Params,
    soft: &Soft,
) -> Result<Vec<Restraint>, EngineError> {
    check_reach(soft.reach)?;
    let patterns = patterns.into();
    let mut known = Known::new(&patterns)?;
    let now = known.resolve(params)?;
    known.include_phases(&patterns);
    let shared = known.shared(&now.params);
    let mut all = Vec::new();
    for phase in (known.phases.iter()).filter(|phase| !phase.atoms().is_empty()) {
        all.extend(soft.of(phase, &shared.params)?);
    }
    Ok(all)
}

/// The coordination polyhedra of a phase, with esds of the means and volumes as [`geometry`] has
/// them.
pub fn polyhedra<'a>(
    patterns: impl Into<Patterns<'a>>,
    params: &Params,
    covariance: Option<&Covariance>,
    phase: &str,
    asked: &Coordination,
) -> Result<Polyhedra, EngineError> {
    let patterns = patterns.into();
    let mut known = Known::new(&patterns)?;
    let now = known.resolve(params)?;
    known.include_phases(&patterns);
    let params = now.params.clone();
    let shared = known.shared(&params);
    let uncertain = known.uncertain(now, &shared, covariance)?;
    let own = known.with_atoms(phase)?;
    let (mut found, slopes) = asked.find(own, &shared.params)?;
    let esd = |by| uncertain.esd(phase, &shared, by);
    for (atom, (mean, volume)) in found.atoms.iter_mut().zip(slopes) {
        atom.esd = esd(mean.by)?;
        if let (Some(hull), Some(volume)) = (&mut atom.hull, volume) {
            hull.esd = esd(volume.by)?;
        }
    }
    Ok(found)
}

/// The bond valence sums of the atoms of a phase, with esds as [`geometry`] has them.
pub fn valences<'a>(
    patterns: impl Into<Patterns<'a>>,
    params: &Params,
    covariance: Option<&Covariance>,
    phase: &str,
    asked: &Valences,
) -> Result<BondValences, EngineError> {
    let patterns = patterns.into();
    let mut known = Known::new(&patterns)?;
    let now = known.resolve(params)?;
    known.include_phases(&patterns);
    let params = now.params.clone();
    let shared = known.shared(&params);
    let uncertain = known.uncertain(now, &shared, covariance)?;
    let own = known.with_atoms(phase)?;
    let (mut found, sums) = asked.sums(own, &shared.params)?;
    for (atom, sum) in found.atoms.iter_mut().zip(sums) {
        atom.esd = uncertain.esd(phase, &shared, sum.by)?;
    }
    Ok(found)
}

/// The charges of the atoms of a phase, by common ones, neutrality and the pairs of `asked`.
pub fn charges<'a>(
    patterns: impl Into<Patterns<'a>>,
    params: &Params,
    phase: &str,
    asked: &Valences,
) -> Result<Charges, EngineError> {
    let patterns = patterns.into();
    let mut known = Known::new(&patterns)?;
    let now = known.resolve(params)?;
    known.include_phases(&patterns);
    let shared = known.shared(&now.params);
    found_charges(known.with_atoms(phase)?, &shared.params, asked)
}

/// The map of amplitudes that are given, in the cell of a phase.
pub fn given_density<'a>(
    patterns: impl Into<Patterns<'a>>,
    params: &Params,
    phase: &str,
    given: &Coefficients,
    wanted: &Synthesis,
) -> Result<Density, EngineError> {
    of_phase(&patterns.into(), params, phase, |own, params| {
        given::density(own, params, given, wanted)
    })
}

/// A map that is read, with its peaks, in the cell of a phase.
pub fn read_density<'a>(
    patterns: impl Into<Patterns<'a>>,
    params: &Params,
    phase: &str,
    map: &crate::io::Volume,
    wanted: &Synthesis,
) -> Result<Density, EngineError> {
    of_phase(&patterns.into(), params, phase, |own, params| {
        given::read(own, params, map, wanted)
    })
}

fn of_phase<T>(
    patterns: &Patterns<'_>,
    params: &Params,
    phase: &str,
    made: impl Fn(&Phase, &Params) -> Result<T, EngineError>,
) -> Result<T, EngineError> {
    let mut known = Known::new(patterns)?;
    let now = known.resolve(params)?;
    known.include_phases(patterns);
    let shared = known.shared(&now.params);
    let own = known.phases.iter().find(|own| own.name == phase);
    let own = own.ok_or_else(|| unsupported(format!("no phase is named {phase}")))?;
    made(own, &shared.params)
}

/// What an ion meets at every place of the cell of a phase.
pub fn landscape<'a>(
    patterns: impl Into<Patterns<'a>>,
    params: &Params,
    phase: &str,
    probe: &Probe,
) -> Result<Landscape, EngineError> {
    let patterns = patterns.into();
    let mut known = Known::new(&patterns)?;
    let now = known.resolve(params)?;
    known.include_phases(&patterns);
    let shared = known.shared(&now.params);
    probe.map(known.with_atoms(phase)?, &shared.params)
}
