//! What is known of the atoms beside the patterns: restraints, distances and angles.

use std::borrow::Cow;
use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};

use crate::experiment::Patterns;
use crate::model::{Params, Phase};
use crate::restraints::{Covariance, Estimate, Quantity, Restrained, Restraint, around};
use crate::tie::Resolved;
use crate::{EngineError, unsupported};

/// The restraints of an experiment, with the phases of all its patterns.
pub(crate) struct Known<'a> {
    /// Empty if there is nothing to know of them.
    phases: Vec<Phase>,
    pub restraints: &'a [Restraint],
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

impl<'a> Known<'a> {
    pub fn new(patterns: &Patterns<'a>) -> Result<Self, EngineError> {
        let mut known = Self {
            phases: Vec::new(),
            restraints: patterns.restraints,
            members: Vec::new(),
        };
        if !known.restraints.is_empty() {
            known.include_phases(patterns);
        }
        known.restraints.iter().try_for_each(Restraint::check)?;
        Ok(known)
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
            Quantity::Distance { .. } | Quantity::Angle { .. } => &*shared.params,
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
                let restraint = restraint.clone();
                Ok((Restrained { restraint, value }, slopes))
            })
            .collect()
    }
}

/// What the restraints say of a structure. An error if one of them has no meaning in it.
pub fn restrained<'a>(
    patterns: impl Into<Patterns<'a>>,
    params: &Params,
) -> Result<Vec<Restrained>, EngineError> {
    let known = Known::new(&patterns.into())?;
    if known.restraints.is_empty() {
        return Ok(Vec::new());
    }
    let all = known.restrain(&Resolved::new(params)?)?;
    Ok(all.into_iter().map(|(restrained, _)| restrained).collect())
}

/// A distance or an angle in the refined structure.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Found {
    pub quantity: Quantity,
    pub value: f64,
    pub esd: Option<f64>,
}

/// The distances up to `reach` (Å) from every atom of every phase, and the angles between them.
/// With the covariance of the fit that ended at `params` they have esds.
pub fn geometry<'a>(
    patterns: impl Into<Patterns<'a>>,
    params: &Params,
    covariance: Option<&Covariance>,
    reach: f64,
) -> Result<Vec<Found>, EngineError> {
    if !(reach > 0.0 && reach <= 5.0) {
        return Err(unsupported(format!(
            "distances up to {reach} Å: above 0 and up to 5 can be listed"
        )));
    }
    let patterns = patterns.into();
    let mut known = Known::new(&patterns)?;
    known.include_phases(&patterns);
    let now = Resolved::new(params)?;
    let shared = known.shared(&now.params);
    let mut found = Vec::new();
    for phase in (known.phases.iter()).filter(|phase| !phase.atoms().is_empty()) {
        let list = around(phase, &shared.params, reach)?;
        for (quantity, Estimate { value, by }) in list.into_iter().flatten() {
            let slopes = now.gradient(&shared.original(by))?;
            let esd = covariance.map(|own| own.esd(&now.free, &slopes));
            found.push(Found {
                quantity,
                value,
                esd,
            });
        }
    }
    Ok(found)
}
