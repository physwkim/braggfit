//! Magnetic domains in a list of intensities.

use crate::engine::magnetic::refusal;
use crate::engine::terms::{Condition, Effect, Parameter, Term, TermSpec};
use crate::engine::{EngineError, Moments, Phase, unsupported};
use serde::{Deserialize, Serialize};

/// The arrangement of the moments in a domain, from that of the first one.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct MagneticDomain {
    /// Which entry of [`crate::engine::BasisVector::domains`] every basis vector has here, from 1; 0 for the
    /// amplitudes of the first domain. The coefficients are the same.
    #[serde(default)]
    pub amplitudes: usize,
    /// By rows, of coordinates in the cell.
    #[serde(default = "unturned")]
    pub rotation: [[i32; 3]; 3],
    /// The atoms with their moments, after the operations of the magnetic group; without it the
    /// moments alone, before them.
    #[serde(default)]
    pub turns_atoms: bool,
    /// The complex conjugate of the Fourier coefficients: the other sense of a helix.
    #[serde(default)]
    pub conjugate: bool,
}

impl MagneticDomain {
    pub const FIRST: Self = Self {
        amplitudes: 0,
        rotation: crate::magnetic::Domain::FIRST.rotation,
        turns_atoms: false,
        conjugate: false,
    };
}

fn unturned() -> [[i32; 3]; 3] {
    crate::magnetic::Domain::FIRST.rotation
}

/// The shares `<phase>/domain2` and so on of the magnetic domains of a phase, the first having the
/// rest: |F|² is that of the nuclei plus the sum of share times |F⊥|² of a domain.
#[derive(Debug)]
pub struct MagneticDomains {
    phase: usize,
    domains: Vec<MagneticDomain>,
    names: Vec<String>,
}

impl MagneticDomains {
    /// `index` is the position of `phase` in [`crate::engine::Setup::phases`], `domains` those after the
    /// first.
    pub fn new(
        index: usize,
        phase: &Phase,
        domains: &[MagneticDomain],
    ) -> Result<Self, EngineError> {
        let name = &phase.name;
        let refuse = |what: &str| Err(unsupported(format!("magnetic domains of {name}: {what}")));
        if domains.is_empty() {
            return refuse("there is no second one");
        }
        let magnetic = (phase.magnetic.as_ref()).filter(|magnetic| magnetic.has_moments());
        let Some(magnetic) = magnetic else {
            return refuse("the phase has no magnetic structure with moments");
        };
        let given = match &magnetic.moments {
            Moments::Atoms(_) => 0,
            Moments::Modes(sites) => (sites.iter().flat_map(|site| &site.modes))
                .map(|mode| mode.domains.len())
                .min()
                .unwrap_or(0),
        };
        for (n, domain) in (2..).zip(domains) {
            if domain.amplitudes > given {
                return refuse(&format!(
                    "domain {n} takes the amplitudes {} of `domains`, of which every basis vector \
                     has {given}",
                    domain.amplitudes
                ));
            }
            let own = crate::magnetic::Domain::from(domain);
            if !own.fits(phase.cell()).map_err(refusal)? {
                return refuse(&format!(
                    "the rotation of domain {n} does not keep the cell"
                ));
            }
        }
        let names = (2..domains.len() + 2).map(|n| format!("{name}/domain{n}"));
        Ok(Self {
            phase: index,
            domains: domains.to_vec(),
            names: names.collect(),
        })
    }
}

impl From<&MagneticDomain> for crate::magnetic::Domain {
    fn from(own: &MagneticDomain) -> Self {
        Self {
            amplitudes: own.amplitudes,
            rotation: own.rotation,
            turns_atoms: own.turns_atoms,
            conjugate: own.conjugate,
        }
    }
}

impl Term for MagneticDomains {
    fn spec(&self) -> Option<TermSpec> {
        Some(TermSpec::MagneticDomains {
            phase: self.phase,
            domains: self.domains.clone(),
        })
    }

    fn parameters(&self) -> Vec<Parameter> {
        let start = 1.0 / (1 + self.names.len()) as f64;
        let names = self.names.iter();
        names
            .map(|name| Parameter {
                limits: [0.0, 1.0],
                intensity_only: true,
                ..Parameter::new(name, start)
            })
            .collect()
    }

    fn conditions(&self, _: &[f64]) -> Vec<Condition> {
        vec![Condition::of_shares(&self.names)]
    }

    fn domains(&self, phase: usize) -> &[MagneticDomain] {
        match phase == self.phase {
            true => &self.domains,
            false => &[],
        }
    }

    fn of_domain(&self, phase: usize, domain: usize, values: &[f64]) -> Option<Effect> {
        if phase != self.phase {
            return None;
        }
        let mut share = Effect::constant(1.0, values.len());
        match domain.checked_sub(1) {
            None => {
                share.value -= values.iter().sum::<f64>();
                share.by_parameters.fill(-1.0);
            }
            Some(i) => {
                share.value = values[i];
                share.by_parameters[i] = 1.0;
            }
        }
        Some(share)
    }
}
