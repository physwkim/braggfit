//! Integrated intensities, of a crystal or of groups of powder lines, in the place of a pattern.

mod field;
mod file;
mod merged;

use std::sync::Arc;

use serde::{Deserialize, Serialize};

use crate::engine::model::{Phase, Setup, Weighting};
use crate::engine::terms::{Condition, Effect, Parameter, Term, TermSpec};
use crate::engine::{EngineError, Radiation, unsupported};

pub use field::{cell_axes, field_of};
pub use file::{Least, ListFile};
pub use merged::{Mean, Merged, Spread, average};

const MOST_DOMAINS: usize = 100;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ListKind {
    /// Scale × |F|² of single reflections. The Friedel mates are apart, but for a phase with
    /// [`Phase::modulated`], which has their mean.
    Crystal,
    /// Scale × multiplicity × |F|² × the Lorentz, polarization and other factors of a powder line,
    /// as the mean of the Friedel mates.
    Powder,
}

/// One reflection that an observation has in it.
#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Component {
    pub hkl: [i32; 3],
    /// Of a phase with [`Phase::magnetic`] n for hkl + k and -n for hkl - k of its propagation
    /// vector number n; of one with [`Phase::modulated`] the order, or with several waves the
    /// number that [`crate::magnetic::SatelliteNumbers`] gives the orders. Zero has the nuclear part and
    /// the magnetic one of k = 0 together.
    #[serde(default, skip_serializing_if = "is_zero")]
    pub satellite: i32,
    /// Position in [`Setup::phases`].
    #[serde(default, skip_serializing_if = "is_zero")]
    pub phase: usize,
    /// Twin or other domain, from 0; `hkl` is in the axes of the domain.
    #[serde(default, skip_serializing_if = "is_zero")]
    pub domain: usize,
    /// For a powder `None` is the sum over all that the Laue class makes equal, and a number counts
    /// this reflection so many times. For a crystal `None` is 1.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub multiplicity: Option<u32>,
    /// Real and imaginary part (electrons, fm or Å) of what atoms outside the model add to F, for the
    /// origin and the sign of the phase that F = Σ f exp(2πi h·x) has. Of a crystal only.
    #[serde(default, skip_serializing_if = "is_zero")]
    pub partial: [f64; 2],
    /// Of a crystal in a white beam, where every reflection has another wavelength. Without it the
    /// reflection has that of [`Setup::lines`].
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub beam: Option<OwnBeam>,
}

/// How one reflection was measured, for a list with many wavelengths.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct OwnBeam {
    /// Å
    pub wavelength: f64,
    /// Multiplies the calculated intensity: 1 where the measured one is corrected for absorption.
    #[serde(default = "one", skip_serializing_if = "is_one")]
    pub transmission: f64,
}

fn is_one(value: &f64) -> bool {
    *value == 1.0
}

fn is_zero<T: Default + PartialEq>(value: &T) -> bool {
    *value == T::default()
}

/// The beam of polarized neutrons that gives a flipping ratio: the intensity with the spins along
/// the field over that with the flipper on. Extinction acts on each state of the spin by itself,
/// before the mean over those of a beam that is not fully polarized. A phase with
/// moments of k = 0 has the interference of the nuclear amplitude with the magnetic one, and a
/// satellite what the hand of its moments makes of the two directions. Of twins each of the two
/// intensities is the sum over their shares.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Flipping {
    /// Direction of the field at the crystal, in components along a, b, c. A moment along it makes
    /// the ratio larger than 1 where the nuclear amplitude is positive.
    pub field: [f64; 3],
    /// Polarization of the beam with the flipper off.
    #[serde(default = "one")]
    pub polarization: f64,
    /// The polarization against the field with the flipper on, as a multiple of that with it off.
    #[serde(default = "one")]
    pub flipper: f64,
    /// [`Component::partial`] is the whole amplitude of the nuclei, and that of the atoms does not
    /// count: the moments alone follow the model.
    #[serde(default, skip_serializing_if = "is_zero")]
    pub listed_nuclei: bool,
    /// The same direction in the axes of each further twin of the phase with moments, from
    /// [`Component::domain`] 1.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub twin_fields: Vec<[f64; 3]>,
    /// Of a powder, that between the field and the scattering vector in degrees, 90 without it. The
    /// moments keep their place to the field in every crystal, however its axes lie.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub angle: Option<f64>,
}

fn one() -> f64 {
    1.0
}

impl Flipping {
    /// In the axes of each twin, from the first.
    pub(crate) fn fields(&self) -> impl Iterator<Item = [f64; 3]> + '_ {
        std::iter::once(self.field).chain(self.twin_fields.iter().copied())
    }

    /// The square of the sine of the angle between the field and the scattering vector, if the list
    /// is of a powder.
    pub(crate) fn of_powder(&self, kind: ListKind) -> Option<f64> {
        let angle = self.angle.unwrap_or(90.0).to_radians();
        (kind == ListKind::Powder).then(|| angle.sin().powi(2))
    }

    fn check(&self, list: &IntensityList, setup: &Setup) -> Result<(), EngineError> {
        let is_powder = list.kind == ListKind::Powder;
        let share = |value: f64| value > 0.0 && value <= 1.0;
        // A quotient of two shares may come back a little above 1.
        let turned = self.polarization * self.flipper;
        let is_beam = share(self.polarization) && share(turned / (1.0 + 1.0e-12));
        let is_magnetic = |own: &&Component| {
            (setup.phases.get(own.phase)).is_some_and(|phase| phase.magnetic.is_some())
        };
        let own = list.observations.iter().flatten().filter(is_magnetic);
        let twins = own.map(|own| own.domain).max().unwrap_or(0);
        let turns_atoms = setup.terms.iter().any(|term| match term.spec() {
            Some(TermSpec::MagneticDomains { domains, .. }) => {
                domains.iter().any(|domain| domain.turns_atoms)
            }
            _ => false,
        });
        let several = setup.phases.iter().filter(|phase| phase.magnetic.is_some());
        let refused = [
            (
                !is_powder && self.angle.is_some(),
                "of a crystal have the angle between the field and the scattering vector from the \
                 indices",
            ),
            (
                self.angle
                    .is_some_and(|angle| !(angle > 0.0 && angle < 180.0)),
                "need an angle above 0° and below 180° between the field and the scattering vector",
            ),
            (
                is_powder && self.listed_nuclei,
                "of a powder take no amplitudes of the nuclei from the list",
            ),
            (setup.radiation != Radiation::Neutron, "are of neutrons"),
            (
                self.fields()
                    .any(|field| field == [0.0; 3] || field.iter().any(|c| !c.is_finite())),
                "need the direction of the field",
            ),
            (
                !is_beam,
                "need a polarization above 0 and up to 1 with the flipper off and on",
            ),
            (
                several.count() != 1,
                "need one phase with moments, in whose axes the field is",
            ),
            (
                self.listed_nuclei
                    && list.observations.iter().flatten().any(|own| {
                        let phase = setup.phases.get(own.phase);
                        phase.is_some_and(|phase| phase.magnetic.is_none())
                    }),
                "take the amplitudes of the nuclei from the list for a phase with moments alone",
            ),
            (
                turns_atoms
                    && (list.observations.iter().flatten()).any(|own| own.partial != [0.0; 2]),
                "have amplitudes of the nuclei for the indices as listed, and a magnetic domain \
                 that turns the atoms has them at others",
            ),
            (
                (list.observations.iter().flatten())
                    .any(|own| own.satellite != 0 && own.partial != [0.0; 2]),
                "take no amplitude of the nuclei for a satellite, which has none",
            ),
            (
                self.twin_fields.len() != twins,
                "need twin_fields, the field in the axes of every twin of the phase with moments \
                 but the first",
            ),
        ];
        match refused.iter().find(|(is, _)| *is) {
            Some((_, what)) => Err(unsupported(format!("flipping ratios {what}"))),
            None => Ok(()),
        }
    }
}

/// What the points of a [`Setup`] are when they are not those of a pattern: the `two_theta` of
/// each is the number of its observation, from 1, its `intensity` the sum over the components.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct IntensityList {
    pub kind: ListKind,
    /// For a crystal, that the light has a share of λ/2 in it: `pattern/half_wavelength` × |F|² of
    /// twice the indices is added to every reflection, with the extinction it has at λ/2: half its
    /// own wavelength where it has one. In a flipping ratio both intensities get theirs, from
    /// neutrons as polarized as those of λ.
    #[serde(default, skip_serializing_if = "is_zero")]
    pub half_wavelength: bool,
    /// Every domain but the first has a scale of its own, `<phase>/scale2` and so on, in place of a
    /// share of the scale of the phase, which is then that of the first alone.
    #[serde(default, skip_serializing_if = "is_zero")]
    pub domain_scales: bool,
    /// By phase, what the weights of its intensities are multiplied by, 1 where none is left. A sum
    /// has that of its last component. It moves the balance of phases that share parameters, or of
    /// the list and restraints.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub weights: Vec<f64>,
    /// For a crystal of which the values are flipping ratios.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub flipping: Option<Flipping>,
    #[serde(with = "shared")]
    pub observations: Arc<Vec<Vec<Component>>>,
}

mod shared {
    use super::{Arc, Component, Deserialize, Serialize};
    use serde::{Deserializer, Serializer};

    pub(super) fn serialize<S: Serializer>(
        list: &Arc<Vec<Vec<Component>>>,
        to: S,
    ) -> Result<S::Ok, S::Error> {
        (**list).serialize(to)
    }

    pub(super) fn deserialize<'de, D: Deserializer<'de>>(
        from: D,
    ) -> Result<Arc<Vec<Vec<Component>>>, D::Error> {
        Vec::deserialize(from).map(Arc::new)
    }
}

impl IntensityList {
    #[must_use]
    pub fn of(setup: &Setup) -> Option<Self> {
        setup.terms.iter().find_map(|term| match term.spec() {
            Some(TermSpec::Intensities(list)) => Some(list),
            _ => None,
        })
    }

    /// Σ|√I - √I_calc| / Σ√I, with 0 for an intensity below zero. R(F²) and wR(F²) of a list are
    /// the `rp` and `rwp` of its [`crate::engine::RFactors`].
    #[must_use]
    pub fn r_of_f(observed: &[f64], calculated: &[f64]) -> f64 {
        let root = |intensity: &f64| intensity.max(0.0).sqrt();
        let misfit: f64 = (observed.iter().zip(calculated))
            .map(|(o, c)| (root(o) - root(c)).abs())
            .sum();
        misfit / observed.iter().map(root).sum::<f64>()
    }

    pub(crate) fn weight(&self, number: f64) -> f64 {
        let own = self.components(number).ok().and_then(<[_]>::last);
        let own = own.and_then(|own| self.weights.get(own.phase));
        own.copied().unwrap_or(1.0)
    }

    pub(crate) fn check(&self, setup: &Setup) -> Result<(), EngineError> {
        let is_weight = |weight: &f64| weight.is_finite() && *weight > 0.0;
        if self.weights.len() > setup.phases.len() || !self.weights.iter().all(is_weight) {
            return Err(unsupported(
                "the weights of a list are numbers above 0, one for each phase".into(),
            ));
        }
        let powder = self.kind == ListKind::Powder;
        let specs: Vec<Option<TermSpec>> = setup.terms.iter().map(|term| term.spec()).collect();
        let lists = (specs.iter()).filter(|s| matches!(s, Some(TermSpec::Intensities(_))));
        let taken = |spec: &Option<TermSpec>| match spec {
            Some(
                TermSpec::Intensities(_)
                | TermSpec::OverallDisplacement { .. }
                | TermSpec::ModeAmplitudes { .. }
                | TermSpec::Extinction { .. }
                | TermSpec::BeckerCoppens { .. }
                | TermSpec::MagneticDomains { .. },
            ) => true,
            Some(
                TermSpec::Capillary { .. }
                | TermSpec::March { .. }
                | TermSpec::TextureMixture { .. }
                | TermSpec::Oriented { .. }
                | TermSpec::HklFactors { .. }
                | TermSpec::Turbostratic { .. }
                | TermSpec::Harmonics { .. },
            ) => powder,
            _ => false,
        };
        let phases = &setup.phases;
        let background = setup.background_terms > 0
            || !setup.background_parts.is_empty()
            || setup.background_filter.is_some()
            || setup.background_least.is_some();
        let is_white = (self.observations.iter().flatten()).any(|own| own.beam.is_some());
        let refused = [
            (
                is_white && powder,
                "a wavelength for each reflection when it is of a powder",
            ),
            (
                is_white && setup.radiation == Radiation::Electron,
                "a wavelength for each reflection when it is of electrons, whose mass it changes",
            ),
            (
                is_white
                    && setup.radiation.is_x_ray()
                    && phases.iter().any(|phase| phase.anomalous.table),
                "a wavelength for each reflection of X-rays with f′ and f″ from the table, which \
                 are those of one wavelength",
            ),
            (lists.count() > 1, "a second list"),
            (setup.lines.len() != 1, "several emission lines"),
            (background, "a background"),
            (
                self.half_wavelength && powder,
                "a share of λ/2 when it is of a powder",
            ),
            (setup.axial.is_some(), "axial divergence"),
            (
                setup.shape.is_some() || phases.iter().any(|phase| phase.shape.is_some()),
                "a peak shape",
            ),
            (setup.radius_mm.is_some(), "a specimen displacement"),
            (
                phases.iter().any(|phase| phase.own_widths),
                "widths of a phase",
            ),
            (
                phases.iter().any(|phase| phase.particle_um.is_some()),
                "a correction for microabsorption",
            ),
            (
                phases.iter().any(|phase| phase.intensities.is_some()),
                "a phase with given intensities",
            ),
            (
                setup.weighting == Some(Weighting::Likelihood),
                "the likelihood of counts",
            ),
            (
                !specs.iter().all(taken),
                match self.kind {
                    ListKind::Crystal => "corrections other than extinction and magnetic domains",
                    ListKind::Powder => {
                        "corrections other than extinction, magnetic domains, texture and the \
                         absorption of a capillary"
                    }
                },
            ),
        ];
        match refused.iter().find(|(is, _)| *is) {
            Some((_, what)) => Err(unsupported(format!(
                "a list of intensities cannot have {what}"
            ))),
            None => match &self.flipping {
                Some(flipping) => flipping.check(self, setup),
                None => Ok(()),
            },
        }
    }

    /// Those of the point at `number`.
    pub(crate) fn components(&self, number: f64) -> Result<&[Component], EngineError> {
        let index = (number.fract() == 0.0 && number >= 1.0).then(|| number as usize - 1);
        let own = index.and_then(|i| self.observations.get(i));
        own.map(Vec::as_slice).ok_or_else(|| {
            unsupported(format!(
                "the list has {} intensities and none with the number {number}",
                self.observations.len()
            ))
        })
    }
}

const HALF: &str = "pattern/half_wavelength";

/// The fractions of the domains, `<phase>/twin2` and so on, the first having the rest, or their
/// scales, `<phase>/scale2` and so on. After them the share of λ/2, where the list has one.
#[derive(Clone, Debug)]
pub struct Integrated {
    list: IntensityList,
    names: Vec<String>,
    /// By phase, the place of the second domain among the names and how many follow the first.
    own: Vec<(usize, usize)>,
}

impl Integrated {
    pub fn new(list: &IntensityList, phases: &[Phase]) -> Result<Self, EngineError> {
        let mut domains = vec![1; phases.len()];
        for (n, components) in (1..).zip(&*list.observations) {
            if components.is_empty() {
                return Err(unsupported(format!("intensity {n} has no reflection")));
            }
            for component in components {
                let Some(domains) = domains.get_mut(component.phase) else {
                    return Err(unsupported(format!(
                        "intensity {n} is of phase {}, which is missing",
                        component.phase
                    )));
                };
                if component.domain >= MOST_DOMAINS {
                    return Err(unsupported(format!(
                        "intensity {n} is of domain {}, and at most {MOST_DOMAINS} are possible",
                        component.domain + 1
                    )));
                }
                if component.hkl == [0; 3] && component.satellite == 0 {
                    return Err(unsupported(format!("intensity {n} is that of 0 0 0")));
                }
                if component.multiplicity == Some(0) {
                    return Err(unsupported(format!("intensity {n} has multiplicity 0")));
                }
                if let Some(own) = component.beam {
                    let positive = |value: f64| value > 0.0 && value.is_finite();
                    if !(positive(own.wavelength) && positive(own.transmission)) {
                        return Err(unsupported(format!(
                            "intensity {n} needs a wavelength and a transmission above 0"
                        )));
                    }
                }
                if component.partial != [0.0; 2] {
                    let own = &phases[component.phase];
                    let has_waves = own.magnetic.is_some() || own.modulated.is_some();
                    let what = if component.partial.iter().any(|part| !part.is_finite()) {
                        "that is no number"
                    } else if list.kind == ListKind::Powder {
                        "and is of a powder"
                    } else if has_waves
                        && !list.flipping.as_ref().is_some_and(|own| own.listed_nuclei)
                    {
                        "and is of a phase that is magnetic or modulated"
                    } else if list.half_wavelength {
                        "for λ and none for λ/2, of which the list has a share"
                    } else {
                        ""
                    };
                    if !what.is_empty() {
                        return Err(unsupported(format!(
                            "intensity {n} has a partial structure factor {what}"
                        )));
                    }
                }
                *domains = (*domains).max(component.domain + 1);
            }
        }
        let last = match list.domain_scales {
            true => "scale",
            false => "twin",
        };
        let (mut names, mut own) = (Vec::new(), Vec::new());
        for (phase, domains) in phases.iter().zip(domains) {
            own.push((names.len(), domains - 1));
            names.extend((2..=domains).map(|n| format!("{}/{last}{n}", phase.name)));
        }
        Ok(Self {
            list: list.clone(),
            names,
            own,
        })
    }

    pub(crate) fn list(&self) -> &IntensityList {
        &self.list
    }

    /// Whether [`Self::share`] is a scale by itself, without that of the phase.
    pub(crate) fn is_apart(&self, component: &Component) -> bool {
        self.list.domain_scales && component.domain > 0
    }

    /// Of a domain in its phase, or the scale of the domain.
    pub(crate) fn share(&self, component: &Component, values: &[f64]) -> Effect {
        let (first, others) = self.own[component.phase];
        let others = first..first + others;
        let mut share = Effect::constant(0.0, values.len());
        match component.domain {
            0 if self.list.domain_scales => share.value = 1.0,
            0 => {
                share.value = 1.0 - values[others.clone()].iter().sum::<f64>();
                share.by_parameters[others].fill(-1.0);
            }
            domain => {
                share.value = values[first + domain - 1];
                share.by_parameters[first + domain - 1] = 1.0;
            }
        }
        share
    }

    /// Of a domain in its phase, for the part that λ/2 brings.
    pub(crate) fn half_share(&self, component: &Component, values: &[f64]) -> Effect {
        let mut share = self.share(component, values);
        let place = self.names.len();
        let half = values[place];
        for by in &mut share.by_parameters {
            *by *= half;
        }
        share.by_parameters[place] = share.value;
        share.value *= half;
        share
    }
}

impl Term for Integrated {
    fn parameters(&self) -> Vec<Parameter> {
        let shares = self.own.iter().flat_map(|&(_, others)| {
            let own = match self.list.domain_scales {
                true => (1.0, f64::INFINITY),
                false => (1.0 / (1 + others) as f64, 1.0),
            };
            std::iter::repeat_n(own, others)
        });
        let named = self.names.iter().map(String::as_str).zip(shares);
        let half = self.list.half_wavelength.then_some((HALF, (0.0, 1.0)));
        named
            .chain(half)
            .map(|(name, (start, most))| Parameter {
                limits: [0.0, most],
                intensity_only: true,
                ..Parameter::new(name, start)
            })
            .collect()
    }

    fn spec(&self) -> Option<TermSpec> {
        Some(TermSpec::Intensities(self.list.clone()))
    }

    fn conditions(&self, _: &[f64]) -> Vec<Condition> {
        let is_share = |own: &&(usize, usize)| own.1 > 0 && !self.list.domain_scales;
        let several = self.own.iter().filter(is_share);
        several
            .map(|&(first, others)| {
                let names = &self.names[first..first + others];
                Condition::of_shares(names)
            })
            .collect()
    }
}
