//! The reflections of a file as those of a phase.

use std::collections::BTreeMap;
use std::sync::Arc;

use crate::io::{Indexed, Intensities, IntensityFormat, Pattern, Ratios};
use serde::{Deserialize, Serialize};

use super::{Component, Flipping, IntensityList, ListKind, MOST_DOMAINS, OwnBeam, field_of};
use crate::engine::model::{Phase, cell_array};
use crate::engine::terms::TermSpec;
use crate::engine::{EngineError, Radiation, unsupported};

/// How far an index may be from a whole number for a reflection of one domain to be measured
/// together with that of another.
const NEAR_WHOLE: f64 = 0.05;
/// Propagation vectors are written with three or more digits.
const SAME_WAVE: f64 = 1.0e-3;

/// Of all intensities, or of those of each phase by its name, where one that is left out has none.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(untagged)]
pub enum Least {
    All(f64),
    ByPhase(BTreeMap<String, f64>),
}

/// What to take a file of integrated intensities for.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ListFile {
    pub format: IntensityFormat,
    /// Whose reflections these are; may be left out where there is but one phase, and has to be
    /// where the file names the phase of each.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub phase: Option<String>,
    /// That of a crystal, unless the file or this says something else.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub kind: Option<ListKind>,
    /// For every domain but the first the matrix that turns h, k, l of a reflection, as a column,
    /// into the indices that its place in space has in the axes of the domain; for a satellite its
    /// wave is in them. Where neither a main reflection nor a satellite of the phase is at that
    /// place the domain has nothing there.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub twins: Vec<[[f64; 3]; 3]>,
    /// [`IntensityList::half_wavelength`]
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub half_wavelength: bool,
    /// [`IntensityList::domain_scales`]
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub domain_scales: bool,
    /// [`IntensityList::flipping`]; without it that of the file, if it has one.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub flipping: Option<Flipping>,
    /// Leaves out what is below this many σ. The others keep their numbers.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub min_over_sigma: Option<Least>,
    /// By name, [`IntensityList::weights`].
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub weights: BTreeMap<String, f64>,
    /// Takes the partial structure factors of the file, times this, for [`Component::partial`]: 1
    /// for electrons, 10 for the 10⁻¹² cm of neutron lengths. In flipping ratios they stand for the
    /// whole amplitude of the nuclei in the cell.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub partial: Option<f64>,
    /// Multiplies the calculated intensities by the absorption column of a file in the format
    /// [`IntensityFormat::White`], for values that are not corrected by it.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub transmission: bool,
}

impl ListFile {
    #[must_use]
    pub fn new(format: IntensityFormat) -> Self {
        Self {
            format,
            phase: None,
            kind: None,
            twins: Vec::new(),
            half_wavelength: false,
            domain_scales: false,
            flipping: None,
            min_over_sigma: None,
            weights: BTreeMap::new(),
            partial: None,
            transmission: false,
        }
    }

    /// What the file says of the beam and the specimen: the radiation with its polarization, and the
    /// μR of a capillary.
    pub fn conditions(
        file: &Intensities,
        radiation: Radiation,
    ) -> Result<(Radiation, Option<TermSpec>), EngineError> {
        let is_neutron = radiation == Radiation::Neutron;
        let radiation = match file.polarization {
            Some(_) if !radiation.is_x_ray() => {
                return Err(unsupported(
                    "the file has the polarization of X-rays, and the radiation is another".into(),
                ));
            }
            Some(polarization) => Radiation::XRay { polarization },
            None => radiation,
        };
        if file.mu_r.is_some() && !is_neutron {
            return Err(unsupported(
                "the fourth number of the third line is μR for neutrons, and the radiation is \
                 another: take it out there and give the absorption of the capillary itself"
                    .into(),
            ));
        }
        let absorption = file.mu_r.map(|mu_r| TermSpec::Capillary { mu_r });
        Ok((radiation, absorption))
    }

    /// The observations in the order of the file, and their values as the data of a setup. A σ of 0
    /// is none: where some have one, those without it are left out as nothing says what they count.
    pub fn take(
        &self,
        file: &Intensities,
        phases: &[Phase],
    ) -> Result<(IntensityList, Pattern), EngineError> {
        let mut all = file.observations.iter().flat_map(|own| &own.reflections);
        let is_named = all.clone().any(|own| own.phase.is_some());
        let index = match &self.phase {
            Some(_) if is_named => {
                return Err(unsupported(
                    "the file names the phase of each reflection, so the list takes none".into(),
                ));
            }
            Some(name) => (phases.iter().position(|phase| phase.name == *name))
                .ok_or_else(|| unsupported(format!("no phase is named {name}")))?,
            None if phases.is_empty() => {
                return Err(unsupported(
                    "a list of intensities needs a phase that its reflections are of".into(),
                ));
            }
            None if phases.len() == 1 || is_named => 0,
            None => {
                return Err(unsupported(
                    "with several phases the list needs the name of its own".into(),
                ));
            }
        };
        if let Some(n) = all.find_map(|own| own.phase.filter(|n| *n >= phases.len())) {
            return Err(unsupported(format!(
                "the file has reflections of phase {}, and there are {}",
                n + 1,
                phases.len()
            )));
        }
        let phase = &phases[index];
        let kind = match (file.powder, self.kind) {
            (Some(true), Some(ListKind::Crystal)) | (Some(false), Some(ListKind::Powder)) => {
                return Err(unsupported(
                    "the file says whether it is of a crystal or of a powder, and not this".into(),
                ));
            }
            (Some(true), _) => ListKind::Powder,
            (_, kind) => kind.unwrap_or(ListKind::Crystal),
        };
        self.check(file, phase, kind, is_named)?;
        let places = places(phase);
        let satellites = (file.waves.iter())
            .map(|wave| satellite(&places, &phase.name, *wave))
            .collect::<Result<Vec<_>, _>>()?;
        if let Some(factor) = self.partial {
            let mut all = file.observations.iter().flat_map(|own| &own.reflections);
            let lacking = all.find(|own| own.partial.is_none());
            if let Some([h, k, l]) = lacking.map(|own| own.hkl) {
                return Err(unsupported(format!(
                    "the file has no partial structure factor for {h} {k} {l}"
                )));
            }
            if !factor.is_finite() || factor == 0.0 {
                return Err(unsupported(
                    "the factor of the partial structure factors has to be a number other than 0"
                        .into(),
                ));
            }
        }
        let partial = |own: &Indexed| match (self.partial, own.partial) {
            (Some(factor), Some(own)) => own.map(|part| factor * part),
            _ => [0.0; 2],
        };
        let is_told = |own: &Indexed| own.beam.is_some_and(|beam| beam.absorption.is_some());
        let mut all = file.observations.iter().flat_map(|own| &own.reflections);
        if self.transmission && !all.all(is_told) {
            return Err(unsupported(
                "transmission needs a file with an absorption for every reflection".into(),
            ));
        }
        let mut seen = vec![false; self.twins.len()];
        let components = |own: &Indexed, seen: &mut [bool]| {
            let first = Component {
                hkl: own.hkl,
                satellite: own.wave.map_or(0, |wave| satellites[wave]),
                phase: own.phase.unwrap_or(index),
                domain: own.domain,
                multiplicity: own.multiplicity,
                partial: partial(own),
                beam: own.beam.map(|beam| OwnBeam {
                    wavelength: beam.wavelength,
                    transmission: beam.absorption.filter(|_| self.transmission).unwrap_or(1.0),
                }),
            };
            let mut all = vec![first];
            for (domain, twin) in (1..).zip(&self.twins) {
                let wave = own.wave.map_or([0.0; 3], |wave| file.waves[wave]);
                let q = std::array::from_fn(|i| f64::from(own.hkl[i]) + wave[i]);
                if let Some((hkl, satellite)) = turned(twin, q, first.satellite, &places) {
                    seen[domain - 1] = true;
                    all.push(Component {
                        hkl,
                        satellite,
                        domain,
                        ..first
                    });
                }
            }
            all
        };
        let least = match &self.min_over_sigma {
            None => vec![f64::NEG_INFINITY; phases.len()],
            Some(Least::All(least)) => vec![*least; phases.len()],
            Some(Least::ByPhase(own)) => by_phase(own, phases, f64::NEG_INFINITY)?,
        };
        let weights = match self.weights.is_empty() {
            true => Vec::new(),
            false => by_phase(&self.weights, phases, 1.0)?,
        };
        if least.iter().any(|least| least.is_nan()) {
            return Err(unsupported("min_over_sigma has to be a number".into()));
        }
        let has_sigma = file.observations.iter().any(|own| own.sigma > 0.0);
        if self.min_over_sigma.is_some() && !has_sigma {
            return Err(unsupported("min_over_sigma needs a file with σ".into()));
        }
        let mut data = Pattern {
            two_theta: Vec::new(),
            intensity: Vec::new(),
            sigma: None,
        };
        let mut sigma = Vec::new();
        let mut observations: Vec<Vec<Component>> = Vec::with_capacity(file.observations.len());
        for (n, own) in (1..).zip(&file.observations) {
            let mut unused = seen.clone();
            let last = own.reflections.last().and_then(|last| last.phase);
            let least = least[last.unwrap_or(index)];
            let is_in = !has_sigma || own.sigma > 0.0 && own.value >= least * own.sigma;
            let seen = if is_in { &mut seen } else { &mut unused };
            let all = own.reflections.iter();
            observations.push(all.flat_map(|one| components(one, seen)).collect());
            if is_in {
                data.two_theta.push(f64::from(n));
                data.intensity.push(own.value);
                sigma.push(own.sigma);
            }
        }
        data.sigma = has_sigma.then_some(sigma);
        if let Some(domain) = seen.iter().position(|seen| !seen) {
            return Err(unsupported(format!(
                "domain {} has no reflection at the place of any in the list",
                domain + 2
            )));
        }
        let domains = observations
            .iter()
            .flatten()
            .map(|own: &Component| own.domain);
        if self.domain_scales && domains.max().unwrap_or(0) == 0 {
            return Err(unsupported(
                "domain_scales needs a list with reflections of more than one domain".into(),
            ));
        }
        let mut flipping = match (&self.flipping, &file.ratios) {
            (None, Some(ratios)) => Some(beam(ratios, phase)?),
            (given, _) => given.clone(),
        };
        if let Some(own) = &mut flipping {
            own.listed_nuclei = self.partial.is_some();
            if !self.twins.is_empty() {
                if !own.twin_fields.is_empty() {
                    return Err(unsupported(
                        "the matrices of the twins turn the field too, so it takes no twin_fields"
                            .into(),
                    ));
                }
                let turned = self.twins.iter().map(|twin| turned_field(twin, own.field));
                own.twin_fields = turned.collect();
            }
        }
        let list = IntensityList {
            kind,
            half_wavelength: self.half_wavelength,
            domain_scales: self.domain_scales,
            weights,
            flipping,
            observations: Arc::new(observations),
        };
        Ok((list, data))
    }

    fn check(
        &self,
        file: &Intensities,
        phase: &Phase,
        kind: ListKind,
        is_named: bool,
    ) -> Result<(), EngineError> {
        if self.twins.is_empty() {
            return Ok(());
        }
        let name = &phase.name;
        let mut all = file.observations.iter().flat_map(|own| &own.reflections);
        let what = if kind == ListKind::Powder {
            "a powder has no twins"
        } else if all.any(|own| own.domain > 0) {
            "the file has the domains of the reflections, so the twins need no matrices"
        } else if is_named {
            "the file names phases, so list the reflections of each domain in it"
        } else if self.partial.is_some() {
            "the file has no partial structure factors for a twin that a matrix brings"
        } else if self.twins.len() >= MOST_DOMAINS {
            "too many domains"
        } else if (self.twins.iter()).any(|twin| {
            let size = determinant(twin).abs();
            !(size.is_finite() && size > 1.0e-3)
        }) {
            "the matrix of a twin has no inverse"
        } else {
            return Ok(());
        };
        Err(unsupported(format!("{name}: {what}")))
    }
}

fn by_phase(
    own: &BTreeMap<String, f64>,
    phases: &[Phase],
    others: f64,
) -> Result<Vec<f64>, EngineError> {
    let is_known = |name: &&String| phases.iter().any(|phase| phase.name == **name);
    if let Some(name) = own.keys().find(|name| !is_known(name)) {
        return Err(unsupported(format!("no phase is named {name}")));
    }
    let of = |phase: &Phase| own.get(&phase.name).copied().unwrap_or(others);
    Ok(phases.iter().map(of).collect())
}

fn beam(ratios: &Ratios, phase: &Phase) -> Result<Flipping, EngineError> {
    let refuse = |what: String| unsupported(format!("{}: {what}", phase.name));
    let [up, down] = ratios.polarizations;
    if !(up > 0.0 && up <= 1.0 && down > 0.0 && down <= 1.0) {
        return Err(refuse(format!(
            "the polarizations {up} and {down} of the file are not above 0 and up to 1; \
             give those of the beam with flipping"
        )));
    }
    let (field, _) = field_of(ratios, cell_array(&phase.structure.cell)).map_err(refuse)?;
    Ok(Flipping {
        field,
        polarization: up,
        flipper: down / up,
        listed_nuclei: false,
        twin_fields: Vec::new(),
        angle: None,
    })
}

/// The components along the axes of a twin, which has h, k, l turned by the matrix: the product of
/// a direction with a scattering vector is the same in both.
fn turned_field(twin: &[[f64; 3]; 3], field: [f64; 3]) -> [f64; 3] {
    let size = determinant(twin);
    std::array::from_fn(|i| {
        let mut other = *twin;
        other[i] = field;
        determinant(&other) / size
    })
}

fn determinant(m: &[[f64; 3]; 3]) -> f64 {
    let minor = |j: usize, k: usize| m[1][j] * m[2][k] - m[1][k] * m[2][j];
    m[0][0] * minor(1, 2) - m[0][1] * minor(0, 2) + m[0][2] * minor(0, 1)
}

/// Where the reflections of a phase are from a point of its reciprocal lattice, and the
/// [`Component::satellite`] of each.
pub(super) fn places(phase: &Phase) -> Vec<(i32, [f64; 3])> {
    let times = |wave: [f64; 3], n: i32| wave.map(|c| c * f64::from(n));
    let mut places = vec![(0, [0.0; 3])];
    if let Some(own) = &phase.magnetic {
        for (n, wave) in (1..).zip(&own.waves) {
            places.extend([1, -1].map(|sign| (sign * n, times(*wave, sign))));
        }
    }
    if let Some(own) = &phase.modulated {
        let numbers = own.numbers();
        let all = numbers.wanted().flat_map(|n| [n, -n]);
        places.extend(all.filter_map(|n| {
            let mut along = [0.0; 3];
            for (order, wave) in numbers.orders(n)?.into_iter().zip(own.waves()) {
                (along.iter_mut().zip(times(wave, order))).for_each(|(sum, c)| *sum += c);
            }
            Some((n, along))
        }));
    }
    places
}

/// What a domain has at `q` of the first one: hkl and the satellite, which is `like` where another
/// is as near.
fn turned(
    twin: &[[f64; 3]; 3],
    q: [f64; 3],
    like: i32,
    places: &[(i32, [f64; 3])],
) -> Option<([i32; 3], i32)> {
    let q = twin.map(|row| (0..3).map(|i| row[i] * q[i]).sum::<f64>());
    let found = places.iter().map(|&(satellite, wave)| {
        let hkl: [f64; 3] = std::array::from_fn(|i| q[i] - wave[i]);
        let off = hkl.iter().map(|c| (c - c.round()).abs());
        let off = off.fold(0.0, f64::max);
        (off, hkl.map(|c| c.round() as i32), satellite)
    });
    let found: Vec<_> = found.filter(|(off, ..)| *off <= NEAR_WHOLE).collect();
    let least = found.iter().map(|own| own.0).fold(f64::INFINITY, f64::min);
    let nearest = found.iter().filter(|own| own.0 <= least + SAME_WAVE);
    let nearest = nearest.min_by_key(|own| own.2 != like)?;
    Some((nearest.1, nearest.2))
}

/// [`Component::satellite`] of the reflections at hkl + `wave`.
fn satellite(places: &[(i32, [f64; 3])], name: &str, wave: [f64; 3]) -> Result<i32, EngineError> {
    let is = |own: [f64; 3]| (0..3).all(|i| (own[i] - wave[i]).abs() < SAME_WAVE);
    let found = places.iter().find(|(_, own)| is(*own));
    found.map(|own| own.0).ok_or_else(|| {
        let [x, y, z] = wave;
        unsupported(format!(
            "{name}: the propagation vector {x} {y} {z} of the file is none of the phase"
        ))
    })
}

#[cfg(test)]
mod tests {
    use std::path::Path;

    use super::*;
    use crate::engine::{Magnetic, Modulated, Moments};

    #[test]
    fn propagation_vectors_are_found_in_the_phase() {
        let cif = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/engine/data/general.cif");
        let mut phase = Phase::from_cif("g", &cif).unwrap();
        let numbers = |phase: &Phase, waves: &[[f64; 3]]| -> Vec<Option<i32>> {
            let places = places(phase);
            waves
                .iter()
                .map(|k| satellite(&places, "g", *k).ok())
                .collect()
        };
        phase.magnetic = Some(Magnetic {
            nuclear: true,
            waves: vec![[0.5, 0.0, 0.0], [0.0, 1.0 / 3.0, 0.1]],
            operations: Vec::new(),
            moments: Moments::Atoms(Vec::new()),
        });
        let waves = [
            [0.0, 0.333, 0.1],
            [0.0, -0.333, -0.1],
            [0.5, 0.0, 0.0],
            [0.0; 3],
            [0.0, 0.333, 0.0],
        ];
        let wanted = [Some(2), Some(-2), Some(1), Some(0), None];
        assert_eq!(numbers(&phase, &waves), wanted);
        phase.magnetic = None;
        phase.modulated = Some(Modulated {
            operations: Vec::new(),
            wave: [0.0, 0.0, 0.2137],
            further_waves: Vec::new(),
            harmonics: Vec::new(),
            satellites: Vec::new(),
            period: crate::engine::Period::Incommensurate { order: 2 },
            atoms: Vec::new(),
        });
        let waves = [0.2137, -0.4274, 0.6411].map(|z| [0.0, 0.0, z]);
        assert_eq!(numbers(&phase, &waves), [Some(1), Some(-2), None]);
    }

    #[test]
    fn a_twin_has_what_its_phase_has_at_the_place() {
        let swapped = [[0.0, 1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]];
        let places = [
            (0, [0.0; 3]),
            (1, [0.5, 0.0, 0.0]),
            (-1, [-0.5, 0.0, 0.0]),
            (2, [0.0, 0.5, 0.0]),
            (-2, [0.0, -0.5, 0.0]),
        ];
        let turned = |twin, q, like, count| turned(&twin, q, like, &places[..count]);
        // The other arm of the star, where the phase has it.
        assert_eq!(turned(swapped, [1.5, 2.0, 0.0], 1, 5), Some(([2, 1, 0], 2)));
        assert_eq!(turned(swapped, [1.5, 2.0, 0.0], 1, 3), None);
        // Of two ways to write one place that of the first domain.
        let same = [[1.0, 0.0, 0.0], [0.0, -1.0, 0.0], [0.0, 0.0, 1.0]];
        assert_eq!(turned(same, [1.5, 2.0, 0.0], -1, 5), Some(([2, -2, 0], -1)));
        assert_eq!(turned(same, [1.5, 2.0, 0.0], 1, 5), Some(([1, -2, 0], 1)));
        // A satellite of one on a main reflection of the other.
        let long = [[2.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        assert_eq!(turned(long, [1.5, 2.0, 0.0], 1, 5), Some(([3, 2, 0], 0)));
        assert_eq!(turned(long, [1.1, 2.0, 0.0], 0, 5), None);
    }
}
