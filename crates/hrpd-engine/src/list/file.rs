//! The reflections of a file as those of a phase.

use std::sync::Arc;

use hrpd_io::{Indexed, Intensities, IntensityFormat, Pattern};
use serde::{Deserialize, Serialize};

use super::{Component, IntensityList, ListKind, MOST_DOMAINS};
use crate::model::Phase;
use crate::{EngineError, unsupported};

/// How far an index may be from a whole number for a reflection of one domain to be measured
/// together with that of another.
const NEAR_WHOLE: f64 = 0.05;
/// Propagation vectors are written with three or more digits.
const SAME_WAVE: f64 = 1.0e-3;

/// What to take a file of integrated intensities for.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ListFile {
    pub format: IntensityFormat,
    /// Whose reflections these are; may be left out where there is but one phase.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub phase: Option<String>,
    /// That of a crystal, unless the file or this says something else.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub kind: Option<ListKind>,
    /// For every domain but the first the matrix that turns h, k, l of a reflection, as a column,
    /// into the indices that its place in space has in the axes of the domain. Where they are not
    /// whole numbers the domain has no reflection there.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub twins: Vec<[[f64; 3]; 3]>,
    /// [`IntensityList::half_wavelength`]
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub half_wavelength: bool,
    /// Leaves out what is below this many σ. The others keep their numbers.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub min_over_sigma: Option<f64>,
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
            min_over_sigma: None,
        }
    }

    /// The observations in the order of the file, and their values as the data of a setup.
    pub fn take(
        &self,
        file: &Intensities,
        phases: &[Phase],
    ) -> Result<(IntensityList, Pattern), EngineError> {
        let index = match &self.phase {
            Some(name) => (phases.iter().position(|phase| phase.name == *name))
                .ok_or_else(|| unsupported(format!("no phase is named {name}")))?,
            None if phases.len() == 1 => 0,
            None => {
                return Err(unsupported(
                    "with several phases the list needs the name of its own".into(),
                ));
            }
        };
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
        self.check(file, phase, kind)?;
        let satellites = (file.waves.iter())
            .map(|wave| satellite(phase, *wave))
            .collect::<Result<Vec<_>, _>>()?;
        let mut seen = vec![false; self.twins.len()];
        let components = |own: &Indexed, seen: &mut [bool]| {
            let first = Component {
                hkl: own.hkl,
                satellite: own.wave.map_or(0, |wave| satellites[wave]),
                phase: index,
                domain: own.domain,
                multiplicity: own.multiplicity,
            };
            let mut all = vec![first];
            for (domain, twin) in (1..).zip(&self.twins) {
                if let Some(hkl) = turned(twin, own.hkl) {
                    seen[domain - 1] = true;
                    all.push(Component {
                        hkl,
                        domain,
                        ..first
                    });
                }
            }
            all
        };
        let least = self.min_over_sigma.unwrap_or(f64::NEG_INFINITY);
        if least.is_nan() {
            return Err(unsupported("min_over_sigma has to be a number".into()));
        }
        let mut data = Pattern {
            two_theta: Vec::new(),
            intensity: Vec::new(),
            sigma: None,
        };
        let mut sigma = Vec::new();
        let mut observations = Vec::with_capacity(file.observations.len());
        for (n, own) in (1..).zip(&file.observations) {
            let mut unused = seen.clone();
            let is_in = own.value >= least * own.sigma;
            let seen = if is_in { &mut seen } else { &mut unused };
            let all = own.reflections.iter();
            observations.push(all.flat_map(|one| components(one, seen)).collect());
            if is_in {
                data.two_theta.push(f64::from(n));
                data.intensity.push(own.value);
                sigma.push(own.sigma);
            }
        }
        data.sigma = Some(sigma);
        if let Some(domain) = seen.iter().position(|seen| !seen) {
            return Err(unsupported(format!(
                "domain {} has no reflection at the place of any in the list",
                domain + 2
            )));
        }
        let list = IntensityList {
            kind,
            half_wavelength: self.half_wavelength,
            observations: Arc::new(observations),
        };
        Ok((list, data))
    }

    fn check(&self, file: &Intensities, phase: &Phase, kind: ListKind) -> Result<(), EngineError> {
        if self.twins.is_empty() {
            return Ok(());
        }
        let name = &phase.name;
        let mut all = file.observations.iter().flat_map(|own| &own.reflections);
        let what = if kind == ListKind::Powder {
            "a powder has no twins"
        } else if all.any(|own| own.domain > 0) {
            "the file has the domains of the reflections, so the twins need no matrices"
        } else if !file.waves.is_empty() {
            "matrices of twins do not go with satellites: list the reflections of each domain"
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

fn determinant(m: &[[f64; 3]; 3]) -> f64 {
    let minor = |j: usize, k: usize| m[1][j] * m[2][k] - m[1][k] * m[2][j];
    m[0][0] * minor(1, 2) - m[0][1] * minor(0, 2) + m[0][2] * minor(0, 1)
}

fn turned(twin: &[[f64; 3]; 3], hkl: [i32; 3]) -> Option<[i32; 3]> {
    let index = |row: &[f64; 3]| -> f64 { (0..3).map(|i| row[i] * f64::from(hkl[i])).sum() };
    let found = [index(&twin[0]), index(&twin[1]), index(&twin[2])];
    let is_whole = found.iter().all(|c| (c - c.round()).abs() <= NEAR_WHOLE);
    is_whole.then(|| found.map(|c| c.round() as i32))
}

/// [`Component::satellite`] of the reflections at hkl + `wave`.
fn satellite(phase: &Phase, wave: [f64; 3]) -> Result<i32, EngineError> {
    let is = |own: [f64; 3], times: i32| {
        (0..3).all(|i| (own[i] * f64::from(times) - wave[i]).abs() < SAME_WAVE)
    };
    if is([0.0; 3], 1) {
        return Ok(0);
    }
    let magnetic = phase.magnetic.iter().flat_map(|own| &own.waves);
    let magnetic = (1..).zip(magnetic).find_map(|(n, own)| {
        let is = |sign: i32| is(*own, sign).then_some(sign * n);
        is(1).or_else(|| is(-1))
    });
    let modulated = phase.modulated.as_ref().and_then(|own| {
        let most = own.harmonics() as i32;
        let mut orders = (1..=most).flat_map(|n| [n, -n]);
        orders.find(|n| is(own.wave, *n))
    });
    magnetic.or(modulated).ok_or_else(|| {
        let [x, y, z] = wave;
        unsupported(format!(
            "{}: the propagation vector {x} {y} {z} of the file is none of the phase",
            phase.name
        ))
    })
}

#[cfg(test)]
mod tests {
    use std::path::Path;

    use super::*;
    use crate::{Magnetic, Modulated, Moments};

    #[test]
    fn propagation_vectors_are_found_in_the_phase() {
        let cif = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/general.cif");
        let mut phase = Phase::from_cif("g", &cif).unwrap();
        let numbers = |phase: &Phase, waves: &[[f64; 3]]| -> Vec<Option<i32>> {
            waves.iter().map(|k| satellite(phase, *k).ok()).collect()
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
            period: crate::Period::Incommensurate { order: 2 },
            atoms: Vec::new(),
        });
        let waves = [0.2137, -0.4274, 0.6411].map(|z| [0.0, 0.0, z]);
        assert_eq!(numbers(&phase, &waves), [Some(1), Some(-2), None]);
    }
}
