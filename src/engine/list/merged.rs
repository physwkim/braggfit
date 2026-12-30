use std::cmp::Reverse;
use std::collections::BTreeMap;

use super::{Component, IntensityList, ListKind, file};
use crate::engine::modulated::Waves;
use crate::engine::pattern::waves;
use crate::engine::{EngineError, Phase, Setup, unsupported};

/// Of the largest calculated intensity: what the symmetry forbids comes out as rounding.
const NOTHING: f64 = 1.0e-12;
/// A third written as 0.333 becomes -2/3 written as -0.666 and one cell.
const SAME: f64 = 0.003;

/// The mean of the observations that the symmetry of the phase makes equal.
#[derive(Clone, Debug, PartialEq)]
pub struct Mean {
    /// `domain` and `phase` as in the list, `hkl` and `satellite` one of the equivalents.
    pub component: Component,
    /// Propagation vector times ±1 or the order that `satellite` stands for.
    pub wave: [f64; 3],
    pub count: usize,
    pub observed: f64,
    /// From the σ of the observations, or from their scatter where that is larger.
    pub esd: f64,
    pub calculated: f64,
}

/// Those of one phase.
#[derive(Clone, Debug, PartialEq)]
pub struct Merged {
    pub phase: String,
    pub list: Vec<Mean>,
    /// Σ|I − ⟨I⟩| / Σ I over the reflections measured more than once.
    pub r_internal: Option<f64>,
    pub observations: usize,
    /// Observations left out because the model has nothing there.
    pub nothing: usize,
    /// The mean I/σ of those.
    pub nothing_over_sigma: Option<f64>,
}

/// The mean of values with their σ, weighted by σ⁻², and its esd: from the σ, or from the scatter
/// where that is larger.
#[must_use]
pub fn average(values: &[[f64; 2]]) -> [f64; 2] {
    let weighted = || (values.iter()).map(|[value, sigma]| (*value, sigma.powi(-2)));
    let total: f64 = weighted().map(|(_, w)| w).sum();
    let mean = weighted().map(|(value, w)| w * value).sum::<f64>() / total;
    let mut esd = total.sqrt().recip();
    if values.len() > 1 {
        let scatter = weighted().map(|(value, w)| w * (value - mean).powi(2));
        esd *= (scatter.sum::<f64>() / (values.len() - 1) as f64)
            .sqrt()
            .max(1.0);
    }
    [mean, esd]
}

/// How far equivalents are from their means.
#[derive(Clone, Copy, Debug, Default)]
pub struct Spread {
    apart: f64,
    /// Every group with the weight √(n/(n − 1)).
    redundant: f64,
    sum: f64,
}

impl Spread {
    /// What was measured once does not count.
    pub fn add(&mut self, values: &[[f64; 2]]) {
        if values.len() < 2 {
            return;
        }
        let [mean, _] = average(values);
        let apart: f64 = values.iter().map(|own| (own[0] - mean).abs()).sum();
        let n = values.len() as f64;
        self.apart += apart;
        self.redundant += (n / (n - 1.0)).sqrt() * apart;
        self.sum += values.iter().map(|own| own[0]).sum::<f64>();
    }

    /// Σ|I − ⟨I⟩| / Σ I
    #[must_use]
    pub fn r_internal(&self) -> Option<f64> {
        (self.sum > 0.0).then_some(self.apart / self.sum)
    }

    /// The same whatever the number of equivalents (Diederichs & Karplus, Nat. Struct. Biol. 4
    /// (1997) 269).
    #[must_use]
    pub fn r_measured(&self) -> Option<f64> {
        (self.sum > 0.0).then_some(self.redundant / self.sum)
    }
}

type Rotation = [[i32; 3]; 3];
const INVERSION: Rotation = [[-1, 0, 0], [0, -1, 0], [0, 0, -1]];

struct Symmetry {
    /// Of the reflections without a moment in them, which have the space group, and of the others.
    nuclear: Vec<Rotation>,
    magnetic: Vec<Rotation>,
    /// Whether the main reflections are among the others.
    uniform: bool,
    places: Vec<(i32, [f64; 3])>,
}

impl Symmetry {
    fn of(phase: &Phase, setup: &Setup) -> Result<Self, EngineError> {
        let nuclear = phase.structure.space_group.rotations().to_vec();
        let magnetic = match waves(phase, setup)? {
            Some(Waves::Modulated(_)) => {
                return Err(unsupported(format!(
                    "{}: the reflections of a modulated structure are not merged",
                    phase.name
                )));
            }
            Some(Waves::Magnetic(own)) => own.rotations,
            None => nuclear.clone(),
        };
        Ok(Self {
            nuclear,
            magnetic,
            uniform: (phase.magnetic.iter()).any(|own| own.waves.contains(&[0.0; 3])),
            places: file::places(phase),
        })
    }

    /// The same one for all equivalents. I(q) = I(−q) of a satellite, which is magnetic alone; of
    /// a main reflection where the group has the inversion, for f″ parts the mates.
    fn first(&self, own: &Component) -> Component {
        let wave = self.wave(own.satellite);
        let q: [f64; 3] = std::array::from_fn(|i| f64::from(own.hkl[i]) + wave[i]);
        let rotations = match own.satellite != 0 || self.uniform {
            true => &self.magnetic,
            false => &self.nuclear,
        };
        let mates = own.satellite != 0 || rotations.contains(&INVERSION);
        let turned = rotations.iter().flat_map(|r| {
            let q: [f64; 3] =
                std::array::from_fn(|j| (0..3).map(|i| q[i] * f64::from(r[i][j])).sum());
            [Some(q), mates.then(|| q.map(|c| -c))]
        });
        let written = turned.flatten().flat_map(|q| {
            self.places.iter().filter_map(move |&(satellite, wave)| {
                let hkl: [f64; 3] = std::array::from_fn(|i| q[i] - wave[i]);
                let is_whole = hkl.iter().all(|c| (c - c.round()).abs() < SAME);
                is_whole.then(|| (satellite, hkl.map(|c| c.round() as i32)))
            })
        });
        let best =
            written.min_by_key(|&(satellite, hkl)| (satellite.abs(), satellite < 0, Reverse(hkl)));
        let (satellite, hkl) = best.unwrap_or((own.satellite, own.hkl));
        Component {
            hkl,
            satellite,
            ..*own
        }
    }

    fn wave(&self, satellite: i32) -> [f64; 3] {
        let mut places = self.places.iter();
        places
            .find(|own| own.0 == satellite)
            .map_or([0.0; 3], |own| own.1)
    }
}

impl IntensityList {
    /// The means over the equivalents by the magnetic group of a phase with moments, or else by
    /// its space group. `calculated` is that of the setup.
    pub fn merged(&self, setup: &Setup, calculated: &[f64]) -> Result<Vec<Merged>, EngineError> {
        let refused = [
            (self.kind == ListKind::Powder, "sums of powder lines"),
            (self.flipping.is_some(), "flipping ratios"),
            (
                (self.observations.iter().flatten()).any(|own| own.beam.is_some()),
                "reflections with a wavelength each, whose extinction differs,",
            ),
            (
                self.observations.iter().any(|own| own.len() != 1),
                "sums of several reflections",
            ),
        ];
        if let Some((_, what)) = refused.iter().find(|(is, _)| *is) {
            return Err(unsupported(format!("{what} are not merged")));
        }
        let sigma = setup
            .errors()
            .ok_or_else(|| unsupported("merging needs the σ of the intensities".into()))?;
        let least = NOTHING * calculated.iter().copied().fold(0.0, f64::max);
        let points = setup.data.two_theta.iter().zip(&setup.data.intensity);
        let values = points.zip(&sigma).zip(calculated);
        let measured = values.map(|(((number, observed), sigma), calculated)| {
            let own = self.components(*number)?[0];
            Ok((own, [*observed, *sigma, *calculated]))
        });
        let measured = measured.collect::<Result<Vec<_>, EngineError>>()?;
        let phases = setup.phases.iter().enumerate();
        let phases = phases.map(|(index, phase)| {
            let own = measured.iter().filter(|(own, _)| own.phase == index);
            Ok(mean(&phase.name, &Symmetry::of(phase, setup)?, least, own))
        });
        phases.collect()
    }
}

fn mean<'a>(
    phase: &str,
    symmetry: &Symmetry,
    least: f64,
    measured: impl Iterator<Item = &'a (Component, [f64; 3])>,
) -> Merged {
    let mut groups: BTreeMap<_, (Component, Vec<[f64; 3]>)> = BTreeMap::new();
    let mut nothing = Vec::new();
    let mut observations = 0;
    for (own, values) in measured {
        observations += 1;
        let [observed, sigma, calculated] = *values;
        if calculated <= least {
            nothing.push(observed / sigma);
            continue;
        }
        let first = symmetry.first(own);
        let partial = first.partial.map(f64::to_bits);
        let key = (first.domain, first.satellite, Reverse(first.hkl), partial);
        let group = groups.entry(key).or_insert((first, Vec::new()));
        group.1.push(*values);
    }
    let mut spread = Spread::default();
    let list = groups.into_values().map(|(component, all)| {
        let observed: Vec<_> = all.iter().map(|own| [own[0], own[1]]).collect();
        let calculated: Vec<_> = all.iter().map(|own| [own[2], own[1]]).collect();
        let [mean, esd] = average(&observed);
        spread.add(&observed);
        Mean {
            component,
            wave: symmetry.wave(component.satellite),
            count: all.len(),
            observed: mean,
            esd,
            calculated: average(&calculated)[0],
        }
    });
    let list: Vec<Mean> = list.collect();
    let count = nothing.len();
    Merged {
        phase: phase.to_owned(),
        list,
        r_internal: spread.r_internal(),
        observations,
        nothing: count,
        nothing_over_sigma: (count > 0).then(|| nothing.iter().sum::<f64>() / count as f64),
    }
}
