//! What a diffractometer would measure of a single crystal, from the model.

use crate::engine::{Flipping, Generated, Generation, Spot, generate};
use crate::io::{Indexed, Intensities, Observation};
use crate::search::Random;
use serde::{Deserialize, Serialize};

use crate::project::simulate::{MOST_COUNTS, poisson};
use crate::project::{ProjectError, Snapshot, structures};

/// Share by which an orientation matrix and the cell of the phase may differ.
const SAME_CELL: f64 = 0.02;
/// A ratio of fewer counts than these is not told apart from its noise.
const LEAST_COUNTS: f64 = 10.0;

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CrystalSimulation {
    /// May be left out where the pattern has but one.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub phase: Option<String>,
    /// 2θ in degrees, as `to`.
    pub from: f64,
    pub to: f64,
    /// Å; that of the pattern if left out.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub wavelength: Option<f64>,
    /// Expected of the strongest reflection, for the noise of counting; without them the values
    /// are the calculated ones and have no σ.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub counts: Option<f64>,
    /// The same seed gives the same noise.
    #[serde(default)]
    pub seed: u64,
    /// Flipping ratios in place of intensities.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub polarized: Option<Polarized>,
}

#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Polarized {
    pub field: FieldAt,
    #[serde(default = "one")]
    pub polarization: f64,
    #[serde(default = "one")]
    pub flipper: f64,
}

fn one() -> f64 {
    1.0
}

#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum FieldAt {
    /// Components along a, b, c.
    Along([f64; 3]),
    /// The matrix UB that turns h, k, l, as a column, into Å⁻¹ on the axes of the diffractometer,
    /// without 2π. The third axis is vertical, and the field along it.
    Orientation([[f64; 3]; 3]),
}

fn refused<T>(reason: impl Into<String>) -> Result<T, ProjectError> {
    Err(ProjectError::Refused(reason.into()))
}

impl Polarized {
    fn flipping(&self, cell: [f64; 6]) -> Result<Flipping, ProjectError> {
        let field = match self.field {
            FieldAt::Along(field) => field,
            // The component of the vertical along a is its product with a*.
            FieldAt::Orientation(matrix) => {
                is_of_cell(&matrix, cell)?;
                matrix[2]
            }
        };
        Ok(Flipping {
            field,
            polarization: self.polarization,
            flipper: self.flipper,
            listed_nuclei: false,
            twin_fields: Vec::new(),
            angle: None,
        })
    }
}

/// The columns of UB are a*, b* and c*.
fn is_of_cell(matrix: &[[f64; 3]; 3], cell: [f64; 6]) -> Result<(), ProjectError> {
    let product = |i: usize, j: usize| matrix.iter().map(|row| row[i] * row[j]).sum::<f64>();
    let [a, b, c] = [cell[0], cell[1], cell[2]];
    let [ca, cb, cg] = [cell[3], cell[4], cell[5]].map(|angle| angle.to_radians().cos());
    let direct = [
        [a * a, a * b * cg, a * c * cb],
        [a * b * cg, b * b, b * c * ca],
        [a * c * cb, b * c * ca, c * c],
    ];
    // G* G = 1
    for i in 0..3 {
        for (j, edge) in [a, b, c].into_iter().enumerate() {
            let found: f64 = (0..3).map(|k| product(i, k) * direct[k][j]).sum();
            let wanted = f64::from(u8::from(i == j));
            let scale = edge / [a, b, c][i];
            let same = (found - wanted).abs() <= SAME_CELL * scale.max(1.0);
            if !same {
                return refused(
                    "the orientation matrix is not one of the cell of the phase: its columns are \
                     a*, b* and c* in Å⁻¹, without 2π",
                );
            }
        }
    }
    Ok(())
}

pub(crate) fn simulated(
    snapshot: &Snapshot,
    pattern: &str,
    asked: &CrystalSimulation,
) -> Result<Intensities, ProjectError> {
    let experiment = snapshot.as_fitted();
    let Some(member) = experiment.patterns.iter().find(|own| own.name == pattern) else {
        return refused(format!("there is no pattern {pattern}"));
    };
    let phases = &member.setup.phases;
    let phase = match (&asked.phase, phases.as_slice()) {
        (Some(name), _) => phases.iter().find(|own| own.name == *name),
        (None, [only]) => Some(only),
        (None, _) => return refused("say which phase the crystal is of"),
    };
    let Some(phase) = phase else {
        let name = asked.phase.as_deref().unwrap_or_default();
        return refused(format!("{pattern} has no phase {name}"));
    };
    if let Some(counts) = asked.counts
        && !(counts > 0.0 && counts <= MOST_COUNTS)
    {
        return refused(format!(
            "{counts} counts of the strongest reflection: it takes some, up to {MOST_COUNTS:e}"
        ));
    }
    let polarized = asked.polarized.as_ref();
    let flipping = polarized
        .map(|own| {
            let placed = structures(snapshot).map_err(ProjectError::Refused)?;
            let mut placed = placed.iter().filter(|(name, _)| name == pattern);
            let phases = placed.next().map_or(&[][..], |(_, phases)| phases);
            let placed = phases.iter().find(|own| own.name == phase.name);
            own.flipping(placed.unwrap_or(phase).cell())
        })
        .transpose()?;
    let generation = Generation {
        phase: &phase.name,
        wavelength: asked.wavelength,
        from: asked.from,
        to: asked.to,
        flipping,
    };
    let found = generate(&*experiment, &snapshot.params, pattern, &generation)?;
    measured(&found, asked)
}

fn measured(found: &Generated, asked: &CrystalSimulation) -> Result<Intensities, ProjectError> {
    let mut random = Random::new(asked.seed, 0);
    let highest = (found.spots.iter()).map(|own| own.intensity);
    let highest = highest.fold(0.0, f64::max);
    let scale = asked.counts.map(|counts| counts / highest);
    let has_counts =
        |scale: f64| (found.spots.iter()).all(|own| (scale * own.intensity).is_finite());
    if !scale.is_none_or(has_counts) {
        return refused(format!(
            "no reflection can be given counts: the strongest calculated one has {highest}"
        ));
    }
    let observations = found.spots.iter().filter_map(|spot| {
        let [value, sigma] = match (scale, spot.ratio) {
            (None, ratio) => [ratio.unwrap_or(spot.intensity), 0.0],
            (Some(scale), None) => {
                let mean = scale * spot.intensity;
                [
                    poisson(mean, &mut random) / scale,
                    mean.max(1.0).sqrt() / scale,
                ]
            }
            (Some(scale), Some(ratio)) => counted(scale * spot.intensity, ratio, &mut random)?,
        };
        Some(Observation {
            reflections: indexed(spot, &found.waves),
            value,
            sigma,
        })
    });
    Ok(Intensities {
        wavelength: Some(found.wavelength),
        powder: Some(false),
        waves: found.waves.iter().map(|own| own.1).collect(),
        observations: observations.collect(),
        ..Intensities::default()
    })
}

/// `mean` counts with either state of the flipper on average.
fn counted(mean: f64, ratio: f64, random: &mut Random) -> Option<[f64; 2]> {
    let off = 2.0 * mean / (1.0 + ratio);
    let on = ratio * off;
    if !(on >= LEAST_COUNTS && off >= LEAST_COUNTS) {
        return None;
    }
    let below = poisson(off, random).max(1.0);
    let value = poisson(on, random) / below;
    Some([value, ratio * (on.recip() + off.recip()).sqrt()])
}

fn indexed(spot: &Spot, waves: &[(i32, [f64; 3])]) -> Vec<Indexed> {
    let own = spot.components.iter().map(|component| Indexed {
        hkl: component.hkl,
        wave: waves.iter().position(|own| own.0 == component.satellite),
        ..Indexed::default()
    });
    own.collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn an_orientation_matrix_has_to_be_of_the_cell() {
        let cell = [4.0, 5.0, 6.0, 90.0, 90.0, 90.0];
        let turned = [[0.0, 0.2, 0.0], [0.0, 0.0, 1.0 / 6.0], [0.25, 0.0, 0.0]];
        is_of_cell(&turned, cell).unwrap();
        let scaled = turned.map(|row| row.map(|c| c * std::f64::consts::TAU));
        for (matrix, cell) in [
            (scaled, cell),
            (turned, [5.0, 4.0, 6.0, 90.0, 90.0, 90.0]),
            (turned, [4.0, 5.0, 6.0, 90.0, 100.0, 90.0]),
            ([[0.0; 3]; 3], cell),
        ] {
            assert!(is_of_cell(&matrix, cell).is_err(), "{matrix:?} {cell:?}");
        }
        let polarized = Polarized {
            field: FieldAt::Orientation(turned),
            polarization: 0.9,
            flipper: 1.0,
        };
        assert_eq!(polarized.flipping(cell).unwrap().field, [0.25, 0.0, 0.0]);
    }

    #[test]
    fn a_ratio_has_the_spread_that_its_sigma_says() {
        let mut random = Random::new(5, 0);
        let mut off = 0.0;
        for _ in 0..4000 {
            let [value, sigma] = counted(5.0e4, 1.7, &mut random).unwrap();
            off += ((value - 1.7) / sigma).powi(2) / 4000.0;
        }
        assert!((off - 1.0).abs() < 0.1, "{off}");
        assert!(counted(12.0, 3.0, &mut random).is_none());
        assert!(counted(5.0e4, f64::NAN, &mut random).is_none());
    }
}
