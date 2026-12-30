use crate::magnetic::cell::dot;
use crate::magnetic::operation::{Rotation, is_self_opposite, turn};
use crate::magnetic::{Error, Structure};
use num_complex::Complex64;
use std::collections::{BTreeSet, HashSet};
use std::f64::consts::TAU;

const MOST_CANDIDATES: f64 = 2.0e7;

/// All reflections that symmetry makes equal: `hkl` + k, its equivalents, and their opposites.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Reflection {
    /// Which wave vector.
    pub wave: usize,
    pub hkl: [i32; 3],
    /// d in Å.
    pub spacing: f64,
    /// The number of scattering vectors ±(hkl + k) in the set.
    pub multiplicity: u32,
}

/// What a reflection gives, with derivatives in the order of [`Structure::parameters`].
#[derive(Clone, Debug, PartialEq)]
pub struct Strength {
    /// d in Å.
    pub spacing: f64,
    pub spacing_by: Vec<f64>,
    /// The sum over the set of |F⊥|², in fm² per cell of the given axes: the scale of a nuclear
    /// multiplicity·|F|² with scattering lengths in fm.
    pub intensity: f64,
    pub intensity_by: Vec<f64>,
    /// An intensity up to this is only what rounding leaves of terms that cancel.
    pub rounding: f64,
}

/// How the group moves hkl + k to `sign`·(hkl·rotation + shift) + k.
#[derive(PartialEq, Eq, Hash, Clone, Copy)]
struct Turn {
    rotation: Rotation,
    sign: i32,
    shift: [i32; 3],
}

impl Turn {
    fn apply(&self, hkl: [i32; 3]) -> [i32; 3] {
        std::array::from_fn(|j| {
            let turned: i32 = (0..3).map(|i| hkl[i] * self.rotation[i][j]).sum();
            self.sign * (turned + self.shift[j])
        })
    }
}

impl Structure {
    /// The reflections with a spacing of at least `smallest` Å whose intensity the symmetry lets
    /// differ from zero, from the largest spacing on.
    pub fn reflections(&self, smallest: f64) -> Result<Vec<Reflection>, Error> {
        let radius = 1.0 / smallest;
        let ends = self.cell.lengths.map(|length| radius * length);
        let candidates: f64 = ends.iter().map(|end| 2.0 * end + 1.0).product();
        // The negation also refuses NaN.
        if !(smallest > 0.0 && candidates * self.model.waves.len() as f64 <= MOST_CANDIDATES) {
            return Err(Error::Range(smallest));
        }
        let mut found = Vec::new();
        for (wave, k) in self.model.waves.iter().enumerate() {
            let turns = self.turns(wave);
            let mut seen: HashSet<[i32; 3]> = HashSet::new();
            let ranges = std::array::from_fn::<_, 3, _>(|a| {
                (-ends[a] - k[a]).floor() as i32..=(ends[a] - k[a]).ceil() as i32
            });
            for h in ranges[0].clone() {
                for k_index in ranges[1].clone() {
                    for l in ranges[2].clone() {
                        let hkl = [h, k_index, l];
                        let q = vector(hkl, *k);
                        let square = self.cell.inverse_square(q);
                        let is_origin = q.iter().all(|c| c.abs() < 1.0e-9);
                        if is_origin || square > radius * radius || seen.contains(&hkl) {
                            continue;
                        }
                        let (set, multiplicity) = orbit(hkl, *k, &turns);
                        let Some(first) = set.last().copied() else {
                            continue;
                        };
                        seen.extend(set);
                        if !self.is_absent(wave, hkl) {
                            found.push(Reflection {
                                wave,
                                hkl: first,
                                spacing: square.sqrt().recip(),
                                multiplicity,
                            });
                        }
                    }
                }
            }
        }
        found.sort_by(|a, b| b.spacing.total_cmp(&a.spacing));
        Ok(found)
    }

    fn turns(&self, wave: usize) -> Vec<Turn> {
        let k = self.model.waves[wave];
        let all: HashSet<Turn> = self
            .members
            .iter()
            .map(|member| {
                let sign = member.actions[wave].sign;
                let turned = turn(k, &member.rotation);
                Turn {
                    rotation: member.rotation,
                    sign,
                    shift: std::array::from_fn(|a| {
                        (turned[a] - f64::from(sign) * k[a]).round() as i32
                    }),
                }
            })
            .collect();
        all.into_iter().collect()
    }

    /// Whether the members that keep q leave no moment perpendicular to it: the number of free
    /// components is the mean of their characters, less the one along q.
    fn is_absent(&self, wave: usize, hkl: [i32; 3]) -> bool {
        let k = self.model.waves[wave];
        let q = vector(hkl, k);
        let mut sum = Complex64::ZERO;
        let mut count = 0.0;
        for member in &self.members {
            let turned = turn(q, &member.rotation);
            if (0..3).any(|a| (turned[a] - q[a]).abs() > 1.0e-3) {
                continue;
            }
            let trace: i32 = (0..3).map(|a| member.rotation[a][a]).sum();
            let turns = dot(q, member.translation) - member.delay(wave, k);
            let character = member.moment_sign() * f64::from(trace - 1);
            sum += character * Complex64::cis(TAU * turns);
            count += 1.0;
        }
        sum.norm() < 0.5 * count
    }
}

fn orbit(hkl: [i32; 3], k: [f64; 3], turns: &[Turn]) -> (BTreeSet<[i32; 3]>, u32) {
    let mut set: BTreeSet<[i32; 3]> = turns.iter().map(|turn| turn.apply(hkl)).collect();
    if is_self_opposite(k) {
        let opposite = |q: &[i32; 3]| -> [i32; 3] {
            std::array::from_fn(|a| -q[a] - (2.0 * k[a]).round() as i32)
        };
        let opposites: Vec<_> = set.iter().map(opposite).collect();
        set.extend(opposites);
        let count = set.len() as u32;
        (set, count)
    } else {
        let count = 2 * set.len() as u32;
        (set, count)
    }
}

pub(crate) fn vector(hkl: [i32; 3], k: [f64; 3]) -> [f64; 3] {
    std::array::from_fn(|a| f64::from(hkl[a]) + k[a])
}
