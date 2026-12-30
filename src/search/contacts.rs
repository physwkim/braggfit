use std::collections::BTreeMap;
use std::path::PathBuf;

use crate::engine::{Image, Quantity, Restraint};
use serde::{Deserialize, Serialize};

use crate::search::geometry::{Cell, Vector, Way, cross, dot, length, minus, times};

/// What is known of a structure before it is known between which images. σ is how far it may be
/// off during the search.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Contact {
    /// The `number` nearest images of the atoms `to` are at `distance` (Å) from `atom`.
    Nearest {
        atom: String,
        to: Vec<String>,
        number: usize,
        distance: f64,
        sigma: f64,
    },
    /// No image of one atom is nearer than `least` (Å) to the other. The two may be the same.
    Apart {
        atoms: [String; 2],
        least: f64,
        sigma: f64,
    },
    /// The nearest images of the first and the last atom are seen at `angle` (degrees) from the
    /// second.
    Angle {
        atoms: [String; 3],
        angle: f64,
        sigma: f64,
    },
    /// Along a chain of nearest images, degrees: above 0 if the last bond is turned clockwise from
    /// the first, seen along the middle one.
    Torsion {
        atoms: [String; 4],
        torsion: f64,
        sigma: f64,
    },
    /// The effective coordination number of `atom` by the atoms `to`.
    Coordination {
        atom: String,
        to: Vec<String>,
        number: f64,
        sigma: f64,
    },
    /// The bond valence sum of every atom is its charge. σ in valence units.
    Valences {
        /// By label or by element. An atom with 0 takes no part; what is left out is as in the CIF.
        #[serde(default)]
        charges: BTreeMap<String, i32>,
        /// Each as `La3+ O2- 2.172 0.37`: cation, anion, r0 and b in Å.
        #[serde(default)]
        pairs: Vec<String>,
        /// A CIF with parameters, for what `pairs` lacks.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        table: Option<PathBuf>,
        sigma: f64,
    },
    /// Ions of like charge push each other: over the neighbours of an atom within `reach` (Å) the
    /// sum of q₁q₂·(1/d − 1/reach) is 0. σ in e²/Å.
    Repulsion {
        /// As for the valences.
        #[serde(default)]
        charges: BTreeMap<String, i32>,
        #[serde(default = "near")]
        reach: f64,
        sigma: f64,
    },
}

fn near() -> f64 {
    3.2
}

impl Contact {
    /// With the path of its table, if it has one, changed by `at`.
    #[must_use]
    pub fn with_table(mut self, at: impl FnOnce(PathBuf) -> PathBuf) -> Self {
        if let Self::Valences { table, .. } = &mut self {
            *table = table.take().map(at);
        }
        self
    }
}

/// What a squared deviation of each kind of contact counts against one of another kind.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct Weights {
    pub nearest: f64,
    pub apart: f64,
    pub angle: f64,
    pub torsion: f64,
    pub coordination: f64,
    pub valences: f64,
    pub repulsion: f64,
}

impl Default for Weights {
    fn default() -> Self {
        Self {
            nearest: 1.0,
            apart: 1.0,
            angle: 1.0,
            torsion: 1.0,
            coordination: 1.0,
            valences: 1.0,
            repulsion: 1.0,
        }
    }
}

impl Weights {
    pub(crate) fn all(&self) -> [f64; 7] {
        let Self {
            nearest,
            apart,
            angle,
            torsion,
            coordination,
            valences,
            repulsion,
        } = *self;
        [
            nearest,
            apart,
            angle,
            torsion,
            coordination,
            valences,
            repulsion,
        ]
    }
}

/// One atom around another in a sum of bond valences.
pub struct Partner {
    pub atom: usize,
    pub occupancy: f64,
    pub r0: f64,
    pub b: f64,
}

/// A contact with the atoms by number.
pub enum Rule {
    Nearest {
        atom: usize,
        to: Vec<usize>,
        number: usize,
        distance: f64,
        sigma: f64,
    },
    Apart {
        atoms: [usize; 2],
        least: f64,
        sigma: f64,
    },
    Angle {
        atoms: [usize; 3],
        angle: f64,
        sigma: f64,
    },
    Torsion {
        atoms: [usize; 4],
        torsion: f64,
        sigma: f64,
    },
    Coordination {
        atom: usize,
        to: Vec<usize>,
        number: f64,
        sigma: f64,
    },
    Valence {
        atom: usize,
        charge: f64,
        partners: Vec<Partner>,
        sigma: f64,
    },
    Repulsion {
        atom: usize,
        /// The ions of like charge, each with q₁q₂ times its occupancy.
        others: Vec<(usize, f64)>,
        reach: f64,
        sigma: f64,
    },
}

/// An image that a chain of atoms goes through.
#[derive(Clone, Copy)]
struct Stop {
    atom: usize,
    operation: usize,
    cells: [i32; 3],
    /// In fractions of the cell.
    at: Vector,
}

/// Bonds longer than this (Å) are left out of a sum of valences, as by the engine.
pub const REACH: f64 = 4.5;

/// Å. Two ions nearer than this push each other no more than at this distance.
const TOGETHER: f64 = 0.1;

/// The sum of w = exp(1 − (d/d₀)⁶), d₀ being the mean weighted by exp(1 − (d/d_min)⁶): Hoppe,
/// Z. Kristallogr. 150 (1979) 23.
fn effective(distances: &[f64]) -> f64 {
    let least = distances.iter().copied().fold(f64::INFINITY, f64::min);
    if least < 1.0e-3 || least.is_infinite() {
        return 0.0;
    }
    let weight = |d: f64, of: f64| (1.0 - (d / of).powi(6)).exp();
    let (mut sum, mut all) = (0.0, 0.0);
    for &d in distances {
        sum += d * weight(d, least);
        all += weight(d, least);
    }
    distances.iter().map(|&d| weight(d, sum / all)).sum()
}

impl Rule {
    pub fn concerns(&self, own: usize) -> bool {
        match self {
            Self::Nearest { atom, to, .. } => *atom == own || to.contains(&own),
            Self::Apart { atoms, .. } => atoms.contains(&own),
            Self::Angle { atoms, .. } => atoms.contains(&own),
            Self::Torsion { atoms, .. } => atoms.contains(&own),
            Self::Coordination { atom, to, .. } => *atom == own || to.contains(&own),
            Self::Valence { atom, partners, .. } => {
                *atom == own || partners.iter().any(|partner| partner.atom == own)
            }
            Self::Repulsion { atom, others, .. } => {
                *atom == own || others.iter().any(|other| other.0 == own)
            }
        }
    }

    pub fn weight(&self, weights: &Weights) -> f64 {
        match self {
            Self::Nearest { .. } => weights.nearest,
            Self::Apart { .. } => weights.apart,
            Self::Angle { .. } => weights.angle,
            Self::Torsion { .. } => weights.torsion,
            Self::Coordination { .. } => weights.coordination,
            Self::Valence { .. } => weights.valences,
            Self::Repulsion { .. } => weights.repulsion,
        }
    }

    /// How many deviations it has.
    pub fn count(&self) -> usize {
        match self {
            Self::Nearest { number, .. } => *number,
            _ => 1,
        }
    }

    /// The `number` nearest images, with their atoms.
    fn ways(
        (cell, images, xyz): (&Cell, &[Vec<usize>], &[Vector]),
        atom: usize,
        to: &[usize],
        number: usize,
    ) -> Vec<(usize, Way)> {
        let mut found: Vec<(usize, Way)> = Vec::with_capacity(number + 1);
        for &other in to {
            // The first image is the atom itself, and the first way to it no way at all.
            let mut itself = other == atom;
            cell.ways(xyz[atom], xyz[other], &images[other], |way| {
                if std::mem::take(&mut itself)
                    || (found.len() == number && found[number - 1].1.distance <= way.distance)
                {
                    return;
                }
                let at = found.partition_point(|(_, own)| own.distance <= way.distance);
                found.insert(at, (other, way));
                found.truncate(number);
            });
        }
        found
    }

    /// The images of a chain, each the nearest to the one it is bound to that is not in it yet:
    /// `bound` has the place in `atoms` of an atom and of the one before it.
    fn chain<const N: usize>(
        (cell, images, xyz): (&Cell, &[Vec<usize>], &[Vector]),
        atoms: [usize; N],
        start: usize,
        bound: &[[usize; 2]],
    ) -> [Stop; N] {
        let first = atoms[start];
        let mut stops = [Stop {
            atom: first,
            operation: images[first][0],
            cells: [0; 3],
            at: xyz[first],
        }; N];
        let mut done = vec![start];
        for &[own, before] in bound {
            let atom = atoms[own];
            let from = stops[before].at;
            let mut best: Option<Way> = None;
            cell.ways(from, xyz[atom], &images[atom], |way| {
                let taken = done.iter().any(|&other| {
                    let other = &stops[other];
                    (other.atom, other.operation, other.cells) == (atom, way.operation, way.cells)
                });
                if !taken && best.is_none_or(|best| way.distance < best.distance) {
                    best = Some(way);
                }
            });
            if let Some(Way {
                operation, cells, ..
            }) = best
            {
                let at = cell.operations[operation].apply(xyz[atom]);
                stops[own] = Stop {
                    atom,
                    operation,
                    cells,
                    at: std::array::from_fn(|i| at[i] + f64::from(cells[i])),
                };
            }
            done.push(own);
        }
        stops
    }

    fn angle(of: (&Cell, &[Vec<usize>], &[Vector]), atoms: [usize; 3]) -> [Stop; 3] {
        Self::chain(of, atoms, 1, &[[0, 1], [2, 1]])
    }

    /// In σ.
    pub fn deviations(
        &self,
        cell: &Cell,
        images: &[Vec<usize>],
        xyz: &[Vector],
        mut each: impl FnMut(f64),
    ) {
        let of = (cell, images, xyz);
        let bond = |from: &Stop, to: &Stop| times(&cell.basis, minus(to.at, from.at));
        match self {
            Self::Nearest {
                atom,
                to,
                number,
                distance,
                sigma,
            } => {
                for (_, way) in Self::ways(of, *atom, to, *number) {
                    each((way.distance - distance) / sigma);
                }
            }
            Self::Apart {
                atoms: [one, other],
                least,
                sigma,
            } => {
                for (_, way) in Self::ways(of, *one, &[*other], 1) {
                    each((way.distance - least).min(0.0) / sigma);
                }
            }
            Self::Angle {
                atoms,
                angle,
                sigma,
            } => {
                let [a, b, c] = Self::angle(of, *atoms);
                let [one, other] = [bond(&b, &a), bond(&b, &c)];
                let found = length(cross(one, other)).atan2(dot(one, other));
                each((found.to_degrees() - angle) / sigma);
            }
            Self::Torsion {
                atoms,
                torsion,
                sigma,
            } => {
                let [a, b, c, d] = Self::chain(of, *atoms, 1, &[[2, 1], [0, 1], [3, 2]]);
                let [one, two, three] = [bond(&a, &b), bond(&b, &c), bond(&c, &d)];
                let next = cross(two, three);
                let across = length(two) * dot(one, next);
                let off = across.atan2(dot(cross(one, two), next)).to_degrees() - torsion;
                each((off - 360.0 * (off / 360.0).round()) / sigma);
            }
            Self::Coordination {
                atom,
                to,
                number,
                sigma,
            } => {
                let mut distances = Vec::new();
                Self::around(of, *atom, to.iter().copied(), |_, distance| {
                    distances.push(distance);
                });
                each((effective(&distances) - number) / sigma);
            }
            Self::Valence {
                atom,
                charge,
                partners,
                sigma,
            } => {
                let mut sum = 0.0;
                let atoms = partners.iter().map(|partner| partner.atom);
                Self::around(of, *atom, atoms, |place, distance| {
                    if distance <= REACH {
                        let own = &partners[place];
                        sum += own.occupancy * ((own.r0 - distance) / own.b).exp();
                    }
                });
                each((sum - charge) / sigma);
            }
            Self::Repulsion {
                atom,
                others,
                reach,
                sigma,
            } => {
                let mut sum = 0.0;
                let atoms = others.iter().map(|other| other.0);
                Self::around(of, *atom, atoms, |place, distance| {
                    if distance < *reach {
                        sum += others[place].1 * (1.0 / distance.max(TOGETHER) - 1.0 / reach);
                    }
                });
                each(sum / sigma);
            }
        }
    }

    /// The distances to all the images of these atoms that are near, with their places in `to`.
    fn around(
        (cell, images, xyz): (&Cell, &[Vec<usize>], &[Vector]),
        atom: usize,
        to: impl Iterator<Item = usize>,
        mut found: impl FnMut(usize, f64),
    ) {
        for (place, other) in to.enumerate() {
            let mut itself = other == atom;
            cell.ways(xyz[atom], xyz[other], &images[other], |way| {
                if !std::mem::take(&mut itself) {
                    found(place, way.distance);
                }
            });
        }
    }

    /// As restraints of the refinement that follows, between the images that are nearest now. A
    /// refinement has no least distances, coordination numbers, valences or
    /// repulsion.
    pub fn restraints(
        &self,
        phase: &str,
        labels: &[String],
        cell: &Cell,
        images: &[Vec<usize>],
        xyz: &[Vector],
    ) -> Vec<Restraint> {
        let of = (cell, images, xyz);
        match self {
            Self::Nearest {
                atom,
                to,
                number,
                distance,
                sigma,
            } => (Self::ways(of, *atom, to, *number).into_iter())
                .map(|(other, way)| Restraint {
                    quantity: Quantity::Distance {
                        phase: phase.to_owned(),
                        atoms: [
                            Image::new(&labels[*atom]),
                            cell.image(&labels[other], way.operation, way.cells),
                        ],
                    },
                    target: *distance,
                    sigma: *sigma,
                })
                .collect(),
            Self::Angle {
                atoms,
                angle,
                sigma,
            } => vec![Restraint {
                quantity: Quantity::Angle {
                    phase: phase.to_owned(),
                    atoms: Self::angle(of, *atoms)
                        .map(|own| cell.image(&labels[own.atom], own.operation, own.cells)),
                },
                target: *angle,
                sigma: *sigma,
            }],
            Self::Torsion {
                atoms,
                torsion,
                sigma,
            } => vec![Restraint {
                quantity: Quantity::Torsion {
                    phase: phase.to_owned(),
                    atoms: Self::chain(of, *atoms, 1, &[[2, 1], [0, 1], [3, 2]])
                        .map(|own| cell.image(&labels[own.atom], own.operation, own.cells)),
                },
                target: *torsion,
                sigma: *sigma,
            }],
            _ => Vec::new(),
        }
    }
}
