use hrpd_engine::{Image, Quantity, Restraint};
use serde::{Deserialize, Serialize};

use crate::geometry::{Cell, Vector, Way};

/// What is known of a distance before it is known between which images. σ is how far it may be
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
}

impl Rule {
    pub fn concerns(&self, own: usize) -> bool {
        match self {
            Self::Nearest { atom, to, .. } => *atom == own || to.contains(&own),
            Self::Apart { atoms, .. } => atoms.contains(&own),
        }
    }

    /// How many deviations it has.
    pub fn count(&self) -> usize {
        match self {
            Self::Nearest { number, .. } => *number,
            Self::Apart { .. } => 1,
        }
    }

    /// The nearest images, with their atoms.
    fn ways(&self, cell: &Cell, images: &[Vec<usize>], xyz: &[Vector]) -> Vec<(usize, Way)> {
        let (atom, to, number) = match self {
            Self::Nearest {
                atom, to, number, ..
            } => (*atom, to.as_slice(), *number),
            Self::Apart { atoms, .. } => (atoms[0], &atoms[1..], 1),
        };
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

    /// In σ.
    pub fn deviations(
        &self,
        cell: &Cell,
        images: &[Vec<usize>],
        xyz: &[Vector],
        mut each: impl FnMut(f64),
    ) {
        for (_, way) in self.ways(cell, images, xyz) {
            each(match self {
                Self::Nearest {
                    distance, sigma, ..
                } => (way.distance - distance) / sigma,
                Self::Apart { least, sigma, .. } => (way.distance - least).min(0.0) / sigma,
            });
        }
    }

    /// As restraints of the refinement that follows, between the images that are nearest now. A
    /// refinement has no least distances.
    pub fn restraints(
        &self,
        phase: &str,
        labels: &[String],
        cell: &Cell,
        images: &[Vec<usize>],
        xyz: &[Vector],
    ) -> Vec<Restraint> {
        let Self::Nearest {
            atom,
            distance,
            sigma,
            ..
        } = self
        else {
            return Vec::new();
        };
        (self.ways(cell, images, xyz).into_iter())
            .map(|(other, way)| Restraint {
                quantity: Quantity::Distance {
                    phase: phase.to_owned(),
                    atoms: [Image::new(&labels[*atom]), cell.image(&labels[other], &way)],
                },
                target: *distance,
                sigma: *sigma,
            })
            .collect()
    }
}
