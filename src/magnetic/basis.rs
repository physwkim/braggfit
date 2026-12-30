use crate::magnetic::cell::{Cell, dot};
use crate::magnetic::operation::{Member, determinant, exact, rotate, turn_moment};
use crate::magnetic::star::find;
use crate::magnetic::{Operation, Orbit, Representation, Star};
use num_complex::Complex64;
use std::f64::consts::TAU;

/// The amplitude of each atom of an orbit, along unit vectors parallel to a, b and c: the moment
/// of the atom in the cell at R is the real part of `amplitude·exp(−2πi k·R)`, so the amplitude
/// is `real + i·imaginary` of a [`crate::magnetic::Moment`].
pub type Amplitudes = Vec<[Complex64; 3]>;

/// What the atoms of an orbit have in a wave.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Quantity {
    /// An axial vector.
    #[default]
    Moment,
    /// A polar vector: a shift of the atom, as in a phonon or a frozen one.
    Displacement,
}

impl Quantity {
    fn sign(self, member: &Member) -> f64 {
        match self {
            Self::Moment => member.moment_sign(),
            Self::Displacement => 1.0,
        }
    }
}

/// What is left of a projection may not be less than this, or it is taken as rounding.
const SMALLEST: f64 = 1.0e-3;

impl Star {
    /// Those of the moments, as [`Self::basis_of`] gives them.
    pub fn basis(&self, orbit: &Orbit, representation: &Representation) -> Vec<Vec<Amplitudes>> {
        self.basis_of(Quantity::Moment, orbit, representation)
    }

    /// The basis vectors of a representation on the atoms of an orbit. Each entry is one time
    /// that the representation occurs, with as many vectors as it has dimensions, and an
    /// operation g takes vector q to the sum over p of `D(g)[p][q]` times vector p.
    ///
    /// All are orthogonal. The largest vector in an entry is 1. Vectors from another source span
    /// the same space but need not be equal.
    pub fn basis_of(
        &self,
        quantity: Quantity,
        orbit: &Orbit,
        representation: &Representation,
    ) -> Vec<Vec<Amplitudes>> {
        let size = representation.dimension;
        let images = self.images(quantity, orbit, representation);
        let mut found: Vec<Vec<Amplitudes>> = Vec::new();
        // The operations take the first atom to every other, so what they make of its vector is
        // in the span of its projections from every partner.
        for start in 0..3 * size {
            let mut unit = [Complex64::ZERO; 3];
            unit[start / size] = Complex64::ONE;
            let mut partners: Vec<Amplitudes> = (0..size)
                .map(|p| {
                    let entry = p * size + start % size;
                    self.project(&images, entry, unit, orbit.positions.len())
                })
                .collect();
            for known in &found {
                let part = product(&self.cell, &known[0], &partners[0])
                    / product(&self.cell, &known[0], &known[0]);
                let known = known.iter().flatten().flatten();
                for (v, known) in partners.iter_mut().flatten().flatten().zip(known) {
                    *v -= part * known;
                }
            }
            if product(&self.cell, &partners[0], &partners[0]).re > SMALLEST * SMALLEST {
                found.push(partners);
            }
        }
        found
            .into_iter()
            .map(|partners| scaled(&self.cell, partners))
            .collect()
    }

    fn images<'a>(
        &'a self,
        quantity: Quantity,
        orbit: &Orbit,
        representation: &'a Representation,
    ) -> Vec<Image<'a>> {
        let k = exact(self.arms[0].k);
        let size = representation.dimension as f64;
        self.little
            .iter()
            .map(|member| {
                let (matrix, first) = representation
                    .matrices
                    .iter()
                    .zip(&self.little_group)
                    .find(|(_, operation)| operation.rotation == member.rotation)
                    .expect("the little group has each rotation once");
                let turned = rotate(&member.rotation, orbit.positions[0]);
                let moved = std::array::from_fn(|a| turned[a] + member.translation[a]);
                let (atom, cells) = find(&orbit.positions, moved).expect("the orbit is closed");
                let shift: [f64; 3] = std::array::from_fn(|a| {
                    cells[a] - member.translation[a] + first.translation[a]
                });
                let weight = quantity.sign(member) * size / self.little.len() as f64;
                Image {
                    member,
                    matrix,
                    atom,
                    weight: Complex64::from_polar(weight, TAU * dot(k, shift)),
                }
            })
            .collect()
    }

    /// `unit` on the first atom, projected with the matrix entry [p][q]: its part that
    /// transforms as partner q, turned into partner p.
    fn project(
        &self,
        images: &[Image],
        entry: usize,
        unit: [Complex64; 3],
        atoms: usize,
    ) -> Amplitudes {
        let mut sum = vec![[Complex64::ZERO; 3]; atoms];
        for image in images {
            let weight = image.weight * image.matrix[entry].conj();
            let turned = turn_moment(&image.member.rotation, unit, self.cell.lengths);
            for (sum, turned) in sum[image.atom].iter_mut().zip(turned) {
                *sum += weight * turned;
            }
        }
        sum
    }

    /// The atoms and amplitudes that an operation of the space group makes of those of an orbit.
    /// The atoms are not brought back into the first cell.
    ///
    /// The operation of an arm gives the basis vectors of that arm. An operation that takes k to
    /// −k gives amplitudes for −k, and their complex conjugates are the same moments with k: from
    /// an operation of determinant −1 that is the domain of the other chirality.
    pub fn image(
        &self,
        operation: &Operation,
        orbit: &Orbit,
        amplitudes: &Amplitudes,
    ) -> (Orbit, Amplitudes) {
        let r = &operation.rotation;
        let product = |first: &Operation| Operation {
            rotation: std::array::from_fn(|i| {
                std::array::from_fn(|j| (0..3).map(|m| r[i][m] * first.rotation[m][j]).sum())
            }),
            translation: moved(operation, first.translation),
            reverses_time: false,
            extra: Vec::new(),
        };
        let sign = f64::from(determinant(r));
        let turned = |&amplitude: &[Complex64; 3]| {
            turn_moment(r, amplitude, self.cell.lengths).map(|c| sign * c)
        };
        let orbit = Orbit {
            images: orbit.images.iter().map(product).collect(),
            positions: orbit
                .positions
                .iter()
                .map(|&x| moved(operation, x))
                .collect(),
        };
        (orbit, amplitudes.iter().map(turned).collect())
    }
}

/// Where an operation of the little group takes the first atom.
struct Image<'a> {
    member: &'a Member,
    matrix: &'a [Complex64],
    atom: usize,
    /// Of the lattice translations in the orbit and, conjugate, in the representation; with the
    /// sign that the quantity takes and the factor of a projection.
    weight: Complex64,
}

/// Of one atom, in the crystal's metric.
fn scalar(cell: &Cell, a: &[Complex64; 3], b: &[Complex64; 3]) -> Complex64 {
    let cosine = |i: usize, j: usize| cell.metric[i][j] / (cell.lengths[i] * cell.lengths[j]);
    let row = |i: usize| -> Complex64 { (0..3).map(|j| cosine(i, j) * b[j]).sum() };
    a.iter().enumerate().map(|(i, a)| a.conj() * row(i)).sum()
}

fn product(cell: &Cell, a: &Amplitudes, b: &Amplitudes) -> Complex64 {
    a.iter().zip(b).map(|(a, b)| scalar(cell, a, b)).sum()
}

/// To a largest moment of one, with the first component of the first vector real and positive.
fn scaled(cell: &Cell, mut partners: Vec<Amplitudes>) -> Vec<Amplitudes> {
    let atoms = partners.iter().flatten();
    let largest = atoms
        .map(|atom| scalar(cell, atom, atom).re)
        .fold(0.0, f64::max)
        .sqrt();
    let turn = partners[0]
        .iter()
        .flatten()
        .find(|c| c.norm() > SMALLEST * largest)
        .map_or(Complex64::ONE, |c| c.conj() / c.norm());
    for component in partners.iter_mut().flatten().flatten() {
        let value = *component * turn / largest;
        // Rounding would hide which components are zero.
        let clean = |x: f64| if x.abs() < 1.0e-12 { 0.0 } else { x };
        *component = Complex64::new(clean(value.re), clean(value.im));
    }
    partners
}

fn moved(operation: &Operation, x: [f64; 3]) -> [f64; 3] {
    let turned = rotate(&operation.rotation, x);
    std::array::from_fn(|a| turned[a] + operation.translation[a])
}
