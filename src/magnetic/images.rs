use std::f64::consts::TAU;

use num_complex::Complex64;

use crate::magnetic::cell::{Cell, dot, matrix};
use crate::magnetic::factor::{damping, half};
use crate::magnetic::operation::{turn, turn_moment};
use crate::magnetic::reflection::vector;
use crate::magnetic::structure::amplitude;
use crate::magnetic::{
    Aspherical, Domain, LENGTH_PER_MAGNETON, ModeStructure, Reflection, Structure,
};

/// What one image of an atom adds to F⊥, for a search that moves the atoms.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Contribution {
    /// Of the atoms of the model, or of its sites.
    pub atom: usize,
    /// The scattering vector as the atom sees it: at position x it adds
    /// `vector`·exp(2πi `turned`·x).
    pub turned: [f64; 3],
    /// Along orthogonal axes that all contributions to a reflection share (fm). Linear in the
    /// moments.
    pub vector: [Complex64; 3],
}

/// The components along orthogonal axes of unit vectors parallel to a, b and c, by columns.
fn axes(cell: &Cell) -> [[f64; 3]; 3] {
    let lengths = cell.lengths;
    let cosines = matrix(|i, j| cell.metric[i][j] / (lengths[i] * lengths[j]));
    let along = cosines[0][1];
    let across = (1.0 - along * along).sqrt();
    let second = (cosines[1][2] - cosines[0][2] * along) / across;
    let third = (1.0 - cosines[0][2].powi(2) - second * second).sqrt();
    [
        [1.0, along, cosines[0][2]],
        [0.0, across, second],
        [0.0, 0.0, third],
    ]
}

impl Structure {
    /// The contributions to a reflection, always as many and in the same order. The sum of |F⊥|²
    /// over the axes is what one of the equivalent reflections has in [`Self::evaluate_turned`],
    /// as long as the atoms are as special as those of the model.
    pub fn contributions(
        &self,
        reflection: &Reflection,
        domain: &Domain,
        density: impl Fn(usize, [f64; 3]) -> Option<Aspherical>,
    ) -> Vec<Contribution> {
        let wave = reflection.wave;
        let model = self.model();
        let k = model.waves[wave];
        let (moved, coefficient) = domain.turns();
        let q = turn(vector(reflection.hkl, k), &moved);
        let square = self.cell.inverse_square(q);
        let lengths = self.cell.lengths;
        let axes = axes(&self.cell);
        let mut direction = [0.0; 3];
        for i in 0..3 {
            let before: f64 = (0..i).map(|j| axes[j][i] * direction[j]).sum();
            direction[i] = (q[i] / lengths[i] - before) / axes[i][i];
        }
        let direction = direction.map(|v| v / square.sqrt());
        let mut found = Vec::with_capacity(model.atoms.len() * self.members.len());
        for (number, atom) in model.atoms.iter().enumerate() {
            let given = amplitude(&atom.moments[wave], k);
            let given = match domain.conjugate {
                true => given.map(|c| c.conj()),
                false => given,
            };
            let given = turn_moment(&coefficient, given, lengths);
            let size = atom.occupancy * self.shares[number] * half(k) * LENGTH_PER_MAGNETON;
            let curve = atom.form_factor.at(0.25 * square).0;
            for member in &self.members {
                let turned = turn(q, &member.rotation);
                let added = density(number, turned).map_or(Complex64::ZERO, |own| own.value);
                let phase = dot(q, member.translation) - member.delay(wave, k);
                let factor = (curve + added)
                    * size
                    * damping(&self.cell, &atom.displacement, turned).value
                    * Complex64::cis(TAU * phase);
                let moment = member.moment(wave, given, lengths);
                let whole: [Complex64; 3] =
                    axes.map(|row| (0..3).map(|j| row[j] * moment[j]).sum::<Complex64>());
                let along: Complex64 = (0..3).map(|i| direction[i] * whole[i]).sum();
                found.push(Contribution {
                    atom: number,
                    turned,
                    vector: std::array::from_fn(|i| factor * (whole[i] - direction[i] * along)),
                });
            }
        }
        found
    }
}

impl ModeStructure {
    /// As [`Structure::contributions`], by site and for the position of the site, with `density` as in
    /// [`Self::evaluate_with`].
    pub fn contributions(
        &self,
        reflection: &Reflection,
        domain: &Domain,
        density: impl Fn((usize, usize), [f64; 3]) -> Option<Aspherical>,
    ) -> Vec<Contribution> {
        let structure = &self.domains[domain.amplitudes].structure;
        let of_atom = |atom: usize, q| density(self.origins[atom], q);
        let mut found = structure.contributions(reflection, domain, of_atom);
        for own in &mut found {
            let (site, image) = self.origins[own.atom];
            let operation = &self.model().sites[site].images[image];
            let phase = Complex64::cis(TAU * dot(own.turned, operation.translation));
            own.atom = site;
            own.turned = turn(own.turned, &operation.rotation);
            own.vector = own.vector.map(|v| phase * v);
        }
        found
    }
}
