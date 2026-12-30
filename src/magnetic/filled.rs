//! All atoms of the cell with their waves.

use crate::magnetic::cell::dot;
use crate::magnetic::operation::{rotate, turn_moment};
use crate::magnetic::structure::{SAME_SITE, amplitude};
use crate::magnetic::{Complex64, Harmonic, ModulatedStructure, Moment, Structure};
use std::f64::consts::TAU;

#[derive(Clone, Debug, PartialEq)]
pub struct Filled {
    /// The atom of the model that symmetry took here.
    pub atom: usize,
    /// From 0 to 1.
    pub position: [f64; 3],
    /// One for each wave, counted from the cell as those of the model.
    pub moments: Vec<Moment>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct FilledWaves {
    /// The atom of the model that symmetry took here.
    pub atom: usize,
    /// Average, from 0 to 1.
    pub position: [f64; 3],
    /// Occupancy and its waves, `[cosine, sine]`.
    pub occupancy: f64,
    pub fillings: Vec<[f64; 2]>,
    /// In parts of a, b and c.
    pub shifts: Vec<Harmonic>,
    pub mean: [f64; 3],
    pub moments: Vec<Harmonic>,
}

/// The place in the first cell, and the cell of `r`.
fn first(r: [f64; 3]) -> ([f64; 3], [f64; 3]) {
    let cells = r.map(|x| (x + 0.5 * SAME_SITE).floor());
    let place = std::array::from_fn(|a| {
        let x = r[a] - cells[a];
        if x.abs() < 1.0e-9 { 0.0 } else { x }
    });
    (place, cells)
}

fn same(a: [f64; 3], b: [f64; 3]) -> bool {
    (0..3).all(|i| {
        let apart = a[i] - b[i];
        (apart - apart.round()).abs() < SAME_SITE
    })
}

fn harmonic(made: [Complex64; 3]) -> Harmonic {
    Harmonic {
        cosine: made.map(|c| c.re),
        sine: made.map(|c| c.im),
    }
}

impl Structure {
    /// The multiplicity of the general position.
    pub fn general(&self) -> usize {
        self.members.len()
    }

    /// Atom by atom of the model, in the order of the operations.
    pub fn filled(&self) -> Vec<Filled> {
        let mut all: Vec<Filled> = Vec::new();
        for (number, atom) in self.model.atoms.iter().enumerate() {
            let start = all.len();
            for member in &self.members {
                let moved = rotate(&member.rotation, atom.position);
                let (position, cells) =
                    first(std::array::from_fn(|a| moved[a] + member.translation[a]));
                if all[start..].iter().any(|own| same(own.position, position)) {
                    continue;
                }
                let waves = self.model.waves.iter().zip(&atom.moments).enumerate();
                let moments = waves.map(|(wave, (k, moment))| {
                    let turned = member.moment(wave, amplitude(moment, *k), self.cell.lengths);
                    let phase = Complex64::cis(TAU * (dot(*k, cells) - member.delay(wave, *k)));
                    let made = turned.map(|c| c * phase);
                    Moment {
                        real: made.map(|c| c.re),
                        imaginary: made.map(|c| c.im),
                    }
                });
                let moments = moments.collect();
                all.push(Filled {
                    atom: number,
                    position,
                    moments,
                });
            }
        }
        all
    }
}

impl ModulatedStructure {
    /// The multiplicity of the general position.
    pub fn general(&self) -> usize {
        self.members.len()
    }

    /// Atom by atom of the model, in the order of the operations.
    pub fn filled(&self) -> Vec<FilledWaves> {
        let mut all: Vec<FilledWaves> = Vec::new();
        for (number, atom) in self.model.atoms.iter().enumerate() {
            let start = all.len();
            for member in &self.members {
                let moved = rotate(&member.rotation, atom.position);
                let (position, _) =
                    first(std::array::from_fn(|a| moved[a] + member.translation[a]));
                if all[start..].iter().any(|own| same(own.position, position)) {
                    continue;
                }
                let from = member.delay(atom.position);
                let waves =
                    |given: &[Harmonic], turn: &dyn Fn([Complex64; 3]) -> [Complex64; 3]| {
                        let mut all = vec![Harmonic::default(); given.len()];
                        for (n, own) in given.iter().enumerate() {
                            let turned = turn(own.amplitude());
                            let (place, made) = member.wave(&self.model, n, from, turned);
                            all.resize(all.len().max(place + 1), Harmonic::default());
                            all[place] = harmonic([made[0], made[1], made[2]]);
                        }
                        all
                    };
                let sign = member.moment_sign();
                let axial = |given: [Complex64; 3]| {
                    turn_moment(&member.rotation, given, self.cell.lengths).map(|c| sign * c)
                };
                let polar = |given: [Complex64; 3]| -> [Complex64; 3] {
                    std::array::from_fn(|i| {
                        let row = member.rotation[i];
                        (0..3).map(|j| f64::from(row[j]) * given[j]).sum()
                    })
                };
                let mut fillings = vec![[0.0; 2]; atom.fillings.len()];
                for (n, [cosine, sine]) in atom.fillings.iter().enumerate() {
                    let given = [Complex64::new(*cosine, *sine)];
                    let (place, made) = member.wave(&self.model, n, from, given);
                    fillings.resize(fillings.len().max(place + 1), [0.0; 2]);
                    fillings[place] = [made[0].re, made[0].im];
                }
                let (mean, moments) = match &atom.magnetism {
                    None => ([0.0; 3], Vec::new()),
                    Some(own) => {
                        let mean = axial(own.mean.map(Complex64::from)).map(|c| c.re);
                        (mean, waves(&own.waves, &axial))
                    }
                };
                all.push(FilledWaves {
                    atom: number,
                    position,
                    occupancy: atom.occupancy,
                    fillings,
                    shifts: waves(&atom.shifts, &polar),
                    mean,
                    moments,
                });
            }
        }
        all
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::magnetic::{
        Atom, Displacement, FormFactor, Magnetism, Model, ModulatedAtom, ModulatedModel, Operation,
        Period, RadialIntegral,
    };

    fn factor() -> FormFactor {
        let constant = RadialIntegral {
            order: 0,
            gaussians: [[0.0; 2]; 3],
            constant: 1.0,
        };
        FormFactor::Integrals(vec![(1.0, constant)])
    }

    /// What a wave gives in the cell at `r`.
    fn at(moments: &[Moment], waves: &[[f64; 3]], r: [f64; 3]) -> [f64; 3] {
        std::array::from_fn(|a| {
            let each = moments.iter().zip(waves).map(|(own, k)| {
                let (sine, cosine) = (TAU * dot(*k, r)).sin_cos();
                own.real[a] * cosine + own.imaginary[a] * sine
            });
            each.sum()
        })
    }

    #[test]
    fn a_structure_filled_with_its_atoms_scatters_the_same() {
        // Twice the screw is a whole cell, over which a wave along b is not the same.
        let axes = [
            ([0.0; 3], "-x,y+1/2,-z,-1"),
            ([0.5, 0.0, 0.5], "-x,y+1/2,-z,-1"),
            ([0.0, 0.37, 0.0], "-x,y,-z,-1"),
        ];
        for (k, axis) in axes {
            let operations = [axis, "-x,-y,-z,1", "x+1/2,y,z+1/2,1"];
            let model = Model {
                cell: [5.1, 7.3, 6.2, 90.0, 104.0, 90.0],
                operations: operations.map(|o| Operation::parse(o).unwrap()).into(),
                waves: vec![k],
                atoms: vec![Atom {
                    position: [0.13, -0.21, 1.34],
                    occupancy: 1.0,
                    displacement: Displacement::Isotropic(0.0),
                    form_factor: factor(),
                    moments: vec![Moment {
                        real: [1.1, -0.4, 2.0],
                        imaginary: [0.3, 0.9, -0.7],
                    }],
                }],
            };
            let built = Structure::new(model.clone()).unwrap();
            let filled = built.filled();
            assert_eq!(filled.len(), 8, "{k:?}");
            assert!(filled.iter().all(|own| {
                let inside = |x: &f64| (0.0..1.0).contains(x);
                own.position.iter().all(inside)
            }));
            // Every atom by itself, without symmetry.
            let atoms = filled.iter().map(|own| Atom {
                position: own.position,
                moments: own.moments.clone(),
                ..model.atoms[own.atom].clone()
            });
            let alone = Structure::new(Model {
                operations: Vec::new(),
                atoms: atoms.collect(),
                ..model.clone()
            })
            .unwrap();
            let mut strong = 0;
            for one in built.reflections(1.2).unwrap() {
                let known = built.evaluate(&one).intensity;
                let same = |other: &&crate::magnetic::Reflection| {
                    (other.spacing - one.spacing).abs() < 1.0e-9 && other.wave == one.wave
                };
                let all = alone.reflections(1.2).unwrap();
                let found: f64 = (all.iter().filter(same))
                    .map(|other| alone.evaluate(other).intensity)
                    .sum();
                assert!((known - found).abs() < 1.0e-6 * known.max(1.0), "{k:?}");
                strong += usize::from(known > 1.0e-3);
            }
            assert!(strong > 10, "{k:?}: {strong}");
        }
    }

    /// The same helix once with x₄ and once counted from the cell.
    #[test]
    fn a_wave_filled_from_superspace_is_that_of_the_cells() {
        let k = [0.0, 0.0, 0.29];
        let position: [f64; 3] = [0.11, 0.27, 0.38];
        let cell = [5.0, 5.0, 9.0, 90.0, 90.0, 90.0];
        let own = Harmonic {
            cosine: [1.0, 0.4, -0.3],
            sine: [0.2, 1.5, 0.6],
        };
        let displacement = Displacement::Isotropic(0.0);
        let modulated = ModulatedStructure::new(ModulatedModel {
            cell,
            operations: ["-x1,-x2,-x3,-x4,1", "-x1,-x2,x3+1/2,x4,-1"]
                .map(|o| Operation::parse(o).unwrap())
                .into(),
            waves: vec![k],
            harmonics: Vec::new(),
            satellites: Vec::new(),
            period: Period::Incommensurate { order: 1 },
            atoms: vec![ModulatedAtom {
                position,
                occupancy: 1.0,
                displacement,
                fillings: vec![[0.1, 0.2]],
                shifts: vec![own],
                vibrations: Vec::new(),
                window: None,
                magnetism: Some(Magnetism {
                    form_factor: factor(),
                    mean: [0.0, 0.0, 0.5],
                    waves: vec![own],
                }),
            }],
        })
        .unwrap();
        let turn = Complex64::cis(-TAU * dot(k, position));
        let start: [Complex64; 3] =
            std::array::from_fn(|a| Complex64::new(own.cosine[a], own.sine[a]) * turn);
        let real = Structure::new(Model {
            cell,
            // The translation of x₄ that goes with a half of c is k/2 for a wave of real space.
            operations: ["-x1,-x2,-x3,-x4,1", "-x1,-x2,x3+1/2,x4,-1"]
                .map(|o| Operation::parse(o).unwrap())
                .into(),
            waves: vec![k],
            atoms: vec![Atom {
                position,
                occupancy: 1.0,
                displacement,
                form_factor: factor(),
                moments: vec![Moment {
                    real: start.map(|c| c.re),
                    imaginary: start.map(|c| c.im),
                }],
            }],
        })
        .unwrap();
        let (waves, cells) = (modulated.filled(), real.filled());
        assert_eq!((waves.len(), cells.len()), (4, 4));
        for (wave, own) in waves.iter().zip(&cells) {
            assert!(same(wave.position, own.position));
            for r in [[0.0; 3], [0.0, 0.0, 1.0], [2.0, 1.0, -3.0]] {
                let x4 = dot(k, std::array::from_fn(|a| r[a] + wave.position[a]));
                let (sine, cosine) = (TAU * x4).sin_cos();
                let known = at(&own.moments, &[k], r);
                for a in 0..3 {
                    let found = wave.moments[0].cosine[a] * cosine + wave.moments[0].sine[a] * sine;
                    assert!((found - known[a]).abs() < 1.0e-9, "{r:?} {found} {known:?}");
                }
            }
            // A twofold axis with time reversal keeps the sign of a mean moment along it; the
            // displacement is a polar vector.
            let is_turned = (wave.position[2] - 0.38).abs() < 1.0e-9
                || (wave.position[2] - 0.62).abs() < 1.0e-9;
            let sign = if is_turned { 1.0 } else { -1.0 };
            assert!((wave.mean[2] - sign * 0.5).abs() < 1.0e-12, "{wave:?}");
        }
        let inverted = &waves[1];
        assert!(same(inverted.position, position.map(|x| -x)));
        // u(−x, −x₄) = −u(x, x₄): the cosine changes its sign and the sine does not.
        assert_eq!(inverted.shifts[0].cosine, own.cosine.map(|c| -c));
        assert_eq!(inverted.shifts[0].sine, own.sine);
        assert_eq!(inverted.fillings, vec![[0.1, -0.2]]);
    }
}
