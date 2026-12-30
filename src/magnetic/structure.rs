use crate::magnetic::cell::{Cell, matrix};
use crate::magnetic::operation::{Member, close, is_lattice, is_self_opposite, rotate, turn};
use crate::magnetic::{Error, FormFactor, Operation};
use num_complex::Complex64;
use std::f64::consts::TAU;

/// Two positions this near in every coordinate are one site; 0.3333 is on x = 1/3.
pub(crate) const SAME_SITE: f64 = 1.0e-3;
/// Of the largest component; 0.577 is 1/√3.
const FORBIDDEN: f64 = 2.0e-3;

#[derive(Clone, Debug, PartialEq)]
pub struct Model {
    /// a, b, c in Å and α, β, γ in degrees.
    pub cell: [f64; 6],
    /// Generators or the whole group, with the centring translations; the identity may be left out.
    pub operations: Vec<Operation>,
    /// Wave vectors in reciprocal axes, of k and −k only one. A structure with the period of the
    /// cell has the one wave vector 0.
    pub waves: Vec<[f64; 3]>,
    pub atoms: Vec<Atom>,
}

/// An atom of the asymmetric unit.
#[derive(Clone, Debug, PartialEq)]
pub struct Atom {
    pub position: [f64; 3],
    /// The filled part of the site, 1 for a full one also on a special position.
    pub occupancy: f64,
    pub displacement: Displacement,
    pub form_factor: FormFactor,
    /// One for each wave.
    pub moments: Vec<Moment>,
}

/// Mean-square displacements in Å².
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Displacement {
    Isotropic(f64),
    /// U₁₁, U₂₂, U₃₃, U₂₃, U₁₃, U₁₂ as in a CIF.
    Anisotropic([f64; 6]),
}

/// The amplitude of a wave: `real`·cos(2πk·R) + `imaginary`·sin(2πk·R) in the cell at R.
/// `imaginary` has no effect where 2k is a reciprocal lattice vector.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Moment {
    pub real: [f64; 3],
    pub imaginary: [f64; 3],
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Parameter {
    /// a, b, c, α, β, γ; by Å or by degree.
    Cell(usize),
    WaveVector {
        wave: usize,
        axis: usize,
    },
    Atom {
        atom: usize,
        part: Part,
    },
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Part {
    Position(usize),
    Occupancy,
    /// The index in [`Displacement::Anisotropic`], or 0.
    Displacement(usize),
    Real {
        wave: usize,
        axis: usize,
    },
    Imaginary {
        wave: usize,
        axis: usize,
    },
}

pub struct Structure {
    pub(crate) model: Model,
    pub(crate) cell: Cell,
    pub(crate) members: Vec<Member>,
    /// For each atom, one over the number of members that keep its site.
    pub(crate) shares: Vec<f64>,
    parameters: Vec<Parameter>,
    /// For each atom, where its own begin in `parameters`, and at last where they end.
    pub(crate) begins: Vec<usize>,
}

impl Structure {
    pub fn new(model: Model) -> Result<Self, Error> {
        let cell = Cell::new(model.cell)?;
        for (i, k) in model.waves.iter().enumerate() {
            for (j, other) in model.waves[..i].iter().enumerate() {
                let same = |sign: f64| is_lattice(std::array::from_fn(|a| k[a] - sign * other[a]));
                if same(1.0) || same(-1.0) {
                    return Err(Error::RepeatedWave(j, i));
                }
            }
        }
        for (number, operation) in model.operations.iter().enumerate() {
            if !fits(operation, &cell) {
                return Err(Error::Metric { operation: number });
            }
        }
        let members = close(&model.operations, &model.waves)?;
        let mut shares = Vec::with_capacity(model.atoms.len());
        for (number, atom) in model.atoms.iter().enumerate() {
            shares.push(share(number, atom, &members, &model.waves, cell.lengths)?);
        }
        let (parameters, begins) = parameters(&model);
        Ok(Self {
            model,
            cell,
            members,
            shares,
            parameters,
            begins,
        })
    }

    pub fn model(&self) -> &Model {
        &self.model
    }

    /// In the order of every list of derivatives.
    pub fn parameters(&self) -> &[Parameter] {
        &self.parameters
    }
}

fn parameters(model: &Model) -> (Vec<Parameter>, Vec<usize>) {
    let mut list: Vec<Parameter> = (0..6).map(Parameter::Cell).collect();
    for wave in 0..model.waves.len() {
        list.extend((0..3).map(|axis| Parameter::WaveVector { wave, axis }));
    }
    let mut begins = vec![list.len()];
    for (number, atom) in model.atoms.iter().enumerate() {
        let mut parts: Vec<Part> = (0..3).map(Part::Position).collect();
        parts.push(Part::Occupancy);
        let components = match atom.displacement {
            Displacement::Isotropic(_) => 1,
            Displacement::Anisotropic(_) => 6,
        };
        parts.extend((0..components).map(Part::Displacement));
        for (wave, k) in model.waves.iter().enumerate() {
            parts.extend((0..3).map(|axis| Part::Real { wave, axis }));
            if !is_self_opposite(*k) {
                parts.extend((0..3).map(|axis| Part::Imaginary { wave, axis }));
            }
        }
        list.extend(
            parts
                .into_iter()
                .map(|part| Parameter::Atom { atom: number, part }),
        );
        begins.push(list.len());
    }
    (list, begins)
}

pub(crate) fn fits(operation: &Operation, cell: &Cell) -> bool {
    let turned = cell.metric.map(|row| turn(row, &operation.rotation));
    let columns = matrix(|i, j| turned[j][i]);
    let both = columns.map(|row| turn(row, &operation.rotation));
    (0..3).all(|i| {
        (0..3).all(|j| {
            (both[i][j] - cell.metric[i][j]).abs() < 2.0e-3 * cell.lengths[i] * cell.lengths[j]
        })
    })
}

fn share(
    number: usize,
    atom: &Atom,
    members: &[Member],
    waves: &[[f64; 3]],
    lengths: [f64; 3],
) -> Result<f64, Error> {
    if atom.moments.len() != waves.len() {
        return Err(Error::Moments {
            atom: number,
            found: atom.moments.len(),
            expected: waves.len(),
        });
    }
    let mut keepers: Vec<(&Member, [f64; 3])> = Vec::new();
    for member in members {
        let moved = rotate(&member.rotation, atom.position);
        let shift: [f64; 3] =
            std::array::from_fn(|a| moved[a] + member.translation[a] - atom.position[a]);
        let cells = shift.map(f64::round);
        if (0..3).all(|a| (shift[a] - cells[a]).abs() < SAME_SITE) {
            keepers.push((member, cells));
        }
    }
    let share = 1.0 / keepers.len() as f64;
    for (wave, k) in waves.iter().enumerate() {
        let given = amplitude(&atom.moments[wave], *k);
        let mut kept = [Complex64::ZERO; 3];
        for (member, cells) in &keepers {
            let along: f64 = (0..3).map(|a| k[a] * cells[a]).sum();
            let phase = Complex64::cis(TAU * (along - member.delay(wave, *k)));
            let image = member.moment(wave, given, lengths);
            for a in 0..3 {
                kept[a] += share * phase * image[a];
            }
        }
        let largest = given.iter().map(|c| c.norm()).fold(0.0, f64::max);
        if (0..3).any(|a| (kept[a] - given[a]).norm() > FORBIDDEN * largest) {
            return Err(Error::Forbidden { atom: number, wave });
        }
    }
    Ok(share)
}

pub(crate) fn amplitude(moment: &Moment, k: [f64; 3]) -> [Complex64; 3] {
    let complex = if is_self_opposite(k) { 0.0 } else { 1.0 };
    std::array::from_fn(|a| Complex64::new(moment.real[a], complex * moment.imaginary[a]))
}
