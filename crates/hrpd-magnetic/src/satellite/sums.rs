//! Intensities alone, for many trials in which only the waves of the atoms change.

use super::{Growth, Local, Node, rule};
use crate::cell::dot;
use crate::factor::{Aspherical, Moments, add, damping, perpendicular};
use crate::operation::{turn, turn_moment};
use crate::superspace::Indices;
use crate::{
    LENGTH_PER_MAGNETON, ModulatedAtom, ModulatedModel, ModulatedStructure, Satellite, Shapes,
};
use num_complex::Complex64;
use std::collections::BTreeMap;
use std::f64::consts::TAU;

/// exp(−16) is 1e-7.
const DIGITS: f64 = 16.0;

/// What an atom adds to one of the reflections.
#[derive(Clone, Copy, Debug, Default)]
pub struct ModulatedAmplitude {
    /// With the real and with the imaginary part of the scattering length.
    nuclear: [Complex64; 2],
    moment: Moments,
}

/// The reflections of a structure whose cell, wave vector, average positions and mean displacement
/// parameters stay.
pub struct ModulatedSums {
    structure: ModulatedStructure,
    rows: Vec<Row>,
    /// By atom.
    terms: Vec<Vec<Term>>,
}

struct Row {
    q: [f64; 3],
    square: f64,
    multiplicity: f64,
}

/// A mean over x₄ that several images of an atom, and several reflections, have or whose conjugate
/// they have.
struct Term {
    /// Whose x₄ a commensurate structure takes; 0 in any other.
    member: usize,
    q: [f64; 3],
    order: f64,
    /// ln of the damping by the components of the displacement parameters.
    damping: [f64; 6],
    uses: Vec<Use>,
}

struct Use {
    row: usize,
    is_opposite: bool,
    /// As [`ModulatedAmplitude::nuclear`].
    nuclear: [Complex64; 2],
    /// By column: of the moment along each axis.
    moment: Option<[Moments; 3]>,
}

impl ModulatedStructure {
    /// As [`Self::evaluate_with`], where `lengths` and `spread` are given the place in
    /// `reflections` first. The parameters of the shapes stay.
    pub fn sums(
        &self,
        reflections: &[Satellite],
        lengths: impl Fn(usize, usize, f64) -> Complex64,
        density: Shapes<impl Fn(usize, [f64; 3]) -> Option<Aspherical>>,
        spread: impl Fn(usize, usize, [f64; 3]) -> Option<Aspherical>,
    ) -> ModulatedSums {
        let mut rows = Vec::with_capacity(reflections.len());
        let mut terms: Vec<BTreeMap<(usize, Indices), Term>> = Vec::new();
        terms.resize_with(self.model.atoms.len(), BTreeMap::new);
        for (row, reflection) in reflections.iter().enumerate() {
            let indices = (reflection.hkl, reflection.order);
            let q = self.vector(indices);
            let square = self.cell.inverse_square(q);
            rows.push(Row {
                q,
                square,
                multiplicity: f64::from(reflection.multiplicity),
            });
            for (number, (atom, terms)) in self.model.atoms.iter().zip(&mut terms).enumerate() {
                let length = lengths(row, number, 0.25 * square);
                let form_factor = (atom.magnetism.as_ref())
                    .map(|own| Complex64::from(own.form_factor.at(0.25 * square).0));
                for (place, member) in self.members.iter().enumerate() {
                    let turned = turn(q, &member.rotation);
                    let (hkl, order) = member.turn(indices);
                    let opposite = (hkl.map(|h| -h), -order);
                    let is_opposite = opposite > (hkl, order);
                    let own = if is_opposite { opposite } else { (hkl, order) };
                    let damping = damping(&self.cell, &atom.displacement, turned);
                    let turns = dot(hkl.map(f64::from), atom.position) + member.phase(indices);
                    let unit = self.shares[number] * damping.value * Complex64::cis(TAU * turns);
                    let spread =
                        spread(row, number, turned).map_or(Complex64::ONE, |own| own.value);
                    let factor = form_factor.map(|own| {
                        let beyond = (density.at)(number, turned);
                        own + beyond.map_or(Complex64::ZERO, |own| own.value)
                    });
                    let column = |axis: usize, by: Complex64| {
                        let mut one = [Complex64::ZERO; 3];
                        one[axis] = member.moment_sign() * by;
                        turn_moment(&member.rotation, one, self.cell.lengths)
                    };
                    let section = if self.section.is_some() { place } else { 0 };
                    let term = terms.entry((section, own)).or_insert_with(|| Term {
                        member: section,
                        q: if is_opposite {
                            turned.map(|c| -c)
                        } else {
                            turned
                        },
                        order: f64::from(own.1),
                        damping: damping.by_component,
                        uses: Vec::new(),
                    });
                    term.add(Use {
                        row,
                        is_opposite,
                        nuclear: [length.re, length.im].map(|part| unit * spread * part),
                        moment: factor.map(|own| [0, 1, 2].map(|axis| column(axis, unit * own))),
                    });
                }
            }
        }
        ModulatedSums {
            structure: self.clone(),
            rows,
            terms: (terms.into_iter())
                .map(|own| own.into_values().collect())
                .collect(),
        }
    }
}

impl Term {
    fn add(&mut self, new: Use) {
        let same = |own: &&mut Use| own.row == new.row && own.is_opposite == new.is_opposite;
        let Some(own) = self.uses.iter_mut().rev().find(same) else {
            self.uses.push(new);
            return;
        };
        (own.nuclear.iter_mut().zip(new.nuclear)).for_each(|(all, by)| *all += by);
        for (all, by) in own
            .moment
            .iter_mut()
            .flatten()
            .zip(new.moment.iter().flatten())
        {
            add(all, Complex64::ONE, by);
        }
    }
}

impl ModulatedSums {
    /// Of the structure that these are from.
    pub fn model(&self) -> &ModulatedModel {
        self.structure.model()
    }

    /// Of each reflection, with the waves, the window and the occupancy of `atom` in place of
    /// those of the atom with this number. That the symmetry allows them is not checked.
    pub fn of_atom(&self, number: usize, atom: &ModulatedAtom) -> Vec<ModulatedAmplitude> {
        let mut found = vec![ModulatedAmplitude::default(); self.rows.len()];
        let terms = &self.terms[number];
        let structure = &self.structure;
        let points: Vec<Vec<Point>> = match structure.section {
            Some(section) => (structure.members.iter())
                .map(|member| points(atom, &structure.section_nodes(section, atom, member)))
                .collect(),
            None => vec![points(atom, &every_term(atom, terms))],
        };
        for term in terms {
            let (mut nuclear, mut moment) = (Complex64::ZERO, [Complex64::ZERO; 3]);
            for point in &points[term.member] {
                let mut size = point.filling;
                if let Some(vibration) = &point.vibration {
                    let pairs = term.damping.iter().zip(vibration);
                    size *= pairs.map(|(by, u)| by * u).sum::<f64>().exp();
                }
                let turns = term.order * point.x4 + dot(term.q, point.shift);
                let full = size * Complex64::cis(TAU * turns);
                nuclear += full;
                if let Some(now) = point.moment {
                    (moment.iter_mut().zip(now)).for_each(|(all, m)| *all += m * full);
                }
            }
            let conjugates = (nuclear.conj(), moment.map(|m| m.conj()));
            for own in &term.uses {
                let target = &mut found[own.row];
                let (nuclear, moment) = match own.is_opposite {
                    true => conjugates,
                    false => (nuclear, moment),
                };
                (target.nuclear.iter_mut().zip(own.nuclear))
                    .for_each(|(all, by)| *all += by * nuclear);
                for (by, along) in own.moment.iter().flatten().zip(moment) {
                    add(&mut target.moment, along, by);
                }
            }
        }
        found
    }

    /// Of each reflection with the amplitudes that its atoms give it.
    pub fn intensities<'a>(
        &self,
        atoms: impl IntoIterator<Item = &'a [ModulatedAmplitude]>,
        out: &mut Vec<f64>,
    ) {
        let mut all = vec![ModulatedAmplitude::default(); self.rows.len()];
        for atom in atoms {
            for (all, own) in all.iter_mut().zip(atom) {
                (all.nuclear.iter_mut().zip(own.nuclear)).for_each(|(all, own)| *all += own);
                add(&mut all.moment, Complex64::ONE, &own.moment);
            }
        }
        let magneton = LENGTH_PER_MAGNETON * LENGTH_PER_MAGNETON;
        let is_magnetic = self.model().atoms.iter().any(|a| a.magnetism.is_some());
        out.clear();
        out.extend(self.rows.iter().zip(&all).map(|(row, own)| {
            let nuclear: f64 = own.nuclear.iter().map(|part| part.norm_sqr()).sum();
            let magnetic = match is_magnetic {
                true => {
                    let none = std::iter::empty();
                    perpendicular(&self.structure.cell, row.q, row.square, &own.moment, none).0
                }
                false => 0.0,
            };
            row.multiplicity * (nuclear + magneton * magnetic)
        }));
    }
}

struct Point {
    x4: f64,
    /// With the weight.
    filling: f64,
    shift: [f64; 3],
    vibration: Option<[f64; 6]>,
    moment: Option<[f64; 3]>,
}

fn points(atom: &ModulatedAtom, nodes: &[Node]) -> Vec<Point> {
    let is_widened = super::is_widened(atom);
    let point = |node: &Node| {
        let local = Local::new(atom, node);
        Point {
            x4: node.x4,
            filling: node.weight * local.filling.0,
            shift: local.shift.map(|u| u.0),
            vibration: is_widened.then(|| local.vibration.map(|u| u.0)),
            moment: (atom.magnetism.as_ref()).map(|_| local.moment.map(|m| m.0)),
        }
    };
    nodes.iter().map(point).collect()
}

/// Points that are enough for each of the terms.
fn every_term(atom: &ModulatedAtom, terms: &[Term]) -> Vec<Node> {
    fn largest<const N: usize>(of: impl Iterator<Item = [f64; N]>) -> [f64; N] {
        of.fold([0.0; N], |all, own| {
            std::array::from_fn(|i| all[i].max(own[i].abs()))
        })
    }
    let q = largest(terms.iter().map(|term| term.q));
    let damping = largest(terms.iter().map(|term| term.damping));
    let order = terms
        .iter()
        .map(|term| term.order.abs())
        .fold(0.0, f64::max);
    rule(atom, &Growth::new(atom, q, &damping), order as u32, DIGITS)
}
