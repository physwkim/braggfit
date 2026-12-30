//! One stack of layers as a structure of its own, without symmetry.

use std::fmt::Write as _;

use phasesmith_crystallography::SpaceGroup;
use phasesmith_io::{space_group_by_symbol, space_group_from_hall_symbol};

use super::{Average, StackCount, Stacked};
use crate::engine::displacement::{INDICES, matrix, reciprocal_lengths};
use crate::engine::faults::{Atom, Count, Stacking, Thermal};
use crate::engine::model::unit_cell;
use crate::engine::pattern::Model;
use crate::engine::{EngineError, Params, Phase, unsupported};

const MOST_ATOMS: usize = 20_000;
/// Å, below which the layers do not go up.
const LEAST_HEIGHT: f64 = 0.1;

/// How the layers of a structure follow each other.
#[derive(Clone, Debug, PartialEq)]
pub enum StackOrder {
    /// One stack in the order of the phase, which has to be given there. The third axis is normal
    /// to the layers and leaves the room of one layer between the stack and its next image.
    OfThePhase,
    /// The same with these transitions, by number from 1.
    Once(Vec<usize>),
    /// These transitions again and again, the last of them back to the first layer. The third axis
    /// is their sum, less whole a and b.
    Repeated(Vec<usize>),
}

impl Stacked {
    /// Cell and space group of the average, with `cell` that of a layer.
    pub fn average_crystal(
        &self,
        cell: [f64; 6],
    ) -> Result<Option<([f64; 6], SpaceGroup)>, String> {
        let Some(average) = &self.average else {
            return Ok(None);
        };
        let (cell, group) = match average {
            Average::Cell { cell, group } => (*cell, group),
            Average::Cycle { cycle, group } => (self.repeated(cell, cycle)?.0, group),
        };
        unit_cell(cell).geometry().map_err(|e| e.to_string())?;
        let known = space_group_by_symbol(group).map(|own| own.space_group);
        let known = known.or_else(|_| space_group_from_hall_symbol(group));
        let known = known.map_err(|_| format!("average: {group} is no space group"))?;
        Ok(Some((cell, known)))
    }

    /// The cell of layers that follow each other by `transitions` again and again, and its third
    /// axis in the edges of `cell`, which is that of a layer.
    pub fn repeated(
        &self,
        cell: [f64; 6],
        transitions: &[usize],
    ) -> Result<([f64; 6], [f64; 3]), String> {
        let own = Self {
            count: StackCount::Transitions(transitions.to_vec()),
            ..self.clone()
        };
        own.order()?;
        let of = |number: usize| &self.transitions[number - 1];
        let ends = (transitions.first(), transitions.last());
        if let (Some(&first), Some(&last)) = ends
            && of(first).from != of(last).to
        {
            return Err(format!(
                "an order that repeats ends where it began: transition {last} leads to {} and not \
                 to {}",
                of(last).to,
                of(first).from
            ));
        }
        let mut axis = [0.0; 3];
        for &number in transitions {
            (axis.iter_mut().zip(of(number).shift)).for_each(|(sum, own)| *sum += own);
        }
        axis[..2].iter_mut().for_each(|own| *own -= own.round());
        Ok((spanned(cell, axis)?, axis))
    }
}

/// a and b of `cell` with another third axis, given in its edges.
fn spanned(cell: [f64; 6], axis: [f64; 3]) -> Result<[f64; 6], String> {
    let geometry = unit_cell(cell).geometry().map_err(|e| e.to_string())?;
    let metric = geometry.direct_metric;
    let along: [f64; 3] = std::array::from_fn(|i| (0..3).map(|j| metric[i][j] * axis[j]).sum());
    let length = (0..3).map(|i| axis[i] * along[i]).sum::<f64>().sqrt();
    let angle = |i: usize| (along[i] / (cell[i] * length)).clamp(-1.0, 1.0);
    let degrees = |i: usize| angle(i).acos().to_degrees();
    if axis[2] / geometry.reciprocal_metric[2][2].sqrt() < LEAST_HEIGHT {
        return Err("the layers of this order do not go up".into());
    }
    Ok([cell[0], cell[1], length, degrees(1), degrees(0), cell[5]])
}

impl Model<'_> {
    pub(crate) fn stack_structure(
        &self,
        phase: &str,
        params: &Params,
        order: &StackOrder,
    ) -> Result<Phase, EngineError> {
        let refuse = |why: String| unsupported(format!("{phase}: {why}"));
        let (p, mut own) = self.stack_of(phase, params)?;
        if let StackOrder::Once(steps) | StackOrder::Repeated(steps) = order {
            own.count = StackCount::Transitions(steps.clone());
        }
        let cell = self.cell(p, params)?;
        let repeated = match order {
            StackOrder::Repeated(steps) => Some(own.repeated(cell, steps).map_err(refuse)?),
            _ => None,
        };
        own.order().map_err(refuse)?;
        let (stacking, labels) = self.stack_content(p, &own, params)?;
        let text = text(&stacking, &labels, repeated).map_err(refuse)?;
        Phase::from_cif_text(phase, text.into())
    }
}

/// A CIF of the stack. `labels` has label and element of the atoms of the contents.
fn text(
    stacking: &Stacking,
    labels: &[Vec<[String; 2]>],
    repeated: Option<([f64; 6], [f64; 3])>,
) -> Result<String, String> {
    let Count::Given(first, steps) = &stacking.count else {
        return Err(
            "the phase has no given order of layers: draw one, or say which transitions repeat"
                .into(),
        );
    };
    let cell = stacking.cell;
    let steps = match repeated {
        Some(_) => &steps[..steps.len() - 1],
        None => steps,
    };
    let mut layers = vec![(stacking.layers[*first], [0.0; 3])];
    let mut origin = [0.0; 3];
    for &t in steps {
        let own = &stacking.transitions[t];
        (origin.iter_mut().zip(own.shift)).for_each(|(sum, own)| *sum += own);
        layers.push((stacking.layers[own.to], origin));
    }
    let count: usize = (layers.iter())
        .map(|(content, _)| stacking.contents[*content].len())
        .sum();
    if count > MOST_ATOMS {
        return Err(format!(
            "{count} atoms: a structure is written with at most {MOST_ATOMS}"
        ));
    }
    let geometry = unit_cell(cell).geometry().map_err(|e| e.to_string())?;
    let (now, axis, up) = match repeated {
        Some((now, axis)) => (now, axis, 0.0),
        None => {
            let heights = layers.iter().flat_map(|(content, origin)| {
                let atoms = stacking.contents[*content].iter();
                atoms.map(|atom| atom.xyz[2] + origin[2])
            });
            let (low, high) = heights.fold((f64::INFINITY, f64::NEG_INFINITY), |(low, high), z| {
                (low.min(z), high.max(z))
            });
            let mean = match steps.len() {
                0 => 1.0,
                many => origin[2] / many as f64,
            };
            let room = (origin[2] + mean).max(high - low + 0.5 * mean);
            let normal = geometry.reciprocal_metric[2];
            let axis = normal.map(|own| room * own / normal[2]);
            (spanned(cell, axis)?, axis, 0.5 * (room - low - high))
        }
    };
    let next = unit_cell(now).geometry().map_err(|e| e.to_string())?;
    let (old, new) = (reciprocal_lengths(&geometry), reciprocal_lengths(&next));
    let turned = |v: [f64; 3]| {
        let z = v[2] / axis[2];
        [v[0] - axis[0] * z, v[1] - axis[1] * z, z]
    };
    let tensor = |own: [f64; 6]| {
        let own = matrix(own);
        let rows: [[f64; 3]; 3] =
            std::array::from_fn(|i| turned(std::array::from_fn(|j| own[i][j] * old[i] * old[j])));
        let both: [[f64; 3]; 3] =
            std::array::from_fn(|j| turned(std::array::from_fn(|i| rows[i][j])));
        INDICES.map(|(i, j)| both[j][i] / (new[i] * new[j]))
    };

    let mut text = String::from("data_stack\n");
    let names = ["length_a", "length_b", "length_c", "angle_alpha"];
    let names = names.into_iter().chain(["angle_beta", "angle_gamma"]);
    for (name, value) in names.zip(now) {
        let _ = writeln!(text, "_cell_{name} {value:.10}");
    }
    text.push_str(
        "_space_group_name_H-M_alt 'P 1'\nloop_\n_space_group_symop_operation_xyz\n'x,y,z'\nloop_\n",
    );
    for name in [
        "label",
        "type_symbol",
        "fract_x",
        "fract_y",
        "fract_z",
        "occupancy",
        "U_iso_or_equiv",
    ] {
        let _ = writeln!(text, "_atom_site_{name}");
    }
    let mut tensors = String::new();
    let mut numbers = std::collections::BTreeMap::new();
    for (content, origin) in layers {
        for (
            Atom {
                xyz,
                occupancy,
                thermal,
            },
            [label, element],
        ) in stacking.contents[content].iter().zip(&labels[content])
        {
            let number = numbers.entry(label).or_insert(0);
            *number += 1;
            let mut place: [f64; 3] = std::array::from_fn(|i| xyz[i] + origin[i]);
            place[2] += up;
            let place = turned(place).map(|x| x.rem_euclid(1.0));
            let u = match *thermal {
                Thermal::Isotropic(u) => format!("{u:.8}"),
                Thermal::Anisotropic(own) => {
                    let _ = write!(tensors, "{label}_{number}");
                    for u in tensor(own) {
                        let _ = write!(tensors, " {u:.8}");
                    }
                    tensors.push('\n');
                    "?".into()
                }
            };
            let [x, y, z] = place;
            let _ = writeln!(
                text,
                "{label}_{number} {element} {x:.10} {y:.10} {z:.10} {occupancy:.8} {u}"
            );
        }
    }
    if !tensors.is_empty() {
        text.push_str("loop_\n_atom_site_aniso_label\n");
        for name in ["11", "22", "33", "23", "13", "12"] {
            let _ = writeln!(text, "_atom_site_aniso_U_{name}");
        }
        text.push_str(&tensors);
    }
    Ok(text)
}
