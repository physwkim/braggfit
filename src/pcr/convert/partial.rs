//! Atoms under some of the operators alone, `In` and `Fin`.
//!
//! The program applies the first operator of its list and those from In + 1 to Fin, each together
//! with the centre and the translations of the lattice, and none with Fin below In; found from
//! runs. The phase gets the operators that take the images of every atom to each other; images
//! that these do not relate are atoms of their own, tied to the first.

use crate::engine::Lattice;
use phasesmith_crystallography::{SpaceGroup, SymmetryOperation, UnitCell};
use phasesmith_workflows::SiteCoordinateModel;

use super::layers::is_layer;
use super::links::{CELL, Links};
use super::magnetic::{Rotation, is_magnetic, translation};
use super::order::{numbered, numbered_about_a_centre_elsewhere, product};
use super::symmetry::{Own, closure, read, written};
use super::{
    COMPONENTS, INDICES, Log, Member, TOLERANCE, directions, exact, plain_name, settled, tensors,
};
use crate::pcr::model::{Atom, Beta, Coded, Param, Phase, Symmetry};
use crate::pcr::text::Number;

const TURN: Rotation = [[-1, 0, 0], [0, -1, 0], [0, 0, -1]];
const ITEM: &str = "In Fin";

/// An atom that is another one, moved by an operator.
struct Image {
    of: usize,
    at: usize,
    rotation: Rotation,
}

pub struct Partial {
    pub phase: Phase,
    pub own: Own,
    images: Vec<Image>,
    /// How many images are at the place of each atom.
    pub counts: Vec<f64>,
}

fn is_partial(phase: &Phase) -> bool {
    (phase.atoms.iter()).any(|atom| atom.numbers.item[..2].iter().all(|n| *n != 0))
}

/// The operators in the order of the program, without the translations of the lattice and those
/// that the inversion at the origin adds.
fn operators(phase: &Phase, group: &SpaceGroup) -> Result<Vec<SymmetryOperation>, String> {
    if let Some(user) = &phase.symmetry {
        return user.operators.iter().map(|text| read(&text.item)).collect();
    }
    let own: Vec<Rotation> = {
        let mut own = Vec::new();
        for operation in group.operations() {
            if !own.contains(&operation.rotation()) {
                own.push(operation.rotation());
            }
        }
        own
    };
    let is_elsewhere = own.contains(&TURN) && !has_centre(group);
    let order = if is_elsewhere {
        numbered_about_a_centre_elsewhere(&own)
    } else {
        numbered(&phase.space_group.item, &own, own.contains(&TURN))
    };
    let order = order.ok_or(
        "the order the program gives the operators of this symbol is not known; write them with \
         SYMM",
    )?;
    let find = |rotation: &Rotation| {
        let mut all = group.operations().iter();
        all.find(|o| o.rotation() == *rotation).copied()
    };
    let found: Option<Vec<_>> = order.iter().map(find).collect();
    found.ok_or_else(|| "an operator that the group does not have".into())
}

/// Whether the inversion at the origin is an operation of the group.
fn has_centre(group: &SpaceGroup) -> bool {
    let is_whole = |shift: f64| (shift - shift.round()).abs() < 1.0e-9;
    (group.operations().iter())
        .any(|o| o.rotation() == TURN && translation(o).into_iter().all(is_whole))
}

/// The phase with the images as atoms, if an atom has some of the operators only.
pub fn partial(member: &Member, group: &SpaceGroup, log: &mut Log) -> Option<Partial> {
    let phase = member.phase;
    if !is_partial(phase) {
        return None;
    }
    let first = phase.atoms.iter().find(|atom| atom.numbers.item[1] != 0)?;
    let line = first.numbers.line;
    match split(member, group) {
        Ok((partial, notes)) => {
            for (line, note) in notes {
                log.note(line, ITEM, note);
            }
            Some(partial)
        }
        Err(reason) => {
            let reason = format!("an atom under some of the symmetry operators only: {reason}");
            log.drop(line, ITEM, reason);
            None
        }
    }
}

type Notes = Vec<(usize, String)>;

fn split(member: &Member, group: &SpaceGroup) -> Result<(Partial, Notes), String> {
    let Member {
        phase,
        contribution,
        ..
    } = member;
    let is_plain =
        |atom: &Atom| atom.object.is_none() && atom.density.is_none() && atom.rigid.is_none();
    if phase.control.item.jbt != 0 || is_magnetic(phase) || phase.superspace.is_some() {
        return Err("only a nuclear phase of atoms (Jbt 0) can have it".into());
    }
    if !phase.atoms.iter().all(is_plain) {
        return Err("beside objects, densities or rigid bodies".into());
    }
    if phase.commands.iter().any(|c| is_layer(&c.item)) {
        return Err("beside a disorder of layers".into());
    }
    if !phase.restraints.is_empty() {
        return Err("beside restraints, whose operators may lead to an image".into());
    }
    let list = operators(phase, group)?;
    let is_centric = has_centre(group);
    let rotations: Vec<Rotation> = list.iter().map(|o| o.rotation()).collect();
    if rotations.first() != Some(&[[1, 0, 0], [0, 1, 0], [0, 0, 1]]) {
        return Err("a list of operators that does not start with x,y,z".into());
    }
    // The place in the list; the centre adds the opposite of each.
    let place = |rotation: &Rotation| {
        let opposite = rotation.map(|row| row.map(|v| -v));
        (rotations.iter()).position(|r| r == rotation || is_centric && *r == opposite)
    };
    let count = list.len();
    let mut notes = Vec::new();
    let mut applied: Vec<Vec<usize>> = Vec::new();
    for atom in &phase.atoms {
        let [first, last, _] = atom.numbers.item;
        applied.push(if first == 0 || last == 0 {
            (0..count).collect()
        } else {
            let range = [first, last].map(|n| usize::try_from(n).ok().filter(|n| *n <= count));
            let [Some(first), Some(last)] = range else {
                return Err(format!("{first} {last} of {count} operators"));
            };
            if last < first {
                let reason = format!(
                    "{}: no operator from {first} to {last}, so that the program gives it no \
                     intensity; its occupancy is written as 0",
                    atom.label
                );
                notes.push((atom.numbers.line, reason));
                Vec::new()
            } else {
                std::iter::once(0).chain(first..last).collect()
            }
        });
    }
    let lead = |by: usize, from: usize| {
        place(&product(&rotations[by], &rotations[from])).ok_or("operators that are no group")
    };
    let mut shared = Vec::new();
    for by in 0..count {
        let mut is_kept = true;
        for own in &applied {
            for &from in own {
                is_kept &= own.contains(&lead(by, from)?);
            }
        }
        if is_kept {
            shared.push(by);
        }
    }
    let is_whole = shared.len() == count;
    let by_direction = !contribution.anisotropic.is_empty()
        || contribution.size_model.item != 0
        || contribution.strain_model.item != 0;
    if !is_whole && by_direction {
        return Err("beside sizes, strains, shifts or a texture that depend on hkl".into());
    }

    let header = phase.symmetry.as_ref().map_or_else(
        || phase.control.at([0, if is_centric { 2 } else { 1 }, 0]),
        |user| user.header,
    );
    let user = Symmetry {
        operators: shared
            .iter()
            .map(|&i| header.at(written(list[i])))
            .collect(),
        header,
        moments: None,
    };
    let own = closure(&user, &phase.space_group.item, group).map_err(|issue| issue.reason)?;
    let own_group = &own.group;

    let mut made = (*phase).clone();
    let mut images = Vec::new();
    let mut counts = vec![1.0; phase.atoms.len()];
    let mut labels: Vec<String> = Vec::new();
    for atom in &phase.atoms {
        labels.push(plain_name(&atom.label, "atom", &labels));
    }
    for (i, own) in applied.iter().enumerate() {
        made.atoms[i].numbers.item[0] = 0;
        made.atoms[i].numbers.item[1] = 0;
        let Some(&first) = own.first() else {
            made.atoms[i].site.occ.item = Coded::default();
            continue;
        };
        let mut left = own.clone();
        let mut names = Vec::new();
        // The places under the shared operators, and the atom there.
        let mut places: Vec<(Vec<[f64; 3]>, usize)> = Vec::new();
        let is_still = !is_moved(&phase.atoms[i]);
        while let Some(&next) = left.first() {
            for &by in &shared {
                let reached = lead(by, next)?;
                left.retain(|at| *at != reached);
            }
            let operation = list[next];
            let xyz = image_of(place_of(&phase.atoms[i]).map(exact), &operation);
            let is_there = |sites: &Vec<[f64; 3]>| sites.iter().any(|at| is_same(*at, xyz));
            if let Some((_, at)) = places.iter().find(|(sites, _)| is_still && is_there(sites)) {
                counts[*at] += 1.0;
                continue;
            }
            let sites = own_group
                .expand_sites(&[xyz], TOLERANCE)
                .map_err(|error| error.to_string())?;
            let at = if next == first { i } else { made.atoms.len() };
            places.push((sites.fractional_xyz, at));
            if next == first {
                continue;
            }
            let mut atom = phase.atoms[i].clone();
            atom.numbers.item = made.atoms[i].numbers.item;
            atom.label = plain_name(&labels[i], "atom", &labels);
            move_atom(&mut atom, &operation).ok_or("a coordinate that is no number")?;
            labels.push(atom.label.clone());
            names.push(atom.label.clone());
            images.push(Image {
                of: i,
                at,
                rotation: operation.rotation(),
            });
            made.atoms.push(atom);
            counts.push(1.0);
        }
        if own.len() < count {
            let more = match names.is_empty() {
                true => String::new(),
                false => format!(
                    "; {} stand for the images that the operators all atoms share do not give, \
                     tied to {}",
                    names.join(", "),
                    labels[i]
                ),
            };
            let reason = format!(
                "{} is under {} of the {count} operators{more}",
                labels[i],
                own.len()
            );
            notes.push((phase.atoms[i].numbers.line, reason));
        }
    }
    if !is_whole {
        let reason = format!(
            "{}: the phase has {} of the {count} operators, those that all atoms share. The program \
             takes the listed reflection times its multiplicity under all operators; here the \
             reflections that differ are summed, those of the structure, so that the intensities \
             differ where an atom does not follow the other operators",
            member.name,
            shared.len()
        );
        notes.push((phase.control.line, reason));
    }
    made.symmetry = Some(user);
    let made = Partial {
        phase: made,
        own,
        images,
        counts,
    };
    Ok((made, notes))
}

/// Whether a codeword could take images that coincide apart.
fn is_moved(atom: &Atom) -> bool {
    let site = &atom.site;
    let beta = atom.beta.as_ref().map(tensor);
    (beta.into_iter().flatten())
        .chain([site.x, site.y, site.z])
        .any(|param| param.item.is_refined())
}

fn image_of(xyz: [f64; 3], operation: &SymmetryOperation) -> [f64; 3] {
    let (rotation, shift) = (operation.rotation(), translation(operation));
    std::array::from_fn(|i| {
        let moved: f64 = (0..3).map(|j| f64::from(rotation[i][j]) * xyz[j]).sum();
        rounded(moved + shift[i])
    })
}

fn is_same(one: [f64; 3], other: [f64; 3]) -> bool {
    let is_near = |(a, b): (f64, f64)| (a - b - (a - b).round()).abs() < TOLERANCE;
    one.into_iter().zip(other).all(is_near)
}

fn place_of(atom: &Atom) -> [f64; 3] {
    [atom.site.x, atom.site.y, atom.site.z].map(|p| p.item.value.get())
}

fn move_atom(atom: &mut Atom, operation: &SymmetryOperation) -> Option<()> {
    let xyz = image_of(place_of(atom), operation);
    let site = &mut atom.site;
    let rotation = operation.rotation();
    let place = |param: &mut Param, value: f64| {
        param.item = Coded {
            value: Number::new(value)?,
            code: Number::default(),
        };
        Some(())
    };
    let axes = [&mut site.x, &mut site.y, &mut site.z];
    for (param, value) in axes.into_iter().zip(xyz) {
        place(param, value)?;
    }
    for param in [&mut site.biso, &mut site.occ] {
        param.item.code = Number::default();
    }
    if let Some(beta) = &mut atom.beta {
        let turned = turned(rotation);
        let before = tensor(beta);
        let Beta {
            b11,
            b22,
            b33,
            b12,
            b13,
            b23,
        } = beta;
        for (row, param) in turned.iter().zip([b11, b22, b33, b23, b13, b12]) {
            place(
                param,
                (0..6).map(|k| row[k] * before[k].item.value.get()).sum(),
            )?;
        }
    }
    Some(())
}

/// Without the noise that a translation of a third leaves.
fn rounded(value: f64) -> f64 {
    (1.0e10 * value).round() / 1.0e10
}

/// In the order 11, 22, 33, 23, 13, 12.
fn tensor(beta: &Beta) -> [Param; 6] {
    [beta.b11, beta.b22, beta.b33, beta.b23, beta.b13, beta.b12]
}

/// β' = RβRᵀ, by components.
fn turned(rotation: Rotation) -> [[f64; 6]; 6] {
    INDICES.map(|(i, j)| {
        INDICES.map(|(k, l)| {
            let mut share = rotation[i][k] * rotation[j][l];
            if k != l {
                share += rotation[i][l] * rotation[j][k];
            }
            f64::from(share)
        })
    })
}

/// The formula of a value that is a sum of others.
fn sum_of(value: f64, sources: &[(f64, String, f64)]) -> String {
    let start = value
        - sources
            .iter()
            .map(|(share, _, now)| share * now)
            .sum::<f64>();
    let mut text = format!("{:?}", rounded(start));
    for (share, name, _) in sources {
        text.push_str(&format!(" + {share:?} * {{{name}}}"));
    }
    text
}

impl Partial {
    /// Let the images follow their first atoms. `labels` are those the project has.
    pub fn tie(
        &self,
        name: &str,
        labels: &[String],
        cell: UnitCell,
        links: &mut Links,
    ) -> Option<()> {
        let group = &self.own.group;
        let reciprocal = cell.geometry().ok()?.reciprocal_metric;
        // From β to the U of the engine.
        let per_beta: [f64; 6] = INDICES.map(|(i, j)| {
            1.0 / (2.0
                * std::f64::consts::PI.powi(2)
                * (reciprocal[i][i] * reciprocal[j][j]).sqrt())
        });
        for image in &self.images {
            let [first, own] = [image.of, image.at].map(|i| &self.phase.atoms[i]);
            let [from, to] = [image.of, image.at].map(|i| format!("{name}/{}", labels[i]));
            let [start, end] = [first, own].map(|a| settled(group, place_of(a)));
            let free = |xyz: [f64; 3]| {
                let model = SiteCoordinateModel::new(group, xyz, TOLERANCE).ok()?;
                Some(directions::<3>(model.basis()))
            };
            let axes = ["x", "y", "z"];
            let sources = free(start)?;
            for (axis, _) in free(end)? {
                let mut shares = Vec::new();
                for (pivot, direction) in &sources {
                    let row = image.rotation[axis];
                    let share: f64 = (0..3).map(|j| f64::from(row[j]) * direction[j]).sum();
                    if share != 0.0 {
                        shares.push((share, format!("{from}/{}", axes[*pivot]), start[*pivot]));
                    }
                }
                let name = format!("{to}/{}", axes[axis]);
                follow(links, &name, end[axis], &shares);
                links.set(name, end[axis]);
            }

            let sites = |xyz: [f64; 3]| {
                let sites = group.expand_sites(&[xyz], TOLERANCE).ok()?;
                Some(sites.fractional_xyz.len() as f64)
            };
            let share = sites(start)? / sites(end)? * self.counts[image.at] / self.counts[image.of];
            follow(
                links,
                &format!("{to}/occ"),
                0.0,
                &[(share, format!("{from}/occ"), 0.0)],
            );
            let (Some(before), Some(after)) = (&first.beta, &own.beta) else {
                follow(
                    links,
                    &format!("{to}/uiso"),
                    0.0,
                    &[(1.0, format!("{from}/uiso"), 0.0)],
                );
                continue;
            };
            let rows = turned(image.rotation);
            let [before, after] = [before, after].map(|beta| {
                let values = tensor(beta).map(|p| p.item.value.get());
                std::array::from_fn::<f64, 6, _>(|k| values[k] * per_beta[k])
            });
            let sources = tensors(group, start);
            for (k, _) in tensors(group, end) {
                let mut shares = Vec::new();
                for (pivot, direction) in &sources {
                    let moved: f64 = (0..6).map(|m| rows[k][m] * direction[m]).sum();
                    let share = moved * per_beta[k] / per_beta[*pivot];
                    if share.abs() > 1.0e-12 {
                        let source = format!("{from}/{}", COMPONENTS[*pivot]);
                        shares.push((share, source, before[*pivot]));
                    }
                }
                let name = format!("{to}/{}", COMPONENTS[k]);
                follow(links, &name, after[k], &shares);
                links.set(name, after[k]);
            }
        }
        Some(())
    }
}

fn follow(links: &mut Links, name: &str, value: f64, sources: &[(f64, String, f64)]) {
    if sources.is_empty() {
        return;
    }
    let names: Vec<&str> = sources.iter().map(|(_, name, _)| name.as_str()).collect();
    links.compute(name, &sum_of(value, sources), &names);
}

/// The edges and angles that only the operators left out hold equal stay equal.
pub fn hold_cell(
    whole: &Lattice,
    group: &SpaceGroup,
    cell: UnitCell,
    owner: &str,
    links: &mut Links,
) {
    let plain = |lattice: &Lattice| -> Vec<String> {
        let names = lattice.parameter_names().iter();
        let bare = |n: &str| {
            n.trim_end_matches("_angstrom")
                .trim_end_matches("_deg")
                .to_owned()
        };
        names.map(|n| bare(n)).collect()
    };
    let jacobian = whole
        .values_from_cell(cell)
        .and_then(|values| whole.cell_jacobian(&values));
    let (Ok(own), Ok(jacobian)) = (Lattice::new(group.clone(), cell), jacobian) else {
        return;
    };
    let given = plain(whole);
    let sizes = [
        cell.a_angstrom,
        cell.b_angstrom,
        cell.c_angstrom,
        cell.alpha_deg,
        cell.beta_deg,
        cell.gamma_deg,
    ];
    for name in plain(&own).iter().filter(|name| !given.contains(name)) {
        let Some(row) = CELL.iter().position(|of| of == name) else {
            continue;
        };
        let name = format!("{owner}/{name}");
        let shares = &jacobian[row * given.len()..][..given.len()];
        for (share, source) in shares.iter().zip(&given).filter(|(s, _)| **s != 0.0) {
            let source = format!("{owner}/{source}");
            follow(links, &name, 0.0, &[(*share, source, 0.0)]);
            links.set(name.clone(), sizes[row]);
        }
    }
}
