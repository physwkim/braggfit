//! Moments under operators whose group has no cell in the engine, an axis along a + c for example:
//! an atom of its own for each operator, in a group of the translations and the inversion.

use phasesmith_crystallography::UnitCell;
use phasesmith_workflows::{LatticeError, LatticeParameterization};

use super::links::Links;
use super::magnetic::{is_magnetic, is_nuclear, position};
use super::symmetry::{centred_triclinic, closure, shub};
use super::{Log, space_group, without_rounding};
use crate::model::{Beta, Coded, MomentSymmetry, Param, Pcr, Phase, Symmetry};
use crate::text::{At, Number};

/// The file with such phases written that way, or none without them.
pub fn apart(pcr: &Pcr, log: &mut Log) -> Option<Pcr> {
    let links = Links::new(pcr.control.item.aut != 0, pcr.refined.item);
    let mut changed = None;
    for (i, phase) in pcr.phases.iter().enumerate() {
        let (true, false, Some(symmetry)) =
            (is_magnetic(phase), is_nuclear(phase), &phase.symmetry)
        else {
            continue;
        };
        if !has_no_cell(phase, symmetry) {
            continue;
        }
        if let Some(split) = split(phase, symmetry, &links, log) {
            let reason = "each image of an atom is an atom of its own, as the engine has no rule \
                          for the cell of the group of these operators";
            log.note(symmetry.header.line, "Nsym", reason);
            changed.get_or_insert_with(|| pcr.clone()).phases[i] = split;
        }
    }
    changed
}

fn has_no_cell(phase: &Phase, symmetry: &Symmetry) -> bool {
    let symbol = &phase.space_group.item;
    let own = || centred_triclinic(symbol).map(|(_, own)| own.group);
    let of_symbol = space_group(symbol)
        .map(|info| info.space_group)
        .or_else(own);
    let closed = of_symbol.and_then(|group| closure(symmetry, symbol, &group).ok());
    let contribution = phase.contributions.iter().flatten().next();
    let (Some(closed), Some(contribution)) = (closed, contribution) else {
        return false;
    };
    let values = contribution.cell.values();
    let [a, b, c, alpha, beta, gamma] = std::array::from_fn(|i| values[i].item.value.get());
    let cell = without_rounding(UnitCell {
        a_angstrom: a,
        b_angstrom: b,
        c_angstrom: c,
        alpha_deg: alpha,
        beta_deg: beta,
        gamma_deg: gamma,
    });
    matches!(
        LatticeParameterization::new(closed.group, cell),
        Err(LatticeError::UnsupportedSetting)
    )
}

/// The matrices of all operators become those that the atoms choose from, so that R and I and
/// their codewords stay as they are.
fn split(phase: &Phase, symmetry: &Symmetry, links: &Links, log: &mut Log) -> Option<Phase> {
    let line = symmetry.header.line;
    let Some(MomentSymmetry::Matrices { lines, .. }) = &symmetry.moments else {
        let reason = "basis functions under operators of whose group the engine knows no cell";
        log.fatal(line, "Isy", reason);
        return None;
    };
    let mut matrices = Vec::new();
    let mut atoms = Vec::new();
    for (operator, own) in symmetry.operators.iter().zip(lines) {
        let (rotation, translation) = position(&operator.item)?;
        let before = i32::try_from(matrices.len()).ok()?;
        match shub(&operator.item) {
            Some([_, moment]) => matrices.push(At {
                line: operator.line,
                item: moment.to_owned(),
            }),
            None => matrices.extend(own.iter().cloned()),
        }
        for atom in &phase.atoms {
            if atom.rigid.is_some() {
                let reason = "in a rigid body where the engine knows no cell for the group of the \
                              operators";
                log.fatal(atom.numbers.line, "Atom", reason);
                return None;
            }
            let mut image = atom.clone();
            let from = [atom.site.x, atom.site.y, atom.site.z];
            let to = std::array::from_fn(|i| {
                let terms = from.into_iter().zip(rotation[i]);
                sum(terms.collect(), translation[i], links, log)
            });
            [image.site.x, image.site.y, image.site.z] = to;
            if let Some(beta) = &mut image.beta {
                let of = *beta;
                let from = [
                    [of.b11, of.b12, of.b13],
                    [of.b12, of.b22, of.b23],
                    [of.b13, of.b23, of.b33],
                ];
                let mut turned = |i: usize, j: usize| {
                    let mut terms: Vec<(Param, i32)> = Vec::new();
                    for (k, row) in from.iter().enumerate() {
                        for (l, param) in row.iter().enumerate().skip(k) {
                            let [a, b] = [rotation[i], rotation[j]];
                            let both = a[k] * b[l] + if k == l { 0 } else { a[l] * b[k] };
                            terms.push((*param, both));
                        }
                    }
                    sum(terms, 0.0, links, log)
                };
                *beta = Beta {
                    b11: turned(0, 0),
                    b22: turned(1, 1),
                    b33: turned(2, 2),
                    b12: turned(0, 1),
                    b13: turned(0, 2),
                    b23: turned(1, 2),
                };
            }
            if let Some(moment) = &mut image.moment {
                let [mag, _] = &mut moment.numbers.item;
                *mag = before + (*mag).max(1);
            }
            atoms.push(image);
        }
    }
    let identity = At {
        line,
        item: "SYMM x,y,z".to_owned(),
    };
    let [_, cen, laue] = symmetry.header.item;
    Some(Phase {
        symmetry: Some(Symmetry {
            header: At {
                line,
                item: [1, cen, laue],
            },
            operators: vec![identity],
            moments: Some(MomentSymmetry::Matrices {
                count: i32::try_from(matrices.len()).ok()?,
                lines: vec![matrices],
            }),
        }),
        atoms,
        ..phase.clone()
    })
}

fn sum(mut terms: Vec<(Param, i32)>, shift: f64, links: &Links, log: &mut Log) -> Param {
    let line = terms[0].0.line;
    terms.retain(|(_, factor)| *factor != 0);
    let value: f64 = (terms.iter())
        .map(|(x, factor)| f64::from(*factor) * x.item.value.get())
        .sum();
    terms.retain(|(x, _)| links.is_coded(*x));
    let code = match terms[..] {
        [] => 0.0,
        [(x, 1)] => x.item.code.get(),
        [(x, -1)] => -x.item.code.get(),
        _ => {
            let reason = "an operator adds refined values of an atom, and the engine knows no cell \
                          for its group; that of the image stays as it is";
            log.drop(line, "codeword", reason);
            0.0
        }
    };
    let number = |v: f64| Number::new(v).unwrap_or_default();
    At {
        line,
        item: Coded {
            value: number(value + shift),
            code: number(code),
        },
    }
}
