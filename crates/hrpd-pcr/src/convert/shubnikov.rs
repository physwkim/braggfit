//! Magnetic space groups by their operators, centring and anti-centring vectors, Isy 2.

use hrpd_magnetic::Operation;

use super::Log;
use super::magnetic::{Rotation, determinant};
use crate::model::{MagneticGroup, MomentSymmetry, Pcr, Phase, Symmetry};
use crate::text::{At, Issue, Number};

/// The file with such groups written as SYMM and MSYM, or none without them.
pub fn listed(pcr: &Pcr, log: &mut Log) -> Option<Pcr> {
    let mut changed = None;
    for (i, phase) in pcr.phases.iter().enumerate() {
        let Some(group) = &phase.group else {
            continue;
        };
        match as_operators(phase, group) {
            Ok(listed) => changed.get_or_insert_with(|| pcr.clone()).phases[i] = listed,
            Err(issue) => log.fatal(issue.line, &issue.item, issue.reason),
        }
    }
    changed
}

fn as_operators(phase: &Phase, group: &MagneticGroup) -> Result<Phase, Issue> {
    let none = At {
        line: group.cen.line,
        item: [Number::default(); 3],
    };
    let translations: Vec<(&At<[Number; 3]>, i32)> = std::iter::once((&none, 1))
        .chain(group.centring.iter().map(|t| (t, 1)))
        .chain(group.reversing.iter().map(|t| (t, -1)))
        .collect();
    // With Cen 2 in this layout the program sums over all operators, unlike with SYMM and MSYM.
    let turns: &[i32] = if group.cen.item == 2 { &[1, -1] } else { &[1] };
    let mut operators = Vec::new();
    let mut lines = Vec::new();
    let mut has_centre = group.cen.item == 2;
    for text in &group.operators {
        let line = text.line;
        let refuse = || {
            let reason = format!("{:?} is not a number, x,y,z and 1 or -1", text.item);
            Issue::new(line, "symmetry operator", reason)
        };
        let (rotation, translation, sign) = read(&text.item).ok_or_else(refuse)?;
        has_centre |= rotation == [[-1, 0, 0], [0, -1, 0], [0, 0, -1]];
        let turned = turns
            .iter()
            .flat_map(|t| translations.iter().map(move |own| (*t, own)));
        for (inverts, (own, reverses)) in turned {
            let shift: [f64; 3] =
                std::array::from_fn(|i| f64::from(inverts) * translation[i] + own.item[i].get());
            let position: Vec<String> = (rotation.iter().zip(shift))
                .map(|(row, t)| {
                    let [a, b, c] = row.map(|v| inverts * v);
                    format!("{a} {b} {c} {t:?}")
                })
                .collect();
            // An axial vector.
            let turn = sign * reverses * determinant(&rotation);
            let moment = rotation
                .as_flattened()
                .iter()
                .map(|v| (turn * v).to_string());
            let moment: Vec<String> = moment.collect();
            operators.push(At {
                line,
                item: position.join(" "),
            });
            lines.push(vec![At {
                line,
                item: format!("{} 0", moment.join(" ")),
            }]);
        }
    }
    let count = i32::try_from(operators.len()).unwrap_or(i32::MAX);
    // The lattice of the symbol is that of the standard setting.
    let symbol = if has_centre { "P -1" } else { "P 1" };
    Ok(Phase {
        space_group: At {
            line: phase.space_group.line,
            item: symbol.to_owned(),
        },
        symmetry: Some(Symmetry {
            header: At {
                line: group.cen.line,
                item: [count, 1, 0],
            },
            operators,
            moments: Some(MomentSymmetry::Matrices { count: 1, lines }),
        }),
        group: None,
        ..phase.clone()
    })
}

/// `2 -x,y+1/2,-z,-1`: a number of its own, the operator, and −1 with time reversal.
fn read(text: &str) -> Option<(Rotation, [f64; 3], i32)> {
    let (number, rest) = text.trim().split_once(char::is_whitespace)?;
    number.parse::<u32>().ok()?;
    let (position, sign) = rest.trim().rsplit_once(',')?;
    let sign = match sign.trim() {
        "1" | "+1" => 1,
        "-1" => -1,
        _ => return None,
    };
    let operation = Operation::parse(position).ok()?;
    Some((operation.rotation, operation.translation, sign))
}
