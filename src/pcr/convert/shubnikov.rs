//! Magnetic space groups by their operators, centring and anti-centring vectors, Isy 2.

use crate::magnetic::Operation;

use super::Log;
use super::bns::{self, Element, Setting};
use super::magnetic::{Rotation, determinant};
use crate::pcr::model::{MagneticGroup, MomentSymmetry, Pcr, Phase, Symmetry};
use crate::pcr::text::{At, Issue, Number};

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
    let elements = match group.cen {
        Some(cen) => listed_elements(group, cen)?,
        None => of_symbol(&phase.space_group, group)?,
    };
    let has_centre = elements.iter().any(|(_, element)| bns::is_centre(element));
    let mut operators = Vec::new();
    let mut lines = Vec::new();
    for (line, (rotation, shift, sign)) in elements {
        let position: Vec<String> = (rotation.iter().zip(shift))
            .map(|([a, b, c], t)| format!("{a} {b} {c} {t:?}"))
            .collect();
        // An axial vector.
        let turn = sign * determinant(&rotation);
        let moment = (rotation.as_flattened().iter()).map(|v| (turn * v).to_string());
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
                line: group.cen.map_or(phase.space_group.line, |cen| cen.line),
                item: [count, 1, 0],
            },
            operators,
            moments: Some(MomentSymmetry::Matrices { count: 1, lines }),
        }),
        group: None,
        ..phase.clone()
    })
}

fn listed_elements(group: &MagneticGroup, cen: At<i32>) -> Result<Vec<(usize, Element)>, Issue> {
    let vector = |t: &At<[Number; 3]>| t.item.map(Number::get);
    let translations: Vec<([f64; 3], i32)> = std::iter::once(([0.0; 3], 1))
        .chain(group.centring.iter().map(|t| (vector(t), 1)))
        .chain(group.reversing.iter().map(|t| (vector(t), -1)))
        .collect();
    // With Cen 2 in this layout the program sums over all operators, unlike with SYMM and MSYM.
    let turns: &[i32] = if cen.item == 2 { &[1, -1] } else { &[1] };
    let mut elements = Vec::new();
    for text in &group.operators {
        let line = text.line;
        let refuse = || {
            let reason = format!("{:?} is not a number, x,y,z and 1 or -1", text.item);
            Issue::new(line, "symmetry operator", reason)
        };
        let (rotation, translation, sign) = read(&text.item).ok_or_else(refuse)?;
        for turn in turns {
            for (own, reverses) in &translations {
                let shift = std::array::from_fn(|i| f64::from(*turn) * translation[i] + own[i]);
                let rotation = rotation.map(|row| row.map(|v| turn * v));
                elements.push((line, (rotation, shift, sign * reverses)));
            }
        }
    }
    Ok(elements)
}

/// The group by its symbol and the line `Transform to standard: b,-c,-a-b;0,-3/4,0`.
fn of_symbol(symbol: &At<String>, group: &MagneticGroup) -> Result<Vec<(usize, Element)>, Issue> {
    let refuse = |line, reason: String| Issue::new(line, "magnetic space group", reason);
    let name = symbol.item.split_whitespace().take_while(|word| {
        !word.eq_ignore_ascii_case("number:") && !word.eq_ignore_ascii_case("number")
    });
    let name: String = name.collect();
    let elements = bns::elements(&name).ok_or_else(|| {
        let reason = format!(
            "{name} has no operators in the file and is not a symbol of Belov, Neronova and \
             Smirnova in the standard setting; for one of Opechowski and Guccione write theirs, \
             or the operators, both of which `braggfit magnetic-group` finds by the OG number"
        );
        refuse(symbol.line, reason)
    })?;
    let to_standard = group.settings.iter().find_map(|setting| {
        let (head, rest) = setting.item.split_once(':')?;
        let is_it = head.trim().eq_ignore_ascii_case("transform to standard");
        is_it.then_some((
            setting.line,
            rest.split('<').next().unwrap_or_default().trim(),
        ))
    });
    let Some((line, text)) = to_standard else {
        let reason = "neither its operators nor its \"Transform to standard\" are in the file";
        return Err(refuse(symbol.line, reason.to_owned()));
    };
    let setting = Setting::parse(text)
        .ok_or_else(|| refuse(line, format!("{text:?} is not axes and an origin")))?;
    let elements = (setting.of(&elements)).map_err(|reason| refuse(line, reason.to_owned()))?;
    Ok(elements.into_iter().map(|own| (symbol.line, own)).collect())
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
