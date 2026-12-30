//! Soft constraints of distances and angles.

use phasesmith_crystallography::SpaceGroup;

use super::{Log, Setting, Structure};
use crate::pcr::model::{Phase, Temperature};
use crate::pcr::text::{At, split};

/// The manual's numbering of rotations, from 1: 24 on orthogonal axes, then 12 on hexagonal ones.
const ROTATIONS: [[&str; 3]; 36] = [
    ["x", "y", "z"],
    ["-x", "-y", "z"],
    ["-x", "y", "-z"],
    ["x", "-y", "-z"],
    ["z", "x", "y"],
    ["z", "-x", "-y"],
    ["-z", "-x", "y"],
    ["-z", "x", "-y"],
    ["y", "z", "x"],
    ["-y", "z", "-x"],
    ["y", "-z", "-x"],
    ["-y", "-z", "x"],
    ["y", "x", "-z"],
    ["-y", "-x", "-z"],
    ["y", "-x", "z"],
    ["-y", "x", "z"],
    ["x", "z", "-y"],
    ["-x", "z", "y"],
    ["-x", "-z", "-y"],
    ["x", "-z", "y"],
    ["z", "y", "-x"],
    ["z", "-y", "x"],
    ["-z", "y", "x"],
    ["-z", "-y", "-x"],
    ["x", "y", "z"],
    ["-y", "x-y", "z"],
    ["-x+y", "-x", "z"],
    ["-x", "-y", "z"],
    ["y", "-x+y", "z"],
    ["x-y", "x", "z"],
    ["y", "x", "-z"],
    ["x-y", "-y", "-z"],
    ["-x", "-x+y", "-z"],
    ["-y", "-x", "-z"],
    ["-x+y", "y", "-z"],
    ["x", "x-y", "-z"],
];

/// The columns of an expression in x, y, z.
fn row(expression: &str) -> [i32; 3] {
    let mut row = [0; 3];
    let mut sign = 1;
    for c in expression.chars() {
        match c {
            '-' => sign = -1,
            '+' => sign = 1,
            axis => row[usize::from(axis as u8 - b'x')] = sign,
        }
    }
    row
}

/// The operation of number `turn`, negative after an inversion, and the translation behind it.
fn image(turn: f64, translation: [f64; 3], group: &SpaceGroup) -> Result<String, String> {
    let number = turn.abs();
    let known = number.fract() == 0.0 && (1.0..=36.0).contains(&number);
    if !known {
        return Err(format!("{turn} is not a number of the manual's rotations"));
    }
    if translation.iter().any(|v| v.abs() >= 1000.0) {
        return Err("a translation of 1000 cells or more".into());
    }
    let axes = ROTATIONS[number as usize - 1];
    let sign = if turn < 0.0 { -1 } else { 1 };
    let rotation = axes.map(|axis| row(axis).map(|v| sign * v));
    let exact = translation.map(|v| (24.0 * v).round() / 24.0);
    let is_same = |own: &phasesmith_crystallography::SymmetryOperation| {
        let within = own.translation();
        own.rotation() == rotation
            && (0..3).all(|i| {
                let apart = exact[i] - within[i].as_f64();
                (apart - apart.round()).abs() < 1.0e-6
            })
    };
    let near = (0..3).all(|i| (exact[i] - translation[i]).abs() < 1.0e-3);
    let parts: Vec<String> = (0..3)
        .map(|i| {
            let axis = rotation[i].iter().zip(["x", "y", "z"]);
            let text: String = axis
                .filter(|(factor, _)| **factor != 0)
                .map(|(factor, name)| format!("{}{name}", if *factor < 0 { "-" } else { "+" }))
                .collect();
            let twenty_fourths = (24.0 * exact[i]).round() as i64;
            let text = text.trim_start_matches('+');
            let parts = [1, 2, 3, 4, 6, 8, 12, 24];
            let below = parts.into_iter().find(|p| twenty_fourths * p % 24 == 0);
            let below = below.unwrap_or(24);
            match (twenty_fourths * below / 24, below) {
                (0, _) => text.to_owned(),
                (above, 1) => format!("{text}{above:+}"),
                (above, _) => format!("{text}{above:+}/{below}"),
            }
        })
        .collect();
    let text = parts.join(",");
    if near && group.operations().iter().any(is_same) {
        Ok(text)
    } else {
        Err(format!("{text} is not an operation of the space group"))
    }
}

/// `[[restraint]]` for each that a project can hold.
pub fn restraints(
    phase: &Phase,
    name: &str,
    group: &SpaceGroup,
    structure: &Structure,
    log: &mut Log,
) -> Vec<String> {
    let distances = usize::try_from(phase.control.item.dis).unwrap_or(0);
    let mut tables = Vec::new();
    for (i, restraint) in phase.restraints.iter().enumerate() {
        match restraint_of(restraint, i < distances, phase, group, structure) {
            Ok(body) => tables.push(format!("\n[[restraint]]\nphase = \"{name}\"\n{body}\n")),
            Err(reason) => log.drop(restraint.line, "restraint", reason),
        }
    }
    tables
}

/// `[[restraint]]` for the size of each moment that is the same in every cell.
pub fn restraints_of_moments(
    setting: &Setting,
    phase: &Phase,
    name: &str,
    structure: &Structure,
    log: &mut Log,
) -> Vec<String> {
    let mut tables = Vec::new();
    for restraint in &phase.sizes {
        let words: Vec<&str> = restraint.item.split_whitespace().collect();
        let when = words.iter().find_map(|word| Temperature::parse(word));
        const WHAT: &str = "restraint of a moment";
        if !setting.acts(when, restraint.line, WHAT, log) {
            continue;
        }
        if phase.superspace.is_some() {
            let reason = "is read and not used by the program in a superspace phase, and left out \
                          here; `moment` in [[restraint]] of the project holds the root of the \
                          mean square over the wave";
            log.note(restraint.line, WHAT, reason);
            continue;
        }
        match restraint_of_moment(&words, phase, structure) {
            Ok(body) => tables.push(format!("\n[[restraint]]\nphase = \"{name}\"\n{body}\n")),
            Err(reason) => log.drop(restraint.line, WHAT, reason),
        }
    }
    tables
}

fn restraint_of_moment(
    words: &[&str],
    phase: &Phase,
    structure: &Structure,
) -> Result<String, String> {
    let numbers = words.get(1..).map(split).unwrap_or_default();
    let numbers = numbers.iter().map_while(|word| word.parse().ok());
    let numbers: Vec<f64> = numbers.take(2).collect();
    let [target, sigma] = numbers[..] else {
        let text = words.join(" ");
        return Err(format!("{text:?} is not an atom, a moment and its sigma"));
    };
    if target < 0.0 || sigma <= 0.0 {
        return Err(format!("{target} ± {sigma} restrains nothing"));
    }
    let label = words[0];
    // The manual has the first two letters of the label; the program compares all of it.
    let found = phase.atoms.iter().position(|atom| atom.label == label);
    let index = found.ok_or_else(|| format!("no atom is called {label}"))?;
    let held = structure.sizes.get(index).copied();
    let held = held.unwrap_or(Err("has a moment whose size changes from cell to cell"));
    let held = held.map_err(|reason| format!("{label} {reason}"))?;
    let label = &structure.labels[index];
    let [target, sigma] = [target, sigma].map(|v| v * held.size);
    let of = match held.wave {
        None => format!("moment = {label:?}"),
        Some(wave) => format!("real_part = {label:?}\nwave = {wave}"),
    };
    Ok(format!("{of}\ntarget = {target:?}\nsigma = {sigma:?}"))
}

fn restraint_of(
    given: &At<String>,
    is_distance: bool,
    phase: &Phase,
    group: &SpaceGroup,
    structure: &Structure,
) -> Result<String, String> {
    let count = if is_distance { 2 } else { 3 };
    let words: Vec<&str> = given.item.split_whitespace().collect();
    let labels = words
        .get(..count)
        .ok_or_else(|| format!("{:?} does not name {count} atoms", given.item))?
        .iter()
        .map(|word| {
            let mut atoms = phase.atoms.iter().zip(&structure.labels);
            let found = atoms.find(|(atom, _)| atom.label.eq_ignore_ascii_case(word));
            found
                .map(|(_, label)| label.as_str())
                .ok_or_else(|| format!("no atom is called {word}"))
        })
        .collect::<Result<Vec<_>, _>>()?;
    let numbers = split(&words[count..]);
    // An operation and a translation of each atom but the first, the target and its esd.
    let needed = 4 * (count - 1) + 2;
    let numbers = numbers.get(..needed).ok_or("numbers are missing")?;
    let numbers: Vec<f64> = (numbers.iter())
        .map(|text| (text.parse::<f64>()).map_err(|_| format!("{text:?} is not a number")))
        .collect::<Result<_, _>>()?;
    let (turns, rest) = numbers.split_at(count - 1);
    let mut atoms = vec![format!("\"{} x,y,z\"", labels[0])];
    for (i, turn) in turns.iter().enumerate() {
        let translation = [rest[3 * i], rest[3 * i + 1], rest[3 * i + 2]];
        let place = image(*turn, translation, group)?;
        atoms.push(format!("\"{} {place}\"", labels[i + 1]));
    }
    let [target, sigma] = [rest[rest.len() - 2], rest[rest.len() - 1]];
    if target < 0.0 || sigma <= 0.0 {
        return Err(format!("{target} ± {sigma} restrains nothing"));
    }
    let what = if is_distance { "distance" } else { "angle" };
    Ok(format!(
        "{what} = [{}]\ntarget = {target:?}\nsigma = {sigma:?}",
        atoms.join(", ")
    ))
}
