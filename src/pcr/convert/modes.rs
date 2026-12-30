//! Phases by the amplitudes of symmetry modes, Jbt 6 and −6, as positions and moments.
//!
//! A position is that of the atom and the sum of amplitude, coefficient and vector of its modes. A
//! moment is, in μB along the axes, that of the atom and the sum of the same with the vector times
//! the lengths of the axes. A `reference_cell` replaces the coefficient of magnetic modes by the
//! inverse of the length that the vector has in that cell.

use std::collections::{BTreeMap, BTreeSet};

use super::Log;
use super::links::{Amplitudes as Refined, LAST, Links};
use crate::pcr::model::{Amplitudes, Atom, Coded, Mode, Param, Pcr, Phase};
use crate::pcr::text::{At, Issue, Number};

/// The file with such phases rewritten, or none without them, and the refined amplitudes.
pub fn applied(pcr: &Pcr, log: &mut Log) -> Option<(Pcr, Refined)> {
    if pcr.phases.iter().all(|phase| phase.modes.is_none()) {
        return None;
    }
    let mut changed = pcr.clone();
    let mut numbers = Numbers {
        links: Links::new(pcr.control.item.aut != 0, pcr.refined.item),
        next: LAST,
        taken: Refined::default(),
    };
    for (index, phase) in changed.phases.iter_mut().enumerate() {
        if phase.modes.is_some()
            && let Err(issue) = apply(index, phase, &mut numbers, log)
        {
            log.refuse(issue);
        }
    }
    Some((changed, numbers.taken))
}

struct Numbers {
    links: Links,
    /// The last number given to a coordinate or component that amplitudes move, or to an
    /// amplitude that `Aut` numbers.
    next: u32,
    taken: Refined,
}

/// How a value moves with the refined amplitudes, by their numbers: with the first amplitude that
/// has the number.
type Slopes = BTreeMap<u32, f64>;

struct Moved {
    atom: usize,
    axis: usize,
    shift: f64,
    slopes: Slopes,
    code: Option<f64>,
}

fn apply(
    index: usize,
    phase: &mut Phase,
    numbers: &mut Numbers,
    log: &mut Log,
) -> Result<(), Issue> {
    let modes = phase.modes.take().unwrap_or_default();
    let is_magnetic = phase.control.item.jbt < 0;
    phase.control.item.jbt = if is_magnetic { 10 } else { 0 };
    let limit = [&modes.displacive, &modes.magnetic]
        .into_iter()
        .find_map(|amplitudes| amplitudes.limit);
    if let Some(limit) = limit {
        let reason = "holds amplitudes of modes, for which positions and moments stand here; left \
                      out";
        log.note(limit.line, "Max_Amplitude", reason);
    }
    // The program turns moments by their angles where MagPh is 2.
    for atom in &mut phase.atoms {
        if let Some(moment) = &mut atom.moment
            && let Some(kind) = moment.values.get_mut(6)
            && kind.item.value.get() == 2.0
        {
            kind.item = Coded::default();
            moment.spherical = true;
        }
    }

    let unit = |mode: &At<Mode>| [mode.item.factor.get(); 3];
    for moved in moves((index, &phase.atoms), &modes.displacive, unit, numbers, log)? {
        let site = &mut phase.atoms[moved.atom].site;
        let param = [&mut site.x, &mut site.y, &mut site.z]
            .into_iter()
            .nth(moved.axis);
        if let Some(param) = param {
            *param = moved.on(*param, "a coordinate", &numbers.links, log)?;
        }
    }

    let reference = reference_cell(phase)?;
    let lengths = (phase.contributions.iter().flatten().next())
        .map(|c| [c.cell.a, c.cell.b, c.cell.c].map(|v| v.item.value.get()));
    let Some(lengths) = lengths.filter(|_| is_magnetic) else {
        return Ok(());
    };
    let factors = |mode: &At<Mode>| {
        let own = match reference {
            Some(cell) => match length(cell, mode.item.vector.map(Number::get)) {
                0.0 => 0.0,
                length => 1.0 / length,
            },
            None => mode.item.factor.get(),
        };
        lengths.map(|l| l * own)
    };
    for moved in moves(
        (index, &phase.atoms),
        &modes.magnetic,
        factors,
        numbers,
        log,
    )? {
        if moved.shift == 0.0 && moved.code.is_none() {
            continue;
        }
        let atom = &mut phase.atoms[moved.atom];
        let refuse = |reason: &str| {
            Issue::new(
                atom.numbers.line,
                format!("atom {}", atom.label),
                format!("a magnetic mode acts on it, but {reason}"),
            )
        };
        let moment = (atom.moment.as_mut())
            .filter(|moment| !moment.values.is_empty())
            .ok_or_else(|| refuse("it has no moment"))?;
        if moment.spherical {
            return Err(refuse("its moment is given by angles"));
        }
        let value = &mut moment.values[moved.axis];
        *value = moved.on(*value, "a component of a moment", &numbers.links, log)?;
    }
    Ok(())
}

impl Moved {
    fn on(&self, param: Param, what: &str, links: &Links, log: &mut Log) -> Result<Param, Issue> {
        let too_large = || Issue::new(param.line, what, "too large with its modes");
        let value = param.item.value.get() + self.shift;
        let mut coded = Coded {
            value: Number::new(value).ok_or_else(too_large)?,
            code: param.item.code,
        };
        if let Some(code) = self.code {
            if links.is_coded(param) {
                let reason = format!("{what} is refined itself and by modes; it follows the modes");
                log.drop(param.line, "codeword", reason);
            }
            coded.code = Number::new(code).ok_or_else(too_large)?;
        }
        Ok(At {
            line: param.line,
            item: coded,
        })
    }
}

/// What the modes do to the coordinates or components. Each gets a number of its own for all the
/// amplitudes that move it; those of one atom that move in proportion share one.
fn moves(
    (phase, atoms): (usize, &[Atom]),
    given: &Amplitudes,
    factors: impl Fn(&At<Mode>) -> [f64; 3],
    numbers: &mut Numbers,
    log: &mut Log,
) -> Result<Vec<Moved>, Issue> {
    let mut firsts: BTreeMap<u32, (String, Param)> = BTreeMap::new();
    let mut slopes = Vec::new();
    for (name, param) in &given.values {
        let Some(param) = numbers.of(name, *param, log) else {
            slopes.push(None);
            continue;
        };
        let number = param.item.parameter();
        let (_, first) = (firsts.entry(number)).or_insert_with(|| (name.clone(), param));
        let slope = param.item.multiplier() / first.item.multiplier();
        slopes.push(Some((number, slope)));
        numbers.taken.values.push((phase, name.clone(), param));
    }
    let mut moved: BTreeMap<(usize, usize), Moved> = BTreeMap::new();
    let mut is_known = BTreeSet::new();
    for mode in &given.modes {
        let label = &mode.item.atom;
        let mut found = (atoms.iter().enumerate()).filter(|(_, atom)| atom.label == *label);
        let Some((atom, _)) = found.next() else {
            if is_known.insert(label.clone()) {
                let reason = format!("no atom is called {label}; the mode does nothing to it");
                log.note(mode.line, "mode", reason);
            }
            continue;
        };
        if found.next().is_some() {
            let reason = format!("more than one atom is called {label}");
            return Err(Issue::new(mode.line, "mode", reason));
        }
        let place = usize::try_from(mode.item.number).ok();
        let place = place.and_then(|n| n.checked_sub(1));
        let Some((place, (_, amplitude))) =
            place.and_then(|place| Some((place, given.values.get(place)?)))
        else {
            let reason = format!("{} has no amplitude; it is taken as 0", mode.item.number);
            log.note(mode.line, "mode", reason);
            continue;
        };
        let factors = factors(mode);
        for (axis, (along, factor)) in mode.item.vector.iter().zip(factors).enumerate() {
            let by = along.get() * factor;
            if by == 0.0 {
                continue;
            }
            let entry = moved.entry((atom, axis)).or_insert_with(|| Moved {
                atom,
                axis,
                shift: 0.0,
                slopes: Slopes::new(),
                code: None,
            });
            entry.shift += by * amplitude.item.value.get();
            if let Some((number, slope)) = slopes[place] {
                *entry.slopes.entry(number).or_default() += by * slope;
            }
        }
    }
    let mut moved: Vec<Moved> = moved.into_values().collect();
    for (number, (name, param)) in &firsts {
        let is_moving = |m: &Moved| m.slopes.get(number).is_some_and(|by| *by != 0.0);
        if !moved.iter().any(is_moving) {
            let reason = format!("{name} is refined, but moves no atom; it stays fixed");
            log.note(param.line, "modes", reason);
            let of = |value: &(usize, String, Param)| value.2.item.parameter() == *number;
            numbers.taken.values.retain(|value| !of(value));
        }
    }
    let size = |m: &Moved| m.slopes.values().fold(0.0, |a: f64, b| a.max(b.abs()));
    let mut order: Vec<usize> = (0..moved.len())
        .filter(|&i| size(&moved[i]) > 0.0)
        .collect();
    order.sort_by(|&a, &b| size(&moved[b]).total_cmp(&size(&moved[a])));
    let mut known: Vec<(usize, u32)> = Vec::new();
    for i in order {
        let same = known.iter().find_map(|&(other, number)| {
            let by = proportion(&moved[i].slopes, &moved[other].slopes)?;
            (moved[i].atom == moved[other].atom).then_some((number, by))
        });
        let (number, by) = same.unwrap_or_else(|| {
            numbers.next += 1;
            known.push((i, numbers.next));
            let terms = moved[i].slopes.iter();
            let terms = terms.map(|(number, slope)| (firsts[number].1, *slope));
            numbers
                .taken
                .followers
                .insert(numbers.next, terms.collect());
            (numbers.next, 1.0)
        });
        moved[i].code = Some(by.signum() * (10.0 * f64::from(number) + by.abs()));
    }
    Ok(moved)
}

/// The factor that makes `a` of `b`, if there is one.
fn proportion(a: &Slopes, b: &Slopes) -> Option<f64> {
    let largest = b.iter().max_by(|x, y| x.1.abs().total_cmp(&y.1.abs()))?;
    let by = a.get(largest.0)? / largest.1;
    let at = |of: &Slopes, number| of.get(number).copied().unwrap_or(0.0);
    let is_same = |number| (at(a, number) - by * at(b, number)).abs() <= 1.0e-9 * largest.1.abs();
    // The digits that a codeword holds of a multiplier.
    (a.keys().chain(b.keys()).all(is_same) && by.abs() > 1.0e-5).then_some(by)
}

impl Numbers {
    /// A refined amplitude, with a number of its own where `Aut` gives it one.
    fn of(&mut self, name: &str, param: Param, log: &mut Log) -> Option<Param> {
        let coded = param.item;
        if !coded.is_refined() || !self.links.is_active() {
            return None;
        }
        if !self.links.is_coded(param) {
            let reason = format!("{name} has a multiplier but no parameter; it stays fixed");
            log.note(param.line, "codeword", reason);
            return None;
        }
        if !self.links.can_move(param) {
            let reason = format!(
                "{name} has number {}, above the number of refined parameters; it stays fixed",
                coded.parameter()
            );
            log.note(param.line, "codewords", reason);
            return None;
        }
        if coded.multiplier() == 0.0 {
            return None;
        }
        if coded.parameter() != 0 {
            return Some(param);
        }
        self.next += 1;
        let code = coded.code.get();
        let code = code.signum() * (10.0 * f64::from(self.next) + code.abs());
        let code = Number::new(code)?;
        Some(At {
            item: Coded { code, ..coded },
            ..param
        })
    }
}

fn reference_cell(phase: &mut Phase) -> Result<Option<[f64; 6]>, Issue> {
    let is_cell = |command: &At<String>| {
        let word = command.item.split_whitespace().next().unwrap_or_default();
        word.eq_ignore_ascii_case("reference_cell")
    };
    let mut cell = None;
    for command in phase.commands.iter().filter(|c| is_cell(c)) {
        let numbers = command.item.split_whitespace().skip(1).take(6);
        let numbers: Vec<f64> = numbers.map_while(|t| t.parse().ok()).collect();
        let read: Option<[f64; 6]> = numbers.try_into().ok();
        let refuse = || Issue::new(command.line, "reference_cell", "not the six of a cell");
        let read = read.filter(|cell| cell.iter().all(|v| *v > 0.0 && v.is_finite()));
        cell = Some(read.ok_or_else(refuse)?);
    }
    phase.commands.retain(|command| !is_cell(command));
    Ok(cell)
}

fn length([a, b, c, alpha, beta, gamma]: [f64; 6], v: [f64; 3]) -> f64 {
    let [x, y, z] = [v[0] * a, v[1] * b, v[2] * c];
    let cos = |angle: f64| angle.to_radians().cos();
    let square =
        x * x + y * y + z * z + 2.0 * (y * z * cos(alpha) + x * z * cos(beta) + x * y * cos(gamma));
    square.max(0.0).sqrt()
}
