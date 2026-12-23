//! Phases by the amplitudes of symmetry modes, Jbt 6 and −6, as positions and moments.
//!
//! A position is that of the atom and the sum of amplitude, coefficient and vector of its modes. A
//! moment is, in μB along the axes, that of the atom and the sum of the same with the vector times
//! the lengths of the axes. A `reference_cell` replaces the coefficient of magnetic modes by the
//! inverse of the length that the vector has in that cell.

use std::collections::{BTreeMap, BTreeSet};

use super::Log;
use super::links::{Amplitude, LAST, Links};
use crate::model::{Amplitudes, Atom, Coded, Mode, Param, Pcr, Phase};
use crate::text::{At, Issue, Number};

/// The file with such phases rewritten, or none without them, and the refined amplitudes by
/// their numbers.
pub fn applied(pcr: &Pcr, log: &mut Log) -> Option<(Pcr, BTreeMap<u32, Amplitude>)> {
    if pcr.phases.iter().all(|phase| phase.modes.is_none()) {
        return None;
    }
    let mut changed = pcr.clone();
    let mut numbers = Numbers {
        links: Links::new(pcr.control.item.aut != 0, pcr.refined.item),
        next: LAST + 1,
        next_own: u32::MAX,
        taken: BTreeMap::new(),
    };
    for phase in &mut changed.phases {
        if phase.modes.is_some()
            && let Err(issue) = apply(phase, &mut numbers, log)
        {
            log.refuse(issue);
        }
    }
    Some((changed, numbers.taken))
}

struct Numbers {
    links: Links,
    /// The next number for a coordinate or component that stands for an amplitude.
    next: u32,
    /// The next key of an amplitude that `Aut` numbers.
    next_own: u32,
    taken: BTreeMap<u32, Amplitude>,
}

/// How a value moves with the refined amplitudes, by their numbers.
type Slopes = BTreeMap<u32, f64>;

struct Moved {
    atom: usize,
    axis: usize,
    shift: f64,
    slopes: Slopes,
}

fn apply(phase: &mut Phase, numbers: &mut Numbers, log: &mut Log) -> Result<(), Issue> {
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
    for moved in moves(&phase.atoms, &modes.displacive, unit, numbers, log)? {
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
    for moved in moves(&phase.atoms, &modes.magnetic, factors, numbers, log)? {
        if moved.shift == 0.0 && moved.slopes.is_empty() {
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
        if let Some((number, slope)) = self.slopes.first_key_value() {
            if links.is_coded(param) {
                let reason = format!("{what} is refined itself and by modes; it follows the modes");
                log.drop(param.line, "codeword", reason);
            }
            let code = slope.signum() * (10.0 * f64::from(*number) + slope.abs());
            coded.code = Number::new(code).ok_or_else(too_large)?;
        }
        Ok(At {
            line: param.line,
            item: coded,
        })
    }
}

/// What the modes do to the coordinates or components, with at most one number for each: some of
/// the values stand for the amplitudes, and the others follow one of them.
fn moves(
    atoms: &[Atom],
    given: &Amplitudes,
    factors: impl Fn(&At<Mode>) -> [f64; 3],
    numbers: &mut Numbers,
    log: &mut Log,
) -> Result<Vec<Moved>, Issue> {
    let mut slopes = Vec::new();
    for (name, param) in &given.values {
        slopes.push(numbers.slope(name, *param, log));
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
            });
            entry.shift += by * amplitude.item.value.get();
            if let Some((number, slope)) = slopes[place] {
                *entry.slopes.entry(number).or_default() += by * slope;
            }
        }
    }
    let mut moved: Vec<Moved> = moved.into_values().collect();
    let line = given.values.first().map_or(0, |(_, param)| param.line);
    let mut stand_ins = numbers.reduce(&mut moved, line, log);
    for ((_, param), slope) in given.values.iter().zip(&slopes) {
        if let Some((number, multiplier)) = *slope
            && param.item.parameter() != 0
        {
            let by = stand_ins.remove(&number);
            numbers.taken.entry(number).or_insert(Amplitude {
                given: param.item.value.get(),
                multiplier,
                by: by.unwrap_or_default(),
            });
        }
    }
    Ok(moved)
}

impl Numbers {
    /// The number of an amplitude and how the amplitude moves with it.
    fn slope(&mut self, name: &str, param: Param, log: &mut Log) -> Option<(u32, f64)> {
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
        let number = match coded.parameter() {
            0 => {
                self.next_own -= 1;
                self.next_own
            }
            number => number,
        };
        Some((number, coded.multiplier()))
    }

    /// Gauss–Jordan elimination with the largest slope first. Gives how each parameter follows
    /// from the numbers that stand for them, where it does.
    fn reduce(
        &mut self,
        moved: &mut [Moved],
        line: usize,
        log: &mut Log,
    ) -> BTreeMap<u32, Vec<(u32, f64)>> {
        let columns: BTreeSet<u32> = moved
            .iter()
            .flat_map(|m| m.slopes.keys().copied())
            .collect();
        let columns: Vec<u32> = columns.into_iter().collect();
        let mut rows: Vec<Vec<f64>> = (moved.iter())
            .map(|m| {
                let slope = |c| m.slopes.get(c).copied().unwrap_or(0.0);
                columns.iter().map(slope).collect()
            })
            .collect();
        let largest = rows.iter().flatten().fold(0.0, |a: f64, b| a.max(b.abs()));
        // The parameters themselves go along, but none of them is chosen.
        let one = |at: usize| (0..columns.len()).map(move |c| if c == at { 1.0 } else { 0.0 });
        rows.extend((0..columns.len()).map(|at| one(at).collect()));
        let mut chosen: Vec<(usize, usize)> = Vec::new();
        while chosen.len() < columns.len() {
            let free = (0..moved.len()).flat_map(|r| (0..columns.len()).map(move |c| (r, c)));
            let free = free.filter(|(r, c)| chosen.iter().all(|(a, b)| a != r && b != c));
            let best = free.max_by(|a, b| {
                let size = |&(r, c): &(usize, usize)| rows[r][c].abs();
                // The first of equals.
                size(a).total_cmp(&size(b)).then(b.cmp(a))
            });
            let Some((r, c)) = best.filter(|&(r, c)| rows[r][c].abs() > 1.0e-5 * largest) else {
                break;
            };
            // From here on the column counts by the value of row r.
            let pivot = rows[r].clone();
            for row in &mut rows {
                let by = row[c] / pivot[c];
                for (value, of) in row.iter_mut().zip(&pivot) {
                    *value -= by * of;
                }
                row[c] = by;
            }
            chosen.push((r, c));
        }
        if chosen.len() < columns.len() {
            let reason = format!(
                "the {} refined amplitudes move the structure in {} ways only",
                columns.len(),
                chosen.len()
            );
            log.note(line, "modes", reason);
        }
        let names: BTreeMap<usize, u32> = (chosen.iter())
            .map(|&(_, c)| {
                self.next += 1;
                (c, self.next)
            })
            .collect();
        let count = moved.len();
        for (moved, row) in moved.iter_mut().zip(&rows) {
            let had = !moved.slopes.is_empty();
            moved.slopes = (names.iter())
                .map(|(&c, &number)| (number, (1.0e6 * row[c]).round() / 1.0e6))
                .filter(|(_, slope)| slope.abs() >= 1.0e-4)
                .collect();
            let is_told = moved.slopes.len() < 2 && moved.slopes.values().all(|s| s.abs() < 10.0);
            if had && !is_told {
                let reason = "refined amplitudes add in a value for which no other stands alone; \
                              it stays fixed";
                log.drop(line, "modes", reason);
                moved.slopes.clear();
            }
        }
        let followed = columns.iter().zip(&rows[count..]);
        let followed = followed.filter_map(|(&number, row)| {
            let largest = row.iter().fold(0.0, |a: f64, b| a.max(b.abs()));
            let by = row.iter().enumerate();
            let by = by.filter(|(_, by)| by.abs() > 1.0e-9 * largest);
            let by = by.map(|(c, by)| Some((*names.get(&c)?, *by)));
            Some((number, by.collect::<Option<_>>()?))
        });
        followed.collect()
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
