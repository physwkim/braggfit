//! `Irf` 1 to 3: the file `CODFILn.hkl` with the reflections of a phase.

use phasesmith_crystallography::SpaceGroup;

use super::{Input, Log, Member, is_extracted, is_magnetic, listed};
use crate::pcr::model::{Atom, Pcr, Phase, Superspace};
use crate::pcr::text::Number;

/// What the file says beside a structure or for an extraction.
pub enum Known {
    /// h, k, l of the reflections that are extracted, and the areas they start from.
    Extracted(Vec<([f64; 3], Option<f64>)>),
    /// h, k, l and a factor of the only reflections that the phase has.
    Factors(Vec<[f64; 4]>),
}

impl Known {
    pub fn text(&self) -> String {
        let line = |values: &[f64]| {
            let words: Vec<String> = values.iter().map(f64::to_string).collect();
            words.join(" ") + "\n"
        };
        match self {
            Self::Extracted(list) => (list.iter())
                .map(|(hkl, area)| line(&hkl.iter().chain(area).copied().collect::<Vec<_>>()))
                .collect(),
            Self::Factors(list) => list.iter().map(|own| line(own)).collect(),
        }
    }
}

pub fn known(input: &Input, member: &Member, group: &SpaceGroup, log: &mut Log) -> Option<Known> {
    let Member { phase, .. } = member;
    let control = &member.contribution.control;
    let (line, irf) = (control.line, control.item.irf);
    let is_modulated = phase.superspace.is_some() && !is_extracted(phase);
    let is_read = matches!(irf, 1 | 2) || is_modulated && irf == 3;
    if !is_read || listed(phase).is_some() || member.contribution.list.is_some() {
        return None;
    }
    let is_extracted = is_extracted(phase);
    let waves = phase.waves.iter().map(|k| k.map(|v| v.item.value.get()));
    let waves: Vec<[f64; 3]> = waves.collect();
    if !is_extracted && !is_modulated && (is_magnetic(phase) || !waves.is_empty()) {
        let reason = format!("{irf}: reflections from a file for a phase with moments or waves");
        log.drop(line, "Irf", reason);
        return None;
    }
    if is_modulated && irf == 1 {
        let reason = "1: reflections from a file in superspace, on which the program stops";
        log.drop(line, "Irf", reason);
        return None;
    }
    let has_moments = |atom: &Atom| atom.moment.as_ref().is_some_and(|m| !m.values.is_empty());
    if is_modulated && phase.atoms.iter().any(has_moments) {
        let reason = "satellites from a file, in which the program leaves out the moments";
        log.drop(line, "Irf", reason);
        return None;
    }
    if is_modulated
        && phase
            .waves
            .iter()
            .flatten()
            .any(|v| v.item.code.get() != 0.0)
    {
        let reason = "satellites from a file, whose wave vector is refined";
        log.drop(line, "Irf", reason);
        return None;
    }
    let Some(text) = input.intensities.get(&member.number) else {
        if is_extracted {
            let reason = "without the file of its reflections all of the group are extracted";
            log.note(line, "Irf", reason);
        } else {
            log.drop(line, "Irf", "the file of the reflections is missing");
        }
        return None;
    };
    if phase.superspace.is_some() && waves.len() > 1 {
        let reason = "a file of reflections of a phase with several wave vectors in superspace";
        log.drop(line, "Irf", reason);
        return None;
    }
    let own = Lines::read(text, &waves, phase.superspace.as_ref().map(order), irf == 2);
    if let Some(number) = own.swallowed {
        let reason = format!(
            "line {number} of the file of the reflections counts here; the program takes it for a \
             title, since the second line starts with !"
        );
        log.note(line, "Irf", reason);
    }
    if own.nameless > 0 {
        let reason = format!(
            "{} lines of the file of the reflections name a propagation vector or a harmonic that the \
             phase does not have and are left out",
            own.nameless
        );
        log.note(line, "Irf", reason);
    }
    if own.lines.is_empty() {
        log.fatal(line, "Irf", "no reflections in the file of them");
        return None;
    }
    if is_extracted {
        let is_amplitude = phase.control.item.jbt < 0;
        if let Some(own) = own.lines.iter().find(|l| l.value < 0.0 && !is_amplitude) {
            let [h, k, l] = own.hkl;
            let reason = format!("the intensity {} of {h} {k} {l} is negative", own.value);
            log.fatal(line, "Irf", reason);
            return None;
        }
        let has_areas = irf == 2 && own.lines.iter().any(|l| l.value != 0.0);
        let area = |own: &Line| match is_amplitude {
            true => own.multiplicity * own.value * own.value,
            false => own.value,
        };
        let list = (own.lines.iter()).map(|own| (own.hkl, has_areas.then(|| area(own))));
        return Some(Known::Extracted(list.collect()));
    }
    if is_modulated {
        return Some(Known::Factors(shares(&own.lines, group)));
    }
    let mut families = Vec::new();
    let mut factors: Vec<[f64; 4]> = Vec::new();
    for own in &own.lines {
        let [h, k, l] = own.hkl;
        let family = group.reflection_family(own.hkl.map(|v| v as i32), true);
        let family = family.ok()?;
        let share = own.multiplicity * own.value / family.multiplicity as f64;
        let place = families.iter().position(|hkl| *hkl == family.canonical_hkl);
        if let Some(place) = place {
            factors[place][3] += share;
        } else {
            families.push(family.canonical_hkl);
            factors.push([h, k, l, share]);
        }
    }
    if let Some([h, k, l, factor]) = factors.iter().find(|own| own[3] < 0.0) {
        let reason = format!("the factor {factor} of {h} {k} {l} is negative");
        log.fatal(line, "Irf", reason);
        return None;
    }
    Some(Known::Factors(factors))
}

impl Phase {
    /// The file of constant relative intensities that `FILE_HKL` names for a pattern, counted
    /// from 1.
    #[must_use]
    pub fn named_list(&self, pattern: usize) -> Option<&str> {
        listed(self)?;
        self.commands.iter().find_map(|command| {
            let mut words = command.item.split_whitespace();
            let is_it = words.next()?.eq_ignore_ascii_case("FILE_HKL")
                && words.next()?.parse() == Ok(pattern);
            words.next().filter(|_| is_it)
        })
    }
}

/// `pcr` with the space groups of the files that `FILE_HKL` names, and their cells where the six
/// numbers of the control file are further than 4 from them in total.
pub fn applied(pcr: &Pcr, chosen: &[usize], inputs: &[Input], log: &mut Log) -> Option<Pcr> {
    let mut changed: Option<Pcr> = None;
    for (&index, input) in chosen.iter().zip(inputs) {
        for (i, phase) in pcr.phases.iter().enumerate() {
            let has_name = phase.named_list(index + 1).is_some();
            let Some(text) = input.intensities.get(&(i + 1)).filter(|_| has_name) else {
                continue;
            };
            let Some((symbol, cell)) = text.lines().nth(1).and_then(crystal) else {
                let reason =
                    "the file has no space group and cell; those of the control file count";
                log.note(phase.control.line, "FILE_HKL", reason);
                continue;
            };
            let own = &mut changed.get_or_insert_with(|| pcr.clone()).phases[i];
            if own.space_group.item != symbol {
                let reason = format!("{symbol} from the file of FILE_HKL");
                log.note(own.space_group.line, "space group", reason);
                symbol.clone_into(&mut own.space_group.item);
            }
            let Some(Some(contribution)) = own.contributions.get_mut(index) else {
                continue;
            };
            let given = &mut contribution.cell;
            let given = [
                &mut given.a,
                &mut given.b,
                &mut given.c,
                &mut given.alpha,
                &mut given.beta,
                &mut given.gamma,
            ];
            let apart = given.iter().zip(&cell);
            let apart: f64 = apart
                .map(|(a, b)| (a.item.value.get() - b.get()).abs())
                .sum();
            if apart > 4.0 {
                let reason = "far from that of the file of FILE_HKL, which takes its place";
                log.note(given[0].line, "cell", reason);
                for (param, value) in given.into_iter().zip(cell) {
                    param.item.value = value;
                }
            }
        }
    }
    changed
}

/// Whether the program takes the first reflection for the heading that its own lists have.
pub fn is_first_swallowed(text: &str) -> bool {
    let mut lines = text.lines().skip(1);
    lines.next().is_some_and(|line| line.starts_with('!'))
        && lines
            .next()
            .is_some_and(|line| line_of(line, None, Some(0)).is_some())
}

/// `!  SPGR: P m -3 m;  CELL: a b c α β γ`
fn crystal(line: &str) -> Option<(&str, [Number; 6])> {
    let (symbol, cell) = line.split_once("SPGR:")?.1.split_once(';')?;
    let cell = cell.split_once("CELL:")?.1.split_whitespace();
    let cell: Option<Vec<Number>> = cell.take(6).map(Number::parse).collect();
    Some((symbol.trim(), cell?.try_into().ok()?))
}

/// The part of its family that the multiplicity of a line makes. The program does not read the value
/// of a line in superspace, and equal lines add.
fn shares(lines: &[Line], group: &SpaceGroup) -> Vec<[f64; 4]> {
    let is_same = |a: &[f64; 3], b: &[f64; 3]| a.iter().zip(b).all(|(a, b)| (a - b).abs() < 1.0e-6);
    let mut families: Vec<Vec<[f64; 3]>> = Vec::new();
    let mut shares: Vec<[f64; 4]> = Vec::new();
    for Line {
        hkl, multiplicity, ..
    } in lines
    {
        let has = |family: &Vec<[f64; 3]>| family.iter().any(|own| is_same(own, hkl));
        if let Some(place) = families.iter().position(has) {
            shares[place][3] += multiplicity / families[place].len() as f64;
            continue;
        }
        let mut family: Vec<[f64; 3]> = Vec::new();
        for r in group.rotations() {
            let turned: [f64; 3] =
                std::array::from_fn(|j| (0..3).map(|i| hkl[i] * f64::from(r[i][j])).sum());
            for image in [turned, turned.map(|v| -v)] {
                if !family.iter().any(|own| is_same(own, &image)) {
                    family.push(image);
                }
            }
        }
        let [h, k, l] = *hkl;
        shares.push([h, k, l, multiplicity / family.len() as f64]);
        families.push(family);
    }
    shares
}

fn order(superspace: &Superspace) -> i32 {
    let own = superspace.harmonics.iter().map(|n| n.item[0].abs());
    own.max().unwrap_or(0)
}

struct Line {
    hkl: [f64; 3],
    multiplicity: f64,
    value: f64,
}

struct Lines {
    lines: Vec<Line>,
    /// Number of a line that is a title for the program and a reflection by its contents.
    swallowed: Option<usize>,
    /// How many have the number of a vector that is not there.
    nameless: usize,
}

impl Lines {
    /// Two titles, with `waves` their number and one line `n k1 k2 k3` for each, then
    /// `h k l [n] m [value]`. There n is the number of a vector, in superspace the order of the
    /// satellite, and three numbers stand before the value.
    fn read(text: &str, waves: &[[f64; 3]], order: Option<i32>, has_values: bool) -> Self {
        let mut own = Self {
            lines: Vec::new(),
            swallowed: None,
            nameless: 0,
        };
        let mut rest = text.lines().enumerate().skip(1).peekable();
        let is_remark = rest.next().is_some_and(|(_, line)| line.starts_with('!'));
        let mut vectors = Vec::new();
        if !waves.is_empty() {
            let count = rest.next().and_then(|(_, line)| {
                let last = line.split_whitespace().next_back()?;
                last.parse::<usize>().ok()
            });
            for (_, line) in rest.by_ref().take(count.unwrap_or(0)) {
                vectors.extend(vector(line, waves));
            }
            if let Some(order) = order {
                let own = vectors.first().copied();
                let all = own.into_iter().flat_map(|(n, k)| {
                    let orders = (-order..=order).filter(|m| *m != 0);
                    orders.filter_map(move |m| {
                        let number = m.checked_mul(n)?;
                        Some((number, k.map(|v| f64::from(m) * v)))
                    })
                });
                vectors = all.collect();
            }
        } else if is_remark && let Some((i, line)) = rest.next() {
            let line = line_of(line, None, has_values.then_some(0));
            own.swallowed = line.as_ref().map(|_| i + 1);
            own.lines.extend(line.and_then(Result::ok));
        }
        let vectors = (!waves.is_empty()).then_some(vectors.as_slice());
        let value = has_values.then_some(if order.is_some() { 3 } else { 0 });
        for (_, line) in rest.filter(|(_, line)| !line.trim().is_empty()) {
            match line_of(line, vectors, value) {
                Some(Ok(line)) => own.lines.push(line),
                Some(Err(Nameless)) => own.nameless += 1,
                // The program reads no further either.
                None => break,
            }
        }
        own.lines.retain(|line| line.hkl != [0.0; 3]);
        own
    }
}

/// The number of a vector, and that of `waves` or its opposite which is nearest to the one that the
/// file gives it: the program calculates with the vectors of the control file.
fn vector(line: &str, waves: &[[f64; 3]]) -> Option<(i32, [f64; 3])> {
    let mut words = line.split_whitespace();
    let number = words.next()?.parse().ok()?;
    let given: Vec<f64> = words.map_while(|word| word.parse().ok()).collect();
    let far = |k: &[f64; 3]| -> f64 { k.iter().zip(&given).map(|(a, b)| (a - b).abs()).sum() };
    let both = waves.iter().flat_map(|k| [*k, k.map(|v| -v)]);
    let near = both.min_by(|a, b| far(a).total_cmp(&far(b)))?;
    Some((number, near))
}

struct Nameless;

fn line_of(
    line: &str,
    vectors: Option<&[(i32, [f64; 3])]>,
    before_value: Option<usize>,
) -> Option<Result<Line, Nameless>> {
    let mut words = line.split_whitespace();
    let mut whole = || words.next()?.parse::<i32>().ok();
    let mut hkl = [whole()?, whole()?, whole()?].map(f64::from);
    let number = match vectors {
        Some(_) => whole()?,
        None => 0,
    };
    let mut decimal = || words.next()?.parse::<f64>().ok();
    let multiplicity = decimal()?;
    let value = match before_value {
        Some(others) => {
            for _ in 0..others {
                decimal()?;
            }
            decimal()?
        }
        None => 1.0,
    };
    if number != 0 {
        let known = vectors?.iter().find(|(n, _)| *n == number);
        let Some((_, k)) = known else {
            return Some(Err(Nameless));
        };
        hkl = std::array::from_fn(|i| hkl[i] + k[i]);
    }
    Some(Ok(Line {
        hkl,
        multiplicity,
        value,
    }))
}
