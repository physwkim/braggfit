//! Integrated intensities in place of a pattern.

use std::fmt::Write;

use hrpd_io::{Intensities, IntensityFormat};

use super::flipping::Flipping;
use super::links::{Links, Unit};
use super::{Log, Member, Setting, is_active};
use crate::model::{List, ListScale, Param};
use crate::text::{At, Number};

const FILE: &str = "list.int";
/// The program has neutron lengths in 10⁻¹² cm and the engine in fm.
const NEUTRON: f64 = 0.01;
/// The Lorentz factor of the program is half of ours.
const POWDER: f64 = 0.5;

/// A list as the engine takes it.
pub struct Given {
    is_powder: bool,
    is_flipping: bool,
    /// How many scales its reflections use.
    domains: usize,
}

/// `[data]` and `[instrument]`. With them comes by how much the program's intensities exceed ours
/// at the same scale.
pub fn tables(
    setting: &Setting,
    list: &List,
    files: &mut Vec<(String, String)>,
    log: &mut Log,
) -> Option<(String, Given, f64)> {
    let control = &setting.pattern.control;
    let [member] = &setting.phases[..] else {
        let reason = "2: a list that names the phase and the domain of each reflection";
        log.fatal(control.line, "Int", reason);
        return None;
    };
    let kind = member.contribution.control;
    if kind.item.irf.abs() != 4 {
        let reason = format!("{}: a list of one phase needs 4 or -4", kind.item.irf);
        log.fatal(kind.line, "Irf", reason);
        return None;
    }
    if matches!(member.phase.control.item.jbt, 2 | 3 | -3) {
        let reason = "integrated intensities without a structure";
        log.fatal(member.phase.control.line, "Jbt", reason);
        return None;
    }
    let Some(text) = &setting.input.list else {
        log.fatal(control.line, "data", "the list of intensities is missing");
        return None;
    };
    let read = match Flipping::read(text) {
        Some(ratios) => ratios_read(setting, member, &ratios, log)?,
        None => intensities_read(setting, member, text, log)?,
    };
    let Read {
        text,
        is_powder,
        is_flipping,
        domains,
        format,
        polarized,
    } = read;

    let name = setting.file(FILE);
    let mut toml = format!("[{}]\nfile = \"{name}\"\n", setting.table("data"));
    if let Some(weighting) = weighting(control.at(control.item.iwg), list, log) {
        writeln!(toml, "weighting = {weighting}").ok()?;
    }
    let table = setting.table("data.intensities");
    write!(toml, "\n[{table}]\n{format}").ok()?;
    if setting.scope.is_some() {
        writeln!(toml, "phase = \"{}\"", member.name).ok()?;
    }
    if kind.item.irf < 0 {
        let unit = if setting.is_neutron() { 10.0 } else { 1.0 };
        writeln!(toml, "partial = {unit:?}").ok()?;
    }
    let scale = member.contribution.list.as_ref()?;
    if has_half(scale, is_powder || is_flipping) {
        toml.push_str("half_wavelength = true\n");
    }
    let own = member.contribution.orientation;
    let [weight, least, divided] =
        [own.item.rmu_a, own.item.rmu_b, own.item.rmu_c].map(Number::get);
    if least != 0.0 {
        writeln!(toml, "min_over_sigma = {least:?}").ok()?;
    }
    if weight != 0.0 && weight != 1.0 {
        let reason = format!("{weight}: a weight of this phase alone");
        log.drop(own.line, "RMua", reason);
    }
    if divided > 0.9 {
        let reason = "weights divided by χ²";
        match setting.scope {
            Some(_) => log.drop(own.line, "RMuc", reason),
            None => log.note(own.line, "RMuc", format!("{reason}; it moves no value")),
        }
    }
    if setting.pattern.control.item.ste > 1 {
        log.drop(control.line, "Ste", "only some of the list");
    }
    write!(toml, "\n[{}]\n", setting.table("instrument")).ok()?;
    if is_flipping {
        writeln!(toml, "wavelength = {:?}", setting.wavelength()?).ok()?;
    }
    let intensity = if setting.is_neutron() {
        toml.push_str("radiation = \"neutron\"\n");
        NEUTRON
    } else {
        1.0
    };
    let intensity = if is_powder {
        POWDER * polarized * intensity
    } else {
        intensity
    };
    if setting.scope.is_none() {
        toml.push_str("\n[model]\n");
    }
    let search = setting.pcr.control.item.cry;
    if search > 1 {
        let reason = format!(
            "{search}: a search; the project starts a refinement from the values of the file"
        );
        log.note(setting.pcr.control.line, "Cry", reason);
    }
    files.push((name, text));
    let given = Given {
        is_powder,
        is_flipping,
        domains,
    };
    Some((toml, given, intensity))
}

/// A list as the project has it.
struct Read {
    text: String,
    is_powder: bool,
    is_flipping: bool,
    domains: usize,
    /// The lines that say how it is written.
    format: String,
    /// By how much the program's polarization exceeds ours.
    polarized: f64,
}

fn ratios_read(
    setting: &Setting,
    member: &Member,
    ratios: &Flipping,
    log: &mut Log,
) -> Option<Read> {
    let control = &setting.pattern.control;
    let mut fatal = |line, item: &str, reason: &str| {
        log.fatal(line, item, reason);
        None
    };
    if !setting.is_neutron() {
        return fatal(control.line, "Job", "flipping ratios of X-rays");
    }
    if member.contribution.control.item.irf < 0 {
        let line = member.contribution.control.line;
        return fatal(
            line,
            "Irf",
            "-4: partial structure factors with flipping ratios",
        );
    }
    let mut atoms = member.phase.atoms.iter();
    if let Some(atom) =
        atoms.find(|atom| (atom.moment.as_ref()).is_some_and(|own| !own.values.is_empty()))
    {
        let reason = "flipping ratios of a moment that is not a density along the field";
        return fatal(atom.numbers.line, &atom.label, reason);
    }
    let [up, down] = ratios.polarizations;
    if !(up > 0.0 && up <= 1.0 && down > 0.0 && down <= up) {
        let reason = format!("polarizations {up} and {down}: only 0 to 1, the second not above");
        return fatal(control.line, "data", &reason);
    }
    if ratios.has_factors {
        let reason = "nuclear structure factors in the list; the project takes those of its atoms";
        log.drop(control.line, "data", reason);
    }
    let cell = member.contribution.cell.values();
    let (field, missed) = match ratios.direction(std::array::from_fn(|i| value(cell[i]))) {
        Ok(found) => found,
        Err(reason) => {
            log.fatal(control.line, "data", reason);
            return None;
        }
    };
    let reason = "the field is taken from the list, by its components along a, b and c";
    log.note(control.line, "data", reason);
    if missed > 0 {
        let reason = format!(
            "{missed} of {} reflections have another angle to the field than this direction gives; \
             the project uses the direction",
            ratios.reflections.len()
        );
        log.note(control.line, "data", reason);
    }
    let format = format!(
        "format = \"columns\"\nflipping = {{ field = {field:?}, polarization = {up:?}, flipper = \
         {:?} }}\n",
        down / up
    );
    Some(Read {
        text: ratios.columns(),
        is_powder: false,
        is_flipping: true,
        domains: 1,
        format,
        polarized: 1.0,
    })
}

fn intensities_read(setting: &Setting, member: &Member, text: &str, log: &mut Log) -> Option<Read> {
    let control = &setting.pattern.control;
    let wave = member.phase.superspace.as_ref().and_then(|_| {
        let wave = member.phase.waves.first()?;
        Some(wave.map(|v| v.item.value.get()))
    });
    let text = with_vectors(text, wave).unwrap_or_else(|| text.to_owned());
    let (text, unknown) = with_uncertainties(&text).unwrap_or((text, 0));
    if unknown > 0 {
        let reason =
            format!("{unknown} with an uncertainty of zero, for which the program takes 2");
        log.note(control.line, "data", reason);
    }
    let (text, polarized) = match with_polarization(&text) {
        Some(changed) if !setting.is_neutron() => changed,
        _ => (text, 1.0),
    };
    let read = match Intensities::parse(&text, IntensityFormat::Fullprof) {
        Ok(read) => read,
        Err(error) => {
            let reason = format!("the list of intensities: {error}");
            log.fatal(control.line, "data", reason);
            return None;
        }
    };
    let is_powder = read.powder == Some(true);
    if is_powder && !setting.is_neutron() && read.polarization.is_none() {
        let reason = "a list of powder lines from X-rays without Cthm and Rpolarz";
        log.fatal(control.line, "data", reason);
        return None;
    }
    let all = read.observations.iter().flat_map(|own| &own.reflections);
    let domains = 1 + all.map(|own| own.domain).max().unwrap_or(0);
    Some(Read {
        text,
        is_powder,
        is_flipping: false,
        domains,
        format: "format = \"fullprof\"\n".into(),
        polarized,
    })
}

/// The wavelength of a list.
pub fn wavelength(text: &str) -> Option<f64> {
    let mut lines = text.lines().skip(2).filter(|line| !is_remark(line));
    lines.next()?.split_whitespace().next()?.parse().ok()
}

fn is_remark(line: &str) -> bool {
    line.trim_start().starts_with('!')
}

fn weighting(iwg: At<i32>, list: &List, log: &mut Log) -> Option<String> {
    let default = "{ shelx = { a = 0.2, b = 0.0 } }".to_owned();
    match (iwg.item, &list.weights) {
        (0, _) => None,
        (1, _) => Some("\"common\"".into()),
        (2, _) | (3, None) => Some(default),
        (3, Some(given)) => {
            let words = given.item.split_whitespace().skip(1);
            let values: Vec<f64> = words.map_while(|word| word.parse().ok()).collect();
            let [a, b, c, d, e, f] = values[..] else {
                log.fatal(given.line, "WGHT", "needs six numbers");
                return None;
            };
            Some(format!(
                "{{ shelx = {{ a = {a:?}, b = {b:?}, c = {c:?}, d = {d:?}, e = {e:?}, f = {f:?} }} }}"
            ))
        }
        (other, _) => {
            let reason = format!("{other}: only 0 to 3 for integrated intensities");
            log.fatal(iwg.line, "Iwg", reason);
            None
        }
    }
}

/// The text with a list of propagation vectors that has the place of every number in the fourth
/// column. Superspace lists have the order of the satellite there, and lists with propagation
/// vectors a zero for the reflections without one.
fn with_vectors(text: &str, wave: Option<[f64; 3]>) -> Option<String> {
    let mut lines: Vec<String> = text.lines().map(str::to_owned).collect();
    let (from, width) = fourth(lines.get(1)?)?;
    let words = |line: &String| line.split_whitespace().count();
    let is_powder = lines.get(2)?.split_whitespace().nth(2) == Some("2");
    let start = 3 + usize::from(is_powder && words(lines.get(3)?) == 2);
    let listed = match lines.get(start) {
        Some(line) if words(line) == 1 => Some(line.trim().parse::<i32>().ok()?),
        _ => None,
    };
    let body = start + listed.map_or(0, |n| 1 + n.max(0) as usize);
    let number = |line: &String| line.get(from..from + width)?.trim().parse::<i32>().ok();
    let numbers = lines.get(body..)?.iter().filter_map(number);
    let mut numbers: Vec<i32> = numbers.collect();
    numbers.sort_unstable();
    numbers.dedup();
    let known = listed.unwrap_or(0);
    let added: Vec<(i32, [f64; 3])> = match wave {
        Some(wave) if known == 0 => (numbers.iter())
            .map(|n| (*n, wave.map(|v| f64::from(*n) * v)))
            .collect(),
        None if known > 0 && numbers.contains(&0) => vec![(0, [0.0; 3])],
        _ => return None,
    };
    let place = |n: i32| {
        let place = added.iter().position(|(own, _)| *own == n)?;
        Some(known + 1 + place as i32)
    };
    for line in &mut lines[body..] {
        if let Some(new) = number(line).and_then(place) {
            line.replace_range(from..from + width, &format!("{new:width$}"));
        }
    }
    let new = added
        .iter()
        .map(|(n, [x, y, z])| format!("{:3} {x:?} {y:?} {z:?}", place(*n).unwrap_or(0)));
    let new: Vec<String> = new.collect();
    lines.splice(body..body, new);
    let count = format!("{:4}", known as usize + added.len());
    match listed {
        Some(_) => lines[start] = count,
        None => lines.insert(start, count),
    }
    Some(lines.join("\n") + "\n")
}

/// The list with Cthm and Rpolarz by which K = Rpolarz has 1 - K + K·cos² 2θ, and by how much the
/// program's factor exceeds it: without Rpolarz the program takes 1 + Cthm·cos² 2θ, with one it
/// ignores Cthm.
fn with_polarization(text: &str) -> Option<(String, f64)> {
    let mut lines: Vec<String> = text.lines().map(str::to_owned).collect();
    let is_powder = lines.get(2)?.split_whitespace().nth(2) == Some("2");
    let words: Vec<&str> = lines.get(3)?.split_whitespace().collect();
    let [cthm, k] = words[..] else { return None };
    let (cthm, k): (f64, f64) = (cthm.parse().ok()?, k.parse().ok()?);
    if !is_powder || cthm < 0.0 {
        return None;
    }
    let (k, factor) = match k {
        0.0 => (cthm / (1.0 + cthm), 1.0 + cthm),
        k => (k, 1.0),
    };
    lines[3] = format!("1.0 {k:?}");
    Some((lines.join("\n") + "\n", factor))
}

/// The list with a σ of 2 in place of each zero, and how many these are.
fn with_uncertainties(text: &str) -> Option<(String, usize)> {
    let mut lines: Vec<String> = text.lines().map(str::to_owned).collect();
    let [value, sigma] = reals(lines.get(1)?)?;
    let body = body(&lines)?;
    let mut count = 0;
    for line in lines.get_mut(body..)? {
        let read = |(from, width): (usize, usize)| {
            let part = line.get(from..(from + width).min(line.len()))?.trim();
            part.parse::<f64>().ok()
        };
        if read(value).is_some_and(|v| v >= 0.0) && read(sigma) == Some(0.0) {
            let (from, width) = sigma;
            let end = (from + width).min(line.len());
            line.replace_range(from..end, &format!("{:>width$}", "2.0"));
            count += 1;
        }
    }
    Some((lines.join("\n") + "\n", count))
}

/// Where the value and its σ stand.
fn reals(format: &str) -> Option<[(usize, usize); 2]> {
    let inner = format.trim_start().strip_prefix('(')?;
    let mut from = 0;
    let mut found = Vec::new();
    for item in inner.split([',', ')']) {
        let item = item.trim().to_ascii_lowercase();
        let letter = item.find(|c: char| c.is_ascii_alphabetic())?;
        let times = match item[..letter].trim() {
            "" => 1,
            times => times.parse::<u16>().ok()?,
        };
        let width = item[letter + 1..].split('.').next()?.trim();
        let width = match width {
            "" => 1,
            width => usize::from(width.parse::<u16>().ok()?),
        };
        for _ in 0..times {
            if item[letter..].starts_with(['f', 'e', 'g']) {
                found.push((from, width));
            }
            if let [value, sigma] = found[..] {
                return Some([value, sigma]);
            }
            from += width;
        }
    }
    None
}

/// The first line of reflections.
fn body(lines: &[String]) -> Option<usize> {
    let words = |line: &String| line.split_whitespace().count();
    let is_powder = lines.get(2)?.split_whitespace().nth(2) == Some("2");
    let start = 3 + usize::from(is_powder && words(lines.get(3)?) == 2);
    let listed = lines.get(start).filter(|line| words(line) == 1);
    let listed = listed.map_or(Some(0), |line| {
        line.trim().parse::<usize>().ok().map(|n| 1 + n)
    });
    Some(start + listed?)
}

/// Where the fourth integer of a Fortran format is and how wide.
fn fourth(format: &str) -> Option<(usize, usize)> {
    let inner = format.trim_start().strip_prefix('(')?;
    let mut from = 0;
    let mut count = 0;
    for item in inner.split([',', ')']) {
        let item = item.trim().to_ascii_lowercase();
        let (times, width) = item.split_once('i')?;
        let times: u16 = match times.trim() {
            "" => 1,
            times => times.parse().ok()?,
        };
        let width = usize::from(width.trim().parse::<u16>().ok()?);
        for _ in 0..times {
            count += 1;
            if count == 4 {
                return Some((from, width));
            }
            from += width;
        }
    }
    None
}

fn value(param: Param) -> f64 {
    param.item.value.get()
}

fn has_half(scale: &ListScale, is_out: bool) -> bool {
    !is_out
        && scale
            .half_wavelength
            .first()
            .copied()
            .is_some_and(is_active)
}

/// Scale, twins, extinction and half the wavelength. `intensity` is by how much the program's |F|²
/// exceeds ours. Returns a key of `[[phase]]`.
pub fn scale(
    setting: &Setting,
    member: &Member,
    given: &Given,
    intensity: f64,
    links: &mut Links,
    log: &mut Log,
) -> Option<String> {
    let own = member.contribution.list.as_ref()?;
    if given.is_flipping {
        links.set(format!("{}/scale", member.name), intensity);
    } else {
        domains(setting, member, own, given, intensity, links, log);
    }
    if let Some(half) = own
        .half_wavelength
        .first()
        .copied()
        .filter(|p| is_active(*p))
    {
        if given.is_powder || given.is_flipping {
            let reason = "half the wavelength in a list of powder lines or flipping ratios";
            log.drop(half.line, "x-Lambda/2", reason);
        } else {
            let name = "pattern/half_wavelength";
            links.set(name, value(half));
            links.refine(name, half, Unit::scale(1.0), log);
        }
    }
    if let Some(other) = own.half_wavelength.iter().skip(1).find(|p| is_active(**p)) {
        log.drop(
            other.line,
            "x-Lambda/2",
            "a value the program has no use for",
        );
    }
    let values = own.extinction.values();
    let first = values.iter().copied().find(|p| is_active(*p))?;
    if given.is_powder {
        log.drop(first.line, "Ext1", "extinction in a list of powder lines");
        return None;
    }
    let (model, labels, unit): (_, &[&str], _) = match own.model.item {
        1 => ("empirical", &[""], intensity),
        // The program's constant is 0.001 for neutrons and 0.000001 for X-rays.
        4 if setting.is_neutron() => ("anisotropic", &TENSOR, intensity),
        4 => ("anisotropic", &TENSOR, 1.0e-3 * intensity),
        other => {
            let reason = format!("{other}: only 1 and 4 for integrated intensities");
            log.drop(own.model.line, "Ext-Model", reason);
            return None;
        }
    };
    if let Some(beyond) = values.iter().skip(labels.len()).find(|p| is_active(**p)) {
        let reason = format!("more values than model {} has", own.model.item);
        log.drop(beyond.line, "Ext1", reason);
    }
    for (label, param) in labels.iter().zip(values) {
        let name = format!("{}/extinction{label}", member.name);
        let unit = Unit::scale(unit);
        links.set(&name, unit.of(value(param)));
        links.refine(&name, param, unit, log);
    }
    Some(format!("extinction = {{ model = \"{model}\" }}"))
}

const TENSOR: [&str; 6] = ["11", "22", "33", "12", "13", "23"];

/// One scale and the share of each domain but the first in place of a scale for each.
fn domains(
    setting: &Setting,
    member: &Member,
    own: &ListScale,
    given: &Given,
    intensity: f64,
    links: &mut Links,
    log: &mut Log,
) {
    let all = own.domains.values();
    let (used, unused) = all.split_at(given.domains.min(all.len()));
    if given.domains > all.len() {
        let reason = format!("the list has {} domains", given.domains);
        log.fatal(all[0].line, "Sc1", reason);
        return;
    }
    if let Some(other) = unused.iter().find(|p| is_active(**p)) {
        let reason = "scales of domains that no reflection of the list belongs to are not used";
        log.note(other.line, "Sc2", reason);
    }
    let name = |label: String| format!("{}/{label}", member.name);
    let first = used[0];
    let total: f64 = used.iter().map(|p| value(*p)).sum();
    let unit = Unit::scale(intensity);
    links.set(name("scale".into()), unit.of(total));
    if used.len() == 1 {
        links.refine(name("scale".into()), first, unit, log);
        return;
    }
    if total <= 0.0 || used.iter().any(|p| value(*p) < 0.0) {
        log.fatal(first.line, "Sc1", "domains need scales above zero");
        return;
    }
    let share = |i: usize| value(used[i]) / total;
    for i in 1..used.len() {
        links.set(name(format!("twin{}", i + 1)), share(i));
    }
    let refined: Vec<Param> = used.iter().copied().filter(|p| links.refines(*p)).collect();
    if refined.is_empty() {
        return;
    }
    let number = |p: &Param| p.item.parameter();
    let mut numbers: Vec<u32> = refined.iter().map(number).filter(|n| *n > 0).collect();
    if let Some(limit) = (setting.pcr.limits.iter())
        .find(|l| u32::try_from(l.item.parameter).is_ok_and(|n| numbers.contains(&n)))
    {
        log.drop(limit.line, "limits", "limits for the scale of a domain");
    }
    let together = refined.len() == used.len()
        && used.iter().all(|p| {
            number(p) == number(&first)
                && number(p) > 0
                && (p.item.multiplier() * value(first) - first.item.multiplier() * value(*p)).abs()
                    <= 1.0e-6 * value(first)
        });
    if together && value(first) > 0.0 {
        let unit = Unit::scale(intensity * total / value(first));
        links.refine(name("scale".into()), first, unit, log);
        return;
    }
    numbers.sort_unstable();
    let count = numbers.len();
    numbers.dedup();
    if refined.len() < used.len() || numbers.len() < count {
        let reason = "scales of domains of which some are fixed or tied; here a scale and the \
                      share of each are refined, or the scale alone";
        log.drop(first.line, "Sc1", reason);
        return;
    }
    links.refine_alone(name("scale".into()), first, unit.of(total), log);
    for (i, param) in used.iter().enumerate().skip(1) {
        links.refine_alone(name(format!("twin{}", i + 1)), *param, share(i), log);
    }
}
